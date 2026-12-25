#pragma once

#include <CollisionAlgorithm/BaseAlgorithm.h>
#include <CollisionAlgorithm/toolbox/JacobianSink.h>
#include <ConstraintGeometry/BaseNormalHandler.h>
#include <ConstraintGeometry/config.h>
#include <ConstraintGeometry/forcefield/BarrierFunction.h>
#include <ConstraintGeometry/solver/BaseStepLimiter.h>
#include <sofa/core/MechanicalParams.h>
#include <sofa/core/behavior/BaseForceField.h>
#include <sofa/core/behavior/BaseLocalForceFieldMatrix.h>
#include <sofa/core/behavior/MechanicalState.h>
#include <sofa/core/behavior/MultiMatrixAccessor.h>
#include <sofa/defaulttype/RigidTypes.h>
#include <sofa/defaulttype/VecTypes.h>
#include <sofa/helper/accessor.h>
#include <sofa/type/Mat.h>

#include <algorithm>
#include <array>
#include <map>
#include <utility>
#include <vector>

namespace sofa::constraintgeometry {

/*!
 * \brief The BaseBarrierForceField class
 * What the barriers between the two proximities of a pair have in common: the parameters of the barrier, and the way
 * from a force and a stiffness in space to the degrees of freedom of the proximities (points or rigid frames), through
 * their Jacobian rows.  A subclass measures the gap of a pair, and gives the force and the stiffness to `addTerm`.
 *
 * It must be in a node under the solver that integrates both bodies, and `mechanicalStates` must list the two states.
 * When both states are mapped (points on a rigid frame, frames of a Cosserat rod), use a matrix-free linear solver
 * (CGLinearSolver): with an assembled matrix, SOFA (ec37624bc3) takes the columns of the block between the two states
 * for degrees of freedom of the first one when it builds the mapping Jacobians, and reads out of bounds.
 * Alone, nothing filters the steps of the solver by collision detection: with IncrementalPotentialIntegrationScheme,
 * which finds it as a BaseStepLimiter, the steps are limited and the gaps stay positive.
 */
class SOFA_CONSTRAINTGEOMETRY_API BaseBarrierForceField : public core::behavior::BaseForceField,
                                                          public BaseStepLimiter {
public:
    SOFA_ABSTRACT_CLASS(BaseBarrierForceField, core::behavior::BaseForceField);

    typedef collisionalgorithm::BaseProximity BaseProximity;
    typedef core::behavior::MechanicalState<defaulttype::Vec3Types> PointState;
    typedef core::behavior::MechanicalState<defaulttype::Rigid3Types> FrameState;

    Data<collisionalgorithm::DetectionOutput<BaseProximity, BaseProximity> > d_input;
    core::objectmodel::SingleLink<BaseBarrierForceField, BaseNormalHandler,
                                  BaseLink::FLAG_STRONGLINK | BaseLink::FLAG_STOREPATH>
        l_handler;
    Data<double> d_dhat;
    Data<double> d_kappa;
    Data<double> d_floor;
    Data<double> d_minGap;
    Data<int> d_numActive;

    BaseBarrierForceField()
        : d_input(initData(&d_input, "input", "Link to detection output")),
          l_handler(initLink(
              "handler", "link to the normal handler of the second proximity (axis of a tube, normal of a surface)")),
          d_dhat(initData(&d_dhat, 0.01, "dhat", "The barrier acts when the gap is below dhat")),
          d_kappa(initData(&d_kappa, 1.0e6, "kappa",
                           "Stiffness of the barrier (depends on the units and the loads: check minGap)")),
          d_floor(initData(&d_floor, 0.1, "floor",
                           "Fraction of dhat under which the barrier is continued by its second-order expansion")),
          d_minGap(initData(&d_minGap, 0.0, "minGap",
                            "OUTPUT: smallest gap at the last force computation (negative: crossed)")),
          d_numActive(initData(&d_numActive, 0, "numActive", "OUTPUT: pairs on which the barrier acts")) {
    }

    void init() override {
        core::behavior::BaseForceField::init();
        if (l_handler == NULL) msg_error() << "Cannot find the normal handler of the second proximity";
        if (this->getMechanicalStates().empty()) msg_error() << "mechanicalStates must list the states of the pairs";
        if (!(d_dhat.getValue() > 0.0)) msg_error() << "dhat must be positive";
        if (!(d_floor.getValue() > 0.0 && d_floor.getValue() < 1.0)) msg_error() << "floor must be in (0, 1)";
    }

    void addDForce(const core::MechanicalParams* mparams, core::MultiVecDerivId dfId, core::ConstMultiVecDerivId dxId,
                   core::ConstMultiVecCoordId /*xId*/, core::ConstMultiVecDerivId /*vId*/) override {
        const double kFactor =
            sofa::core::mechanicalparams::kFactorIncludingRayleighDamping(mparams, this->rayleighStiffness.getValue());
        for (const Term& term : m_terms) {
            const type::Vec3 df = term.hessian * relativeDisplacement(term, dxId) * (-kFactor);
            for (const Dof& dof : term.dofs) addToState(dfId, dof, project(dof, df));
        }
    }

    double smallestGap() const override {
        return d_minGap.getValue();
    }

    SReal getPotentialEnergy(const core::MechanicalParams* /*mparams*/,
                             core::ConstMultiVecCoordId /*xId*/) const override {
        return m_energy;
    }

    void buildStiffnessMatrix(core::behavior::StiffnessMatrix* matrix) override {
        for (const Term& term : m_terms) {
            for (const Dof& a : term.dofs) {
                for (const Dof& b : term.dofs) {
                    auto dfdx = matrix->getForceDerivativeIn(a.state).withRespectToPositionsIn(b.state);
                    for (unsigned p = 0; p < a.size; p++) {
                        for (unsigned q = 0; q < b.size; q++) {
                            double k = 0.0;
                            for (unsigned i = 0; i < 3; i++)
                                for (unsigned j = 0; j < 3; j++) k += a.rows[i][p] * term.hessian[i][j] * b.rows[j][q];
                            dfdx(a.size * a.index + p, b.size * b.index + q) += -k;
                        }
                    }
                }
            }
        }
    }

    void buildDampingMatrix(core::behavior::DampingMatrix* /*matrix*/) override {
    }

    /// assembled through buildStiffnessMatrix only
    void addKToMatrix(const core::MechanicalParams* /*mparams*/,
                      const core::behavior::MultiMatrixAccessor* /*matrix*/) override {
        msg_warning() << "addKToMatrix is not implemented: the stiffness of the barrier is missing from this matrix";
    }

protected:
    /// One degree of freedom (point or frame) of a pair and the three rows of the Jacobian of p_first - p_second
    struct Dof {
        core::behavior::BaseMechanicalState* state = nullptr;
        unsigned index = 0;
        unsigned size = 3;  ///< 3 for a point, 6 for a frame
        std::array<std::array<double, 6>, 3> rows{};
    };

    struct Term {
        std::vector<Dof> dofs;
        type::Mat<3, 3, double> hessian;  ///< of the energy with respect to p_first - p_second
    };

    bool ready() const {
        return l_handler != NULL && !this->getMechanicalStates().empty();
    }

    /// The positions of the pairs in the vectors of a force computation
    core::VecCoordId positions(core::ConstMultiVecCoordId xId) const {
        return core::VecCoordId(xId.getId(this->getMechanicalStates()[0]).getIndex());
    }

    BarrierValue barrier(double gap) const {
        return clampedLogBarrier(gap, d_dhat.getValue(), d_floor.getValue() * d_dhat.getValue());
    }

    /// Adds the force on the first proximity and its opposite on the second one, and keeps the stiffness (the hessian
    /// of the term, set by the caller) for addDForce
    void addTerm(core::MultiVecDerivId fId, const BaseProximity& first, const BaseProximity& second,
                 const type::Vec3& force, Term term) {
        fillJacobian(first, second, term);
        sortDofs(term);
        for (const Dof& dof : term.dofs) addToState(fId, dof, project(dof, force));
        m_terms.push_back(std::move(term));
    }

    /// J dx: displacement of p_first - p_second for the displacement dx of the degrees of freedom of the pair
    static type::Vec3 relativeDisplacement(const Term& term, core::ConstMultiVecDerivId dxId) {
        type::Vec3 dr;
        for (const Dof& dof : term.dofs) {
            const std::array<double, 6> dx = readState(dxId, dof);
            for (unsigned i = 0; i < 3; i++)
                for (unsigned c = 0; c < 6; c++) dr[i] += dof.rows[i][c] * dx[c];
        }
        return dr;
    }

    static void fillJacobian(const BaseProximity& first, const BaseProximity& second, Term& term) {
        const type::vector<type::Vec3> axes = {type::Vec3(1, 0, 0), type::Vec3(0, 1, 0), type::Vec3(0, 0, 1)};
        collisionalgorithm::JacobianSink sink;
        {
            collisionalgorithm::JacobianSink::Scope scope(sink);
            first.buildJacobianConstraint(core::MultiMatrixDerivId(), axes, 1.0, 0);
            second.buildJacobianConstraint(core::MultiMatrixDerivId(), axes, -1.0, 0);
        }
        sink.rows.resize(3);
        std::map<collisionalgorithm::DofKey, Dof> dofs;
        for (unsigned i = 0; i < 3; i++) {
            for (const auto& entry : sink.rows[i]) {
                Dof& dof = dofs[entry.first];
                dof.state = const_cast<core::behavior::BaseMechanicalState*>(entry.first.state);
                dof.index = entry.first.index;
                dof.size = dynamic_cast<FrameState*>(dof.state) ? 6 : 3;
                dof.rows[i] = entry.second;
            }
        }
        for (const auto& entry : dofs) term.dofs.push_back(entry.second);
    }

    /// Orders the degrees of freedom by their state in `mechanicalStates`: the order of the Jacobian sink depends on
    /// memory addresses, which would change the round-off from one run to the next
    void sortDofs(Term& term) const {
        const auto& states = this->getMechanicalStates();
        auto rank = [&states](const Dof& dof) {
            unsigned i = 0;
            while (i < states.size() && states[i] != dof.state) i++;
            return std::make_pair(i, dof.index);
        };
        std::sort(term.dofs.begin(), term.dofs.end(),
                  [&rank](const Dof& a, const Dof& b) { return rank(a) < rank(b); });
    }

    /// J^T v on one degree of freedom
    static std::array<double, 6> project(const Dof& dof, const type::Vec3& v) {
        std::array<double, 6> out{};
        for (unsigned i = 0; i < 3; i++)
            for (unsigned c = 0; c < 6; c++) out[c] += dof.rows[i][c] * v[i];
        return out;
    }

    void addToState(core::MultiVecDerivId id, const Dof& dof, const std::array<double, 6>& values) {
        if (auto* frames = dynamic_cast<FrameState*>(dof.state)) {
            auto f = helper::getWriteAccessor(*frames->write(id.getId(frames)));
            defaulttype::Rigid3Types::Deriv d;
            for (unsigned c = 0; c < 6; c++) d[c] = values[c];
            f[dof.index] += d;
        } else if (auto* points = dynamic_cast<PointState*>(dof.state)) {
            auto f = helper::getWriteAccessor(*points->write(id.getId(points)));
            f[dof.index] += type::Vec3(values[0], values[1], values[2]);
        } else {
            msg_error() << "Unsupported mechanical state: " << dof.state->getPathName();
        }
    }

    static std::array<double, 6> readState(core::ConstMultiVecDerivId id, const Dof& dof) {
        std::array<double, 6> out{};
        if (auto* frames = dynamic_cast<FrameState*>(dof.state)) {
            const auto v = helper::getReadAccessor(*frames->read(id.getId(frames)));
            for (unsigned c = 0; c < 6; c++) out[c] = v[dof.index][c];
        } else if (auto* points = dynamic_cast<PointState*>(dof.state)) {
            const auto v = helper::getReadAccessor(*points->read(id.getId(points)));
            for (unsigned c = 0; c < 3; c++) out[c] = v[dof.index][c];
        }
        return out;
    }

    std::vector<Term> m_terms;  ///< pairs on which the barrier acts, at the last force computation
    double m_energy = 0.0;
    core::ConstMultiVecCoordId m_xId = core::ConstMultiVecCoordId(core::vec_id::read_access::position);
};

}  // namespace sofa::constraintgeometry
