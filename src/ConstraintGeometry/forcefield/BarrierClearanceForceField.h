#pragma once

#include <CollisionAlgorithm/BaseAlgorithm.h>
#include <CollisionAlgorithm/toolbox/JacobianSink.h>
#include <CollisionAlgorithm/toolbox/ProximityKey.h>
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
#include <limits>
#include <string>
#include <unordered_map>
#include <vector>

namespace sofa::constraintgeometry {

/*!
 * \brief The BarrierClearanceForceField class
 * Keeps the first proximity of each pair within `clearance` of an axis through the second one (a rod inside a tube,
 * with radial play) with the barrier of IPC instead of a constraint: with s = clearance - distance to the axis, the
 * energy is kappa * b(s) (see clampedLogBarrier).  No force while s >= dhat.
 *
 * The force and stiffness go to the degrees of freedom of the two proximities (points or rigid frames) through their
 * Jacobian rows.  The stiffness is that of the barrier on the circle, which is positive; the terms that come from the
 * variation of the Jacobians and of the closest point along the axis are neglected (Gauss-Newton).
 *
 * Friction (`friction` = mu > 0), along the axis: a smoothed Coulomb force.  At the first force computation of every
 * time step each pair is recorded: the point of the first proximity and the point of the axis that it was closest to,
 * kept as a material point of the second body.  The slip of the step is the axial part of the change of their offset.
 * The friction force is mu times the normal force of the barrier times a function of the slip that is quadratic below
 * `frictionEps` and constant above it (no jump at zero slip, positive Hessian).  The normal force is the one of the
 * position tried, and its variation is left out of the stiffness (the stiffness stays symmetric: the iteration is a
 * fixed point in the normal force, which converges at a rate of the order of mu); with `frictionLag` it is the one of
 * the beginning of the step, as in IPC (one fixed-point iteration per step: only for steps in which the contacts
 * hardly change).  IncrementalPotentialIntegrationScheme can set that force again within the step
 * (`frictionIterations`).  The pairs are matched from one step to the next by their first proximity (ProximityKey).
 *
 * `frictionDirection` = "tangent" opposes the whole slip in the plane tangent to the wall (normal to the offset at the
 * beginning of the step): along the axis and around it.  The rotation of the first body about itself is not seen: the
 * slip is that of the proximity, not of the surface around it.  `frictionVelocityEps` > 0 sets the smoothing as a
 * velocity (`frictionEps` = that velocity times the time step).
 *
 * It must be in a node under the solver that integrates both bodies, and `mechanicalStates` must list the two states.
 * When both states are mapped (points on a rigid frame, frames of a Cosserat rod), use a matrix-free linear solver
 * (CGLinearSolver): with an assembled matrix, SOFA (ec37624bc3) takes the columns of the block between the two states
 * for degrees of freedom of the first one when it builds the mapping Jacobians, and reads out of bounds.
 * Alone, nothing filters the steps of the solver by collision detection: with IncrementalPotentialIntegrationScheme,
 * which finds it as a BaseStepLimiter, the steps are limited and the gaps stay positive.
 */
class SOFA_CONSTRAINTGEOMETRY_API BarrierClearanceForceField : public core::behavior::BaseForceField,
                                                               public BaseStepLimiter {
public:
    SOFA_CLASS(BarrierClearanceForceField, core::behavior::BaseForceField);

    typedef collisionalgorithm::BaseProximity BaseProximity;
    typedef core::behavior::MechanicalState<defaulttype::Vec3Types> PointState;
    typedef core::behavior::MechanicalState<defaulttype::Rigid3Types> FrameState;

    Data<collisionalgorithm::DetectionOutput<BaseProximity, BaseProximity> > d_input;
    core::objectmodel::SingleLink<BarrierClearanceForceField, BaseNormalHandler,
                                  BaseLink::FLAG_STRONGLINK | BaseLink::FLAG_STOREPATH>
        l_handler;
    Data<double> d_clearance;
    Data<double> d_dhat;
    Data<double> d_kappa;
    Data<double> d_floor;
    Data<double> d_minGap;
    Data<int> d_numActive;
    Data<double> d_friction;
    Data<double> d_frictionEps;
    Data<bool> d_frictionLag;
    Data<double> d_axialForce;
    Data<int> d_numSliding;
    Data<std::string> d_frictionDirection;
    Data<double> d_frictionVelocityEps;

    BarrierClearanceForceField()
        : d_input(initData(&d_input, "input", "Link to detection output")),
          l_handler(initLink("handler", "link to the normal handler that gives the axis at the second proximity")),
          d_clearance(initData(&d_clearance, 0.1, "clearance", "Largest distance of the point to the axis")),
          d_dhat(initData(&d_dhat, 0.01, "dhat", "The barrier acts when the gap to the clearance is below dhat")),
          d_kappa(initData(&d_kappa, 1.0e6, "kappa",
                           "Stiffness of the barrier (depends on the units and the loads: check minGap)")),
          d_floor(initData(&d_floor, 0.1, "floor",
                           "Fraction of dhat under which the barrier is continued by its second-order expansion")),
          d_minGap(initData(&d_minGap, 0.0, "minGap",
                            "OUTPUT: smallest gap to the clearance at the last force computation (negative: crossed)")),
          d_numActive(initData(&d_numActive, 0, "numActive", "OUTPUT: pairs on which the barrier acts")),
          d_friction(
              initData(&d_friction, 0.0, "friction", "Coefficient of Coulomb friction along the axis (0: none)")),
          d_frictionEps(initData(&d_frictionEps, 1.0e-3, "frictionEps",
                                 "Slip over a step under which the friction is smoothed (length unit of the scene)")),
          d_frictionLag(
              initData(&d_frictionLag, false, "frictionLag",
                       "Friction on the normal force of the beginning of the step (as IPC does, one fixed-point "
                       "iteration per step), not on the force at the position tried")),
          d_axialForce(initData(&d_axialForce, 0.0, "axialForce",
                                "OUTPUT: sum of the friction forces on the first proximities, along the axis")),
          d_numSliding(
              initData(&d_numSliding, 0, "numSliding", "OUTPUT: pairs with a friction force (last computation)")),
          d_frictionDirection(initData(&d_frictionDirection, std::string("axial"), "frictionDirection",
                                       "Slip that the friction opposes: along the axis (\"axial\") or in the plane "
                                       "tangent to the wall (\"tangent\")")),
          d_frictionVelocityEps(initData(&d_frictionVelocityEps, 0.0, "frictionVelocityEps",
                                         "If positive, the friction is smoothed under this slip velocity (frictionEps "
                                         "is then this velocity times the time step)")) {
    }

    void init() override {
        core::behavior::BaseForceField::init();
        if (l_handler == NULL) msg_error() << "Cannot find the normal handler that gives the axis";
        if (this->getMechanicalStates().empty()) msg_error() << "mechanicalStates must list the states of the pairs";
        if (!(d_dhat.getValue() > 0.0 && d_dhat.getValue() <= d_clearance.getValue()))
            msg_error() << "dhat must be positive and not larger than clearance";
        if (!(d_floor.getValue() > 0.0 && d_floor.getValue() < 1.0)) msg_error() << "floor must be in (0, 1)";
        const std::string& direction = d_frictionDirection.getValue();
        if (direction != "axial" && direction != "tangent")
            msg_error() << "frictionDirection must be \"axial\" or \"tangent\": \"" << direction << "\"";
    }

    void addForce(const core::MechanicalParams* /*mparams*/, core::MultiVecDerivId fId, core::ConstMultiVecCoordId xId,
                  core::ConstMultiVecDerivId /*vId*/) override {
        m_terms.clear();
        m_energy = 0.0;
        m_xId = xId;
        double minGap = std::numeric_limits<double>::max();

        if (l_handler != NULL && !this->getMechanicalStates().empty()) {
            const core::VecCoordId x(xId.getId(this->getMechanicalStates()[0]).getIndex());
            for (const auto& pair : d_input.getValue()) {
                type::Vec3 t, r;
                if (!offset(pair.first, pair.second, x, t, r)) continue;
                const double distance = r.norm();
                const double s = d_clearance.getValue() - distance;
                minGap = std::min(minGap, s);
                if (s >= d_dhat.getValue() || distance <= std::numeric_limits<double>::epsilon()) continue;

                const type::Vec3 n = r / distance;
                const BarrierValue b = clampedLogBarrier(s, d_dhat.getValue(), d_floor.getValue() * d_dhat.getValue());
                const double kappa = d_kappa.getValue();

                Term term;
                m_energy += kappa * b.value;
                const type::Vec3 force = n * (kappa * b.first);  // b' < 0: towards the axis
                for (unsigned i = 0; i < 3; i++)
                    for (unsigned j = 0; j < 3; j++) {
                        const double across = (i == j ? 1.0 : 0.0) - t[i] * t[j] - n[i] * n[j];
                        term.hessian[i][j] = kappa * (b.second * n[i] * n[j] - b.first / distance * across);
                    }
                fillJacobian(*pair.first, *pair.second, term);
                sortDofs(term);
                for (const Dof& dof : term.dofs) addToState(fId, dof, project(dof, force));
                m_terms.push_back(std::move(term));
            }
        }
        d_minGap.setValue(minGap);
        d_numActive.setValue(static_cast<int>(m_terms.size()));
        if (d_friction.getValue() > 0.0 && l_handler != NULL && !this->getMechanicalStates().empty())
            addFriction(fId, core::VecCoordId(xId.getId(this->getMechanicalStates()[0]).getIndex()));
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

    double largestStep(core::ConstMultiVecDerivId dxId, double keptFraction) const override {
        double largest = 1.0;
        if (l_handler == NULL || this->getMechanicalStates().empty()) return largest;
        const core::VecCoordId x(m_xId.getId(this->getMechanicalStates()[0]).getIndex());
        for (const auto& pair : d_input.getValue()) {
            type::Vec3 t, r;
            if (!offset(pair.first, pair.second, x, t, r)) continue;
            const double gap = d_clearance.getValue() - r.norm();
            if (!(gap > 0.0)) continue;

            Term term;
            fillJacobian(*pair.first, *pair.second, term);
            type::Vec3 dr = relativeDisplacement(term, dxId);
            dr -= t * dot(dr, t);

            // largest alpha with |r + alpha dr| <= radius
            const double radius = d_clearance.getValue() - keptFraction * gap;
            if ((r + dr * largest).norm2() <= radius * radius) continue;
            const double a = dr.norm2(), b = dot(r, dr), c = r.norm2() - radius * radius;  // c <= 0
            const double root = std::sqrt(std::max(b * b - a * c, 0.0));
            const double alpha = b > 0.0 ? -c / (b + root) : (root - b) / a;
            largest = std::min(largest, std::max(alpha, 0.0));
        }
        return largest;
    }

    double updateLaggedForces() override {
        if (!(d_friction.getValue() > 0.0 && d_frictionLag.getValue())) return 0.0;
        if (l_handler == NULL || this->getMechanicalStates().empty()) return 0.0;
        const core::VecCoordId x(m_xId.getId(this->getMechanicalStates()[0]).getIndex());
        double change = 0.0, largest = 0.0;
        for (const auto& pair : d_input.getValue()) {
            if (pair.first == nullptr || pair.second == nullptr) continue;
            const auto found = m_anchors.find(collisionalgorithm::ProximityKey::make(pair.first));
            if (found == m_anchors.end()) continue;
            const double normal = normalForce(pair.first, pair.second, x);
            change = std::max(change, std::abs(normal - found->second.normalForce));
            largest = std::max({largest, normal, found->second.normalForce});
            found->second.normalForce = normal;
        }
        return largest > 0.0 ? change / largest : 0.0;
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
    /// A pair at the beginning of the step: where the first proximity was, the point of the axis that it was closest to
    /// (a material point of the second body), the axis direction and the normal force of the barrier
    struct Anchor {
        type::Vec3 p0, q0, t0;
        type::Vec3 n0;  ///< from the axis to the first proximity (zero if it is on the axis)
        BaseProximity::SPtr second;
        double normalForce = 0.0;
    };

    struct KeyHash {
        std::size_t operator()(const collisionalgorithm::ProximityKey& key) const {
            return key.hash();
        }
    };

    /// Records the pairs on which the barrier acts, once per time step (at the first force computation of the step)
    void refreshAnchors(core::VecCoordId x) {
        const double time = this->getContext()->getTime();
        if (m_anchorsSet && time == m_anchorTime) return;
        m_anchors.clear();
        m_anchorTime = time;
        m_anchorsSet = true;
        for (const auto& pair : d_input.getValue()) {
            type::Vec3 t, r;
            if (!offset(pair.first, pair.second, x, t, r)) continue;
            const double s = d_clearance.getValue() - r.norm();
            const collisionalgorithm::ProximityKey key = collisionalgorithm::ProximityKey::make(pair.first);
            if (!key.valid()) {
                msg_warning() << "A pair has no key that lasts from one step to the next: no friction on it";
                continue;
            }
            const BarrierValue b = clampedLogBarrier(s, d_dhat.getValue(), d_floor.getValue() * d_dhat.getValue());
            Anchor anchor;
            anchor.p0 = pair.first->getPosition(x);
            anchor.q0 = pair.second->getPosition(x);
            anchor.t0 = t;
            const double distance = r.norm();
            if (distance > std::numeric_limits<double>::epsilon()) anchor.n0 = r / distance;
            anchor.second = pair.second->copy();
            anchor.normalForce = (s < d_dhat.getValue()) ? -d_kappa.getValue() * b.first : 0.0;
            m_anchors[key] = std::move(anchor);
        }
    }

    /// Smoothed Coulomb friction along the axis (see the class): force, stiffness and potential of every anchored pair
    void addFriction(core::MultiVecDerivId fId, core::VecCoordId x) {
        refreshAnchors(x);
        const double mu = d_friction.getValue();
        const double velocity = d_frictionVelocityEps.getValue();
        const double eps = velocity > 0.0 ? velocity * this->getContext()->getDt() : d_frictionEps.getValue();
        const bool tangent = d_frictionDirection.getValue() == "tangent";
        double axial = 0.0;
        int sliding = 0;
        for (const auto& pair : d_input.getValue()) {
            if (pair.first == nullptr || pair.second == nullptr) continue;
            const auto found = m_anchors.find(collisionalgorithm::ProximityKey::make(pair.first));
            if (found == m_anchors.end()) continue;
            const Anchor& anchor = found->second;
            const double normal =
                d_frictionLag.getValue() ? anchor.normalForce : normalForce(pair.first, pair.second, x);
            if (!(normal > 0.0)) continue;
            const type::Vec3 change =
                (pair.first->getPosition(x) - anchor.second->getPosition(x)) - (anchor.p0 - anchor.q0);
            const bool plane = tangent && anchor.n0.norm2() > 0.0;
            const type::Vec3 slip = change - anchor.n0 * dot(change, anchor.n0);  // in the plane tangent to the wall
            const double u = dot(change, anchor.t0), y = plane ? slip.norm() : std::abs(u);
            double value, first, second;  // of the smoothed norm of the slip
            if (y < eps) {
                value = y * y / eps - y * y * y / (3.0 * eps * eps);
                first = 2.0 * y / eps - y * y / (eps * eps);
                second = 2.0 / eps - 2.0 * y / (eps * eps);
            } else {
                value = y - eps / 3.0;
                first = 1.0;
                second = 0.0;
            }
            const double scale = mu * normal;
            m_energy += scale * value;
            type::Vec3 e;  // direction of a slip in the tangent plane
            if (plane && y > 0.0) e = slip / y;
            const type::Vec3 force = plane ? e * (-scale * first)  // on the first proximity
                                           : anchor.t0 * (-scale * first * (u >= 0.0 ? 1.0 : -1.0));
            axial += dot(force, anchor.t0);
            if (first > 0.0) sliding++;

            Term term;
            fillJacobian(*pair.first, *anchor.second, term);
            sortDofs(term);
            const double around = y > 0.0 ? first / y : 2.0 / eps;  // stiffness across the slip, in the plane
            for (unsigned i = 0; i < 3; i++)
                for (unsigned j = 0; j < 3; j++) {
                    if (plane) {
                        const double projector = (i == j ? 1.0 : 0.0) - anchor.n0[i] * anchor.n0[j];
                        term.hessian[i][j] = scale * (second * e[i] * e[j] + around * (projector - e[i] * e[j]));
                    } else {
                        term.hessian[i][j] = scale * second * anchor.t0[i] * anchor.t0[j];
                    }
                }
            for (const Dof& dof : term.dofs) addToState(fId, dof, project(dof, force));
            m_terms.push_back(std::move(term));
        }
        d_axialForce.setValue(axial);
        d_numSliding.setValue(sliding);
    }

    /// Force of the barrier on a pair at the positions x (0 if the pair is not in its range)
    double normalForce(const BaseProximity::SPtr& first, const BaseProximity::SPtr& second, core::VecCoordId x) const {
        type::Vec3 t, r;
        if (!offset(first, second, x, t, r)) return 0.0;
        const double s = d_clearance.getValue() - r.norm();
        if (s >= d_dhat.getValue()) return 0.0;
        return -d_kappa.getValue() *
               clampedLogBarrier(s, d_dhat.getValue(), d_floor.getValue() * d_dhat.getValue()).first;
    }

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

    /// Axis direction t at the second proximity, and offset r of the first one from the axis, normal to t
    bool offset(const BaseProximity::SPtr& first, const BaseProximity::SPtr& second, core::VecCoordId x, type::Vec3& t,
                type::Vec3& r) const {
        if (first == nullptr || second == nullptr) return false;
        const ConstraintProximity::SPtr cp = l_handler->createConstraintProximity(second);
        if (cp == nullptr) return false;
        t = cp->getNormal().normalized();
        r = first->getPosition(x) - second->getPosition(x);
        r -= t * dot(r, t);
        return true;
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

    std::unordered_map<collisionalgorithm::ProximityKey, Anchor, KeyHash> m_anchors;
    double m_anchorTime = 0.0;
    bool m_anchorsSet = false;
    std::vector<Term> m_terms;  ///< pairs on which the barrier acts, at the last force computation
    double m_energy = 0.0;
    core::ConstMultiVecCoordId m_xId = core::ConstMultiVecCoordId(core::vec_id::read_access::position);
};

}  // namespace sofa::constraintgeometry
