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
#include <map>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

namespace sofa::constraintgeometry {

/*!
 * \brief The BaseBarrierForceField class
 * What the barriers between the two proximities of a pair have in common: the parameters of the barrier, the friction,
 * and the way from a force and a stiffness in space to the degrees of freedom of the proximities (points or rigid
 * frames), through their Jacobian rows.  A subclass measures the gap of a pair (`contact`), and gives the force and the
 * stiffness to `addTerm`.
 *
 * Friction (`friction` = mu > 0): a smoothed Coulomb force.  At the first force computation of every time step each
 * pair is recorded: its two proximities, kept as material points of the two bodies.  The slip of the step is the change
 * of their offset, in the plane tangent to the contact at the beginning of the step (or along the axis only, see
 * BarrierClearanceForceField).  A contact that runs along an element without any motion of the bodies is not a slip.
 * The friction force is mu times the normal force of the barrier times a function of the slip that is quadratic below
 * `frictionEps` and constant above it (no jump at zero slip, positive Hessian).
 * - With `frictionLag`, the pairs and the normal forces are those of the beginning of the step, as in IPC: the friction
 *   is the gradient of an energy.  IncrementalPotentialIntegrationScheme can set the normal forces again within the
 *   step (`frictionIterations`).
 * - Without it, the pairs and the normal forces are those of the position tried.  The variation of the normal force is
 *   left out of the stiffness, which stays symmetric: the iteration is a fixed point in the normal force, which
 *   converges at a rate of the order of mu.
 * The pairs are matched with those of the beginning of the step by their first proximity (ProximityKey, then the
 * nearest).  A pair that the detection did not see at the beginning of the step has no friction until the next one: the
 * distance of the detection must be larger than the motion in a step.
 * `frictionVelocityEps` > 0 sets the smoothing as a velocity (`frictionEps` = that velocity times the time step).
 * A body held by the friction still creeps, by less than `frictionEps` per step.
 * The slip is that of the proximities: the rotation of a rod about itself, or the rolling of a ball, is not seen.
 * The friction needs a solver that computes the force several times per step (IncrementalPotentialIntegrationScheme, a
 * Newton-Raphson scheme): in the single computation of EulerImplicitIntegrationScheme the slip is zero, and the
 * friction is only a viscous resistance, without any bound (a warning says so).
 *
 * Stiffness: `kappa` is a constant of the scene, which depends on its units and loads.  Too low, the contacts are
 * carried at gaps so small that the steps are cut and the iterations stall; too high, the iterations need more
 * halvings.  With `targetGap` > 0 it is only the first value: at the beginning of each step, the stiffness is set so
 * that the force of the smallest gap at the end of the previous step would be reached at the gap `targetGap` * dhat. It
 * is constant during a step (the energy that the scheme minimises does not change), is at most halved or multiplied by
 * 100 from one to the next, and stays as it is while the smallest gap is between the middles of [0, targetGap] and of
 * [targetGap, 1] in units of dhat: a contact at rest does not move.  The gap of a step that has not converged says
 * little of the load: such steps bring the stiffness to 1e4 times that of the last step that has, at most.
 * Only IncrementalPotentialIntegrationScheme tells which steps have converged: with another scheme nothing bounds the
 * stiffness when a body goes through.  `currentKappa` gives its value.  A change moves the contacts by a fraction of
 * dhat.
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
    Data<double> d_targetGap;
    Data<double> d_currentKappa;
    Data<double> d_floor;
    Data<double> d_minGap;
    Data<int> d_numActive;
    Data<double> d_friction;
    Data<double> d_frictionEps;
    Data<bool> d_frictionLag;
    Data<double> d_frictionVelocityEps;
    Data<int> d_numSliding;
    Data<type::Vec3> d_frictionForce;

    BaseBarrierForceField()
        : d_input(initData(&d_input, "input", "Link to detection output")),
          l_handler(initLink(
              "handler", "link to the normal handler of the second proximity (axis of a tube, normal of a surface)")),
          d_dhat(initData(&d_dhat, 0.01, "dhat", "The barrier acts when the gap is below dhat")),
          d_kappa(initData(&d_kappa, 1.0e6, "kappa",
                           "Stiffness of the barrier (depends on the units and the loads: check minGap)")),
          d_targetGap(initData(&d_targetGap, 0.0, "targetGap",
                               "If positive, the stiffness is adapted at each step so that the smallest gap comes near "
                               "this fraction of dhat (0.5 for instance); kappa is then its first value")),
          d_currentKappa(
              initData(&d_currentKappa, 0.0, "currentKappa", "OUTPUT: stiffness of the barrier in this step")),
          d_floor(initData(&d_floor, 0.1, "floor",
                           "Fraction of dhat under which the barrier is continued by its second-order expansion")),
          d_minGap(initData(&d_minGap, 0.0, "minGap",
                            "OUTPUT: smallest gap at the last force computation (negative: crossed)")),
          d_numActive(initData(&d_numActive, 0, "numActive", "OUTPUT: pairs on which the barrier acts")),
          d_friction(initData(&d_friction, 0.0, "friction", "Coefficient of Coulomb friction (0: none)")),
          d_frictionEps(initData(&d_frictionEps, 1.0e-3, "frictionEps",
                                 "Slip over a step under which the friction is smoothed (length unit of the scene)")),
          d_frictionLag(
              initData(&d_frictionLag, false, "frictionLag",
                       "Friction on the normal force of the beginning of the step (as IPC does, one fixed-point "
                       "iteration per step), not on the force at the position tried")),
          d_frictionVelocityEps(initData(&d_frictionVelocityEps, 0.0, "frictionVelocityEps",
                                         "If positive, the friction is smoothed under this slip velocity (frictionEps "
                                         "is then this velocity times the time step)")),
          d_numSliding(
              initData(&d_numSliding, 0, "numSliding", "OUTPUT: pairs with a friction force (last computation)")),
          d_frictionForce(initData(&d_frictionForce, "frictionForce",
                                   "OUTPUT: sum of the friction forces on the first proximities")) {
    }

    void init() override {
        core::behavior::BaseForceField::init();
        if (l_handler == NULL) msg_error() << "Cannot find the normal handler of the second proximity";
        if (this->getMechanicalStates().empty()) msg_error() << "mechanicalStates must list the states of the pairs";
        if (!(d_dhat.getValue() > 0.0)) msg_error() << "dhat must be positive";
        if (!(d_floor.getValue() > 0.0 && d_floor.getValue() < 1.0)) msg_error() << "floor must be in (0, 1)";
        if (!(d_targetGap.getValue() >= 0.0 && d_targetGap.getValue() < 1.0))
            msg_error() << "targetGap must be in [0, 1): the stiffness stays constant";
        else if (d_targetGap.getValue() > 0.0 && !(d_targetGap.getValue() > d_floor.getValue()))
            msg_warning() << "targetGap is not above floor, where the barrier is no more that of IPC";
        m_solvedKappa = d_kappa.getValue();
        d_currentKappa.setValue(d_kappa.getValue());
        if (d_friction.getValue() < 0.0) msg_error() << "friction must not be negative";
        if (d_friction.getValue() > 0.0 && !(slipEps() > 0.0))
            msg_error() << "frictionEps (or frictionVelocityEps) must be positive";
    }

    void reset() override {
        core::behavior::BaseForceField::reset();
        clearAnchors();
        m_stepSet = false;
        m_converged = true;
        m_solvedKappa = d_kappa.getValue();
        d_currentKappa.setValue(d_kappa.getValue());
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

    void endStep(bool converged) override {
        m_converged = converged;
        if (converged) m_solvedKappa = stiffness();
    }

    double updateLaggedForces() override {
        if (!(d_friction.getValue() > 0.0 && d_frictionLag.getValue()) || !ready()) return 0.0;
        const core::VecCoordId x = positions(m_xId);
        std::vector<double> forces(m_anchors.size(), 0.0);
        for (const Contact& c : contacts(x)) {
            const std::size_t i = findAnchor(c.first, c.second, x);
            if (i < m_anchors.size()) forces[i] += c.force;
        }
        double change = 0.0, largest = 0.0;
        for (std::size_t i = 0; i < m_anchors.size(); i++) {
            change = std::max(change, std::abs(forces[i] - m_anchors[i].normalForce));
            largest = std::max({largest, std::abs(forces[i]), std::abs(m_anchors[i].normalForce)});
            m_anchors[i].normalForce = forces[i];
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

    /// What the friction needs to know of a pair at some positions
    struct Contact {
        BaseProximity::SPtr first, second;
        type::Vec3 normal;  ///< of the wall, a unit vector (zero: no tangent plane, the slip is counted along the axis)
        type::Vec3 axis;    ///< direction of the slip when it is not counted in the tangent plane
        /// of the barrier, along the normal (0 out of its range; negative for what several contacts count twice)
        double force = 0.0;
    };

    /// A pair at the beginning of the step: its proximities (material points of the two bodies) and their positions
    struct Anchor {
        BaseProximity::SPtr first, second;
        type::Vec3 p0, q0, n0, t0;
        double normalForce = 0.0;
        type::Vec3 friction;  ///< OUTPUT of addFriction: force on the first proximity
    };

    /// The contacts of the pairs of the last detection
    virtual std::vector<Contact> contacts(core::VecCoordId x) const = 0;

    /// The friction opposes the whole slip in the tangent plane, not only its part along the axis
    virtual bool frictionInPlane() const {
        return true;
    }

    /// Slip over a step under which the friction is smoothed
    double slipEps() const {
        const double velocity = d_frictionVelocityEps.getValue();
        return velocity > 0.0 ? velocity * this->getContext()->getDt() : d_frictionEps.getValue();
    }

    /// Stiffness of the barrier in this step
    double stiffness() const {
        return d_targetGap.getValue() > 0.0 ? d_currentKappa.getValue() : d_kappa.getValue();
    }

    /// To call first at every force computation: does what has to be done once per step
    void beginStep(core::VecCoordId x) {
        // before the stiffness changes: the friction keeps the normal forces that carried the contacts
        if (d_friction.getValue() > 0.0)
            refreshAnchors(x);
        else
            clearAnchors();
        const double time = this->getContext()->getTime();
        if (m_stepSet && time == m_stepTime) return;
        if (m_stepSet) adaptStiffness();
        m_stepSet = true;
        m_stepTime = time;
        if (!(d_targetGap.getValue() > 0.0)) d_currentKappa.setValue(d_kappa.getValue());
    }

    /// Sets the stiffness from the smallest gap of the last force computation (see `targetGap` in the class)
    void adaptStiffness() {
        const double target = d_targetGap.getValue(), gap = d_minGap.getValue() / d_dhat.getValue();
        if (!(target > 0.0 && target < 1.0) || !(gap < 1.0)) return;  // nothing touches: nothing is known of the load
        if (gap >= 0.5 * target && gap <= 0.5 * (1.0 + target)) return;
        const double ratio = barrier(d_minGap.getValue()).first / barrier(target * d_dhat.getValue()).first;
        const double kappa = d_currentKappa.getValue() * std::min(100.0, std::max(0.5, ratio));
        d_currentKappa.setValue(m_converged ? kappa : std::min(kappa, 1.0e4 * m_solvedKappa));
    }

    void clearAnchors() {
        m_anchors.clear();
        m_anchorsOf.clear();
        m_anchorsSet = false;
    }

    /// Records the pairs, once per time step (at the first force computation of the step)
    void refreshAnchors(core::VecCoordId x) {
        const double time = this->getContext()->getTime();
        if (m_anchorsSet && time == m_anchorTime) return;
        const bool touching = std::any_of(m_anchors.begin(), m_anchors.end(),
                                          [](const Anchor& anchor) { return anchor.normalForce > 0.0; });
        if (touching && m_frictionCalls == 1 && !m_singleCallWarned) {
            msg_warning() << "The friction was computed only once in a step.  If the scheme does not iterate "
                             "(EulerImplicitIntegrationScheme), it holds without any bound: use "
                             "IncrementalPotentialIntegrationScheme.  Nothing is wrong if the scheme iterates and the "
                             "bodies were already in equilibrium.  Reported once.";
            m_singleCallWarned = true;
        }
        m_frictionCalls = 0;
        clearAnchors();
        m_anchorTime = time;
        m_anchorsSet = true;
        for (const Contact& c : contacts(x)) {
            const collisionalgorithm::ProximityKey key = collisionalgorithm::ProximityKey::make(c.first);
            if (!key.valid()) {
                msg_warning() << "A pair has no key that lasts from one step to the next: no friction on it";
                continue;
            }
            Anchor anchor;
            anchor.first = c.first->copy();
            anchor.second = c.second->copy();
            anchor.p0 = c.first->getPosition(x);
            anchor.q0 = c.second->getPosition(x);
            anchor.n0 = c.normal;
            anchor.t0 = c.axis;
            anchor.normalForce = c.force;
            m_anchorsOf[key].push_back(m_anchors.size());
            m_anchors.push_back(std::move(anchor));
        }
    }

    /// Among the pairs of the beginning of the step on the same element and of the same kind (with a triangle, or with
    /// an edge), the one whose first proximity is the nearest, then, among those of the same sample, the one whose
    /// second proximity is (the number of anchors if there is none).  Between two edges, the pair with the same edge of
    /// the surface goes first: its points slide.
    std::size_t findAnchor(const BaseProximity::SPtr& first, const BaseProximity::SPtr& second,
                           core::VecCoordId x) const {
        std::size_t best = m_anchors.size();
        if (first == nullptr || second == nullptr) return best;
        const auto found = m_anchorsOf.find(collisionalgorithm::ProximityKey::make(first));
        if (found == m_anchorsOf.end()) return best;
        const collisionalgorithm::ProximityType kind = second->getProximityType();
        const auto edge = kind == collisionalgorithm::ProximityType::Edge
                              ? collisionalgorithm::ProximityKey::make(second)
                              : collisionalgorithm::ProximityKey();
        const type::Vec3 p = first->getPosition(x), q = second->getPosition(x);
        std::tuple<bool, double, double> nearest;
        for (const std::size_t i : found->second) {
            const Anchor& anchor = m_anchors[i];
            if (anchor.second->getProximityType() != kind) continue;
            const std::tuple<bool, double, double> far = {
                edge.valid() && !(edge == collisionalgorithm::ProximityKey::make(anchor.second)),
                (anchor.first->getPosition(x) - p).norm2(), (anchor.second->getPosition(x) - q).norm2()};
            if (best < m_anchors.size() && !(far < nearest)) continue;
            nearest = far;
            best = i;
        }
        return best;
    }

    /// Smoothed Coulomb friction (see the class), if there is a coefficient: force, stiffness and potential of the
    /// recorded pairs
    void addFriction(core::MultiVecDerivId fId, core::VecCoordId x) {
        ++m_frictionCalls;
        for (Anchor& anchor : m_anchors) anchor.friction = type::Vec3();
        int sliding = 0;
        if (d_frictionLag.getValue()) {
            for (Anchor& anchor : m_anchors) sliding += addFriction(fId, x, anchor, anchor.normalForce);
        } else if (!m_anchors.empty()) {
            for (const Contact& c : contacts(x)) {
                const std::size_t i = findAnchor(c.first, c.second, x);
                if (i < m_anchors.size()) sliding += addFriction(fId, x, m_anchors[i], c.force);
            }
        }
        type::Vec3 total;
        for (const Anchor& anchor : m_anchors) total += anchor.friction;
        d_numSliding.setValue(sliding);
        d_frictionForce.setValue(total);
    }

    /// Friction of one recorded pair under a normal force (negative: taken away from that of the other contacts of the
    /// same place); true if the pair slides
    bool addFriction(core::MultiVecDerivId fId, core::VecCoordId x, Anchor& anchor, double normal) {
        if (normal == 0.0) return false;
        const double eps = slipEps();
        const type::Vec3 change =
            (anchor.first->getPosition(x) - anchor.second->getPosition(x)) - (anchor.p0 - anchor.q0);
        const bool plane = frictionInPlane() && anchor.n0.norm2() > 0.0;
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
        const double scale = d_friction.getValue() * normal;
        m_energy += scale * value;
        type::Vec3 e;  // direction of a slip in the tangent plane
        if (plane && y > 0.0) e = slip / y;
        const type::Vec3 force = plane ? e * (-scale * first)  // on the first proximity
                                       : anchor.t0 * (-scale * first * (u >= 0.0 ? 1.0 : -1.0));

        Term term;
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
        addTerm(fId, *anchor.first, *anchor.second, force, std::move(term));
        anchor.friction += force;
        return first > 0.0 && normal > 0.0;
    }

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

    struct KeyHash {
        std::size_t operator()(const collisionalgorithm::ProximityKey& key) const {
            return key.hash();
        }
    };

    std::vector<Anchor> m_anchors;  ///< in the order of the pairs
    std::unordered_map<collisionalgorithm::ProximityKey, std::vector<std::size_t>, KeyHash> m_anchorsOf;
    double m_stepTime = 0.0;
    bool m_stepSet = false;
    bool m_converged = true;     // the last step
    double m_solvedKappa = 0.0;  // stiffness of the last step that has converged
    double m_anchorTime = 0.0;
    bool m_anchorsSet = false;
    unsigned m_frictionCalls = 0;  ///< since the pairs were recorded
    bool m_singleCallWarned = false;
    std::vector<Term> m_terms;  ///< pairs on which the barrier or the friction acts, at the last force computation
    double m_energy = 0.0;
    core::ConstMultiVecCoordId m_xId = core::ConstMultiVecCoordId(core::vec_id::read_access::position);
};

}  // namespace sofa::constraintgeometry
