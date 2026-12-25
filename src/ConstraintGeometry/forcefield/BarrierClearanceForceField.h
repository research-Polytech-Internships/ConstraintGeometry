#pragma once

#include <CollisionAlgorithm/toolbox/ProximityKey.h>
#include <ConstraintGeometry/forcefield/BaseBarrierForceField.h>

#include <algorithm>
#include <limits>
#include <string>
#include <unordered_map>

namespace sofa::constraintgeometry {

/*!
 * \brief The BarrierClearanceForceField class
 * Keeps the first proximity of each pair within `clearance` of an axis through the second one (a rod inside a tube,
 * with radial play) with the barrier of IPC instead of a constraint: with s = clearance - distance to the axis, the
 * energy is kappa * b(s) (see clampedLogBarrier).  No force while s >= dhat.
 *
 * The stiffness is that of the barrier on the circle, which is positive; the terms that come from the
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
 * See BaseBarrierForceField for the node, the states and the solvers.
 */
class SOFA_CONSTRAINTGEOMETRY_API BarrierClearanceForceField : public BaseBarrierForceField {
public:
    SOFA_CLASS(BarrierClearanceForceField, BaseBarrierForceField);

    Data<double> d_clearance;
    Data<double> d_friction;
    Data<double> d_frictionEps;
    Data<bool> d_frictionLag;
    Data<double> d_axialForce;
    Data<int> d_numSliding;
    Data<std::string> d_frictionDirection;
    Data<double> d_frictionVelocityEps;

    BarrierClearanceForceField()
        : d_clearance(initData(&d_clearance, 0.1, "clearance", "Largest distance of the point to the axis")),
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
        BaseBarrierForceField::init();
        if (!(d_dhat.getValue() <= d_clearance.getValue())) msg_error() << "dhat must not be larger than clearance";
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

        if (ready()) {
            const core::VecCoordId x = positions(xId);
            for (const auto& pair : d_input.getValue()) {
                type::Vec3 t, r;
                if (!offset(pair.first, pair.second, x, t, r)) continue;
                const double distance = r.norm();
                const double s = d_clearance.getValue() - distance;
                minGap = std::min(minGap, s);
                if (s >= d_dhat.getValue() || distance <= std::numeric_limits<double>::epsilon()) continue;

                const type::Vec3 n = r / distance;
                const BarrierValue b = barrier(s);
                const double kappa = d_kappa.getValue();

                Term term;
                m_energy += kappa * b.value;
                const type::Vec3 force = n * (kappa * b.first);  // b' < 0: towards the axis
                for (unsigned i = 0; i < 3; i++)
                    for (unsigned j = 0; j < 3; j++) {
                        const double across = (i == j ? 1.0 : 0.0) - t[i] * t[j] - n[i] * n[j];
                        term.hessian[i][j] = kappa * (b.second * n[i] * n[j] - b.first / distance * across);
                    }
                addTerm(fId, *pair.first, *pair.second, force, std::move(term));
            }
        }
        d_minGap.setValue(minGap);
        d_numActive.setValue(static_cast<int>(m_terms.size()));
        if (d_friction.getValue() > 0.0 && ready()) addFriction(fId, positions(xId));
    }

    double largestStep(core::ConstMultiVecDerivId dxId, double keptFraction) const override {
        double largest = 1.0;
        if (!ready()) return largest;
        const core::VecCoordId x = positions(m_xId);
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
        if (!ready()) return 0.0;
        const core::VecCoordId x = positions(m_xId);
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
            const BarrierValue b = barrier(s);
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
            addTerm(fId, *pair.first, *anchor.second, force, std::move(term));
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
        return -d_kappa.getValue() * barrier(s).first;
    }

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

    std::unordered_map<collisionalgorithm::ProximityKey, Anchor, KeyHash> m_anchors;
    double m_anchorTime = 0.0;
    bool m_anchorsSet = false;
};

}  // namespace sofa::constraintgeometry
