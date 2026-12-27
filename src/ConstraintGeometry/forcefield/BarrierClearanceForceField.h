#pragma once

#include <ConstraintGeometry/forcefield/BaseBarrierForceField.h>

#include <algorithm>
#include <limits>
#include <string>
#include <vector>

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
 * Friction (see BaseBarrierForceField): along the axis, or in the plane tangent to the wall (normal to the offset at
 * the beginning of the step), along the axis and around it, with `frictionDirection` = "tangent".
 * See BaseBarrierForceField for the node, the states and the solvers.
 */
class SOFA_CONSTRAINTGEOMETRY_API BarrierClearanceForceField : public BaseBarrierForceField {
public:
    SOFA_CLASS(BarrierClearanceForceField, BaseBarrierForceField);

    Data<double> d_clearance;
    Data<double> d_axialForce;
    Data<std::string> d_frictionDirection;

    BarrierClearanceForceField()
        : d_clearance(initData(&d_clearance, 0.1, "clearance", "Largest distance of the point to the axis")),
          d_axialForce(initData(&d_axialForce, 0.0, "axialForce",
                                "OUTPUT: sum of the friction forces on the first proximities, along the axis")),
          d_frictionDirection(initData(&d_frictionDirection, std::string("axial"), "frictionDirection",
                                       "Slip that the friction opposes: along the axis (\"axial\") or in the plane "
                                       "tangent to the wall (\"tangent\")")) {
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
            beginStep(x);
            for (const auto& pair : d_input.getValue()) {
                type::Vec3 t, r;
                if (!offset(pair.first, pair.second, x, t, r)) continue;
                const double distance = r.norm();
                const double s = d_clearance.getValue() - distance;
                minGap = std::min(minGap, s);
                if (s >= d_dhat.getValue() || distance <= std::numeric_limits<double>::epsilon()) continue;

                const type::Vec3 n = r / distance;
                const BarrierValue b = barrier(s);
                const double kappa = stiffness();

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
        if (ready()) {
            addFriction(fId, positions(xId));
            double axial = 0.0;
            for (const Anchor& anchor : m_anchors) axial += dot(anchor.friction, anchor.t0);
            d_axialForce.setValue(axial);
        }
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

protected:
    std::vector<Contact> contacts(core::VecCoordId x) const override {
        std::vector<Contact> result;
        for (const auto& pair : d_input.getValue()) {
            Contact c;
            type::Vec3 r;
            if (!offset(pair.first, pair.second, x, c.axis, r)) continue;
            const double distance = r.norm(), s = d_clearance.getValue() - distance;
            c.first = pair.first;
            c.second = pair.second;
            c.normal = distance > std::numeric_limits<double>::epsilon() ? r / distance : type::Vec3();
            c.force = s < d_dhat.getValue() ? -stiffness() * barrier(s).first : 0.0;
            result.push_back(c);
        }
        return result;
    }

    bool frictionInPlane() const override {
        return d_frictionDirection.getValue() == "tangent";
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
};

}  // namespace sofa::constraintgeometry
