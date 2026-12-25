#pragma once

#include <ConstraintGeometry/forcefield/BaseBarrierForceField.h>

#include <algorithm>
#include <limits>

namespace sofa::constraintgeometry {

/*!
 * \brief The BarrierContactForceField class
 * Keeps the first proximity of each pair on the free side of the surface of the second one with the barrier of IPC
 * instead of a constraint: the energy is kappa * b(s) (see clampedLogBarrier), with s the gap.  No force while s >=
 * dhat. No friction.
 *
 * The gap is measured as ContactDirection does, except in the very plane of a face, beside it, which is on the free
 * side here.  On the free side, it is the distance between the two proximities minus contactDistance, and the force
 * follows the line between them.  On the other side, the pair has crossed: the distance is counted negative along the
 * normal of the surface, so that the pair is pushed back.  The free side is the one opposite to the normal of
 * `handler`: for a triangle, the side from which its vertices turn counterclockwise.
 *
 * The force is minus the gradient of the energy for the pairs of the last detection.  The stiffness keeps only the
 * curvature of the barrier along the line, which is positive (Gauss-Newton): it neglects the change of direction of the
 * line and, for frames, the variation of the Jacobians.
 *
 * Limits:
 * - A point that passes under the border of an open surface counts as crossed: its gap jumps from positive to negative,
 *   so IncrementalPotentialIntegrationScheme refuses the step, and everything it integrates stops.  A smaller
 *   `distance` of the detection ignores such pairs, but only the pairs found by the detection are filtered: this
 *   distance must stay larger than contactDistance + dhat plus the motion of a step, otherwise a fast body goes through
 *   the surface.
 * - Every pair adds its own barrier.  With one pair per point (ClosestProximityAlgorithm), a point in a concave corner
 *   sees one face at a time, and the Newton iterations may not converge.
 *
 * See BaseBarrierForceField for the node, the states and the solvers.
 */
class SOFA_CONSTRAINTGEOMETRY_API BarrierContactForceField : public BaseBarrierForceField {
public:
    SOFA_CLASS(BarrierContactForceField, BaseBarrierForceField);

    Data<double> d_contactDistance;

    BarrierContactForceField()
        : d_contactDistance(initData(&d_contactDistance, 0.0, "contactDistance",
                                     "Distance to the surface at which the gap is zero (radius of the first body)")) {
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
                type::Vec3 n;
                double s;
                if (!gap(pair.first, pair.second, x, n, s)) continue;
                minGap = std::min(minGap, s);
                if (s >= d_dhat.getValue()) continue;

                const BarrierValue b = barrier(s);
                const double kappa = d_kappa.getValue();
                m_energy += kappa * b.value;
                Term term;
                for (unsigned i = 0; i < 3; i++)
                    for (unsigned j = 0; j < 3; j++) term.hessian[i][j] = kappa * b.second * n[i] * n[j];
                addTerm(fId, *pair.first, *pair.second, n * (-kappa * b.first), std::move(term));  // b' < 0
            }
        }
        d_minGap.setValue(minGap);
        d_numActive.setValue(static_cast<int>(m_terms.size()));
    }

    double largestStep(core::ConstMultiVecDerivId dxId, double keptFraction) const override {
        double largest = 1.0;
        if (!ready()) return largest;
        const core::VecCoordId x = positions(m_xId);
        for (const auto& pair : d_input.getValue()) {
            type::Vec3 n;
            double s;
            if (!gap(pair.first, pair.second, x, n, s) || !(s > 0.0)) continue;
            Term term;
            fillJacobian(*pair.first, *pair.second, term);
            const double change = dot(relativeDisplacement(term, dxId), n);
            const double room = (1.0 - keptFraction) * s;
            if (change < -room) largest = std::min(largest, room / -change);
        }
        return largest;
    }

protected:
    /// Gap s of a pair, and its gradient n with respect to p_first - p_second: a unit vector
    bool gap(const BaseProximity::SPtr& first, const BaseProximity::SPtr& second, core::VecCoordId x, type::Vec3& n,
             double& s) const {
        if (first == nullptr || second == nullptr) return false;
        const ConstraintProximity::SPtr cp = l_handler->createConstraintProximity(second);
        if (cp == nullptr) return false;
        n = -cp->getNormal();
        const double norm = n.norm();
        if (!(norm > std::numeric_limits<double>::epsilon())) {
            msg_warning() << "The surface has no normal at a pair: no barrier on it";
            return false;
        }
        n /= norm;
        const type::Vec3 delta = first->getPosition(x) - second->getPosition(x);
        const double distance = delta.norm();
        // a point beside a face, in its plane, has not crossed: the tolerance is for the round-off
        if (distance > std::numeric_limits<double>::epsilon() && dot(delta, n) > -1.0e-9 * distance)
            n = delta / distance;
        s = dot(delta, n) - d_contactDistance.getValue();
        return true;
    }
};

}  // namespace sofa::constraintgeometry
