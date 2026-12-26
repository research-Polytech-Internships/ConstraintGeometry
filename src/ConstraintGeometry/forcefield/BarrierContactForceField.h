#pragma once

#include <CollisionAlgorithm/BaseGeometry.h>
#include <CollisionAlgorithm/elements/TriangleElement.h>
#include <CollisionAlgorithm/operations/TimeOfImpact.h>
#include <ConstraintGeometry/forcefield/BaseBarrierForceField.h>

#include <algorithm>
#include <limits>

namespace sofa::constraintgeometry {

/*!
 * \brief The BarrierContactForceField class
 * Keeps the first proximity of each pair on the free side of the surface of the second one with the barrier of IPC
 * instead of a constraint: the energy is kappa * b(s) (see clampedLogBarrier), with s the gap.  No force while s >=
 * dhat.  `friction` adds a smoothed Coulomb force in the plane tangent to the surface (see BaseBarrierForceField).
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
 * The steps of the solver are limited (see BaseStepLimiter) in two ways.  The pairs of the last detection give an
 * estimate to first order.  Alone, it lets a fast body go through the surface when no pair was found, when it meets
 * another part of the surface than that of its pair, or when it crosses both faces of a thin wall at once.  With the
 * links `from` and `dest` (those of the detection), a continuous collision detection of the whole geometry against the
 * whole surface adds what is missing: the surface must be made of triangles, whose vertices turn counterclockwise seen
 * from the free side.  The first body must be made of points, edges or Hermite curves.
 *
 * Limits:
 * - The continuous detection moves the vertices on straight lines.  A point carried by a frame that turns by an angle a
 *   during an iteration leaves that line by about a^2 / 2 times its distance to the frame: with 50 mm and 0.35 rad, 3
 *   mm, it can go through a wall of 1 mm.  The points at the centres of frames (a Cosserat rod) do move straight.
 * - The detection must run again at every iteration (`updateDetection` of the scheme, the default), else the pairs near
 *   which a fast body stops are not known and Newton does not converge.  If the surface moves, its broad phase must
 *   follow it (`isStatic` false).
 * - A point that passes under the border of an open surface counts as crossed: its gap jumps from positive to negative,
 *   so IncrementalPotentialIntegrationScheme refuses the step, and everything it integrates stops.  A smaller
 *   `distance` of the detection, still larger than contactDistance + dhat, ignores such pairs.
 * - Every pair adds its own barrier.  With one pair per point (ClosestProximityAlgorithm), a point in a concave corner
 *   sees one face at a time, and the Newton iterations may not converge.
 *
 * See BaseBarrierForceField for the node, the states and the solvers.
 */
class SOFA_CONSTRAINTGEOMETRY_API BarrierContactForceField : public BaseBarrierForceField {
public:
    SOFA_CLASS(BarrierContactForceField, BaseBarrierForceField);

    typedef core::objectmodel::SingleLink<BarrierContactForceField, collisionalgorithm::BaseGeometry,
                                          BaseLink::FLAG_STRONGLINK | BaseLink::FLAG_STOREPATH>
        GeometryLink;

    Data<double> d_contactDistance;
    GeometryLink l_from, l_dest;

    BarrierContactForceField()
        : d_contactDistance(initData(&d_contactDistance, 0.0, "contactDistance",
                                     "Distance to the surface at which the gap is zero (radius of the first body)")),
          l_from(initLink("from",
                          "Geometry of the first body, as in the detection: with `dest`, the steps are "
                          "also limited by a continuous collision detection")),
          l_dest(initLink("dest", "Geometry of the surface, as in the detection")) {
    }

    void init() override {
        BaseBarrierForceField::init();
        if ((l_from == NULL) != (l_dest == NULL))
            msg_error() << "`from` and `dest` go together: no continuous collision detection with only one of them";
    }

    /// The geometries, in nodes below, are built by now
    void bwdInit() override {
        BaseBarrierForceField::bwdInit();
        if (l_from == NULL || l_dest == NULL) return;
        namespace ccd = collisionalgorithm::Operations::TimeOfImpact;
        const auto from = l_from->begin(), dest = l_dest->begin();
        if (!from->end() && ccd::sweptPoints(from->element()).empty())
            msg_error() << "`from` must be made of points, edges or Hermite curves: " << l_from->getPathName()
                        << " is not swept, and can go through the surface";
        if (!dest->end() && std::dynamic_pointer_cast<collisionalgorithm::TriangleElement>(dest->element()) == nullptr)
            msg_error() << "`dest` must be made of triangles: nothing is swept against " << l_dest->getPathName();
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
        if (d_friction.getValue() > 0.0 && ready()) addFriction(fId, positions(xId));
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
        if (l_from != NULL && l_dest != NULL) {
            const core::VecDerivId dx(dxId.getId(this->getMechanicalStates()[0]).getIndex());
            largest =
                std::min(largest, collisionalgorithm::Operations::TimeOfImpact::largestSafeStep(
                                      l_from.get(), l_dest.get(), dx, d_contactDistance.getValue(), keptFraction));
        }
        return largest;
    }

protected:
    bool contact(const BaseProximity::SPtr& first, const BaseProximity::SPtr& second, core::VecCoordId x,
                 Contact& c) const override {
        double s;
        if (!gap(first, second, x, c.normal, s)) return false;
        c.force = s < d_dhat.getValue() ? -d_kappa.getValue() * barrier(s).first : 0.0;
        return true;
    }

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
