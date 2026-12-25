#pragma once

#include <ConstraintGeometry/forcefield/BaseBarrierForceField.h>

#include <algorithm>
#include <limits>

namespace sofa::constraintgeometry {

/*!
 * \brief The BarrierContactForceField class
 * Keeps the first proximity of each pair on the free side of the surface of the second one with the barrier of IPC
 * instead of a constraint: with n the unit normal of the free side, the gap is
 * s = n . (p_first - p_second) - contactDistance and the energy is kappa * b(s) (see clampedLogBarrier).  No force
 * while s >= dhat.  No friction.
 *
 * n is the opposite of the normal of `handler`, as in ContactDirection: the free side of a triangle is the one from
 * which its vertices turn counterclockwise.  The gap is signed: a pair that has crossed is pushed back, where the
 * distance alone would push it further.  It is measured along the normal of the surface, so beyond the border of an
 * open surface, or near a sharp edge, it is smaller than the distance.
 *
 * The normal and the two proximities are those of the last detection: for these the gap is linear in the positions, and
 * the force and the stiffness are exact.  The variation of the normal when the surface turns is neglected.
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
    /// Unit normal n of the free side at the second proximity, and signed gap s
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
        s = dot(first->getPosition(x) - second->getPosition(x), n) - d_contactDistance.getValue();
        return true;
    }
};

}  // namespace sofa::constraintgeometry
