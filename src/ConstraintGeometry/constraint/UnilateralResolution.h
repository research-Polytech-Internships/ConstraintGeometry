#pragma once

#include <ConstraintGeometry/BaseConstraint.h>
#include <ConstraintGeometry/directions/ContactDirection.h>
#include <sofa/core/behavior/ConstraintResolution.h>

#include <algorithm>
#include <cmath>
#include <limits>

namespace sofa {

namespace constraintgeometry {

/*!
 * \brief What is added to the violation of a normal line so that at most `maxRecovery` of the penetration present at
 * the start of the step is corrected in it (0 without a limit, or without that violation).  `approach` is the change of
 * the violation during the free motion (negative when the bodies come closer): it is always cancelled, otherwise a fast
 * contact would go through.
 */
inline double recoveryShift(double maxRecovery, double approach, int line, const double* dFree) {
    if (dFree == nullptr || !(maxRecovery < std::numeric_limits<double>::max())) return 0.0;
    return std::max(0.0, -maxRecovery - (dFree[line] - approach));
}

/*!
 * \brief The UnilateralConstraintResolution class solves unilateral constraints
 *
 * `m_compliance` > 0 makes the contact soft: it settles where the violation is -compliance * force.  The solver's
 * matrix is not changed.  `m_maxRecovery` bounds the correction of an already present penetration (see recoveryShift).
 */
class UnilateralConstraintResolution : public sofa::core::behavior::ConstraintResolution {
public:
    /*!
     * \brief UnilateralConstraintResolution Constructor
     * \param m : double, maxForce value
     */
    UnilateralConstraintResolution(double m = std::numeric_limits<double>::max())
        : sofa::core::behavior::ConstraintResolution(1), m_maxForce(m) {
    }

    /*!
     * \brief resolution : updates and keeps the force applied on 'line'
     * in the interval [0, maxForce]
     * \param line
     * \param w
     * \param d
     * \param force
     */
    virtual void resolution(int line, double** w, double* d, double* force, double* dFree) override {
        const double denom = w[line][line] + m_compliance;
        if (std::abs(denom) <= std::numeric_limits<double>::epsilon()) return;

        force[line] -=
            (d[line] + m_compliance * force[line] + recoveryShift(m_maxRecovery, m_approach, line, dFree)) / denom;

        if (force[line] > m_maxForce)
            force[line] = m_maxForce;
        else if (force[line] < 0)
            force[line] = 0.0;
    }

    double m_maxForce;
    double m_compliance = 0.0;
    double m_maxRecovery = std::numeric_limits<double>::max();
    double m_approach = 0.0;  ///< see recoveryShift
};

/*!
 * \brief The UnilateralFrictionResolution class
 * Solves unilateral friction constraints
 *
 * The normal line is solved first (with the compliance and the recovery limit of the contact without friction), then
 * the two tangential ones.  By default these are solved one after the other and then bounded; with `m_block` they are
 * solved together, on the disk |ft| <= mu * normal force in the metric of their 2x2 block, so that a sliding contact
 * slips exactly against its friction force (maximal dissipation) however anisotropic the block is.
 */
class UnilateralFrictionResolution : public sofa::core::behavior::ConstraintResolution {
public:
    /// `cone`: false (default) bounds each tangential force by mu * normal force separately (a pyramid, up to sqrt(2)
    /// times too much in the diagonal directions); true projects the tangential force on the Coulomb cone
    /// |ft| <= mu * normal force.
    UnilateralFrictionResolution(double f, double m0 = std::numeric_limits<double>::max(),
                                 double m1 = std::numeric_limits<double>::max(),
                                 double m2 = std::numeric_limits<double>::max(), bool cone = false)
        : sofa::core::behavior::ConstraintResolution(3),
          m_maxForce0(m0),
          m_maxForce1(m1),
          m_maxForce2(m2),
          m_friction(f),
          m_cone(cone) {
    }

    virtual void resolution(int line, double** w, double* d, double* force, double* dFree) override {
        constexpr double epsilon = std::numeric_limits<double>::epsilon();

        // we solve the first constraint as if there was no friction
        const double w00 = w[line][line] + m_compliance;
        if (std::abs(w00) <= epsilon) return;

        const double inv0 = 1.0 / w00;
        const double corr0 = -inv0 * (d[line + 0] + m_compliance * force[line + 0] +
                                      recoveryShift(m_maxRecovery, m_approach, line, dFree));
        force[line + 0] += corr0;

        // we check unilateral conditions
        if (force[line + 0] < 0) {
            force[line + 0] = 0.0;
            force[line + 1] = 0.0;
            force[line + 2] = 0.0;
            return;
        }

        // we clamp the force is needed
        if (force[line + 0] > m_maxForce0) force[line + 0] = m_maxForce0;

        const double slip_force = force[line + 0] * m_friction;
        if (m_block && solveTangentBlock(line, w, d, force, corr0, slip_force)) {
            boundTangentialForces(line, force);
            return;
        }

        // now we compute tangential forces
        double corr1 = 0.0;
        if (std::abs(w[line + 1][line + 1]) > epsilon) {
            d[line + 1] += w[line + 1][line + 0] * corr0;
            corr1 = -d[line + 1] / w[line + 1][line + 1];
            force[line + 1] += corr1;
        }

        if (std::abs(w[line + 2][line + 2]) > epsilon) {
            d[line + 2] += w[line + 2][line + 0] * corr0 + w[line + 2][line + 1] * corr1;
            const double corr2 = -d[line + 2] / w[line + 2][line + 2];
            force[line + 2] += corr2;
        }

        if (m_cone) {
            const double tangential = std::sqrt(force[line + 1] * force[line + 1] + force[line + 2] * force[line + 2]);
            if (tangential > slip_force) {
                const double scale = (tangential > 0.0) ? slip_force / tangential : 0.0;
                force[line + 1] *= scale;
                force[line + 2] *= scale;
            }
        } else {
            if (force[line + 1] > slip_force)
                force[line + 1] = slip_force;
            else if (force[line + 1] < -slip_force)
                force[line + 1] = -slip_force;

            if (force[line + 2] > slip_force)
                force[line + 2] = slip_force;
            else if (force[line + 2] < -slip_force)
                force[line + 2] = -slip_force;
        }

        boundTangentialForces(line, force);
    }

    /*!
     * \brief The tangential force that minimises 1/2 f.A f + b.f on the disk |f| <= radius, A being the tangential
     * block of w and b the tangential violation without that force.  Inside the disk the contact sticks; on its edge,
     * (A + s I) f = -b with s > 0: the slip A f + b is -s f.
     * \return false, leaving the forces unchanged, if the block is not positive definite
     */
    static bool solveTangentBlock(int line, double** w, const double* d, double* force, double normalCorrection,
                                  double radius) {
        const int l1 = line + 1, l2 = line + 2;
        const double a11 = w[l1][l1], a22 = w[l2][l2], a12 = 0.5 * (w[l1][l2] + w[l2][l1]);
        const double mean = 0.5 * (a11 + a22), half = std::hypot(0.5 * (a11 - a22), a12);
        const double high = mean + half, low = mean - half;
        if (!(low > 1.0e-12 * high)) return false;

        const double b1 = d[l1] + w[l1][line] * normalCorrection - (a11 * force[l1] + a12 * force[l2]);
        const double b2 = d[l2] + w[l2][line] * normalCorrection - (a12 * force[l1] + a22 * force[l2]);

        // eigenvectors: (c, s) for the high eigenvalue, (-s, c) for the low one
        const double angle = 0.5 * std::atan2(2.0 * a12, a11 - a22), c = std::cos(angle), s = std::sin(angle);
        const double e1 = c * b1 + s * b2, e2 = -s * b1 + c * b2;

        double shift = 0.0;
        double f1 = -e1 / high, f2 = -e2 / low;
        double norm = std::hypot(f1, f2);
        if (norm > radius) {
            if (radius > 0.0) {
                // Newton on 1/|f(shift)| = 1/radius, which is concave and increasing: it converges from below
                for (unsigned i = 0; i < 50 && norm > radius * (1.0 + 1.0e-12); i++) {
                    const double derivative = f1 * f1 / (high + shift) + f2 * f2 / (low + shift);
                    shift += (norm - radius) / radius * norm * norm / derivative;
                    f1 = -e1 / (high + shift);
                    f2 = -e2 / (low + shift);
                    norm = std::hypot(f1, f2);
                }
                const double scale = norm > radius ? radius / norm : 1.0;
                f1 *= scale;
                f2 *= scale;
            } else {
                f1 = f2 = 0.0;
            }
        }
        force[l1] = c * f1 - s * f2;
        force[l2] = s * f1 + c * f2;
        return true;
    }

    void boundTangentialForces(int line, double* force) const {
        force[line + 1] = std::max(-m_maxForce1, std::min(m_maxForce1, force[line + 1]));
        force[line + 2] = std::max(-m_maxForce2, std::min(m_maxForce2, force[line + 2]));
    }

    double m_maxForce0, m_maxForce1, m_maxForce2;
    double m_friction;
    bool m_cone;
    bool m_block = false;
    double m_compliance = 0.0;
    double m_maxRecovery = std::numeric_limits<double>::max();
    double m_approach = 0.0;  ///< see recoveryShift
};

}  // namespace constraintgeometry

}  // namespace sofa
