#pragma once

#include <sofa/core/behavior/ConstraintResolution.h>

#include <algorithm>
#include <cmath>
#include <limits>

namespace sofa::constraintgeometry {

/*!
 * \brief Two lines of constraint, the transverse offset of a point from an axis, bounded in norm: |offset| <= radius
 * (a rod inside a tube, with radial play; frictionless).
 *
 * The force is zero while the point is inside the disk.  On its edge it points back to the axis:
 * force = -mu * offset with mu >= 0, and |offset| = radius.  With the two lines solved together, the circle is exact:
 * it is not replaced by a tangent plane chosen before the solve, which fails as soon as the correction of a step is
 * larger than the radius.  A radius of zero gives the two bilateral lines of a sliding constraint.
 *
 * With a friction coefficient mu > 0 there is a third line, along the axis: the slip of the point along it.  Its force
 * is the one that stops the slip (sticking), bounded by Coulomb's law |force| <= mu |normal force|, the normal force
 * being the norm of the force of the disk lines: none inside the disk, hence no friction either.  Friction along the
 * circumference of the section (the rod rolling on the wall) is not modelled.
 */
class ClearanceResolution : public sofa::core::behavior::ConstraintResolution {
public:
    explicit ClearanceResolution(double radius, double friction = 0.0)
        : sofa::core::behavior::ConstraintResolution(friction > 0.0 ? 3 : 2), m_radius(radius), m_friction(friction) {
    }

    /*!
     * \brief resolution : with the other forces fixed, the offset is r(f) = r0 + W f on the two lines
     * \param line first of the two lines
     * \param w compliance matrix
     * \param d offset with the current forces
     * \param force
     */
    void resolution(int line, double** w, double* d, double* force, double* /*dFree*/) override {
        const double before0 = force[line], before1 = force[line + 1];
        resolveDisk(line, w, d, force);
        if (m_friction <= 0.0) return;

        // the axial slip with the new forces of the disk lines, then the force that cancels it, within the cone
        const double w22 = w[line + 2][line + 2];
        if (!(w22 > std::numeric_limits<double>::min())) {
            force[line + 2] = 0.0;
            return;
        }
        const double slip = d[line + 2] + w[line + 2][line] * (force[line] - before0) +
                            w[line + 2][line + 1] * (force[line + 1] - before1) - w22 * force[line + 2];
        const double limit = m_friction * std::hypot(force[line], force[line + 1]);
        force[line + 2] = std::clamp(-slip / w22, -limit, limit);
    }

    void resolveDisk(int line, double** w, double* d, double* force) {
        const double a = w[line][line], c = w[line + 1][line + 1];
        const double b = 0.5 * (w[line][line + 1] + w[line + 1][line]);

        // offset without the force of this point
        const double r0 = d[line] - (a * force[line] + b * force[line + 1]);
        const double r1 = d[line + 1] - (b * force[line] + c * force[line + 1]);

        if (std::hypot(r0, r1) <= m_radius) {
            force[line] = force[line + 1] = 0.0;
            return;
        }

        // principal axes of W: eigenvalues e0 >= e1, first eigenvector (cs, sn)
        const double mean = 0.5 * (a + c);
        const double spread = std::hypot(0.5 * (a - c), b);
        const double e0 = mean + spread;
        if (!(e0 > std::numeric_limits<double>::min())) return;  // the point cannot be moved
        const double e1 = std::max(mean - spread, 1e-12 * e0);
        const double angle = 0.5 * std::atan2(2.0 * b, a - c);
        const double cs = std::cos(angle), sn = std::sin(angle);
        const double p = cs * r0 + sn * r1, q = -sn * r0 + cs * r1;

        double f0, f1;  // force in the principal axes
        if (m_radius <= 0.0) {
            f0 = -p / e0;
            f1 = -q / e1;
        } else {
            // |(I + mu E)^-1 (p, q)| = radius.  1/|.| is concave and nearly linear in mu: Newton from 0 does not
            // overshoot
            double mu = 0.0;
            for (unsigned it = 0; it < 100; it++) {
                const double x = p / (1.0 + mu * e0), y = q / (1.0 + mu * e1);
                const double norm = std::hypot(x, y);
                if (norm - m_radius <= 1e-12 * m_radius) break;
                const double slope =
                    (x * x * e0 / (1.0 + mu * e0) + y * y * e1 / (1.0 + mu * e1)) / (norm * norm * norm);
                const double next = mu + (1.0 / m_radius - 1.0 / norm) / slope;
                if (!(next > mu)) break;
                mu = next;
            }
            f0 = -mu * p / (1.0 + mu * e0);
            f1 = -mu * q / (1.0 + mu * e1);
        }
        force[line] = cs * f0 - sn * f1;
        force[line + 1] = sn * f0 + cs * f1;
    }

    double m_radius;
    double m_friction;
};

}  // namespace sofa::constraintgeometry
