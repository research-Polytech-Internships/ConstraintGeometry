#pragma once

#include <cmath>

namespace sofa::constraintgeometry {

/// Value and first two derivatives of a barrier at a gap
struct BarrierValue {
    double value = 0.0, first = 0.0, second = 0.0;
};

/*!
 * The barrier of IPC (Li et al., 2020) as a function of the gap s: b(s) = -(s - dhat)^2 ln(s / dhat) below the
 * activation distance dhat, 0 above.  It tends to infinity when s tends to 0.
 *
 * Below `floor` (0 < floor < dhat) it is replaced by its second-order expansion at `floor`: a Newton iterate that
 * goes through the wall then sees a very stiff but finite penalty, from which a line search can come back, instead of
 * an undefined value.  This replaces the step filtering of IPC (continuous collision detection), so that a solution
 * is intersection-free only if its smallest gap is positive: check it.
 */
inline BarrierValue clampedLogBarrier(double s, double dhat, double floor) {
    BarrierValue b;
    if (s >= dhat) return b;
    const double at = (s > floor) ? s : floor;
    const double u = at - dhat, logarithm = std::log(at / dhat);
    b.value = -u * u * logarithm;
    b.first = -2.0 * u * logarithm - u * u / at;
    b.second = -2.0 * logarithm - 4.0 * u / at + u * u / (at * at);
    if (s < at) {
        const double e = s - at;
        b.value += b.first * e + 0.5 * b.second * e * e;
        b.first += b.second * e;
    }
    return b;
}

}  // namespace sofa::constraintgeometry
