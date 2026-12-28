#pragma once

#include <sofa/type/Mat.h>
#include <sofa/type/Vec.h>

namespace sofa::constraintgeometry {

/// A factor of the energy of two edges, with its derivatives with respect to their directions
struct ParallelEdgesFactor {
    double value = 1.0;
    type::Vec3 du, dv;                             ///< gradients
    type::Mat<3, 3, double> second_uu, second_vv;  ///< positive part of the second derivatives
    bool constant = true;                          ///< 1 around these directions: no derivatives
};

/*!
 * The points where two edges are the closest jump from one end to the other when the edges become parallel: a function
 * of their distance has a gradient that jumps too.  IPC multiplies it by this factor, which is 0 for parallel edges and
 * 1 beyond a small angle, with a continuous derivative.  The ends of the rod are then what holds it (they are samples),
 * and a vertex of the surface is held by the other edges that meet there: only a point of the surface so thin that all
 * its edges are almost parallel to the rod is not.
 *
 * `u` and `v` are the vectors from one end of each edge to the other.  The factor is m(f / threshold), with f the
 * square of the sine of their angle and m(x) = x (2 - x) for x < 1, 1 above.
 */
inline ParallelEdgesFactor parallelEdgesFactor(const type::Vec3& u, const type::Vec3& v, double threshold = 0.01) {
    ParallelEdgesFactor factor;
    const double u2 = u.norm2(), v2 = v.norm2();
    if (!(u2 > 0.0 && v2 > 0.0)) return factor;  // a point: nothing jumps
    const double f = cross(u, v).norm2() / (u2 * v2);
    if (f >= threshold) return factor;
    factor.constant = false;
    const double x = f / threshold, slope = 2.0 * (1.0 - x) / threshold;
    factor.value = x * (2.0 - x);
    const double uv = dot(u, v);
    factor.du = (u * ((1.0 - f) / u2) - v * (uv / (u2 * v2))) * (2.0 * slope);
    factor.dv = (v * ((1.0 - f) / v2) - u * (uv / (u2 * v2))) * (2.0 * slope);
    for (unsigned i = 0; i < 3; i++)
        for (unsigned j = 0; j < 3; j++) {
            factor.second_uu[i][j] = 2.0 * slope / u2 * ((i == j ? 1.0 : 0.0) - v[i] * v[j] / v2);
            factor.second_vv[i][j] = 2.0 * slope / v2 * ((i == j ? 1.0 : 0.0) - u[i] * u[j] / u2);
        }
    return factor;
}

}  // namespace sofa::constraintgeometry
