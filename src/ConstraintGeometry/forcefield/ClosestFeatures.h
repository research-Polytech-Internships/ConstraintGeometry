#pragma once

#include <CollisionAlgorithm/proximity/TriangleProximity.h>

#include <algorithm>
#include <array>
#include <memory>
#include <vector>

namespace sofa::constraintgeometry {

/// A point of a surface with the number of times that it counts in a sum over the surface
struct WeightedProximity {
    collisionalgorithm::BaseProximity::SPtr proximity;
    double weight = 1.0;
};

/*!
 * How to add up a function of the distance from p to a surface over the triangles near p, given by their closest points
 * to p (one per triangle), without counting several times what they share: the sum over the triangles, minus that over
 * the edges between two of them, plus that over the vertices inside (inclusion-exclusion; the "improved max
 * approximator" of the IPC Toolkit).
 * - Near a flat or convex part, all the terms but one cancel: what is left is the closest point alone.
 * - In a concave part, each face counts, and the edge between them is taken away.
 * - Where a closest point goes from a triangle to its border, the terms that appear and disappear are equal: the sum of
 * a smooth function of the distances is as smooth as they are, unlike the function of the smallest distance.
 *
 * The triangles must share the vertices that they have in common, and none may be given twice or be flat: otherwise the
 * common parts are not found, and are counted several times (ClosestProximityAlgorithm warns of such a mesh, if the
 * vertices are at exactly the same position).
 *
 * It is exact for the edges and the vertices all of whose triangles are given: this is so of those closer than the
 * distance at which the triangles are looked for, beyond which the function must be zero.
 */
inline std::vector<WeightedProximity> closestFeatures(
    const type::Vec3& p, const std::vector<collisionalgorithm::BaseProximity::SPtr>& closest, core::VecCoordId x) {
    typedef collisionalgorithm::TriangleProximity Triangle;
    typedef const collisionalgorithm::BaseProximity* Vertex;  // the triangles of a geometry share those
    constexpr double border = 1.0e-12;                        // barycentric coordinate of a point on the border

    struct Term {
        std::array<Vertex, 3> feature{};  // the vertices of the smallest feature that holds the point, sorted
        WeightedProximity point;
    };
    struct Side {
        std::array<Vertex, 2> ends{};
        unsigned count = 0;
        const Triangle* triangle = nullptr;
        unsigned first = 0, second = 0;  // the ends, among the vertices of the triangle
    };
    struct Corner {
        Vertex vertex = nullptr;
        double weight = 1.0;
        const Triangle* triangle = nullptr;
        unsigned index = 0;
    };
    // a few triangles: a search along the vectors keeps their order, which addresses would change at each run
    std::vector<Term> terms;
    std::vector<Side> sides;
    std::vector<Corner> corners;

    const auto vertices = [](const Triangle& t) {
        const auto element = const_cast<Triangle&>(t).element();
        return std::array<collisionalgorithm::BaseProximity::SPtr, 3>{element->getP0(), element->getP1(),
                                                                      element->getP2()};
    };
    const auto add = [&](const Triangle& t, const std::array<double, 3>& f, double weight,
                         const collisionalgorithm::BaseProximity::SPtr& known) {
        std::array<Vertex, 3> feature{};
        const auto v = vertices(t);
        for (unsigned i = 0; i < 3; i++)
            if (f[i] > border) feature[i] = v[i].get();
        std::sort(feature.begin(), feature.end(), std::less<Vertex>());
        for (Term& term : terms)
            if (term.feature == feature) {
                term.point.weight += weight;
                return;
            }
        terms.push_back(
            {feature,
             {known ? known : Triangle::create(const_cast<Triangle&>(t).element(), f[0], f[1], f[2]), weight}});
    };

    std::vector<WeightedProximity> result;
    for (const auto& proximity : closest) {
        const auto t = std::dynamic_pointer_cast<Triangle>(proximity);
        if (t == nullptr) {  // not a triangle: nothing is known of what it shares
            result.push_back({proximity, 1.0});
            continue;
        }
        add(*t, {t->f0(), t->f1(), t->f2()}, 1.0, proximity);
        const auto v = vertices(*t);
        for (unsigned i = 0; i < 3; i++) {
            const unsigned j = (i + 1) % 3;
            std::array<Vertex, 2> ends = {v[i].get(), v[j].get()};
            std::sort(ends.begin(), ends.end(), std::less<Vertex>());
            auto side = std::find_if(sides.begin(), sides.end(), [&ends](const Side& s) { return s.ends == ends; });
            if (side == sides.end()) side = sides.insert(side, {ends, 0, t.get(), i, j});
            side->count++;
            const Vertex vertex = v[i].get();
            auto corner =
                std::find_if(corners.begin(), corners.end(), [vertex](const Corner& c) { return c.vertex == vertex; });
            if (corner == corners.end()) corner = corners.insert(corner, {vertex, 1.0, t.get(), i});
            corner->weight -= 1.0;
        }
    }
    for (const Side& side : sides) {
        if (side.count < 2) continue;
        const double shared = side.count - 1.0;
        for (Corner& corner : corners)
            if (corner.vertex == side.ends[0] || corner.vertex == side.ends[1]) corner.weight += shared;
        const auto v = vertices(*side.triangle);
        const type::Vec3 a = v[side.first]->getPosition(x), ab = v[side.second]->getPosition(x) - a;
        const double length2 = ab.norm2();
        const double t = length2 > 0.0 ? std::min(1.0, std::max(0.0, dot(p - a, ab) / length2)) : 0.0;
        std::array<double, 3> f{};
        f[side.first] = 1.0 - t;
        f[side.second] = t;
        add(*side.triangle, f, -shared, nullptr);
    }
    for (const Corner& corner : corners) {
        if (corner.weight == 0.0) continue;
        std::array<double, 3> f{};
        f[corner.index] = 1.0;
        add(*corner.triangle, f, corner.weight, nullptr);
    }
    for (const Term& term : terms)
        if (term.point.weight != 0.0) result.push_back(term.point);
    return result;
}

}  // namespace sofa::constraintgeometry
