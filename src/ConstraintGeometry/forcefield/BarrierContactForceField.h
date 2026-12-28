#pragma once

#include <CollisionAlgorithm/BaseGeometry.h>
#include <CollisionAlgorithm/elements/PointElement.h>
#include <CollisionAlgorithm/elements/TriangleElement.h>
#include <CollisionAlgorithm/operations/TimeOfImpact.h>
#include <CollisionAlgorithm/proximity/EdgeProximity.h>
#include <CollisionAlgorithm/proximity/TriangleProximity.h>
#include <ConstraintGeometry/forcefield/BaseBarrierForceField.h>
#include <ConstraintGeometry/forcefield/ClosestFeatures.h>
#include <ConstraintGeometry/forcefield/ParallelEdges.h>

#include <algorithm>
#include <array>
#include <limits>
#include <memory>
#include <set>
#include <utility>
#include <vector>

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
 * - Beside the border of an open surface, there is no other side: a point whose closest point is on the border is held
 *   at its distance to it, even below the plane of the surface.  From there, it cannot come under the surface: it would
 *   count as crossed, and the step is refused.  The continuous collision detection does not limit what comes from
 *   behind: only the pairs do.  A mesh with several vertices at exactly the same place, even two (an STL file whose
 *   vertices are not merged), has no known border: a point beyond it counts as crossed as soon as it is below the
 *   plane.  This is looked at once for the whole simulation.  Vertices that are only almost at the same place are not
 *   recognized: every edge there is taken for a border.
 * - With one pair per point (the default of ClosestProximityAlgorithm), a point in a concave corner, or in a hollow of
 *   a mesh, sees one face at a time: the force jumps from one to the other and the Newton iterations do not converge.
 *   Set `allPairs` in the detection: the barriers of the triangles near a point are then added up without counting
 *   their common edges and vertices twice (see closestFeatures).  The `distance` of the detection must be larger than
 *   contactDistance + dhat.  Without the links `from` and `dest`, a body that comes from farther in one step is not
 *   seen, as with one pair.
 * - An edge (a segment of a rod) is held at its `samples` only, while the continuous collision detection sees all of
 *   it.  A ridge of the surface, or a node of the rod, can stick out between two of them: the steps are then cut to
 *   nothing and the body stops ("NOT converged", smallestFilter 0, though the gaps are positive).  Set `wholeEdges` in
 *   the detection: the nodes are held too, and each edge is held by the edges of the surface.  An edge of the rod and
 *   one of the surface at the distance d add kappa * m * b(d - contactDistance), where m is 1 but for almost parallel
 *   edges (see parallelEdgesFactor).  As in IPC, every edge of the mesh counts, even between two faces in the same
 *   plane: the finer the mesh, the stiffer the contact.  This distance has no sign: an edge that has a point on the
 *   other side of the surface is held by its points only, and one that crosses it with its points out of reach is not
 *   pushed back.  Give the links `from` and `dest`, which prevent it.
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
        int active = 0;
        if (ready()) {
            const core::VecCoordId x = positions(xId);
            beginStep(x);
            forEachSample(x, [&](const std::vector<Gap>& gaps) {
                const double softened = negativeStiffnessFactor(gaps);
                for (const Gap& g : gaps) {
                    if (g.weight > 0.0) minGap = std::min(minGap, g.s);
                    if (g.s >= d_dhat.getValue()) continue;

                    const BarrierValue b = barrier(g.s);
                    const double kappa = stiffness() * g.weight;
                    m_energy += kappa * b.value;
                    const double curvature = kappa * b.second * (g.weight < 0.0 ? softened : 1.0);
                    Term term;
                    for (unsigned i = 0; i < 3; i++)
                        for (unsigned j = 0; j < 3; j++) term.hessian[i][j] = curvature * g.n[i] * g.n[j];
                    addTerm(fId, *g.first, *g.second, g.n * (-kappa * b.first), std::move(term));  // b' < 0
                    active++;
                    if (g.edges) addTurningTerms(fId, x, g, stiffness() * b.value);
                }
            });
        }
        d_minGap.setValue(minGap);
        d_numActive.setValue(active);
        if (ready()) addFriction(fId, positions(xId));
    }

    double largestStep(core::ConstMultiVecDerivId dxId, double keptFraction) const override {
        double largest = 1.0;
        if (!ready()) return largest;
        const core::VecCoordId x = positions(m_xId);
        const auto& pairs = d_input.getValue();
        const bool swept = l_from != NULL && l_dest != NULL, triangles = onTriangles();
        bool crossed = false;
        for (std::size_t i = 0; i < pairs.size(); i++) {
            Gap g;
            if (triangles && isEdgePair(pairs[i].first, pairs[i].second)) {
                if (swept || !distance(pairs[i].first, pairs[i].second, x, g)) continue;
            } else if (i > 0 && pairs[i].first != nullptr && pairs[i].first == pairs[i - 1].first) {
                // another triangle near the same sample, on the same side as its closest point (see forEachSample): the
                // search below covers it
                if (swept || crossed || !distance(pairs[i].first, pairs[i].second, x, g)) continue;
            } else {
                if (!gap(pairs[i].first, pairs[i].second, x, g)) continue;
                crossed = g.crossed;
            }
            if (!(g.s > 0.0)) continue;
            Term term;
            fillJacobian(*g.first, *g.second, term);
            const double change = dot(relativeDisplacement(term, dxId), g.n);
            const double room = (1.0 - keptFraction) * g.s;
            if (change < -room) largest = std::min(largest, room / -change);
        }
        if (swept) {
            const core::VecDerivId dx(dxId.getId(this->getMechanicalStates()[0]).getIndex());
            largest =
                std::min(largest, collisionalgorithm::Operations::TimeOfImpact::largestSafeStep(
                                      l_from.get(), l_dest.get(), dx, d_contactDistance.getValue(), keptFraction));
        }
        return largest;
    }

protected:
    /// The gap between a sample of the first body and a point of the surface
    struct Gap {
        BaseProximity::SPtr first, second;
        type::Vec3 n;          ///< its gradient with respect to p_first - p_second: a unit vector
        double s = 0.0;        ///< the gap
        double weight = 1.0;   ///< of its barrier in the energy (see closestFeatures)
        bool crossed = false;  ///< the sample is on the surface or on its other side
        bool edges = false;    ///< between two edges (`wholeEdges` of the detection)
    };

    typedef collisionalgorithm::EdgeProximity EdgeProximity;

    /// The closest point of a curve is on an edge too, but it is an ordinary pair: only the edges of a surface made of
    /// triangles come from `wholeEdges`
    bool onTriangles() const {
        const auto* geometry = l_handler->getGeometry();
        if (geometry == nullptr) return false;
        const auto element = geometry->begin();
        return !element->end() &&
               std::dynamic_pointer_cast<collisionalgorithm::TriangleElement>(element->element()) != nullptr;
    }

    static bool isEdgePair(const BaseProximity::SPtr& first, const BaseProximity::SPtr& second) {
        return first != nullptr && second != nullptr &&
               first->getProximityType() == collisionalgorithm::ProximityType::Edge &&
               second->getProximityType() == collisionalgorithm::ProximityType::Edge;
    }

    /// The triangles that touch share their vertices.  Otherwise every edge would look like a border.  Looked at once,
    /// at the first point that seems to have crossed beside a border.
    bool mergedVertices() const {
        if (m_verticesChecked) return m_mergedVertices;
        m_verticesChecked = true;
        std::set<const BaseProximity*> vertices;
        std::set<type::Vec3> places;
        const auto* geometry = l_handler->getGeometry();
        if (geometry == nullptr) return false;
        for (auto it = geometry->begin(); !it->end(); it++) {
            const auto& points = it->element()->pointElements();
            for (auto point = points.cbegin(); point != points.cend(); point++)
                if (vertices.insert((*point)->getP0().get()).second) places.insert((*point)->getP0()->getPosition());
        }
        m_mergedVertices = vertices.size() == places.size();
        return m_mergedVertices;
    }

    /// The point is on an edge that a single triangle holds
    static bool isOnBorder(const BaseProximity::SPtr& p) {
        const auto proximity = std::dynamic_pointer_cast<collisionalgorithm::TriangleProximity>(p);
        if (proximity == nullptr) return false;
        const std::array<double, 3> f = {proximity->f0(), proximity->f1(), proximity->f2()};
        const auto& points = proximity->element()->pointElements();
        std::vector<collisionalgorithm::PointElement::SPtr> ends;
        for (unsigned i = 0; i < 3; i++)
            if (f[i] > 1.0e-12) ends.push_back(points[i]);
        if (ends.empty() || ends.size() > 2) return false;

        // the vertices of the triangles around the first one, with the number of these triangles that hold them
        std::vector<std::pair<const BaseProximity*, unsigned>> neighbours;
        const BaseProximity* center = ends[0]->getP0().get();
        const auto& triangles = ends[0]->triangleAround();
        for (auto it = triangles.cbegin(); it != triangles.cend(); it++) {
            if (*it == nullptr) continue;
            for (unsigned i = 0; i < 3; i++) {
                const BaseProximity* vertex = (*it)->pointElements()[i]->getP0().get();
                if (vertex == center || (ends.size() == 2 && vertex != ends[1]->getP0().get())) continue;
                const auto known = std::find_if(neighbours.begin(), neighbours.end(),
                                                [vertex](const auto& n) { return n.first == vertex; });
                if (known == neighbours.end())
                    neighbours.emplace_back(vertex, 1);
                else
                    known->second++;
            }
        }
        return std::any_of(neighbours.begin(), neighbours.end(), [](const auto& n) { return n.second == 1; });
    }

    static type::Vec3 direction(const BaseProximity::SPtr& onEdge, core::VecCoordId x) {
        const auto edge = std::static_pointer_cast<EdgeProximity>(onEdge)->element();
        return edge->getP1()->getPosition(x) - edge->getP0()->getPosition(x);
    }

    /// What the barrier of two almost parallel edges, of energy `energy` without its factor, adds when they turn
    void addTurningTerms(core::MultiVecDerivId fId, core::VecCoordId x, const Gap& g, double energy) {
        const ParallelEdgesFactor factor = parallelEdgesFactor(direction(g.first, x), direction(g.second, x));
        if (factor.constant) return;
        const auto add = [&](const BaseProximity::SPtr& onEdge, const type::Vec3& gradient,
                             const type::Mat<3, 3, double>& second) {
            const auto edge = std::static_pointer_cast<EdgeProximity>(onEdge)->element();
            Term term;
            term.hessian = second * energy;
            addTerm(fId, *edge->getP1(), *edge->getP0(), gradient * -energy, std::move(term));
        };
        add(g.first, factor.du, factor.second_uu);
        add(g.second, factor.dv, factor.second_vv);
    }

    std::vector<Contact> contacts(core::VecCoordId x) const override {
        std::vector<Contact> result;
        forEachSample(x, [&](const std::vector<Gap>& gaps) {
            for (const Gap& g : gaps) {
                Contact c;
                c.first = g.first;
                c.second = g.second;
                c.normal = g.n;
                c.edges = g.edges;
                c.force = g.s < d_dhat.getValue() ? -stiffness() * g.weight * barrier(g.s).first : 0.0;
                result.push_back(c);
            }
        });
        return result;
    }

    /// Calls `visit` with the gaps of each sample of the first body, then with that of each pair of edges.  The pairs
    /// of a sample follow each other and share their first proximity, the closest one first (`allPairs` of
    /// ClosestProximityAlgorithm); without `allPairs` there is one.
    template <class Visitor>
    void forEachSample(core::VecCoordId x, const Visitor& visit) const {
        const auto& pairs = d_input.getValue();
        std::vector<Gap> gaps;
        std::vector<BaseProximity::SPtr> closest;
        const bool triangles = onTriangles();
        std::vector<std::size_t> edgePairs;
        std::set<const BaseProximity*> behind;  // the nodes at the ends of the edges that have crossed
        for (std::size_t begin = 0, end; begin < pairs.size(); begin = end) {
            const BaseProximity::SPtr first = pairs[begin].first;
            if (triangles && isEdgePair(first, pairs[begin].second)) {
                edgePairs.push_back(begin);
                end = begin + 1;
                continue;
            }
            for (end = begin + 1; end < pairs.size() && first != nullptr && pairs[end].first == first;) end++;
            gaps.clear();
            Gap g;
            if (!gap(first, pairs[begin].second, x, g)) continue;
            if (g.crossed && first->getProximityType() == collisionalgorithm::ProximityType::Edge) {
                const auto sample = std::static_pointer_cast<EdgeProximity>(first);
                if (sample->f0() > 0.0) behind.insert(sample->element()->getP0().get());
                if (sample->f1() > 0.0) behind.insert(sample->element()->getP1().get());
            }
            if (end == begin + 1 || g.crossed || g.s >= d_dhat.getValue()) {
                gaps.push_back(g);  // crossed: the closest point tells where to go back; far: no barrier
            } else {
                // a triangle out of range adds nothing, nor do its edges and vertices, which are not closer than it is
                const double range = d_contactDistance.getValue() + d_dhat.getValue();
                const type::Vec3 p = first->getPosition(x);
                closest.clear();
                for (std::size_t i = begin; i < end; i++)
                    if ((p - pairs[i].second->getPosition(x)).norm() < range) closest.push_back(pairs[i].second);
                for (const WeightedProximity& feature : closestFeatures(p, closest, x)) {
                    // on the free side of its closest point, the sample is on that of the others: the side of their own
                    // planes says nothing (above a ridge, it is behind the plane of a face)
                    if (!distance(first, feature.proximity, x, g)) continue;
                    g.weight = feature.weight;
                    gaps.push_back(g);
                }
            }
            visit(gaps);
        }
        for (const std::size_t i : edgePairs) {
            const auto edge = std::static_pointer_cast<EdgeProximity>(pairs[i].first)->element();
            if (behind.count(edge->getP0().get()) || behind.count(edge->getP1().get())) continue;
            Gap g;
            if (!distance(pairs[i].first, pairs[i].second, x, g)) continue;
            g.edges = true;
            g.weight = parallelEdgesFactor(direction(g.first, x), direction(g.second, x)).value;
            gaps.assign(1, g);
            visit(gaps);
        }
    }

    /// What the negative stiffnesses of the gaps of a sample are multiplied by: 1, or 0 if the sum with them is not
    /// positive
    double negativeStiffnessFactor(const std::vector<Gap>& gaps) const {
        if (std::none_of(gaps.begin(), gaps.end(),
                         [this](const Gap& g) { return g.weight < 0.0 && g.s < d_dhat.getValue(); }))
            return 1.0;
        type::Mat<3, 3, double> sum;
        double trace = 0.0;
        for (const Gap& g : gaps) {
            if (g.s >= d_dhat.getValue()) continue;
            const double k = g.weight * barrier(g.s).second;
            trace += std::abs(k);
            for (unsigned i = 0; i < 3; i++)
                for (unsigned j = 0; j < 3; j++) sum[i][j] += k * g.n[i] * g.n[j];
        }
        for (unsigned i = 0; i < 3; i++) sum[i][i] += 1.0e-9 * trace;  // round-off of a sum of rank 1 or 2
        const double minor = sum[0][0] * sum[1][1] - sum[0][1] * sum[1][0];
        return sum[0][0] > 0.0 && minor > 0.0 && type::determinant(sum) > 0.0 ? 1.0 : 0.0;
    }

    /// Gap of a pair, the sample being on the free side
    bool distance(const BaseProximity::SPtr& first, const BaseProximity::SPtr& second, core::VecCoordId x,
                  Gap& g) const {
        const type::Vec3 delta = first->getPosition(x) - second->getPosition(x);
        const double norm = delta.norm();
        if (!(norm > std::numeric_limits<double>::epsilon())) return false;
        g.first = first;
        g.second = second;
        g.n = delta / norm;
        g.s = norm - d_contactDistance.getValue();
        return true;
    }

    /// Gap of a pair
    bool gap(const BaseProximity::SPtr& first, const BaseProximity::SPtr& second, core::VecCoordId x, Gap& g) const {
        g.first = first;
        g.second = second;
        return gap(first, second, x, g.n, g.s, g.crossed);
    }

    bool gap(const BaseProximity::SPtr& first, const BaseProximity::SPtr& second, core::VecCoordId x, type::Vec3& n,
             double& s, bool& crossed) const {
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
        // a point beside a face, in its plane, has not crossed: the tolerance is for the round-off.  One on the surface
        // itself has: only the normal says where to go
        crossed = !(distance > std::numeric_limits<double>::epsilon()) || !(dot(delta, n) > -1.0e-9 * distance);
        if (crossed && distance > std::numeric_limits<double>::epsilon() && isOnBorder(second) && mergedVertices())
            crossed = false;
        if (!crossed) n = delta / distance;
        s = dot(delta, n) - d_contactDistance.getValue();
        return true;
    }

private:
    mutable bool m_verticesChecked = false, m_mergedVertices = false;  ///< see mergedVertices
};

}  // namespace sofa::constraintgeometry
