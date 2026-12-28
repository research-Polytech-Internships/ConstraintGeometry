#include <CollisionAlgorithm/algorithm/ClosestProximityAlgorithm.h>
#include <CollisionAlgorithm/proximity/EdgeProximity.h>
#include <ConstraintGeometry/forcefield/BarrierContactForceField.h>
#include <ConstraintGeometry/solver/IncrementalPotentialIntegrationScheme.h>
#include <gtest/gtest.h>
#include <sofa/core/MechanicalParams.h>
#include <sofa/simulation/Node.h>
#include <sofa/simulation/common/SceneLoaderXML.h>
#include <sofa/testing/BaseSimulationTest.h>

#include <algorithm>
#include <cmath>
#include <functional>
#include <set>
#include <sstream>
#include <string>
#include <vector>

using namespace sofa::constraintgeometry;
using sofa::simulation::Node;
using sofa::simulation::SceneLoaderXML;
using sofa::testing::BaseSimulationTest;
using sofa::type::Vec3;

// The barrier of a rod made of edges with `wholeEdges` in the detection: what sticks out between two samples is held.

namespace {

namespace vecid = sofa::core::vec_id;

constexpr double RADIUS = 0.1, DHAT = 0.05, KAPPA = 1.0e4, FLOOR = 1.0e-3, MASS = 1.0e-3;

double normalForce(double gap) {
    return -KAPPA * clampedLogBarrier(gap, DHAT, FLOOR * DHAT).first;
}

typedef std::vector<Vec3> Points;
typedef std::function<double(double, double)> Height;

const Height FLAT = [](double, double) { return 0.0; };
const Height RIDGE = [](double x, double) { return -0.6 * std::abs(x); };
const Height BUMPS = [](double x, double y) { return 0.12 * std::sin(5 * x) * std::cos(4 * y); };

const std::string WHOLE = "allPairs='true' wholeEdges='true' samples='0'", SAMPLED = "allPairs='true' samples='2'";
const std::string SWEPT = "from='@rod/geometry' dest='@surface/geometry'";

/// A rod near the mesh of a surface over [-1.8, 1.8]^2, free side above
std::string scene(const Height& height, const Points& rod, const std::string& detection, const std::string& more = "",
                  double gravity = 0.0, const std::string& onRod = "") {
    const int n = 12;
    const double size = 0.3;
    std::stringstream vertices, triangles, points, edges, text;
    vertices.precision(17);
    points.precision(17);
    for (int i = 0; i <= n; i++)
        for (int j = 0; j <= n; j++) {
            const double x = size * (i - n / 2), y = size * (j - n / 2);
            vertices << x << " " << y << " " << height(x, y) << "  ";
        }
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            const int a = i * (n + 1) + j, b = a + n + 1;
            triangles << a << " " << b << " " << a + 1 << "  " << b << " " << b + 1 << " " << a + 1 << "  ";
        }
    for (std::size_t i = 0; i < rod.size(); i++) points << rod[i] << "  ";
    for (std::size_t i = 1; i < rod.size(); i++) edges << i - 1 << " " << i << "  ";
    text << "<Node name='root' gravity='0 0 " << gravity << "' dt='0.01'><DefaultAnimationLoop/><CollisionLoop/>"
         << "<ClosestProximityAlgorithm name='detect' from='@dynamics/rod/geometry' "
            "dest='@dynamics/surface/geometry' distance='0.25' "
         << detection << "/><Node name='dynamics'>"
         << "<IncrementalPotentialIntegrationScheme name='scheme' tolerance='1e-8' maxIterations='100' "
            "rayleighMass='20'/><CGLinearSolver iterations='1000' tolerance='1e-14' threshold='1e-40'/>"
         << "<Node name='surface'><TriangleSetTopologyContainer name='topology' position='" << vertices.str()
         << "' triangles='" << triangles.str() << "'/><MechanicalObject name='state' template='Vec3d' position='"
         << vertices.str() << "'/><TriangleGeometry name='geometry' mstate='@state' topology='@topology'/>"
         << "<BVHBroadPhase/><GouraudTriangleNormalHandler name='normals' geometry='@geometry'/>"
         << "<FixedProjectiveConstraint fixAll='true'/></Node><Node name='rod'>"
         << "<EdgeSetTopologyContainer name='topology' position='" << points.str() << "' edges='" << edges.str()
         << "'/><MechanicalObject name='state' template='Vec3d' position='" << points.str()
         << "'/><UniformMass totalMass='" << MASS
         << "'/><EdgeGeometry name='geometry' mstate='@state' topology='@topology'/>" << onRod << "</Node>"
         << "<BarrierContactForceField name='barrier' input='@/detect.collisionOutput' handler='@surface/normals' "
         << "contactDistance='" << RADIUS << "' dhat='" << DHAT << "' kappa='" << KAPPA << "' floor='" << FLOOR
         << "' mechanicalStates='@rod/state @surface/state' " << more << "/></Node></Node>";
    return text.str();
}

/// Keeps the pairs with one edge of the surface, or those of the nodes if there is none
class OneEdgeFilter : public sofa::collisionalgorithm::BaseAlgorithm::BaseFilter {
public:
    SOFA_CLASS(OneEdgeFilter, sofa::collisionalgorithm::BaseAlgorithm::BaseFilter);

    bool everything = true;
    const void* edge = nullptr;

    bool accept(const sofa::collisionalgorithm::BaseProximity::SPtr& /*first*/,
                const sofa::collisionalgorithm::BaseProximity::SPtr& second) const override {
        const auto onEdge = std::dynamic_pointer_cast<sofa::collisionalgorithm::EdgeProximity>(second);
        return everything || (onEdge ? onEdge->element().get() : nullptr) == edge;
    }
};

/// The surface of a scene replaced by another node
std::string withSurface(std::string text, const std::string& geometry) {
    const std::size_t begin = text.find("<Node name='surface'>"), end = text.find("<Node name='rod'>");
    return text.replace(begin, end - begin,
                        "<Node name='surface'>" + geometry + "<FixedProjectiveConstraint fixAll='true'/></Node>");
}

std::string curve(const std::string& points, const std::string& edges) {
    return "<EdgeSetTopologyContainer name='topology' position='" + points + "' edges='" + edges +
           "'/><MechanicalObject name='state' template='Vec3d' position='" + points +
           "'/><EdgeGeometry name='geometry' mstate='@state' topology='@topology'/>"
           "<EdgeNormalHandler name='normals' geometry='@geometry'/>";
}

/// An edge at this height, turned by `angle` from the axis x, whose middle is above (x, y)
Points edgeAbove(double x, double y, double z, double angle, double half = 0.5) {
    const Vec3 middle(x, y, z), along(half * std::cos(angle), half * std::sin(angle), 0);
    return {middle - along, middle + along};
}

}  // namespace

class BarrierWholeEdgesTest : public BaseSimulationTest {
public:
    typedef sofa::core::behavior::MechanicalState<sofa::defaulttype::Vec3Types> State;

    Node::SPtr root;
    BarrierContactForceField* barrier = nullptr;
    IncrementalPotentialIntegrationScheme* scheme = nullptr;
    sofa::collisionalgorithm::ClosestProximityAlgorithm* detect = nullptr;
    State* rod = nullptr;
    State* surface = nullptr;
    sofa::core::MechanicalParams mparams;

    void doSetUp() override {
        this->loadPlugins({"Sofa.Component.StateContainer", "Sofa.Component.Mass",
                           "Sofa.Component.LinearSolver.Iterative", "Sofa.Component.Constraint.Projective",
                           "Sofa.Component.SolidMechanics.Spring", "Sofa.Component.Topology.Container.Dynamic",
                           "CollisionAlgorithm", "ConstraintGeometry"});
    }

    void doTearDown() override {
        if (root) sofa::simulation::node::unload(root);
        root.reset();
    }

    void load(const std::string& text) {
        doTearDown();
        root = SceneLoaderXML::loadFromMemory("testscene", text.c_str());
        ASSERT_NE(root, nullptr);
        sofa::simulation::node::initRoot(root.get());
        Node* node = root->getChild("dynamics");
        barrier = dynamic_cast<BarrierContactForceField*>(node->getObject("barrier"));
        scheme = dynamic_cast<IncrementalPotentialIntegrationScheme*>(node->getObject("scheme"));
        rod = dynamic_cast<State*>(node->getChild("rod")->getObject("state"));
        surface = dynamic_cast<State*>(node->getChild("surface")->getObject("state"));
        detect = dynamic_cast<sofa::collisionalgorithm::ClosestProximityAlgorithm*>(root->getObject("detect"));
        ASSERT_NE(barrier, nullptr);
        ASSERT_NE(scheme, nullptr);
        ASSERT_NE(rod, nullptr);
        ASSERT_NE(surface, nullptr);
        ASSERT_NE(detect, nullptr);
    }

    static Points read(State* state, sofa::core::ConstVecDerivId id) {
        const auto values = sofa::helper::getReadAccessor(*state->read(id));
        return Points(values.begin(), values.end());
    }

    Points positions(State* state) {
        const auto values =
            sofa::helper::getReadAccessor(*state->read(sofa::core::ConstVecCoordId(vecid::read_access::position)));
        return Points(values.begin(), values.end());
    }

    /// Forces on the rod at these positions, detected again there, as the scheme does at every position it tries
    Points force(const Points& x) {
        std::copy(x.begin(), x.end(),
                  sofa::helper::getWriteAccessor(*rod->write(vecid::write_access::position)).begin());
        detect->doDetection();
        for (State* state : {rod, surface}) {
            state->vRealloc(nullptr, sofa::core::VecDerivId(vecid::write_access::force));
            state->resetVec(nullptr, vecid::write_access::force);
        }
        barrier->addForce(&mparams, sofa::core::MultiVecDerivId(vecid::write_access::force),
                          sofa::core::ConstMultiVecCoordId(vecid::read_access::position),
                          sofa::core::ConstMultiVecDerivId(vecid::read_access::velocity));
        return read(rod, vecid::read_access::force);
    }

    double energy(const Points& x) {
        force(x);
        return barrier->getPotentialEnergy(&mparams, sofa::core::ConstMultiVecCoordId(vecid::read_access::position));
    }

    void setDisplacement(const Points& dx) {
        for (State* state : {rod, surface}) {
            state->vRealloc(nullptr, sofa::core::VecDerivId(vecid::write_access::dx));
            state->vRealloc(nullptr, sofa::core::VecDerivId(vecid::write_access::dforce));
            state->resetVec(nullptr, vecid::write_access::dx);
            state->resetVec(nullptr, vecid::write_access::dforce);
        }
        std::copy(dx.begin(), dx.end(), sofa::helper::getWriteAccessor(*rod->write(vecid::write_access::dx)).begin());
    }

    /// Stiffness at the last positions, times a displacement of the rod
    Points stiffness(const Points& dx) {
        setDisplacement(dx);
        mparams.setKFactor(-1.0);
        barrier->addDForce(&mparams, sofa::core::MultiVecDerivId(vecid::write_access::dforce),
                           sofa::core::ConstMultiVecDerivId(vecid::read_access::dx),
                           sofa::core::ConstMultiVecCoordId(vecid::read_access::position),
                           sofa::core::ConstMultiVecDerivId(vecid::read_access::velocity));
        return read(rod, vecid::read_access::dforce);
    }

    /// The rod moved up or down until it is at this gap of the surface
    Points atGap(const Points& rod0, double gap) {
        double low = -1.0, high = 1.0;
        const auto moved = [&rod0](double z) {
            Points x = rod0;
            for (Vec3& p : x) p[2] += z;
            return x;
        };
        for (unsigned i = 0; i < 50; i++) {
            const double middle = 0.5 * (low + high);
            force(moved(middle));
            (barrier->smallestGap() < gap ? low : high) = middle;
        }
        return moved(high);
    }
};

// The samples are at 0.3 and more from the ridge: they do not see it.
TEST_F(BarrierWholeEdgesTest, ARidgeBetweenTheSamplesCarriesTheRod) {
    const Points x = {Vec3(-0.6, 0.15, RADIUS + 0.01), Vec3(0.4, 0.15, RADIUS + 0.01)};
    const double normal = normalForce(0.01);
    load(scene(RIDGE, x, SAMPLED));
    EXPECT_EQ(force(x)[0].norm() + force(x)[1].norm(), 0.0);
    load(scene(RIDGE, x, WHOLE));
    // the diagonals of the mesh, which end at the ridge farther along it, are out of range
    const Points f = force(x);
    EXPECT_NEAR(barrier->smallestGap(), 0.01, 1e-12);
    EXPECT_NEAR((f[0] - Vec3(0, 0, 0.4 * normal)).norm(), 0.0, 1e-9 * normal);
    EXPECT_NEAR((f[1] - Vec3(0, 0, 0.6 * normal)).norm(), 0.0, 1e-9 * normal);
}

TEST_F(BarrierWholeEdgesTest, ANodeOfTheRodIsHeld) {
    const double z = RADIUS + 0.01;
    const Points x = {Vec3(-0.5, 0.1, z + 0.3), Vec3(0.02, 0.1, z), Vec3(0.5, 0.1, z + 0.3)};
    load(scene(FLAT, x, SAMPLED));
    EXPECT_EQ(force(x)[1].norm(), 0.0);
    load(scene(FLAT, x, WHOLE));
    EXPECT_GE(force(x)[1][2], normalForce(0.01));
    EXPECT_NEAR(barrier->smallestGap(), 0.01, 1e-12);
}

TEST_F(BarrierWholeEdgesTest, TheForceIsMinusTheGradientOfTheEnergy) {
    unsigned parallel = 0;
    for (const Height& height : {FLAT, RIDGE, BUMPS}) {
        load(scene(height, edgeAbove(0, 0, 1, 0), WHOLE));
        for (int k = 0; k < 60; k++) {
            // one time in two, almost along a line of the mesh, where the barrier of two parallel edges vanishes
            const double angle = k % 2 ? 0.5 * M_PI * (k % 3) + 0.05 * std::sin(2.3 * k) : 1.1 * k;
            if (k % 2) parallel++;
            Points x = edgeAbove(0.05 * std::sin(1.7 * k), 0.3 * std::cos(2.9 * k), 0.4, angle);
            x[0][2] += 0.02 * std::sin(0.9 * k);
            x = atGap(x, 0.01);
            const Points f = force(x);
            double error = 0.0, size = 0.0;
            for (unsigned i = 0; i < 2; i++)
                for (unsigned c = 0; c < 3; c++) {
                    const double h = 1.0e-7;
                    Points up = x, down = x;
                    up[i][c] += h;
                    down[i][c] -= h;
                    error = std::max(error, std::abs(f[i][c] + (energy(up) - energy(down)) / (2 * h)));
                    size = std::max(size, std::abs(f[i][c]));
                }
            EXPECT_GT(size, 0.0);
            EXPECT_LT(error, 1e-4 * size) << x[0] << ", " << x[1];
        }
    }
    EXPECT_GT(parallel, 50u);
}

// The energy does not change when both bodies move together: the forces on the surface are the opposite of the others.
TEST_F(BarrierWholeEdgesTest, TheForcesOfTheTwoBodiesAreInBalance) {
    load(scene(BUMPS, edgeAbove(0, 0, 1, 0), WHOLE));
    for (int k = 0; k < 40; k++) {
        const double angle = k % 2 ? 0.05 * std::sin(2.3 * k) : 1.1 * k;
        const Points x = atGap(edgeAbove(0.2 * std::sin(1.7 * k), 0.3 * std::cos(2.9 * k), 0.4, angle), 0.01);
        const Points f = force(x), g = read(surface, vecid::read_access::force), y = positions(surface);
        Vec3 total, moment;
        double size = 0.0;
        for (std::size_t i = 0; i < f.size(); i++) {
            total += f[i];
            moment += cross(x[i], f[i]);
            size += f[i].norm();
        }
        for (std::size_t i = 0; i < g.size(); i++) {
            total += g[i];
            moment += cross(y[i], g[i]);
        }
        EXPECT_GT(size, 0.0);
        EXPECT_NEAR(total.norm(), 0.0, 1e-9 * size);
        EXPECT_NEAR(moment.norm(), 0.0, 1e-9 * size);
    }
}

// Two parallel edges are the closest all along: without care, the force jumps from one end to the other.  The rod is
// beside the line: just above it, both would cross at the same point whatever the angle.
TEST_F(BarrierWholeEdgesTest, TheForceDoesNotJumpWhenTheRodTurnsAcrossALineOfTheMesh) {
    for (const Height& height : {FLAT, RIDGE}) {
        load(scene(height, edgeAbove(0, 0, 1, 0), WHOLE));
        Points before;
        for (int k = 0; k <= 2000; k++) {
            const Points f = force(edgeAbove(0.02, 0.07, RADIUS + 0.01, 0.5 * M_PI + 2.0e-4 * (k - 1000)));
            if (k > 0) {
                EXPECT_LT((f[0] - before[0]).norm(), 0.03 * (f[0].norm() + f[1].norm())) << k;
                EXPECT_LT((f[1] - before[1]).norm(), 0.03 * (f[0].norm() + f[1].norm())) << k;
            }
            before = f;
        }
    }
}

TEST_F(BarrierWholeEdgesTest, TheStiffnessIsPositiveAndAcrossARidgeThatOfTheBarrier) {
    const Points across = {Vec3(-0.6, 0.15, RADIUS + 0.01), Vec3(0.4, 0.15, RADIUS + 0.01)};
    load(scene(RIDGE, across, WHOLE));
    force(across);
    const double second = KAPPA * clampedLogBarrier(0.01, DHAT, FLOOR * DHAT).second;
    const Points k = stiffness({Vec3(0.3, 0.2, 1), Vec3(0.3, 0.2, 1)});
    EXPECT_NEAR((k[0] + k[1] - Vec3(0, 0, second)).norm(), 0.0, 1e-9 * second);

    load(scene(BUMPS, across, WHOLE));
    for (int i = 0; i < 40; i++) {
        force(
            atGap(edgeAbove(0.2 * std::sin(1.7 * i), 0.3 * std::cos(2.9 * i), 0.4, i % 2 ? 0.01 * i : 1.1 * i), 0.01));
        for (int j = 0; j < 40; j++) {
            const Points dx = {Vec3(std::sin(1.0 * j), std::cos(2.3 * j), std::sin(0.7 * j + 1.0)),
                               Vec3(std::cos(1.4 * j), std::sin(3.3 * j), std::cos(1.7 * j + 2.0))};
            const Points kdx = stiffness(dx);
            EXPECT_GE(dot(dx[0], kdx[0]) + dot(dx[1], kdx[1]), -1e-6 * second);
        }
    }
}

// Above a plane, turning the rod changes no distance: what is left is the stiffness of the factor of parallel edges.
TEST_F(BarrierWholeEdgesTest, TurningAnAlmostParallelRodHasAPositiveStiffness) {
    const double angle = 0.5 * M_PI + 0.03;
    const Points x = edgeAbove(0.0, 0.07, RADIUS + 0.01, angle);
    load(scene(FLAT, x, WHOLE));
    force(x);
    const Vec3 side(-std::sin(angle), std::cos(angle), 0);
    const Points k = stiffness({-side, side});
    EXPECT_GT(dot(side, k[1] - k[0]), 0.0);
}

// The distance between two edges has no sign: an edge that is through the surface would be pushed on the wrong side.
TEST_F(BarrierWholeEdgesTest, AnEdgeThatHasCrossedIsOnlyPushedBack) {
    const Points under = edgeAbove(0.0, 0.1, -0.02, 0.3), through = {Vec3(-0.5, 0.1, 0.3), Vec3(0.5, 0.1, -0.05)};
    load(scene(FLAT, under, WHOLE));
    const Points mirrored = {through[1], through[0]};
    for (const Points& x : {under, through, mirrored}) {
        const Points f = force(x);
        const auto& pairs = detect->d_output.getValue();
        EXPECT_TRUE(std::any_of(pairs.begin(), pairs.end(), [](const auto& pair) {
            return pair.second->getProximityType() == sofa::collisionalgorithm::ProximityType::Edge;
        }));
        EXPECT_GE(f[1][2], 0.0);
        EXPECT_GE(f[0][2], 0.0);
        EXPECT_GT(f[0][2] + f[1][2], 0.0);
        // the nodes that are through, and nothing else
        EXPECT_EQ(barrier->d_numActive.getValue(), int(x[0][2] < 0.0) + int(x[1][2] < 0.0));
        EXPECT_LT(barrier->smallestGap(), 0.0);
    }
}

TEST_F(BarrierWholeEdgesTest, TheStepIsLimitedByARidge) {
    const Points x = {Vec3(-0.6, 0.15, RADIUS + 0.01), Vec3(0.4, 0.15, RADIUS + 0.01)};
    const Points dx = {Vec3(0, 0, -1), Vec3(0, 0, -1)};
    for (const std::string links : {std::string(), SWEPT}) {
        load(scene(RIDGE, x, WHOLE, links));
        force(x);
        setDisplacement(dx);
        const double alpha = barrier->largestStep(sofa::core::ConstMultiVecDerivId(vecid::read_access::dx), 0.1);
        EXPECT_GT(alpha, 0.5 * 0.009);
        EXPECT_LE(alpha, 0.0091);
    }
}

// A rod that falls across the ridge.  Held by its samples only, it stops above the ridge, stuck: the swept test forbids
// any step and nothing pushes it back.
TEST_F(BarrierWholeEdgesTest, ARodSettlesAcrossARidge) {
    const Points x = {Vec3(-0.5, 0.1, 0.3), Vec3(0.5, 0.1, 0.3)};
    for (const bool whole : {false, true}) {
        SCOPED_TRACE(whole ? "whole edges" : "samples");
        load(scene(RIDGE, x, whole ? WHOLE : SAMPLED, SWEPT, -9810.0));
        unsigned unconverged = 0;
        for (unsigned i = 0; i < 100; i++) {
            sofa::simulation::node::animate(root.get(), root->getDt());
            if (!scheme->d_converged.getValue()) unconverged++;
        }
        if (!whole) {
            EXPECT_GT(unconverged, 50u);
            continue;
        }
        EXPECT_EQ(unconverged, 0u);
        const Points f = force(positions(rod));
        EXPECT_NEAR(f[0][2] + f[1][2], MASS * 9810.0, 1e-3 * MASS * 9810.0);
        EXPECT_GT(barrier->smallestGap(), 0.0);
    }
}

TEST_F(BarrierWholeEdgesTest, TheFrictionOnARidgeOpposesTheSlip) {
    const double mu = 0.5, normal = normalForce(0.01);
    const Points x = {Vec3(-0.6, 0.15, RADIUS + 0.01), Vec3(0.4, 0.15, RADIUS + 0.01)};
    for (const bool lag : {true, false})
        for (const Vec3& direction : {Vec3(1, 0, 0), Vec3(0, 1, 0)}) {
            load(scene(RIDGE, x, WHOLE,
                       std::string("friction='0.5' frictionEps='1e-3' frictionLag='") + (lag ? "true'" : "false'")));
            force(x);
            Points moved = x;
            for (Vec3& p : moved) p += direction * 0.02;
            const Points f = force(moved);
            EXPECT_NEAR((f[0] + f[1] - Vec3(0, 0, normal) + direction * (mu * normal)).norm(), 0.0, 1e-6 * normal)
                << direction << (lag ? " lagged" : "");
        }
}

TEST_F(BarrierWholeEdgesTest, TheRopeOfTheExampleRestsOnTheRidge) {
    for (const bool whole : {true, false}) {
        SCOPED_TRACE(whole ? "as given" : "held by its samples only");
        root = sofa::simulation::node::load(EXAMPLES_DIR "/xml_scenes/ridgeRope.scn");
        ASSERT_NE(root, nullptr);
        Node* node = root->getChild("dynamics");
        barrier = dynamic_cast<BarrierContactForceField*>(node->getObject("barrier"));
        scheme = dynamic_cast<IncrementalPotentialIntegrationScheme*>(node->getObject("scheme"));
        rod = dynamic_cast<State*>(node->getChild("rope")->getObject("state"));
        detect = dynamic_cast<sofa::collisionalgorithm::ClosestProximityAlgorithm*>(root->getObject("detection"));
        ASSERT_NE(barrier, nullptr);
        ASSERT_NE(scheme, nullptr);
        ASSERT_NE(rod, nullptr);
        ASSERT_NE(detect, nullptr);
        if (!whole) detect->d_wholeEdges.setValue(false);
        sofa::simulation::node::initRoot(root.get());
        unsigned unconverged = 0;
        for (unsigned i = 0; i < (whole ? 300u : 60u); i++) {
            sofa::simulation::node::animate(root.get(), root->getDt());
            if (!scheme->d_converged.getValue()) unconverged++;
        }
        if (!whole) {
            EXPECT_GT(unconverged, 10u);
            return;
        }
        EXPECT_EQ(unconverged, 0u);
        EXPECT_GT(barrier->smallestGap(), 0.0);
        EXPECT_LT(barrier->smallestGap(), barrier->d_dhat.getValue());
        // at rest, on both sides of the ridge, above the roof z = -|x| by the radius at least
        const Points x = positions(rod);
        EXPECT_LT(x.front()[0], -1.0);
        EXPECT_GT(x.back()[0], 1.0);
        for (const Vec3& p : x)
            EXPECT_GT((p[2] + std::abs(p[0])) / std::sqrt(2.0), barrier->d_contactDistance.getValue());
        for (const Vec3& v : read(rod, vecid::read_access::velocity)) EXPECT_LT(v.norm(), 0.1);
        doTearDown();
    }
}

// The balance of the forces and of the moments does not see a force that only stretches an edge.
TEST_F(BarrierWholeEdgesTest, TheForceOnTheSurfaceIsMinusTheGradientOfTheEnergy) {
    // along the ridge, almost parallel to it, then in any direction above bumps
    for (int k = 0; k < 8; k++) {
        const bool ridge = k % 2 == 0;
        load(scene(ridge ? RIDGE : BUMPS, edgeAbove(0, 0, 1, 0), WHOLE));
        const double angle = ridge ? 0.5 * M_PI + 0.02 + 0.01 * k : 1.1 * k;
        const Points x =
            atGap(edgeAbove(ridge ? 0.02 : 0.2 * std::sin(1.7 * k), 0.3 * std::cos(2.9 * k), 0.4, angle), 0.01);
        force(x);
        const Points g = read(surface, vecid::read_access::force);
        double size = 0.0;
        for (const Vec3& f : g) size = std::max(size, f.norm());
        ASSERT_GT(size, 0.0);
        const auto energyWith = [&](std::size_t i, unsigned c, double h) {
            sofa::helper::getWriteAccessor(*surface->write(vecid::write_access::position))[i][c] += h;
            const double e = energy(x);
            sofa::helper::getWriteAccessor(*surface->write(vecid::write_access::position))[i][c] -= h;
            return e;
        };
        for (std::size_t i = 0; i < g.size(); i++) {
            if (g[i].norm() == 0.0) continue;
            for (unsigned c = 0; c < 3; c++) {
                const double h = 1.0e-7, gradient = (energyWith(i, c, h) - energyWith(i, c, -h)) / (2 * h);
                EXPECT_NEAR(g[i][c], -gradient, 1e-4 * size) << "vertex " << i << ", edge " << k;
            }
        }
    }
}

TEST_F(BarrierWholeEdgesTest, TheActivePairsAreCountedOnce) {
    const Points x = {Vec3(-0.6, 0.15, RADIUS + 0.01), Vec3(0.4, 0.15, RADIUS + 0.01)};
    load(scene(RIDGE, x, WHOLE));
    force(x);
    EXPECT_EQ(barrier->d_numActive.getValue(), 1);
    // almost parallel to the ridge, the factor adds terms, not contacts
    int active[2] = {0, 0};
    for (const bool almost : {false, true}) {
        const Points along = edgeAbove(0.0, 0.15, RADIUS + 0.01, 0.5 * M_PI + (almost ? 0.09 : 0.11), 0.1);
        load(scene(RIDGE, along, WHOLE));
        force(along);
        active[almost] = barrier->d_numActive.getValue();
    }
    EXPECT_GT(active[0], 1);
    EXPECT_EQ(active[0], active[1]);
}

// A pair with a curve comes from the closest point, without `wholeEdges`: parallel or not, it is held.
TEST_F(BarrierWholeEdgesTest, AnEdgeAlongACurveIsHeldAsBefore) {
    for (const double angle : {0.0, 0.05, 0.5}) {
        const Points x = edgeAbove(0.0, 0.0, RADIUS + 0.01, angle);
        load(withSurface(scene(FLAT, x, "projective='true'"), curve("-1 0 0  1 0 0", "0 1")));
        const Points f = force(x);
        const Vec3 total = f[0] + f[1];
        EXPECT_NEAR(total.norm(), normalForce(0.01), 1e-3 * normalForce(0.01)) << angle;
    }
}

// The samples and the edges of the surface hold the same edge of the rod in different directions: each contact keeps
// its own tangent plane.
TEST_F(BarrierWholeEdgesTest, TheFrictionOfASampleIsNotThatOfTheRidge) {
    const double mu = 0.5;
    const Points x = {Vec3(-0.55, 0.15, RADIUS + 0.01), Vec3(0.45, 0.15, RADIUS + 0.01)};
    const std::string detection = "allPairs='true' wholeEdges='true' samples='1'";
    for (const bool lag : {true, false}) {
        SCOPED_TRACE(lag ? "lagged" : "current normal force");
        load(scene(RIDGE, x, detection,
                   std::string("friction='0.5' frictionEps='1e-3' frictionLag='") + (lag ? "true'" : "false'")));
        force(x);
        Points moved = x;
        for (Vec3& p : moved) p[0] += 0.03;
        force(moved);
        // the closest point of the sample, at x = -0.05 then -0.02, is on the ridge, beside it
        const Vec3 tangent = Vec3(RADIUS + 0.01, 0, 0.05).normalized();
        const double sample = normalForce(std::hypot(RADIUS + 0.01, lag ? 0.05 : 0.02) - RADIUS);
        const Vec3 expected = Vec3(1, 0, 0) * (-mu * normalForce(0.01)) + tangent * (-mu * sample);
        ASSERT_GT(sample, 0.0);
        EXPECT_NEAR((barrier->d_frictionForce.getValue() - expected).norm(), 0.0, 1e-6 * expected.norm())
            << barrier->d_frictionForce.getValue() << " instead of " << expected;
    }
}

// Beside the border of an open surface there is no other side: going down past the plane of the surface is not
// crossing.
TEST_F(BarrierWholeEdgesTest, ANodeBelowThePlaneBeyondTheBorderHasNotCrossed) {
    load(scene(FLAT, edgeAbove(0, 0, 1, 0), WHOLE));
    for (const double y : {0.1, 0.3})  // the closest point is inside an edge of the border, then at one of its ends
        for (const double angle : {0.0, -0.5, -1.0, -1.4}) {
            // the rod turns around the border and stays at the same distance from it; its end goes below the plane
            const Vec3 border(1.8, y, 0), along(std::cos(angle), 0, std::sin(angle)), up(-along[2], 0, along[0]);
            const Points x = {border + up * (RADIUS + 0.01) - along * 0.02,
                              border + up * (RADIUS + 0.01) + along * 0.08};
            const Points f = force(x);
            EXPECT_NEAR(barrier->smallestGap(), 0.01, 1e-9) << angle;
            EXPECT_LT((f[0] + f[1]).norm(), 10 * normalForce(0.01)) << angle;
            EXPECT_GT(dot(f[0] + f[1], up), normalForce(0.01)) << angle;
        }
    // under the surface itself, it has, also under an edge that only ends at the border
    force({Vec3(1.0, 0.1, -0.05), Vec3(1.7, 0.1, -0.05)});
    EXPECT_LT(barrier->smallestGap(), -RADIUS);
    for (const double x : {-1.65, 1.65}) {
        force({Vec3(x, 0, -0.05), Vec3(x, 0, 2)});
        EXPECT_LT(barrier->smallestGap(), -RADIUS) << x;
    }
}

TEST_F(BarrierWholeEdgesTest, ARopeHangsOverTheBorder) {
    Points x;
    std::stringstream springs;
    springs << "<FixedProjectiveConstraint indices='0'/><SpringForceField spring='";
    for (int i = 0; i < 6; i++) {
        x.push_back(Vec3(1.15 + 0.25 * i, 0.1, 0.2));
        if (i > 0) springs << i - 1 << " " << i << " 1e4 0 0.25  ";
    }
    springs << "'/>";
    load(scene(FLAT, x, WHOLE, SWEPT, -9810.0, springs.str()));
    for (unsigned i = 0; i < 150; i++) {
        sofa::simulation::node::animate(root.get(), root->getDt());
        ASSERT_TRUE(scheme->d_converged.getValue()) << "step " << i;
    }
    const Points end = positions(rod);
    EXPECT_LT(end.back()[2], -0.2);
    EXPECT_GT(barrier->smallestGap(), 0.0);
}

// The triangles of a mesh whose vertices are not merged share nothing: every edge looks like a border.
TEST_F(BarrierWholeEdgesTest, UnderAMeshWhoseVerticesAreNotMergedAPointHasCrossed) {
    const std::string points = "0 -2 0  0 2 0  -2 0 1.2  0 -2 0  2 0 1.2  0 2 0";
    const Points x = {Vec3(0, 0, -0.05), Vec3(0, 0, -0.06)};
    load(withSurface(scene(FLAT, x, "samples='1' projective='false'"),
                     "<TriangleSetTopologyContainer name='topology' position='" + points +
                         "' triangles='0 1 2  3 4 5'/><MechanicalObject name='state' template='Vec3d' position='" +
                         points + "'/><TriangleGeometry name='geometry' mstate='@state' topology='@topology'/>" +
                         "<GouraudTriangleNormalHandler name='normals' geometry='@geometry'/>"));
    const Points f = force(x);
    EXPECT_LT(barrier->smallestGap(), -RADIUS);
    EXPECT_GT(f[0][2] + f[1][2], 0.0);
}

// Each contact has its own friction: the whole is the sum of those of the nodes and of each edge of the surface alone.
TEST_F(BarrierWholeEdgesTest, TheFrictionIsTheSumOfThatOfEachEdgeOfTheSurface) {
    unsigned several = 0;
    for (const Height& height : {RIDGE, BUMPS}) {
        load(scene(height, edgeAbove(0, 0, 1, 0), WHOLE, "friction='0.5' frictionEps='1e-3' frictionLag='false'"));
        const auto filter = sofa::core::objectmodel::New<OneEdgeFilter>();
        detect->addFilter(filter);
        Node* node = root->getChild("dynamics");
        double time = 1.0;
        for (int k = 0; k < 40; k++) {
            filter->everything = true;
            const Points start =
                atGap(edgeAbove(0.4 * std::sin(1.7 * k), 0.5 * std::cos(2.9 * k), 0.4, 1.1 * k, 0.25), 0.015);
            Points end = start;
            for (Vec3& p : end) p += Vec3(0.02 * std::sin(3.1 * k), 0.02 * std::cos(1.3 * k), -0.005);
            const auto friction = [&]() {
                node->setTime(time++);  // another step: the pairs are recorded again
                force(start);
                force(end);
                return barrier->d_frictionForce.getValue();
            };
            const Vec3 whole = friction();
            std::set<const void*> edges = {nullptr};
            for (const auto& pair : detect->d_output.getValue())
                if (const auto p = std::dynamic_pointer_cast<sofa::collisionalgorithm::EdgeProximity>(pair.second))
                    edges.insert(p->element().get());
            filter->everything = false;
            Vec3 sum;
            unsigned active = 0;
            for (const void* edge : edges) {
                filter->edge = edge;
                const Vec3 f = friction();
                sum += f;
                if (f.norm() > 0.0) active++;
            }
            if (active > 1) several++;
            EXPECT_NEAR((whole - sum).norm(), 0.0, 1e-9 * (1.0 + sum.norm())) << "edge " << k;
        }
    }
    EXPECT_GT(several, 20u);
}

// Along a curve, a sample that goes to the next segment keeps its own tangent plane: that of the beginning of the step.
TEST_F(BarrierWholeEdgesTest, AlongACurveTheFrictionOfASampleIsItsOwn) {
    const Vec3 slip(-0.02, 0, 0);
    const Points start = {Vec3(-0.065, 0, 0.14), Vec3(0.135, 0, 0.14)}, end = {start[0] + slip, start[1] + slip};
    load(withSurface(
        scene(FLAT, start, "samples='3' projective='false'", "friction='0.5' frictionEps='1e-3' frictionLag='false'"),
        curve("-1 0 0.4  0 0 0  1 0 0", "0 1  1 2")));
    force(start);
    std::vector<Vec3> normals;
    for (const auto& pair : detect->d_output.getValue())
        normals.push_back((pair.first->getPosition() - pair.second->getPosition()).normalized());
    force(end);
    const auto& pairs = detect->d_output.getValue();
    ASSERT_EQ(normals.size(), 3u);
    ASSERT_EQ(pairs.size(), 3u);
    Vec3 expected;
    for (unsigned i = 0; i < 3; i++) {
        const double gap = (pairs[i].first->getPosition() - pairs[i].second->getPosition()).norm() - RADIUS;
        const Vec3 inPlane = slip - normals[i] * dot(slip, normals[i]);
        expected -= inPlane.normalized() * (0.5 * normalForce(gap));
    }
    ASSERT_GT(expected.norm(), 0.0);
    EXPECT_NEAR((barrier->d_frictionForce.getValue() - expected).norm(), 0.0, 1e-9 * expected.norm())
        << barrier->d_frictionForce.getValue() << " instead of " << expected;
}

// A wrong link is reported; the points under the surface are still pushed back.
TEST_F(BarrierWholeEdgesTest, AHandlerWithoutGeometryDoesNotCrash) {
    EXPECT_MSG_EMIT(Error);
    const Points x = {Vec3(0.1, 0.1, -0.05), Vec3(0.2, 0.1, -0.05)};
    std::string text = scene(FLAT, x, WHOLE);
    const std::string link = "name='normals' geometry='@geometry'";
    ASSERT_NE(text.find(link), std::string::npos);
    text.replace(text.find(link), link.size(), "name='normals' geometry='@nowhere'");
    load(text);
    const Points f = force(x);
    EXPECT_LT(barrier->smallestGap(), -RADIUS);
    EXPECT_GT(f[0][2], 0.0);
    EXPECT_GT(f[1][2], 0.0);
}
