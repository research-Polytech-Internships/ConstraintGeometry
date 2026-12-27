#include <CollisionAlgorithm/BaseGeometry.h>
#include <CollisionAlgorithm/algorithm/ClosestProximityAlgorithm.h>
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
#include <sstream>
#include <string>
#include <vector>

using namespace sofa::constraintgeometry;
using sofa::simulation::Node;
using sofa::simulation::SceneLoaderXML;
using sofa::testing::BaseSimulationTest;
using sofa::type::Vec3;

// The barrier with one pair per triangle near the ball (`allPairs` of the detection), on meshes finer than the ball.

namespace {

namespace vecid = sofa::core::vec_id;

constexpr double RADIUS = 0.5, DHAT = 0.05, KAPPA = 1.0e4, FLOOR = 1.0e-3, MASS = 1.0e-3, MU = 0.5, EPS = 1.0e-3;

double normalForce(double gap) {
    return -KAPPA * clampedLogBarrier(gap, DHAT, FLOOR * DHAT).first;
}

std::string replaced(std::string text, const std::string& from, const std::string& to) {
    text.replace(text.find(from), from.size(), to);
    return text;
}

/// A ball of this weight that falls on a flat mesh, with a stiffness that is `factor` times that of the other tests
std::string falling(double weight, double factor, const std::string& more);

/// Height of a surface above (x, y)
typedef std::function<double(double, double)> Height;

const Height FLAT = [](double, double) { return 0.0; };
const Height GROOVE = [](double x, double) { return 0.6 * std::abs(x); };
const Height SHALLOW = [](double x, double) { return 0.07 * std::abs(x); };
const Height RIDGE = [](double x, double) { return -0.6 * std::abs(x); };
const Height BUMPS = [](double x, double y) { return 0.12 * std::sin(5 * x) * std::cos(4 * y); };
const Height SADDLE = [](double x, double y) { return 0.8 * x * y; };

/// A ball near the mesh of a surface over [-1.8, 1.8]^2, free side above
/// `shear`: slants the lines of the mesh; the largest angle is 90 degrees with 0 and 153 degrees with 2
std::string scene(const Height& height, const std::string& detection, const std::string& more = "",
                  const std::string& position = "0 0 1", double gravity = 0.0, double shear = 0.0) {
    const int n = 12;
    const double size = 0.3;
    std::stringstream vertices, triangles, text;
    vertices.precision(17);
    for (int i = 0; i <= n; i++)
        for (int j = 0; j <= n; j++) {
            const double y = size * (j - n / 2), x = size * (i - n / 2) + shear * y;
            vertices << x << " " << y << " " << height(x, y) << "  ";
        }
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            const int a = i * (n + 1) + j, b = a + n + 1;
            triangles << a << " " << b << " " << a + 1 << "  " << b << " " << b + 1 << " " << a + 1 << "  ";
        }
    text << "<Node name='root' gravity='0 0 " << gravity << "' dt='0.01'><DefaultAnimationLoop/><CollisionLoop/>"
         << "<ClosestProximityAlgorithm name='detect' from='@dynamics/ball/geometry' "
            "dest='@dynamics/surface/geometry' distance='0.7' "
         << detection << "/><Node name='dynamics'>"
         << "<IncrementalPotentialIntegrationScheme name='scheme' tolerance='1e-8' maxIterations='100' "
            "rayleighMass='20'/><CGLinearSolver iterations='1000' tolerance='1e-14' threshold='1e-40'/>"
         << "<Node name='surface'><TriangleSetTopologyContainer name='topology' position='" << vertices.str()
         << "' triangles='" << triangles.str() << "'/><MechanicalObject name='state' template='Vec3d' position='"
         << vertices.str() << "'/><TriangleGeometry name='geometry' mstate='@state' topology='@topology'/>"
         << "<BVHBroadPhase/><GouraudTriangleNormalHandler name='normals' geometry='@geometry'/>"
         << "<FixedProjectiveConstraint fixAll='true'/></Node><Node name='ball'>"
         << "<MechanicalObject name='state' template='Vec3d' position='" << position << "'/><UniformMass totalMass='"
         << MASS << "'/><PointGeometry name='geometry' mstate='@state'/></Node>"
         << "<BarrierContactForceField name='barrier' input='@/detect.collisionOutput' handler='@surface/normals' "
         << "contactDistance='" << RADIUS << "' dhat='" << DHAT << "' kappa='" << KAPPA << "' floor='" << FLOOR
         << "' mechanicalStates='@ball/state @surface/state' " << more << "/></Node></Node>";
    return text.str();
}

const std::string CLOSEST = "allPairs='false'", ALL = "allPairs='true'";

std::string friction(bool lag) {
    std::stringstream options;
    options << "friction='" << MU << "' frictionEps='" << EPS << "' frictionLag='" << (lag ? "true" : "false") << "'";
    return options.str();
}

std::string falling(double weight, double factor, const std::string& more) {
    std::stringstream kappa, start;
    kappa << "kappa='" << KAPPA << "'";
    start << "kappa='" << KAPPA * factor << "'";
    return replaced(scene(FLAT, ALL, more, "0.12 0.31 0.56", -weight / MASS), kappa.str(), start.str());
}

}  // namespace

class BarrierAllPairsTest : public BaseSimulationTest {
public:
    typedef sofa::core::behavior::MechanicalState<sofa::defaulttype::Vec3Types> State;

    Node::SPtr root;
    BarrierContactForceField* barrier = nullptr;
    IncrementalPotentialIntegrationScheme* scheme = nullptr;
    sofa::collisionalgorithm::ClosestProximityAlgorithm* detect = nullptr;
    State* ball = nullptr;
    State* surface = nullptr;
    sofa::core::MechanicalParams mparams;

    void doSetUp() override {
        this->loadPlugins({"Sofa.Component.StateContainer", "Sofa.Component.Mass",
                           "Sofa.Component.LinearSolver.Iterative", "Sofa.Component.Constraint.Projective",
                           "Sofa.Component.Topology.Container.Dynamic", "CollisionAlgorithm", "ConstraintGeometry"});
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
        ball = dynamic_cast<State*>(node->getChild("ball")->getObject("state"));
        surface = dynamic_cast<State*>(node->getChild("surface")->getObject("state"));
        detect = dynamic_cast<sofa::collisionalgorithm::ClosestProximityAlgorithm*>(root->getObject("detect"));
        ASSERT_NE(barrier, nullptr);
        ASSERT_NE(scheme, nullptr);
        ASSERT_NE(ball, nullptr);
        ASSERT_NE(surface, nullptr);
        ASSERT_NE(detect, nullptr);
    }

    /// Force on the ball at p, detected again there, as the scheme does at every position it tries
    Vec3 force(const Vec3& p) {
        sofa::helper::getWriteAccessor(*ball->write(vecid::write_access::position))[0] = p;
        detect->doDetection();
        for (State* state : {ball, surface}) {
            state->vRealloc(nullptr, sofa::core::VecDerivId(vecid::write_access::force));
            state->resetVec(nullptr, vecid::write_access::force);
        }
        barrier->addForce(&mparams, sofa::core::MultiVecDerivId(vecid::write_access::force),
                          sofa::core::ConstMultiVecCoordId(vecid::read_access::position),
                          sofa::core::ConstMultiVecDerivId(vecid::read_access::velocity));
        return sofa::helper::getReadAccessor(*ball->read(sofa::core::ConstVecDerivId(vecid::read_access::force)))[0];
    }

    double energy(const Vec3& p) {
        force(p);
        return barrier->getPotentialEnergy(&mparams, sofa::core::ConstMultiVecCoordId(vecid::read_access::position));
    }

    /// Stiffness of the ball at p, times a displacement
    Vec3 stiffness(const Vec3& p, const Vec3& dx) {
        force(p);
        for (State* state : {ball, surface}) {
            state->vRealloc(nullptr, sofa::core::VecDerivId(vecid::write_access::dx));
            state->vRealloc(nullptr, sofa::core::VecDerivId(vecid::write_access::dforce));
            state->resetVec(nullptr, vecid::write_access::dx);
            state->resetVec(nullptr, vecid::write_access::dforce);
        }
        sofa::helper::getWriteAccessor(*ball->write(vecid::write_access::dx))[0] = dx;
        mparams.setKFactor(1.0);
        barrier->addDForce(&mparams, sofa::core::MultiVecDerivId(vecid::write_access::dforce),
                           sofa::core::ConstMultiVecDerivId(vecid::read_access::dx),
                           sofa::core::ConstMultiVecCoordId(vecid::read_access::position),
                           sofa::core::ConstMultiVecDerivId(vecid::read_access::velocity));
        return -sofa::helper::getReadAccessor(*ball->read(sofa::core::ConstVecDerivId(vecid::read_access::dforce)))[0];
    }

    /// Places the ball above (x, y), at this gap of the surface
    Vec3 atGap(double x, double y, double gap) {
        double low = -1.0, high = 3.0;
        for (unsigned i = 0; i < 60; i++) {
            const double middle = 0.5 * (low + high);
            force(Vec3(x, y, middle));
            (barrier->smallestGap() < gap ? low : high) = middle;
        }
        return Vec3(x, y, high);
    }
};

TEST_F(BarrierAllPairsTest, OnAFlatMeshTheForceIsThatOfOnePlane) {
    load(scene(FLAT, ALL));
    const double normal = normalForce(0.01);
    for (int k = 0; k < 60; k++) {
        const Vec3 p(0.7 * std::sin(1.7 * k), 0.7 * std::cos(2.9 * k), RADIUS + 0.01);
        const Vec3 f = force(p);
        ASSERT_GT(detect->d_output.getValue().size(), 5u);  // the triangles around are seen
        EXPECT_NEAR((f - Vec3(0, 0, normal)).norm(), 0.0, 1e-8 * normal) << p;
        EXPECT_NEAR(barrier->smallestGap(), 0.01, 1e-12);
    }
    // above a vertex and above an edge, where several triangles share the closest point
    for (const Vec3& p : {Vec3(0.3, 0.3, RADIUS + 0.01), Vec3(0.15, 0, RADIUS + 0.01), Vec3(0.15, 0.15, RADIUS + 0.01)})
        EXPECT_NEAR((force(p) - Vec3(0, 0, normal)).norm(), 0.0, 1e-8 * normal) << p;
}

// Past an obtuse angle, the closest point of a triangle is easily taken on the wrong edge.
TEST_F(BarrierAllPairsTest, WithObtuseTrianglesTheForceIsThatOfOnePlane) {
    const double normal = normalForce(0.01);
    for (const double shear : {-2.0, 2.0}) {
        load(scene(FLAT, ALL, "", "0 0 1", 0.0, shear));
        for (int k = 0; k < 60; k++) {
            const Vec3 p(0.2 * std::sin(1.7 * k), 0.2 * std::cos(2.9 * k), RADIUS + 0.01);
            EXPECT_NEAR((force(p) - Vec3(0, 0, normal)).norm(), 0.0, 1e-8 * normal) << p << " shear " << shear;
        }
    }
}

TEST_F(BarrierAllPairsTest, OnARidgeTheForceIsThatOfTheClosestPoint) {
    std::vector<Vec3> points, expected;
    load(scene(RIDGE, CLOSEST));
    for (int k = 0; k < 40; k++) points.push_back(atGap(0.4 * std::sin(1.7 * k), 0.7 * std::cos(2.9 * k), 0.02));
    for (const Vec3& p : points) expected.push_back(force(p));
    load(scene(RIDGE, ALL));
    for (std::size_t i = 0; i < points.size(); i++)
        EXPECT_NEAR((force(points[i]) - expected[i]).norm(), 0.0, 1e-7 * expected[i].norm()) << points[i];
}

TEST_F(BarrierAllPairsTest, TheForceIsMinusTheGradientOfTheEnergy) {
    for (const Height& height : {GROOVE, SHALLOW, SADDLE}) {
        load(scene(height, ALL));
        for (int k = 0; k < 25; k++) {
            const Vec3 p = atGap(0.05 * std::sin(1.7 * k), 0.4 * std::cos(2.9 * k), 0.02);
            const Vec3 f = force(p);
            Vec3 gradient;
            const double h = 1.0e-7;
            for (unsigned c = 0; c < 3; c++) {
                Vec3 e;
                e[c] = h;
                gradient[c] = (energy(p + e) - energy(p - e)) / (2 * h);
            }
            EXPECT_NEAR((f + gradient).norm(), 0.0, 1e-4 * f.norm()) << p;
        }
    }
}

// Here the closest point of a common edge is often one of its ends.
TEST_F(BarrierAllPairsTest, TheForceOfARoughSurfaceIsMinusTheGradientOfTheEnergy) {
    const Height rough = [](double x, double y) {
        const double s = 43758.5453 * std::sin(12.9898 * std::round(x / 0.3) + 78.233 * std::round(y / 0.3));
        return 0.25 * (s - std::floor(s));
    };
    load(scene(rough, ALL));
    for (int k = 0; k < 300; k++) {
        const Vec3 p = atGap(0.7 * std::sin(1.7 * k), 0.7 * std::cos(2.9 * k), 0.01);
        const Vec3 f = force(p);
        Vec3 gradient;
        const double h = 1.0e-7;
        for (unsigned c = 0; c < 3; c++) {
            Vec3 e;
            e[c] = h;
            gradient[c] = (energy(p + e) - energy(p - e)) / (2 * h);
        }
        EXPECT_NEAR((f + gradient).norm(), 0.0, 1e-4 * f.norm()) << p;
        EXPECT_LE(dot(f, Vec3(0, 0, -1)), 0.0) << p;
    }
}

TEST_F(BarrierAllPairsTest, TheForceDoesNotJumpFromOneFaceToTheOther) {
    for (const Height& height : {GROOVE, SHALLOW, SADDLE}) {
        load(scene(height, ALL));
        Vec3 before;
        const double z = atGap(0.0, 0.1, 0.02)[2];
        for (int k = 0; k <= 400; k++) {
            const Vec3 f = force(Vec3(1.0e-4 * (k - 200) / 2.0, 0.1, z));
            if (k > 0) EXPECT_LT((f - before).norm(), 0.02 * f.norm()) << k;
            before = f;
        }
    }
}

TEST_F(BarrierAllPairsTest, TheStiffnessIsPositiveAndAcrossAPlaneThatOfTheBarrier) {
    load(scene(FLAT, ALL));
    const double second = KAPPA * clampedLogBarrier(0.01, DHAT, FLOOR * DHAT).second;
    const Vec3 k = stiffness(Vec3(0.12, 0.31, RADIUS + 0.01), Vec3(0.3, 0.2, 1));
    EXPECT_NEAR((k - Vec3(0, 0, second)).norm(), 0.0, 1e-7 * second);

    for (const Height& height : {GROOVE, SHALLOW, SADDLE}) {
        load(scene(height, ALL));
        for (int i = 0; i < 20; i++) {
            const Vec3 p = atGap(0.03 * std::sin(1.7 * i), 0.4 * std::cos(2.9 * i), 0.01);
            for (int j = 0; j < 20; j++) {
                const Vec3 dx(std::sin(1.0 * j), std::cos(2.3 * j), std::sin(0.7 * j + 1.0));
                EXPECT_GE(dot(dx, stiffness(p, dx)), -1e-6 * second) << p;
            }
        }
    }
}

// The barriers taken away have a negative stiffness, which can win in the directions along the surface.
TEST_F(BarrierAllPairsTest, TheStiffnessIsPositiveInEveryDirectionOfARoughSurface) {
    load(scene(BUMPS, ALL));
    for (int i = 0; i < 300; i++) {
        const Vec3 p = atGap(0.6 * std::sin(1.7 * i), 0.6 * std::cos(2.9 * i), 0.004 + 0.03 * (i % 7) / 7.0);
        const Vec3 k[3] = {stiffness(p, Vec3(1, 0, 0)), stiffness(p, Vec3(0, 1, 0)), stiffness(p, Vec3(0, 0, 1))};
        const double largest = std::max({k[0].norm(), k[1].norm(), k[2].norm()});
        double smallest = 0.0;
        for (int j = 0; j < 4000; j++) {
            const double z = (j + 0.5) / 4000, r = std::sqrt(1 - z * z), a = 2.399963 * j;
            const Vec3 u(r * std::cos(a), r * std::sin(a), z);
            smallest = std::min(smallest, dot(u, k[0] * u[0] + k[1] * u[1] + k[2] * u[2]));
        }
        EXPECT_GE(smallest, -1e-6 * largest) << p;
    }
}

// Without the links to the geometries, a step along the closest face must stop before the other one.
TEST_F(BarrierAllPairsTest, TheStepIsLimitedByEveryFace) {
    load(scene(GROOVE, ALL));
    const Vec3 p = atGap(0.05, 0.1, 0.01), dx(-1, 0, -0.6);  // along the face x > 0, the closest
    force(p);
    for (State* state : {ball, surface}) {
        state->vRealloc(nullptr, sofa::core::VecDerivId(vecid::write_access::dx));
        state->resetVec(nullptr, vecid::write_access::dx);
    }
    sofa::helper::getWriteAccessor(*ball->write(vecid::write_access::dx))[0] = dx;
    const double alpha = barrier->largestStep(sofa::core::ConstMultiVecDerivId(vecid::read_access::dx), 0.1);
    EXPECT_GT(alpha, 0.0);
    EXPECT_LT(alpha, 0.1);
    force(p + dx * alpha);
    EXPECT_GT(barrier->smallestGap(), 0.0);
}

TEST_F(BarrierAllPairsTest, BehindTheSurfaceOrOnItOnlyTheClosestPointPushesBack) {
    for (const double height : {-0.02, 0.0, 1.0e-17}) {
        SCOPED_TRACE("height " + std::to_string(height));
        const Vec3 p(0.12, 0.31, height);
        load(scene(FLAT, CLOSEST));
        const Vec3 expected = force(p);
        const double gap = barrier->smallestGap();
        ASSERT_LT(gap, -RADIUS + 1e-12);
        ASSERT_GT(expected[2], 0.0);
        load(scene(FLAT, ALL));
        EXPECT_NEAR((force(p) - expected).norm(), 0.0, 1e-9 * expected.norm());
        EXPECT_NEAR(barrier->smallestGap(), gap, 1e-12);
    }
}

// With one pair per ball, Newton jumps from one face to the other and stops at the largest number of iterations.
TEST_F(BarrierAllPairsTest, ABallSettlesInAGroove) {
    for (const Height& height : {GROOVE, SHALLOW}) {
        load(scene(height, ALL, "", "0.02 0.1 0.65", -9810.0));
        for (unsigned i = 0; i < 100; i++) {
            sofa::simulation::node::animate(root.get(), root->getDt());
            ASSERT_TRUE(scheme->d_converged.getValue()) << "step " << i;
            EXPECT_LE(scheme->d_iterations.getValue(), 15u) << "step " << i;
        }
        const Vec3 x =
            sofa::helper::getReadAccessor(*ball->read(sofa::core::ConstVecCoordId(vecid::read_access::position)))[0];
        EXPECT_NEAR(x[0], 0.0, 1e-4);
        EXPECT_GT(barrier->smallestGap(), 0.0);
        EXPECT_NEAR(force(x)[2], MASS * 9810.0, 1e-3 * MASS * 9810.0);
    }
}

TEST_F(BarrierAllPairsTest, TheFrictionOnAMeshIsThatOfOnePlane) {
    const double normal = normalForce(0.01);
    for (const bool lag : {true, false}) {
        SCOPED_TRACE(lag ? "lagged" : "current normal force");
        load(scene(FLAT, ALL, friction(lag)));
        const Vec3 start(0.12, 0.31, RADIUS + 0.01);
        EXPECT_NEAR((force(start) - Vec3(0, 0, normal)).norm(), 0.0, 1e-8 * normal);
        // a slip within a triangle, then to another one
        for (const Vec3& slip : {Vec3(0.03, 0.04, 0), Vec3(0.3, 0.4, 0)}) {
            const Vec3 f = force(start + slip);
            EXPECT_NEAR((f - Vec3(-0.6 * MU * normal, -0.8 * MU * normal, normal)).norm(), 0.0, 1e-7 * normal) << slip;
        }
    }
}

TEST_F(BarrierAllPairsTest, TheFrictionOfAGrooveIsThatOfBothFaces) {
    for (const double slope : {0.6, 0.07}) {  // steep: the axis is out of range; shallow: its barrier is taken away
        SCOPED_TRACE("slope " + std::to_string(slope));
        load(scene([slope](double x, double) { return slope * std::abs(x); }, ALL, friction(true)));
        const Vec3 start = atGap(0.0, 0.1, 0.01);
        root->getChild("dynamics")->setTime(1.0);  // another step: the pairs are recorded again
        const Vec3 rest = force(start), moved = force(start + Vec3(0, 0.02, 0));
        // the slip is along the groove: MU times the normal force of each face, less that of the axis which they share
        const double height = start[2], cosine = 1.0 / std::sqrt(1.0 + slope * slope);
        const double axis = height - RADIUS < DHAT ? normalForce(height - RADIUS) : 0.0;
        EXPECT_EQ(axis > 0.0, slope < 0.1);
        const double expected = MU * (2.0 * normalForce(height * cosine - RADIUS) - axis);
        EXPECT_NEAR(rest[1], 0.0, 1e-6 * expected);
        EXPECT_NEAR(moved[1], -expected, 1e-6 * expected);
    }
}

TEST_F(BarrierAllPairsTest, TheLaggedForcesAreThoseOfThePositionsReached) {
    load(scene(FLAT, ALL, friction(true)));
    force(Vec3(0.12, 0.31, RADIUS + 0.01));
    const Vec3 lower(0.42, 0.31, RADIUS + 0.005);
    EXPECT_NEAR(force(lower)[0], -MU * normalForce(0.01), 1e-7 * normalForce(0.01));
    barrier->updateLaggedForces();
    EXPECT_NEAR(force(lower)[0], -MU * normalForce(0.005), 1e-7 * normalForce(0.005));
    EXPECT_NEAR(barrier->updateLaggedForces(), 0.0, 1e-9);
}

TEST_F(BarrierAllPairsTest, TheStiffnessIsConstantByDefault) {
    load(falling(10.0, 1.0, ""));
    for (unsigned i = 0; i < 50; i++) sofa::simulation::node::animate(root.get(), root->getDt());
    EXPECT_EQ(barrier->d_currentKappa.getValue(), KAPPA);
}

// Whatever the load and the first value of the stiffness, the contact settles around the gap asked for.
TEST_F(BarrierAllPairsTest, TheStiffnessFollowsTheLoad) {
    for (const double weight : {0.1, 10.0, 1000.0})
        for (const double factor : {1.0e-4, 1.0, 1.0e4}) {
            SCOPED_TRACE("weight " + std::to_string(weight) + ", factor " + std::to_string(factor));
            load(falling(weight, factor, "targetGap='0.5'"));
            for (unsigned i = 0; i < 200; i++) sofa::simulation::node::animate(root.get(), root->getDt());
            EXPECT_TRUE(scheme->d_converged.getValue());
            EXPECT_GT(barrier->smallestGap(), 0.24 * DHAT);
            EXPECT_LT(barrier->smallestGap(), 0.76 * DHAT);
            const Vec3 x = sofa::helper::getReadAccessor(
                *ball->read(sofa::core::ConstVecCoordId(vecid::read_access::position)))[0];
            EXPECT_NEAR(force(x)[2], weight, 1e-3 * weight);
        }
}

TEST_F(BarrierAllPairsTest, TheStiffnessDoesNotChangeWithinAStepNorTheFrictionWithIt) {
    load(scene(FLAT, ALL, friction(true) + " targetGap='0.5'"));
    Node* node = root->getChild("dynamics");
    const Vec3 p(0.12, 0.31, RADIUS + 0.1 * DHAT), slip(0.03, 0, 0);
    const double normal = normalForce(0.1 * DHAT);
    node->setTime(1.0);
    EXPECT_NEAR(force(p)[2], normal, 1e-7 * normal);
    EXPECT_NEAR(force(p)[2], normal, 1e-7 * normal);
    EXPECT_EQ(barrier->d_currentKappa.getValue(), KAPPA);

    node->setTime(2.0);  // the same force is now that of half the range
    force(p);
    const double kappa = barrier->d_currentKappa.getValue();
    EXPECT_NEAR(-kappa * clampedLogBarrier(0.5 * DHAT, DHAT, FLOOR * DHAT).first, normal, 1e-7 * normal);
    // the friction keeps the normal force that carried the ball at the end of the previous step
    EXPECT_NEAR(force(p + slip)[0], -MU * normal, 1e-7 * normal);

    barrier->reset();
    EXPECT_EQ(barrier->d_currentKappa.getValue(), KAPPA);
}

TEST_F(BarrierAllPairsTest, TheStiffnessStaysNearTheTargetAndRisesAHundredTimesAtMost) {
    load(scene(FLAT, ALL, "targetGap='0.5'"));
    Node* node = root->getChild("dynamics");
    double time = 1.0;
    const auto kappaAfter = [&](double gap) {
        force(Vec3(0.12, 0.31, RADIUS + gap * DHAT));
        node->setTime(time++);
        force(Vec3(0.12, 0.31, RADIUS + gap * DHAT));
        return barrier->d_currentKappa.getValue();
    };
    for (const double gap : {0.26, 0.4, 0.6, 0.74}) EXPECT_EQ(kappaAfter(gap), KAPPA) << gap;
    EXPECT_NEAR(kappaAfter(1.0e-3), 100.0 * KAPPA, 1e-6 * KAPPA);
}

TEST_F(BarrierAllPairsTest, TheTargetGapIsAFractionOfTheRange) {
    EXPECT_MSG_EMIT(Error);
    load(scene(FLAT, ALL, "targetGap='1.5'"));
}

// The gap at the end of a step that has not converged is not that of a load: without a bound the stiffness would be
// multiplied at each such step.
TEST_F(BarrierAllPairsTest, StepsThatDoNotConvergeRaiseTheStiffnessWithinABound) {
    load(replaced(falling(10.0, 1.0, "targetGap='0.5'"), "maxIterations='100'", "maxIterations='0'"));
    sofa::helper::getWriteAccessor(*ball->write(vecid::write_access::position))[0][2] = RADIUS + 0.01 * DHAT;
    for (unsigned i = 0; i < 3; i++) sofa::simulation::node::animate(root.get(), root->getDt());
    ASSERT_FALSE(scheme->d_converged.getValue());
    EXPECT_GT(barrier->d_currentKappa.getValue(), 10.0 * KAPPA);
    for (unsigned i = 0; i < 20; i++) sofa::simulation::node::animate(root.get(), root->getDt());
    EXPECT_LE(barrier->d_currentKappa.getValue(), 1.0001e4 * KAPPA);
}

// Lowered quickly, the stiffness would be too low at the next impact.
TEST_F(BarrierAllPairsTest, TheStiffnessIsLoweredByHalvesAtMost) {
    load(scene(FLAT, ALL, "targetGap='0.5'"));
    Node* node = root->getChild("dynamics");
    double kappa = KAPPA;
    for (unsigned i = 1; i < 5; i++) {
        node->setTime(i);
        force(Vec3(0.12, 0.31, RADIUS + 0.99 * DHAT));
        EXPECT_GE(barrier->d_currentKappa.getValue(), 0.4999 * kappa);
        kappa = barrier->d_currentKappa.getValue();
    }
    EXPECT_LT(kappa, 0.2 * KAPPA);
}

TEST_F(BarrierAllPairsTest, TheBeadsOfTheExampleSettleInTheGroove) {
    for (const bool all : {true, false}) {
        SCOPED_TRACE(all ? "as given" : "one pair per bead");
        root = sofa::simulation::node::load(EXAMPLES_DIR "/xml_scenes/grooveBeads.scn");
        ASSERT_NE(root, nullptr);
        Node* node = root->getChild("dynamics");
        barrier = dynamic_cast<BarrierContactForceField*>(node->getObject("barrier"));
        scheme = dynamic_cast<IncrementalPotentialIntegrationScheme*>(node->getObject("scheme"));
        ball = dynamic_cast<State*>(node->getChild("beads")->getObject("state"));
        detect = dynamic_cast<sofa::collisionalgorithm::ClosestProximityAlgorithm*>(root->getObject("detection"));
        ASSERT_NE(barrier, nullptr);
        ASSERT_NE(scheme, nullptr);
        ASSERT_NE(ball, nullptr);
        ASSERT_NE(detect, nullptr);
        if (!all) detect->d_allPairs.setValue(false);
        sofa::simulation::node::initRoot(root.get());
        unsigned unconverged = 0;
        for (unsigned i = 0; i < (all ? 400u : 60u); i++) {
            sofa::simulation::node::animate(root.get(), root->getDt());
            if (!scheme->d_converged.getValue()) unconverged++;
        }
        if (!all) {
            EXPECT_GT(unconverged, 10u);
            return;
        }
        EXPECT_EQ(unconverged, 0u);
        EXPECT_GT(barrier->smallestGap(), 0.0);
        EXPECT_LT(barrier->smallestGap(), barrier->d_dhat.getValue());
        for (const Vec3& x :
             sofa::helper::getReadAccessor(*ball->read(sofa::core::ConstVecCoordId(vecid::read_access::position))))
            EXPECT_NEAR(x[0], 0.0, 1e-2);
        doTearDown();
    }
}
