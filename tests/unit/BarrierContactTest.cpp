#include <CollisionAlgorithm/BaseGeometry.h>
#include <CollisionAlgorithm/algorithm/ClosestProximityAlgorithm.h>
#include <ConstraintGeometry/forcefield/BarrierContactForceField.h>
#include <ConstraintGeometry/solver/IncrementalPotentialIntegrationScheme.h>
#include <gtest/gtest.h>
#include <sofa/core/ExecParams.h>
#include <sofa/core/MechanicalParams.h>
#include <sofa/simulation/Node.h>
#include <sofa/simulation/common/SceneLoaderXML.h>
#include <sofa/testing/BaseSimulationTest.h>
#include <sofa/testing/TestMessageHandler.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <sstream>
#include <string>
#include <vector>

using namespace sofa::constraintgeometry;
using sofa::simulation::Node;
using sofa::simulation::SceneLoaderXML;
using sofa::testing::BaseSimulationTest;
using sofa::type::Vec3;

namespace {

namespace vecid = sofa::core::vec_id;

constexpr double RADIUS = 0.5, DHAT = 0.01, KAPPA = 1.0e6, FLOOR = 1.0e-3, MASS = 1.0e-3;

/// normal force of the barrier at a gap
double normalForce(double gap) {
    return -KAPPA * clampedLogBarrier(gap, DHAT, FLOOR * DHAT).first;
}

std::string component(const std::string& input, const std::string& states) {
    std::stringstream text;
    text << "<BarrierContactForceField name='barrier' input='" << input << "' handler='@surface/normals' "
         << "contactDistance='" << RADIUS << "' dhat='" << DHAT << "' kappa='" << KAPPA << "' floor='" << FLOOR
         << "' mechanicalStates='" << states << "'/>";
    return text.str();
}

/// One triangle in the plane z = 0, free side z > 0
std::string surface(const std::string& more = "") {
    return "<Node name='surface'>"
           "<TriangleSetTopologyContainer name='topology' position='0 0 0  10 0 0  0 10 0' triangles='0 1 2'/>"
           "<MechanicalObject name='state' template='Vec3d' position='0 0 0  10 0 0  0 10 0'/>"
           "<TriangleGeometry name='geometry' mstate='@state' topology='@topology'/>"
           "<GouraudTriangleNormalHandler name='normals' geometry='@geometry'/>" +
           more + "</Node>";
}

/// A ball (a point and its radius) near the triangle, without solver
std::string ballNearTheSurface() {
    return "<Node name='root' gravity='0 0 0' dt='0.01'>" + surface() +
           "<Node name='ball'><MechanicalObject name='state' template='Vec3d' position='2 5 0.505'/>"
           "<PointGeometry name='geometry' mstate='@state'/></Node>"
           "<ClosestProximityAlgorithm name='detect' from='@ball/geometry' dest='@surface/geometry' distance='1e6'/>" +
           component("@detect.collisionOutput", "@ball/state @surface/state") + "</Node>";
}

/// A ball of mass MASS that moves above the fixed triangle, integrated by the scheme of IPC
std::string movingBall(double dt, double gravity, const std::string& position, const std::string& velocity,
                       double damping) {
    std::stringstream scene;
    scene << "<Node name='root' gravity='0 0 " << gravity << "' dt='" << dt << "'>"
          << "<DefaultAnimationLoop/><CollisionLoop/>"
          << "<ClosestProximityAlgorithm name='detect' from='@dynamics/ball/geometry' "
             "dest='@dynamics/surface/geometry' distance='1e6'/>"
          << "<Node name='dynamics'>"
          << "<IncrementalPotentialIntegrationScheme name='scheme' tolerance='1e-10' maxIterations='100' "
             "rayleighMass='"
          << damping << "'/><CGLinearSolver iterations='1000' tolerance='1e-14' threshold='1e-40'/>"
          << surface("<FixedProjectiveConstraint indices='0 1 2'/>") << "<Node name='ball'>"
          << "<MechanicalObject name='state' template='Vec3d' position='" << position << "' velocity='" << velocity
          << "'/><UniformMass totalMass='" << MASS << "'/><PointGeometry name='geometry' mstate='@state'/></Node>"
          << component("@/detect.collisionOutput", "@ball/state @surface/state") << "</Node></Node>";
    return scene.str();
}

/// Positions, displacements or forces of the ball, then of the three corners of the triangle
typedef std::array<Vec3, 4> Values;

const Values REST = {Vec3(2, 5, RADIUS + 0.005), Vec3(0, 0, 0), Vec3(10, 0, 0), Vec3(0, 10, 0)};
const Values TILTED = {Vec3(2.1, 4.8, RADIUS + 0.23), Vec3(0.1, 0, 0.2), Vec3(9.8, 0.3, 0.6), Vec3(-0.2, 10, 0.1)};

}  // namespace

class BarrierContactTest : public BaseSimulationTest {
public:
    typedef sofa::core::behavior::MechanicalState<sofa::defaulttype::Vec3Types> State;

    Node::SPtr root;
    BarrierContactForceField* barrier = nullptr;
    sofa::collisionalgorithm::ClosestProximityAlgorithm* detect = nullptr;
    sofa::collisionalgorithm::BaseGeometry* triangle = nullptr;
    State* ball = nullptr;
    State* corners = nullptr;
    sofa::core::MechanicalParams mparams;

    void doSetUp() override {
        this->loadPlugins({"Sofa.Component.StateContainer", "Sofa.Component.Mass",
                           "Sofa.Component.SolidMechanics.Spring", "Sofa.Component.Visual",
                           "Sofa.Component.LinearSolver.Iterative", "Sofa.Component.Constraint.Projective",
                           "Sofa.Component.Topology.Container.Dynamic", "CollisionAlgorithm", "ConstraintGeometry"});
    }

    void doTearDown() override {
        if (root) sofa::simulation::node::unload(root);
        root.reset();
    }

    /// Finds the components in the node that holds them
    void load(const std::string& scene, const std::string& holder = "") {
        doTearDown();
        root = SceneLoaderXML::loadFromMemory("testscene", scene.c_str());
        ASSERT_NE(root, nullptr);
        sofa::simulation::node::initRoot(root.get());
        Node* node = holder.empty() ? root.get() : root->getChild(holder);
        barrier = dynamic_cast<BarrierContactForceField*>(node->getObject("barrier"));
        ball = dynamic_cast<State*>(node->getChild("ball")->getObject("state"));
        corners = dynamic_cast<State*>(node->getChild("surface")->getObject("state"));
        triangle =
            dynamic_cast<sofa::collisionalgorithm::BaseGeometry*>(node->getChild("surface")->getObject("geometry"));
        detect = dynamic_cast<sofa::collisionalgorithm::ClosestProximityAlgorithm*>(root->getObject("detect"));
        ASSERT_NE(barrier, nullptr);
        ASSERT_NE(ball, nullptr);
        ASSERT_NE(corners, nullptr);
        ASSERT_NE(triangle, nullptr);
        ASSERT_NE(detect, nullptr);
    }

    template <class ID>
    void write(ID id, const Values& values) {
        auto b = sofa::helper::getWriteOnlyAccessor(*ball->write(id));
        auto c = sofa::helper::getWriteOnlyAccessor(*corners->write(id));
        b.resize(1);
        c.resize(3);
        b[0] = values[0];
        for (unsigned i = 0; i < 3; i++) c[i] = values[i + 1];
    }

    Values read(sofa::core::VecDerivId id) const {
        const auto b = sofa::helper::getReadAccessor(*ball->read(sofa::core::ConstVecDerivId(id)));
        const auto c = sofa::helper::getReadAccessor(*corners->read(sofa::core::ConstVecDerivId(id)));
        return {b[0], c[0], c[1], c[2]};
    }

    /// Pairs the ball with the triangle, whose normal is that of these positions until the next call
    void pairAt(const Values& x) {
        write(vecid::write_access::position, x);
        triangle->prepareDetection();
        detect->doDetection();
        ASSERT_EQ(detect->d_output.getValue().size(), 1u);
    }

    Values force(const Values& x) {
        write(vecid::write_access::position, x);
        write(vecid::write_access::force, Values());
        barrier->addForce(&mparams, sofa::core::MultiVecDerivId(vecid::write_access::force),
                          sofa::core::ConstMultiVecCoordId(vecid::read_access::position),
                          sofa::core::ConstMultiVecDerivId(vecid::read_access::velocity));
        return read(vecid::write_access::force);
    }

    double energy(const Values& x) {
        force(x);
        return barrier->getPotentialEnergy(&mparams, sofa::core::ConstMultiVecCoordId(vecid::read_access::position));
    }

    Vec3 step(unsigned count = 1) {
        for (unsigned i = 0; i < count; i++) sofa::simulation::node::animate(root.get(), root->getDt());
        return sofa::helper::getReadAccessor(*ball->read(sofa::core::ConstVecCoordId(vecid::read_access::position)))[0];
    }
};

TEST_F(BarrierContactTest, TheForcePushesTheBallToTheFreeSideAndIsSharedByTheCorners) {
    load(ballNearTheSurface());
    pairAt(REST);
    const Values f = force(REST);
    const double normal = normalForce(0.005);
    EXPECT_NEAR((f[0] - Vec3(0, 0, normal)).norm(), 0.0, 1e-9 * normal);
    // the ball is above (2, 5): barycentric coordinates 0.3, 0.2, 0.5
    EXPECT_NEAR((f[1] + f[0] * 0.3).norm(), 0.0, 1e-9 * normal);
    EXPECT_NEAR((f[2] + f[0] * 0.2).norm(), 0.0, 1e-9 * normal);
    EXPECT_NEAR((f[3] + f[0] * 0.5).norm(), 0.0, 1e-9 * normal);
    EXPECT_NEAR(barrier->smallestGap(), 0.005, 1e-12);
    EXPECT_EQ(barrier->d_numActive.getValue(), 1);

    Values away = REST;
    away[0][2] = RADIUS + 1.01 * DHAT;
    EXPECT_EQ(force(away)[0], Vec3());
    EXPECT_EQ(barrier->d_numActive.getValue(), 0);
    EXPECT_NEAR(barrier->smallestGap(), 1.01 * DHAT, 1e-12);
}

TEST_F(BarrierContactTest, ABallThroughTheSurfaceIsPushedBack) {
    load(ballNearTheSurface());
    // the surface of the ball is through the triangle, then its centre too
    for (const double height : {0.4, -0.2}) {
        Values x = REST;
        x[0][2] = height;
        pairAt(x);
        EXPECT_GT(force(x)[0][2], normalForce(FLOOR * DHAT)) << "height " << height;
        EXPECT_NEAR(barrier->smallestGap(), height - RADIUS, 1e-12);
    }
}

TEST_F(BarrierContactTest, TheForceIsMinusTheGradientOfTheEnergy) {
    load(ballNearTheSurface());
    pairAt(TILTED);
    const double gapWithoutOffset = [this] {
        force(TILTED);
        return barrier->smallestGap();
    }();
    Values x = TILTED;
    x[0][2] += 0.004 - gapWithoutOffset;  // in the range of the barrier
    pairAt(x);
    const Values f = force(x);
    ASSERT_EQ(barrier->d_numActive.getValue(), 1);
    ASSERT_GT(std::hypot(f[0][0], f[0][1]), 1.0);  // the normal is not an axis of the frame

    const double h = 1.0e-7;
    for (unsigned body = 0; body < 4; body++)
        for (unsigned c = 0; c < 3; c++) {
            Values before = x, after = x;
            before[body][c] -= h;
            after[body][c] += h;
            const double slope = (energy(after) - energy(before)) / (2 * h);
            EXPECT_NEAR(f[body][c], -slope, 1.0e-5 * f[0].norm()) << "body " << body << ", coordinate " << c;
        }
}

TEST_F(BarrierContactTest, TheStiffnessIsTheDerivativeOfTheForce) {
    load(ballNearTheSurface());
    pairAt(REST);
    const Values dx = {Vec3(0.3, -0.5, 0.7), Vec3(-0.2, 0.4, 0.1), Vec3(0.6, 0.2, -0.3), Vec3(0.1, -0.4, 0.2)};
    const double h = 1.0e-8;
    Values before = REST, after = REST;
    for (unsigned body = 0; body < 4; body++) {
        before[body] -= dx[body] * h;
        after[body] += dx[body] * h;
    }
    const Values fBefore = force(before), fAfter = force(after);

    force(REST);  // the stiffness is that of the last force computation
    write(vecid::write_access::dx, dx);
    write(vecid::write_access::dforce, Values());
    mparams.setKFactor(1.0);
    barrier->addDForce(&mparams, sofa::core::MultiVecDerivId(vecid::write_access::dforce),
                       sofa::core::ConstMultiVecDerivId(vecid::read_access::dx),
                       sofa::core::ConstMultiVecCoordId(vecid::read_access::position),
                       sofa::core::ConstMultiVecDerivId(vecid::read_access::velocity));
    const Values df = read(vecid::write_access::dforce);
    ASSERT_GT(df[0].norm(), 1.0);
    for (unsigned body = 0; body < 4; body++)
        EXPECT_NEAR((df[body] - (fAfter[body] - fBefore[body]) / (2 * h)).norm(), 0.0, 1.0e-5 * df[0].norm())
            << "body " << body;
}

TEST_F(BarrierContactTest, TheLargestStepLeavesTheKeptFractionOfTheGap) {
    load(ballNearTheSurface());
    Values x = REST;
    x[0][2] = RADIUS + 0.05;
    pairAt(x);
    force(x);
    const auto largest = [this](const Vec3& ofTheBall, const Vec3& ofTheTriangle) {
        write(vecid::write_access::dx, {ofTheBall, ofTheTriangle, ofTheTriangle, ofTheTriangle});
        return barrier->largestStep(sofa::core::ConstMultiVecDerivId(vecid::read_access::dx), 0.1);
    };
    // 0.05 - alpha 0.1 = 0.1 * 0.05; the tangential part of the displacement does not count
    EXPECT_NEAR(largest(Vec3(7, 3, -0.1), Vec3()), 0.45, 1e-9);
    EXPECT_NEAR(largest(Vec3(), Vec3(0, 0, 0.1)), 0.45, 1e-9);
    EXPECT_DOUBLE_EQ(largest(Vec3(0, 0, -0.04), Vec3()), 1.0);
    EXPECT_DOUBLE_EQ(largest(Vec3(0, 0, 5), Vec3()), 1.0);
    EXPECT_DOUBLE_EQ(largest(Vec3(0, 0, -5), Vec3(0, 0, -5)), 1.0);
}

TEST_F(BarrierContactTest, AHeavyBallRestsWhereTheBarrierCarriesIt) {
    const double gravity = -9810.0;
    load(movingBall(0.01, gravity, "2 5 0.6", "0 0 0", 20.0), "dynamics");
    const Vec3 x = step(600);

    double low = FLOOR * DHAT, high = DHAT;  // the force of the barrier decreases from low to high
    for (unsigned i = 0; i < 200; i++) {
        const double middle = 0.5 * (low + high);
        (normalForce(middle) > MASS * std::abs(gravity) ? low : high) = middle;
    }
    EXPECT_NEAR(x[2] - RADIUS, low, 1.0e-7);
    EXPECT_NEAR(x[0], 2.0, 1e-9);
    EXPECT_NEAR(x[1], 5.0, 1e-9);
}

TEST_F(BarrierContactTest, ABallThrownAtTheSurfaceStaysOnTheFreeSide) {
    // free flights of 2, 20 and 2000 times the gap to the surface in one step
    for (const char* velocity : {"0 0 -20", "0 0 -200", "0 0 -20000"}) {
        SCOPED_TRACE(velocity);
        load(movingBall(0.01, 0.0, "2 5 0.6", velocity, 0.0), "dynamics");
        double smallest = 1.0;
        for (unsigned i = 0; i < 20; i++) smallest = std::min(smallest, step()[2] - RADIUS);
        EXPECT_GT(smallest, 0.0);
        EXPECT_LT(smallest, DHAT);  // it did touch
    }
}

TEST_F(BarrierContactTest, TheNormalMayHaveAnyLengthButNotBeNull) {
    const auto scene = [](const std::string& normal) {
        return "<Node name='root'><Node name='surface'>"
               "<MechanicalObject name='state' template='Vec3d' position='0 0 0'/>"
               "<PointGeometry name='geometry' mstate='@state'/>"
               "<VectorPointNormalHandler name='normals' geometry='@geometry' normals='" +
               normal +
               "'/></Node><Node name='ball'>"
               "<MechanicalObject name='state' template='Vec3d' position='0 0 0.505'/>"
               "<PointGeometry name='geometry' mstate='@state'/></Node>"
               "<ClosestProximityAlgorithm name='detect' from='@ball/geometry' dest='@surface/geometry'/>" +
               component("@detect.collisionOutput", "@ball/state @surface/state") + "</Node>";
    };
    const auto addForce = [this] {
        detect->doDetection();
        ASSERT_EQ(detect->d_output.getValue().size(), 1u);
        barrier->addForce(&mparams, sofa::core::MultiVecDerivId(vecid::write_access::force),
                          sofa::core::ConstMultiVecCoordId(vecid::read_access::position),
                          sofa::core::ConstMultiVecDerivId(vecid::read_access::velocity));
    };
    load(scene("0 0 -3"));
    addForce();
    EXPECT_NEAR(barrier->smallestGap(), 0.005, 1e-12);

    load(scene("0 0 0"));
    {
        EXPECT_MSG_EMIT(Warning);
        addForce();
    }
    EXPECT_EQ(barrier->d_numActive.getValue(), 0);
}

TEST_F(BarrierContactTest, TheBarrierCarriesTheWeightOfTheExample) {
    root = sofa::simulation::node::load(EXAMPLES_DIR "/xml_scenes/barrierContact.scn");
    ASSERT_NE(root, nullptr);
    sofa::simulation::node::initRoot(root.get());
    Node* node = root->getChild("dynamics");
    barrier = dynamic_cast<BarrierContactForceField*>(node->getObject("barrier"));
    auto* scheme = dynamic_cast<IncrementalPotentialIntegrationScheme*>(node->getObject("scheme"));
    ball = dynamic_cast<State*>(node->getChild("beads")->getObject("state"));
    ASSERT_NE(barrier, nullptr);
    ASSERT_NE(scheme, nullptr);
    ASSERT_NE(ball, nullptr);

    double smallest = barrier->d_dhat.getValue();
    unsigned unconverged = 0;
    for (unsigned i = 0; i < 400; i++) {
        step();
        smallest = std::min(smallest, barrier->smallestGap());
        if (!scheme->d_converged.getValue()) unconverged++;
    }
    EXPECT_GT(smallest, 0.0);
    EXPECT_EQ(unconverged, 0u);
    EXPECT_EQ(barrier->d_numActive.getValue(), 6);

    double carried = 0.0;
    for (const Vec3& x :
         sofa::helper::getReadAccessor(*ball->read(sofa::core::ConstVecCoordId(vecid::read_access::position))))
        carried -= 1.0e8 * clampedLogBarrier(x[2] - 0.5, 0.05, 1.0e-3 * 0.05).first;
    EXPECT_NEAR(carried, 6 * 9810.0, 1.0e-3 * 6 * 9810.0);
}
