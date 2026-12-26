#include <CollisionAlgorithm/BaseGeometry.h>
#include <CollisionAlgorithm/algorithm/ClosestProximityAlgorithm.h>
#include <ConstraintGeometry/forcefield/BarrierContactForceField.h>
#include <ConstraintGeometry/solver/IncrementalPotentialIntegrationScheme.h>
#include <gtest/gtest.h>
#include <sofa/core/ExecParams.h>
#include <sofa/core/MechanicalParams.h>
#include <sofa/core/behavior/BaseLocalForceFieldMatrix.h>
#include <sofa/linearalgebra/FullVector.h>
#include <sofa/simulation/Node.h>
#include <sofa/simulation/common/SceneLoaderXML.h>
#include <sofa/testing/BaseSimulationTest.h>
#include <sofa/testing/TestMessageHandler.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <map>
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

std::string component(const std::string& input, const std::string& states, const std::string& more = "") {
    std::stringstream text;
    text << "<BarrierContactForceField name='barrier' input='" << input << "' handler='@surface/normals' "
         << "contactDistance='" << RADIUS << "' dhat='" << DHAT << "' kappa='" << KAPPA << "' floor='" << FLOOR
         << "' mechanicalStates='" << states << "' " << more << "/>";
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
                       double damping,
                       const std::string& obstacle = surface("<FixedProjectiveConstraint indices='0 1 2'/>")) {
    std::stringstream scene;
    scene << "<Node name='root' gravity='0 0 " << gravity << "' dt='" << dt << "'>"
          << "<DefaultAnimationLoop/><CollisionLoop/>"
          << "<ClosestProximityAlgorithm name='detect' from='@dynamics/ball/geometry' "
             "dest='@dynamics/surface/geometry' distance='1e6'/>"
          << "<Node name='dynamics'>"
          << "<IncrementalPotentialIntegrationScheme name='scheme' tolerance='1e-10' maxIterations='100' "
             "rayleighMass='"
          << damping << "'/><CGLinearSolver iterations='1000' tolerance='1e-14' threshold='1e-40'/>" << obstacle
          << "<Node name='ball'>"
          << "<MechanicalObject name='state' template='Vec3d' position='" << position << "' velocity='" << velocity
          << "'/><UniformMass totalMass='" << MASS << "'/><PointGeometry name='geometry' mstate='@state'/></Node>"
          << component("@/detect.collisionOutput", "@ball/state @surface/state") << "</Node></Node>";
    return scene.str();
}

/// The cube [0, 10]^3, fixed
std::string cube() {
    return "<Node name='surface'><TriangleSetTopologyContainer name='topology' "
           "position='0 0 0  10 0 0  0 10 0  10 10 0  0 0 10  10 0 10  0 10 10  10 10 10' "
           "triangles='0 2 1  1 2 3  4 5 6  5 7 6  0 1 4  1 5 4  2 6 3  3 6 7  0 4 2  2 4 6  1 3 5  3 7 5'/>"
           "<MechanicalObject name='state' template='Vec3d' position='@topology.position'/>"
           "<TriangleGeometry name='geometry' mstate='@state' topology='@topology'/>"
           "<GouraudTriangleNormalHandler name='normals' geometry='@geometry'/>"
           "<FixedProjectiveConstraint indices='0 1 2 3 4 5 6 7'/></Node>";
}

/// The plate [0, 10]^2 x [-1, 0], free side outside
std::string plate(const std::string& fixed = "0 1 2 3 4 5 6 7") {
    return "<Node name='surface'><TriangleSetTopologyContainer name='topology' "
           "position='0 0 -1  10 0 -1  0 10 -1  10 10 -1  0 0 0  10 0 0  0 10 0  10 10 0' "
           "triangles='0 2 1  1 2 3  4 5 6  5 7 6  0 1 4  1 5 4  2 6 3  3 6 7  0 4 2  2 4 6  1 3 5  3 7 5'/>"
           "<MechanicalObject name='state' template='Vec3d' position='@topology.position'/>"
           "<TriangleGeometry name='geometry' mstate='@state' topology='@topology'/>"
           "<GouraudTriangleNormalHandler name='normals' geometry='@geometry'/>"
           "<FixedProjectiveConstraint indices='" +
           fixed + "'/></Node>";
}

/// A body (the content of the node 'ball') and an obstacle, seen by a detection of short range; `links` for the barrier
std::string shortSighted(const std::string& body, const std::string& obstacle, const std::string& links,
                         bool prescribed = false) {
    return std::string("<Node name='root' gravity='0 0 0' dt='0.01'><DefaultAnimationLoop/><CollisionLoop/>") +
           "<ClosestProximityAlgorithm name='detect' from='@dynamics/ball/geometry' dest='@dynamics/surface/geometry' "
           "distance='0.6'/><Node name='dynamics'><IncrementalPotentialIntegrationScheme name='scheme' "
           "tolerance='1e-9' maxIterations='200' prescribedMotion='" +
           (prescribed ? "true" : "false") +
           "'/><CGLinearSolver iterations='1000' tolerance='1e-14' threshold='1e-40'/>" + obstacle +
           "<Node name='ball'>" + body + "</Node>" +
           component("@/detect.collisionOutput", "@ball/state @surface/state", links) + "</Node></Node>";
}

const std::string LINKS = "from='@ball/geometry' dest='@surface/geometry'";

/// Assembled matrix, for a comparison with the product of the matrix-free solvers
struct Entries : sofa::core::behavior::StiffnessMatrixAccumulator {
    std::map<std::pair<sofa::SignedIndex, sofa::SignedIndex>, double> values;
    void add(sofa::SignedIndex row, sofa::SignedIndex col, double value) override {
        values[{row, col}] += value;
    }
};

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

    /// The matrix given to the direct solvers, times a displacement, is what addDForce gives.
    /// To call after a force computation.
    void expectTheAssembledStiffnessIsThatOfAddDForce() {
        const auto& states = barrier->getMechanicalStates();
        std::vector<sofa::linearalgebra::FullVector<SReal>> dx(states.size()), df(states.size());
        for (std::size_t a = 0; a < states.size(); a++) {
            dx[a].resize(states[a]->getMatrixSize());
            df[a].resize(states[a]->getMatrixSize());
            for (sofa::Index i = 0; i < dx[a].size(); i++) dx[a].set(i, std::sin(1.0 + 3.0 * a + 1.7 * i));
            // as the solvers do: nothing else gives these vectors their size
            states[a]->vRealloc(nullptr, sofa::core::VecDerivId(vecid::write_access::dx));
            states[a]->vRealloc(nullptr, sofa::core::VecDerivId(vecid::write_access::dforce));
            states[a]->resetVec(nullptr, vecid::write_access::dforce);
            unsigned offset = 0;
            states[a]->copyFromBaseVector(vecid::write_access::dx, &dx[a], offset);
        }
        mparams.setKFactor(1.0);
        barrier->addDForce(&mparams, sofa::core::MultiVecDerivId(vecid::write_access::dforce),
                           sofa::core::ConstMultiVecDerivId(vecid::read_access::dx),
                           sofa::core::ConstMultiVecCoordId(vecid::read_access::position),
                           sofa::core::ConstMultiVecDerivId(vecid::read_access::velocity));

        std::vector<std::vector<Entries>> blocks(states.size(), std::vector<Entries>(states.size()));
        sofa::core::behavior::StiffnessMatrix matrix;
        for (std::size_t a = 0; a < states.size(); a++)
            for (std::size_t b = 0; b < states.size(); b++)
                matrix.setMatrixAccumulator(&blocks[a][b], states[a], states[b]);
        barrier->buildStiffnessMatrix(&matrix);

        for (std::size_t a = 0; a < states.size(); a++) {
            unsigned offset = 0;
            states[a]->copyToBaseVector(&df[a], vecid::read_access::dforce, offset);
            std::vector<double> product(df[a].size(), 0.0);
            for (std::size_t b = 0; b < states.size(); b++)
                for (const auto& [at, value] : blocks[a][b].values) {
                    ASSERT_LT(at.first, df[a].size());
                    ASSERT_LT(at.second, dx[b].size());
                    product[at.first] += value * dx[b][at.second];
                }
            double largest = 0.0;
            for (sofa::Index i = 0; i < df[a].size(); i++) largest = std::max(largest, std::abs(df[a][i]));
            ASSERT_GT(largest, 0.0) << states[a]->getPathName();
            for (sofa::Index i = 0; i < df[a].size(); i++)
                EXPECT_NEAR(product[i], df[a][i], 1.0e-10 * largest) << states[a]->getPathName() << ", line " << i;
        }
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

TEST_F(BarrierContactTest, TheStiffnessIsTheDerivativeOfTheForceAlongTheLineOfThePair) {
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
    for (unsigned body = 0; body < 4; body++) {
        EXPECT_NEAR(df[body][2], (fAfter[body][2] - fBefore[body][2]) / (2 * h), 1.0e-5 * df[0].norm())
            << "body " << body;
        // the change of direction of the line is left out: it would make the stiffness indefinite
        EXPECT_NEAR(std::hypot(df[body][0], df[body][1]), 0.0, 1.0e-12 * df[0].norm()) << "body " << body;
    }
    expectTheAssembledStiffnessIsThatOfAddDForce();
}

TEST_F(BarrierContactTest, BesideTheBorderTheGapIsTheDistance) {
    load(ballNearTheSurface());
    // level with the triangle or a little above, 1.5 away from its border x = 0: no contact
    for (const double height : {0.0, 0.3}) {
        Values x = REST;
        x[0] = Vec3(-1.5, 5, height);
        pairAt(x);
        EXPECT_EQ(force(x)[0], Vec3()) << "height " << height;
        EXPECT_NEAR(barrier->smallestGap(), std::hypot(1.5, height) - RADIUS, 1e-12);
    }
    // in the range of the barrier, the force goes from the border to the centre of the ball
    const Vec3 direction(-0.6, 0, 0.8);
    Values x = REST;
    x[0] = Vec3(0, 5, 0) + direction * (RADIUS + 0.005);
    pairAt(x);
    EXPECT_NEAR((force(x)[0] - direction * normalForce(0.005)).norm(), 0.0, 1e-9 * normalForce(0.005));
}

TEST_F(BarrierContactTest, TheRoundOffDoesNotDecideTheSideOfAPointInThePlaneOfTheFace) {
    load(ballNearTheSurface());
    // the triangle turned around (0, 5, 0), and the ball 1.5 away from the border x = 0
    for (unsigned i = 1; i <= 40; i++) {
        const Vec3 u(std::cos(0.07 * i), 0, std::sin(0.07 * i)), n(-u[2], 0, u[0]);
        Values x = {u * -1.5 + Vec3(0, 5, 0), Vec3(), u * 10.0, Vec3(0, 10, 0)};
        pairAt(x);
        force(x);
        EXPECT_NEAR(barrier->smallestGap(), 1.5 - RADIUS, 1e-9) << "turn " << i;
        // under the plane, even by little, the point has crossed
        x[0] -= n * 1.0e-6;
        pairAt(x);
        force(x);
        EXPECT_NEAR(barrier->smallestGap(), -1.0e-6 - RADIUS, 1e-9) << "turn " << i;
    }
}

TEST_F(BarrierContactTest, ABallFallsFreelyBesideACube) {
    // 0.02 away from the side x = 10 (twice the range of the barrier), from above the top to below the bottom
    load(movingBall(0.01, -981.0, "10.52 5 14", "0 0 0", 0.0, cube()), "dynamics");
    auto* scheme =
        dynamic_cast<IncrementalPotentialIntegrationScheme*>(root->getChild("dynamics")->getObject("scheme"));
    ASSERT_NE(scheme, nullptr);
    double velocity = 0.0, height = 14.0;
    while (height > -5.0) {
        velocity -= 981.0 * root->getDt();
        height += velocity * root->getDt();
        const Vec3 x = step();
        ASSERT_TRUE(scheme->d_converged.getValue()) << "height " << height;
        ASSERT_NEAR((x - Vec3(10.52, 5, height)).norm(), 0.0, 1e-6) << "height " << height;
    }
}

TEST_F(BarrierContactTest, OnFramesTheForceIsMinusTheGradientOfTheEnergyAndTheStiffnessIsAssembled) {
    // a curve given by two frames, lowest near its middle
    typedef sofa::defaulttype::Rigid3Types Rigid;
    const std::string frames = "2 3 1 0 0.149438 0 0.988771  6 3.5 1.1 0 -0.149438 0 0.988771";
    root = SceneLoaderXML::loadFromMemory(
        "testscene",
        ("<Node name='root'>" + surface() +
         "<Node name='ball'><EdgeSetTopologyContainer name='topology' position='2 3 1  6 3.5 1.1' edges='0 1'/>"
         "<MechanicalObject name='state' template='Rigid3d' position='" +
         frames +
         "'/><HermiteEdgeGeometry name='geometry' mstate='@state' topology='@topology'/></Node>"
         "<ClosestProximityAlgorithm name='detect' from='@ball/geometry' dest='@surface/geometry'/>" +
         component("@detect.collisionOutput", "@ball/state @surface/state") + "</Node>")
            .c_str());
    ASSERT_NE(root, nullptr);
    sofa::simulation::node::initRoot(root.get());
    barrier = dynamic_cast<BarrierContactForceField*>(root->getObject("barrier"));
    detect = dynamic_cast<sofa::collisionalgorithm::ClosestProximityAlgorithm*>(root->getObject("detect"));
    auto* rod = dynamic_cast<sofa::core::behavior::MechanicalState<Rigid>*>(root->getChild("ball")->getObject("state"));
    auto* geometry =
        dynamic_cast<sofa::collisionalgorithm::BaseGeometry*>(root->getChild("ball")->getObject("geometry"));
    ASSERT_NE(barrier, nullptr);
    ASSERT_NE(detect, nullptr);
    ASSERT_NE(rod, nullptr);
    ASSERT_NE(geometry, nullptr);

    Rigid::VecCoord x =
        sofa::helper::getReadAccessor(*rod->read(sofa::core::ConstVecCoordId(vecid::read_access::position))).ref();
    const auto evaluate = [&](const Rigid::VecCoord& at) {
        sofa::helper::getWriteOnlyAccessor(*rod->write(vecid::write_access::position)).wref() = at;
        auto f = sofa::helper::getWriteOnlyAccessor(*rod->write(vecid::write_access::force));
        f.resize(2);
        f[0] = f[1] = Rigid::Deriv();
        barrier->addForce(&mparams, sofa::core::MultiVecDerivId(vecid::write_access::force),
                          sofa::core::ConstMultiVecCoordId(vecid::read_access::position),
                          sofa::core::ConstMultiVecDerivId(vecid::read_access::velocity));
        return barrier->getPotentialEnergy(&mparams, sofa::core::ConstMultiVecCoordId(vecid::read_access::position));
    };
    const auto pair = [&] {
        geometry->prepareDetection();
        detect->doDetection();
        ASSERT_EQ(detect->d_output.getValue().size(), 1u);
    };
    pair();
    evaluate(x);
    for (auto& frame : x) frame.getCenter()[2] += 0.004 - barrier->smallestGap();
    evaluate(x);
    pair();
    evaluate(x);
    ASSERT_EQ(barrier->d_numActive.getValue(), 1);
    const Rigid::VecDeriv f =
        sofa::helper::getReadAccessor(*rod->read(sofa::core::ConstVecDerivId(vecid::read_access::force))).ref();
    expectTheAssembledStiffnessIsThatOfAddDForce();
    ASSERT_GT(f[0].getVOrientation().norm(), 0.1 * f[0].getVCenter().norm());  // the frames do bend the curve

    const double h = 1.0e-7;
    for (unsigned frame = 0; frame < 2; frame++)
        for (unsigned c = 0; c < 6; c++) {
            const auto moved = [&](double by) {
                Rigid::VecCoord y = x;
                Vec3 rotation;
                if (c < 3)
                    y[frame].getCenter()[c] += by;
                else {
                    rotation[c - 3] = by;
                    y[frame].getOrientation() =
                        sofa::type::Quat<SReal>::createQuaterFromEuler(rotation) * y[frame].getOrientation();
                }
                return evaluate(y);
            };
            EXPECT_NEAR(f[frame][c], -(moved(h) - moved(-h)) / (2 * h), 1.0e-5 * f[frame].getVCenter().norm())
                << "frame " << frame << ", coordinate " << c;
        }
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

TEST_F(BarrierContactTest, TheLargestStepCountsTheSurfaceWithoutAPair) {
    const std::string body =
        "<MechanicalObject name='state' template='Vec3d' position='2 5 1.9'/>"
        "<UniformMass totalMass='1e-3'/><PointGeometry name='geometry' mstate='@state'/>";
    for (const std::string& links : {std::string(), LINKS}) {
        load(shortSighted(body, surface(), links), "dynamics");
        write(vecid::write_access::dx, {Vec3(0.5, 0, -100), Vec3(), Vec3(), Vec3()});
        // a gap of 1.4, of which a tenth is kept
        EXPECT_NEAR(barrier->largestStep(sofa::core::ConstMultiVecDerivId(vecid::read_access::dx), 0.1),
                    links.empty() ? 1.0 : 0.9 * 1.4 / 100.0, 1e-9);
    }
}

TEST_F(BarrierContactTest, AFastBallDoesNotGoThroughAThinPlate) {
    // the detection sees the plate from 0.1 away: the ball jumps over that range, and over the plate
    for (const double motion : {2.0, 7.3, 40.0, 2000.0})
        for (const bool filtered : {true, false}) {
            SCOPED_TRACE("motion " + std::to_string(motion) + (filtered ? ", filtered" : ", not filtered"));
            const std::string body =
                "<MechanicalObject name='state' template='Vec3d' position='2.1 5.3 1.9' "
                "velocity='0 0 " +
                std::to_string(-100.0 * motion) +
                "'/><UniformMass totalMass='1e-3'/><PointGeometry name='geometry' mstate='@state'/>";
            load(shortSighted(body, plate(), filtered ? LINKS : ""), "dynamics");
            double lowest = 10.0;
            for (unsigned i = 0; i < 10; i++) lowest = std::min(lowest, step()[2] - RADIUS);
            if (filtered) {
                EXPECT_GT(lowest, 0.0);
                EXPECT_LT(lowest, DHAT);  // it did touch
            } else if (motion > 5.0) {
                EXPECT_LT(lowest, -1.0 - RADIUS);  // what the filter is for
            }
        }
}

TEST_F(BarrierContactTest, AFastEdgeWhoseEndsPassBesideThePlateIsStopped) {
    const std::string positions = "-5 5.3 1.9  15 5.3 1.9";
    const std::string body = "<EdgeSetTopologyContainer name='topology' position='" + positions +
                             "' edges='0 1'/><MechanicalObject name='state' template='Vec3d' position='" + positions +
                             "' velocity='0 0 -4000  0 0 -4000'/><UniformMass totalMass='1e-3'/>"
                             "<EdgeGeometry name='geometry' mstate='@state' topology='@topology'/>";
    load(shortSighted(body, plate(), LINKS), "dynamics");
    for (unsigned i = 0; i < 10; i++) {
        step();
        const auto x =
            sofa::helper::getReadAccessor(*ball->read(sofa::core::ConstVecCoordId(vecid::read_access::position)));
        // both ends beside the plate: the height of the edge above it, at the sides x = 0 and x = 10
        for (const double at : {0.25, 0.75}) ASSERT_GT(x[0][2] * (1.0 - at) + x[1][2] * at, RADIUS) << "step " << i;
    }
}

TEST_F(BarrierContactTest, APlateWrittenTheOtherSideOfTheBallPushesIt) {
    const std::string body =
        "<MechanicalObject name='state' template='Vec3d' position='2.1 5.3 1.9'/>"
        "<UniformMass totalMass='1e-3'/><PointGeometry name='geometry' mstate='@state'/>";
    load(shortSighted(body, plate(), LINKS, true), "dynamics");
    step();  // the scheme now knows the positions of the end of a step
    auto* surface = dynamic_cast<State*>(root->getChild("dynamics")->getChild("surface")->getObject("state"));
    ASSERT_NE(surface, nullptr);
    {
        auto x = sofa::helper::getWriteAccessor(*surface->write(vecid::write_access::position));
        for (unsigned i = 0; i < x.size(); i++) x[i][2] += 4.0;
    }
    EXPECT_GT(step()[2] - RADIUS, 4.0);
    EXPECT_NEAR(
        sofa::helper::getReadAccessor(*surface->read(sofa::core::ConstVecCoordId(vecid::read_access::position)))[4][2],
        4.0, 1e-9);
}

TEST_F(BarrierContactTest, ABallBehindAnOpenSurfaceComesBackThroughIt) {
    for (const std::string& links : {std::string(), LINKS}) {
        SCOPED_TRACE(links);
        const std::string body =
            "<MechanicalObject name='state' template='Vec3d' position='2.1 5.3 -0.05'/>"
            "<UniformMass totalMass='1e-3'/><PointGeometry name='geometry' mstate='@state'/>";
        load(shortSighted(body, surface("<FixedProjectiveConstraint indices='0 1 2'/>"), links), "dynamics");
        EXPECT_GT(step(5)[2] - RADIUS, 0.0);
    }
}

TEST_F(BarrierContactTest, TheFilterNeedsBothGeometries) {
    const std::string body =
        "<MechanicalObject name='state' template='Vec3d' position='2.1 5.3 1.9'/>"
        "<UniformMass totalMass='1e-3'/><PointGeometry name='geometry' mstate='@state'/>";
    for (const char* link : {"from='@ball/geometry'", "dest='@surface/geometry'"}) {
        EXPECT_MSG_EMIT(Error);
        load(shortSighted(body, plate(), link), "dynamics");
        EXPECT_NEAR(step()[2], 1.9, 1e-12);
    }
}

TEST_F(BarrierContactTest, TheFilterRefusesGeometriesThatItCannotSweep) {
    const std::string triangle =
        "<TriangleSetTopologyContainer name='topology' position='2 5 2  3 5 2  2 6 2' triangles='0 1 2'/>"
        "<MechanicalObject name='state' template='Vec3d' position='2 5 2  3 5 2  2 6 2'/><UniformMass "
        "totalMass='1e-3'/>"
        "<TriangleGeometry name='geometry' mstate='@state' topology='@topology'/>";
    const std::string point =
        "<MechanicalObject name='state' template='Vec3d' position='2.1 5.3 1.9'/>"
        "<UniformMass totalMass='1e-3'/><PointGeometry name='geometry' mstate='@state'/>";
    {
        EXPECT_MSG_EMIT(Error);
        load(shortSighted(triangle, plate(), LINKS), "dynamics");
    }
    {
        EXPECT_MSG_EMIT(Error);
        load(shortSighted(point, plate(), "from='@ball/geometry' dest='@ball/geometry'"), "dynamics");
    }
    EXPECT_MSG_NOEMIT(Error);
    load(shortSighted(point, plate(), LINKS), "dynamics");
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

TEST_F(BarrierContactTest, TheFastBeadsOfTheExampleStopOnThePlate) {
    for (const bool filtered : {true, false}) {
        SCOPED_TRACE(filtered ? "as given" : "without the links");
        root = sofa::simulation::node::load(EXAMPLES_DIR "/xml_scenes/thinPlate.scn");
        ASSERT_NE(root, nullptr);
        Node* node = root->getChild("dynamics");
        barrier = dynamic_cast<BarrierContactForceField*>(node->getObject("barrier"));
        auto* scheme = dynamic_cast<IncrementalPotentialIntegrationScheme*>(node->getObject("scheme"));
        ball = dynamic_cast<State*>(node->getChild("beads")->getObject("state"));
        ASSERT_NE(barrier, nullptr);
        ASSERT_NE(scheme, nullptr);
        ASSERT_NE(ball, nullptr);
        if (!filtered) {
            barrier->l_from.reset();
            barrier->l_dest.reset();
        }
        sofa::simulation::node::initRoot(root.get());
        std::vector<bool> through(6, false);
        for (unsigned i = 0; i < 30; i++) {
            step();
            ASSERT_TRUE(scheme->d_converged.getValue()) << "step " << i;
            const auto x =
                sofa::helper::getReadAccessor(*ball->read(sofa::core::ConstVecCoordId(vecid::read_access::position)));
            for (unsigned k = 0; k < 6; k++)
                if (x[k][2] <= 0.5) through[k] = true;
        }
        EXPECT_EQ(std::count(through.begin(), through.end(), true) > 0, !filtered);
        sofa::simulation::node::unload(root);
        root.reset();
    }
}
