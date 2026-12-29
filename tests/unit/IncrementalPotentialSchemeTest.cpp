#include <ConstraintGeometry/forcefield/BarrierFunction.h>
#include <ConstraintGeometry/solver/IncrementalPotentialIntegrationScheme.h>
#include <gtest/gtest.h>
#include <sofa/core/ExecParams.h>
#include <sofa/core/behavior/BaseMechanicalState.h>
#include <sofa/simulation/Node.h>
#include <sofa/simulation/common/SceneLoaderXML.h>
#include <sofa/testing/BaseSimulationTest.h>

#include <algorithm>
#include <cmath>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

// Cases of the incremental potential scheme with a known answer

using namespace sofa::constraintgeometry;
using sofa::simulation::Node;
using sofa::simulation::SceneLoaderXML;
using sofa::testing::BaseSimulationTest;

namespace {

typedef sofa::core::behavior::MechanicalState<sofa::defaulttype::Vec3Types> State;

constexpr double CLEARANCE = 0.1, DHAT = 0.01, KAPPA = 1.0e6, MASS = 1.0e-3;

const char* SOLVER = "<CGLinearSolver name='cg' iterations='1000' tolerance='1e-14' threshold='1e-40'/>";

/// Three points on springs to their rest place, under gravity
std::string springs(const std::string& scheme, double dt, double rayleighMass, double rayleighStiffness,
                    double massRayleigh, double springRayleigh) {
    std::stringstream scene;
    scene << "<Node name='root' gravity='0 -9810 0' dt='" << dt << "'><DefaultAnimationLoop/><Node name='points'>"
          << "<" << scheme << " name='scheme' rayleighMass='" << rayleighMass << "' rayleighStiffness='"
          << rayleighStiffness << "'"
          << (scheme == "IncrementalPotentialIntegrationScheme" ? " tolerance='1e-10' updateDetection='false'" : "")
          << "/>" << SOLVER
          << "<MechanicalObject name='state' template='Vec3d' position='0 0 0  1 0 0  2 0 0' "
             "velocity='0 0 0  3 1 0  0 0 -5'/>"
          << "<UniformMass totalMass='0.3' rayleighMass='" << massRayleigh << "'/>"
          << "<RestShapeSpringsForceField stiffness='50' rayleighStiffness='" << springRayleigh << "'/>"
          << "</Node></Node>";
    return scene.str();
}

/// A point of mass MASS in a straight tube along x, held by the barrier
std::string tube(double dt, double gravity, const std::string& velocity, double damping,
                 const std::string& options = "") {
    std::stringstream scene;
    scene << "<Node name='root' gravity='0 " << gravity << " 0' dt='" << dt << "'>"
          << "<DefaultAnimationLoop/><CollisionLoop/>"
          << "<ClosestProximityAlgorithm name='detect' from='@dynamics/point/geometry' "
             "dest='@dynamics/axis/geometry' distance='1e6'/>"
          << "<Node name='dynamics'>"
          << "<IncrementalPotentialIntegrationScheme name='scheme' tolerance='1e-10' maxIterations='100' "
             "rayleighMass='"
          << damping << "' " << options << "/>" << SOLVER << "<Node name='axis'>"
          << "<EdgeSetTopologyContainer name='topology' position='-10 0 0  10 0 0' edges='0 1'/>"
          << "<MechanicalObject name='state' template='Vec3d' position='-10 0 0  10 0 0'/>"
          << "<EdgeGeometry name='geometry' mstate='@state' topology='@topology'/>"
          << "<EdgeNormalHandler name='tangent' geometry='@geometry'/>"
          << "<FixedProjectiveConstraint indices='0 1'/>"
          << "</Node><Node name='point'>"
          << "<MechanicalObject name='state' template='Vec3d' position='0 0 0' velocity='" << velocity << "'/>"
          << "<UniformMass totalMass='" << MASS << "'/>"
          << "<PointGeometry name='geometry' mstate='@state'/></Node>"
          << "<BarrierClearanceForceField name='barrier' input='@/detect.collisionOutput' handler='@axis/tangent' "
          << "clearance='" << CLEARANCE << "' dhat='" << DHAT << "' kappa='" << KAPPA << "' floor='1e-3' "
          << "mechanicalStates='@point/state @axis/state'/>"
          << "</Node></Node>";
    return scene.str();
}

/// Two points on a spring along x: the first one is fixed and only moved by writing its position
std::string pulled(double dt, double stiffnessRayleigh, bool prescribedMotion) {
    std::stringstream scene;
    scene << "<Node name='root' gravity='0 0 0' dt='" << dt << "'><DefaultAnimationLoop/><Node name='points'>"
          << "<IncrementalPotentialIntegrationScheme name='scheme' tolerance='1e-11' updateDetection='false' "
             "rayleighStiffness='"
          << stiffnessRayleigh << "' prescribedMotion='" << (prescribedMotion ? "true" : "false") << "'/>" << SOLVER
          << "<MechanicalObject name='state' template='Vec3d' position='0 0 0  1 0 0'/>"
          << "<UniformMass totalMass='0.2'/><SpringForceField spring='0 1 50 0 1'/>"
          << "<FixedProjectiveConstraint indices='0'/></Node></Node>";
    return scene.str();
}

constexpr double STRUT_K = 100.0, STRUT_START = 0.5, STRUT_LOAD = 50.0, STRUT_INERTIA = 0.5;  // m / h^2 = 0.5 k

/// A point tied by a spring of length 1 to a fixed one, and pushed sideways.  At the length 0.5, the compression makes
/// the lateral stiffness of the spring, k (1 - 1 / 0.5) = -k, larger than the inertia: the exact matrix is indefinite.
std::string strut(const std::string& geometricStiffness, const std::string& options = "", double start = STRUT_START,
                  double rayleigh = 0.0, double load = STRUT_LOAD) {
    std::stringstream scene;
    scene << "<Node name='root' gravity='0 0 0' dt='0.1'><DefaultAnimationLoop/><Node name='points'>"
          << "<IncrementalPotentialIntegrationScheme name='scheme' tolerance='1e-10' maxIterations='200' "
             "updateDetection='false' "
          << options << "/><SparseLDLSolver template='CompressedRowSparseMatrixd'/>"
          << "<MechanicalObject name='state' template='Vec3d' position='0 0 0  " << start << " 0 0'/>"
          << "<UniformMass vertexMass='" << STRUT_INERTIA * STRUT_K * 0.01 << "'/>"
          << "<FixedProjectiveConstraint indices='0'/>"
          << "<ConstantForceField indices='1' forces='0 " << load << " 0'/><Node name='length'>"
          << "<EdgeSetTopologyContainer edges='0 1'/><MechanicalObject name='state' template='Vec1d'/>"
          << "<RestShapeSpringsForceField stiffness='" << STRUT_K << "' rayleighStiffness='" << rayleigh << "'/>"
          << "<DistanceMapping name='mapping' input='@../state' output='@state' computeDistance='false' "
             "restLengths='1' geometricStiffness='"
          << geometricStiffness << "'/></Node></Node></Node>";
    return scene.str();
}

double barrierForce(double gap) {
    return -KAPPA * clampedLogBarrier(gap, DHAT, 1.0e-3 * DHAT).first;
}

}  // namespace

class IncrementalPotentialSchemeTest : public BaseSimulationTest {
public:
    Node::SPtr root;

    void doSetUp() override {
        this->loadPlugins({"Sofa.Component.StateContainer", "Sofa.Component.Mass",
                           "Sofa.Component.SolidMechanics.Spring", "Sofa.Component.IntegrationScheme.Backward",
                           "Sofa.Component.LinearSolver.Iterative", "Sofa.Component.LinearSolver.Direct",
                           "Sofa.Component.Mapping.NonLinear", "Sofa.Component.MechanicalLoad",
                           "Sofa.Component.Constraint.Projective", "Sofa.Component.Topology.Container.Dynamic",
                           "CollisionAlgorithm", "ConstraintGeometry"});
    }

    void doTearDown() override {
        unload();
    }

    void unload() {
        if (root) sofa::simulation::node::unload(root);
        root.reset();
    }

    bool load(const std::string& scene) {
        unload();
        root = SceneLoaderXML::loadFromMemory("testscene", scene.c_str());
        if (!root) return false;
        sofa::simulation::node::initRoot(root.get());
        return true;
    }

    void step() {
        sofa::simulation::node::animate(root.get(), root->getDt());
    }

    /// positions and velocities of a state, after each step
    std::vector<double> history(const std::string& scene, unsigned steps) {
        std::vector<double> values;
        if (!load(scene)) return values;
        auto* state = dynamic_cast<State*>(root->getChild("points")->getObject("state"));
        if (!state) return values;
        for (unsigned i = 0; i < steps; i++) {
            step();
            const auto x = sofa::helper::getReadAccessor(
                *state->read(sofa::core::ConstVecCoordId(sofa::core::vec_id::read_access::position)));
            const auto v = sofa::helper::getReadAccessor(
                *state->read(sofa::core::ConstVecDerivId(sofa::core::vec_id::read_access::velocity)));
            for (unsigned p = 0; p < x.size(); p++)
                for (unsigned c = 0; c < 3; c++) {
                    values.push_back(x[p][c]);
                    values.push_back(v[p][c]);
                }
        }
        return values;
    }
};

TEST_F(IncrementalPotentialSchemeTest, OnALinearSystemAStepIsThatOfImplicitEuler) {
    struct Damping {
        double mass, stiffness, componentMass, componentStiffness;
    };
    for (const double dt : {0.01, 0.1})
        for (const Damping& d : {Damping{0, 0, 0, 0}, Damping{0.5, 0.02, 0, 0}, Damping{0, 0, 0.5, 0.02}}) {
            // EulerImplicit puts the coefficients of the components in its matrix only: give them to the scheme
            const std::vector<double> reference =
                history(springs("EulerImplicitIntegrationScheme", dt, d.mass + d.componentMass,
                                d.stiffness + d.componentStiffness, 0, 0),
                        50);
            const std::vector<double> result = history(springs("IncrementalPotentialIntegrationScheme", dt, d.mass,
                                                               d.stiffness, d.componentMass, d.componentStiffness),
                                                       50);
            ASSERT_FALSE(reference.empty());
            ASSERT_EQ(result.size(), reference.size());
            double error = 0.0, size = 0.0, motion = 0.0;
            for (std::size_t i = 0; i < reference.size(); i++) {
                error = std::max(error, std::abs(result[i] - reference[i]));
                size = std::max(size, std::abs(reference[i]));
                motion = std::max(motion, std::abs(reference[i] - reference[i % 18]));
            }
            EXPECT_GT(motion, 1.0e-3);
            EXPECT_LT(error, 1.0e-8 * size) << "dt " << dt << ", damping " << d.mass << ' ' << d.stiffness << ' '
                                            << d.componentMass << ' ' << d.componentStiffness;
        }
}

TEST_F(IncrementalPotentialSchemeTest, AWeightRestsWhereTheBarrierCarriesIt) {
    const double gravity = -9810.0;
    ASSERT_TRUE(load(tube(0.01, gravity, "0 0 0", 20.0)));
    auto* scheme =
        dynamic_cast<IncrementalPotentialIntegrationScheme*>(root->getChild("dynamics")->getObject("scheme"));
    auto* state = dynamic_cast<State*>(root->getChild("dynamics")->getChild("point")->getObject("state"));
    ASSERT_NE(scheme, nullptr);
    ASSERT_NE(state, nullptr);
    unsigned unconverged = 0;
    for (unsigned i = 0; i < 600; i++) {
        step();
        if (!scheme->d_converged.getValue()) unconverged++;
    }
    EXPECT_EQ(unconverged, 0u);

    double low = 1.0e-5, high = DHAT;  // the force of the barrier decreases from low to high
    for (unsigned i = 0; i < 200; i++) {
        const double middle = 0.5 * (low + high);
        (barrierForce(middle) > MASS * std::abs(gravity) ? low : high) = middle;
    }
    const auto x = sofa::helper::getReadAccessor(
        *state->read(sofa::core::ConstVecCoordId(sofa::core::vec_id::read_access::position)));
    EXPECT_LT(x[0][1], 0.0);
    EXPECT_NEAR(CLEARANCE - std::hypot(x[0][1], x[0][2]), low, 1.0e-7);
}

TEST_F(IncrementalPotentialSchemeTest, APointThrownAtTheWallStaysInside) {
    // free flights of 0.1, 10 and 1000 times the radius of the tube in one step
    for (const auto& [dt, speed] : {std::pair{0.001, 100.0}, std::pair{0.1, 100.0}, std::pair{1.0, 1000.0}}) {
        std::stringstream velocity;
        velocity << "0 " << speed << ' ' << 0.6 * speed;
        ASSERT_TRUE(load(tube(dt, 0.0, velocity.str(), 0.0)));
        auto* scheme =
            dynamic_cast<IncrementalPotentialIntegrationScheme*>(root->getChild("dynamics")->getObject("scheme"));
        auto* state = dynamic_cast<State*>(root->getChild("dynamics")->getChild("point")->getObject("state"));
        ASSERT_NE(scheme, nullptr);
        ASSERT_NE(state, nullptr);
        for (unsigned i = 0; i < 20; i++) {
            step();
            const auto x = sofa::helper::getReadAccessor(
                *state->read(sofa::core::ConstVecCoordId(sofa::core::vec_id::read_access::position)));
            EXPECT_LT(std::hypot(x[0][1], x[0][2]), CLEARANCE) << "dt " << dt << ", step " << i;
            EXPECT_GT(scheme->d_smallestGap.getValue(), 0.0) << "dt " << dt << ", step " << i;
            EXPECT_TRUE(scheme->d_converged.getValue()) << "dt " << dt << ", step " << i;
        }
    }
}

TEST_F(IncrementalPotentialSchemeTest, TheFilterAloneKeepsTheGapPositive) {
    // without line search, only the filter of the steps keeps the iterates inside; a refused step would warn
    EXPECT_MSG_NOEMIT(Warning);
    ASSERT_TRUE(load(tube(0.1, 0.0, "0 100 60", 0.0, "maxLineSearch='0'")));
    auto* scheme =
        dynamic_cast<IncrementalPotentialIntegrationScheme*>(root->getChild("dynamics")->getObject("scheme"));
    auto* state = dynamic_cast<State*>(root->getChild("dynamics")->getChild("point")->getObject("state"));
    ASSERT_NE(scheme, nullptr);
    ASSERT_NE(state, nullptr);
    step();
    const auto x = sofa::helper::getReadAccessor(
        *state->read(sofa::core::ConstVecCoordId(sofa::core::vec_id::read_access::position)));
    EXPECT_LT(scheme->d_smallestFilter.getValue(), 0.1);  // the free flight is 100 times the radius
    EXPECT_EQ(scheme->d_backtracks.getValue(), 0u);
    EXPECT_GT(scheme->d_smallestGap.getValue(), 0.0);
    EXPECT_LT(std::hypot(x[0][1], x[0][2]), CLEARANCE);
    EXPECT_GT(std::hypot(x[0][1], x[0][2]), 0.5 * CLEARANCE);  // it went to the wall, it did not stay in place
}

TEST_F(IncrementalPotentialSchemeTest, AWrittenPositionIsAMotionOfTheStepOnRequest) {
    const double dt = 0.05, damping = 0.1, k = 50.0, m = 0.1, length = 1.0;
    for (const bool prescribed : {false, true}) {
        ASSERT_TRUE(load(pulled(dt, damping, prescribed)));
        auto* state = dynamic_cast<State*>(root->getChild("points")->getObject("state"));
        ASSERT_NE(state, nullptr);
        step();  // at rest: the scheme records where the step ends
        double x1 = 1.0, v1 = 0.0, x0 = 0.0;
        for (unsigned i = 0; i < 20; i++) {
            const double next = x0 + 0.02;
            {
                auto x = sofa::helper::getWriteAccessor(*state->write(sofa::core::vec_id::write_access::position));
                x[0][0] = next;
            }
            step();
            // implicit Euler on the free point; the velocity of the other one is that of the write, or none
            const double v0 = prescribed ? (next - x0) / dt : 0.0;
            v1 = (m * v1 / dt - k * (x1 - next - length) + damping * k * v0) / (m / dt + k * dt + damping * k);
            x1 += dt * v1;
            x0 = next;
            const auto x = sofa::helper::getReadAccessor(
                *state->read(sofa::core::ConstVecCoordId(sofa::core::vec_id::read_access::position)));
            const auto v = sofa::helper::getReadAccessor(
                *state->read(sofa::core::ConstVecDerivId(sofa::core::vec_id::read_access::velocity)));
            EXPECT_NEAR(x[0][0], x0, 1e-12) << "step " << i;
            EXPECT_NEAR(v[0][0], v0, 1e-9) << "step " << i;
            EXPECT_NEAR(x[1][0], x1, 1e-8) << "prescribedMotion " << prescribed << ", step " << i;
        }
    }
}

TEST_F(IncrementalPotentialSchemeTest, AWrittenFrameGetsItsAngularVelocity) {
    typedef sofa::core::behavior::MechanicalState<sofa::defaulttype::Rigid3Types> Frames;
    const double dt = 0.1, angle = 2.0;
    ASSERT_TRUE(
        load("<Node name='root' dt='0.1'><DefaultAnimationLoop/><Node name='frames'>"
             "<IncrementalPotentialIntegrationScheme name='scheme' prescribedMotion='true' "
             "updateDetection='false'/><CGLinearSolver iterations='100' tolerance='1e-14' threshold='1e-40'/>"
             "<MechanicalObject name='state' template='Rigid3d' position='0 0 0 0 0 0 1'/>"
             "<UniformMass totalMass='1'/><FixedProjectiveConstraint indices='0'/></Node></Node>"));
    auto* state = dynamic_cast<Frames*>(root->getChild("frames")->getObject("state"));
    ASSERT_NE(state, nullptr);
    step();
    const sofa::type::Quat<double> turn(sofa::type::Vec3(0.6, 0.0, 0.8), angle);
    {
        auto x = sofa::helper::getWriteAccessor(*state->write(sofa::core::vec_id::write_access::position));
        x[0].getCenter() = sofa::type::Vec3(0.3, 0, 0);
        x[0].getOrientation() = turn;
    }
    step();
    const auto x = sofa::helper::getReadAccessor(
        *state->read(sofa::core::ConstVecCoordId(sofa::core::vec_id::read_access::position)));
    const auto v = sofa::helper::getReadAccessor(
        *state->read(sofa::core::ConstVecDerivId(sofa::core::vec_id::read_access::velocity)));
    EXPECT_NEAR(v[0].getVCenter()[0], 0.3 / dt, 1e-9);
    EXPECT_NEAR(v[0].getVOrientation()[0], 0.6 * angle / dt, 1e-9);
    EXPECT_NEAR(v[0].getVOrientation()[1], 0.0, 1e-9);
    EXPECT_NEAR(v[0].getVOrientation()[2], 0.8 * angle / dt, 1e-9);
    for (unsigned c = 0; c < 4; c++) EXPECT_NEAR(x[0].getOrientation()[c], turn[c], 1e-12) << c;
}

TEST_F(IncrementalPotentialSchemeTest, ATubeMovedByHandCarriesThePointWhenItsMotionIsFiltered) {
    for (const bool prescribed : {false, true}) {
        ASSERT_TRUE(load(
            tube(0.01, 0.0, "0 0 0", 0.0, std::string("prescribedMotion='") + (prescribed ? "true" : "false") + "'")));
        auto* scheme =
            dynamic_cast<IncrementalPotentialIntegrationScheme*>(root->getChild("dynamics")->getObject("scheme"));
        auto* axis = dynamic_cast<State*>(root->getChild("dynamics")->getChild("axis")->getObject("state"));
        auto* point = dynamic_cast<State*>(root->getChild("dynamics")->getChild("point")->getObject("state"));
        ASSERT_NE(scheme, nullptr);
        ASSERT_NE(axis, nullptr);
        ASSERT_NE(point, nullptr);
        step();
        {
            auto x = sofa::helper::getWriteAccessor(*axis->write(sofa::core::vec_id::write_access::position));
            for (unsigned i = 0; i < 2; i++) x[i][1] += 3 * CLEARANCE;
        }
        step();
        const auto x = sofa::helper::getReadAccessor(
            *point->read(sofa::core::ConstVecCoordId(sofa::core::vec_id::read_access::position)));
        const double distance = std::hypot(x[0][1] - 3 * CLEARANCE, x[0][2]);
        if (prescribed) {
            EXPECT_LT(distance, CLEARANCE);
            EXPECT_GT(scheme->d_smallestGap.getValue(), 0.0);
            EXPECT_TRUE(scheme->d_converged.getValue());
        } else {
            EXPECT_LT(scheme->d_smallestGap.getValue(), 0.0);  // the step starts with the wall through the point
        }
    }
}

TEST_F(IncrementalPotentialSchemeTest, FrictionSeesTheMotionOfATubeMovedByHandOnRequest) {
    for (const bool prescribed : {false, true}) {
        std::string scene = tube(0.01, -9810.0, "0 0 0", 20.0,
                                 std::string("prescribedMotion='") + (prescribed ? "true" : "false") + "'");
        const std::string field = "name='barrier' ";
        scene.insert(scene.find(field) + field.size(), "friction='0.5' frictionEps='1e-3' frictionLag='true' ");
        ASSERT_TRUE(load(scene));
        auto* axis = dynamic_cast<State*>(root->getChild("dynamics")->getChild("axis")->getObject("state"));
        auto* point = dynamic_cast<State*>(root->getChild("dynamics")->getChild("point")->getObject("state"));
        ASSERT_NE(axis, nullptr);
        ASSERT_NE(point, nullptr);
        for (unsigned i = 0; i < 300; i++) step();  // the weight comes to rest on the wall
        for (unsigned i = 0; i < 10; i++) {
            {
                auto x = sofa::helper::getWriteAccessor(*axis->write(sofa::core::vec_id::write_access::position));
                for (unsigned e = 0; e < 2; e++) x[e][0] += 0.002;  // along its own axis
            }
            step();
        }
        const auto x = sofa::helper::getReadAccessor(
            *point->read(sofa::core::ConstVecCoordId(sofa::core::vec_id::read_access::position)));
        if (prescribed)
            EXPECT_NEAR(x[0][0], 0.02, 0.002);  // dragged along
        else
            EXPECT_NEAR(x[0][0], 0.0, 1e-6);  // the pairs are anchored after the write: no slip to oppose
    }
}

TEST_F(IncrementalPotentialSchemeTest, FrictionIterationsGiveTheNormalForceOfTheEndOfTheStep) {
    // a point thrown along the tube lands during the step: it is not in contact when the step starts
    const double dt = 0.05, speed = 5.0, mu = 5.0e-4;
    for (const unsigned solutions : {1u, 30u}) {
        std::string scene = tube(dt, -9810.0, "5 0 0", 0.0,
                                 "frictionIterations='" + std::to_string(solutions) + "' frictionTolerance='1e-9'");
        const std::string field = "name='barrier' ";
        scene.insert(scene.find(field) + field.size(), "friction='5e-4' frictionEps='1e-3' frictionLag='true' ");
        ASSERT_TRUE(load(scene));
        auto* scheme =
            dynamic_cast<IncrementalPotentialIntegrationScheme*>(root->getChild("dynamics")->getObject("scheme"));
        auto* point = dynamic_cast<State*>(root->getChild("dynamics")->getChild("point")->getObject("state"));
        ASSERT_NE(scheme, nullptr);
        ASSERT_NE(point, nullptr);
        step();
        const auto x = sofa::helper::getReadAccessor(
            *point->read(sofa::core::ConstVecCoordId(sofa::core::vec_id::read_access::position)));
        const auto v = sofa::helper::getReadAccessor(
            *point->read(sofa::core::ConstVecDerivId(sofa::core::vec_id::read_access::velocity)));
        const double normal = barrierForce(CLEARANCE - std::hypot(x[0][1], x[0][2]));
        ASSERT_GT(dt * mu * normal / MASS, 0.1);  // a friction large enough to be seen
        EXPECT_TRUE(scheme->d_converged.getValue());
        if (solutions == 1) {
            EXPECT_NEAR(v[0][0], speed, 1e-9);
            EXPECT_EQ(scheme->d_frictionIterationsDone.getValue(), 1u);
        } else {
            EXPECT_NEAR(v[0][0], speed - dt * mu * normal / MASS, 1e-6);
            EXPECT_GT(scheme->d_frictionIterationsDone.getValue(), 1u);
            EXPECT_LT(scheme->d_frictionIterationsDone.getValue(), 30u);
            EXPECT_LE(scheme->d_frictionChange.getValue(), 1e-9);
        }
    }
}

TEST_F(IncrementalPotentialSchemeTest, TangentFallbackLeavesTheGeometricStiffnessThatClimbs) {
    for (const std::string option : {"Exact", "None"}) {
        for (const bool fallback : {false, true}) {
            SCOPED_TRACE(option + (fallback ? ", fallback" : ", no fallback"));
            ASSERT_TRUE(load(strut(option, fallback ? "tangentFallback='true'" : "tangentFallback='false'")));
            auto* points = root->getChild("points");
            auto* scheme = dynamic_cast<IncrementalPotentialIntegrationScheme*>(points->getObject("scheme"));
            auto* state = dynamic_cast<State*>(points->getObject("state"));
            ASSERT_NE(scheme, nullptr);
            ASSERT_NE(state, nullptr);
            step();
            if (option == "Exact" && !fallback) {
                EXPECT_FALSE(scheme->d_converged.getValue());  // the case is one where the exact matrix fails
                continue;
            }
            EXPECT_TRUE(scheme->d_converged.getValue());
            EXPECT_EQ(scheme->d_fallbacks.getValue() > 0, option == "Exact");

            // the balance of the step: inertia + spring = load
            const auto x = sofa::helper::getReadAccessor(
                *state->read(sofa::core::ConstVecCoordId(sofa::core::vec_id::read_access::position)));
            const double length = x[1].norm();
            const double pull = STRUT_K * (1.0 - 1.0 / length);
            EXPECT_NEAR(STRUT_INERTIA * STRUT_K * (x[1][0] - STRUT_START) + pull * x[1][0], 0.0, 1e-6);
            EXPECT_NEAR(STRUT_INERTIA * STRUT_K * x[1][1] + pull * x[1][1], STRUT_LOAD, 1e-6);

            // the option of the mapping is only left during a solution
            EXPECT_EQ(
                points->getChild("length")->getObject("mapping")->findData("geometricStiffness")->getValueString(),
                option);
        }
    }
}

TEST_F(IncrementalPotentialSchemeTest, GeometricStiffnessCountsTheDampingForces) {
    // The damping of the spring pulls along it like the spring: the matrix needs the geometric stiffness of both.
    // The same Newton iterations written by hand take 13 iterations with that of the spring alone, 9 with both, and 7
    // with the exact Jacobian, which has one more term, not symmetric (the variation of the rate of the length)
    const double dt = 0.1, rayleigh = 0.2;
    ASSERT_TRUE(load(strut("Exact", "", 1.0, rayleigh)));
    auto* points = root->getChild("points");
    auto* scheme = dynamic_cast<IncrementalPotentialIntegrationScheme*>(points->getObject("scheme"));
    auto* state = dynamic_cast<State*>(points->getObject("state"));
    ASSERT_NE(scheme, nullptr);
    ASSERT_NE(state, nullptr);
    step();
    const auto x = sofa::helper::getReadAccessor(
        *state->read(sofa::core::ConstVecCoordId(sofa::core::vec_id::read_access::position)));
    const sofa::type::Vec3 motion = x[1] - sofa::type::Vec3(1.0, 0.0, 0.0);
    const double length = x[1].norm(), rate = sofa::type::dot(x[1], motion) / (length * dt);
    const double damping = rayleigh * STRUT_K * rate, pull = STRUT_K * (length - 1.0) + damping;
    ASSERT_GT(damping, 0.1 * STRUT_LOAD);  // large enough to be seen
    for (unsigned c = 0; c < 3; c++)
        EXPECT_NEAR(STRUT_INERTIA * STRUT_K * motion[c] + pull * x[1][c] / length, c == 1 ? STRUT_LOAD : 0.0, 1e-6);
    EXPECT_TRUE(scheme->d_converged.getValue());
    EXPECT_LE(scheme->d_iterations.getValue(), 9u);
}

TEST_F(IncrementalPotentialSchemeTest, GeometricStiffnessCountsTheDampingOfTheSchemeOnce) {
    // The matrix multiplies every stiffness by 1 + rK / h = 2 here: right for the spring, not for the damping forces.
    // By hand: 23 iterations without them, 34 with them counted twice, 24 with them counted once
    ASSERT_TRUE(load(strut("Exact", "rayleighStiffness='0.1'", 1.0, 0.0, 150.0)));
    auto* scheme = dynamic_cast<IncrementalPotentialIntegrationScheme*>(root->getChild("points")->getObject("scheme"));
    ASSERT_NE(scheme, nullptr);
    step();
    EXPECT_TRUE(scheme->d_converged.getValue());
    EXPECT_LE(scheme->d_iterations.getValue(), 24u);
}

TEST_F(IncrementalPotentialSchemeTest, NoFallbackAtRest) {
    ASSERT_TRUE(load(strut("Exact", "", 1.0, 0.0, 0.0)));
    auto* scheme = dynamic_cast<IncrementalPotentialIntegrationScheme*>(root->getChild("points")->getObject("scheme"));
    ASSERT_NE(scheme, nullptr);
    for (unsigned i = 0; i < 3; i++) {
        step();
        EXPECT_TRUE(scheme->d_converged.getValue());
        EXPECT_EQ(scheme->d_fallbacks.getValue(), 0u);
    }
}
