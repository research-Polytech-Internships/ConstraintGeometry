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
                           "Sofa.Component.LinearSolver.Iterative", "Sofa.Component.Constraint.Projective",
                           "Sofa.Component.Topology.Container.Dynamic", "CollisionAlgorithm", "ConstraintGeometry"});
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
