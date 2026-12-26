#include <CollisionAlgorithm/algorithm/ClosestProximityAlgorithm.h>
#include <ConstraintGeometry/forcefield/BarrierClearanceForceField.h>
#include <gtest/gtest.h>
#include <sofa/core/ExecParams.h>
#include <sofa/core/MechanicalParams.h>
#include <sofa/simulation/Node.h>
#include <sofa/simulation/common/SceneLoaderXML.h>
#include <sofa/testing/BaseSimulationTest.h>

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

constexpr double CLEARANCE = 0.1, DHAT = 0.01, KAPPA = 1.0e6, FLOOR = 1.0e-3, MU = 0.3, EPS = 1.0e-3;

/// normal force of the barrier at a gap
double normalForce(double gap) {
    return -KAPPA * clampedLogBarrier(gap, DHAT, FLOOR * DHAT).first;
}

/// A point in a straight tube along x: the axis is one edge from (-10, 0, 0) to (10, 0, 0)
std::string makeScene(const std::string& friction) {
    std::stringstream scene;
    scene << "<Node name='root' gravity='0 0 0' dt='0.01'><Node name='axis'>"
          << "<EdgeSetTopologyContainer name='topology' position='-10 0 0  10 0 0' edges='0 1'/>"
          << "<MechanicalObject name='state' template='Vec3d' position='-10 0 0  10 0 0'/>"
          << "<EdgeGeometry name='geometry' mstate='@state' topology='@topology'/>"
          << "<EdgeNormalHandler name='tangent' geometry='@geometry'/>"
          << "</Node><Node name='point'>"
          << "<MechanicalObject name='state' template='Vec3d' position='1 0.095 0'/>"
          << "<PointGeometry name='geometry' mstate='@state'/></Node>"
          << "<ClosestProximityAlgorithm name='detect' from='@point/geometry' dest='@axis/geometry' distance='1e6'/>"
          << "<BarrierClearanceForceField name='barrier' input='@detect.collisionOutput' handler='@axis/tangent' "
          << "clearance='" << CLEARANCE << "' dhat='" << DHAT << "' kappa='" << KAPPA << "' floor='" << FLOOR << "' "
          << friction << " mechanicalStates='@point/state @axis/state'/>"
          << "</Node>";
    return scene.str();
}

std::string withFriction(bool lag) {
    std::stringstream options;
    options << "friction='" << MU << "' frictionEps='" << EPS << "' frictionLag='" << (lag ? "true" : "false") << "'";
    return options.str();
}

/// Positions of the point and of the two ends of the axis, and the matching forces
struct Configuration {
    Vec3 point = Vec3(1, 0.095, 0), start = Vec3(-10, 0, 0), end = Vec3(10, 0, 0);

    Vec3& operator[](unsigned i) {
        return i == 0 ? point : (i == 1 ? start : end);
    }
};
typedef std::array<Vec3, 3> Forces;

}  // namespace

class BarrierClearanceTest : public BaseSimulationTest {
public:
    typedef sofa::core::behavior::MechanicalState<sofa::defaulttype::Vec3Types> State;

    Node::SPtr root;
    BarrierClearanceForceField* barrier = nullptr;
    sofa::collisionalgorithm::ClosestProximityAlgorithm* detect = nullptr;
    State* point = nullptr;
    State* axis = nullptr;
    sofa::core::MechanicalParams mparams;

    void doSetUp() override {
        this->loadPlugins({"Sofa.Component.StateContainer", "Sofa.Component.Topology.Container.Dynamic",
                           "CollisionAlgorithm", "ConstraintGeometry"});
    }

    void doTearDown() override {
        if (root) sofa::simulation::node::unload(root);
        root.reset();
    }

    /// Loads the scene and pairs the point with the axis once
    void load(const std::string& options) {
        if (root) sofa::simulation::node::unload(root);
        root = SceneLoaderXML::loadFromMemory("testscene", makeScene(options).c_str());
        ASSERT_NE(root, nullptr);
        root->init(sofa::core::execparams::defaultInstance());
        barrier = dynamic_cast<BarrierClearanceForceField*>(root->getObject("barrier"));
        point = dynamic_cast<State*>(root->getChild("point")->getObject("state"));
        axis = dynamic_cast<State*>(root->getChild("axis")->getObject("state"));
        detect = dynamic_cast<sofa::collisionalgorithm::ClosestProximityAlgorithm*>(root->getObject("detect"));
        ASSERT_NE(barrier, nullptr);
        ASSERT_NE(point, nullptr);
        ASSERT_NE(axis, nullptr);
        ASSERT_NE(detect, nullptr);
        detect->doDetection();
        ASSERT_EQ(detect->d_output.getValue().size(), 1u);
    }

    template <class ID>
    static void write(State* state, ID id, const std::vector<Vec3>& values) {
        auto accessor = sofa::helper::getWriteOnlyAccessor(*state->write(id));
        accessor.resize(values.size());
        for (unsigned i = 0; i < values.size(); i++) accessor[i] = values[i];
    }

    void place(const Configuration& x) {
        write(point, vecid::write_access::position, {x.point});
        write(axis, vecid::write_access::position, {x.start, x.end});
    }

    Forces forces(sofa::core::VecDerivId id) const {
        const auto p = sofa::helper::getReadAccessor(*point->read(sofa::core::ConstVecDerivId(id)));
        const auto a = sofa::helper::getReadAccessor(*axis->read(sofa::core::ConstVecDerivId(id)));
        return {p[0], a[0], a[1]};
    }

    Forces force(const Configuration& x) {
        place(x);
        write(point, vecid::write_access::force, {Vec3()});
        write(axis, vecid::write_access::force, {Vec3(), Vec3()});
        barrier->addForce(&mparams, sofa::core::MultiVecDerivId(vecid::write_access::force),
                          sofa::core::ConstMultiVecCoordId(vecid::read_access::position),
                          sofa::core::ConstMultiVecDerivId(vecid::read_access::velocity));
        return forces(vecid::write_access::force);
    }

    double energy(const Configuration& x) {
        force(x);
        return barrier->getPotentialEnergy(&mparams, sofa::core::ConstMultiVecCoordId(vecid::read_access::position));
    }

    /// The force neglects the variation of the axis direction, which counts only through the axial part of the offset:
    /// it is the gradient where the pairs are those of the closest points, so the detection is run at x first
    void expectGradient(const Configuration& x) {
        place(x);
        detect->doDetection();
        const Forces f = force(x);
        const double h = 1.0e-7;
        double scale = 0.0;
        for (const Vec3& v : f) scale = std::max(scale, v.norm());
        ASSERT_GT(scale, 1.0);
        for (unsigned body = 0; body < 3; body++)
            for (unsigned c = 0; c < 3; c++) {
                Configuration before = x, after = x;
                before[body][c] -= h;
                after[body][c] += h;
                const double slope = (energy(after) - energy(before)) / (2 * h);
                EXPECT_NEAR(f[body][c], -slope, 1.0e-4 * scale) << "body " << body << ", coordinate " << c;
            }
    }
};

TEST_F(BarrierClearanceTest, TheForceOfTheBarrierPointsToTheAxisAndIsSharedByTheEnds) {
    load("");
    const Configuration x;  // radius 0.095: gap 0.005
    const Forces f = force(x);
    const double normal = normalForce(0.005);
    EXPECT_NEAR(f[0][1], -normal, 1e-9 * normal);
    EXPECT_NEAR(f[0][0], 0.0, 1e-9 * normal);
    EXPECT_NEAR((f[0] + f[1] + f[2]).norm(), 0.0, 1e-9 * normal);
    EXPECT_EQ(barrier->d_numActive.getValue(), 1);
    EXPECT_NEAR(barrier->d_minGap.getValue(), 0.005, 1e-12);

    Configuration inside = x;
    inside.point[1] = 0.05;  // gap larger than dhat
    EXPECT_NEAR(force(inside)[0].norm(), 0.0, 1e-12);
}

TEST_F(BarrierClearanceTest, SlidingFrictionIsMuTimesTheNormalForceAgainstTheSlip) {
    load(withFriction(false));
    Configuration x;
    force(x);  // the beginning of the step: the pair is anchored here
    const double friction = MU * normalForce(0.005);

    for (const double slip : {0.05, -0.05}) {
        Configuration moved = x;
        moved.point[0] += slip;
        const Forces f = force(moved);
        const double expected = slip > 0 ? -friction : friction;
        EXPECT_NEAR(f[0][0], expected, 1e-9 * friction) << "slip " << slip;
        EXPECT_NEAR((f[0] + f[1] + f[2]).norm(), 0.0, 1e-9 * friction);
        EXPECT_NEAR(barrier->d_axialForce.getValue(), expected, 1e-9 * friction);
        EXPECT_EQ(barrier->d_numSliding.getValue(), 1);
    }
}

TEST_F(BarrierClearanceTest, EachSampleOfAnEdgeHasItsOwnSlip) {
    std::string scene = makeScene(withFriction(false));
    const auto swap = [&scene](const std::string& before, const std::string& after) {
        const auto at = scene.find(before);
        ASSERT_NE(at, std::string::npos) << before;
        scene.replace(at, before.size(), after);
    };
    swap("<MechanicalObject name='state' template='Vec3d' position='1 0.095 0'/>",
         "<EdgeSetTopologyContainer name='topology' position='1 0.095 0  4 0.095 0' edges='0 1'/>"
         "<MechanicalObject name='state' template='Vec3d' position='1 0.095 0  4 0.095 0'/>");
    swap("<PointGeometry name='geometry' mstate='@state'/>",
         "<EdgeGeometry name='geometry' mstate='@state' topology='@topology'/>");
    swap("distance='1e6'", "distance='1e6' projective='false' samples='3'");
    root = SceneLoaderXML::loadFromMemory("testscene", scene.c_str());
    ASSERT_NE(root, nullptr);
    root->init(sofa::core::execparams::defaultInstance());
    barrier = dynamic_cast<BarrierClearanceForceField*>(root->getObject("barrier"));
    point = dynamic_cast<State*>(root->getChild("point")->getObject("state"));
    detect = dynamic_cast<sofa::collisionalgorithm::ClosestProximityAlgorithm*>(root->getObject("detect"));
    ASSERT_NE(barrier, nullptr);
    ASSERT_NE(point, nullptr);
    ASSERT_NE(detect, nullptr);

    const double friction = 3 * MU * normalForce(0.005);
    for (const double slip : {0.0, 0.05, -0.05}) {
        write(point, vecid::write_access::position, {Vec3(1 + slip, 0.095, 0), Vec3(4 + slip, 0.095, 0)});
        detect->doDetection();
        ASSERT_EQ(detect->d_output.getValue().size(), 3u);
        barrier->addForce(&mparams, sofa::core::MultiVecDerivId(vecid::write_access::force),
                          sofa::core::ConstMultiVecCoordId(vecid::read_access::position),
                          sofa::core::ConstMultiVecDerivId(vecid::read_access::velocity));
        EXPECT_NEAR(barrier->d_axialForce.getValue(), slip > 0 ? -friction : (slip < 0 ? friction : 0.0),
                    1e-9 * friction)
            << "slip " << slip;
    }
}

TEST_F(BarrierClearanceTest, FrictionVanishesWithTheSlipOfTheStepNotWithTheMotionOfTheTube) {
    load(withFriction(false));
    Configuration x;
    force(x);
    // the point and the axis move together along the axis: no slip
    Configuration together = x;
    together.point[0] += 0.05;
    together.start[0] += 0.05;
    together.end[0] += 0.05;
    EXPECT_NEAR(force(together)[0][0], 0.0, 1e-6);  // round-off of forces of 1e3
}

TEST_F(BarrierClearanceTest, TheForceIsMinusTheGradientOfTheEnergy) {
    for (const std::string& options : {std::string(), withFriction(true)}) {
        load(options);
        Configuration x;
        force(x);
        // below and above frictionEps, off the plane of the first position, with a tilted and shifted axis
        for (const double slip : {4.0e-4, 5.0e-3}) {
            Configuration moved = x;
            moved.point = Vec3(1.0 + slip, 0.093, 0.002);
            moved.start = Vec3(-10, 0.0004, -0.0002);
            moved.end = Vec3(10, -0.0003, 0.0001);
            SCOPED_TRACE("slip " + std::to_string(slip) + " " + options);
            expectGradient(moved);
        }
    }
}

TEST_F(BarrierClearanceTest, TheNormalForceOfTheFrictionIsTheCurrentOneOrThatOfTheStartOfTheStep) {
    for (const bool lag : {false, true}) {
        load(withFriction(lag));
        Configuration x;
        force(x);  // anchored with the gap 0.005
        Configuration moved = x;
        moved.point = Vec3(1.05, 0.098, 0);  // gap 0.002, sliding
        const double friction = MU * normalForce(lag ? 0.005 : 0.002);
        EXPECT_NEAR(force(moved)[0][0], -friction, 1e-9 * friction) << "frictionLag " << lag;
    }
    // a pair that is not in contact at the start of the step: no friction with the lag, even if it touches later
    for (const bool lag : {false, true}) {
        load(withFriction(lag));
        Configuration x;
        x.point[1] = 0.05;
        force(x);
        Configuration moved = x;
        moved.point = Vec3(1.05, 0.095, 0);
        const double friction = lag ? 0.0 : MU * normalForce(0.005);
        EXPECT_NEAR(force(moved)[0][0], -friction, 1e-9 * (1.0 + friction)) << "frictionLag " << lag;
    }
}

TEST_F(BarrierClearanceTest, ThePairsAreAnchoredAgainAtTheNextStep) {
    load(withFriction(false));
    Configuration x;
    root->setTime(0.0);
    force(x);
    Configuration moved = x;
    moved.point[0] += 0.05;
    EXPECT_LT(force(moved)[0][0], -1.0);
    root->setTime(0.01);
    EXPECT_NEAR(force(moved)[0][0], 0.0, 1e-9);
}

TEST_F(BarrierClearanceTest, TheStiffnessIsTheDerivativeOfTheForce) {
    load(withFriction(true));
    Configuration x;
    force(x);
    Configuration moved = x;
    moved.point = Vec3(1.0004, 0.093, 0.002);  // sticking branch of the friction: it has a stiffness

    const std::array<Vec3, 3> dx = {Vec3(0.3, -0.5, 0.7), Vec3(-0.2, 0.4, 0.1), Vec3(0.6, 0.2, -0.3)};
    const double h = 1.0e-8;
    Configuration before = moved, after = moved;
    for (unsigned body = 0; body < 3; body++) {
        before[body] -= dx[body] * h;
        after[body] += dx[body] * h;
    }
    const Forces fBefore = force(before), fAfter = force(after);

    force(moved);  // the stiffness is that of the last force computation
    write(point, vecid::write_access::dx, {dx[0]});
    write(axis, vecid::write_access::dx, {dx[1], dx[2]});
    write(point, vecid::write_access::dforce, {Vec3()});
    write(axis, vecid::write_access::dforce, {Vec3(), Vec3()});
    mparams.setKFactor(1.0);
    barrier->addDForce(&mparams, sofa::core::MultiVecDerivId(vecid::write_access::dforce),
                       sofa::core::ConstMultiVecDerivId(vecid::read_access::dx),
                       sofa::core::ConstMultiVecCoordId(vecid::read_access::position),
                       sofa::core::ConstMultiVecDerivId(vecid::read_access::velocity));
    const Forces df = forces(vecid::write_access::dforce);

    double scale = 0.0;
    for (const Vec3& v : df) scale = std::max(scale, v.norm());
    ASSERT_GT(scale, 1.0);
    for (unsigned body = 0; body < 3; body++) {
        const Vec3 expected = (fAfter[body] - fBefore[body]) / (2 * h);
        EXPECT_NEAR((df[body] - expected).norm(), 0.0, 1.0e-4 * scale) << "body " << body;
    }
}

TEST_F(BarrierClearanceTest, TheLargestStepLeavesTheKeptFractionOfTheGap) {
    load("");
    Configuration x;
    x.point[1] = 0.05;  // gap 0.05
    force(x);
    write(axis, vecid::write_access::dx, {Vec3(), Vec3()});
    const auto largest = [this](const Vec3& dx) {
        write(point, vecid::write_access::dx, {dx});
        return barrier->largestStep(sofa::core::ConstMultiVecDerivId(vecid::read_access::dx), 0.1);
    };
    // outwards: 0.05 + alpha 0.1 = 0.1 - 0.1 * 0.05; the axial part of the displacement does not count
    EXPECT_NEAR(largest(Vec3(7, 0.1, 0)), 0.45, 1e-12);
    EXPECT_DOUBLE_EQ(largest(Vec3(0, 0.01, 0)), 1.0);
    EXPECT_DOUBLE_EQ(largest(Vec3(0, -0.1, 0)), 1.0);
    // through the axis and out on the other side
    EXPECT_NEAR(largest(Vec3(0, -1.0, 0)), 0.145, 1e-12);
}

TEST_F(BarrierClearanceTest, TangentFrictionOpposesTheSlipAroundTheAxisToo) {
    const Configuration x;  // radius 0.095, on the y side: the tangent plane of the wall is (x, z)
    const double normal = normalForce(0.005), friction = MU * normal;
    const double angle = 0.05;
    Configuration around = x;
    around.point = Vec3(1, 0.095 * std::cos(angle), 0.095 * std::sin(angle));  // same gap, turned about the axis

    load(withFriction(false));
    force(x);
    EXPECT_NEAR(force(around)[0][2], -normal * std::sin(angle), 1e-9 * normal);  // axial: the barrier alone

    load(withFriction(false) + " frictionDirection='tangent'");
    force(x);
    const Forces f = force(around);
    const Vec3 radial(0, std::cos(angle), std::sin(angle));
    const Vec3 rubbing = f[0] + radial * normal;  // what is left once the barrier is removed
    EXPECT_NEAR(rubbing[2], -friction, 1e-9 * normal);
    EXPECT_NEAR(rubbing[0], 0.0, 1e-9 * normal);
    EXPECT_NEAR(rubbing[1], 0.0, 1e-9 * normal);
    EXPECT_NEAR((f[0] + f[1] + f[2]).norm(), 0.0, 1e-9 * normal);

    Configuration oblique = x;  // slip along (3, 0, 4): the friction opposes it, with the same size
    oblique.point += Vec3(0.003, 0, 0.004);
    const double gap = CLEARANCE - std::hypot(0.095, 0.004), n = normalForce(gap);
    const Forces g = force(oblique);
    EXPECT_NEAR(g[0][0], -MU * n * 0.6, 1e-9 * n);
    EXPECT_NEAR(g[0][2], -n * 0.004 / std::hypot(0.095, 0.004) - MU * n * 0.8, 1e-9 * n);
}

TEST_F(BarrierClearanceTest, TheSmoothingCanBeGivenAsAVelocity) {
    load(withFriction(false) + " frictionVelocityEps='0.5'");  // dt 0.01: smoothed under a slip of 0.005
    const Configuration x;
    force(x);
    Configuration moved = x;
    moved.point[0] += 0.0025;  // half of it: 2 y/eps - (y/eps)^2 = 0.75
    EXPECT_NEAR(force(moved)[0][0], -0.75 * MU * normalForce(0.005), 1e-9 * normalForce(0.005));
}

TEST_F(BarrierClearanceTest, TangentFrictionDerivesFromItsEnergyAndStiffness) {
    const std::string options = withFriction(true) + " frictionDirection='tangent'";
    for (const double slip : {4.0e-4, 5.0e-3}) {  // sticking and sliding
        load(options);
        const Configuration x;
        force(x);
        Configuration moved = x;
        moved.point = Vec3(1.0 + slip, 0.093, 0.7 * slip);
        moved.start = Vec3(-10, 0.0004, -0.0002);
        moved.end = Vec3(10, -0.0003, 0.0001);
        SCOPED_TRACE("slip " + std::to_string(slip));
        expectGradient(moved);

        // stiffness along a slip across the previous one: only the plane projector gives it
        Configuration resting = x;
        resting.point = Vec3(1.0 + slip, 0.095, 0);
        const Vec3 dz(0, 0, 1);
        const double h = 1.0e-8;
        Configuration before = resting, after = resting;
        before.point -= dz * h;
        after.point += dz * h;
        const Vec3 expected = (force(after)[0] - force(before)[0]) / (2 * h);
        force(resting);
        write(point, vecid::write_access::dx, {dz});
        write(axis, vecid::write_access::dx, {Vec3(), Vec3()});
        write(point, vecid::write_access::dforce, {Vec3()});
        write(axis, vecid::write_access::dforce, {Vec3(), Vec3()});
        mparams.setKFactor(1.0);
        barrier->addDForce(&mparams, sofa::core::MultiVecDerivId(vecid::write_access::dforce),
                           sofa::core::ConstMultiVecDerivId(vecid::read_access::dx),
                           sofa::core::ConstMultiVecCoordId(vecid::read_access::position),
                           sofa::core::ConstMultiVecDerivId(vecid::read_access::velocity));
        const Vec3 df = forces(vecid::write_access::dforce)[0];
        EXPECT_NEAR(df[2], expected[2], 1.0e-4 * std::abs(expected[2]));
    }
}

TEST_F(BarrierClearanceTest, TheFrozenNormalForceIsSetAgainOnRequest) {
    load(withFriction(true));
    const Configuration x;
    force(x);  // anchored with the gap 0.005
    EXPECT_DOUBLE_EQ(barrier->updateLaggedForces(), 0.0);
    Configuration moved = x;
    moved.point = Vec3(1.05, 0.098, 0);  // gap 0.002
    force(moved);
    const double before = normalForce(0.005), after = normalForce(0.002);
    EXPECT_NEAR(barrier->updateLaggedForces(), (after - before) / after, 1e-12);
    EXPECT_NEAR(force(moved)[0][0], -MU * after, 1e-9 * after);

    load(withFriction(false));  // nothing is frozen
    force(x);
    force(moved);
    EXPECT_DOUBLE_EQ(barrier->updateLaggedForces(), 0.0);
}
