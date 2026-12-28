#include <CollisionAlgorithm/algorithm/ClosestProximityAlgorithm.h>
#include <CollisionAlgorithm/proximity/FixedProximity.h>
#include <CollisionAlgorithm/proximity/SweptSurfaceProximity.h>
#include <ConstraintGeometry/constraint/ConstraintSweptSphere.h>
#include <gtest/gtest.h>
#include <sofa/core/ConstraintParams.h>
#include <sofa/core/ExecParams.h>
#include <sofa/core/behavior/MechanicalState.h>
#include <sofa/defaulttype/VecTypes.h>
#include <sofa/helper/map.h>
#include <sofa/simulation/Node.h>
#include <sofa/simulation/Simulation.h>
#include <sofa/simulation/common/SceneLoaderXML.h>
#include <sofa/testing/BaseSimulationTest.h>

#include <map>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

using namespace sofa::constraintgeometry;
using sofa::collisionalgorithm::BaseGeometry;
using sofa::collisionalgorithm::BaseProximity;
using sofa::collisionalgorithm::ClosestProximityAlgorithm;
using sofa::collisionalgorithm::FixedProximity;
using sofa::collisionalgorithm::SweptSurfaceProximity;
using sofa::core::behavior::BaseLagrangianConstraint;
using sofa::simulation::Node;
using sofa::simulation::SceneLoaderXML;
using sofa::testing::BaseSimulationTest;

namespace {

// A rod made of straight edges, above a square made of two triangles in the plane z = 0 (x + y < 10 and x + y > 10)
std::string rodOnSquare(const std::string& rod, unsigned edges, const std::string& options) {
    std::stringstream scene;
    scene << "<Node name='root'><Node name='rod'>"
          << "<EdgeSetTopologyContainer name='topology' position='" << rod << "' edges='";
    for (unsigned i = 0; i < edges; i++) scene << i << " " << i + 1 << "  ";
    scene << "'/><MechanicalObject name='state' template='Vec3d' position='" << rod << "'/>"
          << "<EdgeGeometry name='geometry' mstate='@state' topology='@topology'/></Node>"
          << "<Node name='surface'>"
          << "<TriangleSetTopologyContainer name='topology' position='0 0 0  10 0 0  0 10 0  10 10 0' "
             "triangles='0 1 2  1 3 2'/>"
          << "<MechanicalObject name='state' template='Vec3d' position='0 0 0  10 0 0  0 10 0  10 10 0'/>"
          << "<TriangleGeometry name='geometry' mstate='@state' topology='@topology'/></Node>"
          << "<ClosestProximityAlgorithm name='detect' from='@rod/geometry' dest='@surface/geometry' "
             "projective='false'/>"
          << "<ConstraintSweptSphere name='constraint' input='@detect.collisionOutput' " << options << "/></Node>";
    return scene.str();
}

// A point of radius 0.1 beside a curved rod between two frames, with the contact on the surfaces
const char* POINT_BESIDE_CURVE =
    "<Node name='root'><Node name='rod'>"
    "<EdgeSetTopologyContainer name='topology' position='0 0 0  10 0 0' edges='0 1'/>"
    "<MechanicalObject name='state' template='Rigid3d' position='0 0 0 0 0 0 1  10 0 0 0 0 0 1'/>"
    "<HermiteEdgeGeometry name='geometry' mstate='@state' topology='@topology'/>"
    "<RadiusProfile name='profile' geometry='@geometry' radii='0.2 0.4'/></Node>"
    "<Node name='point'><MechanicalObject name='state' template='Vec3d' position='5 1 0'/>"
    "<PointGeometry name='geometry' mstate='@state'/>"
    "<RadiusProfile name='profile' geometry='@geometry' radii='0.1'/></Node>"
    "<ClosestProximityAlgorithm name='detect' from='@rod/geometry' dest='@point/geometry' distance='100'/>"
    "<ConstraintSweptSphere name='constraint' input='@detect.collisionOutput' radius1='@rod/profile' "
    "radius2='@point/profile' surfaceContact='true' persistentIds='true'/></Node>";

/// One line for the first pair, three for the others
class UnevenConstraint : public ConstraintSweptSphere {
public:
    SOFA_CLASS(UnevenConstraint, ConstraintSweptSphere);

    ConstraintNormal createConstraintNormal(const BaseProximity::SPtr& first,
                                            const BaseProximity::SPtr& second) const override {
        ConstraintNormal normal(sofa::type::Vec3(0, 0, 1));
        if (first == d_input.getValue()[0].first) return normal;
        normal.addOrthogonalDirection();
        normal.addOrthogonalDirection();
        return normal;
    }
};

}  // namespace

class PersistentIdsTest : public BaseSimulationTest {
public:
    typedef BaseLagrangianConstraint::PersistentID PersistentID;

    struct Info {
        BaseLagrangianConstraint::VecConstraintBlockInfo blocks;
        BaseLagrangianConstraint::VecPersistentID ids;
    };

    Node::SPtr root;
    ClosestProximityAlgorithm* detect = nullptr;
    ConstraintSweptSphere* constraint = nullptr;

    void doSetUp() override {
        this->loadPlugins({"Sofa.Component.StateContainer", "Sofa.Component.Topology.Container.Dynamic",
                           "CollisionAlgorithm", "ConstraintGeometry"});
    }

    void doTearDown() override {
        if (root) sofa::simulation::node::unload(root);
        root.reset();
    }

    void load(const std::string& scene) {
        root = SceneLoaderXML::loadFromMemory("testscene", scene.c_str());
        ASSERT_NE(root, nullptr);
        root->init(sofa::core::execparams::defaultInstance());
        detect = dynamic_cast<ClosestProximityAlgorithm*>(root->getObject("detect"));
        constraint = dynamic_cast<ConstraintSweptSphere*>(root->getObject("constraint"));
        ASSERT_NE(detect, nullptr);
        ASSERT_NE(constraint, nullptr);
    }

    void moveRod(const std::string& positions) {
        ASSERT_TRUE(root->getChild("rod")->getObject("state")->findData("position")->read(positions));
    }

    /// Detection and constraints of a time step, whose lines start at `firstLine`
    void step(unsigned firstLine = 0) {
        for (const char* side : {"rod", "surface"})
            if (auto* node = root->getChild(side))
                dynamic_cast<BaseGeometry*>(node->getObject("geometry"))->prepareDetection();
        detect->doDetection();
        constraint->processGeometricalData();
        constraint->d_constraintIndex.setValue(firstLine);
    }

    Info ask() const {
        Info info;
        constraint->getConstraintInfo(sofa::core::constraintparams::defaultInstance(), info.blocks, info.ids);
        return info;
    }

    std::vector<PersistentID> idsOfAStep() {
        step();
        const Info info = ask();
        return {info.ids.begin(), info.ids.end()};
    }
};

TEST_F(PersistentIdsTest, ThereIsNoIdentifierByDefault) {
    load(rodOnSquare("2 2 1  3 2 1  4 2 1", 2, ""));
    step();
    ASSERT_EQ(constraint->d_container.getValue().size(), 2u);
    const Info info = ask();
    EXPECT_TRUE(info.blocks.empty());
    EXPECT_TRUE(info.ids.empty());
}

TEST_F(PersistentIdsTest, TheBlockDescribesTheLinesOfTheContacts) {
    for (const int lines : {1, 3}) {
        doTearDown();
        load(rodOnSquare("2 2 1  3 2 1  4 2 1", 2,
                         std::string("persistentIds='true' mu='") + (lines == 3 ? "0.5" : "0") + "'"));
        step(7);
        Info info;
        info.ids.resize(2);  // of another component
        constraint->getConstraintInfo(sofa::core::constraintparams::defaultInstance(), info.blocks, info.ids);
        ASSERT_EQ(info.blocks.size(), 1u);
        EXPECT_EQ(info.blocks[0].parent, constraint);
        EXPECT_EQ(info.blocks[0].const0, 7);
        EXPECT_EQ(info.blocks[0].nbLines, lines);
        EXPECT_EQ(info.blocks[0].nbGroups, 2);
        EXPECT_TRUE(info.blocks[0].hasId);
        EXPECT_EQ(info.blocks[0].offsetId, 2);
        EXPECT_EQ(info.ids.size(), 4u);
    }
}

TEST_F(PersistentIdsTest, AContactKeepsItsIdentifierWhenItMoves) {
    load(rodOnSquare("2 2 1  3 2 1  4 2 1", 2, "persistentIds='true'"));
    const auto before = idsOfAStep();
    ASSERT_EQ(before.size(), 2u);
    moveRod("2.1 2 0.9  3.1 2 0.9  4.1 2 0.9");
    EXPECT_EQ(idsOfAStep(), before);
}

TEST_F(PersistentIdsTest, AContactKeepsItsTangentsWhenItsNormalTilts) {
    // the tangents that are computed from the normal alone turn by 90 degrees between these two almost flat surfaces
    const std::string alongX = "0 0 0  10 0 1e-5  0 10 0  10 10 1e-5", alongY = "0 0 0  10 0 0  0 10 1e-5  10 10 1e-5";
    const std::string isotropic = "mu='0.5' frictionBlock='true'", ids = " persistentIds='true'";
    for (const auto& [options, keep] :
         std::vector<std::pair<std::string, bool>>{{isotropic + ids, true},
                                                   {isotropic, false},
                                                   {isotropic + ids + " maxForce1='1'", false},
                                                   {"mu='0.5' frictionCone='true'" + ids, false},
                                                   {"mu='0.5'" + ids, false}}) {
        SCOPED_TRACE(options);
        doTearDown();
        load(rodOnSquare("2 2 1  3 2 1", 1, options));
        std::vector<ConstraintNormal> frames;
        for (const auto& surface : {alongX, alongY}) {
            ASSERT_TRUE(root->getChild("surface")->getObject("state")->findData("position")->read(surface));
            step();
            ASSERT_EQ(constraint->d_container.getValue().size(), 1u);
            frames.push_back(constraint->d_container.getValue()[0]->getConstraintNormal()[0]);
            ASSERT_EQ(frames.back().size(), 3u);
        }
        const ConstraintNormal& now = frames[1];
        for (int i = 1; i < 3; i++) {
            EXPECT_NEAR(dot(now[i], frames[0][i]), keep ? 1.0 : 0.0, 1e-3) << "direction " << i;
            if (keep) EXPECT_NEAR(dot(now[i], now[0]), 0.0, 1e-12);
        }
        EXPECT_NEAR(dot(cross(now[0], now[1]), now[2]), 1.0, 1e-9);
    }
}

TEST_F(PersistentIdsTest, AContactKeepsItsIdentifierOnTheNextTriangle) {
    load(rodOnSquare("2 2 1  3 2 1", 1, "persistentIds='true'"));
    const auto before = idsOfAStep();
    ASSERT_EQ(before.size(), 1u);
    moveRod("8 8 1  9 8 1");
    EXPECT_EQ(idsOfAStep(), before);
}

TEST_F(PersistentIdsTest, ANewContactGetsAnUnusedIdentifier) {
    load(rodOnSquare("2 2 1  3 2 1  4 2 1", 2, "persistentIds='true'"));
    const auto both = idsOfAStep();
    ASSERT_EQ(both.size(), 2u);
    detect->d_distance.setValue(3.0);
    moveRod("2 2 9  3 2 1  4 2 1");  // the middle of the first edge is now too far
    const auto one = idsOfAStep();
    ASSERT_EQ(one.size(), 1u);
    EXPECT_EQ(one[0], both[1]);
    moveRod("2 2 1  3 2 1  4 2 1");  // and comes back: another contact
    const auto again = idsOfAStep();
    ASSERT_EQ(again.size(), 2u);
    EXPECT_NE(again[0], both[0]);
    EXPECT_NE(again[0], both[1]);
    EXPECT_EQ(again[1], both[1]);
}

TEST_F(PersistentIdsTest, AContactThatComesBackAfterAnAbsenceIsNew) {
    load(rodOnSquare("2 2 1  3 2 1", 1, "persistentIds='true'"));
    const auto before = idsOfAStep();
    ASSERT_EQ(before.size(), 1u);
    detect->d_distance.setValue(3.0);
    moveRod("2 2 9  3 2 9");
    step();  // no contact: a solver may ask nothing
    ASSERT_TRUE(constraint->d_container.getValue().empty());
    moveRod("2 2 1  3 2 1");
    const auto after = idsOfAStep();
    ASSERT_EQ(after.size(), 1u);
    EXPECT_NE(after[0], before[0]);
}

TEST_F(PersistentIdsTest, ThereIsNoBlockWithoutContact) {
    load(rodOnSquare("2 2 9  3 2 9", 1, "persistentIds='true'"));
    detect->d_distance.setValue(3.0);
    step();
    EXPECT_TRUE(ask().blocks.empty());
}

TEST_F(PersistentIdsTest, ContactsOfTheSameElementKeepDifferentIdentifiers) {
    load(rodOnSquare("2 2 1  3 2 1", 1, "persistentIds='true'"));
    std::vector<PersistentID> ids[2];
    for (auto& of : ids) {
        detect->doDetection();
        auto& output = *detect->d_output.beginEdit();
        ASSERT_EQ(output.size(), 1u);
        output.add(output[0].first->copy(), output[0].second->copy());
        detect->d_output.endEdit();
        constraint->processGeometricalData();
        const Info info = ask();
        of.assign(info.ids.begin(), info.ids.end());
    }
    ASSERT_EQ(ids[0].size(), 2u);
    EXPECT_NE(ids[0][0], ids[0][1]);
    EXPECT_EQ(ids[1], ids[0]);
}

TEST_F(PersistentIdsTest, AnUnknownKindOfProximityIsFollowedOnlyAsTheSecondOne) {
    for (const bool unknownFirst : {false, true}) {
        doTearDown();
        load(rodOnSquare("2 2 1  3 2 1", 1, "persistentIds='true'"));
        std::vector<PersistentID> ids;
        for (int i = 0; i < 2; i++) {
            detect->doDetection();
            auto& output = *detect->d_output.beginEdit();
            ASSERT_EQ(output.size(), 1u);
            const auto known = output[0].first;
            const BaseProximity::SPtr fixed(new FixedProximity(sofa::type::Vec3(2.5, 2, 0)));
            output.clear();
            if (unknownFirst)
                output.add(fixed, known);
            else
                output.add(known, fixed);
            detect->d_output.endEdit();
            constraint->processGeometricalData();
            const Info info = ask();
            ASSERT_EQ(info.ids.size(), 1u);
            ids.push_back(info.ids[0]);
        }
        EXPECT_EQ(ids[0] == ids[1], !unknownFirst);
    }
}

TEST_F(PersistentIdsTest, APairWithoutConstraintDoesNotShiftTheIdentifiers) {
    load(rodOnSquare("2 2 1  3 2 1  4 2 1  5 2 1", 3, "persistentIds='true'"));
    const auto all = idsOfAStep();
    ASSERT_EQ(all.size(), 3u);
    detect->doDetection();
    auto& output = *detect->d_output.beginEdit();
    sofa::collisionalgorithm::DetectionOutput<> changed;
    changed.add(output[0].first, output[0].second);
    changed.add(output[1].first, output[1].first);  // two points at the same place have no normal
    changed.add(output[2].first, output[2].second);
    output = changed;
    detect->d_output.endEdit();
    constraint->processGeometricalData();
    ASSERT_EQ(constraint->d_container.getValue().size(), 2u);
    const Info info = ask();
    ASSERT_EQ(info.ids.size(), 2u);
    EXPECT_EQ(info.ids[0], all[0]);
    EXPECT_EQ(info.ids[1], all[2]);
}

TEST_F(PersistentIdsTest, ContactsWithDifferentNumbersOfLinesAreNotDescribed) {
    load(rodOnSquare("2 2 1  3 2 1  4 2 1", 2, ""));
    detect->doDetection();
    const auto uneven = sofa::core::objectmodel::New<UnevenConstraint>();
    uneven->d_persistentIds.setValue(true);
    uneven->d_input.setValue(detect->d_output.getValue());
    uneven->processGeometricalData();
    ASSERT_EQ(uneven->d_container.getValue().size(), 2u);
    Info info;
    EXPECT_MSG_EMIT(Warning);
    uneven->getConstraintInfo(sofa::core::constraintparams::defaultInstance(), info.blocks, info.ids);
    EXPECT_TRUE(info.blocks.empty());
    EXPECT_TRUE(info.ids.empty());
}

TEST_F(PersistentIdsTest, ResetForgetsTheContacts) {
    load(rodOnSquare("2 2 1  3 2 1", 1, "persistentIds='true'"));
    const auto before = idsOfAStep();
    constraint->reset();
    const auto after = idsOfAStep();
    ASSERT_EQ(before.size(), 1u);
    ASSERT_EQ(after.size(), 1u);
    EXPECT_NE(after[0], before[0]);
}

TEST_F(PersistentIdsTest, ContactsOnTheSurfaceHaveIdentifiers) {
    load(POINT_BESIDE_CURVE);
    const auto before = idsOfAStep();
    ASSERT_EQ(before.size(), 1u);
    const auto pair = constraint->d_container.getValue()[0]->getFirstPair(0);
    ASSERT_NE(std::dynamic_pointer_cast<SweptSurfaceProximity>(pair), nullptr);
    EXPECT_EQ(idsOfAStep(), before);
}

namespace {

struct Rest {
    std::size_t iterations;  ///< of the last step
    double height;           ///< of a lower node
};

/// The example after one second, with LCPConstraintSolver
Rest restOfTheExample(bool persistentIds) {
    const Node::SPtr root = sofa::simulation::node::load(SCENES_DIR "/warmStart.scn");
    auto* contact = dynamic_cast<ConstraintUnilateral*>(root->getObject("contact"));
    EXPECT_TRUE(contact->d_persistentIds.getValue());
    contact->d_persistentIds.setValue(persistentIds);
    sofa::simulation::node::initRoot(root.get());
    for (int i = 0; i < 100; i++) sofa::simulation::node::animate(root.get(), 0.01);

    EXPECT_EQ(contact->d_container.getValue().size(), 7u);
    const auto* graph = dynamic_cast<const sofa::Data<std::map<std::string, sofa::type::vector<SReal>>>*>(
        root->getObject("solver")->findData("graph"));
    const auto* state = dynamic_cast<sofa::core::behavior::MechanicalState<sofa::defaulttype::Vec3Types>*>(
        root->getChild("truss")->getObject("state"));
    const Rest rest{graph->getValue().at("Error").size(),
                    state->read(sofa::core::vec_id::read_access::position)->getValue()[3].z()};
    sofa::simulation::node::unload(root);
    return rest;
}

}  // namespace

TEST_F(PersistentIdsTest, TheSolverOfTheExampleStartsFromThePreviousForces) {
    const Rest cold = restOfTheExample(false);
    const Rest warm = restOfTheExample(true);
    EXPECT_NEAR(cold.height, 0.2, 1e-3);
    EXPECT_NEAR(warm.height, cold.height, 1e-5);
    EXPECT_LT(2 * warm.iterations, cold.iterations);
}
