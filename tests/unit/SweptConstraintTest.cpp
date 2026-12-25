#include <CollisionAlgorithm/algorithm/ClosestProximityAlgorithm.h>
#include <ConstraintGeometry/constraint/ConstraintSweptSphere.h>
#include <gtest/gtest.h>
#include <sofa/core/ExecParams.h>
#include <sofa/linearalgebra/FullVector.h>
#include <sofa/simulation/Node.h>
#include <sofa/simulation/common/SceneLoaderXML.h>
#include <sofa/testing/BaseSimulationTest.h>

#include <cmath>
#include <memory>
#include <sstream>

using namespace sofa::constraintgeometry;
using sofa::collisionalgorithm::SweptSurfaceProximity;
using sofa::simulation::Node;
using sofa::simulation::SceneLoaderXML;
using sofa::testing::BaseSimulationTest;
using sofa::type::Vec3;

namespace {

// A point of radius 0.1 at (5, 1, 0) beside a straight rod of radius 0.2 to 0.4 along x: radius 0.3 at x = 5.
// The rod is made of two points (EdgeGeometry) or of two frames (HermiteEdgeGeometry).
std::string makeScene(const std::string& rodGeometry, const std::string& constraint) {
    const bool frames = rodGeometry == "HermiteEdgeGeometry";
    std::stringstream scene;
    scene << "<Node name='root'><Node name='rod'>"
          << "<EdgeSetTopologyContainer name='topology' position='0 0 0  10 0 0' edges='0 1'/>"
          << (frames ? "<MechanicalObject name='state' template='Rigid3d' position='0 0 0 0 0 0 1  10 0 0 0 0 0 1'/>"
                     : "<MechanicalObject name='state' template='Vec3d' position='0 0 0  10 0 0'/>")
          << "<" << rodGeometry << " name='geometry' mstate='@state' topology='@topology'/>"
          << "<EdgeNormalHandler name='tangent' geometry='@geometry'/>"
          << "<TransverseDirection name='transverse' handler='@tangent'/>"
          << "<RadiusProfile name='profile' geometry='@geometry' radii='0.2 0.4'/>"
          << "</Node><Node name='point'>"
          << "<MechanicalObject name='state' template='Vec3d' position='5 1 0'/>"
          << "<PointGeometry name='geometry' mstate='@state'/>"
          << "<RadiusProfile name='profile' geometry='@geometry' radii='0.1'/></Node>"
          << "<ClosestProximityAlgorithm name='detect' from='@point/geometry' dest='@rod/geometry' distance='100'/>"
          << constraint << "</Node>";
    return scene.str();
}

const char* LINKS = "input='@detect.collisionOutput' radius1='@point/profile' radius2='@rod/profile'";

}  // namespace

class SweptConstraintTest : public BaseSimulationTest {
public:
    Node::SPtr root;
    sofa::collisionalgorithm::BaseProximity::SPtr first, second;

    void doSetUp() override {
        this->loadPlugins({"Sofa.Component.StateContainer", "Sofa.Component.Topology.Container.Dynamic",
                           "CollisionAlgorithm", "ConstraintGeometry"});
    }

    void doTearDown() override {
        first.reset();
        second.reset();
        if (root) sofa::simulation::node::unload(root);
        root.reset();
    }

    /// Loads the scene, detects the pair and gives free positions equal to the positions
    template <class CONSTRAINT>
    CONSTRAINT* load(const std::string& scene) {
        doTearDown();
        root = SceneLoaderXML::loadFromMemory("testscene", scene.c_str());
        if (!root) return nullptr;
        root->init(sofa::core::execparams::defaultInstance());
        auto* detect = dynamic_cast<sofa::collisionalgorithm::ClosestProximityAlgorithm*>(root->getObject("detect"));
        if (!detect) return nullptr;
        detect->doDetection();
        if (detect->d_output.getValue().size() != 1) return nullptr;
        first = detect->d_output.getValue()[0].first;
        second = detect->d_output.getValue()[0].second;
        freeAsPosition<sofa::defaulttype::Vec3Types>("point");
        freeAsPosition<sofa::defaulttype::Vec3Types>("rod");
        freeAsPosition<sofa::defaulttype::Rigid3dTypes>("rod");
        return dynamic_cast<CONSTRAINT*>(root->getObject("constraint"));
    }

    template <class TYPES>
    void freeAsPosition(const std::string& node) {
        auto* state =
            dynamic_cast<sofa::core::behavior::MechanicalState<TYPES>*>(root->getChild(node)->getObject("state"));
        if (!state) return;
        const auto x = sofa::helper::getReadAccessor(
            *state->read(sofa::core::ConstVecCoordId(sofa::core::vec_id::read_access::position)));
        auto free = sofa::helper::getWriteOnlyAccessor(*state->write(sofa::core::vec_id::write_access::freePosition));
        free.resize(x.size());
        for (unsigned i = 0; i < x.size(); i++) free[i] = x[i];
    }

    double firstViolation(const ConstraintNormal& normal) const {
        sofa::linearalgebra::FullVector<double> delta(normal.size());
        normal.computeViolations(0, first, second, &delta);
        return delta.element(0);
    }
};

TEST_F(SweptConstraintTest, TheRadiusIsLinearAlongTheEdgesAndCurves) {
    for (const std::string& rod : {std::string("EdgeGeometry"), std::string("HermiteEdgeGeometry")}) {
        auto* constraint = load<ConstraintSweptSphere>(
            makeScene(rod, std::string("<ConstraintSweptSphere name='constraint' ") + LINKS + "/>"));
        ASSERT_NE(constraint, nullptr) << rod;
        EXPECT_NEAR(constraint->l_radius1->radiusAt(first), 0.1, 1e-12) << rod;
        EXPECT_NEAR(constraint->l_radius2->radiusAt(second), 0.3, 1e-9) << rod;
    }
}

TEST_F(SweptConstraintTest, TheGapIsTheDistanceMinusTheRadiiAndTheContactDistance) {
    auto* constraint = load<ConstraintSweptSphere>(
        makeScene("EdgeGeometry",
                  std::string("<ConstraintSweptSphere name='constraint' contactDistance='0.05' ") + LINKS + "/>"));
    ASSERT_NE(constraint, nullptr);
    const ConstraintNormal normal = constraint->createConstraintNormal(first, second);
    ASSERT_EQ(normal.size(), 1u);
    EXPECT_NEAR((normal[0] - Vec3(0, 1, 0)).norm(), 0.0, 1e-12);  // from the rod to the point
    EXPECT_NEAR(firstViolation(normal), 1.0 - 0.1 - 0.3 - 0.05, 1e-9);

    constraint = load<ConstraintSweptSphere>(
        makeScene("EdgeGeometry", std::string("<ConstraintSweptSphere name='constraint' mu='0.5' ") + LINKS + "/>"));
    ASSERT_NE(constraint, nullptr);
    EXPECT_EQ(constraint->createConstraintNormal(first, second).size(), 3u);
}

TEST_F(SweptConstraintTest, WithSurfaceContactTheForcesAreAppliedOnTheSurfaces) {
    auto* constraint = load<ConstraintSweptSphere>(
        makeScene("HermiteEdgeGeometry",
                  std::string("<ConstraintSweptSphere name='constraint' surfaceContact='true' ") + LINKS + "/>"));
    ASSERT_NE(constraint, nullptr);
    constraint->processGeometricalData();
    const auto& container = constraint->d_container.getValue();
    ASSERT_EQ(container.size(), 1u);
    // the first proximity is not on a curve: it is unchanged
    EXPECT_EQ(std::dynamic_pointer_cast<SweptSurfaceProximity>(container[0]->getFirstPair(0)), nullptr);
    // the one on the rod gets an arm from the axis to the surface, towards the point; its position stays that of the
    // axis
    const auto surface = std::dynamic_pointer_cast<SweptSurfaceProximity>(container[0]->getSecondPair(0));
    ASSERT_NE(surface, nullptr);
    EXPECT_NEAR((surface->arm() - Vec3(0, 0.3, 0)).norm(), 0.0, 1e-9);
    EXPECT_NEAR((surface->getPosition() - Vec3(5, 0, 0)).norm(), 0.0, 1e-9);

    // a rotation of the section about the axis during the free motion moves the point of the surface, not the axis
    auto* rod = dynamic_cast<sofa::core::behavior::MechanicalState<sofa::defaulttype::Rigid3dTypes>*>(
        root->getChild("rod")->getObject("state"));
    ASSERT_NE(rod, nullptr);
    const double angle = 0.02;
    {
        auto free = sofa::helper::getWriteAccessor(*rod->write(sofa::core::vec_id::write_access::freePosition));
        for (unsigned i = 0; i < free.size(); i++)
            free[i].getOrientation() = sofa::type::Quatd(std::sin(angle / 2), 0, 0, std::cos(angle / 2));
    }
    const Vec3 moved = surface->getPosition(sofa::core::vec_id::write_access::freePosition);
    EXPECT_NEAR((moved - Vec3(5, 0, 0.3 * angle)).norm(), 0.0, 1e-9);
}

TEST_F(SweptConstraintTest, TheRecoveryLimitKnowsTheApproachOfTheFreeMotion) {
    auto* constraint = load<ConstraintSweptSphere>(makeScene(
        "EdgeGeometry", std::string("<ConstraintSweptSphere name='constraint' maxRecovery='0.1' ") + LINKS + "/>"));
    ASSERT_NE(constraint, nullptr);
    constraint->processGeometricalData();
    const auto& container = constraint->d_container.getValue();
    ASSERT_EQ(container.size(), 1u);

    // the point moves 0.5 towards the rod during the free motion
    auto* point = dynamic_cast<sofa::core::behavior::MechanicalState<sofa::defaulttype::Vec3Types>*>(
        root->getChild("point")->getObject("state"));
    ASSERT_NE(point, nullptr);
    sofa::helper::getWriteAccessor(*point->write(sofa::core::vec_id::write_access::freePosition))[0][1] -= 0.5;

    std::unique_ptr<sofa::core::behavior::ConstraintResolution> resolution(container[0]->createConstraintResolution());
    auto* contact = dynamic_cast<UnilateralConstraintResolution*>(resolution.get());
    ASSERT_NE(contact, nullptr);
    EXPECT_NEAR(contact->m_approach, -0.5, 1e-12);
}

TEST_F(SweptConstraintTest, TheClearanceOfASweptBoreIsTheDifferenceOfTheRadii) {
    for (const double mu : {0.0, 0.5}) {
        std::stringstream options;
        options << "<ConstraintSweptClearance name='constraint' directions='@rod/transverse' clearance='0.05' mu='"
                << mu << "' " << LINKS << "/>";
        auto* constraint = load<ConstraintSweptClearance>(makeScene("EdgeGeometry", options.str()));
        ASSERT_NE(constraint, nullptr);
        constraint->processGeometricalData();
        const auto& container = constraint->d_container.getValue();
        ASSERT_EQ(container.size(), 1u);
        EXPECT_EQ(container[0]->size(), mu > 0 ? 3u : 2u);
        std::unique_ptr<sofa::core::behavior::ConstraintResolution> resolution(
            container[0]->createConstraintResolution());
        auto* clearance = dynamic_cast<ClearanceResolution*>(resolution.get());
        ASSERT_NE(clearance, nullptr);
        EXPECT_NEAR(clearance->m_radius, 0.3 - 0.1 + 0.05, 1e-9);
        EXPECT_DOUBLE_EQ(clearance->m_friction, mu);
    }
}
