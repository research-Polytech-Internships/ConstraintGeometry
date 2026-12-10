#include <ConstraintGeometry/constraint/ConstraintSweptSphere.h>
#include <ConstraintGeometry/constraint/ConstraintUnilateral.h>
#include <sofa/core/ObjectFactory.h>

namespace sofa::constraintgeometry {
void registerConstraintUnilateral(sofa::core::ObjectFactory* factory) {
    factory->registerObjects(sofa::core::ObjectRegistrationData(
                                 "Implements unilateral constraints between an origin and a destination geometry")
                                 .add<ConstraintUnilateral>());
    // registered here so that the swept-sphere constraints, which are header-only, need no new source file
    factory->registerObjects(sofa::core::ObjectRegistrationData("Unilateral contact between sphere-swept volumes")
                                 .add<ConstraintSweptSphere>());
    factory->registerObjects(sofa::core::ObjectRegistrationData("Rod with a radius inside a bore with a radius")
                                 .add<ConstraintSweptClearance>());
}
}  // namespace sofa::constraintgeometry
