#include <ConstraintGeometry/constraint/ConstraintBilateral.h>
#include <ConstraintGeometry/constraint/ConstraintClearance.h>
#include <sofa/core/ObjectFactory.h>

namespace sofa::constraintgeometry {
// registered here: ConstraintClearance is header-only and needs no source file of its own
void registerConstraintClearance(sofa::core::ObjectFactory* factory) {
    factory->registerObjects(
        sofa::core::ObjectRegistrationData(
            "Keeps a point within a given distance of an axis (rod inside a tube with radial play)")
            .add<ConstraintClearance>());
}

void registerConstraintBilateral(sofa::core::ObjectFactory* factory) {
    factory->registerObjects(sofa::core::ObjectRegistrationData(
                                 "Implements bilateral constraints between an origin and a destination geometry")
                                 .add<ConstraintBilateral>());
}
}  // namespace sofa::constraintgeometry
