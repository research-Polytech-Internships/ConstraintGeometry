#include <ConstraintGeometry/constraint/ConstraintBilateral.h>
#include <ConstraintGeometry/constraint/ConstraintClearance.h>
#include <ConstraintGeometry/forcefield/BarrierClearanceForceField.h>
#include <ConstraintGeometry/forcefield/BarrierContactForceField.h>
#include <ConstraintGeometry/solver/IncrementalPotentialIntegrationScheme.h>
#include <sofa/core/ObjectFactory.h>

namespace sofa::constraintgeometry {
// registered here: ConstraintClearance, the barriers and the scheme are header-only and need no source file of their
// own
void registerConstraintClearance(sofa::core::ObjectFactory* factory) {
    factory->registerObjects(
        sofa::core::ObjectRegistrationData(
            "Keeps a point within a given distance of an axis (rod inside a tube with radial play)")
            .add<ConstraintClearance>());
}

void registerBarrierClearanceForceField(sofa::core::ObjectFactory* factory) {
    factory->registerObjects(sofa::core::ObjectRegistrationData(
                                 "Keeps a point within a given distance of an axis with the barrier energy of IPC")
                                 .add<BarrierClearanceForceField>());
}

void registerBarrierContactForceField(sofa::core::ObjectFactory* factory) {
    factory->registerObjects(
        sofa::core::ObjectRegistrationData("Keeps a point on the free side of a surface with the barrier energy of IPC")
            .add<BarrierContactForceField>());
}

void registerIncrementalPotentialIntegrationScheme(sofa::core::ObjectFactory* factory) {
    factory->registerObjects(
        sofa::core::ObjectRegistrationData("Implicit Euler step solved as in IPC: Newton, step filter and line search")
            .add<IncrementalPotentialIntegrationScheme>());
}

void registerConstraintBilateral(sofa::core::ObjectFactory* factory) {
    factory->registerObjects(sofa::core::ObjectRegistrationData(
                                 "Implements bilateral constraints between an origin and a destination geometry")
                                 .add<ConstraintBilateral>());
}
}  // namespace sofa::constraintgeometry
