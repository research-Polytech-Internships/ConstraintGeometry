#pragma once

#include <ConstraintGeometry/BaseConstraint.h>
#include <ConstraintGeometry/constraint/ClearanceResolution.h>
#include <ConstraintGeometry/directions/TransverseDirection.h>

namespace sofa::constraintgeometry {

/*!
 * \brief The ConstraintClearance class
 * Keeps the first proximity of each pair within `clearance` of an axis through the second one: a rod inside a tube,
 * with radial play, with friction along the axis if `mu` > 0.  The directions must give the two lines orthogonal to the
 * axis (TransverseDirection).  See ClearanceResolution.  With `mu` > 0 a third line, along the axis, carries Coulomb
 * friction.
 */
class SOFA_CONSTRAINTGEOMETRY_API ConstraintClearance
    : public TBaseConstraint<collisionalgorithm::BaseProximity, collisionalgorithm::BaseProximity> {
public:
    SOFA_CLASS(ConstraintClearance, SOFA_TEMPLATE2(TBaseConstraint, BaseProximity, BaseProximity));

    Data<double> d_clearance;
    Data<double> d_friction;
    core::objectmodel::SingleLink<ConstraintClearance, ConstraintDirection,
                                  BaseLink::FLAG_STRONGLINK | BaseLink::FLAG_STOREPATH>
        l_directions;

    ConstraintClearance()
        : d_clearance(initData(&d_clearance, 0.0, "clearance",
                               "Largest distance of the point to the axis (radial play); 0 keeps it on the axis")),
          d_friction(initData(&d_friction, 0.0, "mu",
                              "Coefficient of Coulomb friction along the axis, on the force of the wall (0: none)")),
          l_directions(initLink("directions", "link to the two directions orthogonal to the axis")) {
    }

    void init() override {
        BaseConstraint::init();
        if (l_directions == NULL) {
            msg_error() << "Error you must provide the directions to solve the constraints";
        } else {
            this->addSlave(l_directions.get());
        }
        if (d_clearance.getValue() < 0.0) {
            msg_error() << "clearance must not be negative; 0 is used";
            d_clearance.setValue(0.0);
        }
    }

    ConstraintNormal createConstraintNormal(const BaseProximity::SPtr& first,
                                            const BaseProximity::SPtr& second) const override {
        if (l_directions == NULL) return ConstraintNormal();
        ConstraintNormal normal = l_directions->createConstraintsNormal(first, second);
        if (normal.size() == 2 && d_friction.getValue() > 0.0) {
            normal.add(cross(normal[0], normal[1]));  // the axis: the two directions are transverse and orthogonal
            return normal.size() == 3 ? normal : ConstraintNormal();
        }
        if (normal.size() == 2) return normal;
        if (normal.size() != 0) msg_error() << "The directions must give two lines, got " << normal.size();
        return ConstraintNormal();
    }

    core::behavior::ConstraintResolution* createConstraintResolution(const BaseInternalConstraint* cst) const override {
        if (cst->size() != 2 && cst->size() != 3) return nullptr;
        return new ClearanceResolution(std::max(d_clearance.getValue(), 0.0),
                                       cst->size() == 3 ? d_friction.getValue() : 0.0);
    }

protected:
    sofa::type::vector<std::string> getBaseConstraintIdentifiers() override final {
        return {"Clearance"};
    }
};

}  // namespace sofa::constraintgeometry
