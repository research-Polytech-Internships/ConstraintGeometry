#pragma once

#include <ConstraintGeometry/BaseConstraint.h>
#include <ConstraintGeometry/constraint/UnilateralResolution.h>
#include <ConstraintGeometry/directions/ContactDirection.h>

namespace sofa {

namespace constraintgeometry {

/*!
 * \brief The ConstraintUnilateral class
 * Applies specified algorithm on 'from' and 'dest' geometry
 */
class SOFA_CONSTRAINTGEOMETRY_API ConstraintUnilateral
    : public TBaseConstraint<collisionalgorithm::BaseProximity, collisionalgorithm::BaseProximity> {
public:
    SOFA_CLASS(ConstraintUnilateral,
               SOFA_TEMPLATE2(TBaseConstraint, collisionalgorithm::BaseProximity, collisionalgorithm::BaseProximity));

    Data<double> d_friction;
    Data<double> d_contactDistance;
    Data<bool> d_frictionCone;
    Data<double> d_maxforce0;
    Data<double> d_maxforce1;
    Data<double> d_maxforce2;
    Data<double> d_compliance;
    Data<double> d_maxRecovery;
    Data<bool> d_frictionBlock;

    core::objectmodel::SingleLink<ConstraintUnilateral, ConstraintDirection,
                                  BaseLink::FLAG_STRONGLINK | BaseLink::FLAG_STOREPATH>
        l_directions;

    ConstraintUnilateral()
        : d_friction(initData(&d_friction, 0.0, "mu", "Friction")),
          d_contactDistance(initData(&d_contactDistance, 0.0, "contactDistance",
                                     "Thickness of the contact: the constraint is violated as soon as the gap along "
                                     "the normal is smaller than this distance (e.g. radius of a rod)")),
          d_frictionCone(initData(&d_frictionCone, false, "frictionCone",
                                  "Project the friction force on the Coulomb cone (true) instead of bounding each "
                                  "tangential component by mu * normal force (false, a pyramid)")),
          d_maxforce0(initData(&d_maxforce0, std::numeric_limits<double>::max(), "maxForce0",
                               "Max force applied on the first axis")),
          d_maxforce1(initData(&d_maxforce1, std::numeric_limits<double>::max(), "maxForce1",
                               "Max force applied on the second axis")),
          d_maxforce2(initData(&d_maxforce2, std::numeric_limits<double>::max(), "maxForce2",
                               "Max force applied on the third axis")),
          d_compliance(initData(&d_compliance, 0.0, "compliance",
                                "Soft contact: it settles at a penetration of compliance * force (length over the "
                                "unit of the constraint force, 0: rigid)")),
          d_maxRecovery(initData(&d_maxRecovery, std::numeric_limits<double>::max(), "maxRecovery",
                                 "Largest part of the penetration present at the start of a step that is corrected "
                                 "in it (length unit of the scene); the approach during the step is always "
                                 "cancelled")),
          d_frictionBlock(initData(&d_frictionBlock, false, "frictionBlock",
                                   "Solve the two tangential forces together, on the Coulomb disk in the metric of "
                                   "their block, instead of one after the other")),
          l_directions(initLink("directions", "link to the default direction")) {
    }

    /// Only the tangential forces solved together give the same friction whatever the tangents
    bool hasFreeTangents() const override {
        return d_friction.getValue() != 0.0 && d_frictionBlock.getValue() &&
               std::min(d_maxforce1.getValue(), d_maxforce2.getValue()) == std::numeric_limits<double>::max();
    }

    ConstraintNormal createConstraintNormal(const BaseProximity::SPtr& first,
                                            const BaseProximity::SPtr& second) const override {
        if (l_directions == NULL) return ConstraintNormal();

        ConstraintNormal CN = l_directions->createConstraintsNormal(first, second);
        if (CN.size() == 0) return CN;

        CN.addViolationOffset(0, d_contactDistance.getValue());

        if (d_friction.getValue() != 0.0) {
            CN.addOrthogonalDirection();
            CN.addOrthogonalDirection();

            // The friction resolution expects exactly three directions.
            if (CN.size() != 3) return ConstraintNormal();
        }

        return CN;
    }

    void init() override {
        BaseConstraint::init();
        if (l_directions == NULL) {
            msg_error(this) << "Error you must provide the directions to solve the constraints ";
        } else {
            this->addSlave(l_directions.get());
        }
    }

    /*!
     * \brief createConstraintResolution : factory method for constraint solvers
     * \param cst : InternalConstraint
     * \return (UnilateralConstraint|UnilateralFriction)Resolution => abstract ConstraintResolution ptr
     */
    core::behavior::ConstraintResolution* createConstraintResolution(const BaseInternalConstraint* cst) const override {
        const double approach = d_maxRecovery.getValue() < std::numeric_limits<double>::max() ? approachOf(cst) : 0.0;
        if (cst->size() == 1) {
            auto* resolution = new UnilateralConstraintResolution(d_maxforce0.getValue());
            resolution->m_compliance = d_compliance.getValue();
            resolution->m_maxRecovery = d_maxRecovery.getValue();
            resolution->m_approach = approach;
            return resolution;
        } else if (cst->size() == 3) {
            auto* resolution =
                new UnilateralFrictionResolution(d_friction.getValue(), d_maxforce0.getValue(), d_maxforce1.getValue(),
                                                 d_maxforce2.getValue(), d_frictionCone.getValue());
            resolution->m_compliance = d_compliance.getValue();
            resolution->m_maxRecovery = d_maxRecovery.getValue();
            resolution->m_approach = approach;
            resolution->m_block = d_frictionBlock.getValue();
            return resolution;
        }
        std::cerr << "Error the size of the constraint is not correct in ConstraintUnilateral size=" << cst->size()
                  << std::endl;
        return NULL;
    }

protected:
    /// Change of the gap along the normal during the free motion
    static double approachOf(const BaseInternalConstraint* cst) {
        const auto first = cst->getFirstPair(0), second = cst->getSecondPair(0);
        if (first == nullptr || second == nullptr || cst->getConstraintNormal().empty()) return 0.0;
        const auto free = core::vec_id::write_access::freePosition;
        return dot(
            (first->getPosition(free) - first->getPosition()) - (second->getPosition(free) - second->getPosition()),
            cst->getConstraintNormal()[0][0]);
    }

    sofa::type::vector<std::string> getBaseConstraintIdentifiers() override final {
        return {"Unilateral"};
    }
};

}  // namespace constraintgeometry

}  // namespace sofa
