#pragma once

#include <CollisionAlgorithm/geometry/RadiusProfile.h>
#include <CollisionAlgorithm/proximity/SweptSurfaceProximity.h>
#include <ConstraintGeometry/constraint/ConstraintClearance.h>
#include <ConstraintGeometry/constraint/ConstraintUnilateral.h>

#include <optional>

namespace sofa::constraintgeometry {

/*!
 * \brief Unilateral contact (with or without friction) between two sphere-swept volumes: ConstraintUnilateral on the
 * pairs of centre points, with the thickness r1 + r2 read on each pair from the radius profiles (added to
 * contactDistance).  By default the force, and the friction, are applied on the centre curves.  With
 * `surfaceContact`, they are applied on the surfaces (SweptSurfaceProximity): friction then also gives a moment about
 * the axis of a rod and sees the rotation of its section.  This concerns the Hermite proximities (rigid frames); the
 * others (triangles, points, straight edges) are left on their points.
 */
class ConstraintSweptSphere : public ConstraintUnilateral {
public:
    SOFA_CLASS(ConstraintSweptSphere, ConstraintUnilateral);

    typedef core::objectmodel::SingleLink<ConstraintSweptSphere, collisionalgorithm::RadiusProfile,
                                          BaseLink::FLAG_STRONGLINK | BaseLink::FLAG_STOREPATH>
        ProfileLink;
    ProfileLink l_radius1, l_radius2;

    Data<bool> d_surfaceContact;

    ConstraintSweptSphere()
        : d_surfaceContact(initData(&d_surfaceContact, false, "surfaceContact",
                                    "apply the forces on the surfaces of the volumes, not on their centre curves")),
          l_radius1(initLink("radius1", "radius profile of the first proximity")),
          l_radius2(initLink("radius2", "radius profile of the second proximity")) {
    }

    void init() override {
        BaseConstraint::init();
        if (l_directions) this->addSlave(l_directions.get());
    }

    ConstraintNormal createConstraintNormal(const BaseProximity::SPtr& first,
                                            const BaseProximity::SPtr& second) const override {
        double thickness = 0.0;
        if (l_radius1) thickness += l_radius1->radiusAt(first);
        if (l_radius2) thickness += l_radius2->radiusAt(second);

        ConstraintNormal normal;
        if (l_directions) {
            normal = ConstraintUnilateral::createConstraintNormal(first, second);
        } else {
            // without directions: from the second centre to the first one, the normal between two rods or against a
            // ball; it flips if the centres cross
            normal = ConstraintNormal(first->getPosition() - second->getPosition());
            if (normal.size() == 0) return normal;
            normal.addViolationOffset(0, d_contactDistance.getValue());
            if (d_friction.getValue() != 0.0) {
                normal.addOrthogonalDirection();
                normal.addOrthogonalDirection();
                if (normal.size() != 3) return ConstraintNormal();
            }
        }
        normal.addViolationOffset(0, thickness);
        return normal;
    }

    void processGeometricalData() override {
        if (!d_surfaceContact.getValue()) {
            ConstraintUnilateral::processGeometricalData();
            return;
        }
        auto& container = *d_container.beginEdit();
        container.clear();
        for (const auto& pair : d_input.getValue()) {
            const BaseProximity::SPtr first = pair.first, second = pair.second;
            if (first == nullptr || second == nullptr) continue;
            const ConstraintNormal probe = createConstraintNormal(first, second);
            if (probe.size() == 0) continue;
            const type::Vec3 n = probe[0];  // from the second volume to the first one
            auto onSurface = [](const BaseProximity::SPtr& p, const std::optional<double>& arm,
                                const type::Vec3& direction) -> BaseProximity::SPtr {
                const auto hermite = std::dynamic_pointer_cast<collisionalgorithm::HermiteEdgeProximity>(p);
                if (!hermite || !arm) return p;
                return collisionalgorithm::SweptSurfaceProximity::create(hermite, direction * *arm);
            };
            std::optional<double> r1, r2;
            if (l_radius1) r1 = l_radius1->radiusAt(first);
            if (l_radius2) r2 = l_radius2->radiusAt(second);
            // the directions and radii are those of the centre points
            auto normalCreator = [this, first, second](const BaseProximity::SPtr&, const BaseProximity::SPtr&) {
                return createConstraintNormal(first, second);
            };
            auto resolutionCreator = [this](const BaseInternalConstraint* cst) {
                return createConstraintResolution(cst);
            };
            auto constraint = InternalConstraint<BaseProximity, BaseProximity>::create(
                onSurface(first, r1, -n), onSurface(second, r2, n), normalCreator, resolutionCreator);
            if (constraint->size()) container.push_back(constraint);
        }
        d_container.endEdit();
    }
};

/*!
 * \brief A rod inside a bore, both with variable radii: ConstraintClearance whose clearance is, on each pair, the bore
 * radius (radius2) minus the rod radius (radius1), plus `clearance` (0 by default).
 */
class ConstraintSweptClearance : public ConstraintClearance {
public:
    SOFA_CLASS(ConstraintSweptClearance, ConstraintClearance);

    typedef core::objectmodel::SingleLink<ConstraintSweptClearance, collisionalgorithm::RadiusProfile,
                                          BaseLink::FLAG_STRONGLINK | BaseLink::FLAG_STOREPATH>
        ProfileLink;
    ProfileLink l_radius1, l_radius2;

    ConstraintSweptClearance()
        : l_radius1(initLink("radius1", "radius profile of the inner rod")),
          l_radius2(initLink("radius2", "radius profile of the bore")) {
    }

    core::behavior::ConstraintResolution* createConstraintResolution(const BaseInternalConstraint* cst) const override {
        if ((cst->size() != 2 && cst->size() != 3) || !l_radius1 || !l_radius2) return nullptr;
        const auto first = std::dynamic_pointer_cast<BaseProximity>(cst->getFirstPair(0));
        const auto second = std::dynamic_pointer_cast<BaseProximity>(cst->getSecondPair(0));
        const double play = l_radius2->radiusAt(second) - l_radius1->radiusAt(first) + d_clearance.getValue();
        return new ClearanceResolution(std::max(play, 0.0), cst->size() == 3 ? d_friction.getValue() : 0.0);
    }
};

}  // namespace sofa::constraintgeometry
