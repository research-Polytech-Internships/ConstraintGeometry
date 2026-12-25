#pragma once

#include <CollisionAlgorithm/BaseAlgorithm.h>
#include <CollisionAlgorithm/BaseGeometry.h>
#include <CollisionAlgorithm/BaseProximity.h>
#include <CollisionAlgorithm/toolbox/ProximityKey.h>
#include <ConstraintGeometry/ConstraintDirection.h>
#include <ConstraintGeometry/ConstraintNormal.h>
#include <ConstraintGeometry/ConstraintResponse.h>
#include <ConstraintGeometry/InternalConstraint.h>
#include <ConstraintGeometry/config.h>
#include <sofa/core/behavior/BaseLagrangianConstraint.h>

#include <algorithm>
#include <utility>
#include <vector>

namespace sofa::constraintgeometry {

class SOFA_CONSTRAINTGEOMETRY_API BaseConstraint : public sofa::core::behavior::BaseLagrangianConstraint {
public:
    virtual ~BaseConstraint() {
    }

    unsigned getCId() const {
        return this->d_constraintIndex.getValue();
    }

    unsigned getSize() const {
        return m_nbConstraints;
    }
    unsigned m_nbConstraints = 0;
};

/*!
 * \brief The BaseConstraint abstract class is the implementation of sofa's abstract BaseLagrangianConstraint
 */
template <class FIRST = collisionalgorithm::BaseProximity, class SECOND = collisionalgorithm::BaseProximity>
class TBaseConstraint : public BaseConstraint {
public:
    SOFA_CLASS(BaseConstraint, sofa::core::behavior::BaseLagrangianConstraint);

    typedef collisionalgorithm::BaseProximity BaseProximity;
    typedef typename InternalConstraint<FIRST, SECOND>::SPtr InternalConstraintSPtr;

    Data<double> d_drawScale;
    Data<bool> d_draw;
    Data<collisionalgorithm::DetectionOutput<FIRST, SECOND> >
        d_input;  // THIS SHOULD BE REPLACED BY A PAIR OF CST PROXIMITY INPUT
    Data<std::vector<BaseInternalConstraint::SPtr> > d_container;
    Data<bool> d_persistentIds;

    TBaseConstraint()
        : d_drawScale(initData(&d_drawScale, 1.0, "draw_scale", "draw scale")),
          d_draw(initData(&d_draw, true, "draw", "draw ")),
          d_input(initData(&d_input, "input", "Link to detection output")),
          d_container(initData(&d_container, "internalConstraint", "Internal constraint vector")),
          d_persistentIds(initData(&d_persistentIds, false, "persistentIds",
                                   "Give the solver an identifier per contact, kept from one step to the next, so that "
                                   "it can start from the forces of the previous step (LCPConstraintSolver does it by "
                                   "default)")) {
    }

    virtual ConstraintNormal createConstraintNormal(const typename FIRST::SPtr& first,
                                                    const typename SECOND::SPtr& second) const = 0;

    virtual core::behavior::ConstraintResolution* createConstraintResolution(
        const BaseInternalConstraint* cst) const = 0;

    /// The constraint of a detected pair (null or of size 0: no constraint)
    virtual InternalConstraintSPtr createInternalConstraint(const typename FIRST::SPtr& first,
                                                            const typename SECOND::SPtr& second) const {
        auto normalCreator = [this](const typename FIRST::SPtr& p1, const typename SECOND::SPtr& p2) {
            return createConstraintNormal(p1, p2);
        };
        auto resolutionCreator = [this](const BaseInternalConstraint* cst) { return createConstraintResolution(cst); };
        return InternalConstraint<FIRST, SECOND>::create(first, second, normalCreator, resolutionCreator);
    }

    /// Whether the result does not depend on the directions of the tangents (lines 1 and 2 of a contact): they can then
    /// be kept from one step to the next
    virtual bool hasFreeTangents() const {
        return false;
    }

    /*!
     * \brief processGeometricalData
     * Clears constraint container and recreates constraints
     */
    void processGeometricalData() override {
        auto& container = *d_container.beginEdit();

        container.clear();  // clear previsou constraints
        m_contactIds.clear();

        auto& input = d_input.getValue();
        const bool identify = d_persistentIds.getValue();
        if (identify) identifyPairs();
        for (unsigned i = 0; i < input.size(); i++) {
            if (input[i].first == nullptr || input[i].second == nullptr) continue;

            const auto constraint = createInternalConstraint(input[i].first, input[i].second);
            if (constraint == nullptr || constraint->size() == 0) continue;
            container.push_back(constraint);
            if (!identify) continue;
            m_contactIds.push_back(m_pairIds[i]);
            if (hasFreeTangents()) {  // otherwise the forces of the previous step would be along other directions
                constraint->alignTangents(m_pairTangents[i]);
                m_pairTangents[i] = constraint->getConstraintNormal()[0][1];
            }
        }

        d_container.endEdit();
    }

    /*!
     * \brief getConstraintInfo describes the contacts to the solver, with their identifiers (see `persistentIds`)
     * Nothing is given if the contacts do not all have the same number of lines, which SOFA cannot describe.
     */
    void getConstraintInfo(const core::ConstraintParams* /*cParams*/, VecConstraintBlockInfo& blocks,
                           VecPersistentID& ids) override {
        if (m_contactIds.empty()) return;

        const auto& container = d_container.getValue();
        const unsigned size = container.front()->size();
        for (const auto& constraint : container) {
            if (constraint->size() != size) {
                msg_warning() << "The contacts have different numbers of lines: no identifier is given to the solver";
                return;
            }
        }

        ConstraintBlockInfo info;
        info.parent = this;
        info.const0 = this->d_constraintIndex.getValue();
        info.nbLines = size;
        info.nbGroups = container.size();
        info.hasId = true;
        info.offsetId = ids.size();
        blocks.push_back(info);
        for (const PersistentID id : m_contactIds) ids.push_back(id);
    }

    void reset() override {
        BaseConstraint::reset();
        m_matcher.clear();
        m_pairIds.clear();
        m_pairTangents.clear();
        m_contactIds.clear();
    }

    /*!
     * \brief buildConstraintMatrix loops through the constaint container and builds constraint matrix
     * \param cId
     * \param constraintId
     */
    virtual void buildConstraintMatrix(const core::ConstraintParams* /*cParams*/, core::MultiMatrixDerivId cId,
                                       unsigned int& constraintId) override {
        setConstraintId(constraintId);
        m_nbConstraints = 0;
        for (unsigned i = 0; i < d_container.getValue().size(); i++) {
            d_container.getValue()[i]->buildConstraintMatrix(cId, constraintId);
            m_nbConstraints += d_container.getValue()[i]->size();
        }
    }

    /*!
     * \brief getConstraintViolation gets constraint violation for each constraint in constraint container
     * \param v
     */
    virtual void getConstraintViolation(const core::ConstraintParams* /*cParams*/, linearalgebra::BaseVector* v,
                                        unsigned /*cid*/) override {
        for (unsigned i = 0; i < d_container.getValue().size(); i++)
            d_container.getValue()[i]->getConstraintViolation(v);
    }

    /*!
     * \brief getConstraintResolution creates constraint resolution for each constaint in container
     * \param resTab
     * \param offset
     */
    virtual void getConstraintResolution(const core::ConstraintParams* /*cParams*/,
                                         std::vector<core::behavior::ConstraintResolution*>& resTab,
                                         unsigned int& offset) override {
        for (unsigned i = 0; i < d_container.getValue().size(); i++) {
            const unsigned size = d_container.getValue()[i]->size();
            if (offset + size > resTab.size()) {
                msg_error(this) << "Constraint resolution table is too small (" << resTab.size() << " entries, "
                                << (offset + size) << " required)";
                return;
            }

            resTab[offset] = d_container.getValue()[i]->createConstraintResolution();
            offset += size;
        }
    }

    void draw(const core::visual::VisualParams* vparams) override {
        if (!d_draw.getValue()) return;
        if (d_drawScale.getValue() > std::numeric_limits<double>::min()) {
            if (vparams->displayFlags().getShowInteractionForceFields()) {
                for (unsigned i = 0; i < d_container.getValue().size(); i++)
                    d_container.getValue()[i]->draw(vparams, d_drawScale.getValue());
            }

            if (vparams->displayFlags().getShowCollisionModels()) {
                glDisable(GL_LIGHTING);
                glColor4f(0, 1, 0, 1);

                glBegin(GL_LINES);
                for (unsigned i = 0; i < d_container.getValue().size(); i++) {
                    for (unsigned j = 0; j < d_container.getValue()[i]->getPairSize(); j++) {
                        glVertex3dv(d_container.getValue()[i]->getFirstPair(j)->getPosition().data());
                        glVertex3dv(d_container.getValue()[i]->getSecondPair(j)->getPosition().data());
                    }
                }
                glEnd();
            }
        }
    }

    /*!
     * \brief storeLambda, virtual method called for each container in storeLambda
     * \param cst : Internal Constraint Shared Pointer (typedef in Internal Constraint)
     * \param cParams
     * \param res
     * \param lambda
     */
    virtual void storeLambda(const BaseInternalConstraint::SPtr& cst, const core::ConstraintParams* cParams,
                             core::MultiVecDerivId res, const sofa::linearalgebra::BaseVector* lambda) {
        cst->storeLambda(cParams, res, lambda);
    }

    /*!
     * \brief storeLambda for each constraint in container
     * \param cParams
     * \param res
     * \param lambda
     */
    virtual void storeLambda(const core::ConstraintParams* cParams, core::MultiVecDerivId res,
                             const sofa::linearalgebra::BaseVector* lambda) override {
        if (!cParams) return;

        for (unsigned i = 0; i < d_container.getValue().size(); i++)
            storeLambda(d_container.getValue()[i], cParams, res, lambda);
    }

private:
    /// A pair that is found again since the last detection (PairMatcher) keeps its identifier and its tangent, any
    /// other gets a new identifier
    void identifyPairs() {
        const std::vector<PersistentID> previous = std::move(m_pairIds);
        const std::vector<type::Vec3> previousTangents = std::move(m_pairTangents);
        m_matcher.update(d_input.getValue());
        m_pairIds.clear();
        m_pairTangents.clear();
        for (unsigned i = 0; i < m_matcher.count(); i++) {
            const int match = std::max(m_matcher.exactMatch(i), m_matcher.coarseMatch(i));
            const bool isNew = match == collisionalgorithm::PairMatcher::NoMatch;
            m_pairIds.push_back(isNew ? m_nextId++ : previous[match]);
            m_pairTangents.push_back(isNew ? type::Vec3() : previousTangents[match]);
        }
    }

    collisionalgorithm::PairMatcher m_matcher;
    std::vector<PersistentID> m_pairIds;     ///< of the pairs of d_input
    std::vector<type::Vec3> m_pairTangents;  ///< direction 1 of the last constraint of these pairs, null if none
    std::vector<PersistentID> m_contactIds;  ///< of the constraints of the container
    PersistentID m_nextId = 0;
};

}  // namespace sofa::constraintgeometry
