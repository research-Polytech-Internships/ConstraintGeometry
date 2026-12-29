#pragma once

#include <CollisionAlgorithm/CollisionPipeline.h>
#include <ConstraintGeometry/config.h>
#include <ConstraintGeometry/solver/BaseStepLimiter.h>
#include <sofa/core/BaseMapping.h>
#include <sofa/core/behavior/MultiVec.h>
#include <sofa/helper/OptionsGroup.h>
#include <sofa/simulation/DifferentialOperations.h>
#include <sofa/simulation/MechanicalOperations.h>
#include <sofa/simulation/VectorOperations.h>
#include <sofa/simulation/integrationscheme/ImplicitIntegrationScheme.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <string>
#include <utility>
#include <vector>

namespace sofa::constraintgeometry {

/*!
 * \brief The IncrementalPotentialIntegrationScheme class
 * One time step of implicit Euler solved to convergence as in IPC: Newton iterations on the incremental potential, with
 * inertia, a step filter that keeps the gaps of the barriers positive, and a line search.
 *
 * With D = x - x_n the displacement of the step, v = D / h, the iterations bring to zero
 *     r(x) = f(x) - M (v - v_n) / h - (rM M + rK K) v
 * f being the forces with no velocity (so that the barrier of a BaseStepLimiter is part of it), and solve
 *     [ M (1 + h rM) / h^2 + K (1 + rK / h) ] dx = r
 * rM and rK are the Rayleigh coefficients of this scheme, which apply to every mass and force field (a barrier too,
 * which is why rK is better left to the components), plus those of each component; the damping of a damping force field
 * enters through its matrix.  This is not the damping of EulerImplicitIntegrationScheme for the coefficients of the
 * components, which it only puts in the matrix.
 *
 * Each iteration
 *   - asks every BaseStepLimiter below the node how far dx may be followed without a gap falling under `keptGap` of its
 *     value (to first order for the pairs detected; BarrierContactForceField adds a continuous collision detection if
 *     its links `from` and `dest` are given: without it, a fast body can go through a thin wall);
 *   - tries this step, updates the detection of CollisionAlgorithm (`updateDetection`), and halves it as long as a gap
 *     is not positive, or the residual along dx has changed sign by more than `slopeFraction` (the minimum along dx has
 *     been passed by much: the test uses the gradient of the potential, not its value).
 * The step ends when the largest component of dx is below `tolerance`, or after `maxIterations`.
 *
 * A friction whose normal force is frozen during the iterations (`frictionLag` of BaseBarrierForceField) is the
 * gradient of an energy, which the line search needs.  With `frictionIterations` > 1 the normal force is then set again
 * from the positions reached and the step solved again, until it changes by less than `frictionTolerance` (the lagged
 * friction of IPC): at the fixed point the normal force is that of the end of the step.
 *
 * Positions written between two steps (a controller that drives a base) are, by default, only a new start: they are not
 * in the velocity of the step, so a damping proportional to the stiffness resists them as if the body had to stay, and
 * they are not filtered.  With `prescribedMotion`, the step starts from the positions at the end of the previous one
 * and the written motion is part of its displacement; it is applied whole if the gaps stay positive, else in parts,
 * each one as large as the filter allows and solved before the next (`maxIterations` bounds each of these solutions).
 * A part is about as long as the gap of the contacts it presses, so a wall that jumps by many times that costs as many
 * solutions; what is left of the motion at the end of the step is reported and lost.
 *
 * The stiffness of a barrier is adapted by the barrier itself (`targetGap` of BaseBarrierForceField).  A matrix that
 * misses terms (a mapping without its geometric stiffness) makes the convergence linear instead of quadratic.  With
 * this stiffness, a body in compression can make the matrix indefinite, and the Newton direction can climb instead of
 * going down: `tangentFallback` solves such an iteration again without the geometric stiffness of the mappings.  An
 * indefinite matrix whose direction still goes down is not detected.  The damping forces count in this stiffness, like
 * the elastic ones; the inertia of a mass on a mapped state is left out.
 */
class SOFA_CONSTRAINTGEOMETRY_API IncrementalPotentialIntegrationScheme
    : public simulation::integrationscheme::ImplicitIntegrationScheme {
public:
    SOFA_CLASS(IncrementalPotentialIntegrationScheme, simulation::integrationscheme::ImplicitIntegrationScheme);

    Data<unsigned> d_maxIterations;
    Data<unsigned> d_maxLineSearch;
    Data<double> d_tolerance;
    Data<double> d_slopeFraction;
    Data<double> d_keptGap;
    Data<bool> d_updateDetection;
    Data<unsigned> d_iterations;
    Data<bool> d_converged;
    Data<double> d_lastDisplacement;
    Data<double> d_smallestFilter;
    Data<unsigned> d_backtracks;
    Data<double> d_smallestGap;
    Data<unsigned> d_frictionIterations;
    Data<double> d_frictionTolerance;
    Data<bool> d_prescribedMotion;
    Data<unsigned> d_frictionIterationsDone;
    Data<double> d_frictionChange;
    Data<bool> d_tangentFallback;
    Data<unsigned> d_fallbacks;

    IncrementalPotentialIntegrationScheme()
        : d_maxIterations(initData(&d_maxIterations, 50u, "maxIterations", "Largest number of Newton iterations")),
          d_maxLineSearch(initData(&d_maxLineSearch, 30u, "maxLineSearch", "Largest number of halvings of a step")),
          d_tolerance(
              initData(&d_tolerance, 1.0e-6, "tolerance",
                       "The step ends when the largest component of the Newton displacement is below this value "
                       "(units of the degrees of freedom)")),
          d_slopeFraction(initData(&d_slopeFraction, 0.5, "slopeFraction",
                                   "Line search: a trial is kept if r(trial).dx >= -slopeFraction * r.dx")),
          d_keptGap(initData(&d_keptGap, 0.1, "keptGap", "A step leaves a gap above this fraction of its value")),
          d_updateDetection(initData(&d_updateDetection, true, "updateDetection",
                                     "Run the detection of CollisionAlgorithm again at every trial position")),
          d_iterations(initData(&d_iterations, 0u, "iterations", "OUTPUT: Newton iterations of the last step")),
          d_converged(initData(&d_converged, true, "converged", "OUTPUT: the last step reached the tolerance")),
          d_lastDisplacement(initData(&d_lastDisplacement, 0.0, "lastDisplacement",
                                      "OUTPUT: largest component of the last Newton displacement")),
          d_smallestFilter(initData(&d_smallestFilter, 1.0, "smallestFilter",
                                    "OUTPUT: smallest step length allowed by the filter during the last step")),
          d_backtracks(
              initData(&d_backtracks, 0u, "backtracks", "OUTPUT: halvings of the line search in the last step")),
          d_smallestGap(initData(&d_smallestGap, 0.0, "smallestGap",
                                 "OUTPUT: smallest gap over the positions accepted during the last step")),
          d_frictionIterations(initData(&d_frictionIterations, 1u, "frictionIterations",
                                        "Largest number of solutions of the step with the frozen forces of the lagged "
                                        "friction set again in between (1: the forces of the start of the step)")),
          d_frictionTolerance(initData(&d_frictionTolerance, 1.0e-2, "frictionTolerance",
                                       "The frozen forces are not set again once they change by less than this, "
                                       "relative to the largest one")),
          d_prescribedMotion(initData(&d_prescribedMotion, false, "prescribedMotion",
                                      "Positions written between two steps are a motion of the step: part of its "
                                      "velocity, and filtered like it")),
          d_frictionIterationsDone(
              initData(&d_frictionIterationsDone, 1u, "frictionIterationsDone", "OUTPUT: solutions of the last step")),
          d_frictionChange(initData(&d_frictionChange, 0.0, "frictionChange",
                                    "OUTPUT: relative change of the frozen forces after the last solution (0 if "
                                    "frictionIterations is 1)")),
          d_tangentFallback(initData(&d_tangentFallback, true, "tangentFallback",
                                     "If the Newton direction climbs, solve the iteration again without the geometric "
                                     "stiffness of the mappings that have one (their Data `geometricStiffness`)")),
          d_fallbacks(initData(&d_fallbacks, 0u, "fallbacks",
                               "OUTPUT: iterations of the last step solved again by `tangentFallback`")) {
    }

    void reset() override {
        m_stepEnd.clear();
    }

    void integrate(const core::ExecParams* params, SReal dt, core::MultiVecCoordId xResult,
                   core::MultiVecDerivId vResult) override {
        setupIntegrationStep(params, dt, xResult, vResult);

        const double tolerance = d_tolerance.getValue();
        const double slopeFraction = d_slopeFraction.getValue();

        core::behavior::MultiVecCoord x(m_vop.get(), m_xResult);
        core::behavior::MultiVecDeriv dx(m_vop.get(), m_systemUnknown);

        // the positions may have been written since the last step (prescribed motion)
        m_motions.clear();
        if (d_prescribedMotion.getValue()) rewindPrescribedMotion();
        simulation::common::DifferentialOperations::pushforwardCoord(m_mappingGraph, m_mop->mparams, m_xResult);
        refreshPairs();
        computeRHS(true);
        double gap = smallestGap();
        if (!(gap > 0.0) && !m_crossedWarned) {
            msg_warning() << "A gap is not positive at the beginning of a step (" << gap
                          << "): such a pair is not filtered.  Reported once.";
            m_crossedWarned = true;
        }
        if (!m_motions.empty()) applyPrescribedMotion(gap);
        double stepGap = gap;

        bool converged = false;
        unsigned iterations = 0, backtracks = 0, solutions = 1, fallbacks = 0;
        double smallestFilter = 1.0, displacement = 0.0, frictionChange = 0.0;

        unsigned parts = 0;
        for (;;) {
            for (unsigned newton = 0; !converged && newton < d_maxIterations.getValue(); ++newton) {
                // the next part of a written motion, once the previous one is solved
                if (!m_motions.empty() && iterations > 0 && displacement <= tolerance) {
                    if (applyPrescribedMotion(gap) && ++parts < 1000) newton = 0;
                    stepGap = std::min(stepGap, gap);
                }
                computeLHS(iterations == 0);
                solveLinearEquation();
                ++iterations;
                double slope = dot(m_r0, m_systemUnknown);
                if ((slope < 0.0 || std::isnan(slope)) && d_tangentFallback.getValue() &&
                    solveWithoutGeometricStiffness()) {
                    ++fallbacks;
                    slope = dot(m_r0, m_systemUnknown);
                }

                displacement = infinityNorm(m_systemUnknown);
                converged = displacement <= tolerance && m_motions.empty();

                double alpha = 1.0;
                for (const BaseStepLimiter* limiter : m_limiters)
                    alpha = std::min(
                        alpha, limiter->largestStep(core::ConstMultiVecDerivId(m_systemUnknown), d_keptGap.getValue()));
                smallestFilter = std::min(smallestFilter, alpha);

                saveStart();

                bool feasible = false;
                for (unsigned trial = 0;; ++trial) {
                    updateStatesFromLinearSolution(alpha, false);
                    evaluateTrial();
                    const double trialGap = smallestGap();
                    feasible = !(gap > 0.0) || trialGap > 0.0;
                    const bool descends = converged || dot(m_r0, m_systemUnknown) >= -slopeFraction * slope;
                    if ((feasible && descends) || trial >= d_maxLineSearch.getValue()) break;
                    restoreStart();
                    alpha *= 0.5;
                    ++backtracks;
                }
                if (!feasible) {
                    restoreStart();
                    evaluateTrial();
                    converged = false;
                    msg_warning() << "No step along the Newton direction keeps the gaps positive: step abandoned";
                    break;
                }
                gap = smallestGap();
                stepGap = std::min(stepGap, gap);
            }

            if (!converged || d_frictionIterations.getValue() <= 1) break;
            frictionChange = 0.0;
            for (BaseStepLimiter* limiter : m_limiters)
                frictionChange = std::max(frictionChange, limiter->updateLaggedForces());
            if (frictionChange <= d_frictionTolerance.getValue() || solutions >= d_frictionIterations.getValue()) break;
            ++solutions;
            converged = false;
            computeRHS(false);
        }

        for (BaseStepLimiter* limiter : m_limiters) limiter->endStep(converged);

        // v = D / h, on every state
        setVelocityFromDisplacement();

        d_iterations.setValue(iterations);
        d_converged.setValue(converged);
        d_lastDisplacement.setValue(displacement);
        d_smallestFilter.setValue(smallestFilter);
        d_backtracks.setValue(backtracks);
        d_fallbacks.setValue(fallbacks);
        d_smallestGap.setValue(stepGap);
        d_frictionIterationsDone.setValue(solutions);
        d_frictionChange.setValue(frictionChange);
        if (!m_motions.empty())
            msg_warning() << "A part of the motion written before the step could not be applied ("
                          << m_motions.front().left << " of it)";
        if (d_prescribedMotion.getValue()) recordStepEnd();
        msg_info() << (converged ? "converged" : "NOT converged") << " after " << iterations
                   << " iterations, displacement " << displacement << ", smallest filter " << smallestFilter
                   << ", smallest gap " << stepGap;
    }

    void computeRHS(bool /*firstIteration*/ = false) override {
        setVelocityFromDisplacement();

        core::behavior::MultiVecDeriv f(m_vop.get(), core::vec_id::write_access::force);
        f.clear();
        m_mop->mparams.setX(m_xResult);
        m_mop->mparams.setV(m_noVelocity);
        m_mop->mparams.setImplicit(true);
        m_mop->computeForce(m_mappingGraph, f, true, true, nullptr);
        m_vop->v_eq(m_r0, core::vec_id::write_access::force);

        // - (rM M + rK K) v, with the coefficients of the components and the damping force fields (B)
        m_mop->mparams.setV(m_vResult);
        m_mop->addMBKv(m_mappingGraph, m_r0, core::MatricesFactors::M(-d_rayleighMass.getValue()),
                       core::MatricesFactors::B(1.0), core::MatricesFactors::K(d_rayleighStiffness.getValue()));
        // on a mapped state, m_r0 is now the damping force alone (Rayleigh mass and stiffness, damping force fields)
        for (core::behavior::BaseMechanicalState* state : m_mappedStates)
            state->vOp(&m_mop->mparams, core::VecId(m_dampingForce.getId(state)), core::ConstVecId(m_r0.getId(state)));

        // - M (v - v_n) / h
        m_vop->v_op(m_acceleration, m_vResult, m_velocityStart, -1.0);
        m_vop->v_teq(m_acceleration, 1.0 / m_dt);
        simulation::common::DifferentialOperations::pushforwardTangent(m_mappingGraph, m_mop->mparams, m_acceleration);
        m_mop->mparams.setV(m_acceleration);
        m_mop->addMBKv(m_mappingGraph, m_r0, core::MatricesFactors::M(-1.0), core::MatricesFactors::B(0.0),
                       core::MatricesFactors::K(0.0));
        m_mop->mparams.setV(m_vResult);

        m_mop->projectResponse(m_mappingGraph, m_r0);
    }

    void computeLHS(bool /*firstIteration*/ = false) override {
        const double h = m_dt;
        // The geometric stiffness of a mapping is that of the forces of its output: those of the damping go through the
        // same mapping, so they count too.  solveLinearEquation takes them out again.
        addDampingToMappedForces(1.0);
        m_mop->mparams.setX(m_xResult);
        m_mop->mparams.setV(m_vResult);
        m_mop->setSystemMBKMatrix(
            core::MatricesFactors::M((1.0 / h + d_rayleighMass.getValue()) / h), core::MatricesFactors::B(-1.0 / h),
            core::MatricesFactors::K(-(1.0 + d_rayleighStiffness.getValue() / h)), l_linearSolver.get());
    }

    void solveLinearEquation() override {
        l_linearSolver->getLinearSystem()->setSystemSolution(m_systemUnknown);
        l_linearSolver->getLinearSystem()->setRHS(m_r0);
        l_linearSolver->solveSystem();
        l_linearSolver->getLinearSystem()->dispatchSystemSolution(m_systemUnknown);
        addDampingToMappedForces(-1.0);
        simulation::common::DifferentialOperations::pushforwardTangent(m_mappingGraph, m_mop->mparams, m_systemUnknown);
    }

    void updateStatesFromLinearSolution(SReal alpha, bool /*firstIteration*/ = false) override {
        core::behavior::MultiVecCoord(m_vop.get(), m_xResult).peq(m_systemUnknown, alpha);
        core::behavior::MultiVecDeriv(m_vop.get(), m_displacement).peq(m_systemUnknown, alpha);
    }

    SReal evaluateResidual() override {
        return dot(m_r0, m_r0);
    }

    SReal getVelocityIntegrationFactor() const override {
        return 1.0 / m_dt;
    }

    SReal getPositionIntegrationFactor() const override {
        return 1.0;
    }

protected:
    sofa::Size getIntegrationSchemeTimeOrder() const override {
        return 1;
    }

    void doSetupIntegrationStep(const core::ExecParams* /*params*/, SReal /*dt*/, core::MultiVecCoordId /*xResult*/,
                                core::MultiVecDerivId vResult) override {
        using simulation::common::VectorOperations;
        VectorOperations::realloc(*m_vop, m_systemUnknown, "ipcDx", this, true);
        VectorOperations::realloc(*m_vop, m_r0, "ipcResidual", this, true);
        VectorOperations::realloc(*m_vop, m_acceleration, "ipcAcceleration", this, true);
        VectorOperations::realloc(*m_vop, m_displacement, "ipcDisplacement", this, true);
        VectorOperations::realloc(*m_vop, m_displacementStart, "ipcDisplacementStart", this, true);
        VectorOperations::realloc(*m_vop, m_velocityStart, "ipcVelocityStart", this, true);
        VectorOperations::realloc(*m_vop, m_noVelocity, "ipcNoVelocity", this, true);
        VectorOperations::realloc(*m_vop, m_motion, "ipcMotion", this, true);
        VectorOperations::realloc(*m_vop, m_dampingForce, "ipcDampingForce", this, true);
        VectorOperations::realloc(*m_vop, m_xStart, "ipcPositionStart", this, false, false);

        core::behavior::MultiVecDeriv(m_vop.get(), m_velocityStart).eq(vResult);
        core::behavior::MultiVecDeriv(m_vop.get(), m_displacement).clear();
        core::behavior::MultiVecDeriv(m_vop.get(), m_noVelocity).clear();
        simulation::common::DifferentialOperations::pushforwardTangent(m_mappingGraph, m_mop->mparams, m_noVelocity);

        type::vector<core::objectmodel::BaseObject*> objects;
        this->getContext()->get<core::objectmodel::BaseObject>(&objects, core::objectmodel::BaseContext::SearchDown);
        m_limiters.clear();
        m_states.clear();
        m_mappedStates.clear();
        m_geometricStiffness.clear();
        for (core::objectmodel::BaseObject* object : objects) {
            if (auto* limiter = dynamic_cast<BaseStepLimiter*>(object)) m_limiters.push_back(limiter);
            if (auto* state = dynamic_cast<core::behavior::BaseMechanicalState*>(object)) m_states.push_back(state);
            if (auto* mapping = dynamic_cast<core::BaseMapping*>(object)) {
                auto* data = mapping->findData("geometricStiffness");
                if (!data || !mapping->isMechanical()) continue;
                m_geometricStiffness.push_back(data);
                for (core::behavior::BaseMechanicalState* state : mapping->getMechTo())
                    if (state) m_mappedStates.push_back(state);
            }
        }
    }

    /// What is left to apply of the motion written in one state between two steps
    struct Motion {
        core::behavior::BaseMechanicalState* state = nullptr;
        std::vector<SReal> motion;  ///< one Deriv per degree of freedom, over the whole written motion
        double left = 1.0;          ///< fraction not applied yet
    };

    std::vector<SReal> positions(core::behavior::BaseMechanicalState* state) const {
        std::vector<SReal> x(state->getSize() * state->getCoordDimension());
        const core::VecCoordId id(m_xResult.getId(state).getIndex());
        if (!x.empty()) state->copyToBuffer(x.data(), id, static_cast<unsigned>(x.size()));
        return x;
    }

    void setPositions(core::behavior::BaseMechanicalState* state, const std::vector<SReal>& x) {
        const core::VecCoordId id(m_xResult.getId(state).getIndex());
        if (!x.empty()) state->copyFromBuffer(id, x.data(), static_cast<unsigned>(x.size()));
    }

    void recordStepEnd() {
        for (core::behavior::BaseMechanicalState* state : m_states) m_stepEnd[state] = positions(state);
    }

    /// Finds the positions written since the end of the last step, and goes back to those
    void rewindPrescribedMotion() {
        for (core::behavior::BaseMechanicalState* state : m_states) {
            const auto previous = m_stepEnd.find(state);
            const std::vector<SReal> x = positions(state);
            if (previous == m_stepEnd.end() || previous->second.size() != x.size()) continue;
            const std::vector<SReal>& x0 = previous->second;
            const std::size_t size = state->getSize();
            const std::size_t nc = state->getCoordDimension(), nd = state->getDerivDimension();

            Motion motion;
            motion.state = state;
            motion.motion.assign(size * nd, 0.0);
            if (nc == nd) {
                for (std::size_t i = 0; i < x.size(); i++) motion.motion[i] = x[i] - x0[i];
            } else if (nc == 7 && nd == 6) {  // a frame: translation, then the rotation vector from x0 to x
                for (std::size_t k = 0; k < size; k++) {
                    const SReal* a = &x[7 * k];
                    const SReal* b = &x0[7 * k];
                    SReal* d = &motion.motion[6 * k];
                    for (unsigned c = 0; c < 3; c++) d[c] = a[c] - b[c];
                    if (std::equal(a + 3, a + 7, b + 3)) continue;
                    // q = a_q * conjugate(b_q), as (x, y, z, w)
                    const type::Vec3 u(a[3], a[4], a[5]), v(-b[3], -b[4], -b[5]);
                    double w = a[6] * b[6] - type::dot(u, v);
                    type::Vec3 q = v * a[6] + u * b[6] + cross(u, v);
                    if (w < 0.0) {
                        w = -w;
                        q = -q;
                    }
                    const double s = q.norm();
                    if (s > 0.0) {
                        const type::Vec3 r = q * (2.0 * std::atan2(s, w) / s);
                        for (unsigned c = 0; c < 3; c++) d[3 + c] = r[c];
                    }
                }
            } else {
                continue;  // unknown kind of coordinates: left as written
            }
            const bool still =
                std::all_of(motion.motion.begin(), motion.motion.end(), [](SReal v) { return std::abs(v) <= 1.0e-12; });
            if (still) continue;
            setPositions(state, x0);
            m_motions.push_back(std::move(motion));
        }
    }

    /// Moves the positions by the fraction `beta` of what is left of the written motion
    void moveAlongMotion(double beta) {
        for (const Motion& motion : m_motions) {
            const double part = beta * motion.left;
            std::vector<SReal> x = positions(motion.state);
            std::vector<SReal> d(motion.motion);
            for (SReal& v : d) v *= part;
            const std::size_t nc = motion.state->getCoordDimension(), nd = motion.state->getDerivDimension();
            if (nc == nd) {
                for (std::size_t i = 0; i < x.size(); i++) x[i] += d[i];
            } else {
                for (std::size_t k = 0; k < motion.state->getSize(); k++) {
                    SReal* a = &x[7 * k];
                    for (unsigned c = 0; c < 3; c++) a[c] += d[6 * k + c];
                    const type::Vec3 r(d[6 * k + 3], d[6 * k + 4], d[6 * k + 5]);
                    const double angle = r.norm();
                    if (!(angle > 0.0)) continue;
                    // exp(r) * q
                    const type::Vec3 u = r * (std::sin(0.5 * angle) / angle), v(a[3], a[4], a[5]);
                    const double uw = std::cos(0.5 * angle), vw = a[6];
                    const type::Vec3 q = v * uw + u * vw + cross(u, v);
                    for (unsigned c = 0; c < 3; c++) a[3 + c] = q[c];
                    a[6] = uw * vw - type::dot(u, v);
                }
            }
            setPositions(motion.state, x);
            const core::VecDerivId id(m_displacement.getId(motion.state).getIndex());
            if (!d.empty()) motion.state->addFromBuffer(id, d.data(), static_cast<unsigned>(d.size()));
        }
    }

    /// Applies the largest part of the written motion that the filter and the gaps allow; false: nothing
    bool applyPrescribedMotion(double& gap) {
        saveStart();
        double beta = motionFilter();
        for (unsigned trial = 0; trial <= d_maxLineSearch.getValue(); ++trial, beta *= 0.5) {
            moveAlongMotion(beta);
            evaluateTrial();
            if (!(gap > 0.0) || smallestGap() > 0.0) {
                gap = smallestGap();
                if (beta >= 1.0)
                    m_motions.clear();
                else
                    for (Motion& motion : m_motions) motion.left *= 1.0 - beta;
                return beta > 1.0e-3;
            }
            restoreStart();
        }
        evaluateTrial();
        return false;
    }

    /// Fraction of what is left of the written motion that the limiters allow
    double motionFilter() {
        core::behavior::MultiVecDeriv(m_vop.get(), m_motion).clear();
        for (const Motion& motion : m_motions) {
            std::vector<SReal> d(motion.motion);
            for (SReal& v : d) v *= motion.left;
            const core::VecDerivId id(m_motion.getId(motion.state).getIndex());
            if (!d.empty()) motion.state->copyFromBuffer(id, d.data(), static_cast<unsigned>(d.size()));
        }
        simulation::common::DifferentialOperations::pushforwardTangent(m_mappingGraph, m_mop->mparams, m_motion);
        double alpha = 1.0;
        for (const BaseStepLimiter* limiter : m_limiters)
            alpha = std::min(alpha, limiter->largestStep(core::ConstMultiVecDerivId(m_motion), d_keptGap.getValue()));
        return alpha > 0.0 ? alpha : 1.0;  // nothing allowed to first order: the check of the gaps decides
    }

    /// Adds the damping forces, times `factor`, to the forces of the states that a mapping with a geometric stiffness
    /// moves
    void addDampingToMappedForces(SReal factor) {
        factor /= 1.0 + d_rayleighStiffness.getValue() / m_dt;  // the factor of the matrix is not theirs
        for (core::behavior::BaseMechanicalState* state : m_mappedStates)
            state->vOp(&m_mop->mparams, core::VecId(core::vec_id::write_access::force),
                       core::ConstVecId(core::vec_id::read_access::force),
                       core::ConstVecId(m_dampingForce.getId(state)), factor);
    }

    /// Solves the iteration again with a matrix that leaves out the geometric stiffness of the mappings.  Under
    /// compression this stiffness is negative and can make the matrix indefinite: its solution then climbs.  The
    /// residual does not change.  False: no mapping adds such a stiffness, nothing is done.
    bool solveWithoutGeometricStiffness() {
        std::vector<std::pair<core::objectmodel::BaseData*, std::string>> changed;
        for (core::objectmodel::BaseData* data : m_geometricStiffness) {
            const std::string value = data->getValueString();
            // a flag, or the choice between None, Exact and Stabilized of the mappings of SOFA
            const bool flag = dynamic_cast<Data<bool>*>(data), choice = dynamic_cast<Data<helper::OptionsGroup>*>(data);
            const std::string off = flag ? "0" : "None";
            if ((flag || choice) && value != off && data->read(off)) changed.emplace_back(data, value);
        }
        if (changed.empty()) return false;
        computeLHS();
        solveLinearEquation();
        for (const auto& [data, value] : changed) data->read(value);
        return true;
    }

    void saveStart() {
        core::behavior::MultiVecCoord(m_vop.get(), m_xStart).eq(m_xResult);
        core::behavior::MultiVecDeriv(m_vop.get(), m_displacementStart).eq(m_displacement);
    }

    void refreshPairs() {
        if (!d_updateDetection.getValue()) return;
        core::objectmodel::BaseContext* root = this->getContext()->getRootContext();
        collisionalgorithm::CollisionLoop::UpdateComponentVisitor components;
        components.execute(root);
        collisionalgorithm::CollisionLoop::UpdateAlgorithmVisitor algorithms;
        algorithms.execute(root);
    }

    void evaluateTrial() {
        simulation::common::DifferentialOperations::pushforwardCoord(m_mappingGraph, m_mop->mparams, m_xResult);
        refreshPairs();
        computeRHS(false);
    }

    void restoreStart() {
        core::behavior::MultiVecCoord(m_vop.get(), m_xResult).eq(m_xStart);
        core::behavior::MultiVecDeriv(m_vop.get(), m_displacement).eq(m_displacementStart);
    }

    void setVelocityFromDisplacement() {
        core::behavior::MultiVecDeriv v(m_vop.get(), m_vResult);
        v.eq(m_displacement);
        v.teq(1.0 / m_dt);
        simulation::common::DifferentialOperations::pushforwardTangent(m_mappingGraph, m_mop->mparams, m_vResult);
    }

    double smallestGap() const {
        double gap = std::numeric_limits<double>::max();
        for (const BaseStepLimiter* limiter : m_limiters) gap = std::min(gap, limiter->smallestGap());
        return gap;
    }

    double dot(core::MultiVecDerivId a, core::MultiVecDerivId b) {
        m_vop->v_dot(a, b);
        return m_vop->finish();
    }

    double infinityNorm(core::MultiVecDerivId a) {
        m_vop->v_norm(a, 0);
        return m_vop->finish();
    }

    core::MultiVecDerivId m_displacement, m_displacementStart, m_velocityStart, m_noVelocity, m_motion, m_dampingForce;
    core::MultiVecCoordId m_xStart;
    std::vector<BaseStepLimiter*> m_limiters;
    std::vector<core::behavior::BaseMechanicalState*> m_states;
    std::map<core::behavior::BaseMechanicalState*, std::vector<SReal>> m_stepEnd;
    std::vector<Motion> m_motions;
    std::vector<core::behavior::BaseMechanicalState*> m_mappedStates;  ///< outputs of these mappings
    std::vector<core::objectmodel::BaseData*> m_geometricStiffness;  ///< the Data `geometricStiffness` of the mappings
    bool m_crossedWarned = false;
};

}  // namespace sofa::constraintgeometry
