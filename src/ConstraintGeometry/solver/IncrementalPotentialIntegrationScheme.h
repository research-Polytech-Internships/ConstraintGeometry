#pragma once

#include <CollisionAlgorithm/CollisionPipeline.h>
#include <ConstraintGeometry/config.h>
#include <ConstraintGeometry/solver/BaseStepLimiter.h>
#include <sofa/core/behavior/MultiVec.h>
#include <sofa/simulation/DifferentialOperations.h>
#include <sofa/simulation/MechanicalOperations.h>
#include <sofa/simulation/VectorOperations.h>
#include <sofa/simulation/integrationscheme/ImplicitIntegrationScheme.h>

#include <algorithm>
#include <limits>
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
 *     value (an estimate to first order, not a continuous collision detection);
 *   - tries this step, updates the detection of CollisionAlgorithm (`updateDetection`), and halves it as long as a gap
 *     is not positive, or the residual along dx has changed sign by more than `slopeFraction` (the minimum along dx has
 *     been passed by much: the test uses the gradient of the potential, not its value).
 * The step ends when the largest component of dx is below `tolerance`, or after `maxIterations`.
 *
 * Not in IPC's list: friction, and the adaptation of the stiffness of the barrier.  A matrix that misses terms (the
 * Cosserat mapping has no geometric stiffness) makes the convergence linear instead of quadratic.  Prescribed motions
 * (written in the positions before the step) are not filtered.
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
                                 "OUTPUT: smallest gap over the positions accepted during the last step")) {
    }

    void integrate(const core::ExecParams* params, SReal dt, core::MultiVecCoordId xResult,
                   core::MultiVecDerivId vResult) override {
        setupIntegrationStep(params, dt, xResult, vResult);

        const double tolerance = d_tolerance.getValue();
        const double slopeFraction = d_slopeFraction.getValue();

        core::behavior::MultiVecCoord x(m_vop.get(), m_xResult);
        core::behavior::MultiVecDeriv dx(m_vop.get(), m_systemUnknown);

        // the positions may have been written since the last step (prescribed motion)
        simulation::common::DifferentialOperations::pushforwardCoord(m_mappingGraph, m_mop->mparams, m_xResult);
        refreshPairs();
        computeRHS(true);
        double gap = smallestGap();
        double stepGap = gap;
        if (!(gap > 0.0) && !m_crossedWarned) {
            msg_warning() << "A gap is not positive at the beginning of a step (" << gap
                          << "): such a pair is not filtered.  Reported once.";
            m_crossedWarned = true;
        }

        bool converged = false;
        unsigned iterations = 0, backtracks = 0;
        double smallestFilter = 1.0, displacement = 0.0;

        while (!converged && iterations < d_maxIterations.getValue()) {
            computeLHS(iterations == 0);
            solveLinearEquation();
            ++iterations;

            displacement = infinityNorm(m_systemUnknown);
            converged = displacement <= tolerance;
            const double slope = dot(m_r0, m_systemUnknown);

            double alpha = 1.0;
            for (const BaseStepLimiter* limiter : m_limiters)
                alpha = std::min(
                    alpha, limiter->largestStep(core::ConstMultiVecDerivId(m_systemUnknown), d_keptGap.getValue()));
            smallestFilter = std::min(smallestFilter, alpha);

            core::behavior::MultiVecCoord(m_vop.get(), m_xStart).eq(m_xResult);
            core::behavior::MultiVecDeriv(m_vop.get(), m_displacementStart).eq(m_displacement);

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

        // v = D / h, on every state
        setVelocityFromDisplacement();

        d_iterations.setValue(iterations);
        d_converged.setValue(converged);
        d_lastDisplacement.setValue(displacement);
        d_smallestFilter.setValue(smallestFilter);
        d_backtracks.setValue(backtracks);
        d_smallestGap.setValue(stepGap);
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
        VectorOperations::realloc(*m_vop, m_xStart, "ipcPositionStart", this, false, false);

        core::behavior::MultiVecDeriv(m_vop.get(), m_velocityStart).eq(vResult);
        core::behavior::MultiVecDeriv(m_vop.get(), m_displacement).clear();
        core::behavior::MultiVecDeriv(m_vop.get(), m_noVelocity).clear();
        simulation::common::DifferentialOperations::pushforwardTangent(m_mappingGraph, m_mop->mparams, m_noVelocity);

        type::vector<core::objectmodel::BaseObject*> objects;
        this->getContext()->get<core::objectmodel::BaseObject>(&objects, core::objectmodel::BaseContext::SearchDown);
        m_limiters.clear();
        for (core::objectmodel::BaseObject* object : objects)
            if (const auto* limiter = dynamic_cast<const BaseStepLimiter*>(object)) m_limiters.push_back(limiter);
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

    core::MultiVecDerivId m_displacement, m_displacementStart, m_velocityStart, m_noVelocity;
    core::MultiVecCoordId m_xStart;
    std::vector<const BaseStepLimiter*> m_limiters;
    bool m_crossedWarned = false;
};

}  // namespace sofa::constraintgeometry
