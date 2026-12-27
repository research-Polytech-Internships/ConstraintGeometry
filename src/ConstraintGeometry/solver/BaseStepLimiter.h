#pragma once

#include <sofa/core/MultiVecId.h>

namespace sofa::constraintgeometry {

/*!
 * \brief The BaseStepLimiter class
 * What IncrementalPotentialIntegrationScheme asks of a component that keeps gaps positive with a barrier: how far a
 * displacement may be followed, and where the gaps stand.  The component is found by the scheme among the objects of
 * its node and below.
 */
class BaseStepLimiter {
public:
    virtual ~BaseStepLimiter() = default;

    /// Smallest gap at the last force computation (largest double: no pair; negative: a pair has crossed)
    virtual double smallestGap() const = 0;

    /// Largest alpha in [0, 1] such that the displacement alpha * dx, from the positions of the last force
    /// computation, leaves every positive gap above `keptFraction` of its present value.  It may be an estimate to
    /// first order in dx: the scheme checks smallestGap() again at the positions it reaches.  dx must be known on the
    /// states of the pairs.
    virtual double largestStep(core::ConstMultiVecDerivId dxId, double keptFraction) const = 0;

    /// For a force that uses a value frozen during the Newton iterations (the normal force of a lagged friction): sets
    /// it from the positions of the last force computation and returns the largest change, relative to the largest
    /// value (0: nothing is frozen).
    virtual double updateLaggedForces() {
        return 0.0;
    }

    /// The step is over; `converged`: its positions are those of its solution
    virtual void endStep(bool /*converged*/) {
    }
};

}  // namespace sofa::constraintgeometry
