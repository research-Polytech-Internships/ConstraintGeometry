#include <ConstraintGeometry/constraint/BilateralResolution.h>
#include <ConstraintGeometry/constraint/ClearanceResolution.h>
#include <ConstraintGeometry/constraint/InsertionResolution.h>
#include <ConstraintGeometry/constraint/UnilateralResolution.h>
#include <ConstraintGeometry/forcefield/BarrierFunction.h>
#include <gtest/gtest.h>

#include <cmath>

using namespace sofa::constraintgeometry;

namespace {

void expectFinite(const double* values, unsigned count) {
    for (unsigned i = 0; i < count; i++) {
        EXPECT_TRUE(std::isfinite(values[i])) << "value " << i << " is not finite";
    }
}

}  // namespace

TEST(ResolutionTest, BilateralResolutionIgnoresZeroDiagonal) {
    BilateralConstraintResolution1 resolution;

    double matrix[1][1] = {{0.0}};
    double* rows[1] = {matrix[0]};
    double delta[1] = {1.0};
    double force[1] = {0.0};

    resolution.resolution(0, rows, delta, force, nullptr);

    expectFinite(force, 1);
    EXPECT_DOUBLE_EQ(force[0], 0.0);
}

TEST(ResolutionTest, BilateralSystemFallsBackOnSingularMatrix) {
    BilateralConstraintResolution2 resolution;

    double matrix[2][2] = {{1.0, 1.0}, {1.0, 1.0}};
    double* rows[2] = {matrix[0], matrix[1]};
    double delta[2] = {1.0, 2.0};
    double force[2] = {0.0, 0.0};

    resolution.init(0, rows, force);
    resolution.resolution(0, rows, delta, force, nullptr);

    expectFinite(force, 2);
}

TEST(ResolutionTest, UnilateralResolutionIgnoresZeroDiagonal) {
    UnilateralConstraintResolution resolution;

    double matrix[1][1] = {{0.0}};
    double* rows[1] = {matrix[0]};
    double delta[1] = {1.0};
    double force[1] = {0.0};

    resolution.resolution(0, rows, delta, force, nullptr);

    expectFinite(force, 1);
    EXPECT_DOUBLE_EQ(force[0], 0.0);
}

TEST(ResolutionTest, UnilateralFrictionResolutionIgnoresZeroDiagonal) {
    UnilateralFrictionResolution resolution(0.5);

    double matrix[3][3] = {{0.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}};
    double* rows[3] = {matrix[0], matrix[1], matrix[2]};
    double delta[3] = {1.0, 2.0, 3.0};
    double force[3] = {0.0, 0.0, 0.0};

    resolution.resolution(0, rows, delta, force, nullptr);

    expectFinite(force, 3);
}

TEST(ResolutionTest, UnilateralFrictionClampsTangentialForcesSymmetrically) {
    UnilateralFrictionResolution resolution(0.5);

    double matrix[3][3] = {{2.0, 0.0, 0.0}, {0.0, 2.0, 0.0}, {0.0, 0.0, 2.0}};
    double* rows[3] = {matrix[0], matrix[1], matrix[2]};
    double delta[3] = {-2.0, -100.0, 100.0};
    double force[3] = {0.0, 0.0, 0.0};

    resolution.resolution(0, rows, delta, force, nullptr);

    expectFinite(force, 3);
    EXPECT_DOUBLE_EQ(force[0], 1.0);
    EXPECT_DOUBLE_EQ(force[1], 0.5);
    EXPECT_DOUBLE_EQ(force[2], -0.5);
}

TEST(ResolutionTest, UnilateralFrictionConeBoundsTheNormOfTheTangentialForce) {
    // same data as the pyramid test: the pyramid keeps (0.5, -0.5), norm 0.707 > mu * fn = 0.5; the cone scales it to
    // 0.5
    UnilateralFrictionResolution resolution(0.5, std::numeric_limits<double>::max(), std::numeric_limits<double>::max(),
                                            std::numeric_limits<double>::max(), true);

    double matrix[3][3] = {{2.0, 0.0, 0.0}, {0.0, 2.0, 0.0}, {0.0, 0.0, 2.0}};
    double* rows[3] = {matrix[0], matrix[1], matrix[2]};
    double delta[3] = {-2.0, -100.0, 100.0};
    double force[3] = {0.0, 0.0, 0.0};

    resolution.resolution(0, rows, delta, force, nullptr);

    expectFinite(force, 3);
    EXPECT_DOUBLE_EQ(force[0], 1.0);
    EXPECT_NEAR(std::hypot(force[1], force[2]), 0.5, 1e-12);
    EXPECT_NEAR(force[1], 0.5 / std::sqrt(2.0), 1e-12);
    EXPECT_NEAR(force[2], -0.5 / std::sqrt(2.0), 1e-12);
}

TEST(ResolutionTest, UnilateralFrictionConeLeavesStickingForcesUntouched) {
    UnilateralFrictionResolution cone(0.5, std::numeric_limits<double>::max(), std::numeric_limits<double>::max(),
                                      std::numeric_limits<double>::max(), true);
    UnilateralFrictionResolution pyramid(0.5);

    for (UnilateralFrictionResolution* resolution : {&cone, &pyramid}) {
        double matrix[3][3] = {{2.0, 0.0, 0.0}, {0.0, 2.0, 0.0}, {0.0, 0.0, 2.0}};
        double* rows[3] = {matrix[0], matrix[1], matrix[2]};
        double delta[3] = {-2.0, -0.4, 0.2};  // tangential force (0.2, -0.1): norm 0.22 < 0.5
        double force[3] = {0.0, 0.0, 0.0};
        resolution->resolution(0, rows, delta, force, nullptr);
        EXPECT_DOUBLE_EQ(force[0], 1.0);
        EXPECT_NEAR(force[1], 0.2, 1e-12);
        EXPECT_NEAR(force[2], -0.1, 1e-12);
    }
}

TEST(ResolutionTest, InsertionResolutionHandlesSingularMatrix) {
    InsertionConstraintResolution resolution(0.5);

    double matrix[3][3] = {{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 0.0}};
    double* rows[3] = {matrix[0], matrix[1], matrix[2]};
    double delta[3] = {1.0, 2.0, 3.0};
    double force[3] = {0.0, 0.0, 0.0};

    resolution.init(0, rows, force);
    resolution.resolution(0, rows, delta, force, nullptr);

    expectFinite(force, 3);
}

namespace {

/// One call of the resolution on the offset `free` + W force; returns the offset after it
void solveClearance(double radius, double (&w)[2][2], const double (&free)[2], double (&force)[2],
                    double (&offset)[2]) {
    ClearanceResolution resolution(radius);
    double* rows[2] = {w[0], w[1]};
    double delta[2];
    for (unsigned i = 0; i < 2; i++) delta[i] = free[i] + w[i][0] * force[0] + w[i][1] * force[1];
    resolution.resolution(0, rows, delta, force, nullptr);
    for (unsigned i = 0; i < 2; i++) offset[i] = free[i] + w[i][0] * force[0] + w[i][1] * force[1];
}

}  // namespace

TEST(ResolutionTest, ClearanceReleasesAPointInsideTheDisk) {
    double w[2][2] = {{2.0, 0.5}, {0.5, 1.0}};
    const double free[2] = {0.03, -0.04};
    double force[2] = {1.0, 2.0};  // left over from a previous sweep
    double offset[2];
    solveClearance(0.1, w, free, force, offset);
    EXPECT_DOUBLE_EQ(force[0], 0.0);
    EXPECT_DOUBLE_EQ(force[1], 0.0);
}

TEST(ResolutionTest, ClearancePutsAnOutsidePointOnTheCircleWithAForceTowardsTheAxis) {
    // strongly anisotropic and coupled compliance, far outside the disk, and a disk much smaller than the correction
    for (const double radius : {1e-4, 0.1, 2.0}) {
        double w[2][2] = {{5.0, 1.9}, {1.9, 0.8}};
        const double free[2] = {-3.0, 4.0};
        double force[2] = {0.0, 0.0};
        double offset[2];
        solveClearance(radius, w, free, force, offset);
        const double norm = std::hypot(offset[0], offset[1]);
        const double pull = std::hypot(force[0], force[1]);
        EXPECT_NEAR(norm, radius, 1e-9 * radius);
        EXPECT_NEAR(offset[0] * force[1] - offset[1] * force[0], 0.0, 1e-9 * norm * pull);  // parallel ...
        EXPECT_LT(offset[0] * force[0] + offset[1] * force[1], 0.0);                        // ... and opposite

        // the solution is a fixed point
        const double first[2] = {force[0], force[1]};
        solveClearance(radius, w, free, force, offset);
        EXPECT_NEAR(force[0], first[0], 1e-9 * pull);
        EXPECT_NEAR(force[1], first[1], 1e-9 * pull);
    }
}

TEST(ResolutionTest, ClearanceOfZeroKeepsThePointOnTheAxis) {
    double w[2][2] = {{5.0, 1.9}, {1.9, 0.8}};
    const double free[2] = {-3.0, 4.0};
    double force[2] = {0.0, 0.0};
    double offset[2];
    solveClearance(0.0, w, free, force, offset);
    EXPECT_NEAR(offset[0], 0.0, 1e-9);
    EXPECT_NEAR(offset[1], 0.0, 1e-9);
}

TEST(ResolutionTest, ClearanceIgnoresAPointThatCannotMove) {
    double w[2][2] = {{0.0, 0.0}, {0.0, 0.0}};
    const double free[2] = {1.0, 1.0};
    double force[2] = {0.0, 0.0};
    double offset[2];
    solveClearance(0.1, w, free, force, offset);
    expectFinite(force, 2);
    EXPECT_DOUBLE_EQ(force[0], 0.0);
}

namespace {

/// Sweeps of the disk and axial friction lines of one point until its forces no longer change; offset = free + W force
void solveFriction(double radius, double mu, double (&w)[3][3], const double (&free)[3], double (&force)[3],
                   double (&offset)[3], unsigned sweeps = 200) {
    ClearanceResolution resolution(radius, mu);
    double* rows[3] = {w[0], w[1], w[2]};
    for (unsigned sweep = 0; sweep < sweeps; sweep++) {
        double delta[3];
        for (unsigned i = 0; i < 3; i++)
            delta[i] = free[i] + w[i][0] * force[0] + w[i][1] * force[1] + w[i][2] * force[2];
        resolution.resolution(0, rows, delta, force, nullptr);
    }
    for (unsigned i = 0; i < 3; i++) offset[i] = free[i] + w[i][0] * force[0] + w[i][1] * force[1] + w[i][2] * force[2];
}

}  // namespace

TEST(ResolutionTest, ClearanceWithFrictionHasAThirdLine) {
    EXPECT_EQ(ClearanceResolution(0.1).getNbLines(), 2u);
    EXPECT_EQ(ClearanceResolution(0.1, 0.5).getNbLines(), 3u);
}

TEST(ResolutionTest, FrictionSticksWhileItsForceIsInsideTheCone) {
    double w[3][3] = {{2.0, 0.0, 0.0}, {0.0, 2.0, 0.0}, {0.0, 0.0, 4.0}};
    const double free[3] = {1.1, 0.0, 0.8};  // normal force 0.5, stopping the slip takes 0.2 < mu * 0.5
    double force[3] = {0.0, 0.0, 0.0};
    double offset[3];
    solveFriction(0.1, 0.5, w, free, force, offset);
    EXPECT_NEAR(offset[0], 0.1, 1e-12);
    EXPECT_NEAR(offset[2], 0.0, 1e-12);
    EXPECT_NEAR(force[2], -0.2, 1e-12);
}

TEST(ResolutionTest, FrictionSlidesAtMuTimesTheNormOfTheForceOfTheWall) {
    for (const double direction : {1.0, -1.0}) {
        double w[3][3] = {{2.0, 0.0, 0.0}, {0.0, 2.0, 0.0}, {0.0, 0.0, 4.0}};
        // the wall pushes along both lines: its force is the norm, not one component
        const double free[3] = {0.66, 0.88, 8.0 * direction};
        double force[3] = {0.0, 0.0, 0.0};
        double offset[3];
        solveFriction(0.1, 0.5, w, free, force, offset);
        const double normal = std::hypot(force[0], force[1]);
        EXPECT_NEAR(normal, 0.5, 1e-9);
        EXPECT_NEAR(force[2], -0.5 * normal * direction, 1e-9);
        EXPECT_NEAR(offset[2], 8.0 * direction + 4.0 * force[2], 1e-9);  // it still slides, the same way
        EXPECT_GT(offset[2] * direction, 0.0);
    }
}

TEST(ResolutionTest, NoFrictionOnAPointInsideTheDisk) {
    double w[3][3] = {{2.0, 0.0, 0.0}, {0.0, 2.0, 0.0}, {0.0, 0.0, 4.0}};
    const double free[3] = {0.03, -0.04, 5.0};
    double force[3] = {1.0, 1.0, 1.0};  // left over from a previous sweep
    double offset[3];
    solveFriction(0.1, 0.5, w, free, force, offset);
    for (unsigned i = 0; i < 3; i++) EXPECT_DOUBLE_EQ(force[i], 0.0);
}

TEST(ResolutionTest, FrictionTakesTheForcesOfTheWallIntoAccountInTheSlip) {
    // the axial slip depends on the transverse forces: one sweep from zero must already cancel it
    double w[3][3] = {{2.0, 0.3, 0.8}, {0.3, 1.5, -0.6}, {0.8, -0.6, 4.0}};
    const double free[3] = {1.1, 0.4, 0.3};
    double force[3] = {0.0, 0.0, 0.0};
    double offset[3];
    solveFriction(0.1, 10.0, w, free, force, offset, 1);
    const double axial = free[2] + w[2][0] * force[0] + w[2][1] * force[1] + w[2][2] * force[2];
    EXPECT_NEAR(axial, 0.0, 1e-12);
    // and the sweeps converge to a point on the circle that does not slide
    solveFriction(0.1, 10.0, w, free, force, offset);
    EXPECT_NEAR(std::hypot(offset[0], offset[1]), 0.1, 1e-9);
    EXPECT_NEAR(offset[2], 0.0, 1e-9);
}

TEST(ResolutionTest, FrictionIgnoresAnAxisThatCannotMove) {
    double w[3][3] = {{2.0, 0.0, 0.0}, {0.0, 2.0, 0.0}, {0.0, 0.0, 0.0}};
    const double free[3] = {1.0, 0.0, 1.0};
    double force[3] = {0.0, 0.0, 3.0};
    double offset[3];
    solveFriction(0.1, 0.5, w, free, force, offset);
    expectFinite(force, 3);
    EXPECT_DOUBLE_EQ(force[2], 0.0);
}

TEST(BarrierFunctionTest, ZeroBeyondTheActivationDistanceAndGrowingTowardsTheWall) {
    for (const double s : {0.05, 0.06, 1.0}) EXPECT_DOUBLE_EQ(clampedLogBarrier(s, 0.05, 0.005).value, 0.0);
    double previous = 0.0;
    for (const double s : {0.04, 0.02, 0.006, 0.001, 0.0, -0.02}) {
        const BarrierValue b = clampedLogBarrier(s, 0.05, 0.005);
        EXPECT_GT(b.value, previous) << "gap " << s;
        EXPECT_LT(b.first, 0.0) << "gap " << s;
        EXPECT_GT(b.second, 0.0) << "gap " << s;
        previous = b.value;
    }
}

TEST(BarrierFunctionTest, DerivativesMatchFiniteDifferencesOnBothSidesOfTheFloor) {
    const double dhat = 0.05, floor = 0.005, h = 1e-7;
    for (const double s : {0.049, 0.03, 0.0100, 0.0051, 0.0049, 0.001, -0.01}) {
        const BarrierValue b = clampedLogBarrier(s, dhat, floor);
        const BarrierValue before = clampedLogBarrier(s - h, dhat, floor),
                           after = clampedLogBarrier(s + h, dhat, floor);
        EXPECT_NEAR(b.first, (after.value - before.value) / (2 * h), 1e-5 * (1.0 + std::fabs(b.first))) << "gap " << s;
        EXPECT_NEAR(b.second, (after.first - before.first) / (2 * h), 1e-4 * (1.0 + std::fabs(b.second)))
            << "gap " << s;
    }
}
