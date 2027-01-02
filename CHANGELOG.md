# Changelog

All notable changes to this project are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and this project adheres to
[Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added

- `StepKeyframeInterpolator`, `LinearKeyframeInterpolator`, `HermiteKeyframeInterpolator` and
  `BezierKeyframeInterpolator`, with their base class `KeyframeInterpolator`: step, linear, cubic Hermite and cubic
  Bezier interpolation of keyframe tracks of one or several components, from `double[]` or `float[]` arrays. Instances
  are immutable and can be shared by threads, evaluation does not allocate memory, and a segment hint speeds up
  consecutive evaluations (#80).
- `SlerpKeyframeInterpolator`: a keyframe interpolator where four components of each value are a quaternion,
  interpolated with slerp through the shortest path and always written as a unit quaternion, and the other components are
  interpolated linearly. It supports `double[]` and `float[]` arrays and extrapolation (#82).
- `BlockLevenbergMarquardtGroupFitter`, with `BlockLevenbergMarquardtSampleGroup`,
  `BlockLevenbergMarquardtGroupReader`, `BlockLevenbergMarquardtGroupFunctionEvaluator` and
  `BlockLevenbergMarquardtBlockCovarianceListener`: a block fitter where each sample uses only some of the common
  parameters, and the samples are read on demand by groups of blocks, so that only one group is in memory (#78).
- `setCovarianceEnabled(boolean)` / `isCovarianceEnabled()` in the block Levenberg-Marquardt fitters. With covariances
  off, a converged fit does not do the last solve without damping, which fails when some parameter is not determined by
  the samples. Covariances are still computed by default (#78).
- `BlockLevenbergMarquardtMultiVariateFitter` and `BlockLevenbergMarquardtMultiVariateFunctionEvaluator`: a
  Levenberg-Marquardt fitter for problems whose parameters are split into common parameters and independent blocks
  (camera calibration, bundle adjustment). It eliminates the blocks with the Schur complement, so time per iteration
  and memory grow linearly with the number of blocks and samples, and it returns the covariance by blocks (#68).
- `BlockLevenbergMarquardtSingleDimensionFitter` and `BlockLevenbergMarquardtMultiDimensionFitter`, with their
  `BlockLevenbergMarquardtSingleDimensionFunctionEvaluator` and `BlockLevenbergMarquardtMultiDimensionFunctionEvaluator`:
  the block counterparts of the single and multi dimension Levenberg-Marquardt fitters, working with plain arrays of
  derivatives (#70).
- Robust estimators (RANSAC, LMedS, MSAC, PROSAC, PROMedS) and their polynomial robust estimator counterparts accept an
  optional seed (`setSeed(Long)` / `getSeed()`), re-applied on each `estimate()` so the same seed and data always give
  the same result. Also added `SubsetSelector.create(int, long)` and `FastRandomSubsetSelector(int, long)` (#66).
- `KalmanFilter` exposes the innovation and its covariance of the last correction (`getInnovation()` and
  `getInnovationCov()`), its Gaussian log-likelihood (`getLogLikelihood()`) and the accumulated one
  (`getAccumulatedLogLikelihood()` and `resetAccumulatedLogLikelihood()`), for maximum likelihood estimation (#87).
- `setJosephFormEnabled(boolean)` / `isJosephFormEnabled()` in `KalmanFilter`, to update the error covariance with the
  Joseph form in ill-conditioned problems. The standard update is still the default (#87).

### Changed

- Updated `irurueta-algebra` to 1.8.0-SNAPSHOT and `irurueta-statistics` to 1.5.0-SNAPSHOT, which it requires (#72).
- Updated `irurueta-sorting` to 1.5.0-SNAPSHOT (#75).
- The build of a release version now fails if it depends on SNAPSHOT versions (`maven-enforcer-plugin`) (#72).
- `KalmanFilter` has new fields, so instances serialized with earlier versions can no longer be deserialized (#87).

### Fixed

- Corrected the Javadoc of `FastRandomSubsetSelector.DEFAULT_SEED_RANDOMIZER_WITH_TIME` (#66).
- `setInputData` of the single dimension, multi dimension and multi variate fitters discards the previous result, so
  `isResultAvailable()` returns false until `fit()` is called again (#70).
- `getChisq()` of the six Levenberg-Marquardt fitters (dense and block; single dimension, multi dimension and multi
  variate) returned chi square already divided by samples - parameters. It now returns the undivided value, so `getP()`
  and `getQ()`, which were wrong (`getQ()` was close to 1 for good and bad fits alike), and `getReducedChisq()`, which
  was divided twice in the five fitters that have it, are now correct. Callers who need the old `getChisq()` value
  should divide the new one by samples - parameters, where samples is the number of rows and parameters includes held
  ones. Estimated parameters and covariances do not change (#73).
- `getChisqDegreesOfFreedom()` of the two multi variate Levenberg-Marquardt fitters counts every output: it is
  samples x outputs - parameters instead of samples - parameters. With more than one output, it therefore differs from
  the divisor that gives the old `getChisq()` value (#73).
- `getChisqDegreesOfFreedom()` of the six Levenberg-Marquardt fitters no longer subtracts the parameters that were held
  during the last fit, so `getP()`, `getQ()` and `getReducedChisq()` are also correct when `hold` is used (#73).
- `getMse()` of the six Levenberg-Marquardt fitters returned the mean square error of the last evaluated solution, even
  if it had been rejected. It now belongs to the estimated parameters (#73).
- `getP()` and `getQ()` of `LevenbergMarquardtSingleDimensionFitter` return 1 and 0 when there are no degrees of
  freedom, as the other fitters do, instead of throwing `IllegalArgumentException` (#73).
- `RANSACRobustEstimator` uses the absolute value of the residuals, as the other robust estimators do. Before, any
  negative residual counted as an inlier. The residuals kept in its inliers data are absolute values too (#84).
- Consecutive calls to `KalmanFilter.predict` advance the state and its error covariance, so the filter can predict
  several steps ahead and skip missing measurements. Before, they all returned the same prediction. `getStatePost()` and
  `getErrorCovPost()` return the predicted values between `predict` and `correct`, and the matrix returned by `correct`
  is overwritten by the next `predict` (#86).
- The error covariance of `KalmanFilter` no longer loses its symmetry, nor becomes indefinite because of it in long
  runs: `predict` and `correct` symmetrize it. Results of the default update change only by rounding (#87).

## [1.8.0] - 2026-12-14

### Changed

- Updated `irurueta-algebra` to 1.7.0, `irurueta-statistics` to 1.4.2 and `irurueta-sorting` to 1.4.2.
- Internal refactoring with no public API or behavior change: Levenberg-Marquardt fitters share `Fitter#prepareFit`,
  optimizers share `requireAvailable`/`ConjugateGradientHelper`, and the code base uses `final` parameters, `var`
  and switch expressions (#57).
- Test suite: all randomized tests are seeded and deterministic, Mockito is used for collaborators and listeners,
  and test sources are checked by `checkstyle-test.xml` (#57).

## [1.7.2] - 2026-12-05

### Changed

- Updated `irurueta-algebra` to 1.5.0.
- Internal quality work with no public API change: Checkstyle findings fixed (0 remaining; `ThrowsCount` max 4 and
  `ParameterNumber` max 8 documented in `checkstyle.xml`), duplicated code moved into package-private shared helpers
  (CPD at 0 with `minimumTokens=100`), and `PROMedSInliersData.update` simplified (#50).

### Fixed

- `DerivativeConjugateGradientMultiOptimizer` computed the Polak-Ribiere coefficient as
  `sum(xi + g * xi)` instead of `sum((xi + g) * xi)`. The extra term made it stop early, far from the minimum, when
  gradients were small. It now uses the same formula as `ConjugateGradientMultiOptimizer` (#50).

## [1.7.1] - 2026-11-24

### Changed

- Javadoc documents that robust estimators and their listeners are single-threaded by contract, and every package
  now has a `package-info.java` (#41, #39).
- Checkstyle, PMD and SpotBugs cleanups with no API change (#39, #40, #41).

### Fixed

- `SimpsonMidPointQuadratureIntegrator`, `SimpsonInfinityMidPointQuadratureIntegrator`,
  `SimpsonLowerSquareRootMidPointQuadratureIntegrator`, `SimpsonUpperSquareRootMidPointQuadratureIntegrator` and
  their matrix counterparts: use the extrapolation `(9 * st - ost) / 8` that matches the tripling step of the
  mid-point rules instead of the step-halving `(4 * st - ost) / 3`, and cap the number of stages at 14 (#43). Integrands that previously needed more than 14 stages with
  these integrators now throw `IntegrationException` sooner instead of running up to 20 stages.
- `BaseInterpolator`: the binary-search midpoint uses an unsigned shift (`>>>`) so it cannot overflow on very
  large index ranges (#41).

## [1.7.0] - 2026-11-24

### Added

- Configurable `relativeStep` (default `EPS`, must be > 0) and `minStep` (default `0.0`, must be >= 0) for
  `JacobianEstimator`, `GradientEstimator`, `SymmetricGradientEstimator`, `SavitzkyGolayGradientEstimator`,
  `DerivativeEstimator`, `SymmetricDerivativeEstimator` and `SavitzkyGolayDerivativeEstimator`, with new
  `(listener, relativeStep, minStep)` constructors; defaults keep the previous behavior (#34).
- Added an Antora documentation page on numerical derivatives, gradients and Jacobians.

## [1.6.1] - 2026-11-14

### Changed

- Raised the minimum Java version from 17 to 21 (source/target compatibility).
- Updated runtime dependencies: `irurueta-algebra` 1.4.1, `irurueta-statistics` 1.4.1, `irurueta-sorting` 1.4.1.
- Rewrote the measurement noise covariance documentation to describe the corrected update formula, and added
  diagrams and bibliography links to the algorithm pages.

### Fixed

- Fixed `MeasurementNoiseCovarianceEstimator` running covariance under-weighting new samples (bias for small
  sample counts), now exactly matching the batch population covariance (#17).

## [1.6.0] - 2026-07-15

### Added

- Added the Antora documentation site, including a full algorithm catalog with one page per algorithm, an
  architecture overview, and installation instructions.
- Added Claude Code skills to automate common repository workflows (release management, documentation generation,
  code review, and more).

## [1.5.0] - 2026-03-03

### Fixed

- `KalmanFilter`: fixed an aliasing bug in the predict and correct steps where the internal `errorCovPre` and
  `gain` matrices were replaced by reference to an internal temporary instead of having their contents copied,
  which could cause previously computed matrices to be silently mutated on subsequent filter iterations.

## [1.4.0] - 2025-12-17

### Added

- `LevenbergMarquardtMultiDimensionFitter` and `LevenbergMarquardtMultiVariateFitter`: added `getReducedChisq()`
  to expose the reduced chi-square goodness-of-fit value (chi-square divided by its degrees of freedom).

### Fixed

- `LevenbergMarquardtMultiDimensionFitter` and `LevenbergMarquardtMultiVariateFitter`: `getP()` no longer computes
  an invalid chi-square CDF when the degrees of freedom are zero or negative, returning `1.0` in that case instead.

## [1.3.2] - 2025-09-22

### Changed

- Updated dependencies and improved test reliability. No public API or behavior changes.

## [1.3.1] - 2025-09-19

### Changed

- Updated Maven plugins and CI workflows, and improved test reliability. No public API or behavior changes.

## [1.3.0] - 2024-10-26

### Changed

- Migrated the build to Java 17 (source/target compatibility) and migrated the test suite from JUnit 4 to JUnit 5.
- Refactored source code to use local variable type inference (`var`) where applicable.

## [1.2.1] - 2023-11-18

### Fixed

- Corrected Javadoc comments across the interpolation package (`CurveInterpolator`, `KrigingInterpolator`) and
  fixed related test issues.

## [1.2.0] - 2023-11-18

### Added

- New `com.irurueta.numerical.integration` package: quadrature-based numerical integrators combining quadrature
  rules (trapezoidal, mid-point, exponential mid-point, upper/lower square-root mid-point, double-exponential)
  with integration drivers (plain quadrature, Simpson, Romberg), each with scalar and matrix-valued variants.
- New `com.irurueta.numerical.interpolation` package: 1D/2D interpolators (linear, cubic spline, bicubic spline,
  barycentric rational, polynomial, rational, Shepard, Kriging) and radial basis functions (Gaussian, multiquadric,
  inverse multiquadric, thin-plate).

### Changed

- Updated project dependencies.

## [1.1.0] - 2021-12-11

### Added

- Initial public release of the numerical utilities library, including:
  - Single-variable root finders (bisection, false position, secant, Newton-Raphson, safe Newton-Raphson, Brent,
    Ridder) and closed-form/general polynomial root estimators.
  - Single-variable and multi-variable optimizers (golden section, Brent, Powell, conjugate gradient, quasi-Newton,
    simplex).
  - Numerical derivative, gradient, and Jacobian estimators.
  - Polynomial arithmetic and least-squares/robust polynomial estimation.
  - A generic robust-estimation framework (RANSAC, LMedS, MSAC, PROSAC, PROMedS) with subset selection utilities.
  - Curve/surface fitting (Levenberg-Marquardt and linear/SVD-based fitters).
  - Signal processing utilities: `KalmanFilter`, 1D convolution, and measurement noise covariance estimation.

[Unreleased]: https://github.com/albertoirurueta/irurueta-numerical/compare/1.8.0...HEAD
[1.8.0]: https://github.com/albertoirurueta/irurueta-numerical/compare/1.7.2...1.8.0
[1.7.2]: https://github.com/albertoirurueta/irurueta-numerical/compare/1.7.1...1.7.2
[1.7.1]: https://github.com/albertoirurueta/irurueta-numerical/compare/1.7.0...1.7.1
[1.7.0]: https://github.com/albertoirurueta/irurueta-numerical/compare/1.6.1...1.7.0
[1.6.1]: https://github.com/albertoirurueta/irurueta-numerical/compare/1.6.0...1.6.1
[1.6.0]: https://github.com/albertoirurueta/irurueta-numerical/compare/1.5.0...1.6.0
[1.5.0]: https://github.com/albertoirurueta/irurueta-numerical/compare/1.4.0...1.5.0
[1.4.0]: https://github.com/albertoirurueta/irurueta-numerical/compare/1.3.2...1.4.0
[1.3.2]: https://github.com/albertoirurueta/irurueta-numerical/compare/1.3.1...1.3.2
[1.3.1]: https://github.com/albertoirurueta/irurueta-numerical/compare/1.3.0...1.3.1
[1.3.0]: https://github.com/albertoirurueta/irurueta-numerical/compare/1.2.1...1.3.0
[1.2.1]: https://github.com/albertoirurueta/irurueta-numerical/compare/1.2.0...1.2.1
[1.2.0]: https://github.com/albertoirurueta/irurueta-numerical/compare/1.1.0...1.2.0
[1.1.0]: https://github.com/albertoirurueta/irurueta-numerical/releases/tag/1.1.0
