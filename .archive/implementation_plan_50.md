# Implementation Plan: Fix Checkstyle, SpotBugs, PMD and CPD findings (Issue #50)

## 1. Task summary

Source: GitHub issue #50
Base branch: develop

Bring Checkstyle (600 findings), CPD (35 duplicated blocks), PMD (0) and SpotBugs (0) on `src/main` to 0 unfiltered
findings, as measured on `develop` (1.8.0-SNAPSHOT, JDK 21) with
`mvn clean compile checkstyle:checkstyle pmd:pmd pmd:cpd spotbugs:spotbugs -P '!extras'`. Checkstyle: Indentation 203,
HiddenField 113, MagicNumber 101, JavadocStyle 86, RedundantModifier 66, ThrowsCount 14, ParameterAssignment 9,
VisibilityModifier 4, ParameterNumber 3, MultipleStringLiterals 1. PMD and SpotBugs must stay at 0 while the other two
are fixed (CPD de-duplication moves code between classes). Production behavior and numerical results must not change;
the public API must not change.

Choices made on the user's behalf (challenge during review):
- **ThrowsCount**: raise `max` from 2 to 4 in `checkstyle.xml` with an explanatory comment, instead of narrowing
  `throws` clauses (narrowing is a breaking change for callers). All 14 findings are 3 or 4 declared exceptions.
- **ParameterNumber** (3 findings, all internal non-public helpers or private NR ports): raise `max` is rejected as too
  broad. Fix `PROMedSRobustEstimator` helpers with a small private holder when it stays simple; for the
  Numerical-Recipes `QuasiNewtonMultiOptimizer#lnsrch` port (8 params) keep the signature and set `ParameterNumber`
  `ignoreOverriddenMethods`-independent max to 9 only if the holder approach harms readability. Default: holder for
  PROMedS, `max=9` in `checkstyle.xml` with a comment for `lnsrch` (decide while implementing, record the choice in the
  task note).
- **MagicNumber**: extract to `private static final` constants named after their meaning, keeping the source formula
  in a comment. Values are unchanged (bit-identical results).
- **CPD**: refactor into shared package-private helpers/base classes with no public API change; `// CPD-OFF` /
  `// CPD-ON` with a rationale only where a Numerical-Recipes routine must stay literal. CPD is configured under
  `<build>` with `minimumTokens=100`, report-only (no failure gate), same as Checkstyle/PMD/SpotBugs.
- **SpotBugs/PMD stay report-only**; exclusions that move with refactored code stay scoped to class+method.
- Work is split into ordered groups so each group can be validated once and committed independently; large CPD
  clusters are separate tasks so they can be reviewed apart.

Open clarifications: none

## Acceptance criteria coverage

| # | Criterion | Covered by tasks |
|---|---|---|
| 1 | "`mvn checkstyle:checkstyle` reports 0 violations on `src/main` (or only the categories deliberately relaxed in `checkstyle.xml`, each with a comment)." | Task 1, Task 2, Task 3, Task 4 |
| 2 | "`mvn pmd:cpd` reports 0 duplications at `minimumTokens=100` (any `CPD-OFF` region has a rationale comment), and CPD is configured under `<build>`." | Task 5, Task 6, Task 7, Task 8, Task 9, Task 10 |
| 3 | "`mvn pmd:pmd` still reports 0 violations." | Task 11 |
| 4 | "`mvn spotbugs:spotbugs` still reports 0 unfiltered findings, with no new project-wide exclusions." | Task 11 |
| 5 | "`mvn clean install` passes, the tests are unchanged apart from renames, and JaCoCo coverage does not drop." | Task 11 |
| 6 | "No public API change (method signatures, `throws` clauses, public/protected fields)." | Task 2, Task 3, Task 4, Task 6, Task 7, Task 8, Task 9, Task 10 |
| 7 | "`CLAUDE.md` baselines updated." | Task 12 |

## 2. Current code state

- Build: Maven single module (`pom.xml`, no wrapper), Java 21, `src/main` 233 files, `src/test` 161 files (JUnit
  Jupiter 5). Project type: java-library. Reports land in `target/checkstyle-result.xml`, `target/cpd.xml`,
  `target/pmd.xml`, `target/spotbugsXml.xml`.
- `pom.xml`: `maven-checkstyle-plugin` 3.6.0 is under `<build><plugins>` (#39, `configLocation=checkstyle.xml`).
  `spotbugs-maven-plugin` 4.9.6.0 and `maven-pmd-plugin` 3.27.0 are only under `<reporting>`; there is no CPD
  configuration (`pmd:cpd` runs with defaults, `minimumTokens=100`).
- `checkstyle.xml`: `ThrowsCount max=2`; `HiddenField` ignores constructor params and setters; `MagicNumber` and
  `ParameterNumber` use defaults (max 7); `Indentation` default (4 spaces).
- `spotbugs-exclude.xml`: project-wide `CT_CONSTRUCTOR_THROW`, `EI_EXPOSE_REP`, `EI_EXPOSE_REP2`; class+method-scoped
  entries for the NR exact float comparisons, the robust-estimator "failed subset" catch blocks and
  `RobustEstimator`'s `AT_STALE_THREAD_WRITE_OF_PRIMITIVE`.
- Checkstyle hot spots (paths under `src/main/java/com/irurueta/numerical/`):
  - Indentation (13 files): `integration/TrapezoidalQuadrature` (48), `integration/DoubleExponentialRuleQuadratureIntegrator`,
    `integration/RombergDoubleExponentialRuleQuadratureMatrixIntegrator`,
    `integration/SimpsonDoubleExponentialRuleQuadratureMatrixIntegrator` (27 each),
    `interpolation/InterpolationException` (12), `integration/ExponentialMidPointMatrixQuadrature` (10),
    `integration/InfinityMidPointQuadratureMatrixIntegrator`, `integration/{Simpson,}{Upper,Lower}SquareRootMidPoint*Integrator`
    (9 each), `integration/Quadrature` (6), `roots/LaguerrePolynomialRootsEstimator` (line 73 array initializer).
  - HiddenField (43 files, 113): local variables / non-setter parameters named like a field, e.g.
    `MaximumLikelihoodEstimator` (8), `robust/PROMedSRobustEstimator` (6), `roots/BracketedSingleRootEstimator` (6),
    `fitting/{SingleDimension,MultiDimension,MultiVariate}Fitter` (6 each), `robust/LMedSRobustEstimator` lines 734-736.
  - MagicNumber (38 files, 101): `interpolation/CubicSplineInterpolator` (8), `optimization/DerivativeBrentSingleOptimizer` (7),
    `roots/ThirdDegreePolynomialRootsEstimator`, `integration/DoubleExponentialRule(Matrix)Quadrature`,
    `optimization/QuasiNewtonMultiOptimizer` (6 each), `integration/MidPoint(Matrix)Quadrature`,
    `interpolation/CurveInterpolator` (5 each), etc.
  - JavadocStyle (36 files, 86): first sentence lacks a final period (`fitting/*`, `signal/processing/KalmanFilter`,
    `roots/SecondDegreePolynomialRootsEstimator`, `robust/*Listener`, ...).
  - RedundantModifier (25 files, 66): `final` on parameters of interface/abstract methods (`robust/SubsetSelector`,
    `robust/RobustEstimatorListener`, `polynomials/estimators/PolynomialRobustEstimatorListener`, the
    `fitting/*FunctionEvaluator` interfaces, `integration/*Listener`, `interpolation/InterpolatingPolynomialEstimator`).
  - ThrowsCount (8 files, 14), ParameterAssignment (`signal/processing/Convolver1D` 6, `KalmanFilter`, `PROMedSRobustEstimator`,
    `interpolation/CurveInterpolator`), VisibilityModifier (`optimization/QuasiNewtonMultiOptimizer.gradientListener`/`fret`,
    `fitting/LevenbergMarquardtMultiVariateFitter.jacobian`, `DirectionalDerivativeEvaluator.dft`),
    ParameterNumber (`PROMedSRobustEstimator` L998 9 params, L1373 8 params; `QuasiNewtonMultiOptimizer#lnsrch` 8 params),
    MultipleStringLiterals (`polynomials/Polynomial` L583 `"order must be at least 1"`).
- CPD clusters (35 blocks):
  - LM fitters: `fitting/LevenbergMarquardt{SingleDimension,MultiDimension,MultiVariate}Fitter` (244/152/76/63/78/39/32-line
    blocks).
  - Robust estimators: `robust/PROSACRobustEstimator` vs `PROMedSRobustEstimator` (123/78/59-line blocks), plus overlaps
    with `RANSAC`/`LMedS`/`MSACRobustEstimator` and `polynomials/estimators/PolynomialRobustEstimator`.
  - Polynomial robust estimators: `polynomials/estimators/{RANSAC,MSAC,LMedS,PROSAC,PROMedS}PolynomialRobustEstimator`.
  - Optimizers: `optimization/ConjugateGradientMultiOptimizer` vs `DerivativeConjugateGradientMultiOptimizer` (93/81 lines),
    `DerivativeBrentSingleOptimizer` vs `GoldenSingleOptimizer`.
  - Roots: `roots/{Brent,Ridder,SafeNewtonRaphson,FalsePosition,Secant}SingleRootEstimator`,
    `Second/ThirdDegreePolynomialRootsEstimator`.
  - Others: `fitting/Svd{Single,Multi}DimensionLinearFitter`, `integration/RombergMatrixIntegrator` vs
    `RombergTrapezoidalQuadratureMatrixIntegrator`, `GradientEstimator` vs `JacobianEstimator`.
- `src/main/resources/.../build-info.properties` is regenerated on each build; never commit it.
- Precedent: `.archive/implementation_plan_39.md` (Checkstyle), `_40` (PMD), `_41` (SpotBugs).

## 3. Implementation steps

Validation per group (do once at the end of the group, delegate to the `iru-gate-runner` agent so logs stay out of the
main context): `mvn clean compile checkstyle:checkstyle pmd:pmd pmd:cpd spotbugs:spotbugs -P '!extras'` (JDK 21) for the
relevant finding counts, and `mvn test` for the whole suite (via `iru-java-test`). Tests are only edited when a rename
requires it; assertions are never changed to make a refactor pass.

### Group 1 — Mechanical Checkstyle fixes (Parallelizable: no — tasks edit overlapping `src/main` files and share one Checkstyle run)

- [x] Task 1. Fix Indentation, JavadocStyle, RedundantModifier, MultipleStringLiterals _(java)_ — 13 Indentation files re-indented (git diff -w: only the Laguerre array initializer joined), 36 files given Javadoc periods, `final` removed from 25 files of bodiless declarations, `ORDER_TOO_SMALL_MESSAGE` constant in Polynomial; Checkstyle Indentation/JavadocStyle/RedundantModifier/MultipleStringLiterals 0, 1186 tests pass, 93.21% line / 84.0% branch coverage, PMD 0, SpotBugs 0.
  - [x] Task 1.1. Re-indent the 13 Indentation files to 4 spaces (whitespace only), including the array initializer in
    `roots/LaguerrePolynomialRootsEstimator` line 73. Verify with `git diff -w` that only whitespace changed.
  - [x] Task 1.2. Add the missing final period to the first Javadoc sentence in the 36 JavadocStyle files (rewrite the
    sentence when a period alone reads badly).
  - [x] Task 1.3. Remove `final` from parameters of bodiless interface/abstract method declarations in the 25
    RedundantModifier files; keep `final` on implementations.
  - [x] Task 1.4. In `polynomials/Polynomial`, extract `"order must be at least 1"` into a
    `private static final String` constant used by both sites.
  - [x] Task 1.5. Validate the group: Checkstyle shows Indentation, JavadocStyle, RedundantModifier,
    MultipleStringLiterals at 0; all tests pass.
- [x] Task 2. Fix VisibilityModifier, ParameterAssignment _(java)_ — fields were package-private (no public API change) and compile (main+test) showed no outside access; parameter reassignments replaced by locals in Convolver1D, KalmanFilter, PROMedSRobustEstimator, CurveInterpolator; VisibilityModifier/ParameterAssignment 0, all tests pass, PMD 0, SpotBugs 0.
  - [x] Task 2.1. Make `QuasiNewtonMultiOptimizer.gradientListener` and `fret`, `LevenbergMarquardtMultiVariateFitter.jacobian`
    and `DirectionalDerivativeEvaluator.dft` private; grep `src/main` and `src/test` for outside access first and, only
    where something outside the class reads them, keep access through an existing or new package-private accessor
    (no public API change: if a field is currently `protected`/public API, stop and record it in the task note instead
    of changing it).
  - [x] Task 2.2. Replace parameter reassignments by local copies in `signal/processing/Convolver1D` (6, around lines
    759-761), `signal/processing/KalmanFilter` (line 203 `controlParams`), `robust/PROMedSRobustEstimator`
    (line 1177 `inliersData`) and `interpolation/CurveInterpolator`.
  - [x] Task 2.3. Validate the group: VisibilityModifier and ParameterAssignment at 0; all tests pass.

### Group 2 — Semantic Checkstyle fixes (Parallelizable: no — tasks touch overlapping files; depends on Group 1)

- [x] Task 3. Fix HiddenField and MagicNumber _(java)_
  - [x] Task 3.1. Rename the 113 hiding locals / non-setter parameters (e.g. `newX`, `localInliers`); parameter renames
    do not change the API. Update Javadoc `@param` names to match.
  - [x] Task 3.2. Extract the 101 magic numbers to `private static final` constants (meaningful names, e.g. `HALF`,
    `GOLDEN_RATIO`, with a comment for the source formula). Values and evaluation order stay identical so numerical
    tests remain bit-exact. Where several classes share a constant, define it once per package-private holder rather
    than duplicating.
  - [x] Task 3.3. Validate the group: HiddenField and MagicNumber at 0; all tests pass without assertion changes.
    Note: Checkstyle HiddenField 113 -> 0, MagicNumber 101 -> 0. Parameters renamed `newX`; constants are private
    per class, or in package-private holders (`IntegrationConstants`, `OptimizationConstants`, `RootsConstants`,
    `FittingConstants`, `InterpolationConstants`) when shared by 2+ classes. 1186 tests pass, 93.3% line coverage.
- [x] Task 4. Resolve ThrowsCount and ParameterNumber _(java)_
  - [x] Task 4.1. In `checkstyle.xml` set `ThrowsCount` `max` to 4 with a comment (estimator lifecycle contract:
    `LockedException` / `NotReadyException` + domain exception(s)); confirm the 14 findings clear.
    Note: `max=4` with comment; the 14 findings cleared.
  - [x] Task 4.2. `robust/PROMedSRobustEstimator`: reduce `computeInliers` (9 params) and the `update` helper (8 params) to
    7 or fewer via a small private holder object; behavior unchanged.
    Note: `computeInliers` now takes a private `InlierSettings` holder (9 -> 6 params). `PROMedSInliersData.update`
    dropped the always-true `medianResidualImproved` argument (8 -> 7) and became private (its constructor is
    package-private, so it cannot be subclassed outside the package). The `keepInliersData` creation of a discarded
    `PROMedSInliersData` was dead code (SpotBugs UC_USELESS_OBJECT once `update` was split) and was removed.
  - [x] Task 4.3. `optimization/QuasiNewtonMultiOptimizer#lnsrch` (8 params): keep the Numerical-Recipes signature and
    configure `ParameterNumber` `max=8` in `checkstyle.xml` with a rationale comment only if a holder would obscure
    the port; otherwise use a holder. Record the choice in this task's note.
    Note: kept the NR signature; `ParameterNumber` `max=8` with a rationale comment in `checkstyle.xml`.
  - [x] Task 4.4. Validate: `mvn checkstyle:checkstyle` reports 0 violations; all tests pass.
    Note: Checkstyle 0, PMD 0, SpotBugs 0, CPD 35 (unchanged, later groups); 1186 tests pass.

### Group 3 — CPD configuration (Parallelizable: yes; depends on Group 2)

- [x] Task 5. Configure CPD under `<build>` _(java)_
  - [x] Task 5.1. In `pom.xml` add `maven-pmd-plugin` 3.27.0 under `<build><plugins>` with
    `<minimumTokens>100</minimumTokens>` (and `<ignoreIdentifiers>false</ignoreIdentifiers>`/defaults unchanged), no
    executions and no `failOnViolation`, so CLI `pmd:cpd` and the site report share the threshold. Keep the
    `<reporting>` entry working.
  - [x] Task 5.2. Verify `mvn pmd:cpd` still reports the 35 blocks (baseline) and `target/cpd.xml` is produced.
    - Done: pom.xml only (maven-pmd-plugin 3.27.0 under `<build>`, minimumTokens=100, ignoreIdentifiers=false); `mvn pmd:cpd` still 35 blocks, target/cpd.xml produced; Checkstyle/PMD/SpotBugs 0.

### Group 4 — CPD: fitters (Parallelizable: no — tasks edit the same three fitter classes; depends on Group 3)

- [x] Task 6. De-duplicate the Levenberg-Marquardt fitters _(java)_
  - [x] Task 6.1. Extract the shared Levenberg-Marquardt iteration (Gauss-Jordan solve, `covsrt`, chi-square /
    covariance / sigma bookkeeping, shared setters and constructors) from
    `fitting/LevenbergMarquardt{SingleDimension,MultiDimension,MultiVariate}Fitter` into a package-private helper or
    abstract base; keep the dimension-specific `mrqcof` evaluation in each class. Public methods, `throws` clauses and
    protected members stay identical.
  - [x] Task 6.2. Extract the SVD solve shared by `fitting/SvdSingleDimensionLinearFitter` and
    `SvdMultiDimensionLinearFitter` (33 lines).
  - [x] Task 6.3. Validate: fitting tests pass unchanged; CPD blocks for `fitting` are gone; coverage of `fitting` does
    not drop.
    - Done: new package-private LevenbergMarquardtSolver, LevenbergMarquardtScalarModel, SvdLinearSolver; the five fitters delegate to them. Checkstyle/PMD/SpotBugs 0, CPD 35 -> 26 (fitting 0), fitting line coverage 96.5% -> 97.1%, 1186 tests pass unchanged, no public API change.

### Group 5 — CPD: robust estimators (Parallelizable: no — shared base classes `RobustEstimator` and `PolynomialRobustEstimator`; depends on Group 3)

- [x] Task 7. De-duplicate `robust` estimators _(java)_
  - [x] Task 7.1. Move the setter/constructor block repeated across `RANSAC`/`LMedS`/`MSAC`/`PROSAC`/`PROMedS` estimators
    (~74 lines) up to `RobustEstimator`, preserving the `locked` checks and signatures.
    - Done via package-private `ConfidenceRobustEstimator` (confidence, maxIterations, nIters, bestResult, subset selector, progress notification) and `ProgressiveRobustEstimator` (maxOutliersProportion, eta0, beta) inserted between `RobustEstimator` and the five estimators; locked checks and signatures preserved (javap diff only shows inherited members).
  - [x] Task 7.2. Move the shared PROSAC/PROMedS sampling helpers (`computeInliers`, `computeSortedQualityIndices`,
    `computeIterations`, `imin`, `transformIndices`, inlier-data handling) into a package-private helper; keep the
    `estimate()` loops readable. Handle the `RANSAC`/`PROSAC` (83 lines) and `LMedS`/`MSAC` (14-16 lines) overlaps.
    - Done: `RobustEstimatorUtils` (computeIterations, transformIndices, computeSortedQualityIndices, imin, median/absolute residuals/standard deviation), `ProgressiveTermination` (PROSAC/PROMedS termination-length update), `KeptInliersData` (RANSAC/PROSAC inliers data); estimate() loops kept readable, results bit-identical.
  - [x] Task 7.3. Update `spotbugs-exclude.xml` entries (REC_CATCH_EXCEPTION, DE_MIGHT_IGNORE,
    AT_STALE_THREAD_WRITE_OF_PRIMITIVE) to the new class/method locations, still scoped, never project-wide.
    - Done: no change needed for `RobustEstimator#setProgressDelta` (still scoped, SpotBugs 0); the REC_CATCH_EXCEPTION/DE_MIGHT_IGNORE entry now targets `InnerPolynomialListener#estimatePreliminarSolutions` (see Task 8).
  - [x] Task 7.4. Validate: robust tests pass unchanged, SpotBugs and PMD still 0.
    - Done: robust tests pass unchanged (+ new `KeptInliersDataTest`); Checkstyle 0, PMD 0, SpotBugs 0; robust CPD blocks gone.
- [x] Task 8. De-duplicate `polynomials/estimators` robust estimators _(java)_
  - [x] Task 8.1. Move the duplicated constructors and the anonymous robust-estimator listener built in each `estimate()`
    (sample count, subset size, preliminary solutions, residuals, progress forwarding) from the five
    `*PolynomialRobustEstimator` classes into `PolynomialRobustEstimator`.
    - Done: single package-private `InnerPolynomialListener` (implements the PROMedS and MSAC listeners, which extend all the others) replaces the five anonymous listeners; `checkNotLocked()`/`checkCanEstimate()` helpers added to `PolynomialRobustEstimator`; public constructors/signatures unchanged.
  - [x] Task 8.2. Validate: polynomial estimator tests pass unchanged; CPD blocks for `polynomials/estimators` are gone.
    - Done: 208 polynomial tests pass unchanged; CPD blocks for `polynomials/estimators` gone (CPD total 26 -> 10, all in Group 6 packages).

### Group 6 — CPD: optimizers, roots, integration, derivatives (Parallelizable: yes — tasks edit disjoint packages; depends on Group 3)

- [x] Task 9. De-duplicate `optimization` and `roots` _(java)_
  - [x] Task 9.1. Extract the shared Fletcher-Reeves/Polak-Ribiere iteration and line minimization from
    `optimization/ConjugateGradientMultiOptimizer` and `DerivativeConjugateGradientMultiOptimizer` into a common
    abstract base/helper; extract the shared bracketing code of `DerivativeBrentSingleOptimizer` and
    `GoldenSingleOptimizer`.
    - Done: `ConjugateGradientHelper` (settings + iteration; keeps the derivative variant Polak-Ribiere formula bit-identical) shared by both conjugate gradient optimizers; `ToleranceBracketedSingleOptimizer` shared by Brent/DerivativeBrent/Golden.
  - [x] Task 9.2. Move the duplicated constructors (bracket + tolerance validation) and tolerance accessors of
    `roots/{Brent,Ridder,SafeNewtonRaphson,FalsePosition,Secant}SingleRootEstimator` into
    `BracketedSingleRootEstimator`; extract the shared code of `Second/ThirdDegreePolynomialRootsEstimator`.
    - Done with package-private intermediates instead of changing `BracketedSingleRootEstimator` (no public API addition): `ToleranceBracketedSingleRootEstimator`, `ToleranceDerivativeSingleRootEstimator` (+ `RootTolerance` holder) for the 7 tolerance based estimators, `RealPolynomialRootsEstimator` for First/Second/Third degree, `RootEstimator#checkReadyAndLock()`.
  - [x] Task 9.3. Validate: optimization and roots tests pass unchanged; CPD blocks for both packages are gone.
    - Done: 80 optimization and 49 roots tests pass unchanged; CPD blocks gone.
- [x] Task 10. De-duplicate `integration` and derivative estimators _(java)_
  - [x] Task 10.1. Share the code of `integration/RombergMatrixIntegrator` and
    `RombergTrapezoidalQuadratureMatrixIntegrator` (24 lines).
    - Done: `RombergMatrixIntegrator` now takes the maximum number of steps and exposes a package-private `nextStep` hook (1/9 vs 1/4 factors preserved exactly); duplicated `integrate` removed from the trapezoidal variant.
  - [x] Task 10.2. Share the code of `GradientEstimator` and `JacobianEstimator` (42 lines) through a package-private
    helper.
    - Done: package-private `FiniteDifferenceStep` (step computation and validation); exception messages unchanged.
  - [x] Task 10.3. For any remaining Numerical-Recipes duplication that cannot be refactored without obscuring the
    port, wrap it in `// CPD-OFF` / `// CPD-ON` with a one-line rationale (last resort).
    - Not needed: no `CPD-OFF` region was added.
  - [x] Task 10.4. Validate: `mvn pmd:cpd` reports 0 duplications; all tests pass.
    - Done: CPD 0, Checkstyle 0, PMD 0, SpotBugs 0; 1190 tests pass.

### Group 7 — Final validation and baselines (Parallelizable: no — consolidated checks and documentation; depends on Groups 4-6)

- [x] Task 11. Full gates _(java)_
  - [x] Task 11.1. Run `mvn clean install` (JDK 21): build passes, tests pass, JaCoCo coverage not lower than before the
    work (compare per-package against `target/site/jacoco/jacoco.csv` of the baseline on `develop`).
  - [x] Task 11.2. Run `mvn checkstyle:checkstyle pmd:pmd pmd:cpd spotbugs:spotbugs`: Checkstyle 0, CPD 0, PMD 0, SpotBugs
    0 unfiltered, no new project-wide SpotBugs exclusions.
  - [x] Task 11.3. Confirm no public API change (`git diff` on public/protected signatures and `throws` clauses) and that
    `build-info.properties` is not part of the change.
- [x] Task 12. Update `CLAUDE.md` baselines _(untagged, documentation)_
  - [x] Task 12.1. Update the Checkstyle baseline section (0 violations, relaxed `ThrowsCount`/`ParameterNumber` settings
    and why), the PMD and SpotBugs sections (still 0), and add a CPD section (command, `minimumTokens=100`, 35 -> 0,
    `CPD-OFF` convention). Mention that new shared base classes are not checked for the project-wide-excluded SpotBugs
    types, so review them by hand.
  - [x] Task 12.2. Add an Unreleased entry to `CHANGELOG.md` only if the repository convention records internal
    quality work there (check recent entries first).
