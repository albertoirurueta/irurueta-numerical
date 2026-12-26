# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project overview

`irurueta-numerical` is a Java 21 Maven library providing numerical utilities: root finding, single/multi-variable
optimization, quadrature integration, interpolation, polynomial fitting/estimation, robust (RANSAC-family)
estimation, curve fitting, and Kalman-filter based signal processing. It is part of the `com.irurueta` family of
libraries and depends on `irurueta-algebra`, `irurueta-statistics`, and `irurueta-sorting` (also
`com.irurueta` artifacts; their sources are on Maven Central, see
[irurueta dependencies](#irurueta-dependencies)).

## Build and test commands

Build system is Maven (`pom.xml`), no wrapper script — use the system `mvn`.

```bash
# Full build (compile, test, package, jacoco report, javadoc/source jars)
mvn clean install

# Skip the extras profile (source/javadoc jars) — matches CI's fast path
mvn clean jacoco:prepare-agent install jacoco:report javadoc:jar source:jar -P '!extras'

# Run the whole test suite
mvn test

# Run a single test class
mvn test -Dtest=BrentSingleRootEstimatorTest

# Run a single test method
mvn test -Dtest=BrentSingleRootEstimatorTest#testEstimate

# Run the opt-in benchmark of the block Levenberg-Marquardt fitter (skipped otherwise)
mvn test -Dtest=BlockLevenbergMarquardtMultiVariateFitterBenchmarkTest -Dirurueta.benchmark=true

# Generate JaCoCo coverage report (target/site/jacoco/jacoco.csv, index.html)
mvn clean jacoco:prepare-agent test jacoco:report

# Static analysis (Checkstyle, PMD, SpotBugs)
mvn clean compile checkstyle:checkstyle pmd:pmd spotbugs:spotbugs

# Full Maven site (javadoc, surefire report, jacoco, checkstyle, pmd, jxr)
mvn site -Djacoco.skip -DskipTests -P '!extras'
```

Notes:
- Java source/target level is 21 (`maven.compiler.source/target`).
- Checkstyle rules live in `checkstyle.xml` at the repo root (tabs forbidden, 120-char line limit, mandatory
  package-info.java per package, Javadoc enforcement, etc.) — run it before committing non-trivial changes.
- Tests use JUnit Jupiter (5.x) via `maven-surefire-plugin`; there is no separate integration-test source set,
  `maven-failsafe-plugin` is configured but no `*IT.java` classes currently exist.
- A `validate`-phase Groovy step (`groovy-maven-plugin`) regenerates
  `src/main/resources/com/irurueta/numerical/build-info.properties` on every build (build timestamp, group/artifact/
  version, and CI commit/branch info pulled from Jenkins/Travis/GitLab env vars). This is expected, generated output —
  don't hand-edit it, and don't be surprised if it shows as a diff after a local build.
- `maven-enforcer-plugin` (`requireReleaseDeps`, `onlyWhenRelease`) fails the build when the project version is a release
  and any dependency is a SNAPSHOT; development (`-SNAPSHOT`) builds are not affected.
- CI (`.github/workflows/develop.yml`, `master.yml`) runs on `develop` (deploys SNAPSHOT) and `master` (release),
  reporting to SonarCloud and publishing the Maven site to GitHub Pages plus artifacts to Maven Central.

### Checkstyle baseline

`mvn checkstyle:checkstyle` applies the repository's `checkstyle.xml` (the plugin is configured under
`<build><plugins>` in `pom.xml`, not only under `<reporting>`). Measured on 2026-11-24 at version 1.8.0-SNAPSHOT
(`src/main` only) it reported 1010 violations; after issue #50 it reports **0**. Deliberate relaxations, each with a
comment in `checkstyle.xml`:

- `HiddenField` ignores constructor parameters and setters.
- `ThrowsCount` `max=4`: estimators declare `LockedException` / `NotReadyException` plus their package's domain
  exception(s); narrowing the `throws` clauses would be a breaking change.
- `ParameterNumber` `max=8`: `QuasiNewtonMultiOptimizer#lnsrch` is a literal Numerical Recipes port with 8 parameters.

Conventions that keep it at 0: magic numbers become `private static final` constants (shared ones live in the
package-private `*Constants` holders per package), parameters that would hide a field are named `newX`, and
interface/abstract method parameters carry no `final`.

### PMD baseline

`mvn pmd:pmd` (default rules, no custom ruleset, report-only: no `failOnViolation` gate and no `<build>` binding) needs
JDK 21: set `JAVA_HOME` to a JDK 21 (on macOS: `export JAVA_HOME=$(/usr/libexec/java_home -v 21)`). Measured on
2026-11-24 at version 1.8.0-SNAPSHOT (`src/main` only): 35 violations before the fixes of issue #40 (UselessParentheses
23, EmptyCatchBlock 11, UnnecessaryModifier 1), 0 after. Convention: intentionally empty catch blocks name the parameter
`ignored` (PMD's default `allowExceptionNameRegex` is `^(ignored|expected)$`) and keep an explanatory comment; no
suppressions are used.

### CPD baseline (copy/paste detection)

`mvn pmd:cpd` (configured under `<build><plugins>` in `pom.xml` with `minimumTokens=100`, report-only: no
`failOnViolation`; needs JDK 21) reported 35 duplicated blocks on 2026-11-24 at version 1.8.0-SNAPSHOT (`src/main`
only); issue #50 brought it to 0 by moving shared code into package-private base classes/helpers (for example
`LevenbergMarquardtSolver`, `ConfidenceRobustEstimator`, `ProgressiveRobustEstimator`, `ConjugateGradientHelper`,
`ToleranceBracketedSingleRootEstimator`, `FiniteDifferenceStep`) without any public API change. If duplication must stay
literal (a Numerical Recipes port), wrap it in `// CPD-OFF` / `// CPD-ON` with a rationale comment; none are used today.
Reordering members (public before private) can join two formerly separated duplicate runs; fix that with a shared
package-private helper (as issue #57 did with `Fitter#prepareFit`, `LevenbergMarquardtSolver#hold(int, double[], double)`
and `MultiOptimizer#requireAvailable`), not with `CPD-OFF`.

The three block Levenberg-Marquardt fitters share their state and operations through the package-private
`BlockLevenbergMarquardtSupport`. Their one-line delegating accessors would still form duplicate runs, so each fitter
orders the accessor groups differently (block structure, covariance, configuration, quality of the fit, and
adjustment with `hold`/`free`). Keep those orders when adding or moving accessors, and run `mvn pmd:cpd` afterwards.
`BlockLevenbergMarquardtGroupFitter` does not use that support class (it has its own
`BlockLevenbergMarquardtGroupSolver`), but it has the same accessors, so its accessor groups are ordered differently
from those of the other three; the same rule applies to it. `BlockCholeskyHelper` holds the Cholesky helpers shared by
both block solvers.

### SpotBugs baseline

`mvn clean compile spotbugs:spotbugs` (report-only: no `check` goal bound, no `failOnError`; needs JDK 21, set
`JAVA_HOME=$(/usr/libexec/java_home -v 21)` on macOS) reported 264 findings on 2026-11-24 at version 1.8.0-SNAPSHOT
(`src/main` only): CT_CONSTRUCTOR_THROW 118, EI_EXPOSE_REP 75, EI_EXPOSE_REP2 53, REC_CATCH_EXCEPTION 6,
DE_MIGHT_IGNORE 5, FE_FLOATING_POINT_EQUALITY 4, IM_AVERAGE_COMPUTATION_COULD_OVERFLOW 2,
AT_STALE_THREAD_WRITE_OF_PRIMITIVE 1. Issue #41 fixed the real bug (`BaseInterpolator` uses `>>>` for the binary search
midpoint) and excluded the rest through `spotbugs-exclude.xml` (configured on the plugin in `pom.xml`), each entry with
a rationale comment. The design-level types (`CT_CONSTRUCTOR_THROW`, `EI_EXPOSE_REP`, `EI_EXPOSE_REP2`) are excluded
project-wide on purpose, so **new classes are not checked for these three bug types**: review constructor validation
and array/matrix sharing by hand when adding classes. Everything else (the Numerical Recipes exact comparisons, the
"failed subset yields no solution" catch blocks and `RobustEstimator`'s `AT_STALE_THREAD_WRITE_OF_PRIMITIVE`) is
scoped to the reviewed class *and* method, so new occurrences elsewhere are still reported. Robust estimators
and their listeners are single-threaded by contract (documented in their Javadoc), so no `volatile` fields are added
for configuration state. Result: 0 unfiltered findings (still 0 after issue #50; the `REC_CATCH_EXCEPTION`/`DE_MIGHT_IGNORE` entry now targets
`InnerPolynomialListener#estimatePreliminarSolutions`). No `@SuppressFBWarnings` annotations are used. Shared base classes
added in #50 are likewise not checked for the project-wide-excluded types above, so review them by hand.

### Test-source Checkstyle and Mockito (issue #57)

- Surefire runs with `-javaagent:${org.mockito:mockito-core:jar} -Xshare:off` (the jar path comes from
  `maven-dependency-plugin:properties` at `initialize`) so Mockito's inline mock maker is loaded explicitly on JDK 21.
  `pom.xml` declares an empty `<argLine>` property so JaCoCo's `@{argLine}` keeps working. Mockito is
  `mockito-core` + `mockito-junit-jupiter` 5.25.0, test scope.
- `checkstyle-test.xml` checks `src/test/java` through the report-only execution `checkstyle-test` of
  `maven-checkstyle-plugin`: `mvn checkstyle:checkstyle@checkstyle-test` (output `target/checkstyle-test-result.xml`).
  It enforces member order, `FinalParameters`, Javadoc on every test type/method/field, no `System.out`/`%n`, no AssertJ,
  the test-method name pattern `^[a-z][a-zA-Z0-9]*_when[A-Z][a-zA-Z0-9]*_[a-z][a-zA-Z0-9]*$` (via `MatchXpath`), and
  `MagicNumber` (ignoring -1, 0, 1, 2). A `SuppressionXpathSingleFilter` exempts worked-example data: numbers inside
  array initializers, constructor arguments, array subscripts, `setElementAt*`/`getElementAt*` positions and
  arithmetic expressions.
- `checkstyle.xml` also gained `FinalParameters` and `OverloadMethodsDeclarationOrder`.
- Baselines measured on 2026-12-14 after issue #57 (version 1.8.0-SNAPSHOT): Checkstyle main 0, Checkstyle test 0
  (3848 before), PMD 0, CPD 0, SpotBugs 0; 2295 tests; coverage 94.98% line / 87.32% branch with all tests seeded
  (93.21% / 84.0% at issue #50). No `// CPD-OFF` regions are used.

## Code conventions

Full rules live in `.claude/skills/iru-java-code-one-task/reference/` (`mandatory-rules.md`, `code-style.md`,
`class-member-ordering.md`, `testing.md`, `javadoc.md`). Summary:

- **Member order**: public, then protected, package-private and private; constants and fields first, then constructors,
  then methods, nested types last; overloads contiguous. Checkstyle enforces `DeclarationOrder`,
  `OverloadMethodsDeclarationOrder` and `InnerTypeLast`, but **not** the visibility order of methods, so keep it by hand.
- **Type inference**: initialised locals are `final var` (type witnesses such as `new Foo<Bar>(...)` when needed;
  non-reassigned `var` is `final`). Allowed exceptions: no initialiser, a `null` initialiser, a lambda/method-reference
  target, and a numeric width that matters (`long`/`float`/`double` from `int` arithmetic).
- **Parameters** are `final` (not on interface/abstract methods); old `switch` statements become `switch` expressions;
  no `System.out`/`System.err`.
- **Tests**: names are `method_whenCondition_expectedResult` (`constructor_...` for constructors), one behaviour per
  test (no `testGetSetX`); every test class, method, field and constant has Javadoc. Sizes, counts, tolerances, seeds
  and other expected values are named `private static final` constants; worked-example data (polynomial coefficients,
  expected arrays, matrix fixtures, formula coefficients) stays literal. Exception assertions name the documented type:
  when a Mockito `useConstructor` mock wraps it, assert `MockitoException` and check its root cause.
- **Randomised tests are deterministic**: every `UniformRandomizer`/`GaussianRandomizer`/`Random` in tests is seeded
  from the class's `private static final long SEED` (`new UniformRandomizer(new Random(SEED))`; a second stream uses
  `SEED + 1`). Create it once per test method, before any loop, and pass it to helpers: re-creating a seeded
  randomizer inside a loop or helper replays the same values. Results whose magnitude varies widely are compared with a
  tolerance relative to the expected value, not a fixed absolute one.
- **Mockito** for collaborators and callbacks (progress/iteration/start-end listeners). Function evaluators stay real
  lambdas, method references or classes, since they define the mathematics. Abstract classes are tested through
  `mock(X.class, withSettings().useConstructor(...).defaultAnswer(CALLS_REAL_METHODS))`.
- **One `*Test` per public type** (interfaces excepted).

## Architecture

### Package map (`com.irurueta.numerical.*`)

- **root package** — shared abstractions used across the whole library: function evaluator listener interfaces
  (`SingleDimensionFunctionEvaluatorListener`, `MultiDimensionFunctionEvaluatorListener`,
  `MultiVariateFunctionEvaluatorListener`), numerical derivative/gradient/Jacobian estimators (plain, symmetric,
  Savitzky-Golay), polynomial evaluators, and the common exception hierarchy.
- **`roots`** — single-variable root finders (bisection, false position, secant, Newton-Raphson, safe Newton-Raphson,
  Brent, Ridder) plus closed-form polynomial root estimators for 1st/2nd/3rd degree and a general
  `LaguerrePolynomialRootsEstimator`.
- **`optimization`** — single-variable bracketing optimizers (golden section, Brent, derivative Brent) and
  multi-variable optimizers (Powell, conjugate gradient with/without derivatives, quasi-Newton, simplex/Nelder-Mead).
- **`integration`** — quadrature-based numerical integrators. Organized as a matrix of {quadrature rule} x
  {integration method}: quadrature rules (trapezoidal, mid-point, exponential mid-point, upper/lower square-root
  mid-point, double-exponential) each combined with an integration driver (plain quadrature, Simpson, Romberg).
  Every rule/integrator has a scalar variant and a `Matrix*` variant that integrates matrix-valued functions.
- **`interpolation`** — 1D/2D interpolators (linear, cubic spline, bicubic spline, barycentric rational, polynomial,
  rational, Shepard, Kriging) and radial basis functions (Gaussian, multiquadric, inverse multiquadric, thin-plate).
  Keyframe interpolators (step, linear, cubic Hermite, cubic Bezier, slerp) for animation tracks form a separate immutable
  hierarchy under `KeyframeInterpolator`, not `BaseInterpolator`.
- **`polynomials`** — the core `Polynomial` value type (arithmetic, roots, derivatives, integrals).
- **`polynomials/estimators`** — fits polynomials to data. Split into a plain least-squares estimator
  (`LMSEPolynomialEstimator`, with a weighted variant) and a robust-estimator family
  (`RANSAC`/`LMedS`/`MSAC`/`PROSAC`/`PROMedS` `PolynomialRobustEstimator` subclasses) that reuses the generic
  robust-estimation framework from the `robust` package. Evaluations fed to these estimators are typed via
  `PolynomialEvaluation` subclasses (direct value, derivative, integral, integral-over-interval).
- **`robust`** — the generic, domain-agnostic robust-estimation framework (RANSAC, LMedS, MSAC, PROSAC, PROMedS)
  built around `RobustEstimator<T>` + a listener interface per algorithm; other packages (e.g.
  `polynomials/estimators`) specialize it rather than reimplementing sampling/consensus logic. Includes subset
  selection utilities (`SubsetSelector`, `FastRandomSubsetSelector`) shared by all these estimators.
- **`fitting`** — non-linear/linear curve/surface fitting: Levenberg-Marquardt fitters (single-dimension,
  multi-dimension, multi-variate) and linear fitters (plain and SVD-based), plus a simple straight-line fitter.
  `BlockLevenbergMarquardtSingleDimensionFitter`, `BlockLevenbergMarquardtMultiDimensionFitter` and
  `BlockLevenbergMarquardtMultiVariateFitter` are their block-sparse (Schur complement) variants for parameters
  split into common ones and independent blocks. `BlockLevenbergMarquardtGroupFitter` is the variant where each sample
  uses only some of the common parameters and the samples are read on demand by groups of blocks.
- **`signal/processing`** — `KalmanFilter`, 1D convolution (`Convolver1D`), and measurement noise covariance
  estimation.

### Common patterns to know before editing

- **Listener-based function evaluation**: algorithms don't take lambdas/functional callbacks in most APIs (this
  predates widespread lambda usage in the codebase); instead they take a `*FunctionEvaluatorListener` or
  `*EvaluatorListener` instance whose `evaluate(...)` method may throw a checked `EvaluationException`. When adding
  a new algorithm, follow this same listener pattern rather than introducing `java.util.function` interfaces.
- **Estimator lifecycle**: most estimator/fitter classes share a `NotReadyException` / `LockedException` /
  `isReady()` / `isLocked()` protocol — they refuse to run until required inputs are set, and refuse to mutate state
  while an estimation is in progress (some robust estimators use a `volatile boolean locked` guard for thread-safety
  during long-running estimations with progress callbacks).
- **Exception hierarchy is per-package**: each package defines its own root exception (e.g. `FittingException`,
  `IntegrationException`, `InterpolationException`, `PolynomialsException`, `RootEstimationException`,
  `OptimizationException`, `SubsetSelectorException`) rather than sharing one generic exception type — match this
  when adding new failure modes.
- **Naming mirrors the algorithm/method**: class names directly encode the numerical method plus what it operates on
  (e.g. `SimpsonInfinityMidPointQuadratureMatrixIntegrator`, `RombergTrapezoidalQuadratureIntegrator`). When adding a
  new combination (e.g. a new quadrature rule x integration method pair), follow the existing `{Method}{Rule}{Scalar|
  Matrix}Integrator` naming convention rather than inventing a new scheme.
- **Package-info + Javadoc are enforced**: Checkstyle's `JavadocPackage` module requires a `package-info.java` in
  every package, and Javadoc coverage (including private members, per the `maven-javadoc-plugin` `<show>private`
  config) is checked as part of the site build.

## irurueta dependencies

This library belongs to the `com.irurueta` family, so the source code of its irurueta dependencies must be taken into
account: reuse what already exists there instead of reimplementing it.

- Before implementing an algorithm, data structure or utility, search the sources of the declared irurueta
  dependencies for an existing implementation.
- When one covers the need, reuse it (call it, extend it) instead of reimplementing it here.
- Adding a new irurueta dependency (or any other) is a decision to raise with the user, consistent with "no new
  runtime dependency" in `.claude/skills/iru-java-code-one-task/reference/code-style.md`.

The sources are published on Maven Central as `<artifactId>-<version>-sources.jar`, next to each binary, under group
`com.irurueta`. SNAPSHOT versions (binaries and sources) come instead from the Central Portal Snapshots repository
declared in `pom.xml`, and their file names may carry a timestamp. Download them for the exact versions declared in
`pom.xml`; they land in
`~/.m2/repository/com/irurueta/<artifactId>/<version>/` and can be read without extracting them:

```bash
mvn dependency:resolve-sources -DincludeGroupIds=com.irurueta
unzip -l ~/.m2/repository/com/irurueta/<artifactId>/<version>/<artifactId>-<version>-sources.jar
unzip -p ~/.m2/repository/com/irurueta/<artifactId>/<version>/<artifactId>-<version>-sources.jar <path>
```

Current irurueta dependencies (keep in sync with `pom.xml` when one is added, removed, upgraded or rescoped):

- `com.irurueta:irurueta-algebra` 1.8.0-SNAPSHOT, compile: `Matrix`, `Complex`, `Utils`/`ArrayUtils`, decompositions
  (`LUDecomposer`, `SingularValueDecomposer`, ...) and linear solvers (`GaussJordanElimination`).
- `com.irurueta:irurueta-statistics` 1.5.0-SNAPSHOT, compile: distributions (`NormalDist`, `ChiSqDist`,
  `MultivariateNormalDist`), `Gamma`, randomizers (`UniformRandomizer`, `GaussianRandomizer`; used by
  `FastRandomSubsetSelector` and by tests).
- `com.irurueta:irurueta-sorting` 1.5.0-SNAPSHOT, compile: `Sorter` (sorting, median/selection).
- Note: algebra 1.8.0-SNAPSHOT needs statistics 1.5.0-SNAPSHOT (it uses `Copyable`), so upgrade both together, while
  sorting 1.5.0-SNAPSHOT uses statistics only in its own tests, so its version is independent.
