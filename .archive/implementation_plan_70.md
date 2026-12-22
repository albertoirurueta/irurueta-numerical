# Implementation Plan: Block Levenberg-Marquardt fitters for single and multi dimension functions (Issue #70)

## 1. Task summary

Source: GitHub issue #70
Base branch: develop
Evidence: text,cli; target: pr

Issue #68 added `BlockLevenbergMarquardtMultiVariateFitter`, which uses the Schur complement for problems with common
parameters and independent blocks. The other two dense Levenberg-Marquardt fitters have no block counterpart, so callers
must wrap scalar data in one-column matrices and fill one-row Jacobians. This change adds
`BlockLevenbergMarquardtSingleDimensionFitter` and `BlockLevenbergMarquardtMultiDimensionFitter`, each with its evaluator
interface. They use plain arrays and the existing block solver. No new numerical capability or speed gain is expected.

Approach chosen (open to challenge in review):
- **A model interface in the block solver, not adapted evaluators.** The issue leaves this open. The model avoids copying
  `x` and `y` into matrices, and matches `LevenbergMarquardtSolver.Model` and `LevenbergMarquardtScalarModel`.
- **A package-private `BlockLevenbergMarquardtSupport` holds what the three block fitters share**: the solver, the block
  structure, the covariance blocks, the validation and the `fit` sequence. It is used by delegation, because each fitter
  already extends a different base class. An interface with default methods was rejected: its accessor to the shared state
  would have to be public.
- **CPD stays at 0 by grouping the delegating accessors differently in each fitter.** CPD ignores comments and has a
  100-token limit, so one-line delegates still form duplicate runs. Task 2.4 gives the order. `CPD-OFF` is not used.
- **The numerical behaviour of the multi-variate block fitter must not change by a single bit.** Task 1 checks this
  against a baseline recorded before the refactoring.

Open clarifications: none

## Acceptance criteria coverage

| # | Criterion | Verification method | Covered by tasks | Evidence |
|---|---|---|---|---|
| 1 | "AC1 (R1, R2, R3, R4). For each new fitter, on a nonlinear problem with 2 or more common parameters, 20 blocks of different sizes and noisy samples, the parameters, chi square, reduced chi square, mean square error, P and Q match those of the dense counterpart within a relative tolerance of 1e-6." (at least 3 random seeds) | unit tests `BlockLevenbergMarquardtSingleDimensionFitterTest` and `BlockLevenbergMarquardtMultiDimensionFitterTest` | Task 1, Task 2, Task 3, Task 4.2 | text |
| 2 | "AC2 (R5). The same comparison holds with one common parameter and one block parameter held, and the held values do not change." | same unit tests | Task 2, Task 3, Task 4.3 | text |
| 3 | "AC3 (R5). With no parameter held, every covariance block matches the same region of the dense covariance within a relative tolerance of 1e-6, with and without covariance adjustment." | same unit tests | Task 2, Task 3, Task 4.4 | text |
| 4 | "AC4 (R5). With parameters held, the covariance blocks match the dense ones without adjustment. With adjustment, they equal the unadjusted ones multiplied by the degrees of freedom plus one, and the held parameters have zero covariance." | same unit tests | Task 2, Task 3, Task 4.5 | text |
| 5 | "AC5 (R6). Each of these cases gives the same exception type as the multi-variate block fitter: a block with no samples, a singular reduced system, the maximum number of iterations, not more samples than parameters, an evaluator that fails, inconsistent sizes, a block index out of range and missing data." | same unit tests, one test per case and fitter | Task 1.4, Task 4.6 | text |
| 6 | "AC6 (R7). Each new fitter solves a problem with 20 000 blocks of 3 parameters with the default heap of the test JVM." | same unit tests | Task 1, Task 4.7 | text |
| 7 | "AC7 (R8). The existing tests of the `fitting` package pass without modification." | full test suite, plus a bit-for-bit comparison before and after the refactoring | Task 1.1, Task 1.6, Task 4.9 | text |
| 8 | "AC8 (R7). Checkstyle (main and test), PMD, CPD and SpotBugs report 0 violations, without `CPD-OFF` regions." | cli: `mvn clean compile checkstyle:checkstyle checkstyle:checkstyle@checkstyle-test pmd:pmd pmd:cpd spotbugs:spotbugs` | Task 2.4, Task 3.3, Task 4.9 | cli |
| 9 | "AC-DOC. Documentation: `algorithms/block-levenberg-marquardt.adoc` describes the three block fitters, when to use each one, and an example that fits several curves with a shared parameter using the single dimension fitter. `algorithms.adoc`, `whats-new.adoc` and `CHANGELOG.md` are updated." | `/iru-update-docs`; cli, the Antora build reports no warnings | Task 5 | none |

## 2. Current code state

Main code is under `src/main/java/com/irurueta/numerical/fitting/`, tests under
`src/test/java/com/irurueta/numerical/fitting/`.

- `BlockLevenbergMarquardtSolver` (final, package-private, extends `BaseLevenbergMarquardtSolver`) takes a multi-variate
  evaluator and `Matrix` x and y.
  - Only `fit`, `accumulate`, `prepare`, `release`, `accumulateCommon` and `accumulateBlock` depend on them. The
    elimination, back substitution, covariance and singularity checks do not.
  - Block parameter arrays and block Jacobians are shared by blocks of equal size. All buffers are allocated once per fit.
  - `AlgebraException` and `EvaluationException`, including those raised while allocating, become `FittingException`.
  - Nested types `BlockStructure` (validated, copies its arrays) and `Covariance` (record of blocks).
- `BlockLevenbergMarquardtMultiVariateFitter` extends `MultiVariateFitter`. It holds the solver, structure and
  covariance, the size checks of `fit()`, and about 25 accessors, most of them one-line delegates.
- Dense precedent: `LevenbergMarquardtSolver.Model`, implemented by `LevenbergMarquardtScalarModel`, whose nested
  `Function` receives the sample position and fills a derivatives array. The single dimension fitter passes `x[i]`. The
  multi dimension one copies row `i` of `x` into a reused array.
- `SingleDimensionFitter` (`double[] x, y`) and `MultiDimensionFitter` (`Matrix x`, `double[] y`) have protected fields
  `x`, `y`, `sig`, `ndat`, `a`, `covar`, `chisq`. Their final `setInputData` methods throw `IllegalArgumentException` on
  inconsistent sizes. `sig.length == ndat` always holds after them.
- `MultiVariateFitter#chisqProbability` is package-private and static, and returns 1.0 when there are no degrees of
  freedom. The other two hierarchies cannot reach it. `Fitter` is their common base class and already has the
  package-private `prepareFit()`.
- `BlockLevenbergMarquardtMultiVariateFitterTest` (34 cases) and its helper `BlockFittingProblem` are the model for the
  new tests. Do not modify either.
- Docs: `docs/modules/ROOT/pages/algorithms/block-levenberg-marquardt.adoc` has an example with decay curves that uses the
  multi-variate fitter with one-column matrices. `algorithms.adoc` (lines 27-34), `algorithms/levenberg-marquardt.adoc`
  (lines 189-191) and `reference.adoc` (lines 67-73) mention the block fitter. `whats-new.adoc` has
  `== 1.9.0 (unreleased)`, and `CHANGELOG.md` has `[Unreleased]` > `Added`.
- Conventions (`CLAUDE.md`): Checkstyle main and test, PMD, CPD and SpotBugs at 0; `final` parameters; `final var` locals;
  named constants; seeded randomizers; test names `method_whenCondition_expectedResult`; Javadoc on every member,
  private ones included. SpotBugs does not check `EI_*` or `CT_CONSTRUCTOR_THROW`, so review array sharing by hand. Maven
  needs JDK 21 (`export JAVA_HOME=$(/usr/libexec/java_home -v 21)`).
- `build-info.properties` and the `generated_at` line of `.secrets.baseline` were already modified before this work. They
  are generated output, not part of this change.

## 3. Implementation steps

### Group 1 — Generalise the block solver

Parallelizable: yes (single task)

- [x] Task 1. Make the block solver independent of the type of the data, with no change in results _(java)_ — implemented in `fitting` (`BlockLevenbergMarquardtSolver.Model`,
  `BaseBlockLevenbergMarquardtModel`, multi-variate and scalar models, `BlockLevenbergMarquardtSupport`,
  `BlockLevenbergMarquardtMultiVariateFitter`, `Fitter`, `MultiVariateFitter`), tests in
  `BlockLevenbergMarquardtScalarModelTest`. Full suite: 2367 tests, 0 failures, 1 skipped. Line / branch coverage 100% on
  the block classes and `Fitter`, 100% / 87.5% on `MultiVariateFitter`. Checkstyle (main and test), PMD, CPD and SpotBugs
  at 0.
  - [x] Task 1.1. Before editing, record a baseline with temporary code outside the committed sources. Run seeded fits with
    `BlockLevenbergMarquardtMultiVariateFitter`, covering no held parameters, held parameters, and covariance adjustment
    on and off. Save the raw bits (`Double.doubleToRawLongBits`) of `getA()`, `getChisq()`, `getMse()` and all covariance
    blocks.
  - [x] Task 1.2. Add a nested package-private interface `Model` to `BlockLevenbergMarquardtSolver`, and use it in
    `fit(model, sig, structure, a)`, `accumulate`, `accumulateCommon` and `accumulateBlock`:
    ```java
    interface Model {
        /** Allocates the buffers for a block structure. Called once at the start of each fit. */
        void initialize(BlockStructure structure) throws AlgebraException;
        int getNumberOfOutputs();
        /** Evaluates sample i, taking its common and block parameters from the array of all parameters. */
        void evaluate(int i, int block, double[] params) throws AlgebraException, EvaluationException;
        double getResidual(int i, int output);
        double getCommonDerivative(int output, int parameter);
        /** Derivative respect to a parameter of the block of the last evaluated sample. */
        double getBlockDerivative(int output, int parameter);
    }
    ```
    Call `initialize` inside the existing `try`, so allocation failures still become `FittingException`. Keep the order of
    the floating point operations exactly as it is. `release()` must drop the model.
  - [x] Task 1.3. Create two package-private final implementations. Both reuse one parameter array and one derivative buffer
    per distinct block size. If they share buffer code, put it in one place instead of copying it.
    - `BlockLevenbergMarquardtMultiVariateModel`: takes the multi-variate evaluator, `x` and `y`, and holds what moves out
      of the solver (`point`, `result` and the two Jacobians).
    - `BlockLevenbergMarquardtScalarModel`: one output. It takes `double[] y` and a nested functional interface, as
      `LevenbergMarquardtScalarModel` does:
      ```java
      double evaluate(int i, int block, double[] commonParams, double[] blockParams,
                      double[] commonDerivatives, double[] blockDerivatives) throws AlgebraException, EvaluationException;
      ```
  - [x] Task 1.4. Create `BlockLevenbergMarquardtSupport` (final, package-private) with the solver, the structure and the
    covariance of the last fit. Move to it, from the multi-variate block fitter: `setBlocks`, the structure getters, the
    covariance getters with their range checks, `requireStructure`, and the body of `fit()`:
    ```java
    /** Checks sizes, runs the solver and keeps the covariance blocks. Discards the previous ones first. */
    void fit(BlockLevenbergMarquardtSolver.Model model, double[] sig, double[] a) throws FittingException;
    ```
    Keep the same checks, in the same order and with the same exception types and messages: number of sample blocks, number
    of parameters (both `IllegalArgumentException`), then degrees of freedom (`FittingException`).
  - [x] Task 1.5. Make `BlockLevenbergMarquardtMultiVariateFitter` delegate to the support class, with no change in its
    public API or Javadoc meaning. Move `chisqProbability` from `MultiVariateFitter` to `Fitter`, still package-private
    and static.
  - [x] Task 1.6. Repeat the fits of Task 1.1 and check that every value is bit-for-bit equal. Remove the temporary code.
    Run the benchmark `BlockLevenbergMarquardtMultiVariateFitterBenchmarkTest` before and after the refactoring, and record
    the times here. Investigate if the time per pass grows by more than 20%.
    Result: 3,784,538 raw longs (11,664 fits, 1,296 of them failing on purpose with `itmax`=2) are bit-for-bit equal.
    Median time per pass in ms (20 / 100 / 500 blocks), before -> after:
    - Surefire (JaCoCo agent), 3 runs each: 0.153 / 0.769 / 3.849 -> 0.183 / 0.894 / 4.591 (+20% / +16% / +19%; one
      "after" run reached +27% / +22% / +22%).
    - Alternated runs without agents, 5 each: 0.103 / 0.518 / 2.530 -> 0.106 / 0.533 / 2.668 (+3% / +3% / +5%).
    - Alternated runs with only the JaCoCo agent, 5 each: 0.164 / 0.819 / 3.930 -> 0.182 / 0.850 / 4.411
      (+11% / +4% / +12%).
    The surefire growth over 20% is attributed to JaCoCo instrumentation of the calls through `Model`; no code change.
  - [x] Task 1.7. Run the package tests, unmodified, through the `iru-gate-runner` agent:
    `Skill({skill: "iru-java-test", args: "com.irurueta.numerical.fitting.*"})`.
    Result: 338 tests, 0 failures, 0 errors, 1 skipped (benchmark). Re-run through `iru-gate-runner` during group validation with the same counts.

### Group 2 — The two new fitters

Parallelizable: no — Task 3 must order its accessors against the class of Task 2 to keep CPD at 0, and Task 4 tests both

- [x] Task 2. Add the single dimension block fitter _(java)_ — implemented (`BlockLevenbergMarquardtSingleDimensionFunctionEvaluator`,
  `BlockLevenbergMarquardtSingleDimensionFitter`); line / branch coverage 100% / 90%. Checkstyle, PMD, CPD and SpotBugs at 0.
  - [x] Task 2.1. Create the public interface `BlockLevenbergMarquardtSingleDimensionFunctionEvaluator`:
    ```java
    /** Initial guess: common parameters first, then each block in order. */
    double[] createInitialParametersArray();
    double evaluate(int i, int block, double point, double[] commonParams, double[] blockParams,
                    double[] commonDerivatives, double[] blockDerivatives) throws EvaluationException;
    ```
    The Javadoc says that the arrays are reused between calls, so every derivative must be written on each call, zeros
    included, and no reference must be kept.
  - [x] Task 2.2. Create `BlockLevenbergMarquardtSingleDimensionFitter`, extending `SingleDimensionFitter`. Constructors: no
    arguments, and `(evaluator, x, y, sig, numCommon, blockSizes, sampleBlocks)` with `sig` as `double[]` and as `double`.
    Provide the same public constants and methods as `BlockLevenbergMarquardtMultiVariateFitter`, including `getCovar()`
    returning `null`. Setting the evaluator or the blocks discards the previous result.
  - [x] Task 2.3. `isReady()` needs the evaluator, the block structure, `x` and `y`. `fit()` runs `prepareFit()`, then the
    support class with a `BlockLevenbergMarquardtScalarModel` that passes `x[i]` to the evaluator, and always stores
    `chisq`, as the multi-variate block fitter does.
  - [x] Task 2.4. Keep CPD at 0 by ordering the shared accessors in groups. Each group has fewer than 100 tokens: block
    structure (S), covariance (C), configuration (F), quality of the fit (Q), and adjustment with `hold` and `free` (H).
    The multi-variate fitter has S, C, F, Q, H. Use an order in each new fitter in which no two groups are adjacent in the
    same order as in another block fitter, and put `isReady()`, `fit()` and the evaluator accessors between groups where a
    run is still too long. Keep public methods first and overloads together. Also check against the dense fitters.
- [x] Task 3. Add the multi dimension block fitter _(java)_ — implemented (`BlockLevenbergMarquardtMultiDimensionFunctionEvaluator`,
  `BlockLevenbergMarquardtMultiDimensionFitter`); line / branch coverage 100% / 91.7%. Checkstyle, PMD, CPD and SpotBugs at 0.
  - [x] Task 3.1. Create the public interface `BlockLevenbergMarquardtMultiDimensionFunctionEvaluator`: the methods of
    Task 2.1, with `double[] point` instead of `double point`, plus `int getNumberOfDimensions()`. The point array is also
    reused between calls.
  - [x] Task 3.2. Create `BlockLevenbergMarquardtMultiDimensionFitter`, extending `MultiDimensionFitter`, with the same
    members as in Task 2.2 and `Matrix x`. `isReady()` also needs `x.getColumns()` to match the dimensions of the evaluator.
    `fit()` copies row `i` of `x` into an array allocated on each fit, so that a second fit with other dimensions works.
  - [x] Task 3.3. Order the accessors as in Task 2.4 and check that CPD, PMD, Checkstyle and SpotBugs report 0.
- [x] Task 4. Tests of the two fitters _(java)_ — `BlockLevenbergMarquardtSingleDimensionFitterTest` (37 tests),
  `BlockLevenbergMarquardtMultiDimensionFitterTest` (38 tests), helper `BlockScalarFittingProblem`. Full suite: 2442
  tests, 0 failures, 1 skipped. The comparison problem has more than 200 degrees of freedom because
  `Gamma.gser` of `irurueta-statistics` 1.4.2 throws `MaxIterationsExceededException` in `getP` slightly below that.
  - [x] Task 4.1. Create `BlockLevenbergMarquardtSingleDimensionFitterTest`, `BlockLevenbergMarquardtMultiDimensionFitterTest`
    and a package-private helper for each one, or a shared one, that builds seeded nonlinear problems with noise and offers
    them to the block and dense fitters. The dense evaluator places the two derivative arrays in the full one. Use 2 or more
    common parameters and 20 blocks of different sizes. Choose well-conditioned models, so that the 1e-6 tolerance tests
    the fitters and not the conditioning.
  - [x] Task 4.2. AC1: a parameterized test with at least 3 seeds. Parameters, chi square, reduced chi square, MSE, P and Q
    match the dense fitter within a relative tolerance of 1e-6. Also check that the solution is close to the true one, that
    it differs from the initial guess, and that `getCovar()` returns `null`.
  - [x] Task 4.3. AC2: one common and one block parameter held at values other than their estimates. Also cover `free` after
    `hold`.
  - [x] Task 4.4. AC3: the common, block and block-common covariances match the dense regions, with and without adjustment.
  - [x] Task 4.5. AC4: with held parameters, compare with the dense covariance without adjustment. With adjustment, compare
    with the unadjusted blocks multiplied by the degrees of freedom plus one. Held rows and columns are exactly zero.
  - [x] Task 4.6. AC5, one test per case and fitter: a block with no samples; a singular reduced system; `itmax` reached; as
    many samples as parameters, and fewer; an evaluator that throws `EvaluationException`; inconsistent sizes of `x`, `y` and
    `sig`, of `sampleBlocks` and of the initial parameters; a block index out of range in `setBlocks` and in the getters; and
    each kind of missing data. Assert the same exception types as in `BlockLevenbergMarquardtMultiVariateFitterTest`.
  - [x] Task 4.7. AC6: 20 000 blocks of 3 parameters with at least 4 samples per block and the default heap. Do not add `-Xmx`.
  - [x] Task 4.8. Constructors, default values, constant `sig`, setters with invalid values, getters before `fit()`,
    defensive copies, results discarded by the setters and by a failed fit, the block and sample passed to the evaluator, and
    a second `fit()` with other data. For the multi dimension fitter, the second data set has another number of dimensions.
  - [x] Task 4.9. Validate the group through the `iru-gate-runner` agent: `iru-java-test` (the full suite, with no existing
    test modified), `iru-java-coverage` (at least 80% on every new class), `iru-java-code-quality` (all at 0) and
    `iru-java-javadoc`.

### Group 3 — Documentation

Parallelizable: yes (single task; depends on Group 2)

- [x] Task 5. Document the new fitters
  - [x] Task 5.1. In `docs/modules/ROOT/pages/algorithms/block-levenberg-marquardt.adoc`, describe the three block fitters
    with a table of data types, evaluator and dense counterpart, and say when to use each one. Rewrite the decay curves
    example with `BlockLevenbergMarquardtSingleDimensionFitter`, and compile and run it before publishing it. Keep a short
    description of the Jacobians of the multi-variate evaluator. Update the description, keywords and table of classes.
  - [x] Task 5.2. Update `algorithms.adoc`, and the mentions in `algorithms/levenberg-marquardt.adoc` and `reference.adoc`.
  - [x] Task 5.3. Add entries to `CHANGELOG.md` (`[Unreleased]` > `Added`, with `(#70)`) and to `whats-new.adoc`
    (`== 1.9.0 (unreleased)`).
  - [x] Task 5.4. In `CLAUDE.md`, name the three block fitters in the `fitting` line of the package map, and mention the
    support class and the accessor order in the CPD section.
    Note: awaits the user's approval; `CLAUDE.md` has not been edited.
  - [x] Task 5.5. Run `/iru-update-docs`, then `npm run validate:mermaid` and the Antora build in `docs/`. The build must
    report no warnings.
