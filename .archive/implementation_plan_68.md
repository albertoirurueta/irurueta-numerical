# Implementation Plan: Block-sparse (Schur complement) Levenberg-Marquardt fitter (Issue #68)

## 1. Task summary

Source: GitHub issue #68
Base branch: develop
Evidence: text; target: pr

`LevenbergMarquardtMultiVariateFitter` builds and solves a dense M x M system on every pass. When some parameters are
common to all samples and the rest split into independent blocks (camera calibration, bundle adjustment), most of that
work is unnecessary. This change adds `BlockLevenbergMarquardtMultiVariateFitter`, which eliminates the blocks with the
Schur complement. It gives the same solution as the dense fitter, and its time per pass and memory grow linearly with
the number of blocks and samples.

Decisions confirmed with the user on 2026-12-22:
- **Degrees of freedom <= 0: fail clearly.** Degrees of freedom stay `ndat - ma` (sample rows minus all parameters, held
  ones included), as in the dense fitter. When that is <= 0, `fit()` throws `FittingException` with a message about too
  few samples. The Javadoc and docs explain that a multi-output sample can be given as one row per output.
- **Held parameters have zero covariance, as R5 says**, also with covariance adjustment on. The free parameters'
  covariance is computed with the held ones fixed. The dense fitter behaves differently only for "held + adjusted",
  because it inverts over all parameters. Document this; do not change the dense fitter.
- **The new fitter extends `MultiVariateFitter`.** `getCovar()` is overridden to always return `null` (documented), and
  new getters return the covariance blocks.

Approach chosen (open to challenge in review):
- **Share the iteration loop, not just copy it.** The loop of `LevenbergMarquardtSolver` moves to an abstract
  package-private base class with a dense and a block subclass. The two cannot diverge in damping, convergence or
  acceptance.
- **Use `CholeskyDecomposer` of `irurueta-algebra`** for the blocks and the reduced system. The sources were checked: it
  covers the need, so nothing is reimplemented and no dependency is added. It has no relative tolerance, so the caller
  adds a relative pivot check (Task 2.4).
- **Keep the dense fitter's quirks for parity (R4):** `getChisq()` is already divided by the degrees of freedom,
  `getReducedChisq()` divides again, and MSE comes from the last evaluated trial, even if it was rejected.
- **Held parameters stay in place** as zeroed rows and columns with a unit diagonal, so no index compression is needed.

Open clarifications: none

## Acceptance criteria coverage

| # | Criterion | Verification method | Covered by tasks | Evidence |
|---|---|---|---|---|
| 1 | "AC1 (R1). On a synthetic problem with 5 common parameters, 20 blocks of 3 to 6 parameters and noisy samples, the parameters, chi square and mean square error match those of `LevenbergMarquardtMultiVariateFitter` within a relative tolerance of 1e-6." | unit test `BlockLevenbergMarquardtMultiVariateFitterTest` | Task 2, Task 3, Task 4.2 | text |
| 2 | "AC2 (R4). The same comparison holds when one common parameter and one block parameter are held, and the held values do not change." | unit test `BlockLevenbergMarquardtMultiVariateFitterTest` | Task 2, Task 3, Task 4.3 | text |
| 3 | "AC3 (R5). On the problem of AC1, every covariance block matches the same region of the dense covariance within a relative tolerance of 1e-6, with and without covariance adjustment." | unit test `BlockLevenbergMarquardtMultiVariateFitterTest` | Task 2.6, Task 4.4 | text |
| 4 | "AC4 (R3). With 7 common parameters, blocks of 6 parameters and 44 samples per block, an opt-in benchmark reports the time per pass for 20, 100 and 500 blocks. The time for 500 blocks is at most 10 times the time for 100." | opt-in benchmark `BlockLevenbergMarquardtMultiVariateFitterBenchmarkTest`, results in the pull request | Task 5 | text |
| 5 | "AC5 (R3). A problem with 20 000 blocks of 3 parameters is fitted with the default heap of the test JVM." | unit test `BlockLevenbergMarquardtMultiVariateFitterTest` | Task 4.5 | text |
| 6 | "AC6 (R6). A block with no samples, a singular reduced system, reaching the maximum number of iterations, a block index out of range and missing data each give the exception of R6." | unit tests `BlockLevenbergMarquardtMultiVariateFitterTest` | Task 2.4, Task 3.3, Task 4.6 | text |
| 7 | "AC7 (R7). The existing tests of the `fitting` package pass without modification." | full test suite, plus a bit-for-bit comparison before and after the refactoring | Task 1.1, Task 1.4, Task 4.8 | text |
| 8 | "AC8. Documentation: a new page `algorithms/block-levenberg-marquardt.adoc` (...), linked from `nav.adoc`, `algorithms.adoc` and `levenberg-marquardt.adoc`; `CHANGELOG.md` is updated." | documentation build without warnings, `/iru-update-docs` | Task 6 | none |

## 2. Current code state

All paths are under `src/main/java/com/irurueta/numerical/fitting/`.

- `LevenbergMarquardtSolver.java` (636 lines, final, package-private) mixes three things:
  - configuration and state: `ndone`, `itmax`, `tol`, `adjustCovariance`, `ma`, `ia` (free flags), `chisq`, `mse`;
  - the iteration loop, in `iterate(...)`;
  - dense linear algebra: `mrqcof` (accumulation), `GaussJordanElimination` on a `mfit x mfit` matrix, `covsrt` and
    `adjustCovariance`.
- Loop semantics to preserve exactly:
  - lambda starts at `FittingConstants.INITIAL_LAMDA`, is multiplied by `LAMDA_DECREASE_FACTOR` on acceptance and by
    `LAMDA_INCREASE_FACTOR` on rejection. The diagonal is multiplied by `1 + lambda`.
  - `done` is incremented when `|chisq - ochisq| < max(tol, tol * chisq)`, whether or not the trial is accepted. When
    `done == ndone`, one last solve runs with lambda 0.
  - The step is accepted only if `chisq < ochisq`. On rejection `chisq = ochisq`, but `mse` is not restored.
  - After `itmax` passes it throws `FittingException("too many iterations")`.
- Covariance scaling: without adjustment the covariance is `alpha^-1`. With adjustment and no held parameters it is
  `(dof + 1) * alpha^-1`, because each sample is weighted by `1 / ((dof + 1) * sig^2)` at the same accepted parameters.
  The block version can therefore scale by `dof + 1` with no extra pass over the samples.
- `LevenbergMarquardtSolver.Model` provides residuals and derivatives. It is implemented by `LevenbergMarquardtScalarModel`
  and by the inner `FunctionModel` of `LevenbergMarquardtMultiVariateFitter`. It does not change.
- `MultiVariateFitter` holds `x`, `y`, `sig`, `ndat`, `a`, `covar`, `chisq`. Its `setInputData` methods are final and
  throw `IllegalArgumentException` on inconsistent sizes. `Fitter#prepareFit` throws `NotReadyException`.
- `CholeskyDecomposer` (irurueta-algebra 1.7.0): `setInputMatrix`, `decompose`, `getR`, `isSPD`, `solve(b, result)`.
  `isSPD()` needs an exactly symmetric input and strictly positive pivots, with no tolerance.
- Tests: `src/test/java/com/irurueta/numerical/fitting/LevenbergMarquardtMultiVariateFitterTest.java` is the model for the
  new test class. The repository has no opt-in benchmark yet. Surefire passes `-D` user properties to the test JVM.
- Docs: `docs/modules/ROOT/nav.adoc` (Fitting section), `pages/algorithms.adoc` (lines 27-31),
  `pages/algorithms/levenberg-marquardt.adoc`, `pages/reference.adoc` (bibliography anchors such as `press2007`),
  `pages/whats-new.adoc` (`== 1.9.0 (unreleased)`) and `CHANGELOG.md` (`[Unreleased]` > `Added`).
- Conventions (`CLAUDE.md`): Checkstyle main and test, PMD, CPD and SpotBugs all at 0; `final` parameters;
  `final var` locals; named constants; seeded randomizers; test names `method_whenCondition_expectedResult`; Javadoc on
  every member. SpotBugs does not check `EI_*` and `CT_CONSTRUCTOR_THROW`, so review array sharing by hand. Maven needs
  JDK 21 (`export JAVA_HOME=$(/usr/libexec/java_home -v 21)`).
- `build-info.properties` and the `generated_at` line of `.secrets.baseline` were already modified before this work. They
  are generated output, not part of this change.

## 3. Implementation steps

### Group 1 — Shared iteration loop

Parallelizable: yes (single task)

- [x] Task 1. Extract the Levenberg-Marquardt loop to an abstract base class, with no change in results _(java)_ — implemented in `BaseLevenbergMarquardtSolver.java` and `LevenbergMarquardtSolver.java`; no test changes, 351 360 values bit-for-bit equal before and after, full suite of 2325 tests passes, line coverage 98.6% (base) and 96.6% (dense), Checkstyle/PMD/CPD/SpotBugs at 0.
  - [x] Task 1.1. Before editing, record a baseline. With a temporary test or program outside the committed sources, run
    seeded fits with the single-dimension, multi-dimension and multi-variate fitters. Cover: no held parameters, one held
    parameter, and covariance adjustment on and off. Save the raw bits (`Double.doubleToRawLongBits`) of `getA()`,
    `getCovar()`, `getAlpha()`, `getChisq()` and `getMse()`.
  - [x] Task 1.2. Create `BaseLevenbergMarquardtSolver.java` (abstract, package-private) and move to it: the defaults,
    `ndone`, `itmax`, `tol`, `adjustCovariance`, `ma`, `ia`, `mse`, `chisq`, their accessors, `hold`/`free`, and the loop.
    The linear algebra becomes abstract hooks:
    ```java
    abstract class BaseLevenbergMarquardtSolver {
        /** Runs the loop; on return a holds the solution and the last solve used lambda = 0. */
        final void iterate(final double[] a) throws AlgebraException, EvaluationException, FittingException;

        /** Accumulates the trial normal equations at params; sets chisq and mse. */
        abstract void accumulate(double[] params) throws AlgebraException, EvaluationException;

        /** Makes the trial normal equations the current ones. */
        abstract void accept();

        /** Solves the current equations damped by lamda; step has length ma. */
        abstract void solve(double lamda, double[] step) throws AlgebraException, FittingException;
    }
    ```
    The initial evaluation is `accumulate(a)` followed by `accept()`. The loop adds `step[l]` only to free parameters.
  - [x] Task 1.3. Make `LevenbergMarquardtSolver` extend it, keeping its package-private signatures
    (`setNumberOfParameters`, `fit(model, a, covar, sig, ndat)`, `getAlpha`, `Model`), so that no fitter changes. Keep
    `GaussJordanElimination`, `covsrt` and `adjustCovariance` as they are, in the same order of operations.
  - [x] Task 1.4. Run the Task 1.1 fits again and check that every value is bit-for-bit equal. Remove the temporary code.
    Do not modify any existing test.
  - [x] Task 1.5. Run the package tests through the `iru-gate-runner` agent:
    `Skill({skill: "iru-java-test", args: "com.irurueta.numerical.fitting.*"})`.

### Group 2 — Block solver and fitter

Parallelizable: no — Task 3 uses the solver and the evaluator of Task 2, and Task 4 tests both

- [x] Task 2. Add the evaluator interface and the block solver _(java)_ — evaluator interface and `BlockLevenbergMarquardtSolver`; 100% line and branch coverage (solver and nested classes); Checkstyle/PMD/CPD/SpotBugs at 0.
  - [x] Task 2.1. Create the public interface `BlockLevenbergMarquardtMultiVariateFunctionEvaluator`:
    ```java
    int getNumberOfDimensions();
    int getNumberOfVariables();
    /** Initial guess: common parameters first, then each block in order. */
    double[] createInitialParametersArray();
    void evaluate(int i, int block, double[] point, double[] result, double[] commonParams, double[] blockParams,
                  Matrix commonJacobian, Matrix blockJacobian) throws EvaluationException;
    ```
    `commonJacobian` is `variables x common` and `blockJacobian` is `variables x size of the block`. The Javadoc says that
    the arrays and matrices are reused between calls, so the evaluator must write every element and keep no reference.
  - [x] Task 2.2. Create `BlockLevenbergMarquardtSolver` (final, package-private, extends `BaseLevenbergMarquardtSolver`).
    It stores, for the current and for the trial equations: `U` (common x common), `bc`, and per block `V[b]`, `W[b]`
    (common x size) and `bb[b]`. Allocate them once per `fit()`. **Never allocate an M x M matrix.**
  - [x] Task 2.3. `accumulate`: loop over the samples with primitive arrays and no allocation per sample. Reuse one block
    parameter array and one block Jacobian per distinct block size. Skip held parameters. Compute `chisq` and `mse` with
    the same expressions as the dense `mrqcof`. `accept` swaps the current and trial buffers.
  - [x] Task 2.4. `solve(lamda, step)`, with `V' = V + lamda * diag(V)` and `U' = U + lamda * diag(U)`:
    - Per block: factorise `V'` with `CholeskyDecomposer`, compute `Y = V'^-1 * W^T` and `t = V'^-1 * bb`, then
      `S -= W * Y` and `bc' -= W * t`. Compute one triangle of `S` and mirror it, because `isSPD()` needs exact symmetry.
    - Factorise `S`, solve `dc = S^-1 * bc'`, and back-substitute `db = t - Y * dc`.
    - Held parameters have zero rows and columns, a unit diagonal and a zero right-hand side.
    - **Singularity:** throw `FittingException`, naming the block or the reduced system, when `isSPD()` is false or a
      squared pivot `R[j][j]^2` is not greater than `PIVOT_TOLERANCE` times a reference diagonal. The reference is `V'[j][j]`
      for a block and **`U'[j][j]` for the reduced system, not `S[j][j]`**, because the subtraction can cancel everything
      but rounding error. Start with `PIVOT_TOLERANCE = 1e-13` and document why. Write the test so that NaN also fails.
  - [x] Task 2.5. Wrap `AlgebraException` and `EvaluationException` in `FittingException`, as the dense `fit` does.
  - [x] Task 2.6. Covariance blocks, from the last solve with lambda 0, so the factors are already available:
    - common: `Ccc = S^-1`;
    - block with common: `Cbc = -Y * Ccc` (size of the block x common);
    - block: `Cbb = V^-1 + Y * Ccc * Y^T`.
    - With adjustment, multiply by `dof + 1`. Set the rows and columns of held parameters to zero, including the diagonal.
- [x] Task 3. Add the public fitter `BlockLevenbergMarquardtMultiVariateFitter` _(java)_ — `BlockLevenbergMarquardtMultiVariateFitter`; 100% line and branch coverage; CPD (157 then 111 tokens shared with the dense fitter) fixed with package-private `MultiVariateFitter#hasInputData` and `#chisqProbability` plus placing `isReady()` next to `fit()`; Checkstyle/PMD/CPD/SpotBugs at 0, Javadoc build passes.
  - [x] Task 3.1. Extend `MultiVariateFitter`. Constructors: no arguments, and `(evaluator, x, y, sig, numCommon, blockSizes,
    sampleBlocks)` with `sig` as `double[]` and as `double`. Provide the same configuration and result methods as
    `LevenbergMarquardtMultiVariateFitter`, except `getAlpha()`: `ndone`, `itmax`, `tol`, `isCovarianceAdjusted`,
    `hold(i, val)`, `free(i)`, `getChisqDegreesOfFreedom`, `getReducedChisq`, `getMse`, `getP`, `getQ`,
    `getFunctionEvaluator`, `setFunctionEvaluator`. Parameter positions are global, as in `getA()`.
  - [x] Task 3.2. Add the block structure: `setBlocks(final int numCommon, final int[] blockSizes, final int[] sampleBlocks)`,
    `getNumberOfCommonParameters()`, `getNumberOfBlocks()`, `getBlockSize(int)` and `getBlockOffset(int)` (position of the
    first parameter of a block in `getA()`). Copy the arrays defensively.
  - [x] Task 3.3. Validation:
    - `setBlocks` throws `IllegalArgumentException` when `numCommon < 1`, there are no blocks, a size is < 1, or a sample
      block is outside `[0, blocks)`.
    - `isReady()` needs the evaluator, `x`, `y`, the blocks, and dimensions consistent with the evaluator, as in the dense
      fitter. Otherwise `fit()` throws `NotReadyException`.
    - `fit()` throws `IllegalArgumentException` when `sampleBlocks.length != ndat`, or when the initial parameters do not have
      `numCommon + sum(blockSizes)` elements. The checks are here because the setters can be called in any order.
    - `fit()` throws `FittingException` when `ndat - ma <= 0`.
    - Block getters throw `IllegalArgumentException` for a block out of range.
  - [x] Task 3.4. Covariance getters: `getCommonCovar()`, `getBlockCovar(int)` and `getBlockCommonCovar(int)`. They return
    `null` until a result is available, and a failed `fit()` discards the previous ones. Override `getCovar()` to return
    `null`, with Javadoc that explains why and names the replacements.
  - [x] Task 3.5. If CPD reports the accessors shared with `LevenbergMarquardtMultiVariateFitter`, move the common code to a
    package-private helper. Do not use `CPD-OFF` and do not change the existing public API.
- [x] Task 4. Tests of the block fitter _(java)_ — `BlockLevenbergMarquardtMultiVariateFitterTest` (34 cases) and `BlockFittingProblem`; full suite of 2359 tests passes with no existing test modified.
  - [x] Task 4.1. Create `BlockLevenbergMarquardtMultiVariateFitterTest` and a package-private test helper
    `BlockFittingProblem` that builds seeded synthetic problems (nonlinear in both the common and block parameters, with
    Gaussian noise and more than one variable) and offers them to both fitters. Its dense evaluator places the two small
    Jacobians in the full one.
  - [x] Task 4.2. AC1: 5 common parameters, 20 blocks with sizes 3 to 6. Parameters, chi square, MSE, reduced chi square, P
    and Q match the dense fitter within a relative tolerance of 1e-6. Also check that the solution is close to the true one.
  - [x] Task 4.3. AC2: the same with one common and one block parameter held at values other than their estimates. The held
    values do not change, and their covariances are zero with adjustment on and off. With adjustment off, all blocks match
    the dense covariance. Also cover `free` after `hold`, and a block whose parameters are all held.
  - [x] Task 4.4. AC3: the common, block and block-common covariances match the dense regions, with and without adjustment.
  - [x] Task 4.5. AC5: 20 000 blocks of 3 parameters with enough samples for positive degrees of freedom (at least 4 rows
    per block). Keep the default heap: do not add `-Xmx`. Keep the model cheap so the test takes a few seconds.
  - [x] Task 4.6. AC6, one test per case: a block with no samples; a singular reduced system that is exactly singular on
    paper but hidden by rounding (for example, a common offset that every block can absorb); two dependent common
    parameters; `itmax` reached; a block index out of range (negative and too large); each inconsistent size of Task 3.3;
    degrees of freedom <= 0; each kind of missing data; an evaluator that throws `EvaluationException`.
  - [x] Task 4.7. Constructors, default values, setters with invalid values, getters before `fit()`, defensive copies, and a
    second `fit()` on the same instance with different data.
  - [x] Task 4.8. Validate the group through the `iru-gate-runner` agent: `iru-java-test` (the full suite, with the existing
    `fitting` tests unmodified), `iru-java-coverage` (at least 80% on the new classes), `iru-java-code-quality` (all at 0)
    and `iru-java-javadoc`.

### Group 3 — Benchmark

Parallelizable: yes (single task; depends on Group 2)

- [x] Task 5. Add the opt-in benchmark `BlockLevenbergMarquardtMultiVariateFitterBenchmarkTest` _(java)_ — `BlockLevenbergMarquardtMultiVariateFitterBenchmarkTest`; skipped without `-Dirurueta.benchmark=true`; full suite of 2360 tests passes (1 skipped: the benchmark); no main code changed; Checkstyle main/test, PMD, CPD and SpotBugs at 0.
  - [x] Task 5.1. Annotate it with `@EnabledIfSystemProperty(named = "irurueta.benchmark", matches = "true")`, so normal builds
    skip it. Use 7 common parameters, blocks of 6 parameters, 44 samples per block, and 20, 100 and 500 blocks.
  - [x] Task 5.2. Warm up first. Measure the time of `fit()` divided by the number of passes, counted from the calls to the
    evaluator divided by the number of samples. Take the median of several runs and report it with a `Logger`.
  - [x] Task 5.3. Assert that the time for 500 blocks is at most 10 times the time for 100.
  - [x] Task 5.4. Run it and record the three times in this plan, for the pull request:
    ```bash
    mvn test -Dtest=BlockLevenbergMarquardtMultiVariateFitterBenchmarkTest -Dirurueta.benchmark=true
    ```

  Results (median time per pass of `fit()`, 2026-12-22; Apple M5, 10 cores, 32 GB, JDK 21.0.10, with the JaCoCo agent
  of the normal test build attached):

  | Run | 20 blocks | 100 blocks | 500 blocks | 500 / 100 |
  |---|---|---|---|---|
  | 1 | 0.153 ms | 0.763 ms | 3.825 ms | 5.0 |
  | 2 | 0.165 ms | 0.821 ms | 4.581 ms | 5.6 |

### Group 4 — Documentation

Parallelizable: yes (single task; depends on Groups 2 and 3)

- [x] Task 6. Document the new fitter — new page `algorithms/block-levenberg-marquardt.adoc`, plus nav, algorithms, levenberg-marquardt, reference, whats-new, `CHANGELOG.md` and `CLAUDE.md`; example compiled and run; 44/44 Mermaid diagrams pass; Antora build without warnings.
  - [x] Task 6.1. Create `docs/modules/ROOT/pages/algorithms/block-levenberg-marquardt.adoc`, in the style of
    `levenberg-marquardt.adoc`: the parameter structure and arrow matrix, the Schur complement equations with damping, the
    covariance blocks, when to use it, cost compared with the dense fitter, the benchmark results, and an example whose code
    compiles. Include the limits: the reduced system is dense, there are no covariances between two blocks, held parameters
    have zero covariance, and the degrees of freedom must be positive (with the one-row-per-output alternative).
  - [x] Task 6.2. Link it from `nav.adoc`, `algorithms.adoc` and `levenberg-marquardt.adoc`. Add Triggs et al. (2000) and
    Hartley and Zisserman to the bibliography of `reference.adoc`.
  - [x] Task 6.3. Add entries to `CHANGELOG.md` (`[Unreleased]` > `Added`, with `(#68)`) and to `whats-new.adoc`
    (`== 1.9.0 (unreleased)`).
  - [x] Task 6.4. In `CLAUDE.md`, mention the block fitter in the `fitting` line of the package map, and the benchmark command.
  - [x] Task 6.5. Run `/iru-update-docs`, then `npm run validate:mermaid` and the Antora build in `docs/`. The build must
    report no warnings.
