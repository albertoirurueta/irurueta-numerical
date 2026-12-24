# Implementation Plan: chi square statistics of the Levenberg-Marquardt fitters (Issue #73)

## 1. Task summary

Source: GitHub issue #73
Base branch: feature/70-block-lm-single-multi-dimension-fitters
Evidence: text,cli; target: pr

`getChisq()` of the six Levenberg-Marquardt fitters is already divided by the degrees of freedom, but `getP()`, `getQ()`
and `getReducedChisq()` use it as if it were not. As a result `getQ()` is close to 1 for good and bad fits alike.
`getChisq()` must return the undivided value, as its Javadoc and the linear fitters do.

Approach chosen (open to challenge in review):
- **The solver keeps two sums: the undivided chi square and the divided one.** The iteration loop keeps using the divided
  sum, computed with the same floating point operations as today. Dividing the undivided sum afterwards would round
  differently, which could change a comparison and therefore the iterations. So parameters, covariances and number of
  iterations stay the same, bit for bit.
- **Degrees of freedom of the multi variate fitters count every output** (decided by the user). Chi square adds one term
  per sample and output, so `getChisqDegreesOfFreedom()` becomes samples x outputs - parameters. Without this, a correct
  model with 2 outputs gives a reduced chi square of about 2 and a `getQ()` of about 0. The solver keeps its internal
  samples - parameters value for the convergence test, the mean square error and the covariance adjustment, because those
  results must not change.
- **No `getReducedChisq()` is added to `LevenbergMarquardtSingleDimensionFitter`.** It would be new API, which the issue
  does not ask for.

Open clarifications: none

## Acceptance criteria coverage

| # | Criterion | Verification method | Covered by tasks | Evidence |
|---|---|---|---|---|
| 1 | "For a correct model, `getReducedChisq()` is close to 1 and `getQ()` is not close to 0 or 1 systematically." | unit tests over many seeds in the six `*LevenbergMarquardt*FitterTest` classes | Task 1, Task 2, Task 3.2 | text |
| 2 | "For a wrong model, `getQ()` is close to 0." | unit tests in the same six classes | Task 1, Task 2, Task 3.3 | text |
| 3 | "The block fitters still match the dense ones." | existing `assertMatchesDense` tests of the three block fitters | Task 1, Task 2, Task 3.1 | text |
| 4 | "Estimated parameters and covariances do not change." | unit test `BaseLevenbergMarquardtSolverTest`, plus a bit-for-bit comparison against the base branch | Task 1, Task 3.4, Task 3.6 | text |
| 5 | derived: the degrees of freedom of the multi variate fitters count every output | unit tests in the two `*MultiVariateFitterTest` classes | Task 2, Task 3.5 | text |
| 6 | derived: the change of the returned values is documented ("it needs a changelog entry") | `/iru-update-docs`; the Antora build reports no warnings | Task 4 | none |

## 2. Current code state

Main code is under `src/main/java/com/irurueta/numerical/fitting/`, tests under
`src/test/java/com/irurueta/numerical/fitting/`. Maven needs JDK 21 (`export JAVA_HOME=$(/usr/libexec/java_home -v 21)`).

- `BaseLevenbergMarquardtSolver` (package-private) holds `chisq` and `mse`. `resetStatistics()` clears them and
  `addResidual(dy, sig2i, degreesOfFreedom)` adds `dy * dy * sig2i / degreesOfFreedom` to `chisq`. `iterate()` compares
  `chisq` with `ochisq` and the tolerance, and restores `chisq = ochisq` when a trial is rejected.
- `LevenbergMarquardtSolver#mrqcof` and `BlockLevenbergMarquardtSolver#accumulate` call `addResidual` once per sample and
  output, with samples - parameters as degrees of freedom. The covariance adjustment does not use chi square.
- The six fitters copy `solver.getChisq()` into their `chisq` field in `fit()`. No getter needs a change for the division.
- `getChisqDegreesOfFreedom()` returns `ndat - solver.getMa()` in all six.
- The Javadoc of `fit()` in the three dense fitters says "If chi square value is close to 1, the fit is usually good",
  which is only true of the reduced value.
- Test helpers: `BlockScalarFittingProblem` (one output, single and multi dimension, block and dense) divides `sig` by the
  square root of the degrees of freedom to work around this bug. `BlockFittingProblem` (two outputs, block and dense) uses
  the true noise.
- `LevenbergMarquardtMultiVariateFitterTest` has cases with 2 outputs that expect samples - parameters degrees of freedom.
- Docs: `docs/modules/ROOT/pages/algorithms/levenberg-marquardt.adoc` (lines 179-187),
  `algorithms/block-levenberg-marquardt.adoc` (lines 198-199, which describes the bug as expected behaviour),
  `whats-new.adoc` (`== 1.9.0 (unreleased)`) and `CHANGELOG.md` (`[Unreleased]`).
- Conventions (`CLAUDE.md`): Checkstyle main and test, PMD, CPD and SpotBugs at 0; `final` parameters; `final var` locals;
  named constants; seeded randomizers; test names `method_whenCondition_expectedResult`; Javadoc on every member. The block
  fitters order their accessor groups differently to keep CPD at 0: do not reorder them.
- `.secrets.baseline` and `build-info.properties` are regenerated by builds and scans. Do not commit them.

## 3. Implementation steps

### Group 1 — Correct the statistics

Parallelizable: no — the tests of Task 3 need Tasks 1 and 2, and share test helpers

- [x] Task 1. Return the undivided chi square _(java)_ — tests in BaseLevenbergMarquardtSolverTest and the six fitter tests; line coverage of changed classes 98.3-100%; no new Checkstyle/PMD/CPD/SpotBugs issues.
  - [x] Task 1.1. In `BaseLevenbergMarquardtSolver`, make `chisq` the undivided sum and add a private field with the sum
    divided by the degrees of freedom:
    ```java
    // the loop compares this value, so its operations must not change
    normalizedChisq += dy * dy * sig2i / degreesOfFreedom;
    chisq += dy * dy * sig2i;
    ```
    Clear both in `resetStatistics()`. In `iterate()`, use the divided one for the convergence and acceptance tests, and
    restore both when a trial is rejected. Update the Javadoc.
  - [x] Task 1.2. Correct the Javadoc of `fit()` in the three dense fitters: the value that is close to 1 for a good fit is
    chi square divided by its degrees of freedom. Correct the `@return` of `getReducedChisq()` ("reduced chi square value")
    in the five fitters that have it.
- [x] Task 2. Count every output in the degrees of freedom of the multi variate fitters _(java)_ — tests in the two multi variate fitter tests; line coverage 100%, branch 83-100%; no new Checkstyle/PMD/CPD/SpotBugs issues.
  - [x] Task 2.1. `getChisqDegreesOfFreedom()` of `LevenbergMarquardtMultiVariateFitter` and
    `BlockLevenbergMarquardtMultiVariateFitter` returns `ndat * outputs - parameters`, through one package-private helper in
    `MultiVariateFitter` that takes the number of outputs from the columns of `y`. Without input data it returns the same
    value as today. Update the Javadoc.
  - [x] Task 2.2. Leave the degrees of freedom used inside the solvers, `getMse()` and the "too few samples" check as they
    are.
- [x] Task 3. Tests _(java)_ — 2481 tests, 0 failures (the opt-in benchmark was run separately); 1728 seeded fits bit-identical to c15b8e88.
  - Note: one expectation not named in Task 3.1 changed. `fit_whenUnidimensionalSine_estimatesParametersAndCovariance`
    (LevenbergMarquardtMultiVariateFitterTest) computed p with `npoints - CONSTANT_PARAMS` degrees of freedom for a
    3 parameter sine; it now uses `npoints - SINE_UNI_PARAMS`, with the same tolerance. The old `getP()` hid the error.
  - [x] Task 3.1. In `BlockScalarFittingProblem`, remove the division of `sig` by the square root of the degrees of freedom.
    In `LevenbergMarquardtMultiVariateFitterTest`, update the expected degrees of freedom of the cases with 2 outputs.
    Change no other expectation of the existing tests.
  - [x] Task 3.2. In each of the six fitter test classes, `fit_whenModelIsCorrect_...`: fit the problems of many seeds with
    `BlockScalarFittingProblem` or `BlockFittingProblem`. The mean of chi square divided by its degrees of freedom is close to
    1, the mean of `getQ()` is close to 0.5, and `getQ()` takes values in both halves of its range.
  - [x] Task 3.3. In each of the six classes, `fit_whenModelIsWrong_...`: add to `y` a term that the model cannot represent,
    several times larger than the noise. `getQ()` is close to 0 and the reduced chi square is well above 1.
  - [x] Task 3.4. Create `BaseLevenbergMarquardtSolverTest` with a small subclass whose residuals are scripted:
    `getChisq()` is the undivided sum; the loop converges when the change of the divided value is below the tolerance even
    though the change of the undivided one is not; a rejected trial restores the chi square of the accepted solution.
  - [x] Task 3.5. In the two multi variate test classes, the degrees of freedom with 2 outputs are
    samples x 2 - parameters.
  - [x] Task 3.6. With temporary code outside the repository, run seeded fits of the six fitters (held parameters, covariance
    adjustment on and off) on the base branch and on this one. The raw bits of `getA()`, `getMse()`, all covariances and the
    number of evaluator calls must be equal.
  - [x] Task 3.7. Validate: the full test suite, coverage (at least 80% on changed classes), Checkstyle main and test, PMD,
    CPD and SpotBugs at 0, and Javadoc. Run the test suite split by package in separate copies, in parallel.

### Group 2 — Documentation

Parallelizable: yes (single task; depends on Group 1)

- [x] Task 4. Document the change
  - [x] Task 4.1. In `CHANGELOG.md` (`[Unreleased]` > `Fixed`, with `(#73)`), say that `getChisq()` of the six fitters now
    returns the undivided value, that `getP()`, `getQ()` and `getReducedChisq()` were wrong, that callers who need the old value
    should divide by samples - parameters, and that the degrees of freedom of the multi variate fitters count every output.
  - [x] Task 4.2. Update `whats-new.adoc`, `algorithms/levenberg-marquardt.adoc` (list of getters, and the convergence
    threshold) and `algorithms/block-levenberg-marquardt.adoc` (lines 198-199).
  - [x] Task 4.3. Run `/iru-update-docs`, then the Antora build in `docs/`. The build must report no warnings.
  - Note: files touched: `CHANGELOG.md`, `whats-new.adoc`, `algorithms/levenberg-marquardt.adoc` and
    `algorithms/block-levenberg-marquardt.adoc`. Antora build: 0 warnings. No tests (documentation only). The Mermaid
    check was not run: no diagram changed.
