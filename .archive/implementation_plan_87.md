# Implementation Plan: innovation, log-likelihood and symmetric error covariance in KalmanFilter (Issue #87)

## 1. Task summary

Source: GitHub issue #87
Base branch: develop
Evidence: text; target: pr

`KalmanFilter.correct(Matrix)` computes the innovation and its covariance and discards them, so the one-step-ahead
prediction errors and the Gaussian log-likelihood needed for maximum likelihood estimation cannot be read. Besides,
rounding makes `errorCovPost` asymmetric and even indefinite in long runs. This change exposes the innovation, its
covariance and the log-likelihood (last and accumulated), adds an optional Joseph form update, and symmetrizes the error
covariance in both modes.

Choices made on the user's behalf (challenge during review):

- **The standard update stays the default.** The Joseph form is turned on with `setJosephFormEnabled(true)`, named like
  `setCovarianceEnabled(boolean)` of the block fitters.
- **`predict` symmetrizes too.** Since #86 it also writes `errorCovPost`, so symmetrizing only in `correct` would leave
  an asymmetric `errorCovPost` between both calls.
- **The innovation covariance is symmetrized too**, so it can be passed to setters that require a symmetric matrix.
- **Getters return the internal matrices**, overwritten by the next `correct`, as the other getters of the class do.
  `predict` does not change them.
- **Values before the first `correct`** are zero matrices and a log-likelihood of 0.
- **If the innovation covariance is not positive definite, the log-likelihood is `NaN`** (and so is the accumulated one
  until it is reset). Throwing would make `correct` fail where it works today. An exactly singular one already throws.
- **`setMeasureParameters` keeps the accumulated log-likelihood** and resets the last innovation, its covariance and
  the last log-likelihood, so a series can change its number of measurements without losing the sum.

Only additions to the public API. Results of the default mode change only by rounding.

Open clarifications: none

## Acceptance criteria coverage

| # | Criterion | Verification method | Covered by tasks | Evidence |
|---|---|---|---|---|
| 1 | "For a scalar local level model, the gain and the error covariance converge to the closed-form steady-state values, checked in a test." | unit test `KalmanFilterTest#predictAndCorrect_whenLocalLevelModel_convergesToSteadyState` | Task 1.6 | text |
| 2 | "The accumulated log-likelihood of a short series matches a value computed by hand from the innovations." | unit test `KalmanFilterTest#getAccumulatedLogLikelihood_whenShortSeries_matchesValueComputedByHand` | Task 1.2, Task 1.7 | text |
| 3 | "After 100,000 iterations with small measurement noise, `errorCovPost` is symmetric and positive semi-definite in both update modes." | unit tests `KalmanFilterTest#predictAndCorrect_whenManyIterations...` (standard and Joseph) | Task 1.3, Task 1.4, Task 1.8 | text |
| 4 | "The existing tests pass; Javadoc, the Antora page, `whats-new.adoc` and `CHANGELOG.md` are updated." | full test suite, Javadoc check, `/iru-update-docs` | Task 1.5, Task 1.10, Task 2 | text |
| 5 | derived (Proposal): "Keep the default results within numerical tolerance of the current ones." | unit test `KalmanFilterTest#predictAndCorrect_whenDefaultMode_matchesPreviousRecursion` | Task 1.9 | text |
| 6 | derived (Proposal): the innovation and its covariance are available through getters "without allocating new matrices per call". | unit test checking that the getters return the same instances after several corrections | Task 1.1, Task 1.7 | text |

## 2. Current code state

- `src/main/java/com/irurueta/numerical/signal/processing/KalmanFilter.java`:
  - `correct(Matrix)` (line 376): `temp3 = H P⁻ Hᵀ + R`, then `Utils.solve(temp3, temp2, temp4)` gives `Kᵀ`, `temp4` is
    transposed in place (this allocates) and copied to `gain`; `temp5` holds the innovation; finally
    `errorCovPost = P⁻ − K temp2`. `Utils.solve` copies its input, so `temp3` and `temp5` are intact on return.
  - `predict(Matrix)` (line 316) computes `errorCovPre` through `temp1` and copies it into `errorCovPost`.
  - `setMeasureParameters(int)` (line 439) recreates `gain`, `temp2` to `temp5` and `temp8`.
  - No other main class uses `KalmanFilter`.
- `irurueta-algebra` 1.8.0-SNAPSHOT already has all that is needed, reuse it: `Matrix.symmetrize()` (in place),
  `InPlaceLU.decompose(double[], int, int[])` and `InPlaceLU.luSolveInPlace(...)` (no allocation, column order like
  `Matrix.getBuffer()`), `Utils.isSymmetricPositiveDefinite(Matrix, int, double, double[])` (no allocation) and
  `Utils.isSymmetricPositiveSemiDefinite(Matrix)`.
- `src/test/java/.../KalmanFilterTest.java`: has a `newMatrix(rows, columns, double[])` helper (column order) and the
  constants `ABSOLUTE_ERROR` (1e-12), `N_SAMPLES` and `SEED`.
- Experiment made while planning (100,000 iterations, 2 and 3 states, 64 configurations, threshold 1e-9): without
  symmetrizing, `P` fails the check in most 3-state cases, with clearly negative eigenvalues in several (state
  transition of constant acceleration with step 0.02, `Q = 0`, `R = 1e-9`, `P0 = I`). Symmetrizing, both modes end valid
  in all of them. With `Q = 0`, `R = 1e-15` and `P0 = 1e6 I`, the standard form is invalid in 277 of the first
  iterations, and the Joseph form in none.
- Docs: `docs/modules/ROOT/pages/algorithms/kalman-filter.adoc`, `reference.adoc`, `whats-new.adoc` (1.9.0 unreleased),
  and `CHANGELOG.md` (`[Unreleased]`).

## 3. Implementation steps

### Group 1: code and tests

Parallelizable: yes (single task)

- [x] Task 1. Expose innovation and log-likelihood, and keep the error covariance symmetric in `KalmanFilter` _(java)_
  - Done: `KalmanFilter.java` and `KalmanFilterTest.java`. Full suite 2801 tests, 0 failures, 2 skipped; `KalmanFilter`
    coverage 96.30% line / 96.15% branch (uncovered lines are pre-existing error paths and control checks); Checkstyle
    main and test, PMD, CPD and SpotBugs 0. Confirmed that the previous code ends the long run asymmetric and
    indefinite.
  - [x] Task 1.1. Rename `temp3` to `innovationCov` and `temp5` to `innovation` (constructor, `setMeasureParameters`,
    `correct`), with Javadoc. Symmetrize `innovationCov` in `correct` right after adding `measurementNoiseCov`. Add
    `public Matrix getInnovation()` (`mp` x 1) and `public Matrix getInnovationCov()` (`mp` x `mp`).
  - [x] Task 1.2. Add the log-likelihood `−½ (mp ln 2π + ln|S| + yᵀ S⁻¹ y)`: fields `logLikelihood` and
    `accumulatedLogLikelihood`, and the methods `getLogLikelihood()`, `getAccumulatedLogLikelihood()` and
    `resetAccumulatedLogLikelihood()`. Compute it in a private method called by `correct` as its last step before
    returning, so a failed correction does not change the accumulated value:
    ```java
    private double computeLogLikelihood() throws AlgebraException {
        // the sign of the determinant is not enough: a matrix with two negative eigenvalues has a positive one
        if (!Utils.isSymmetricPositiveDefinite(innovationCov, mp, 0.0, luBuffer)) {
            return Double.NaN;
        }
        System.arraycopy(innovationCov.getBuffer(), 0, luBuffer, 0, mp * mp);
        System.arraycopy(innovation.getBuffer(), 0, solution, 0, mp);
        InPlaceLU.decompose(luBuffer, mp, pivot);
        // ln|S| = sum(ln|u_ii|): adding logarithms cannot overflow, unlike the determinant
        // then InPlaceLU.luSolveInPlace(luBuffer, mp, pivot, solution), and add innovation[i] * solution[i]
    }
    ```
    The work arrays `luBuffer` (`mp * mp`), `pivot` and `solution` (`mp`) are fields, recreated by
    `setMeasureParameters`, which also sets `logLikelihood` to 0 and keeps `accumulatedLogLikelihood`. Use named
    constants (`LOG_2_PI`, one half).
  - [x] Task 1.3. Symmetrize the error covariance: in `predict`, `errorCovPre` before it is copied into `errorCovPost`;
    in `correct`, `errorCovPost` after the update, in both modes.
  - [x] Task 1.4. Add `isJosephFormEnabled()` and `setJosephFormEnabled(boolean)`, false by default. When enabled,
    `P = (I − K H) P⁻ (I − K H)ᵀ + K R Kᵀ`, in a private method that reuses the existing temporary matrices
    (`temp1` and `temp7` are `dp` x `dp`, `temp8` is `dp` x `mp`) and allocates none. Replace the in-place
    `temp4.transpose(); gain.copyFrom(temp4);` by `temp4.transpose(gain)`, so `temp4` keeps `Kᵀ` for `K R Kᵀ`.
  - [x] Task 1.5. Javadoc of every new member (formula, size, that the matrices are internal and overwritten by the next
    `correct`, values before the first one, `NaN` case, that the accumulated value only counts corrected steps). Update
    the Javadoc of the class, `correct`, `predict`, `setMeasureParameters` and `getErrorCovPost`: both update formulas,
    when to prefer the Joseph form, and that the covariance is exactly symmetric.
  - [x] Task 1.6. Test `predictAndCorrect_whenLocalLevelModel_convergesToSteadyState`: `A = H = 1`, `Q = q`, `R = r`. The
    steady state is `P⁻ = (q + √(q² + 4qr)) / 2`, `K = P⁻ / (P⁻ + r)` and `P = P⁻ − q`. Check `errorCovPre`, `gain` and
    `errorCovPost` in both modes, with values of `q` and `r` whose result is not trivial and `P0` far from it.
  - [x] Task 1.7. Tests of the innovation and the log-likelihood, with values computed by hand:
    - `getAccumulatedLogLikelihood_whenShortSeries_matchesValueComputedByHand`: local level with `q = 1`, `r = 2`,
      `x0 = 0`, `P0 = 1` and measurements 4, 5 and 2.5. Innovations 4, 3 and −1, all with `S = 4`. The sum is
      `−½ (3 ln 2π + 3 ln 4 + 26/4) = −8.0862571413`. Check the innovation, `S` and the last log-likelihood at each step.
    - `getLogLikelihood_whenSeveralMeasurements_...`: `dp = mp = 2`, `H = I`, `P⁻ = [3, 2; 2, 2]`, `R = I`, `x⁻ = 0` and
      `z = [1; 2]`, set with the setters: `S = [4, 2; 2, 3]`, `|S| = 8` and `yᵀ S⁻¹ y = 11/8`.
    - Reset sets the accumulated value to 0 and keeps the last one; `predict` with no correction changes none of them;
      `setMeasureParameters` resets the last values, gives the new sizes and keeps the accumulated one; default values;
      a covariance `S` with two negative eigenvalues (`P⁻ = −3 I`, `R = I`) gives `NaN`; a failed `correct` (measurement
      of a wrong size) does not change the accumulated value; the getters return the same instances after several
      corrections.
  - [x] Task 1.8. Long run tests, standard and Joseph: constant acceleration with 3 states (step 0.02, only the position
    is measured), `Q = 0`, `R = 1e-9`, `P0 = I`, 100,000 iterations. At the end, `Utils.isSymmetric(P, 0.0)` and
    `Utils.isSymmetricPositiveSemiDefinite(P)` are true. Confirm that the standard one fails with the code before this
    change. Add a test for the Joseph form with `R = 1e-15` and `P0 = 1e6 I`, checking every one of the first 1,000
    iterations (the standard form does not pass it).
  - [x] Task 1.9. Compatibility tests: `predictAndCorrect_whenDefaultMode_matchesPreviousRecursion` computes the
    recursion of the previous code with `Matrix` operations over `N_SAMPLES` seeded measurements and compares state,
    gain and covariance with a relative tolerance; another test checks that both modes agree in a well-conditioned
    problem; and getter and setter tests for the Joseph flag.
  - [x] Task 1.10. Do not edit any existing test method. Follow the test conventions of `CLAUDE.md` (Javadoc, named
    constants, seeded `Random` created once, `final var`, one behavior per test).

Group validation, through the `iru-gate-runner` agent: `iru-java-test` with `KalmanFilterTest` and then the full suite,
coverage of `KalmanFilter`, Javadoc, and code quality (Checkstyle main and test, PMD, CPD and SpotBugs stay at 0; JDK 21).

### Group 2: documentation

Parallelizable: yes (single task; it describes the result of Group 1)

- [x] Task 2. Document the innovation, the log-likelihood and the Joseph form
  - Done: `kalman-filter.adoc`, `reference.adoc`, `whats-new.adoc`, `CHANGELOG.md`. Antora build passes and all 45
    Mermaid diagrams pass parse and render checks.
  - [x] Task 2.1. In `kalman-filter.adoc`, add a section on the innovation and the log-likelihood (formula of the
    prediction error decomposition, what it is used for, `NaN` case, and a short Java example that evaluates the
    log-likelihood of a series) and another on the numerical stability of the covariance (both formulas, symmetrization,
    when to enable the Joseph form and its cost). Update the "Library implementation" list.
  - [x] Task 2.2. In the same page, replace the paragraph that advises against restoring the covariance with
    `setErrorCovPost(Matrix)` because of rounding: the covariance is now exactly symmetric.
  - [x] Task 2.3. In `reference.adoc`, add the references used: Bucy and Joseph (1968) for the Joseph form, and Harvey
    (1989) for the log-likelihood.
  - [x] Task 2.4. In `CHANGELOG.md`, `[Unreleased]`: under `### Added`, the new getters, the reset method and the Joseph
    form option; under `### Fixed`, that the error covariance no longer loses symmetry nor becomes indefinite in long
    runs, and that results change only by rounding (#87). Add the equivalent entries to `whats-new.adoc`, section 1.9.0.
  - [x] Task 2.5. Run `/iru-update-docs` to check that the documentation matches the change and that the site builds.
