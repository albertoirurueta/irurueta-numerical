# Implementation Plan: consecutive predict() calls must advance the KalmanFilter state (Issue #86)

## 1. Task summary

Source: GitHub issue #86
Base branch: develop
Evidence: text; target: pr

`KalmanFilter.predict(Matrix)` computes the a priori state and covariance from the a posteriori ones, but only
`correct(Matrix)` updates the latter. A second `predict()` with no `correct()` in between therefore returns the same
result as the first. The filter cannot forecast several steps ahead, nor skip a step whose measurement is missing.
`predict` must leave its result as the starting point of the next call.

Choices made on the user's behalf (challenge during review):

- **Copy the values, do not share the matrices.** `statePost` and `errorCovPost` get the values through
  `Matrix.copyFrom`. Assigning the references would make `correct` overwrite `statePre` while it is still reading it.
- **Document that returned matrices are reused.** `correct` returns the internal `statePost`. From now on the next
  `predict` overwrites it, one call earlier than today. Callers that keep the returned matrix must copy it. Returning
  copies instead would allocate memory on each call and is not requested.
- **The `DO_NOT_SKIP` flag of the existing tests is not touched**, because the ticket asks for the existing
  `predictAndCorrect_*` tests to pass unchanged. Missing measurements get a new test.

No public signature changes.

Open clarifications: none

## Acceptance criteria coverage

| # | Criterion | Verification method | Covered by tasks | Evidence |
|---|---|---|---|---|
| 1 | "After `n` calls to `predict()` with no `correct()`, `statePre` equals `transitionMatrix^n * x0` and `errorCovPre` equals the covariance recursion applied `n` times, checked in a test against values computed by hand." | unit test `KalmanFilterTest#predict_whenCalledRepeatedlyWithoutCorrect_advancesStateAndErrorCovariance` | Task 1.1, Task 1.3 | text |
| 2 | "A test feeds a series with some measurements skipped and checks that the filter still converges." | unit test `KalmanFilterTest#predictAndCorrect_whenSomeMeasurementsAreMissing_convergesToTrueState` | Task 1.1, Task 1.6 | text |
| 3 | "The existing `predictAndCorrect_*` tests pass unchanged." | unit tests `KalmanFilterTest`, with no edit to the existing methods | Task 1.1, Task 1.7 | text |
| 4 | "The Javadoc and the Antora page of the signal processing package describe prediction without correction, and `whats-new.adoc` and `CHANGELOG.md` record the change." | Javadoc check and `/iru-update-docs` | Task 1.2, Task 2 | none |

## 2. Current code state

- `src/main/java/com/irurueta/numerical/signal/processing/KalmanFilter.java`:
  - `predict(Matrix)` (line 306) writes `statePre` and `errorCovPre`, reads `statePost` and `errorCovPost`, and returns
    `statePre`. `predict()` delegates to it.
  - `correct(Matrix)` (line 355) reads only the a priori matrices and overwrites `statePost` and `errorCovPost`
    completely, so copying into them at the end of `predict` cannot change a predict, correct, predict sequence.
  - `getStatePost()` and `getErrorCovPost()` return the internal matrices.
  - No other main class uses `KalmanFilter`.
- `src/test/java/com/irurueta/numerical/signal/processing/KalmanFilterTest.java`: seven `predictAndCorrect_*` tests.
  They read the returned values before the next call, so they do not depend on the returned matrices staying unchanged.
  No test calls `predict` twice in a row, and no test checks it against known values.
- Documentation: `docs/modules/ROOT/pages/algorithms/kalman-filter.adoc` ("Predict and correct", its diagram and
  "Library implementation"), `docs/modules/ROOT/pages/whats-new.adoc` (1.9.0 unreleased) and `CHANGELOG.md`
  (`[Unreleased]`, `### Fixed`).

## 3. Implementation steps

### Group 1: fix and tests

Parallelizable: yes (single task)

- [x] Task 1. Make consecutive `predict` calls advance the state in `KalmanFilter` _(java)_ — tests in KalmanFilterTest (KalmanFilter 93.6% line, 95.6% branch coverage from its own tests); full suite 2783 tests, 0 failures, 2 skipped; Checkstyle main and test, PMD, CPD and SpotBugs at 0.
  - [x] Task 1.1. In `predict(Matrix)`, after `errorCovPre.copyFrom(temp1);` and before `return statePre;`, add:
    ```java
    // (3) Use the prediction as the starting point of the next one, in case there is no measurement to
    // correct it. A call to correct() overwrites both values.
    statePost.copyFrom(statePre);
    errorCovPost.copyFrom(errorCovPre);
    ```
    Write the tests of Tasks 1.3 and 1.6 first and confirm that they fail without this change.
  - [x] Task 1.2. Update the Javadoc. In `predict()` and `predict(Matrix)`: the prediction is also stored at
    `statePost` and `errorCovPost`, so calling it several times in a row predicts several steps ahead, with the error
    covariance projected at each step. In `correct`: it is optional at each step, and is skipped when there is no
    measurement. In `correct`, `getStatePost` and `getErrorCovPost`: the returned matrix is the internal one, later
    calls to `predict` or `correct` overwrite it, and between `predict` and `correct` it holds the predicted values.
  - [x] Task 1.3. In `KalmanFilterTest`, add
    `predict_whenCalledRepeatedlyWithoutCorrect_advancesStateAndErrorCovariance`, with two dynamic parameters,
    `A = [1, 1; 0, 1]`, `x0 = [1; 2]`, `P0 = I` and `Q = I`. Values computed by hand, checked after each call:

    | call | `statePre` | `errorCovPre` |
    |---|---|---|
    | 1 | `[3; 2]` | `[3, 1; 1, 2]` |
    | 2 | `[5; 2]` | `[8, 3; 3, 3]` |
    | 3 | `[7; 2]` | `[18, 6; 6, 4]` |

  - [x] Task 1.4. Add `predict_whenControlAndCalledRepeatedly_appliesControlAtEachStep`, with one dynamic and one
    control parameter, `A = 1`, `B = 2`, `x0 = 1` and `u = 3`: the state is 7 and then 13.
  - [x] Task 1.5. Add `predict_whenNotCorrected_copiesPredictionIntoPosterioriValues` (`getStatePost()` and
    `getErrorCovPost()` have the values of the a priori matrices, but are different instances) and
    `predict_whenCalledAfterCorrect_startsFromCorrectedState`, with scalars `A = H = 1`, `Q = 1`, `R = 2`, `x0 = 0`,
    `P0 = 1` and measurement 4: predict gives `P' = 2`; correct gives gain 0.5, state 2 and `P = 1`; the next predict
    gives state 2 and `P' = 2`. This last test must pass both before and after Task 1.1.
  - [x] Task 1.6. Add `predictAndCorrect_whenSomeMeasurementsAreMissing_convergesToTrueState`: a constant speed series
    (state = position and speed, measured position with seeded Gaussian noise), calling `predict` at every step and
    `correct` only with probability `SAMPLE_KEEP_PROBABILITY`. Check that some measurements were skipped and that the
    final position and speed are close to the true ones. It must fail without Task 1.1, because skipped steps would
    not move the position.
  - [x] Task 1.7. Do not edit any existing test method. Follow the test conventions of `CLAUDE.md` (Javadoc, named
    constants, seeded `Random` created once, `final var`).

Group validation, through the `iru-gate-runner` agent: `iru-java-test` with `KalmanFilterTest` and then the full suite,
coverage of `KalmanFilter`, Javadoc, and code quality (Checkstyle main and test, PMD, CPD and SpotBugs stay at 0; JDK 21).

### Group 2: documentation

Parallelizable: yes (single task; it describes the result of Group 1)

- [x] Task 2. Document prediction without correction — kalman-filter.adoc, whats-new.adoc and CHANGELOG.md updated; Antora site builds, 45 Mermaid diagrams pass.
  - [x] Task 2.1. In `kalman-filter.adoc`, add a short section after "Predict and correct" on multi-step prediction and
    missing measurements, with the formulas for `n` steps and a brief Java example. Add to the diagram the path from
    Predict back to Predict when there is no measurement. In "Library implementation", update the `predict` and
    `correct` items, including that the returned matrices are reused.
  - [x] Task 2.2. In `CHANGELOG.md`, `[Unreleased]`, `### Fixed`, add: consecutive calls to `KalmanFilter.predict`
    advance the state and its error covariance, so the filter can predict several steps ahead and skip missing
    measurements. Before, they all returned the same prediction. `getStatePost()` and `getErrorCovPost()` return the
    predicted values between `predict` and `correct`, and the matrix returned by `correct` is overwritten by the next
    `predict` (#86).
  - [x] Task 2.3. In `whats-new.adoc`, section 1.9.0, add the equivalent 🐛 entry, linking to the Kalman filter page.
  - [x] Task 2.4. Run `/iru-update-docs` to check that the documentation matches the change and that the site builds.
