# Implementation Plan: RANSAC must ignore the sign of residuals (Issue #84)

## 1. Task summary

Source: GitHub issue #84
Base branch: develop
Evidence: text; target: pr

`RANSACRobustEstimator` compares the raw residual returned by its listener with the threshold (`error <= threshold`), so
any negative residual counts as an inlier. The other four robust estimators take the absolute value of the residual
first. A listener that returns signed residuals therefore gets wrong inliers with RANSAC only, and nothing reports it.
All five estimators must treat the sign in the same way.

Choices made on the user's behalf (challenge during review):

- **Fix the code, not only the Javadoc.** The ticket accepts either. Taking `Math.abs` in RANSAC matches the other four
  estimators and corrects existing listeners without any change on their side. Documentation alone would keep the silent
  failure.
- **The Javadoc is clarified too.** `computeResidual` is declared once, in `LMedSRobustEstimatorListener`, and inherited
  by the other four listeners, so one edit there covers them all.
- **The residuals kept by RANSAC become absolute values**, as the ticket suggests. `getInliersData().getResiduals()`
  changes only for listeners that return negative residuals.
- **A regression test is added for each of the five estimators.** Only the RANSAC one fails today. The other four protect
  the behaviour the ticket expects of all of them, which no test covers now.

There is no public API change.

Open clarifications: none

## Acceptance criteria coverage

| # | Criterion | Verification method | Covered by tasks | Evidence |
|---|---|---|---|---|
| 1 | "AC1. A listener returning `-x` gives the same inliers with RANSAC as one returning `x`, or the Javadoc of the listener states that residuals must be non-negative." | unit test `RANSACRobustEstimatorTest#estimate_whenNegativeResiduals_returnsSameResultAsPositiveResiduals` | Task 1.1, Task 1.3 | text |
| 2 | "AC2. A test covers a listener that returns negative residuals." | the same unit test, which must fail before the fix and pass after it | Task 1.3 | text |
| 3 | derived: "The five robust estimators treat the sign of a residual in the same way." | the equivalent unit test in the MSAC, PROSAC, LMedS and PROMedS test classes | Task 1, Task 2 | text |

## 2. Current code state

Main sources, in `src/main/java/com/irurueta/numerical/robust/`:

- `RANSACRobustEstimator.java`, `estimate()`, line 259: `final var error = listener.computeResidual(iterResult, i);`.
  `error` is used for the inlier check (line 260) and stored in `residuals[i]` (line 274).
- `MSACRobustEstimator.java` (line 327) and `PROSACRobustEstimator.java` (line 484) already use
  `Math.abs(listener.computeResidual(iterResult, i))`.
- `LMedSRobustEstimator` and `PROMedSRobustEstimator` use `RobustEstimatorUtils.computeAbsoluteResiduals` (line 144).
- `LMedSRobustEstimatorListener.java` (lines 55-64) declares `computeResidual`. The listeners form a chain
  (LMedS, RANSAC, then MSAC and PROSAC, then PROMedS), so all inherit its Javadoc, which does not mention the sign.

Tests, in `src/test/java/com/irurueta/numerical/robust/`:

- The five `*RobustEstimatorTest` classes share the same private helpers: `createSamples`, `randomNumSamples`,
  `createListener`, `createSeededEstimator`, `assertSameInliersData` and a static `computeResidual(samples, params, i)`
  that returns `Math.abs(...)`. No test uses negative residuals.
- Seeded estimators (`setSeed`, issue #66) pick the same subsets on each run, so two runs can be compared exactly.

Documentation: `docs/modules/ROOT/pages/algorithms/ransac-robust-estimation.adoc` (inlier formula on line 28, diagram on
line 55), `docs/modules/ROOT/pages/algorithms/robust-estimation-framework.adoc` (`computeResidual` on line 110),
`docs/modules/ROOT/pages/whats-new.adoc` (1.9.0 unreleased) and `CHANGELOG.md` (`[Unreleased]`, `### Fixed`).

## 3. Implementation steps

### Group 1: fix and regression tests

Parallelizable: yes (the tasks touch different files, and the Task 2 tests pass with the current code)

- [x] Task 1. Take the absolute value of residuals in `RANSACRobustEstimator` _(java)_ — implemented, test added in RANSACRobustEstimatorTest (failed before fix, passes after). RANSACRobustEstimator coverage 95.6% line, 81.6% branch; full suite 2778 run, 0 failures, 2 skipped; Javadoc verified; Checkstyle main and test, PMD, CPD and SpotBugs at 0.
  - [x] Task 1.1. In `RANSACRobustEstimator.java`, `estimate()`, change line 259 to
    `final var error = Math.abs(listener.computeResidual(iterResult, i));`. This covers both the inlier check and the
    kept residuals. Change nothing else in the method.
  - [x] Task 1.2. In `LMedSRobustEstimatorListener.java`, extend the Javadoc of `computeResidual`: the residual may have
    any sign, because the robust estimators only use its absolute value, and it must be in the same units as the
    threshold when the estimator uses one.
  - [x] Task 1.3. In `RANSACRobustEstimatorTest.java`, add
    `estimate_whenNegativeResiduals_returnsSameResultAsPositiveResiduals`, with Javadoc, next to the other seeded
    tests. Run it before Task 1.1 to confirm that it fails, then again after it.
    ```java
    final var samples = createSamples(randomNumSamples(), PERCENTAGE_OUTLIER);
    final var estimator1 = createSeededEstimator(samples);
    final var estimator2 = createSeededEstimator(samples);
    final var listener = createListener(samples, THRESHOLD);
    // doAnswer, because when(...) would call the answer already stubbed with null arguments
    doAnswer((final var invocation) -> -computeResidual(samples,
            invocation.getArgument(0), invocation.getArgument(1)))
            .when(listener).computeResidual(any(), anyInt());
    estimator2.setListener(listener);

    final var params1 = estimator1.estimate();
    final var params2 = estimator2.estimate();

    assertArrayEquals(params1, params2, 0.0);
    assertSameInliersData(estimator1, estimator2);
    assertEquals(estimator1.getNIters(), estimator2.getNIters());
    // outliers are still rejected
    assertTrue(estimator2.getBestInliersData().getNumInliers() < samples.numSamples());
    ```
- [x] Task 2. Cover negative residuals in the other four robust estimators _(java)_ — tests added to the MSAC, PROSAC, LMedS and PROMedS test classes, all passing (robust estimator tests 381 run, 0 failures). No production change in these classes; Checkstyle main and test, PMD, CPD and SpotBugs at 0.
  - [x] Task 2.1. Add the same test to `MSACRobustEstimatorTest.java`, adapted to its helpers.
  - [x] Task 2.2. Add the same test to `PROSACRobustEstimatorTest.java`, adapted to its helpers.
  - [x] Task 2.3. Add the same test to `LMedSRobustEstimatorTest.java`, adapted to its helpers (`createListener` takes
    no threshold).
  - [x] Task 2.4. Add the same test to `PROMedSRobustEstimatorTest.java`, adapted to its helpers.

Group validation: run the five `*RobustEstimatorTest` classes and the `*PolynomialRobustEstimatorTest` classes through
the `iru-gate-runner` agent with `iru-java-test`, then coverage, Javadoc and code quality (Checkstyle main and test, PMD,
CPD and SpotBugs all stay at 0; use JDK 21).

### Group 2: documentation

Parallelizable: yes (single task)

- [x] Task 3. Document the fix — updated CHANGELOG.md, whats-new.adoc, ransac-robust-estimation.adoc and robust-estimation-framework.adoc; Antora site built and 45 Mermaid diagrams passed. No tests, coverage or code-quality change (documentation only).
  - [x] Task 3.1. In `CHANGELOG.md`, `[Unreleased]`, `### Fixed`, add an entry: `RANSACRobustEstimator` uses the absolute
    value of the residuals, as the other robust estimators do. Before, any negative residual counted as an inlier. The
    residuals kept in its inliers data are absolute values too (#84).
  - [x] Task 3.2. In `whats-new.adoc`, section 1.9.0, add the equivalent 🐛 entry.
  - [x] Task 3.3. In `ransac-robust-estimation.adoc`, write the inlier formula with the absolute value of the residual
    and update the diagram text to match. In `robust-estimation-framework.adoc`, say in the `computeResidual` item that
    the sign is ignored by the five algorithms.
  - [x] Task 3.4. Run `/iru-update-docs` to check that the documentation matches the change and that the site builds.
