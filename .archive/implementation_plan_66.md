# Implementation Plan: Allow seeding the subset selector of the robust estimators (Issue #66)

## 1. Task summary

Source: GitHub issue #66
Base branch: develop
Evidence: text; target: pr

The robust estimators (RANSAC, LMedS, MSAC, PROSAC, PROMedS) pick random subsets through `SubsetSelector.create(int)`.
That factory builds a `FastRandomSubsetSelector`, which creates an unseeded `UniformRandomizer` (`new Random()`). Nothing
lets a caller supply a seed, so a robust estimation cannot be reproduced. Downstream libraries (`irurueta-ar` #55) need
reproducible estimations for their tests and benchmarks. The change adds an optional seed. Without a seed, behaviour
stays as it is.

Decisions confirmed with the user on 2026-12-21:
- **API: a `long` seed only.** No `Random`/`UniformRandomizer` injection.
  - `RobustEstimator` gets `getSeed()` / `setSeed(Long)`. `null` means unseeded and is the default. The setter throws
    `LockedException` while an estimation is running.
  - `SubsetSelector.create(int, long)` and a `FastRandomSubsetSelector(int, long)` constructor build a seeded selector.
- **The seed is re-applied at the start of every `estimate()`.** Repeated runs on the same instance and data therefore
  return the same result, not only the first run after construction.
- **Polynomial robust estimators are included.** `PolynomialRobustEstimator` gets the same `getSeed()` /
  `setSeed(Long)` and all five subclasses pass it on to the inner robust estimator.

Choices made on the user's behalf (challenge during review):
- **Seeded runs create a fresh selector at each estimate.** In `ConfidenceRobustEstimator.prepareSubsetSelector`, a
  non-null seed makes the estimator call `SubsetSelector.create(totalSamples, seed)` on every estimation. This is simpler
  and safer than adding a public re-seed method to `SubsetSelector`. Creating the object is negligible next to an
  estimation. The unseeded path keeps today's lazy create-then-reuse behaviour exactly.
- **`Long` (boxed) rather than `long` plus a flag.** `null` reads naturally as "unseeded" and keeps the API to one
  getter and one setter. Setting `null` restores the unseeded behaviour.
- **Fix the misleading Javadoc of `FastRandomSubsetSelector.DEFAULT_SEED_RANDOMIZER_WITH_TIME`.** It claims that
  disabling time seeding gives the same result on every execution, which is false: `new Random()` is seeded from the
  clock. The Javadoc of the `seedRandomizerWithTime` constructor and of `createRandomizer` is corrected as well. No
  behaviour change.
- This is an additive, non-breaking public API change, so it goes in the `[Unreleased]` "Added" section of
  `CHANGELOG.md` and in a new `== 1.8.0` (unreleased) entry of `whats-new.adoc`.

Open clarifications: none

## Acceptance criteria coverage

| # | Criterion | Verification method | Covered by tasks | Evidence |
|---|---|---|---|---|
| 1 | "A robust estimator configured with the same seed and the same data returns the same result on every run." | unit tests: two estimators with the same seed, and two `estimate()` calls on one instance, give equal results and inliers (`RANSAC/LMedS/MSAC/PROSAC/PROMedSRobustEstimatorTest`, the 5 `*PolynomialRobustEstimatorTest`); same seed gives the same subsets (`FastRandomSubsetSelectorTest`, `SubsetSelectorTest`) | Task 1, Task 2, Task 3 | text |
| 2 | "Without a seed, behaviour is unchanged." | unit tests: default `getSeed()` is `null`; after `setSeed(null)`, `create(int)` still returns an unseeded `FastRandomSubsetSelector`; all existing estimator tests pass unchanged | Task 1, Task 2, Task 3 | text |
| 3 | "The API is covered by tests and documented (Javadoc, docs, `CHANGELOG.md`)." | Javadoc audit (`iru-java-javadoc`), JaCoCo coverage ≥ 80% on changed classes, `CHANGELOG.md` + Antora pages updated, `/iru-update-docs` | Task 1, Task 2, Task 3, Task 4 | text |

## 2. Current code state

- `src/main/java/com/irurueta/numerical/robust/SubsetSelector.java`: an abstract base. Its static
  `create(int numSamples)` (line 196) returns `new FastRandomSubsetSelector(numSamples)`. It has no seeded overload.
- `src/main/java/com/irurueta/numerical/robust/FastRandomSubsetSelector.java`:
  - It has two constructors, `(int)` and `(int, boolean seedRandomizerWithTime)`.
  - The private `createRandomizer(boolean)` does `new UniformRandomizer()` and calls `setSeed(System.currentTimeMillis())`
    only when the flag is true.
  - The protected `getRandomizer()` returns the randomizer.
  - The Javadoc of `DEFAULT_SEED_RANDOMIZER_WITH_TIME` is misleading.
- `irurueta-statistics` 1.4.2 already provides `UniformRandomizer(Random)` and `Randomizer#setSeed(long)`. Reuse them:
  `new UniformRandomizer(new Random(seed))`. No new dependency is needed.
- `src/main/java/com/irurueta/numerical/robust/RobustEstimator.java`: the public abstract base.
  - It holds `listener`, `volatile boolean locked` and `progressDelta`.
  - Setters check `isLocked()` and throw `LockedException`.
  - Robust estimators are single-threaded by contract, so the new seed field needs no `volatile`.
- `src/main/java/com/irurueta/numerical/robust/ConfidenceRobustEstimator.java`: the package-private base of all five
  algorithms.
  - `prepareSubsetSelector(int)` (around line 227) creates the selector lazily with `SubsetSelector.create(totalSamples)`
    and reuses it on later estimations, only calling `setNumSamples`.
  - It is called from `RANSAC/LMedS/MSAC/PROSAC/PROMedSRobustEstimator.estimate()`.
- `src/main/java/com/irurueta/numerical/polynomials/estimators/PolynomialRobustEstimator.java`: the public abstract
  base.
  - It holds the protected `confidence`, `maxIterations`, `progressDelta`, `locked` and so on, with getters and
    setters that throw `LockedException`.
  - Each subclass's `estimate()` builds a new inner `*RobustEstimator<Polynomial>` and copies confidence, maxIterations
    and progressDelta into it. Example: `RANSACPolynomialRobustEstimator.estimate()`, around line 195.
- Tests:
  - `src/test/java/com/irurueta/numerical/robust/` has `FastRandomSubsetSelectorTest`, `SubsetSelectorTest`,
    `RobustEstimatorTest` and one `*RobustEstimatorTest` per algorithm.
  - `src/test/java/com/irurueta/numerical/polynomials/estimators/` has `PolynomialRobustEstimatorTest` and one
    `*PolynomialRobustEstimatorTest` per algorithm.
  - Every test class already has a `private static final long SEED` and follows the issue #57 conventions: test names
    are `method_whenCondition_expectedResult`, every test has Javadoc, constants are named, Mockito is used for
    listeners and `final var` is the norm.
- Docs:
  - `CHANGELOG.md` has an empty `## [Unreleased]` section.
  - Antora pages live in `docs/modules/ROOT/pages/`: `whats-new.adoc`, `algorithms/robust-estimation-framework.adoc`
    (the shared estimator contract) and the per-algorithm `algorithms/{ransac,lmeds,msac,prosac,promeds}-robust-estimation.adoc`,
    each with a "Library implementation" section.
- Conventions (`CLAUDE.md`):
  - Checkstyle main and test, PMD, CPD and SpotBugs must all stay at 0.
  - Parameters are `final`. A parameter that would hide a field is named `newX`, except in setters, which `HiddenField`
    ignores.
  - Magic numbers become constants.
  - Public members come before private ones.
  - Every `*Test` class has Javadoc on every member.
  - SpotBugs `EI_*` and `CT_CONSTRUCTOR_THROW` are excluded project-wide, so review constructor validation by hand.

## 3. Implementation steps

### Group 1 — Seedable subset selector

Parallelizable: yes (single task)

- [x] Task 1. Add seeded construction to the subset selectors _(java)_ — FastRandomSubsetSelector, SubsetSelector and their tests; 96% line coverage on FastRandomSubsetSelector, SubsetSelector fully covered; Checkstyle main/test and PMD at 0.
  - [x] Task 1.1. In `FastRandomSubsetSelector.java`:
    - Add a public constructor `FastRandomSubsetSelector(final int numSamples, final long seed)`. It calls
      `super(numSamples)`, sets `randomizer = new UniformRandomizer(new Random(seed))` and initialises `selectedIndices`.
      Its Javadoc states that two selectors built with the same seed and number of samples produce the same sequence of
      subsets, and that it throws `IllegalArgumentException` if `numSamples` is zero or negative.
    - Keep the constructors in overload order, so that `(int, long)` and `(int, boolean)` are contiguous.
    - Correct the Javadoc of `DEFAULT_SEED_RANDOMIZER_WITH_TIME`, of the `(int, boolean)` constructor and of
      `createRandomizer`. Without time seeding, the randomizer uses a default-seeded `java.util.Random`, so results are
      **not** reproducible. Callers who need reproducibility should use the seeded constructor.
    - Do not change behaviour.
  - [x] Task 1.2. In `SubsetSelector.java`, add `public static SubsetSelector create(final int numSamples, final long seed)`
    after the existing `create(int)`, returning `new FastRandomSubsetSelector(numSamples, seed)`. Its Javadoc covers the
    seed and the same `IllegalArgumentException`.
  - [x] Task 1.3. Tests in `FastRandomSubsetSelectorTest`. Name each test `method_whenCondition_expectedResult`, give it
    Javadoc and use named constants:
    - The `(int, long)` constructor sets `numSamples`, its type and a non-null randomizer.
    - The `(int, long)` constructor throws `IllegalArgumentException` for 0 samples.
    - Two selectors with the same seed return identical `computeRandomSubsets` sequences over several draws, and
      identical `computeRandomSubsetsInRange` sequences.
    - Selectors with different seeds give different sequences for at least one of N draws. Use a fixed pair of seeds
      so that the test is deterministic.
  - [x] Task 1.4. Tests in `SubsetSelectorTest`:
    - `create(int, long)` returns a `FastRandomSubsetSelector` with the given number of samples.
    - `create(int, long)` rejects 0 samples.
    - Two `create(n, seed)` instances give equal subsets.
  - [x] Task 1.5. Run the tests through the `iru-gate-runner` agent:
    `Skill({skill: "iru-java-test", args: "FastRandomSubsetSelectorTest,SubsetSelectorTest"})`.

### Group 2 — Seed on the generic robust estimators

Parallelizable: yes (single task; depends on Group 1's `SubsetSelector.create(int, long)`)

- [x] Task 2. Add the seed property to `RobustEstimator` and use it when preparing the subset selector _(java)_ — done: RobustEstimator, ConfidenceRobustEstimator and 6 test classes updated; RobustEstimator 100% line coverage, ConfidenceRobustEstimator 46/48 lines; Checkstyle main/test, PMD, CPD, SpotBugs at 0; full suite green.
  - [x] Task 2.1. In `RobustEstimator.java`:
    - Add `protected Long seed;` next to the other fields, with Javadoc that says `null` means unseeded. Initialise it to
      `null` in both constructors, or leave the default.
    - Add `public Long getSeed()`.
    - Add `public void setSeed(final Long seed) throws LockedException`. It throws `LockedException` when `isLocked()`.
      Its Javadoc states that a non-null seed is applied again at the start of each `estimate()`, so the same seed and
      data always give the same result, and that `null` restores unseeded, non-reproducible sampling.
    - Place both methods with the other public getters and setters, for example after `setProgressDelta`.
  - [x] Task 2.2. In `ConfidenceRobustEstimator.prepareSubsetSelector(int)`:
    - When `getSeed() != null`, always assign `subsetSelector = SubsetSelector.create(totalSamples, getSeed())`, so the
      sequence restarts on every estimation.
    - Otherwise keep the current lazy create-or-`setNumSamples` logic unchanged.
    - Update the method's Javadoc.
    ```java
    void prepareSubsetSelector(final int totalSamples) {
        final var currentSeed = getSeed();
        if (currentSeed != null) {
            // seeded: restart the random sequence on every estimation so runs are reproducible
            subsetSelector = SubsetSelector.create(totalSamples, currentSeed);
        } else if (subsetSelector == null) {
            subsetSelector = SubsetSelector.create(totalSamples);
        } else {
            subsetSelector.setNumSamples(totalSamples);
        }
    }
    ```
  - [x] Task 2.3. Tests in `RobustEstimatorTest`:
    - `getSeed` is `null` by default.
    - `setSeed` stores the value.
    - `setSeed(null)` clears it.
    - `setSeed` throws `LockedException` when the estimator is locked. Follow the existing way that the locked tests in
      that class force `locked`.
  - [x] Task 2.4. Reproducibility tests in each of `RANSACRobustEstimatorTest`, `LMedSRobustEstimatorTest`,
    `MSACRobustEstimatorTest`, `PROSACRobustEstimatorTest` and `PROMedSRobustEstimatorTest`:
    - Reuse each class's existing line-fitting fixture and its listener helper, with outliers generated from that
      class's `SEED` randomizer.
    - `estimate_whenSameSeed_returnsSameResult`: two estimators with the same seed (a named constant `ESTIMATOR_SEED`)
      return equal results and equal inliers data (bitsets and residuals) and equal `getNIters()`.
    - `estimate_whenCalledTwiceWithSeed_returnsSameResult`: one seeded instance called twice gives equal results.
    - `setSeed` / `getSeed` work through the subclass. Only add this if the base test does not already cover it
      sufficiently.
    - Existing unseeded tests stay untouched. This proves that behaviour is unchanged without a seed.
  - [x] Task 2.5. Run the tests through the `iru-gate-runner` agent:
    `Skill({skill: "iru-java-test", args: "com.irurueta.numerical.robust.*Test"})`.

### Group 3 — Seed on the polynomial robust estimators

Parallelizable: yes (single task; depends on Group 2's `RobustEstimator#setSeed`)

- [x] Task 3. Expose and forward the seed in the polynomial robust estimators _(java)_
  - [x] Task 3.1. In `PolynomialRobustEstimator.java`:
    - Add `protected Long seed;`, with Javadoc, next to the other protected fields.
    - Add `public Long getSeed()`.
    - Add `public void setSeed(final Long seed) throws LockedException`, which throws `LockedException` when locked,
      exactly as the other setters do.
    - The Javadoc mirrors `RobustEstimator#setSeed`.
  - [x] Task 3.2. In each `estimate()` of `RANSACPolynomialRobustEstimator`, `LMedSPolynomialRobustEstimator`,
    `MSACPolynomialRobustEstimator`, `PROSACPolynomialRobustEstimator` and `PROMedSPolynomialRobustEstimator`, add
    `innerEstimator.setSeed(seed);` next to `setConfidence`, `setMaxIterations` and `setProgressDelta`.
    - If CPD reports the five copy blocks as duplicated, move the shared configuration into a package-private helper in
      `PolynomialRobustEstimator`, for example
      `void configureInnerEstimator(final ConfidenceRobustEstimator<Polynomial> inner)`. Check visibility first:
      `ConfidenceRobustEstimator` is package-private to `robust`, so use the public setters on each concrete type or a
      helper taking `RobustEstimator<Polynomial>` and the confidence/maxIterations setters per type. Do not use
      `// CPD-OFF`.
  - [x] Task 3.3. Tests:
    - `PolynomialRobustEstimatorTest`: the seed defaults to `null`, `setSeed` stores and clears it, and `setSeed`
      throws `LockedException` while locked, if the class's existing locked-test pattern allows it.
    - In each of the 5 `*PolynomialRobustEstimatorTest`, add `estimate_whenSameSeed_returnsSameResult`: two estimators
      with the same seed on the same evaluations, including outliers, return polynomials with equal coefficients. Use
      `assertArrayEquals` with zero tolerance, since the computation is identical.
  - [x] Task 3.4. Run the tests through the `iru-gate-runner` agent:
    `Skill({skill: "iru-java-test", args: "com.irurueta.numerical.polynomials.estimators.*PolynomialRobustEstimatorTest"})`.

### Group 4 — Documentation

Parallelizable: yes (single task; documents the API from Groups 1–3)

- [x] Task 4. Document the seed API
  (Group 4 done: CHANGELOG.md, whats-new.adoc, robust-estimation-framework.adoc updated; Antora build clean.)
  - [x] Task 4.1. `CHANGELOG.md`, under `## [Unreleased]` → `### Added`: robust estimators and polynomial robust
    estimators accept an optional seed (`setSeed(Long)`, re-applied on each `estimate()` for reproducible results), plus
    `SubsetSelector.create(int, long)` and `FastRandomSubsetSelector(int, long)` (#66). Under `### Fixed`, or
    `### Changed`: corrected Javadoc of `FastRandomSubsetSelector.DEFAULT_SEED_RANDOMIZER_WITH_TIME`.
  - [x] Task 4.2. `docs/modules/ROOT/pages/whats-new.adoc`: add a `== 1.8.0 (unreleased)` entry at the top with a
    ✨ bullet for seedable robust estimators.
  - [x] Task 4.3. `docs/modules/ROOT/pages/algorithms/robust-estimation-framework.adoc`: add a short "Reproducible
    estimations" section covering `setSeed(Long)` / `getSeed()`, the per-estimate re-seeding, `null` for unseeded
    behaviour, the polynomial estimators, and a short Java snippet. Add a one-line xref from each algorithm's "Library
    implementation" section only if it fits the page style.
  - [x] Task 4.4. Run `/iru-update-docs` to check that the Antora pages reflect the branch's changes and that the site
    builds.
