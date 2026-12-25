# Implementation Plan: Keyframe interpolators: step, linear, cubic Hermite and cubic Bézier (Issue #80)

## 1. Task summary

Source: GitHub issue #80
Base branch: develop
Evidence: text; target: pr

Animation files (glTF, COLLADA, OpenUSD) store keyframes (time, value) with an interpolation mode, and evaluate them on
every drawn frame. The current interpolators only handle one component, extrapolate, keep search state in the instance and
need at least two points. This change adds a small family of keyframe interpolators next to them, without touching them.

Decisions (open to challenge in review):

- **A new hierarchy, not subclasses of `BaseInterpolator`.** Its constructor needs two points, it only takes `double[]`,
  and `locate`/`hunt` write to the instance, against R5, R6 and R7. The issue allows it in its notes.
- **Linear mode is included**, although the issue does not list it (decided by the user): irurueta-geometry#153 expects
  the four modes from this issue.
- **Instances are immutable and hold no search state.** The caller passes the index of the last segment as a hint, and
  gets back the one that was used. Each thread keeps its own `int`, so one instance can be shared by any number of threads.
- **Arrays are referenced, not copied**, as the current interpolators do. The Javadoc says that they must not be modified.
- **`float[]` is read as it is.** Each value is widened to `double` when it is used, so there is no conversion of the array.
- **Holding is the default.** Linear and Hermite accept `extrapolate = true`, which continues the first or last segment.
  Step and Bézier always hold: a step has nothing to extrapolate, and the parameter of a Bézier curve is only defined
  in [0, 1]. The Javadoc of both says so.
- **Times must be finite and strictly increasing.** Otherwise the constructor throws `IllegalArgumentException`, as
  irurueta-geometry#153 requires. Decreasing times, which `BaseInterpolator` accepts, are not supported.
- **Bézier control points are clamped only in `x`**, to the interval of their segment, when evaluating. Their `y` is kept.
- **The `x` of a Bézier control point can be shared or given per component.** COLLADA gives each component its own
  (x, y) control points, so both layouts are accepted, told apart by the length of the array.
- **The Bézier parameter is solved in this package**, with Newton steps kept inside a bracket. The estimators of the
  `roots` package need a listener and keep state in the instance, so they cannot be used without creating objects.

Open clarifications: none

## Acceptance criteria coverage

| # | Criterion | Verification method | Covered by tasks | Evidence |
|---|---|---|---|---|
| 1 | "AC1 (R1, R2, R3). Each mode is tested against known values: at keyframes, between them, and with tangents that are zero (R2 then equals a smooth step between both values)." | unit tests `StepKeyframeInterpolatorTest`, `LinearKeyframeInterpolatorTest`, `HermiteKeyframeInterpolatorTest`, `BezierKeyframeInterpolatorTest` | Task 1.5, Task 2.2, Task 3.2, Task 4.4 | text |
| 2 | "AC2 (R3). A Bézier segment whose control points are at 1/3 and 2/3 of the interval in `x` gives the same values as the Hermite segment with the equivalent tangents, within 1e-12. For random monotonic segments, `x(s)` of the found parameter equals the given `x` within 1e-12." | unit tests `KeyframeInterpolatorTest` (comparison) and `BezierKeyframeInterpolatorTest` (parameter) | Task 4.4, Task 5.1 | text |
| 3 | "AC3 (R4). A track of 3 components gives the same values as three tracks of 1 component." | unit test `KeyframeInterpolatorTest`, for the four modes | Task 5.2 | text |
| 4 | "AC4 (R5). Before the first and after the last keyframe the result is the first and the last value. A track with one keyframe gives that value." | unit tests of the four modes | Task 1.5, Task 2.2, Task 3.2, Task 4.4 | text |
| 5 | "AC5 (R6). Evaluating a track repeatedly allocates no memory after setup, and several threads evaluating the same arrays give the same results as one." | unit test `KeyframeInterpolatorTest`, with the allocated bytes of the thread | Task 5.3, Task 5.4 | text |
| 6 | "AC6 (R8). Existing tests pass unchanged." | full test suite; `git diff develop` shows no change in existing classes or tests | Task 5.6 | text |
| 7 | derived (R7): `float[]` keyframes give exactly the same results as the same values in `double[]` | unit test `KeyframeInterpolatorTest` | Task 5.5 | text |
| 8 | "AC-DOC. The interpolation page and the changelog describe the new interpolators." | `/iru-update-docs`; the Antora build reports no warnings | Task 6 | none |

## 2. Current code state

Main code is under `src/main/java/com/irurueta/numerical/interpolation/`, tests under
`src/test/java/com/irurueta/numerical/interpolation/`.

- `BaseInterpolator` stores references to `xx` and `yy` (`double[]`), and saves `cor` and `jsav` in `locate` and `hunt`,
  which are `protected`. `interpolate(x)` picks one of them and calls the abstract `rawinterp(j, x)`. It does not check
  that x values are monotonic. `LinearInterpolator` and `CubicSplineInterpolator` extend it. None of them is modified.
- `InterpolationException` is checked. The new classes do not throw it: nothing can fail after the constructor, except
  invalid arguments (`IllegalArgumentException`).
- `irurueta-algebra`, `irurueta-statistics` and `irurueta-sorting` have no keyframe, Hermite or Bézier code to reuse.
- Documentation has one page per method under `docs/modules/ROOT/pages/algorithms/`, listed in `nav.adoc` and
  `algorithms.adoc`. There is no page for keyframes.
- Conventions (`CLAUDE.md`): Checkstyle main and test, PMD, CPD and SpotBugs at 0 without `CPD-OFF`; at most 8 parameters
  per method; `final` parameters, `final var` locals, named constants, seeded randomizers, no `System.out`; test names
  `method_whenCondition_expectedResult`; Javadoc on every member; overloads together; public before private. Review
  constructor validation and array sharing by hand, as SpotBugs does not check them. Maven needs JDK 21
  (`export JAVA_HOME=$(/usr/libexec/java_home -v 21)`).
- `build-info.properties` and `.secrets.baseline` were already modified before this work. They are generated output, not
  part of this change.

## 3. Implementation steps

### Group 1 — Base class and step mode

Parallelizable: yes (single task)

- [x] Task 1. Add the base of the keyframe interpolators and the step mode _(java)_ — KeyframeArray, DoubleKeyframeArray,
  FloatKeyframeArray, KeyframeInterpolator, StepKeyframeInterpolator; tests in KeyframeInterpolatorTest and
  StepKeyframeInterpolatorTest (38 passing, 100% line and branch coverage of the new classes, full suite 2642 passing with
  2 skipped). Checkstyle main and test, PMD, CPD and SpotBugs at 0.
  - [x] Task 1.1. Create the package-private interface `KeyframeArray`, a read-only view of a caller's array:
    `int length()` and `double get(int index)`, with static factories `of(double[])` and `of(float[])` backed by two
    package-private implementations. The factories throw `IllegalArgumentException` if the array is null. Arrays are not
    copied; `float` values are widened when read.
  - [x] Task 1.2. Create the public abstract class `KeyframeInterpolator` with a package-private constructor:
    ```java
    KeyframeInterpolator(final KeyframeArray x, final KeyframeArray values, final int components, final boolean extrapolate)

    public int getNumberOfKeyframes()
    public int getNumberOfComponents()
    public boolean isExtrapolating()

    /** Finds the segment by bisection. Returns the segment that was used. */
    public int interpolate(final double x, final double[] result, final int offset)

    /** Searches from the segment used last, which is faster when x changes little between calls. */
    public int interpolate(final double x, final int hint, final double[] result, final int offset)

    /** Writes the values at x, which is inside the segment, or outside when extrapolating. */
    abstract void evaluate(int segment, double x, double[] result, int offset);
    ```
    - Constructor checks (`IllegalArgumentException`): at least one keyframe, `components >= 1`,
      `values.length() == keyframes * components` (computed as `long`), and `x` finite and strictly increasing.
    - Provide a package-private static helper that checks the length of a companion array (tangents, control points).
    - `interpolate` throws `IllegalArgumentException` if `x` is NaN, `result` is null, or the components do not fit in
      `result` at `offset`. It writes nothing else than `result[offset .. offset + components - 1]`.
    - One keyframe: writes its value and returns 0.
    - `x` equal to the last keyframe writes the last value exactly, also when extrapolating. When not extrapolating,
      `x` before the first keyframe writes the first value, and after the last one writes the last value.
    - The returned segment is in `[0, max(0, keyframes - 2)]`. An interior keyframe belongs to the segment that it starts.
  - [x] Task 1.3. In the same class, add the search as private methods without state: `locate(x, low, high)` is a bisection
    (midpoint with `>>>`), and `hunt(x, hint)` doubles its step from the hint until `x` is bracketed and then calls
    `locate`. A hint out of range is not an error: it falls back to `locate` over the whole track. Do not copy the code of
    `BaseInterpolator`: times always increase here, so both are simpler, and CPD must stay at 0.
  - [x] Task 1.4. Create the public class `StepKeyframeInterpolator`, with constructors `(double[] x, double[] values, int
    components)` and `(float[] x, float[] values, int components)`. `evaluate` copies the values of the keyframe that
    starts the segment. It always holds.
  - [x] Task 1.5. Create `StepKeyframeInterpolatorTest` and `KeyframeInterpolatorTest`:
    - step: at each keyframe, between them, just before the next one (`Math.nextDown`), out of range, one keyframe;
    - every invalid argument of the constructor and of `interpolate`, one test per case (including NaN, infinite, equal and
      decreasing times);
    - the search: with every hint in `[-1, keyframes]` and random `x`, the result and the returned segment are the same as
      without a hint;
    - the values of `result` outside the written range do not change.
  - [x] Task 1.6. Run both tests through the `iru-gate-runner` agent:
    `Skill({skill: "iru-java-test", args: "com.irurueta.numerical.interpolation.*Keyframe*"})`.

### Group 2 — Linear, Hermite and Bézier modes

Parallelizable: yes

- [x] Task 2. Add the linear mode _(java)_ — LinearKeyframeInterpolator; tests in
  LinearKeyframeInterpolatorTest (19 passing, 100% line and branch coverage). Checkstyle main and test, PMD, CPD and
  SpotBugs at 0; full suite 2710 passing with 2 skipped.
  - [x] Task 2.1. Create the public class `LinearKeyframeInterpolator`, with constructors `(x, values, components)` and
    `(x, values, components, boolean extrapolate)`, each for `double[]` and `float[]`. With `s = (x - x[k]) / d`, the
    value is `v[k] + s * (v[k+1] - v[k])`.
  - [x] Task 2.2. Create `LinearKeyframeInterpolatorTest`: at keyframes, at known points between them, out of range holding
    and extrapolating, one keyframe (also with `extrapolate`), and the getters.
- [x] Task 3. Add the cubic Hermite mode with given tangents _(java)_ — HermiteKeyframeInterpolator; tests in
  HermiteKeyframeInterpolatorTest (17 passing, 100% line and branch coverage). Checkstyle main and test, PMD, CPD and
  SpotBugs at 0.
  - [x] Task 3.1. Create the public class `HermiteKeyframeInterpolator`, with constructors `(x, values, inTangents,
    outTangents, components)` and the same with `boolean extrapolate`, each for `double[]` and `float[]`. Both arrays of
    tangents have the length of `values`; otherwise `IllegalArgumentException`. `evaluate` is the formula of R2, where the
    tangents are multiplied by `d`. The Javadoc has the formula, says that it is the `CUBICSPLINE` of glTF 2.0, that the
    first in-tangent and the last out-tangent are not used, and that glTF interleaves in-tangent, value and out-tangent, so
    they have to be separated when reading.
  - [x] Task 3.2. Create `HermiteKeyframeInterpolatorTest`:
    - at keyframes the values are exact;
    - a cubic polynomial with its own derivatives as tangents is reproduced between keyframes that are not evenly spaced
      (this fails if `d` is left out), and out of range when extrapolating;
    - zero tangents equal `v0 + (3s² - 2s³)(v1 - v0)`;
    - different in and out tangents in the same keyframe are each used on their side;
    - holding out of range, one keyframe, and tangents of the wrong length.
- [x] Task 4. Add the cubic Bézier mode in (x, y) _(java)_ — BezierKeyframeInterpolator; tests in
  BezierKeyframeInterpolatorTest (32 passing, 100% line and 96.7% branch coverage, 29/30). Checkstyle main and test,
  PMD, CPD and SpotBugs at 0.
  - [x] Task 4.1. Create the public class `BezierKeyframeInterpolator`, with constructors for `double[]` and `float[]`:
    ```java
    /** Control points are given per segment: there is one segment less than keyframes. */
    public BezierKeyframeInterpolator(final double[] x, final double[] values,
            final double[] startControlX, final double[] startControlY,
            final double[] endControlX, final double[] endControlY, final int components)
    ```
    - The `Y` arrays have `segments * components` values. The `X` arrays have either `segments` values, shared by all
      components, or `segments * components`. Both `X` arrays must use the same layout. Otherwise
      `IllegalArgumentException`. Control points that are not finite are not checked, and the Javadoc says so.
    - With shared `x`, the parameter is solved once per evaluation; otherwise once per component.
  - [x] Task 4.2. Add the package-private static method `solveParameter(final double u, final double u1, final double u2)`,
    which returns `s` in [0, 1] with `3(1-s)²s u1 + 3(1-s)s² u2 + s³ = u`. All values are relative to the segment:
    `u = (x - x[k]) / d`, with `u1` and `u2` already clamped to [0, 1], so the curve never goes back in `x`.
    - Start from `s = u`. Keep a bracket that starts at [0, 1]. Take a Newton step, or bisect when the step leaves the
      bracket or the derivative is zero.
    - Finish when the residual is at most `4 * Math.ulp(1.0)`, when `s` or the bracket no longer change, or after a fixed
      maximum number of iterations, so that it always ends (also with NaN control points).
    - Then evaluate `y(s)` in the Bernstein form, which is exact at both ends.
  - [x] Task 4.3. Add the static factories `fromHermite(x, values, startTangentsX, startTangentsY, endTangentsX,
    endTangentsY, components)` for `double[]` and `float[]`, with 2D tangents per segment and the same layouts:
    `C1 = P0 + T0 / 3`, `C2 = P1 - T1 / 3`. They create four `double[]` with the control points once, also for `float[]`;
    the Javadoc documents this cost. The times and values are still not copied. Share the conversion through `KeyframeArray`.
  - [x] Task 4.4. Create `BezierKeyframeInterpolatorTest`:
    - known values: at keyframes, at the middle of a symmetric ease-in-out segment, and a point computed by choosing `s`
      first and evaluating `x(s)` and `y(s)`;
    - for at least 1000 random segments with `u1` and `u2` in [0, 1] and random `u`, the residual of `solveParameter` is
      below 1e-12, and the same through `x(s)` in the units of the track, with intervals of up to 10;
    - hard cases of `solveParameter`: `u1 = 0`, `u2 = 1`, `u1 = 1` with `u2 = 0` (flat at the middle), `u` at 0, 1 and next
      to both;
    - control points outside the interval give the same result as control points at its ends;
    - shared and per-component `x` give the same result for equal values, and differ when the `x` differ;
    - `fromHermite` gives the same result as the constructor with the control points computed by hand;
    - out of range, one keyframe with empty control points, and every wrong length.

### Group 3 — Checks across all modes

Parallelizable: yes (single task)

- [x] Task 5. Test the behaviour shared by the four modes and validate the change _(java)_ — tests in
  KeyframeInterpolatorTest (46 passing) and package-info.java updated; full suite 2731 passing with 2 skipped (opt-in
  benchmarks); new classes 100% line coverage, 100% branch except Bézier 96.7% (29/30). Checkstyle main and test, PMD,
  CPD and SpotBugs at 0. The mocks in KeyframeInterpolatorTest use the subclass mock maker, so that inline
  instrumentation does not make the allocation test fail.
  - [x] Task 5.1. In `KeyframeInterpolatorTest`, compare for random tracks a Bézier track with control points at 1/3 and 2/3
    of each interval with the Hermite track of equivalent tangents (`C1y = v0 + d b / 3`, `C2y = v1 - d a / 3`), within
    1e-12.
  - [x] Task 5.2. For the four modes, compare a random track of 3 components with three tracks of 1 component: equal results,
    also at a non-zero `offset`. For Bézier, with both layouts of `x`.
  - [x] Task 5.3. For the four modes, after a warm-up, measure `com.sun.management.ThreadMXBean#getCurrentThreadAllocatedBytes`
    around 100 000 evaluations, with and without hint. The total must be below 0.1 bytes per evaluation, so that a fixed
    cost of the virtual machine does not fail the test and one object per evaluation does. Skip with an assumption if the
    virtual machine does not support the measure.
  - [x] Task 5.4. For the four modes, evaluate one shared instance from several threads, each with its own hint, result array
    and order of `x` values, and compare with the results of a single thread: exactly equal.
  - [x] Task 5.5. For the four modes, compare `float[]` keyframes with the same values widened to `double[]`: exactly equal.
  - [x] Task 5.6. Update the description in `package-info.java`. Run the full suite through the `iru-gate-runner` agent, and
    check that Checkstyle (main and test), PMD, CPD and SpotBugs stay at 0, that coverage of the new classes is at least
    80%, and that `git diff develop` shows no change in the existing interpolators or in existing tests.

### Group 4 — Documentation

Parallelizable: yes (single task)

- [x] Task 6. Document the keyframe interpolators with `/iru-update-docs` — new page keyframe-interpolation.adoc, nav.adoc,
  algorithms.adoc, whats-new.adoc, CHANGELOG.md and CLAUDE.md updated; Antora build with 0 warnings and errors; the Java
  examples of the page compile and run against target/classes. No tests, coverage or analysis apply.
  - [x] Task 6.1. Create `docs/modules/ROOT/pages/algorithms/keyframe-interpolation.adoc`: when to use it instead of the other
    interpolators, the formulas of the four modes, how the Bézier parameter is found and control points are clamped, layout
    of the arrays, behaviour out of range, use from several threads with a hint, `float` keyframes, and a Java example of
    the loop of an animation. Add it to `nav.adoc` and to the interpolation section of `algorithms.adoc`.
  - [x] Task 6.2. Add an entry to `whats-new.adoc` (1.9.0) and to `CHANGELOG.md` (`Added`, with #80), and mention the new classes
    in the `interpolation` line of the package map of `CLAUDE.md`.
  - [x] Task 6.3. Build the Antora site and check that it reports no warnings.
