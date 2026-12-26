# Implementation Plan: Keyframe interpolation of unit quaternions with slerp (Issue #82)

## 1. Task summary

Source: GitHub issue #82
Base branch: develop
Evidence: text; target: pr

The keyframe interpolators interpolate each component independently. For rotations in linear mode, `irurueta-geometry`
lets `LinearKeyframeInterpolator` compute the four rotation components, and then overwrites them with its own slerp. This
change adds a keyframe interpolator that computes four of the components as a unit quaternion with slerp, through the
shortest path, and the rest linearly, so nothing is computed twice.

Decided by the user:

- **R1 is implemented, not R2.** The quaternion can be at any position of a larger value, because in `irurueta-geometry` a
  transformation is translation (3), rotation (4) and scale (1), and a camera has 12 components. There is no public
  method for the segment and factor.

Choices made on the user's behalf (challenge them in review):

- **One quaternion per value.** Tracks with several quaternions use one interpolator for each.
- **The order of the four components does not matter.** Slerp treats them all alike, so the scalar can be first
  (`irurueta-geometry`) or last (glTF).
- **The quaternion written is always unit**, also at keyframes, out of range and with one keyframe. Keyframes do not need
  to be unit: they are normalised when they are read. The arrays are not modified.
- **Quaternions whose norm is zero or not finite are rejected** by the constructor with `IllegalArgumentException`, as
  they have no rotation. This way evaluating never fails.
- **At a keyframe, the quaternion has the sign of that keyframe.** Inside a segment the sign is the one of its first
  keyframe. If the next one has the opposite sign, the components change sign when reaching it, but the rotation is the
  same. Aligning the signs would need a copy of the values; the Javadoc says it, so callers can align them before.
- **`extrapolate` is supported**, as in the linear mode: the rotation continues at the same angular speed.
- **The angle is computed with `atan2`**, not `acos`, so it is accurate for close quaternions and needs no threshold below
  which a different formula is used.

Open clarifications: none

## Acceptance criteria coverage

| # | Criterion | Verification method | Covered by tasks | Evidence |
|---|---|---|---|---|
| 1 | "AC1. Results match a reference slerp at keyframes, between them and out of range; `q` followed by `-q` does not turn." | unit test `SlerpKeyframeInterpolatorTest` | Task 1.4, Task 1.5 | text |
| 2 | "AC2. Repeated evaluation allocates no memory." | unit test `KeyframeInterpolatorTest#interpolate_whenEvaluatedRepeatedly_doesNotAllocate`, slerp mode | Task 2.1 | text |
| 3 | derived (R1): the same rules as the existing interpolators: immutable and shareable by threads, hold out of range, one keyframe valid, `float[]` equal to `double[]` | unit tests `SlerpKeyframeInterpolatorTest` and `KeyframeInterpolatorTest`, slerp mode | Task 1.4, Task 1.5, Task 2.1 | text |
| 4 | derived (R1): the components outside the quaternion are exactly the ones of `LinearKeyframeInterpolator` | unit test `SlerpKeyframeInterpolatorTest` | Task 1.5 | text |
| 5 | "AC-DOC. Documentation and changelog describe it." | `/iru-update-docs`; the Antora build reports no warnings | Task 3 | none |

## 2. Current code state

Main code is under `src/main/java/com/irurueta/numerical/interpolation/`, tests under
`src/test/java/com/irurueta/numerical/interpolation/`.

- `KeyframeInterpolator` (public abstract, package-private constructor) validates times and lengths, finds the segment, and
  either calls the abstract `evaluate(segment, x, result, offset)` or, when holding, at the last keyframe or with one
  keyframe, `copyKeyframe(keyframe, result, offset)`. `copyKeyframe` is package-private and `final`, and copies the values
  as they are: the slerp mode must normalise there too.
- `LinearKeyframeInterpolator#evaluate` computes `s = (x - x[k]) / d` and `v[k] + s * (v[k+1] - v[k])` for all the
  components. It is `final`, with four constructors (`double[]`/`float[]`, with and without `extrapolate`).
- `KeyframeArray` is the package-private read-only view of the arrays; `float` values are widened when read.
- `KeyframeInterpolatorTest` has tests run for each value of its private enum `Mode`, on random tracks of
  `SPLIT_COMPONENTS` (3) components: one track per component, no allocation, several threads, and `float[]`.
- Neither this library nor its irurueta dependencies have slerp. `Quaternion.slerp` is in `irurueta-geometry`, which depends
  on this library, so it cannot be used here.
- `docs/modules/ROOT/pages/algorithms/keyframe-interpolation.adoc` says that quaternions are not interpolated spherically.
- Conventions (`CLAUDE.md`): Checkstyle main and test, PMD, CPD and SpotBugs at 0 without `CPD-OFF`; `final` parameters,
  `final var` locals, named constants, seeded randomizers created once per test; test names
  `method_whenCondition_expectedResult`; Javadoc on every member; public before private; overloads together. Maven needs
  JDK 21 (`export JAVA_HOME=$(/usr/libexec/java_home -v 21)`).
- `build-info.properties` is regenerated by each build. It is not part of this change.

## 3. Implementation steps

### Group 1 — Slerp mode

Parallelizable: yes (single task)

- [x] Task 1. Add `SlerpKeyframeInterpolator` _(java)_ — implemented (`KeyframeInterpolator`, `LinearKeyframeInterpolator`, `SlerpKeyframeInterpolator`, `SlerpKeyframeInterpolatorTest`); validated: `SlerpKeyframeInterpolatorTest` (37 tests), 164 keyframe tests and full suite (2768 tests, 2 skipped) pass; 100% line and branch coverage of `KeyframeInterpolator`, `LinearKeyframeInterpolator` and `SlerpKeyframeInterpolator`; Checkstyle main and test, PMD, CPD and SpotBugs at 0; license headers compliant; `package-info.java` updated.
  - [x] Task 1.1. In `KeyframeInterpolator`:
    - remove `final` from `copyKeyframe`, and say in its Javadoc that a mode can override it when its values are not
      written as they are stored;
    - add two package-private `final` helpers, and use them in `LinearKeyframeInterpolator#evaluate` with the same
      arithmetic, so that its results do not change:
      ```java
      /** Gets the fraction of the segment elapsed at x: 0 at its start and 1 at its end. */
      final double fraction(final int segment, final double x)

      /** Writes the components in [from, to) on the straight line joining the keyframes of the segment. */
      final void evaluateLinearly(final int segment, final double s, final int from, final int to,
                                  final double[] result, final int offset)
      ```
  - [x] Task 1.2. Create the public final class `SlerpKeyframeInterpolator`, with these constructors and the same two for
    `float[]`:
    ```java
    public SlerpKeyframeInterpolator(final double[] x, final double[] values, final int components,
                                     final int quaternionPosition)
    public SlerpKeyframeInterpolator(final double[] x, final double[] values, final int components,
                                     final int quaternionPosition, final boolean extrapolate)

    public int getQuaternionPosition()
    ```
    - After the checks of the base class, throw `IllegalArgumentException` if `quaternionPosition` is not in
      `[0, components - 4]`, or if the norm of the quaternion of any keyframe is zero or not finite.
    - Class Javadoc: formula, shortest path, normalisation, sign at the keyframes, any order of the four components, the
      other components are linear, extrapolation, sharing between threads, and arrays referenced and not copied.
  - [x] Task 1.3. Implement the evaluation without creating objects (no temporary arrays):
    - `evaluate`: call `evaluateLinearly` for the components before and after the quaternion, and slerp for the four of
      the quaternion. With both quaternions normalised and `q1` negated if `q0 · q1 < 0`:
      `theta = 2 * atan2(|q1 - q0|, |q1 + q0|)`, and the result is
      `(sin((1 - s) * theta) * q0 + sin(s * theta) * q1) / sin(theta)`. When `theta` is 0 the weights are `1 - s` and `s`.
      `theta` is never greater than pi / 2, so `sin(theta)` is only 0 when `theta` is 0. Compare with `theta > 0.0`, not
      with an equality.
    - Normalise the four components after combining them, to remove the rounding error.
    - override `copyKeyframe`: call the one of the base class and normalise the quaternion in `result`.
  - [x] Task 1.4. Create `SlerpKeyframeInterpolatorTest` with the constructor, range and one-keyframe tests:
    - getters for the four constructors; `quaternionPosition` negative and greater than `components - 4`; fewer than four
      components; quaternions that are zero, NaN and infinite, in the first and in the last keyframe; null arrays;
    - out of range the first and last quaternions are held, also at infinite times; one keyframe gives its value, with and
      without `extrapolate`; in all of them a keyframe that is not unit gives a unit quaternion.
  - [x] Task 1.5. In the same class, compare with a reference slerp that does not use the formula of the class: choose a
    random unit `q0`, a random axis and an angle `phi` in (-pi, pi), and make `q1 = q0 * rotation(axis, phi)`. The expected
    value at `s` is `q0 * rotation(axis, s * phi)`, within 1e-12.
    - Random tracks: at the keyframes, between them, and out of range holding and extrapolating.
    - `q` followed by `-q`: the same rotation at any time of the segment; and a track with some keyframes negated gives the
      same rotations (equal or opposite components) as the original.
    - Angles close to 0 (1e-3, 1e-6, 1e-9 and 0) and close to pi.
    - Keyframes multiplied by random positive factors give the same result.
    - With the scalar last instead of first, the result is the same with its components reordered.
    - With 8 components and the quaternion at 3 (and at 0 and 4), the others are exactly the ones of
      `LinearKeyframeInterpolator`, also when extrapolating; positions of `result` out of the written range do not change.
  - [x] Task 1.6. Run the tests through the `iru-gate-runner` agent:
    `Agent({description: "Run keyframe interpolator tests", subagent_type: "iru-gate-runner", prompt: "Invoke
    Skill({skill: \"iru-java-test\", args: \"com.irurueta.numerical.interpolation.*Keyframe*\"}) and report a compact
    summary"})`. The existing tests of `LinearKeyframeInterpolatorTest` pass unchanged.

### Group 2 — Checks shared by all modes

Parallelizable: yes (single task)

- [x] Task 2. Add the slerp mode to the shared tests and validate the change _(java)_ — `KeyframeInterpolatorTest` (49 tests, `SLERP` mode included) and full suite (2771 tests, 2 skipped) pass; 100% line and branch coverage of `SlerpKeyframeInterpolator`; Checkstyle main and test, PMD, CPD and SpotBugs at 0; license header and Javadoc compliant.
  - [x] Task 2.1. In `KeyframeInterpolatorTest`, add `SLERP` to `Mode` and to `createInterpolator` and
    `createFloatInterpolator`, with a quaternion between linear components (6 components, quaternion at 1), and a helper
    that gives the number of components of each mode. The tests of no allocation, several threads and `float[]` then cover
    it. Exclude it from `interpolate_whenTrackHasSeveralComponents_matchesTracksOfOneComponent` with
    `@EnumSource(mode = EnumSource.Mode.EXCLUDE, ...)`, because a quaternion cannot be split into components (its linear
    components are checked in Task 1.5).
  - [x] Task 2.2. Add slerp to the list of modes in `package-info.java`. — already present in `package-info.java`.
  - [x] Task 2.3. Run the full suite through the `iru-gate-runner` agent, and check that Checkstyle (main and test), PMD, CPD
    and SpotBugs stay at 0 and that the coverage of the new class is at least 80%.

### Group 3 — Documentation

Parallelizable: yes (single task)

- [x] Task 3. Document the slerp mode with `/iru-update-docs` — updated `keyframe-interpolation.adoc`, `algorithms.adoc`, `whats-new.adoc`, `CHANGELOG.md` and `CLAUDE.md`; the new Java example compiles and runs with the documented result; Antora build with 0 warnings. No tests or code changed (documentation only).
  - [x] Task 3.1. In `docs/modules/ROOT/pages/algorithms/keyframe-interpolation.adoc`: add a "Slerp" mode with its formula, the
    position of the quaternion, normalisation, shortest path and sign at the keyframes; replace the sentence that says that
    quaternions are not interpolated spherically (it still holds for the other modes); update the keywords, the title and
    introduction of the section of modes, extrapolation, exceptions and table of classes; and add a short Java example with
    translation, rotation and scale in one track.
  - [x] Task 3.2. Add the class to `docs/modules/ROOT/pages/algorithms.adoc`, to `whats-new.adoc` (1.9.0), to `CHANGELOG.md`
    (`Added`, with #82) and to the `interpolation` line of the package map of `CLAUDE.md`.
  - [x] Task 3.3. Compile and run the new example, and build the Antora site without warnings.
