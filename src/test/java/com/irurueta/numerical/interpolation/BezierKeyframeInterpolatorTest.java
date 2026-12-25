/*
 * Copyright (C) 2026 Alberto Irurueta Carro (alberto@irurueta.com)
 *
 * Licensed under the Apache License, Version 2.0 (the "License");
 * you may not use this file except in compliance with the License.
 * You may obtain a copy of the License at
 *
 *         http://www.apache.org/licenses/LICENSE-2.0
 *
 * Unless required by applicable law or agreed to in writing, software
 * distributed under the License is distributed on an "AS IS" BASIS,
 * WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
 * See the License for the specific language governing permissions and
 * limitations under the License.
 */
package com.irurueta.numerical.interpolation;

import static org.junit.jupiter.api.Assertions.assertArrayEquals;
import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertFalse;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;

import com.irurueta.statistics.UniformRandomizer;

import java.util.Random;

import org.junit.jupiter.api.Test;

/**
 * Unit tests for {@link BezierKeyframeInterpolator}.
 */
class BezierKeyframeInterpolatorTest {

    /**
     * Seed of the random values.
     */
    private static final long SEED = 80L;

    /**
     * Number of random segments to be tested.
     */
    private static final int TRIALS = 5000;

    /**
     * Number of positions swept over a segment.
     */
    private static final int STEPS = 1000;

    /**
     * Tolerance of the results.
     */
    private static final double TOLERANCE = 1e-12;

    /**
     * Largest length of a random interval.
     */
    private static final double MAX_LENGTH = 10.0;

    /**
     * Number of components of each value.
     */
    private static final int COMPONENTS = 2;

    /**
     * Number of keyframes.
     */
    private static final int KEYFRAMES = 3;

    /**
     * Middle of an interval of length one.
     */
    private static final double HALF = 0.5;

    /**
     * Middle value of the ease-in-out segment.
     */
    private static final double MIDDLE_VALUE = 15.0;

    /**
     * Value of the only keyframe.
     */
    private static final double SINGLE_VALUE = 5.0;

    /**
     * Times of the keyframes.
     */
    private static final double[] X = {1.0, 3.0, 4.0};

    /**
     * Values of the keyframes.
     */
    private static final double[] VALUES = {10.0, -1.0, 20.0, 5.0, 12.0, 2.0};

    /**
     * x of the first control points, shared by both components.
     */
    private static final double[] START_X = {1.5, 3.25};

    /**
     * y of the first control points.
     */
    private static final double[] START_Y = {11.0, 0.0, 25.0, 4.0};

    /**
     * x of the second control points, shared by both components.
     */
    private static final double[] END_X = {2.25, 3.5};

    /**
     * y of the second control points.
     */
    private static final double[] END_Y = {18.0, 7.0, 9.0, 3.0};

    /**
     * x of the first control points given per component with the same values as the shared ones.
     */
    private static final double[] START_X_PER_COMPONENT = {1.5, 1.5, 3.25, 3.25};

    /**
     * x of the second control points given per component with the same values as the shared ones.
     */
    private static final double[] END_X_PER_COMPONENT = {2.25, 2.25, 3.5, 3.5};

    /**
     * Times inside and out of the range of the keyframes.
     */
    private static final double[] TIMES = {0.0, 1.0, 1.1, 2.0, 2.9, 3.0, 3.4, 3.9, 4.0, 5.0};

    /**
     * Position of an array that has a wrong length.
     */
    private static final int WRONG_LENGTH = 3;

    /**
     * Time between the first two keyframes.
     */
    private static final double MIDDLE = 2.0;

    /**
     * A new instance holds the given sizes and does not extrapolate.
     */
    @Test
    void constructor_whenDoubleArrays_setsSizesAndHolds() {
        final var interpolator = create(START_X, END_X);

        assertEquals(KEYFRAMES, interpolator.getNumberOfKeyframes());
        assertEquals(COMPONENTS, interpolator.getNumberOfComponents());
        assertFalse(interpolator.isExtrapolating());
    }

    /**
     * Float arrays give the same results as the same values in double arrays.
     */
    @Test
    void constructor_whenFloatArrays_givesTheSameResultsAsDoubleArrays() {
        final var interpolator = new BezierKeyframeInterpolator(toFloat(X), toFloat(VALUES), toFloat(START_X),
                toFloat(START_Y), toFloat(END_X), toFloat(END_Y), COMPONENTS);

        assertSameResults(create(START_X, END_X), interpolator);
    }

    /**
     * A null array of control points is rejected.
     */
    @Test
    void constructor_whenControlPointsAreNull_throwsIllegalArgumentException() {
        assertThrows(IllegalArgumentException.class,
                () -> new BezierKeyframeInterpolator(X, VALUES, null, START_Y, END_X, END_Y, COMPONENTS));
    }

    /**
     * A null float array of control points is rejected.
     */
    @Test
    void constructor_whenFloatControlPointsAreNull_throwsIllegalArgumentException() {
        final var x = toFloat(X);
        final var values = toFloat(VALUES);
        final var controls = toFloat(START_Y);

        assertThrows(IllegalArgumentException.class,
                () -> new BezierKeyframeInterpolator(x, values, null, controls, null, controls, COMPONENTS));
    }

    /**
     * A wrong length of the y of the first control points is rejected.
     */
    @Test
    void constructor_whenStartControlYHasWrongLength_throwsIllegalArgumentException() {
        final var wrong = new double[WRONG_LENGTH];

        assertThrows(IllegalArgumentException.class,
                () -> new BezierKeyframeInterpolator(X, VALUES, START_X, wrong, END_X, END_Y, COMPONENTS));
    }

    /**
     * A wrong length of the y of the second control points is rejected.
     */
    @Test
    void constructor_whenEndControlYHasWrongLength_throwsIllegalArgumentException() {
        final var wrong = new double[WRONG_LENGTH];

        assertThrows(IllegalArgumentException.class,
                () -> new BezierKeyframeInterpolator(X, VALUES, START_X, START_Y, END_X, wrong, COMPONENTS));
    }

    /**
     * A length of the x of the first control points matching none of the layouts is rejected.
     */
    @Test
    void constructor_whenStartControlXHasWrongLength_throwsIllegalArgumentException() {
        final var wrong = new double[WRONG_LENGTH];

        assertThrows(IllegalArgumentException.class,
                () -> new BezierKeyframeInterpolator(X, VALUES, wrong, START_Y, wrong, END_Y, COMPONENTS));
    }

    /**
     * Two different layouts of the x of the control points are rejected.
     */
    @Test
    void constructor_whenControlXLayoutsDiffer_throwsIllegalArgumentException() {
        assertThrows(IllegalArgumentException.class, () -> create(START_X, END_X_PER_COMPONENT));
        assertThrows(IllegalArgumentException.class, () -> create(START_X_PER_COMPONENT, END_X));
    }

    /**
     * At the keyframes the values are exact.
     */
    @Test
    void interpolate_whenAtKeyframes_givesTheirValues() {
        final var interpolator = create(START_X, END_X);
        final var result = new double[COMPONENTS];

        for (var k = 0; k < KEYFRAMES; k++) {
            interpolator.interpolate(X[k], result, 0);

            assertEquals(VALUES[k * COMPONENTS], result[0]);
            assertEquals(VALUES[k * COMPONENTS + 1], result[1]);
        }
    }

    /**
     * Out of the range of the keyframes the first and last values are held.
     */
    @Test
    void interpolate_whenOutOfRange_holdsFirstAndLastValues() {
        final var interpolator = create(START_X, END_X);
        final var result = new double[COMPONENTS];

        interpolator.interpolate(-MAX_LENGTH, result, 0);
        assertArrayEquals(new double[]{10.0, -1.0}, result);

        interpolator.interpolate(MAX_LENGTH, result, 0);
        assertArrayEquals(new double[]{12.0, 2.0}, result);
    }

    /**
     * The middle of a symmetric ease-in-out segment has the middle value.
     */
    @Test
    void interpolate_whenAtTheMiddleOfSymmetricEaseInOut_givesTheMiddleValue() {
        final var interpolator = new BezierKeyframeInterpolator(new double[]{0.0, 2.0}, new double[]{10.0, 20.0},
                new double[]{0.84}, new double[]{10.0}, new double[]{1.16}, new double[]{20.0}, 1);
        final var result = new double[1];

        interpolator.interpolate(1.0, result, 0);

        assertEquals(MIDDLE_VALUE, result[0], TOLERANCE);
    }

    /**
     * The point of the curve at a chosen parameter is obtained from its x.
     */
    @Test
    void interpolate_whenPointOfTheCurve_givesItsValue() {
        final var interpolator = new BezierKeyframeInterpolator(new double[]{0.0, 4.0}, new double[]{1.0, 3.0},
                new double[]{3.0}, new double[]{5.0}, new double[]{3.5}, new double[]{-2.0}, 1);
        // s = 0.25: weights of the control points are 27/64, 27/64, 9/64 and 1/64
        final var x = (27.0 * 3.0 + 9.0 * 3.5 + 4.0) / 64.0;
        final var y = (27.0 + 27.0 * 5.0 + 9.0 * -2.0 + 3.0) / 64.0;
        final var result = new double[1];

        interpolator.interpolate(x, result, 0);

        assertEquals(y, result[0], TOLERANCE);
    }

    /**
     * Control points out of their interval in x give the same results as control points at its ends.
     */
    @Test
    void interpolate_whenControlPointsAreOutOfTheInterval_clampsTheirX() {
        final var outside = create(new double[]{-7.0, 8.0}, new double[]{9.0, -3.0});
        final var clamped = create(new double[]{1.0, 4.0}, new double[]{3.0, 3.0});

        assertSameResults(clamped, outside);
    }

    /**
     * Equal values of x give the same results when shared and when given per component.
     */
    @Test
    void interpolate_whenControlXPerComponentAreEqual_givesTheSameResultsAsShared() {
        assertSameResults(create(START_X, END_X), create(START_X_PER_COMPONENT, END_X_PER_COMPONENT));
    }

    /**
     * Each component uses its own x when they are given per component.
     */
    @Test
    void interpolate_whenControlXPerComponentDiffer_usesEachOne() {
        final var startX = new double[]{1.5, 2.5, 3.25, 3.25};
        final var interpolator = create(startX, END_X_PER_COMPONENT);
        final var shared = create(START_X, END_X);
        final var other = create(new double[]{2.5, 3.25}, END_X);
        final var result = new double[COMPONENTS];
        final var sharedResult = new double[COMPONENTS];
        final var otherResult = new double[COMPONENTS];

        interpolator.interpolate(MIDDLE, result, 0);
        shared.interpolate(MIDDLE, sharedResult, 0);
        other.interpolate(MIDDLE, otherResult, 0);

        assertEquals(sharedResult[0], result[0]);
        assertEquals(otherResult[1], result[1]);
        assertTrue(Math.abs(sharedResult[1] - result[1]) > TOLERANCE);
    }

    /**
     * One keyframe with empty control points gives its value for any x.
     */
    @Test
    void interpolate_whenOneKeyframe_givesItsValue() {
        final var empty = new double[0];
        final var interpolator = new BezierKeyframeInterpolator(new double[]{1.0}, new double[]{5.0, 6.0},
                empty, empty, empty, empty, COMPONENTS);
        final var result = new double[COMPONENTS];

        final var segment = interpolator.interpolate(MAX_LENGTH, result, 0);

        assertEquals(0, segment);
        assertArrayEquals(new double[]{5.0, 6.0}, result);
    }

    /**
     * Non-finite control points do not make the evaluation loop forever.
     */
    @Test
    void interpolate_whenControlPointsAreNaN_ends() {
        final var interpolator = create(new double[]{Double.NaN, Double.NaN}, END_X);
        final var result = new double[COMPONENTS];

        final var segment = interpolator.interpolate(MIDDLE, result, 0);

        assertEquals(0, segment);
    }

    /**
     * For random monotonic segments the found parameter gives the requested position.
     */
    @Test
    void solveParameter_whenRandomSegments_hasSmallResidual() {
        final var randomizer = new UniformRandomizer(new Random(SEED));

        for (var i = 0; i < TRIALS; i++) {
            final var u1 = randomizer.nextDouble();
            final var u2 = randomizer.nextDouble();

            assertParameter(randomizer.nextDouble(), u1, u2);
        }
    }

    /**
     * For random monotonic segments x(s), in the units of the track, equals the given x.
     */
    @Test
    void interpolate_whenRandomSegments_findsParameterWithTheGivenX() {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var result = new double[1];

        for (var i = 0; i < TRIALS; i++) {
            final var start = randomizer.nextDouble(-MAX_LENGTH, MAX_LENGTH);
            final var length = randomizer.nextDouble(1.0, MAX_LENGTH);
            final var times = new double[]{start, start + length};
            final var startX = new double[]{start + randomizer.nextDouble() * length};
            final var endX = new double[]{start + randomizer.nextDouble() * length};
            // the values are the times, so that the interpolated value is x(s)
            final var interpolator = new BezierKeyframeInterpolator(times, times, startX, startX, endX, endX, 1);
            final var x = start + randomizer.nextDouble() * length;

            interpolator.interpolate(x, result, 0);

            assertEquals(x, result[0], TOLERANCE);
        }
    }

    /**
     * A curve with a flat start is solved along the whole segment.
     */
    @Test
    void solveParameter_whenFirstControlPointAtStart_hasSmallResidual() {
        assertSweep(0.0, HALF);
        assertSweep(0.0, 0.0);
    }

    /**
     * A curve with a flat end is solved along the whole segment.
     */
    @Test
    void solveParameter_whenSecondControlPointAtEnd_hasSmallResidual() {
        assertSweep(HALF, 1.0);
        assertSweep(1.0, 1.0);
        assertSweep(0.0, 1.0);
    }

    /**
     * A curve with a flat middle is solved along the whole segment.
     */
    @Test
    void solveParameter_whenFlatAtTheMiddle_hasSmallResidual() {
        assertSweep(1.0, 0.0);
    }

    /**
     * NaN control points give a parameter in range.
     */
    @Test
    void solveParameter_whenControlPointsAreNaN_endsInRange() {
        final var s = BezierKeyframeInterpolator.solveParameter(0.5, Double.NaN, Double.NaN);

        assertTrue(s >= 0.0 && s <= 1.0);
    }

    /**
     * Tangents give the same results as the control points computed by hand, with shared x.
     */
    @Test
    void fromHermite_whenSharedX_givesTheSameResultsAsControlPoints() {
        final var interpolator = BezierKeyframeInterpolator.fromHermite(X, VALUES,
                new double[]{1.5, 0.75}, new double[]{3.0, 3.0, 15.0, -3.0},
                new double[]{2.25, 1.5}, new double[]{6.0, -6.0, 9.0, -3.0}, COMPONENTS);

        assertSameResults(create(START_X, END_X), interpolator);
    }

    /**
     * Tangents give the same results as the control points computed by hand, with x per component.
     */
    @Test
    void fromHermite_whenXPerComponent_givesTheSameResultsAsControlPoints() {
        final var interpolator = BezierKeyframeInterpolator.fromHermite(X, VALUES,
                new double[]{1.5, 4.5, 0.75, 1.5}, new double[]{3.0, 3.0, 15.0, -3.0},
                new double[]{2.25, 3.0, 1.5, 0.75}, new double[]{6.0, -6.0, 9.0, -3.0}, COMPONENTS);

        assertSameResults(create(new double[]{1.5, 2.5, 3.25, 3.5}, new double[]{2.25, 2.0, 3.5, 3.75}),
                interpolator);
    }

    /**
     * Float tangents give the same results as the same values in double arrays.
     */
    @Test
    void fromHermite_whenFloatArrays_givesTheSameResultsAsControlPoints() {
        final var interpolator = BezierKeyframeInterpolator.fromHermite(toFloat(X), toFloat(VALUES),
                new float[]{1.5f, 0.75f}, new float[]{3.0f, 3.0f, 15.0f, -3.0f},
                new float[]{2.25f, 1.5f}, new float[]{6.0f, -6.0f, 9.0f, -3.0f}, COMPONENTS);

        assertSameResults(create(START_X, END_X), interpolator);
    }

    /**
     * One keyframe with empty tangents is accepted.
     */
    @Test
    void fromHermite_whenOneKeyframe_holdsItsValue() {
        final var empty = new double[0];
        final var interpolator = BezierKeyframeInterpolator.fromHermite(new double[]{1.0}, new double[]{5.0},
                empty, empty, empty, empty, 1);
        final var result = new double[1];

        interpolator.interpolate(MAX_LENGTH, result, 0);

        assertEquals(SINGLE_VALUE, result[0]);
    }

    /**
     * No keyframes are rejected.
     */
    @Test
    void fromHermite_whenNoKeyframes_throwsIllegalArgumentException() {
        final var empty = new double[0];

        assertThrows(IllegalArgumentException.class,
                () -> BezierKeyframeInterpolator.fromHermite(empty, empty, empty, empty, empty, empty, 1));
    }

    /**
     * A number of components lower than one is rejected.
     */
    @Test
    void fromHermite_whenNoComponents_throwsIllegalArgumentException() {
        final var empty = new double[0];

        assertThrows(IllegalArgumentException.class,
                () -> BezierKeyframeInterpolator.fromHermite(X, empty, empty, empty, empty, empty, 0));
    }

    /**
     * A wrong length of values is rejected.
     */
    @Test
    void fromHermite_whenValuesHaveWrongLength_throwsIllegalArgumentException() {
        final var wrong = new double[WRONG_LENGTH];

        assertThrows(IllegalArgumentException.class, () -> BezierKeyframeInterpolator.fromHermite(X, wrong,
                START_X, START_Y, END_X, END_Y, COMPONENTS));
    }

    /**
     * A wrong length of any array of tangents is rejected.
     */
    @Test
    void fromHermite_whenTangentsHaveWrongLength_throwsIllegalArgumentException() {
        final var wrong = new double[WRONG_LENGTH];

        assertThrows(IllegalArgumentException.class, () -> BezierKeyframeInterpolator.fromHermite(X, VALUES,
                wrong, START_Y, wrong, END_Y, COMPONENTS));
        assertThrows(IllegalArgumentException.class, () -> BezierKeyframeInterpolator.fromHermite(X, VALUES,
                START_X, wrong, END_X, END_Y, COMPONENTS));
        assertThrows(IllegalArgumentException.class, () -> BezierKeyframeInterpolator.fromHermite(X, VALUES,
                START_X, START_Y, wrong, END_Y, COMPONENTS));
        assertThrows(IllegalArgumentException.class, () -> BezierKeyframeInterpolator.fromHermite(X, VALUES,
                START_X, START_Y, END_X, wrong, COMPONENTS));
    }

    /**
     * A null array of tangents is rejected.
     */
    @Test
    void fromHermite_whenTangentsAreNull_throwsIllegalArgumentException() {
        assertThrows(IllegalArgumentException.class, () -> BezierKeyframeInterpolator.fromHermite(X, VALUES,
                null, START_Y, END_X, END_Y, COMPONENTS));
    }

    /**
     * Creates an interpolator with the test keyframes and the given x of the control points.
     *
     * @param startX x of the first control points.
     * @param endX x of the second control points.
     * @return a new interpolator.
     */
    private static BezierKeyframeInterpolator create(final double[] startX, final double[] endX) {
        return new BezierKeyframeInterpolator(X, VALUES, startX, START_Y, endX, END_Y, COMPONENTS);
    }

    /**
     * Converts an array to floats.
     *
     * @param array array to be converted.
     * @return array of floats.
     */
    private static float[] toFloat(final double[] array) {
        final var result = new float[array.length];
        for (var i = 0; i < array.length; i++) {
            result[i] = (float) array[i];
        }
        return result;
    }

    /**
     * Asserts that two interpolators give the same values.
     *
     * @param expected interpolator giving the expected values.
     * @param actual interpolator to be checked.
     */
    private static void assertSameResults(final KeyframeInterpolator expected, final KeyframeInterpolator actual) {
        final var expectedResult = new double[COMPONENTS];
        final var result = new double[COMPONENTS];
        for (final var time : TIMES) {
            expected.interpolate(time, expectedResult, 0);
            actual.interpolate(time, result, 0);

            assertArrayEquals(expectedResult, result, TOLERANCE);
        }
    }

    /**
     * Asserts that the parameter found for a position is in range and gives that position.
     *
     * @param u position to be found.
     * @param u1 x of the first control point.
     * @param u2 x of the second control point.
     */
    private static void assertParameter(final double u, final double u1, final double u2) {
        final var s = BezierKeyframeInterpolator.solveParameter(u, u1, u2);
        final var r = 1.0 - s;

        assertTrue(s >= 0.0 && s <= 1.0);
        assertEquals(u, 3.0 * r * r * s * u1 + 3.0 * r * s * s * u2 + s * s * s, TOLERANCE);
    }

    /**
     * Asserts the parameter found at positions along the whole segment, including its ends and their neighbors.
     *
     * @param u1 x of the first control point.
     * @param u2 x of the second control point.
     */
    private static void assertSweep(final double u1, final double u2) {
        for (var i = 0; i <= STEPS; i++) {
            assertParameter((double) i / STEPS, u1, u2);
        }
        assertParameter(Math.nextUp(0.0), u1, u2);
        assertParameter(Math.nextDown(1.0), u1, u2);
        assertParameter(Math.nextUp(HALF), u1, u2);
        assertParameter(Math.nextDown(HALF), u1, u2);
    }
}
