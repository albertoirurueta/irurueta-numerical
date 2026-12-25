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

import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

/**
 * Unit tests for {@link HermiteKeyframeInterpolator}.
 */
class HermiteKeyframeInterpolatorTest {

    /**
     * Number of components of each value.
     */
    private static final int COMPONENTS = 2;

    /**
     * Number of keyframes.
     */
    private static final int KEYFRAMES = 4;

    /**
     * Tolerance of the comparisons.
     */
    private static final double TOLERANCE = 1e-10;

    /**
     * Times of the keyframes, which are not evenly spaced.
     */
    private static final double[] X = {-1.0, 0.5, 1.0, 3.5};

    /**
     * Coefficients, from the highest degree, of the cubic polynomial of each component.
     */
    private static final double[][] POLYNOMIALS = {{2.0, -1.0, 3.0, -5.0}, {-0.5, 4.0, -2.0, 1.0}};

    /**
     * Times between keyframes, which are representable as floats.
     */
    private static final double[] BETWEEN = {-0.75, 0.0, 0.75, 1.5, 3.0};

    /**
     * Times of a track of a single segment.
     */
    private static final double[] SEGMENT_X = {2.0, 6.0};

    /**
     * Values of a track of a single segment.
     */
    private static final double[] SEGMENT_VALUES = {1.0, 9.0};

    /**
     * Position in the segment used to check the basis functions.
     */
    private static final double S = 0.25;

    /**
     * Out-tangent of the first keyframe of a track of a single segment.
     */
    private static final double OUT_TANGENT = 5.0;

    /**
     * In-tangent of the last keyframe of a track of a single segment.
     */
    private static final double IN_TANGENT = -7.0;

    /**
     * Distance out of the range of the keyframes.
     */
    private static final double OUT_OF_RANGE = 2.0;

    /**
     * A new instance holds the given sizes and does not extrapolate by default.
     */
    @Test
    void constructor_whenDoubleArrays_setsSizesAndHolds() {
        final var interpolator = new HermiteKeyframeInterpolator(X, values(), tangents(), tangents(), COMPONENTS);

        assertEquals(KEYFRAMES, interpolator.getNumberOfKeyframes());
        assertEquals(COMPONENTS, interpolator.getNumberOfComponents());
        assertFalse(interpolator.isExtrapolating());
    }

    /**
     * A new instance built from floats holds the given sizes and does not extrapolate by default.
     */
    @Test
    void constructor_whenFloatArrays_setsSizesAndHolds() {
        final var interpolator = new HermiteKeyframeInterpolator(toFloat(X), toFloat(values()), toFloat(tangents()),
                toFloat(tangents()), COMPONENTS);

        assertEquals(KEYFRAMES, interpolator.getNumberOfKeyframes());
        assertEquals(COMPONENTS, interpolator.getNumberOfComponents());
        assertFalse(interpolator.isExtrapolating());
    }

    /**
     * Extrapolation can be requested with both kinds of arrays.
     */
    @Test
    void constructor_whenExtrapolate_setsExtrapolating() {
        final var fromDoubles = new HermiteKeyframeInterpolator(X, values(), tangents(), tangents(), COMPONENTS, true);
        final var fromFloats = new HermiteKeyframeInterpolator(toFloat(X), toFloat(values()), toFloat(tangents()),
                toFloat(tangents()), COMPONENTS, true);

        assertTrue(fromDoubles.isExtrapolating());
        assertTrue(fromFloats.isExtrapolating());
    }

    /**
     * Null arrays of tangents are rejected.
     */
    @Test
    void constructor_whenTangentsAreNull_throwsIllegalArgumentException() {
        final var values = values();
        final var tangents = tangents();
        final var floatX = toFloat(X);
        final var floatValues = toFloat(values);
        final var floatTangents = toFloat(tangents);

        assertThrows(IllegalArgumentException.class,
                () -> new HermiteKeyframeInterpolator(X, values, null, tangents, COMPONENTS));
        assertThrows(IllegalArgumentException.class,
                () -> new HermiteKeyframeInterpolator(X, values, tangents, null, COMPONENTS));
        assertThrows(IllegalArgumentException.class,
                () -> new HermiteKeyframeInterpolator(floatX, floatValues, null, floatTangents, COMPONENTS));
        assertThrows(IllegalArgumentException.class,
                () -> new HermiteKeyframeInterpolator(floatX, floatValues, floatTangents, null, COMPONENTS));
    }

    /**
     * In-tangents shorter or longer than the values are rejected.
     *
     * @param difference difference between the length of the tangents and the length of the values.
     */
    @ParameterizedTest
    @ValueSource(ints = {-1, 1})
    void constructor_whenInTangentsHaveWrongLength_throwsIllegalArgumentException(final int difference) {
        final var values = values();
        final var tangents = tangents();
        final var wrong = new double[values.length + difference];

        assertThrows(IllegalArgumentException.class,
                () -> new HermiteKeyframeInterpolator(X, values, wrong, tangents, COMPONENTS));
    }

    /**
     * Out-tangents shorter or longer than the values are rejected.
     *
     * @param difference difference between the length of the tangents and the length of the values.
     */
    @ParameterizedTest
    @ValueSource(ints = {-1, 1})
    void constructor_whenOutTangentsHaveWrongLength_throwsIllegalArgumentException(final int difference) {
        final var values = values();
        final var tangents = tangents();
        final var wrong = new double[values.length + difference];

        assertThrows(IllegalArgumentException.class,
                () -> new HermiteKeyframeInterpolator(X, values, tangents, wrong, COMPONENTS));
    }

    /**
     * At every keyframe its value is returned exactly.
     */
    @Test
    void interpolate_whenAtKeyframes_returnsTheirValues() {
        final var interpolator = new HermiteKeyframeInterpolator(X, values(), tangents(), tangents(), COMPONENTS);
        final var result = new double[COMPONENTS];

        for (final var x : X) {
            interpolator.interpolate(x, result, 0);

            assertArrayEquals(new double[]{polynomial(0, x), polynomial(1, x)}, result);
        }
    }

    /**
     * A cubic polynomial with its derivatives as tangents is reproduced between keyframes.
     */
    @Test
    void interpolate_whenTangentsOfCubicPolynomial_reproducesPolynomial() {
        final var interpolator = new HermiteKeyframeInterpolator(X, values(), tangents(), tangents(), COMPONENTS);

        for (final var x : BETWEEN) {
            assertPolynomial(interpolator, x);
        }
    }

    /**
     * Float keyframes reproduce the cubic polynomial as double ones do.
     */
    @Test
    void interpolate_whenFloatArrays_reproducesPolynomial() {
        final var interpolator = new HermiteKeyframeInterpolator(toFloat(X), toFloat(values()), toFloat(tangents()),
                toFloat(tangents()), COMPONENTS);

        for (final var x : BETWEEN) {
            assertPolynomial(interpolator, x);
        }
    }

    /**
     * When extrapolating, the first and last segments are continued, reproducing the cubic polynomial.
     */
    @Test
    void interpolate_whenOutOfRangeAndExtrapolating_continuesSegments() {
        final var interpolator = new HermiteKeyframeInterpolator(X, values(), tangents(), tangents(), COMPONENTS,
                true);

        assertPolynomial(interpolator, X[0] - OUT_OF_RANGE);
        assertPolynomial(interpolator, X[KEYFRAMES - 1] + OUT_OF_RANGE);
    }

    /**
     * When not extrapolating, the first and last values are held out of range.
     */
    @Test
    void interpolate_whenOutOfRange_holdsFirstAndLastValues() {
        final var interpolator = new HermiteKeyframeInterpolator(X, values(), tangents(), tangents(), COMPONENTS);
        final var before = new double[COMPONENTS];
        final var after = new double[COMPONENTS];
        final var first = X[0];
        final var last = X[KEYFRAMES - 1];

        interpolator.interpolate(first - OUT_OF_RANGE, before, 0);
        interpolator.interpolate(last + OUT_OF_RANGE, after, 0);

        assertArrayEquals(new double[]{polynomial(0, first), polynomial(1, first)}, before);
        assertArrayEquals(new double[]{polynomial(0, last), polynomial(1, last)}, after);
    }

    /**
     * With zero tangents the values follow a smooth step between both values.
     */
    @Test
    void interpolate_whenZeroTangents_returnsSmoothStep() {
        final var zeros = new double[SEGMENT_X.length];
        final var interpolator = new HermiteKeyframeInterpolator(SEGMENT_X, SEGMENT_VALUES, zeros, zeros, 1);
        final var expected = SEGMENT_VALUES[0]
                + (3.0 * S * S - 2.0 * S * S * S) * (SEGMENT_VALUES[1] - SEGMENT_VALUES[0]);

        assertEquals(expected, interpolateSegment(interpolator, S), TOLERANCE);
    }

    /**
     * The out-tangent of the keyframe that starts the segment and the in-tangent of the one that ends it are used.
     * The first in-tangent and the last out-tangent, set to NaN, are not used.
     */
    @Test
    void interpolate_whenDifferentInAndOutTangents_usesEachOnItsSide() {
        final var inTangents = new double[]{Double.NaN, IN_TANGENT};
        final var outTangents = new double[]{OUT_TANGENT, Double.NaN};
        final var interpolator = new HermiteKeyframeInterpolator(SEGMENT_X, SEGMENT_VALUES, inTangents, outTangents,
                1);
        final var length = SEGMENT_X[1] - SEGMENT_X[0];
        final var expected = (2.0 * S * S * S - 3.0 * S * S + 1.0) * SEGMENT_VALUES[0]
                + length * (S * S * S - 2.0 * S * S + S) * OUT_TANGENT
                + (-2.0 * S * S * S + 3.0 * S * S) * SEGMENT_VALUES[1]
                + length * (S * S * S - S * S) * IN_TANGENT;

        assertEquals(expected, interpolateSegment(interpolator, S), TOLERANCE);
    }

    /**
     * A track with one keyframe gives its value at any time, also when extrapolating.
     *
     * @param extrapolate whether the interpolator extrapolates.
     */
    @ParameterizedTest
    @ValueSource(booleans = {false, true})
    void interpolate_whenOneKeyframe_returnsItsValue(final boolean extrapolate) {
        final var value = new double[]{SEGMENT_VALUES[0], SEGMENT_VALUES[1]};
        final var tangent = new double[]{OUT_TANGENT, IN_TANGENT};
        final var interpolator = new HermiteKeyframeInterpolator(new double[]{X[0]}, value, tangent, tangent,
                COMPONENTS, extrapolate);
        final var before = new double[COMPONENTS];
        final var at = new double[COMPONENTS];
        final var after = new double[COMPONENTS];

        assertEquals(0, interpolator.interpolate(X[0] - OUT_OF_RANGE, before, 0));
        assertEquals(0, interpolator.interpolate(X[0], at, 0));
        assertEquals(0, interpolator.interpolate(X[0] + OUT_OF_RANGE, 0, after, 0));

        assertArrayEquals(value, before);
        assertArrayEquals(value, at);
        assertArrayEquals(value, after);
    }

    /**
     * Interpolates a track of a single segment with one component.
     *
     * @param interpolator interpolator of the track.
     * @param s position in the segment, from 0 to 1.
     * @return interpolated value.
     */
    private static double interpolateSegment(final HermiteKeyframeInterpolator interpolator, final double s) {
        final var result = new double[1];

        interpolator.interpolate(SEGMENT_X[0] + s * (SEGMENT_X[1] - SEGMENT_X[0]), result, 0);

        return result[0];
    }

    /**
     * Checks that the interpolated values are the ones of the cubic polynomials.
     *
     * @param interpolator interpolator of the polynomials.
     * @param x time to interpolate at.
     */
    private static void assertPolynomial(final HermiteKeyframeInterpolator interpolator, final double x) {
        final var result = new double[COMPONENTS];

        interpolator.interpolate(x, result, 0);

        assertArrayEquals(new double[]{polynomial(0, x), polynomial(1, x)}, result, TOLERANCE);
    }

    /**
     * Evaluates the cubic polynomial of a component.
     *
     * @param component component.
     * @param x where the polynomial is evaluated.
     * @return value of the polynomial.
     */
    private static double polynomial(final int component, final double x) {
        final var p = POLYNOMIALS[component];
        return p[0] * x * x * x + p[1] * x * x + p[2] * x + p[3];
    }

    /**
     * Builds the values of the keyframes from the cubic polynomials.
     *
     * @return values of the keyframes.
     */
    private static double[] values() {
        final var result = new double[KEYFRAMES * COMPONENTS];
        for (var i = 0; i < result.length; i++) {
            result[i] = polynomial(i % COMPONENTS, X[i / COMPONENTS]);
        }
        return result;
    }

    /**
     * Builds the tangents of the keyframes from the derivatives of the cubic polynomials.
     *
     * @return tangents of the keyframes.
     */
    private static double[] tangents() {
        final var result = new double[KEYFRAMES * COMPONENTS];
        for (var i = 0; i < result.length; i++) {
            final var p = POLYNOMIALS[i % COMPONENTS];
            final var x = X[i / COMPONENTS];
            result[i] = 3.0 * p[0] * x * x + 2.0 * p[1] * x + p[2];
        }
        return result;
    }

    /**
     * Converts an array into floats. The values used by these tests are exactly representable as floats.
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
}
