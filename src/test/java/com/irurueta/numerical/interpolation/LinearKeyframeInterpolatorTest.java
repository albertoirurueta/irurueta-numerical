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

/**
 * Unit tests for {@link LinearKeyframeInterpolator}.
 */
class LinearKeyframeInterpolatorTest {

    /**
     * Number of components of each value.
     */
    private static final int COMPONENTS = 2;

    /**
     * Number of keyframes.
     */
    private static final int KEYFRAMES = 3;

    /**
     * Times of the keyframes.
     */
    private static final double[] X = {1.0, 2.0, 4.0};

    /**
     * Values of the keyframes.
     */
    private static final double[] VALUES = {10.0, -1.0, 20.0, -3.0, 40.0, 5.0};

    /**
     * Times of the keyframes as floats.
     */
    private static final float[] FLOAT_X = {1.0f, 2.0f, 4.0f};

    /**
     * Values of the keyframes as floats.
     */
    private static final float[] FLOAT_VALUES = {10.0f, -1.0f, 20.0f, -3.0f, 40.0f, 5.0f};

    /**
     * Value of the first keyframe.
     */
    private static final double[] FIRST = {10.0, -1.0};

    /**
     * Value of the second keyframe.
     */
    private static final double[] SECOND = {20.0, -3.0};

    /**
     * Value of the last keyframe.
     */
    private static final double[] LAST = {40.0, 5.0};

    /**
     * Time at a quarter of the first segment.
     */
    private static final double IN_FIRST_SEGMENT = 1.25;

    /**
     * Value at a quarter of the first segment.
     */
    private static final double[] IN_FIRST_SEGMENT_VALUE = {12.5, -1.5};

    /**
     * Time at a quarter of the second segment.
     */
    private static final double IN_SECOND_SEGMENT = 2.5;

    /**
     * Value at a quarter of the second segment.
     */
    private static final double[] IN_SECOND_SEGMENT_VALUE = {25.0, -1.0};

    /**
     * Time before the first keyframe.
     */
    private static final double BEFORE = 0.0;

    /**
     * Value of the first segment continued to the time before the first keyframe.
     */
    private static final double[] EXTRAPOLATED_BEFORE = {0.0, 1.0};

    /**
     * Time after the last keyframe.
     */
    private static final double AFTER = 6.0;

    /**
     * Value of the last segment continued to the time after the last keyframe.
     */
    private static final double[] EXTRAPOLATED_AFTER = {60.0, 13.0};

    /**
     * A new instance built from doubles holds the given sizes and does not extrapolate.
     */
    @Test
    void constructor_whenDoubleArrays_setsSizesAndHolds() {
        final var interpolator = new LinearKeyframeInterpolator(X, VALUES, COMPONENTS);

        assertEquals(KEYFRAMES, interpolator.getNumberOfKeyframes());
        assertEquals(COMPONENTS, interpolator.getNumberOfComponents());
        assertFalse(interpolator.isExtrapolating());
    }

    /**
     * A new instance built from doubles with extrapolation reports it.
     */
    @Test
    void constructor_whenDoubleArraysAndExtrapolate_extrapolates() {
        final var interpolator = new LinearKeyframeInterpolator(X, VALUES, COMPONENTS, true);

        assertEquals(KEYFRAMES, interpolator.getNumberOfKeyframes());
        assertEquals(COMPONENTS, interpolator.getNumberOfComponents());
        assertTrue(interpolator.isExtrapolating());
    }

    /**
     * A new instance built from floats holds the given sizes and does not extrapolate.
     */
    @Test
    void constructor_whenFloatArrays_setsSizesAndHolds() {
        final var interpolator = new LinearKeyframeInterpolator(FLOAT_X, FLOAT_VALUES, COMPONENTS);

        assertEquals(KEYFRAMES, interpolator.getNumberOfKeyframes());
        assertEquals(COMPONENTS, interpolator.getNumberOfComponents());
        assertFalse(interpolator.isExtrapolating());
    }

    /**
     * A new instance built from floats with extrapolation reports it.
     */
    @Test
    void constructor_whenFloatArraysAndExtrapolate_extrapolates() {
        final var interpolator = new LinearKeyframeInterpolator(FLOAT_X, FLOAT_VALUES, COMPONENTS, true);

        assertTrue(interpolator.isExtrapolating());
    }

    /**
     * A null array of double times is rejected.
     */
    @Test
    void constructor_whenDoubleTimesAreNull_throwsIllegalArgumentException() {
        assertThrows(IllegalArgumentException.class,
                () -> new LinearKeyframeInterpolator(null, VALUES, COMPONENTS));
    }

    /**
     * A null array of float values is rejected.
     */
    @Test
    void constructor_whenFloatValuesAreNull_throwsIllegalArgumentException() {
        assertThrows(IllegalArgumentException.class,
                () -> new LinearKeyframeInterpolator(FLOAT_X, null, COMPONENTS));
    }

    /**
     * At the first keyframe its value is returned.
     */
    @Test
    void interpolate_whenAtFirstKeyframe_returnsItsValue() {
        assertInterpolation(false, X[0], 0, FIRST);
    }

    /**
     * At an interior keyframe its value is returned, in the segment that it starts.
     */
    @Test
    void interpolate_whenAtInteriorKeyframe_returnsItsValue() {
        assertInterpolation(false, X[1], 1, SECOND);
    }

    /**
     * At the last keyframe its value is returned, in the last segment.
     */
    @Test
    void interpolate_whenAtLastKeyframe_returnsItsValue() {
        assertInterpolation(false, X[2], 1, LAST);
    }

    /**
     * Within the first segment the value is on the line joining its keyframes.
     */
    @Test
    void interpolate_whenInFirstSegment_returnsLinearValue() {
        assertInterpolation(false, IN_FIRST_SEGMENT, 0, IN_FIRST_SEGMENT_VALUE);
    }

    /**
     * Within a segment of different duration the value is on the line joining its keyframes.
     */
    @Test
    void interpolate_whenInSecondSegment_returnsLinearValue() {
        assertInterpolation(false, IN_SECOND_SEGMENT, 1, IN_SECOND_SEGMENT_VALUE);
    }

    /**
     * Before the first keyframe the first value is held.
     */
    @Test
    void interpolate_whenBeforeFirstKeyframe_returnsFirstValue() {
        assertInterpolation(false, BEFORE, 0, FIRST);
    }

    /**
     * After the last keyframe the last value is held.
     */
    @Test
    void interpolate_whenAfterLastKeyframe_returnsLastValue() {
        assertInterpolation(false, AFTER, 1, LAST);
    }

    /**
     * Before the first keyframe the first segment is continued when extrapolating.
     */
    @Test
    void interpolate_whenBeforeFirstKeyframeAndExtrapolating_continuesFirstSegment() {
        assertInterpolation(true, BEFORE, 0, EXTRAPOLATED_BEFORE);
    }

    /**
     * After the last keyframe the last segment is continued when extrapolating.
     */
    @Test
    void interpolate_whenAfterLastKeyframeAndExtrapolating_continuesLastSegment() {
        assertInterpolation(true, AFTER, 1, EXTRAPOLATED_AFTER);
    }

    /**
     * At the last keyframe its value is returned when extrapolating.
     */
    @Test
    void interpolate_whenAtLastKeyframeAndExtrapolating_returnsItsValue() {
        assertInterpolation(true, X[2], 1, LAST);
    }

    /**
     * Float keyframes give the same values as double ones.
     */
    @Test
    void interpolate_whenFloatArrays_returnsLinearValue() {
        final var interpolator = new LinearKeyframeInterpolator(FLOAT_X, FLOAT_VALUES, COMPONENTS);
        final var result = new double[COMPONENTS];

        interpolator.interpolate(IN_SECOND_SEGMENT, result, 0);

        assertArrayEquals(IN_SECOND_SEGMENT_VALUE, result);
    }

    /**
     * A track with one keyframe gives its value at any time.
     */
    @Test
    void interpolate_whenOneKeyframe_returnsItsValue() {
        assertSingleKeyframe(false);
    }

    /**
     * A track with one keyframe gives its value at any time, also when extrapolating.
     */
    @Test
    void interpolate_whenOneKeyframeAndExtrapolating_returnsItsValue() {
        assertSingleKeyframe(true);
    }

    /**
     * Interpolates the test track and checks the segment and values.
     *
     * @param extrapolate whether the interpolator extrapolates.
     * @param x time to interpolate at.
     * @param expectedSegment expected segment.
     * @param expected expected values.
     */
    private static void assertInterpolation(final boolean extrapolate, final double x, final int expectedSegment,
                                            final double[] expected) {
        final var interpolator = new LinearKeyframeInterpolator(X, VALUES, COMPONENTS, extrapolate);
        final var result = new double[COMPONENTS];

        final var segment = interpolator.interpolate(x, result, 0);

        assertEquals(expectedSegment, segment);
        assertArrayEquals(expected, result);
    }

    /**
     * Checks that a track with one keyframe gives its value before, at and after it.
     *
     * @param extrapolate whether the interpolator extrapolates.
     */
    private static void assertSingleKeyframe(final boolean extrapolate) {
        final var interpolator = new LinearKeyframeInterpolator(new double[]{X[0]}, FIRST, COMPONENTS, extrapolate);
        final var before = new double[COMPONENTS];
        final var at = new double[COMPONENTS];
        final var after = new double[COMPONENTS];

        assertEquals(0, interpolator.interpolate(BEFORE, before, 0));
        assertEquals(0, interpolator.interpolate(X[0], at, 0));
        assertEquals(0, interpolator.interpolate(AFTER, 0, after, 0));

        assertArrayEquals(FIRST, before);
        assertArrayEquals(FIRST, at);
        assertArrayEquals(FIRST, after);
    }
}
