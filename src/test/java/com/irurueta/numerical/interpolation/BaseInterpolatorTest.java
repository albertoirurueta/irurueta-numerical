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

import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.function.Executable;
import org.mockito.exceptions.base.MockitoException;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertInstanceOf;
import static org.junit.jupiter.api.Assertions.assertSame;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.mockito.Answers.CALLS_REAL_METHODS;
import static org.mockito.ArgumentMatchers.anyDouble;
import static org.mockito.ArgumentMatchers.anyInt;
import static org.mockito.Mockito.mock;
import static org.mockito.Mockito.when;
import static org.mockito.Mockito.withSettings;

/**
 * Unit tests for {@link BaseInterpolator}.
 */
class BaseInterpolatorTest {

    /**
     * Number of points of the table.
     */
    private static final int LENGTH = 10;

    /**
     * Number of points used by the interpolation.
     */
    private static final int M = 2;

    /**
     * Value that lies between the points 3 and 4 of the table.
     */
    private static final double BETWEEN_3_AND_4 = 3.5;

    /**
     * Value that lies between the points 4 and 5 of the table.
     */
    private static final double BETWEEN_4_AND_5 = 4.5;

    /**
     * Value that lies between the points 6 and 7 of the table.
     */
    private static final double BETWEEN_6_AND_7 = 6.5;

    /**
     * Value that lies between the points 2 and 3 of the table.
     */
    private static final double BETWEEN_2_AND_3 = 2.5;

    /**
     * Value that lies beyond the end of the table.
     */
    private static final double BEYOND_END = 100.0;

    /**
     * Value that lies between the points 3 and 4 of the descending table.
     */
    private static final double DESCENDING_VALUE = 5.5;

    /**
     * Expected index 3.
     */
    private static final int EXPECTED_INDEX_3 = 3;

    /**
     * Expected index 4.
     */
    private static final int EXPECTED_INDEX_4 = 4;

    /**
     * Expected interpolated value 3.0.
     */
    private static final double EXPECTED_VALUE_3 = 3.0;

    /**
     * Expected interpolated value 4.0.
     */
    private static final double EXPECTED_VALUE_4 = 4.0;

    /**
     * Ascending abscissa values.
     */
    private double[] x;

    /**
     * Descending abscissa values.
     */
    private double[] descending;

    /**
     * Ordinate values.
     */
    private double[] y;

    /**
     * Prepares the tables used by the tests.
     */
    @BeforeEach
    void setUp() {
        x = new double[LENGTH];
        descending = new double[LENGTH];
        y = new double[LENGTH];
        for (var i = 0; i < LENGTH; i++) {
            x[i] = i;
            descending[i] = LENGTH - 1 - i;
            y[i] = i * i;
        }
    }

    /**
     * Checks that the constructor keeps the provided data.
     */
    @Test
    void constructor_whenValidData_keepsData() {
        final var interpolator = createInterpolator(x, y, M);

        assertEquals(LENGTH, interpolator.n);
        assertEquals(M, interpolator.mm);
        assertSame(x, interpolator.xx);
        assertSame(y, interpolator.yy);
        assertEquals(0, interpolator.cor);
    }

    /**
     * Checks that the constructor fails when the table lengths do not match.
     */
    @Test
    void constructor_whenMismatchedLengths_throwsIllegalArgumentException() {
        final var shortY = new double[LENGTH - 1];

        assertRejected(() -> createInterpolator(x, shortY, M));
    }

    /**
     * Checks that the constructor fails when the table is too small.
     */
    @Test
    void constructor_whenTableTooSmall_throwsIllegalArgumentException() {
        final var shortX = new double[1];
        final var shortY = new double[1];

        assertRejected(() -> createInterpolator(shortX, shortY, M));
    }

    /**
     * Checks that the constructor fails when the number of interpolation points is too small.
     */
    @Test
    void constructor_whenMTooSmall_throwsIllegalArgumentException() {
        assertRejected(() -> createInterpolator(x, y, 1));
    }

    /**
     * Checks that the constructor fails when the number of interpolation points exceeds the table length.
     */
    @Test
    void constructor_whenMExceedsLength_throwsIllegalArgumentException() {
        assertRejected(() -> createInterpolator(x, y, LENGTH + 1));
    }

    /**
     * Checks that the constructor does not validate data when checking is disabled.
     */
    @Test
    void constructor_whenCheckDisabled_doesNotValidate() {
        final var shortY = new double[LENGTH - 1];

        final var interpolator = mock(BaseInterpolator.class,
                withSettings().useConstructor(x, shortY, M, false).defaultAnswer(CALLS_REAL_METHODS));

        assertEquals(LENGTH, interpolator.n);
    }

    /**
     * Checks that locate finds the bracketing index of a value in an ascending table.
     */
    @Test
    void locate_whenAscendingTable_returnsLowerIndex() {
        final var interpolator = createInterpolator(x, y, M);

        assertEquals(EXPECTED_INDEX_3, interpolator.locate(BETWEEN_3_AND_4));
        assertEquals(0, interpolator.locate(-1.0));
        assertEquals(LENGTH - M, interpolator.locate(BEYOND_END));
    }

    /**
     * Checks that locate finds the bracketing index of a value in a descending table.
     */
    @Test
    void locate_whenDescendingTable_returnsLowerIndex() {
        final var interpolator = createInterpolator(descending, y, M);

        assertEquals(EXPECTED_INDEX_3, interpolator.locate(DESCENDING_VALUE));
    }

    /**
     * Checks that locate enables the hunt strategy when consecutive values are close.
     */
    @Test
    void locate_whenConsecutiveCloseValues_setsCorrelated() {
        final var interpolator = createInterpolator(x, y, M);

        interpolator.locate(BETWEEN_3_AND_4);
        assertEquals(0, interpolator.cor);

        interpolator.locate(BETWEEN_3_AND_4);
        assertEquals(1, interpolator.cor);
    }

    /**
     * Checks that hunt finds the index hunting up from the initial guess.
     */
    @Test
    void hunt_whenValueAboveGuess_returnsLowerIndex() {
        final var interpolator = createInterpolator(x, y, M);

        assertEquals(EXPECTED_INDEX_4, interpolator.hunt(BETWEEN_4_AND_5));
    }

    /**
     * Checks that hunt finds the index hunting down from the previous guess.
     */
    @Test
    void hunt_whenValueBelowGuess_returnsLowerIndex() {
        final var interpolator = createInterpolator(x, y, M);
        interpolator.locate(BETWEEN_6_AND_7);

        assertEquals(2, interpolator.hunt(BETWEEN_2_AND_3));
    }

    /**
     * Checks that hunt handles values beyond the end of the table.
     */
    @Test
    void hunt_whenValueBeyondEnd_returnsLastValidIndex() {
        final var interpolator = createInterpolator(x, y, M);

        assertEquals(LENGTH - M, interpolator.hunt(BEYOND_END));
    }

    /**
     * Checks that hunt handles descending tables.
     */
    @Test
    void hunt_whenDescendingTable_returnsLowerIndex() {
        final var interpolator = createInterpolator(descending, y, M);

        assertEquals(EXPECTED_INDEX_3, interpolator.hunt(DESCENDING_VALUE));
    }

    /**
     * Checks that interpolate delegates to the raw interpolation using the located index, using both locate and
     * hunt strategies.
     *
     * @throws InterpolationException if interpolation fails.
     */
    @Test
    void interpolate_whenCalledRepeatedly_usesLocatedIndex() throws InterpolationException {
        final var interpolator = createInterpolator(x, y, M);
        when(interpolator.rawinterp(anyInt(), anyDouble()))
                .thenAnswer(invocation -> (double) invocation.getArgument(0, Integer.class));

        assertEquals(EXPECTED_VALUE_3, interpolator.interpolate(BETWEEN_3_AND_4));
        assertEquals(EXPECTED_VALUE_3, interpolator.interpolate(BETWEEN_3_AND_4));
        assertEquals(EXPECTED_VALUE_4, interpolator.interpolate(BETWEEN_4_AND_5));
    }

    /**
     * Asserts that creating an interpolator fails because the constructor rejects its arguments. Mockito wraps
     * the constructor failure, so the root cause is the one checked.
     *
     * @param creation action creating the interpolator.
     */
    private static void assertRejected(final Executable creation) {
        final var e = assertThrows(MockitoException.class, creation);

        var cause = e.getCause();
        while (cause.getCause() != null) {
            cause = cause.getCause();
        }
        assertInstanceOf(IllegalArgumentException.class, cause);
    }

    /**
     * Creates an interpolator whose raw interpolation is left abstract.
     *
     * @param xs abscissa values.
     * @param ys ordinate values.
     * @param m  number of interpolation points.
     * @return created interpolator.
     */
    private static BaseInterpolator createInterpolator(final double[] xs, final double[] ys, final int m) {
        return mock(BaseInterpolator.class,
                withSettings().useConstructor(xs, ys, m).defaultAnswer(CALLS_REAL_METHODS));
    }
}
