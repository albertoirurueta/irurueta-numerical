/*
 * Copyright (C) 2023 Alberto Irurueta Carro (alberto@irurueta.com)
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

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertThrows;

import com.irurueta.numerical.polynomials.Polynomial;
import com.irurueta.sorting.Sorter;
import com.irurueta.sorting.SortingException;
import com.irurueta.statistics.UniformRandomizer;

import org.junit.jupiter.api.Test;

import java.util.Arrays;
import java.util.Random;
import java.util.logging.Level;
import java.util.logging.Logger;

/**
 * Unit tests for {@link RationalInterpolator}.
 */
class RationalInterpolatorTest {

    /**
     * Min value.
     */
    private static final double MIN_VALUE = -10.0;

    /**
     * Max value.
     */
    private static final double MAX_VALUE = 10.0;

    /**
     * Samples.
     */
    private static final int SAMPLES = 1000;

    /**
     * Interpolations.
     */
    private static final int INTERPOLATIONS = 1000;

    /**
     * Absolute error 1.
     */
    private static final double ABSOLUTE_ERROR_1 = 1e-7;

    /**
     * Absolute error 2.
     */
    private static final double ABSOLUTE_ERROR_2 = 1e-1;

    /**
     * Absolute error 3.
     */
    private static final double ABSOLUTE_ERROR_3 = 1e-2;

    /**
     * Absolute error 4.
     */
    private static final double ABSOLUTE_ERROR_4 = 1.0;

    /**
     * Absolute error 5.
     */
    private static final double ABSOLUTE_ERROR_5 = 2.0;

    /**
     * Polynomial degree of 3.
     */
    private static final int DEGREE_3 = 3;

    /**
     * Polynomial degree of 4.
     */
    private static final int DEGREE_4 = 4;

    /**
     * Polynomial degree of 5.
     */
    private static final int DEGREE_5 = 5;

    /**
     * Seed of the random generators used by these tests, so that they are reproducible.
     */
    private static final long SEED = 5_741_093_294L;

    /**
     * Verifies that interpolate returns expected result when first degree polynomial.
     */
    @Test
    void interpolate_whenFirstDegreePolynomial_returnsExpectedResult() {
        assertThrows(InterpolationException.class, () -> assertInterpolation(1, ABSOLUTE_ERROR_1));
    }

    /**
     * Verifies that interpolate returns expected result when second degree polynomial.
     *
     * @throws InterpolationException if interpolation fails
     * @throws SortingException if sorting fails
     */
    @Test
    void interpolate_whenSecondDegreePolynomial_returnsExpectedResult() throws InterpolationException,
            SortingException {
        assertInterpolation(2, ABSOLUTE_ERROR_2);
    }

    /**
     * Verifies that interpolate returns expected result when third degree polynomial.
     *
     * @throws InterpolationException if interpolation fails
     * @throws SortingException if sorting fails
     */
    @Test
    void interpolate_whenThirdDegreePolynomial_returnsExpectedResult() throws InterpolationException, SortingException {
        assertInterpolation(DEGREE_3, ABSOLUTE_ERROR_3);
    }

    /**
     * Verifies that interpolate returns expected result when fourth degree polynomial.
     *
     * @throws InterpolationException if interpolation fails
     * @throws SortingException if sorting fails
     */
    @Test
    void interpolate_whenFourthDegreePolynomial_returnsExpectedResult() throws InterpolationException,
            SortingException {
        assertInterpolation(DEGREE_4, ABSOLUTE_ERROR_4);
    }

    /**
     * Verifies that interpolate returns expected result when fifth degree polynomial.
     *
     * @throws InterpolationException if interpolation fails
     * @throws SortingException if sorting fails
     */
    @Test
    void interpolate_whenFifthDegreePolynomial_returnsExpectedResult() throws InterpolationException, SortingException {
        assertInterpolation(DEGREE_5, ABSOLUTE_ERROR_5);
    }

    /**
     * Verifies that interpolate throws illegal argument exception when mismatched length.
     */
    @Test
    void interpolate_whenMismatchedLength_throwsIllegalArgumentException() {
    /**
     * X.
     */
        final var x = new double[SAMPLES];
    /**
     * Y.
     */
        final var y = new double[SAMPLES + 1];
        assertThrows(IllegalArgumentException.class, () -> new RationalInterpolator(x, y));
    }

    /**
     * Verifies that interpolate throws illegal argument exception when not enough samples.
     */
    @Test
    void interpolate_whenNotEnoughSamples_throwsIllegalArgumentException() {
    /**
     * X.
     */
        final var x = new double[1];
    /**
     * Y.
     */
        final var y = new double[1];
        assertThrows(IllegalArgumentException.class, () -> new RationalInterpolator(x, y));
    }

    /**
     * Verifies that interpolate throws illegal argument exception when not enough samples to take into account.
     */
    @Test
    void interpolate_whenNotEnoughSamplesToTakeIntoAccount_throwsIllegalArgumentException() {
    /**
     * X.
     */
        final var x = new double[SAMPLES];
    /**
     * Y.
     */
        final var y = new double[SAMPLES];
        assertThrows(IllegalArgumentException.class, () -> new RationalInterpolator(x, y, 1));
    }

    /**
     * Verifies that interpolate throws illegal argument exception when too many points to take into account.
     */
    @Test
    void interpolate_whenTooManyPointsToTakeIntoAccount_throwsIllegalArgumentException() {
    /**
     * X.
     */
        final var x = new double[SAMPLES];
    /**
     * Y.
     */
        final var y = new double[SAMPLES];
        assertThrows(IllegalArgumentException.class, () -> new RationalInterpolator(x, y, SAMPLES + 1));
    }

    /**
     * Asserts that interpolation of a generated polynomial behaves as expected.
     *
     * @param degree degree of the polynomial
     * @param error absolute error tolerated
     * @throws InterpolationException if interpolation fails
     * @throws SortingException if sorting fails
     */
    private static void assertInterpolation(final int degree, final double error) throws InterpolationException,
            SortingException {
        final var randomizer = new UniformRandomizer(new Random(SEED));
    /**
     * Roots.
     */
        final var roots = new double[degree];
    /**
     * Poles.
     */
        final var poles = new double[degree];
    /**
     * Num polynomial.
     */
        final var numPolynomial = buildPolynomial(randomizer, degree, roots);
    /**
     * Denom polynomial.
     */
        final var denomPolynomial = buildPolynomial(randomizer, degree, poles);

        // create multiple samples and evaluations
    /**
     * Unordered x.
     */
        final var unorderedX = new double[SAMPLES];
    /**
     * Unordered y.
     */
        final var unorderedY = new double[SAMPLES];
        for (var i = 0; i < SAMPLES; i++) {
            unorderedX[i] = randomizer.nextDouble(MIN_VALUE, MAX_VALUE);
            unorderedY[i] = numPolynomial.evaluate(unorderedX[i]) / denomPolynomial.evaluate(unorderedX[i]);
        }

        // order values by ascending x
    /**
     * X.
     */
        final var x = Arrays.copyOf(unorderedX, SAMPLES);
    /**
     * Y.
     */
        final var y = new double[SAMPLES];
    /**
     * Indices.
     */
        final var indices = Sorter.create().sortWithIndices(x);
        for (var i = 0; i < SAMPLES; i++) {
            y[i] = unorderedY[indices[i]];
        }

        // check data
        for (int i = 0; i < SAMPLES; i++) {
            assertEquals(y[i], numPolynomial.evaluate(x[i]) / denomPolynomial.evaluate(x[i]), 0.0);
        }

    /**
     * Interpolator.
     */
        final var interpolator = new RationalInterpolator(x, y);

        // check that interpolator passes through provided points
        for (var i = 0; i < SAMPLES; i++) {
            assertEquals(y[i], interpolator.interpolate(x[i]), 0.0);
        }

        // check random values
    /**
     * Accuracy.
     */
        var accuracy = 0.0;
        for (var i = 0; i < INTERPOLATIONS; i++) {
    /**
     * Xi.
     */
            final var xi = randomizer.nextDouble(MIN_VALUE, MAX_VALUE);
            assertEquals(numPolynomial.evaluate(xi) / denomPolynomial.evaluate(xi),
                    interpolator.interpolate(xi), error);
    /**
     * Dy.
     */
            final var dy = interpolator.getDy();
            accuracy += dy / INTERPOLATIONS;
        }

        Logger.getLogger(PolynomialInterpolatorTest.class.getName())
                .log(Level.INFO, String.format("accuracy: %f degree: %d", accuracy, degree));
    }

    /**
     * Builds a random polynomial.
     *
     * @param randomizer randomizer used to generate random values
     * @param degree degree of the polynomial
     * @param roots array where generated roots are stored
     * @return the built polynomial
     */
    private static Polynomial buildPolynomial(final UniformRandomizer randomizer,
            final int degree, final double[] roots) {
    /**
     * Result.
     */
        final var result = new Polynomial(1.0);
        for (var i = 0; i < degree; i++) {
    /**
     * Root.
     */
            final var root = randomizer.nextDouble(MIN_VALUE, MAX_VALUE);
    /**
     * Poly.
     */
            final var poly = new Polynomial(-root, 1.0);
            result.multiply(poly);

            roots[i] = root;
        }

    /**
     * Result.
     */
        return result;
    }
}
