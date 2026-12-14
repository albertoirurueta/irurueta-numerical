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
 * Unit tests for {@link PolynomialInterpolator}.
 */
class PolynomialInterpolatorTest {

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
    private static final int SAMPLES = 10;

    /**
     * Interpolations.
     */
    private static final int INTERPOLATIONS = 1000;

    /**
     * Absolute error 1.
     */
    private static final double ABSOLUTE_ERROR_1 = 1e-5;

    /**
     * Absolute error 2.
     */
    private static final double ABSOLUTE_ERROR_2 = 1e-3;

    /**
     * Absolute error 3.
     */
    private static final double ABSOLUTE_ERROR_3 = 1.0;

    /**
     * Absolute error 4.
     */
    private static final double ABSOLUTE_ERROR_4 = 1.0;

    /**
     * Absolute error 5.
     */
    private static final double ABSOLUTE_ERROR_5 = 3.0;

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
     * Number of samples 3.
     */
    private static final int SAMPLES_3 = 3;

    /**
     * Number of samples 4.
     */
    private static final int SAMPLES_4 = 4;

    /**
     * Number of samples 5.
     */
    private static final int SAMPLES_5 = 5;

    /**
     * Number of samples 6.
     */
    private static final int SAMPLES_6 = 6;

    /**
     * Seed of the random generators used by these tests, so that they are reproducible.
     */
    private static final long SEED = 2_488_120_133L;

    /**
     * Verifies that interpolate returns expected result when first degree polynomial.
     *
     * @throws InterpolationException if interpolation fails
     * @throws SortingException if sorting fails
     */
    @Test
    void interpolate_whenFirstDegreePolynomial_returnsExpectedResult() throws InterpolationException, SortingException {
        assertInterpolation(1, SAMPLES, ABSOLUTE_ERROR_1);
    }

    /**
     * Verifies that interpolate returns expected result when first degree polynomial minimum samples.
     *
     * @throws InterpolationException if interpolation fails
     * @throws SortingException if sorting fails
     */
    @Test
    void interpolate_whenFirstDegreePolynomialMinimumSamples_returnsExpectedResult() throws InterpolationException,
            SortingException {
        assertInterpolation(1, 2, ABSOLUTE_ERROR_1);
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
        assertInterpolation(2, SAMPLES, ABSOLUTE_ERROR_2);
    }

    /**
     * Verifies that interpolate returns expected result when second degree polynomial minimum samples.
     *
     * @throws InterpolationException if interpolation fails
     * @throws SortingException if sorting fails
     */
    @Test
    void interpolate_whenSecondDegreePolynomialMinimumSamples_returnsExpectedResult() throws InterpolationException,
            SortingException {
        assertInterpolation(2, SAMPLES_3, ABSOLUTE_ERROR_2);
    }

    /**
     * Verifies that interpolate returns expected result when third degree polynomial.
     *
     * @throws InterpolationException if interpolation fails
     * @throws SortingException if sorting fails
     */
    @Test
    void interpolate_whenThirdDegreePolynomial_returnsExpectedResult() throws InterpolationException, SortingException {
        assertInterpolation(DEGREE_3, SAMPLES, ABSOLUTE_ERROR_3);
    }

    /**
     * Verifies that interpolate returns expected result when third degree polynomial minimum samples.
     *
     * @throws InterpolationException if interpolation fails
     * @throws SortingException if sorting fails
     */
    @Test
    void interpolate_whenThirdDegreePolynomialMinimumSamples_returnsExpectedResult() throws InterpolationException,
            SortingException {
        assertInterpolation(DEGREE_3, SAMPLES_4, ABSOLUTE_ERROR_3);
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
        assertInterpolation(DEGREE_4, SAMPLES, ABSOLUTE_ERROR_4);
    }

    /**
     * Verifies that interpolate returns expected result when fourth degree polynomial minimum samples.
     *
     * @throws InterpolationException if interpolation fails
     * @throws SortingException if sorting fails
     */
    @Test
    void interpolate_whenFourthDegreePolynomialMinimumSamples_returnsExpectedResult() throws InterpolationException,
            SortingException {
        assertInterpolation(DEGREE_4, SAMPLES_5, ABSOLUTE_ERROR_4);
    }

    /**
     * Verifies that interpolate returns expected result when fifth degree polynomial minimum samples.
     *
     * @throws InterpolationException if interpolation fails
     * @throws SortingException if sorting fails
     */
    @Test
    void interpolate_whenFifthDegreePolynomialMinimumSamples_returnsExpectedResult() throws InterpolationException,
            SortingException {
        assertInterpolation(DEGREE_5, SAMPLES_6, ABSOLUTE_ERROR_5);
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
        assertThrows(IllegalArgumentException.class, () -> new PolynomialInterpolator(x, y));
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
        assertThrows(IllegalArgumentException.class, () -> new PolynomialInterpolator(x, y));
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
        assertThrows(IllegalArgumentException.class, () -> new PolynomialInterpolator(x, y, 1));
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
        assertThrows(IllegalArgumentException.class, () -> new PolynomialInterpolator(x, y, SAMPLES + 1));
    }

    /**
     * Asserts that interpolation of a generated polynomial behaves as expected.
     *
     * @param degree degree of the polynomial
     * @param samples number of samples
     * @param error absolute error tolerated
     * @throws InterpolationException if interpolation fails
     * @throws SortingException if sorting fails
     */
    private static void assertInterpolation(final int degree, final int samples, final double error)
            throws InterpolationException, SortingException {
        final var randomizer = new UniformRandomizer(new Random(SEED));
    /**
     * Roots.
     */
        final var roots = new double[degree];
    /**
     * Polynomial.
     */
        final var polynomial = buildPolynomial(randomizer, degree, roots);

        for (var i = 0; i < degree; i++) {
            assertEquals(0.0, polynomial.evaluate(roots[i]), error);
        }

        // create multiple samples and evaluations
    /**
     * Unordered x.
     */
        final var unorderedX = new double[samples];
    /**
     * Unordered y.
     */
        final var unorderedY = new double[samples];
        for (var i = 0; i < samples; i++) {
            unorderedX[i] = randomizer.nextDouble(MIN_VALUE, MAX_VALUE);
            unorderedY[i] = polynomial.evaluate(unorderedX[i]);
        }

        // order values by ascending x
    /**
     * X.
     */
        final var x = Arrays.copyOf(unorderedX, samples);
    /**
     * Y.
     */
        final var y = new double[samples];
    /**
     * Indices.
     */
        final var indices = Sorter.create().sortWithIndices(x);
        for (var i = 0; i < samples; i++) {
            y[i] = unorderedY[indices[i]];
        }

        // check data
        for (var i = 0; i < samples; i++) {
            assertEquals(y[i], polynomial.evaluate(x[i]), 0.0);
        }

    /**
     * Interpolator.
     */
        final var interpolator = new PolynomialInterpolator(x, y);

        // check that interpolator passes through provided points
        for (var i = 0; i < samples; i++) {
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
            assertEquals(polynomial.evaluate(xi), interpolator.interpolate(xi), error);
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
