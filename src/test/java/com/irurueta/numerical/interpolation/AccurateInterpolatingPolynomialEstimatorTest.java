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

import static org.junit.jupiter.api.Assertions.assertArrayEquals;

import com.irurueta.numerical.polynomials.Polynomial;
import com.irurueta.statistics.UniformRandomizer;

import org.junit.jupiter.api.Test;

import java.util.Random;

/**
 * Unit tests for {@link AccurateInterpolatingPolynomialEstimator}.
 */
class AccurateInterpolatingPolynomialEstimatorTest {

    /**
     * Min value.
     */
    private static final double MIN_VALUE = -1.0;

    /**
     * Max value.
     */
    private static final double MAX_VALUE = 1.0;

    /**
     * Absolute error.
     */
    private static final double ABSOLUTE_ERROR = 1e-8;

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
     * Polynomial degree of 6.
     */
    private static final int DEGREE_6 = 6;

    /**
     * Seed of the random generators used by these tests, so that they are reproducible.
     */
    private static final long SEED = 6_146_803_578L;

    /**
     * Verifies that estimate returns expected result when first degree.
     *
     * @throws InterpolationException if interpolation fails
     */
    @Test
    void estimate_whenFirstDegree_returnsExpectedResult() throws InterpolationException {
        assertEstimation(1);
    }

    /**
     * Verifies that estimate returns expected result when second degree.
     *
     * @throws InterpolationException if interpolation fails
     */
    @Test
    void estimate_whenSecondDegree_returnsExpectedResult() throws InterpolationException {
        assertEstimation(2);
    }

    /**
     * Verifies that estimate returns expected result when third degree.
     *
     * @throws InterpolationException if interpolation fails
     */
    @Test
    void estimate_whenThirdDegree_returnsExpectedResult() throws InterpolationException {
        assertEstimation(DEGREE_3);
    }

    /**
     * Verifies that estimate returns expected result when fourth degree.
     *
     * @throws InterpolationException if interpolation fails
     */
    @Test
    void estimate_whenFourthDegree_returnsExpectedResult() throws InterpolationException {
        assertEstimation(DEGREE_4);
    }

    /**
     * Verifies that estimate returns expected result when fifth degree.
     *
     * @throws InterpolationException if interpolation fails
     */
    @Test
    void estimate_whenFifthDegree_returnsExpectedResult() throws InterpolationException {
        assertEstimation(DEGREE_5);
    }

    /**
     * Verifies that estimate returns expected result when sixth degree.
     *
     * @throws InterpolationException if interpolation fails
     */
    @Test
    void estimate_whenSixthDegree_returnsExpectedResult() throws InterpolationException {
        assertEstimation(DEGREE_6);
    }

    /**
     * Verifies that estimateCoefficients returns expected result when first degree.
     *
     * @throws InterpolationException if interpolation fails
     */
    @Test
    void estimateCoefficients_whenFirstDegree_returnsExpectedResult() throws InterpolationException {
        assertEstimationCoefficients(1);
    }

    /**
     * Verifies that estimateCoefficients returns expected result when second degree.
     *
     * @throws InterpolationException if interpolation fails
     */
    @Test
    void estimateCoefficients_whenSecondDegree_returnsExpectedResult() throws InterpolationException {
        assertEstimationCoefficients(2);
    }

    /**
     * Verifies that estimateCoefficients returns expected result when third degree.
     *
     * @throws InterpolationException if interpolation fails
     */
    @Test
    void estimateCoefficients_whenThirdDegree_returnsExpectedResult() throws InterpolationException {
        assertEstimationCoefficients(DEGREE_3);
    }

    /**
     * Verifies that estimateCoefficients returns expected result when fourth degree.
     *
     * @throws InterpolationException if interpolation fails
     */
    @Test
    void estimateCoefficients_whenFourthDegree_returnsExpectedResult() throws InterpolationException {
        assertEstimationCoefficients(DEGREE_4);
    }

    /**
     * Verifies that estimateCoefficients returns expected result when fifth degree.
     *
     * @throws InterpolationException if interpolation fails
     */
    @Test
    void estimateCoefficients_whenFifthDegree_returnsExpectedResult() throws InterpolationException {
        assertEstimationCoefficients(DEGREE_5);
    }

    /**
     * Verifies that estimateCoefficients returns expected result when sixth degree.
     *
     * @throws InterpolationException if interpolation fails
     */
    @Test
    void estimateCoefficients_whenSixthDegree_returnsExpectedResult() throws InterpolationException {
        assertEstimationCoefficients(DEGREE_6);
    }

    /**
     * Asserts that estimation of a generated polynomial behaves as expected.
     *
     * @param degree degree of the polynomial
     * @throws InterpolationException if interpolation fails
     */
    private static void assertEstimation(final int degree) throws InterpolationException {
        final var randomizer = new UniformRandomizer(new Random(SEED));
    /**
     * Polynomial.
     */
        final var polynomial = buildPolynomial(randomizer, degree);

    /**
     * Samples.
     */
        final var samples = degree + 1;
    /**
     * X.
     */
        final var x = new double[samples];
    /**
     * Y.
     */
        final var y = new double[samples];

        for (var i = 0; i < samples; i++) {
            x[i] = randomizer.nextDouble(MIN_VALUE, MAX_VALUE);
            y[i] = polynomial.evaluate(x[i]);
        }

    /**
     * Estimator.
     */
        final var estimator = new AccurateInterpolatingPolynomialEstimator();

    /**
     * Result.
     */
        final var result = new double[samples];
        estimator.estimate(x, y, result);

        assertArrayEquals(polynomial.getPolyParams(), result, ABSOLUTE_ERROR);
    }

    /**
     * Asserts that estimation of coefficients of a generated polynomial behaves as expected.
     *
     * @param degree degree of the polynomial
     * @throws InterpolationException if interpolation fails
     */
    private static void assertEstimationCoefficients(final int degree) throws InterpolationException {
        final var randomizer = new UniformRandomizer(new Random(SEED));
    /**
     * Polynomial.
     */
        final var polynomial = buildPolynomial(randomizer, degree);

    /**
     * Samples.
     */
        final var samples = degree + 1;
    /**
     * X.
     */
        final var x = new double[samples];
    /**
     * Y.
     */
        final var y = new double[samples];

        for (var i = 0; i < samples; i++) {
            x[i] = randomizer.nextDouble(MIN_VALUE, MAX_VALUE);
            y[i] = polynomial.evaluate(x[i]);
        }

    /**
     * Estimator.
     */
        final var estimator = new AccurateInterpolatingPolynomialEstimator();

    /**
     * Result.
     */
        final var result = estimator.estimateCoefficients(x, y);

        assertArrayEquals(polynomial.getPolyParams(), result, ABSOLUTE_ERROR);
    }

    /**
     * Builds a random polynomial.
     *
     * @param randomizer randomizer used to generate random values
     * @param degree degree of the polynomial
     * @return the built polynomial
     */
    private static Polynomial buildPolynomial(final UniformRandomizer randomizer, final int degree) {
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
        }

    /**
     * Result.
     */
        return result;
    }
}
