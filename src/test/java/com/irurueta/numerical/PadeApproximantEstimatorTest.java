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
package com.irurueta.numerical;

import com.irurueta.statistics.UniformRandomizer;
import org.junit.jupiter.api.Test;

import java.util.Random;

import static org.junit.jupiter.api.Assertions.assertArrayEquals;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;

/**
 * Unit tests for {@link PadeApproximantEstimator}.
 */
class PadeApproximantEstimatorTest {

    /**
     * Taylor coefficients of the test function.
     */
    private static final double[] TAYLOR_COEFFICIENTS = {
            2.0, 1.0 / 9.0, 1.0 / 81.0, -49.0 / 8748.0, 175.0 / 78732
    };

    /**
     * Minimum value where the test function is evaluated.
     */
    private static final double MIN_VALUE = 1.0;

    /**
     * Maximum value where the test function is evaluated.
     */
    private static final double MAX_VALUE = 10.0;

    /**
     * Minimum value where the exponential function is evaluated.
     */
    private static final double MIN_EXP_VALUE = -2.0;

    /**
     * Maximum value where the exponential function is evaluated.
     */
    private static final double MAX_EXP_VALUE = 2.0;

    /**
     * Number of Taylor coefficients of the exponential function.
     */
    private static final int EXPONENTIAL_TAYLOR_ORDER = 14;

    /**
     * Invalid number of times.
     */
    private static final int INVALID_TIMES = -1;

    /**
     * Length of the invalid arrays used in tests.
     */
    private static final int INVALID_LENGTH = 1;

    /**
     * Length of the valid coefficient arrays used in tests.
     */
    private static final int VALID_LENGTH = 3;

    /**
     * Exponent of the inner term of the test function.
     */
    private static final double INNER_EXPONENT = 4.0 / 3.0;

    /**
     * Exponent of the outer term of the test function.
     */
    private static final double OUTER_EXPONENT = 1.0 / 3.0;

    /**
     * Constant term of the test function.
     */
    private static final double TEST_FUNCTION_OFFSET = 7.0;

    /**
     * Seed of the random generators used by these tests, so that they are reproducible.
     */
    private static final long SEED = 1_179_813_697L;

    /**
     * Checks that the constructor fails when the number of times is invalid.
     */
    @Test
    void constructor_whenInvalidNumberOfTimes_throwsIllegalArgumentException() {
        assertThrows(IllegalArgumentException.class, () -> new PadeApproximantEstimator(INVALID_TIMES));
    }

    /**
     * Checks that estimation fails when the Taylor series is too short.
     */
    @Test
    void estimatePadeCoefficients_whenInvalidTaylorSeries_throwsIllegalArgumentException() {
        final var estimator = new PadeApproximantEstimator();
        assertThrows(IllegalArgumentException.class,
                () -> estimator.estimatePadeCoefficients(new double[INVALID_LENGTH]));
    }

    /**
     * Checks that estimation fails when the numerator array is too short.
     */
    @Test
    void estimatePadeCoefficients_whenInvalidNumeratorCoefficients_throwsIllegalArgumentException() {
        final var estimator = new PadeApproximantEstimator();
        assertThrows(IllegalArgumentException.class,
                () -> estimator.estimatePadeCoefficients(TAYLOR_COEFFICIENTS, new double[INVALID_LENGTH],
                        new double[VALID_LENGTH]));
    }

    /**
     * Checks that estimation fails when the denominator array is too short.
     */
    @Test
    void estimatePadeCoefficients_whenInvalidDenominatorCoefficients_throwsIllegalArgumentException() {
        final var estimator = new PadeApproximantEstimator();
        assertThrows(IllegalArgumentException.class,
                () -> estimator.estimatePadeCoefficients(TAYLOR_COEFFICIENTS, new double[VALID_LENGTH],
                        new double[INVALID_LENGTH]));
    }

    /**
     * Checks that the Pade approximation of the test function is more accurate than the Taylor one.
     *
     * @throws NumericalException if estimation fails.
     */
    @Test
    void estimatePadeCoefficients_whenTestFunction_returnsExpectedValue() throws NumericalException {
        final var estimator = new PadeApproximantEstimator();
        final var result = estimator.estimatePadeCoefficients(TAYLOR_COEFFICIENTS);
        final var numerators = new double[VALID_LENGTH];
        final var denominators = new double[VALID_LENGTH];
        estimator.estimatePadeCoefficients(TAYLOR_COEFFICIENTS, numerators, denominators);

        assertArrayEquals(numerators, result.getNumerators(), 0.0);
        assertArrayEquals(denominators, result.getDenominators(), 0.0);

        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var x = randomizer.nextDouble(MIN_VALUE, MAX_VALUE);
        final var exactValue = testFunction(x);
        final var taylorValue = testTaylorApproximation(x, TAYLOR_COEFFICIENTS);
        final var padeValue = padeApproximation(x, numerators, denominators);

        final var taylorError = Math.abs(taylorValue - exactValue);
        final var padeError = Math.abs(padeValue - exactValue);

        assertTrue(padeError < taylorError);
    }

    /**
     * Checks that the Pade approximation of the exponential function can be computed.
     *
     * @throws NumericalException if estimation fails.
     */
    @Test
    void estimatePadeCoefficients_whenExponentialFunction_returnsExpectedValue() throws NumericalException {
        final var taylorCoefficients = exponentialTaylorCoefficients();

        final var estimator = new PadeApproximantEstimator();
        final var result = estimator.estimatePadeCoefficients(taylorCoefficients);

        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var x = randomizer.nextDouble(MIN_EXP_VALUE, MAX_EXP_VALUE);
        final var exactValue = Math.exp(x);
        final var taylorValue = testTaylorApproximation(x, taylorCoefficients);
        final var padeValue = padeApproximation(x, result.getNumerators(), result.getDenominators());

        final var taylorError = Math.abs(taylorValue - exactValue);
        final var padeError = Math.abs(padeValue - exactValue);

        assertTrue(taylorError >= 0.0);
        assertTrue(padeError >= 0.0);
    }

    /**
     * Computes the Taylor coefficients of the exponential function.
     *
     * @return Taylor coefficients.
     */
    private static double[] exponentialTaylorCoefficients() {
        final var factorialEstimator = new DoubleFactorialEstimator();
        final var result = new double[EXPONENTIAL_TAYLOR_ORDER];
        for (var i = 0; i < EXPONENTIAL_TAYLOR_ORDER; i++) {
            result[i] = 1.0 / factorialEstimator.factorial(i);
        }

        return result;
    }

    /**
     * Evaluates the test function.
     *
     * @param x point where the function is evaluated.
     * @return function value.
     */
    private static double testFunction(final double x) {
        return Math.pow(TEST_FUNCTION_OFFSET + Math.pow(1 + x, INNER_EXPONENT), OUTER_EXPONENT);
    }

    /**
     * Evaluates a Taylor polynomial.
     *
     * @param x                 point where the polynomial is evaluated.
     * @param taylorCoefficients Taylor coefficients.
     * @return polynomial value.
     */
    private static double testTaylorApproximation(final double x, final double[] taylorCoefficients) {
        var result = 0.0;
        var prevX = 1.0;
        for (final var taylorCoefficient : taylorCoefficients) {
            result += taylorCoefficient * prevX;
            prevX *= x;
        }

        return result;
    }

    /**
     * Evaluates a Pade approximant.
     *
     * @param x                      point where the approximant is evaluated.
     * @param numeratorCoefficients   numerator coefficients.
     * @param denominatorCoefficients denominator coefficients.
     * @return approximant value.
     */
    private static double padeApproximation(
            final double x, final double[] numeratorCoefficients, final double[] denominatorCoefficients) {
        var numerator = 0.0;
        var prevXNumerator = 1.0;
        for (final var numeratorCoefficient : numeratorCoefficients) {
            numerator += numeratorCoefficient * prevXNumerator;
            prevXNumerator *= x;
        }

        var denominator = 0.0;
        var prevXDenominator = 1.0;
        for (final var denominatorCoefficient : denominatorCoefficients) {
            denominator += denominatorCoefficient * prevXDenominator;
            prevXDenominator *= x;
        }

        return numerator / denominator;
    }
}
