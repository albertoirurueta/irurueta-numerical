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
package com.irurueta.numerical.integration;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertFalse;
import static org.junit.jupiter.api.Assertions.assertTrue;

import com.irurueta.algebra.Matrix;
import com.irurueta.algebra.WrongSizeException;
import com.irurueta.numerical.polynomials.Polynomial;
import com.irurueta.statistics.Gamma;
import com.irurueta.statistics.UniformRandomizer;
import java.util.Random;

import org.junit.jupiter.api.Test;

/**
 * Unit tests for {@link SimpsonMidPointQuadratureMatrixIntegrator}.
 */
class SimpsonMidPointQuadratureMatrixIntegratorTest {

    /**
     * Min value used by the tests.
     */
    private static final double MIN_VALUE = -10.0;

    /**
     * Max value used by the tests.
     */
    private static final double MAX_VALUE = 10.0;

    /**
     * Max lambda used by the tests.
     */
    private static final double MAX_LAMBDA = 1.0;

    /**
     * Fixed seed used to make randomized exponential integration tests deterministic.
     */
    private static final long SEED = 7_736_412_987L;

    /**
     * Number of randomized trials executed by exponential integration tests.
     */
    private static final int TIMES = 20;

    /**
     * Minimum length of the integration interval used in exponential integration tests.
     */
    private static final double MIN_INTERVAL = 0.5;

    /**
     * Minimum absolute value of lambda used in exponential integration tests, to avoid ill-conditioned values
     * close to zero.
     */
    private static final double MIN_ABS_LAMBDA = 0.1;

    /**
     * Relative convergence accuracy used by the integrator in exponential integration tests.
     */
    private static final double EPS_EXPONENTIAL = 1e-8;

    /**
     * Minimum absolute value of lambda used in the small lambda (near-constant integrand) exponential test.
     */
    private static final double MIN_SMALL_LAMBDA = 1e-6;

    /**
     * Minimum distance between the root of the first degree polynomial and the middle of the integration interval,
     * so that the expected integral is not close to zero (the relative convergence criterion of the integrator
     * cannot be met for integrals close to zero).
     */
    private static final double MIN_ROOT_DISTANCE = 1.0;

    /**
     * Absolute error 1 used by the tests.
     */
    private static final double ABSOLUTE_ERROR_1 = 1e-10;

    /**
     * Absolute error exponential used by the tests.
     */
    private static final double ABSOLUTE_ERROR_EXPONENTIAL = 1e-6;

    /**
     * Absolute error improper 1 used by the tests.
     */
    private static final double ABSOLUTE_ERROR_IMPROPER_1 = 1e-8;

    /**
     * Absolute error improper 3 used by the tests.
     */
    private static final double ABSOLUTE_ERROR_IMPROPER_3 = 1e-5;

    /**
     * Almost infinity used by the tests.
     */
    private static final double ALMOST_INFINITY = 1e99;

    /**
     * Maximum number of function evaluations expected when integrating a smooth function. Mid-point quadratures
     * triple the number of points on each refinement, so a 9/8 extrapolation with a reduced maximum number of
     * refinements must converge with fewer evaluations than the former 4/3 extrapolation did.
     * Note: 729 (3^6) evaluations is the minimum possible, since convergence is first checked
     * at the 7th stage (after JMIN); smooth integrands converge there. Before the fix this took
     * 6561 to 59049 evaluations.
     */
    private static final int MAX_EVALUATIONS = 1000;

    /**
     * Expected value of the improper integral.
     */
    private static final double EXPECTED_IMPROPER_INTEGRAL = 1.24663;

    /**
     * Checks that {@code integrate} returns expected result when first degree polynomial.
     *
     * @throws IntegrationException if integration fails.
     * @throws WrongSizeException if a matrix cannot be built.
     */
    @Test
    void integrate_whenFirstDegreePolynomial_returnsExpectedResult() throws IntegrationException, WrongSizeException {
        assertPolynomialIntegration();
    }

    /**
     * Checks that {@code integrate} returns expected result when exponential function.
     *
     * @throws WrongSizeException if a matrix cannot be built.
     * @throws IntegrationException if integration fails.
     */
    @Test
    void integrate_whenExponentialFunction_returnsExpectedResult() throws WrongSizeException, IntegrationException {

        final var randomizer = new UniformRandomizer(new Random(SEED));
        for (var t = 0; t < TIMES; t++) {
            final var a = randomizer.nextDouble(MIN_VALUE, MAX_VALUE - MIN_INTERVAL);
            final var b = randomizer.nextDouble(a + MIN_INTERVAL, MAX_VALUE);
            final var lambda = randomizer.nextDouble(MIN_ABS_LAMBDA, MAX_LAMBDA)
                    * (randomizer.nextBoolean() ? 1.0 : -1.0);

            final var expected = 1.0 / lambda * (Math.exp(lambda * b) - Math.exp(lambda * a));

            assertExponentialIntegration(a, b, lambda, expected);
        }
    }

    /**
     * Checks that {@code integrate} returns expected result when exponential with small lambda.
     *
     * @throws WrongSizeException if a matrix cannot be built.
     * @throws IntegrationException if integration fails.
     */
    @Test
    void integrate_whenExponentialWithSmallLambda_returnsExpectedResult() throws WrongSizeException,
            IntegrationException {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        for (var t = 0; t < TIMES; t++) {
            assertSmallLambdaExponentialIntegration(randomizer);
        }
    }

    /**
     * Checks that {@code integrate} returns expected result when improper integrand with singularities.
     *
     * @throws IntegrationException if integration fails.
     * @throws WrongSizeException if a matrix cannot be built.
     */
    @Test
    void integrate_whenImproperIntegrandWithSingularities_returnsExpectedResult() throws IntegrationException,
            WrongSizeException {

        final var listener = new MatrixSingleDimensionFunctionEvaluatorListener() {

            @Override
            public void evaluate(final double point, final Matrix result) {
                result.setElementAtIndex(0, Math.log(point) * Math.log(1 - point));
            }

            @Override
            public int getRows() {
                return 1;
            }

            @Override
            public int getColumns() {
                return 1;
            }
        };

        final var integrator = new SimpsonMidPointQuadratureMatrixIntegrator(0.0, 1.0, listener);

        final var integrationResult = new Matrix(1, 1);
        integrator.integrate(integrationResult);

        // check
        final var expected = 2.0 - Math.PI * Math.PI / 6.0;
        final var expectedResult = new Matrix(1, 1);
        expectedResult.setElementAtIndex(0, expected);
        assertTrue(expectedResult.equals(integrationResult, ABSOLUTE_ERROR_IMPROPER_1));
    }

    /**
     * Checks that {@code integrate} returns wrong result when improper integral from zero to infinity.
     *
     * @throws IntegrationException if integration fails.
     * @throws WrongSizeException if a matrix cannot be built.
     */
    @Test
    void integrate_whenImproperIntegralFromZeroToInfinity_returnsWrongResult() throws IntegrationException,
            WrongSizeException {

        final var listener = new MatrixSingleDimensionFunctionEvaluatorListener() {

            @Override
            public void evaluate(final double point, final Matrix result) {
                result.setElementAtIndex(0, Math.pow(point, -2.0 / 7.0) * Math.exp(-point * point));
            }

            @Override
            public int getRows() {
                return 1;
            }

            @Override
            public int getColumns() {
                return 1;
            }
        };

        final var integrator = new SimpsonMidPointQuadratureMatrixIntegrator(0.0, ALMOST_INFINITY, listener);

        final var integrationResult = new Matrix(1, 1);
        integrator.integrate(integrationResult);

        final var expected = 0.5 * Math.exp(Gamma.gammln(5.0 / 14.0));
        assertEquals(EXPECTED_IMPROPER_INTEGRAL, expected, ABSOLUTE_ERROR_IMPROPER_3);

        // check
        final var expectedResult = new Matrix(1, 1);
        expectedResult.setElementAtIndex(0, expected);
        assertFalse(expectedResult.equals(integrationResult, ABSOLUTE_ERROR_IMPROPER_3));
    }

    /**
     * Checks that {@code getIntegratorType} returns expected value when created.
     *
     * @throws WrongSizeException if a matrix cannot be built.
     */
    @Test
    void getIntegratorType_whenCreated_returnsExpectedValue() throws WrongSizeException {
        final var listener = new MatrixSingleDimensionFunctionEvaluatorListener() {

            @Override
            public void evaluate(final double point, final Matrix result) {
                // no action needed
            }

            @Override
            public int getRows() {
                return 1;
            }

            @Override
            public int getColumns() {
                return 1;
            }
        };

        final var integrator = new SimpsonMidPointQuadratureMatrixIntegrator(0.0, 1.0, listener);
        assertEquals(IntegratorType.SIMPSON, integrator.getIntegratorType());
    }

    /**
     * Checks that {@code getQuadratureType} returns expected value when created.
     *
     * @throws WrongSizeException if a matrix cannot be built.
     */
    @Test
    void getQuadratureType_whenCreated_returnsExpectedValue() throws WrongSizeException {
        final var listener = new MatrixSingleDimensionFunctionEvaluatorListener() {

            @Override
            public void evaluate(final double point, final Matrix result) {
                // no action needed
            }

            @Override
            public int getRows() {
                return 1;
            }

            @Override
            public int getColumns() {
                return 1;
            }
        };

        final var integrator = new SimpsonMidPointQuadratureMatrixIntegrator(0.0, 1.0, listener);
        assertEquals(QuadratureType.MID_POINT, integrator.getQuadratureType());
    }

    /**
     * Checks that {@code integrate} returns expected result with few evaluations when smooth function.
     *
     * @throws IntegrationException if integration fails.
     * @throws WrongSizeException if a matrix cannot be built.
     */
    @Test
    void integrate_whenSmoothFunction_returnsExpectedResultWithFewEvaluations()
            throws IntegrationException, WrongSizeException {
        final var expected0 = Math.exp(2.0) - Math.exp(1.0);
        final var expected1 = 0.5 * (Math.exp(4.0) - Math.exp(2.0));
        final var counter = new int[1];

        final var listener = new MatrixSingleDimensionFunctionEvaluatorListener() {

            @Override
            public void evaluate(final double point, final Matrix result) {
                counter[0]++;
                result.setElementAtIndex(0, Math.exp(point));
                result.setElementAtIndex(1, Math.exp(2.0 * point));
            }

            @Override
            public int getRows() {
                return 2;
            }

            @Override
            public int getColumns() {
                return 1;
            }
        };

        final var integrator = new SimpsonMidPointQuadratureMatrixIntegrator(1.0, 2.0, listener, 1e-8);

        final var integrationResult = new Matrix(2, 1);
        integrator.integrate(integrationResult);

        assertEquals(expected0, integrationResult.getElementAtIndex(0),
                1e-6 * Math.max(1.0, Math.abs(expected0)));
        assertEquals(expected1, integrationResult.getElementAtIndex(1),
                1e-6 * Math.max(1.0, Math.abs(expected1)));
        assertTrue(counter[0] <= MAX_EVALUATIONS);
    }

    /**
     * Asserts polynomial integration.
     *
     * @throws IntegrationException if integration fails.
     * @throws WrongSizeException if a matrix cannot be built.
     */
    private static void assertPolynomialIntegration() throws IntegrationException, WrongSizeException {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        for (var t = 0; t < TIMES; t++) {
            assertPolynomialIntegration(randomizer);
        }
    }

    /**
     * Asserts polynomial integration.
     *
     * @param randomizer randomizer.
     * @throws IntegrationException if integration fails.
     * @throws WrongSizeException if a matrix cannot be built.
     */
    private static void assertPolynomialIntegration(final UniformRandomizer randomizer) throws IntegrationException,
            WrongSizeException {
        // set integration interval
        final var a = randomizer.nextDouble(MIN_VALUE, MAX_VALUE - MIN_INTERVAL);
        final var b = randomizer.nextDouble(a + MIN_INTERVAL, MAX_VALUE);

        final var polynomial = buildPolynomial(randomizer, a, b);
        final var integrationPolynomial = polynomial.integrationAndReturnNew();

        final var expected = integrationPolynomial.evaluate(b) - integrationPolynomial.evaluate(a);

        final var listener = new MatrixSingleDimensionFunctionEvaluatorListener() {

            @Override
            public void evaluate(final double point, final Matrix result) {
                result.setElementAtIndex(0, polynomial.evaluate(point));
            }

            @Override
            public int getRows() {
                return 1;
            }

            @Override
            public int getColumns() {
                return 1;
            }
        };

        final var integrator = new SimpsonMidPointQuadratureMatrixIntegrator(a, b, listener);

        final var integrationResult = new Matrix(1, 1);
        integrator.integrate(integrationResult);

        // check
        final var expectedResult = new Matrix(1, 1);
        expectedResult.setElementAtIndex(0, expected);
        assertTrue(expectedResult.equals(integrationResult, ABSOLUTE_ERROR_1));
    }

    /**
     * Asserts small lambda exponential integration.
     *
     * @param randomizer randomizer.
     * @throws IntegrationException if integration fails.
     * @throws WrongSizeException if a matrix cannot be built.
     */
    private static void assertSmallLambdaExponentialIntegration(final UniformRandomizer randomizer)
            throws IntegrationException, WrongSizeException {
        final var a = randomizer.nextDouble(MIN_VALUE, MAX_VALUE - MIN_INTERVAL);
        final var b = randomizer.nextDouble(a + MIN_INTERVAL, MAX_VALUE);
        final var lambda = randomizer.nextDouble(MIN_SMALL_LAMBDA, MIN_ABS_LAMBDA)
                * (randomizer.nextBoolean() ? 1.0 : -1.0);

        // expm1 avoids the cancellation of exp(lambda * b) - exp(lambda * a) when lambda is small
        final var expected = Math.exp(lambda * a) * Math.expm1(lambda * (b - a)) / lambda;

        assertExponentialIntegration(a, b, lambda, expected);
    }

    /**
     * Asserts exponential integration.
     *
     * @param a a.
     * @param b b.
     * @param lambda lambda.
     * @param expected expected.
     * @throws IntegrationException if integration fails.
     * @throws WrongSizeException if a matrix cannot be built.
     */
    private static void assertExponentialIntegration(final double a, final double b, final double lambda,
                                                     final double expected)
            throws IntegrationException, WrongSizeException {
        final var listener = new MatrixSingleDimensionFunctionEvaluatorListener() {

            @Override
            public void evaluate(final double point, final Matrix result) {
                result.setElementAtIndex(0, Math.exp(lambda * point));
            }

            @Override
            public int getRows() {
                return 1;
            }

            @Override
            public int getColumns() {
                return 1;
            }
        };

        final var integrator = new SimpsonMidPointQuadratureMatrixIntegrator(a, b, listener, EPS_EXPONENTIAL);

        final var integrationResult = new Matrix(1, 1);
        integrator.integrate(integrationResult);

        // check
        final var expectedResult = new Matrix(1, 1);
        expectedResult.setElementAtIndex(0, expected);
        // integrator convergence is relative, so scale tolerance with result magnitude
        final var tolerance = ABSOLUTE_ERROR_EXPONENTIAL * Math.max(1.0, Math.abs(expected));
        assertTrue(expectedResult.equals(integrationResult, tolerance));
    }

    /**
     * Builds a first degree polynomial whose root is at least {@link #MIN_ROOT_DISTANCE} away from the middle of
     * the integration interval [a, b], so that its integral over that interval is not close to zero.
     *
     * @param randomizer randomizer.
     * @param a          start of integration interval.
     * @param b          end of integration interval.
     * @return first degree polynomial.
     */
    private static Polynomial buildPolynomial(final UniformRandomizer randomizer, final double a, final double b) {
        final var middle = 0.5 * (a + b);
        final var distance = randomizer.nextDouble(MIN_ROOT_DISTANCE, MAX_VALUE);
        final var root = randomizer.nextBoolean() ? middle + distance : middle - distance;
        return new Polynomial(-root, 1.0);
    }
}
