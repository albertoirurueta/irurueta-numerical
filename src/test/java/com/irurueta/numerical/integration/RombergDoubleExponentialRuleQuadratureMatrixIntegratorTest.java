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

import static org.junit.jupiter.api.Assertions.*;

import com.irurueta.algebra.AlgebraException;
import com.irurueta.algebra.Matrix;
import com.irurueta.algebra.WrongSizeException;
import com.irurueta.numerical.EvaluationException;
import com.irurueta.numerical.ExponentialMatrixEstimator;
import com.irurueta.numerical.polynomials.Polynomial;
import com.irurueta.statistics.Gamma;
import com.irurueta.statistics.NormalDist;
import com.irurueta.statistics.UniformRandomizer;
import java.util.Random;

import org.junit.jupiter.api.Test;

/**
 * Unit tests for {@link RombergDoubleExponentialRuleQuadratureMatrixIntegrator}.
 */
class RombergDoubleExponentialRuleQuadratureMatrixIntegratorTest {

    /**
     * Seed of the random generators used by these tests, so that they are reproducible.
     */
    private static final long SEED = 5_069_372_718L;

    /**
     * Min value used by the tests.
     */
    private static final double MIN_VALUE = -10.0;

    /**
     * Max value used by the tests.
     */
    private static final double MAX_VALUE = 10.0;

    /**
     * Min lambda used by the tests.
     */
    private static final double MIN_LAMBDA = -1.0;

    /**
     * Max lambda used by the tests.
     */
    private static final double MAX_LAMBDA = 1.0;

    /**
     * Absolute error 1 used by the tests.
     */
    private static final double ABSOLUTE_ERROR_1 = 1e-6;

    /**
     * Absolute error 2 used by the tests.
     */
    private static final double ABSOLUTE_ERROR_2 = 1e-4;

    /**
     * Absolute error 3 used by the tests.
     */
    private static final double ABSOLUTE_ERROR_3 = 1e-3;

    /**
     * Absolute error 4 used by the tests.
     */
    private static final double ABSOLUTE_ERROR_4 = 1e-2;

    /**
     * Absolute error 5 used by the tests.
     */
    private static final double ABSOLUTE_ERROR_5 = 1.0;

    /**
     * Absolute error gaussian used by the tests.
     */
    private static final double ABSOLUTE_ERROR_GAUSSIAN = 1e-5;

    /**
     * Absolute error exponential used by the tests.
     */
    private static final double ABSOLUTE_ERROR_EXPONENTIAL = 1e-3;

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
     * Hmax used by the tests.
     */
    private static final double HMAX = 3.7;

    /**
     * Eps used by the tests.
     */
    private static final double EPS = 3.0e-9;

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
     * Expected value of the improper integral.
     */
    private static final double EXPECTED_IMPROPER_INTEGRAL = 1.24663;

    /**
     * Checks that {@code constructor} makes new instance when created.
     *
     * @throws WrongSizeException if a matrix cannot be built.
     */
    @Test
    void constructor_whenCreated_makesNewInstance() throws WrongSizeException {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var a = randomizer.nextDouble(MIN_VALUE, MAX_VALUE);
        final var b = randomizer.nextDouble(a, MAX_VALUE);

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

        final var integrator1 = new RombergDoubleExponentialRuleQuadratureMatrixIntegrator(a, b, HMAX, listener, EPS);

        assertNotNull(integrator1);

        final var integrator2 = new RombergDoubleExponentialRuleQuadratureMatrixIntegrator(a, b, listener, EPS);

        assertNotNull(integrator2);

        final var integrator3 = new RombergDoubleExponentialRuleQuadratureMatrixIntegrator(a, b, HMAX, listener);

        assertNotNull(integrator3);

        final var integrator4 = new RombergDoubleExponentialRuleQuadratureMatrixIntegrator(a, b, listener);

        assertNotNull(integrator4);

        final var listener2 = new DoubleExponentialMatrixSingleDimensionFunctionEvaluatorListener() {
            @Override
            public void evaluate(final double x, final double delta, final Matrix result) {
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

        final var integrator5 = new RombergDoubleExponentialRuleQuadratureMatrixIntegrator(a, b, HMAX, listener2, EPS);

        assertNotNull(integrator5);

        final var integrator6 = new RombergDoubleExponentialRuleQuadratureMatrixIntegrator(a, b, listener2, EPS);

        assertNotNull(integrator6);

        final var integrator7 = new RombergDoubleExponentialRuleQuadratureMatrixIntegrator(a, b, HMAX, listener2);

        assertNotNull(integrator7);

        final var integrator8 = new RombergDoubleExponentialRuleQuadratureMatrixIntegrator(a, b, listener2);

        assertNotNull(integrator8);
    }

    /**
     * Checks that {@code integrate} returns expected result when first degree polynomial.
     *
     * @throws IntegrationException if integration fails.
     * @throws WrongSizeException if a matrix cannot be built.
     */
    @Test
    void integrate_whenFirstDegreePolynomial_returnsExpectedResult() throws IntegrationException, WrongSizeException {
        assertPolynomialIntegration(1, ABSOLUTE_ERROR_1);
    }

    /**
     * Checks that {@code integrate} returns expected result when second degree polynomial.
     *
     * @throws IntegrationException if integration fails.
     * @throws WrongSizeException if a matrix cannot be built.
     */
    @Test
    void integrate_whenSecondDegreePolynomial_returnsExpectedResult() throws IntegrationException, WrongSizeException {
        assertPolynomialIntegration(2, ABSOLUTE_ERROR_2);
    }

    /**
     * Checks that {@code integrate} returns expected result when third degree polynomial.
     *
     * @throws IntegrationException if integration fails.
     * @throws WrongSizeException if a matrix cannot be built.
     */
    @Test
    void integrate_whenThirdDegreePolynomial_returnsExpectedResult() throws IntegrationException, WrongSizeException {
        assertPolynomialIntegration(DEGREE_3, ABSOLUTE_ERROR_3);
    }

    /**
     * Checks that {@code integrate} returns expected result when fourth degree polynomial.
     *
     * @throws IntegrationException if integration fails.
     * @throws WrongSizeException if a matrix cannot be built.
     */
    @Test
    void integrate_whenFourthDegreePolynomial_returnsExpectedResult() throws IntegrationException, WrongSizeException {
        assertPolynomialIntegration(DEGREE_4, ABSOLUTE_ERROR_4);
    }

    /**
     * Checks that {@code integrate} returns expected result when fifth degree polynomial.
     *
     * @throws IntegrationException if integration fails.
     * @throws WrongSizeException if a matrix cannot be built.
     */
    @Test
    void integrate_whenFifthDegreePolynomial_returnsExpectedResult() throws IntegrationException, WrongSizeException {
        assertPolynomialIntegration(DEGREE_5, ABSOLUTE_ERROR_5);
    }

    /**
     * Checks that {@code integrate} returns expected result when sixth degree polynomial.
     *
     * @throws IntegrationException if integration fails.
     * @throws WrongSizeException if a matrix cannot be built.
     */
    @Test
    void integrate_whenSixthDegreePolynomial_returnsExpectedResult() throws IntegrationException, WrongSizeException {
        assertPolynomialIntegration(DEGREE_6, ABSOLUTE_ERROR_5);
    }

    /**
     * Checks that {@code integrate} returns expected result when gaussian.
     *
     * @throws IntegrationException if integration fails.
     * @throws WrongSizeException if a matrix cannot be built.
     */
    @Test
    void integrate_whenGaussian_returnsExpectedResult() throws IntegrationException, WrongSizeException {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var a = randomizer.nextDouble(MIN_VALUE, MAX_VALUE);
        final var b = randomizer.nextDouble(a, MAX_VALUE);
        final var mu = randomizer.nextDouble(MIN_VALUE, MAX_VALUE);
        final var sigma = ABSOLUTE_ERROR_GAUSSIAN + Math.abs(randomizer.nextDouble(MIN_VALUE, MAX_VALUE));

        final var listener = new MatrixSingleDimensionFunctionEvaluatorListener() {

            @Override
            public void evaluate(final double point, final Matrix result) {
                result.setElementAtIndex(0, NormalDist.p(point, mu, sigma));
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

        final var integrator = new RombergDoubleExponentialRuleQuadratureMatrixIntegrator(a, b, listener);

        final var expected = NormalDist.cdf(b, mu, sigma) - NormalDist.cdf(a, mu, sigma);

        final var integrationResult = new Matrix(1, 1);
        integrator.integrate(integrationResult);

        // check
        final var expectedResult = new Matrix(1, 1);
        expectedResult.setElementAtIndex(0, expected);
        assertTrue(expectedResult.equals(integrationResult, ABSOLUTE_ERROR_GAUSSIAN));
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
        final var a = randomizer.nextDouble(MIN_VALUE, MAX_VALUE);
        final var b = randomizer.nextDouble(a, MAX_VALUE);
        final var lambda = randomizer.nextDouble(MIN_LAMBDA, MAX_LAMBDA);

        final var listener = new MatrixSingleDimensionFunctionEvaluatorListener() {

            @Override
            public void evaluate(final double t, final Matrix result) {
                result.setElementAtIndex(0, Math.exp(lambda * t));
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

        final var integrator = new RombergDoubleExponentialRuleQuadratureMatrixIntegrator(a, b, listener);

        final var expected = 1.0 / lambda * (Math.exp(lambda * b) - Math.exp(lambda * a));

        final var integrationResult = new Matrix(1, 1);
        integrator.integrate(integrationResult);

        // check
        final var expectedResult = new Matrix(1, 1);
        expectedResult.setElementAtIndex(0, expected);
        assertTrue(expectedResult.equals(integrationResult, ABSOLUTE_ERROR_EXPONENTIAL));
    }

    /**
     * Checks that {@code integrate} returns expected result when rotation matrix closed form.
     *
     * @throws WrongSizeException if a matrix cannot be built.
     * @throws IntegrationException if integration fails.
     */
    @Test
    void integrate_whenRotationMatrixClosedForm_returnsExpectedResult() throws WrongSizeException,
            IntegrationException {
        // for single dimension functions, integral of f(t) = e^(a*t) is f(t) = 1/a*e^(a*t)
        // Consequently, for matrix function f(t) = e^(A*t) where A is a matrix, should be:
        // f(t) = A^-1 * e^(A*t)
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var a = randomizer.nextDouble(MIN_VALUE, MAX_VALUE);
        final var b = randomizer.nextDouble(a, MAX_VALUE);

        // for matrix A = [0    1]
        //                [-1   0]

        // f(t) = e^(A*t) = [cos(t)     sin(t)]
        //                  [-sin(t)    cos(t)]

        // matrix A is antisymmetric and orthonormal, consequently, its inverse is its transpose:
        // A^-1 = A^T = [0  -1]
        //              [1   0]

        // A * A^T = [0   1][0  -1] = [0*0 + 1*1    -1*0 + 1*0 ] = [1  0]
        //           [-1  0][1   0]   [-1*0 + 0*1   -1*-1 + 0*0]   [0  1]

        // Consequently, the integral of f(t) is:
        // F(t) = A^-1*e^(A*t) = [0  -1][cos(t)     sin(t)] = [sin(t)  -cos(t)]
        //                       [1   0][-sin(t)    cos(t)]   [cos(t)   sin(t)]

        // Finally, integral of f(t) between a and b will be:
        // F(b) - F(a) = [sin(b) - sin(a)       -cos(b) + cos(a)]
        //               [cos(b) - cos(a)        sin(b) - sin(a)]

        final var listener = new MatrixSingleDimensionFunctionEvaluatorListener() {

            @Override
            public void evaluate(final double t, final Matrix result) {
                // f(t) = e^(A*t) = [cost(t)  sin(t)]
                //                  [-sin(t)  cos(t)]
                final var c = Math.cos(t);
                final var s = Math.sin(t);
                result.setElementAtIndex(0, c);
                result.setElementAtIndex(1, -s);
                result.setElementAtIndex(2, s);
                result.setElementAtIndex(3, c);
            }

            @Override
            public int getRows() {
                return 2;
            }

            @Override
            public int getColumns() {
                return 2;
            }
        };

        // F(b) - F(a) = [sin(b) - sin(a)       -cos(b) + cos(a)]
        //               [cos(b) - cos(a)        sin(b) - sin(a)]
        final var expectedResult = new Matrix(2, 2);
        final var sinDiff = Math.sin(b) - Math.sin(a);
        final var cosDiff = Math.cos(b) - Math.cos(a);
        expectedResult.setElementAtIndex(0, sinDiff);
        expectedResult.setElementAtIndex(1, cosDiff);
        expectedResult.setElementAtIndex(2, -cosDiff);
        expectedResult.setElementAtIndex(3, sinDiff);

        final var integrator = new RombergDoubleExponentialRuleQuadratureMatrixIntegrator(a, b, listener);

        final var integrationResult = new Matrix(2, 2);
        integrator.integrate(integrationResult);

        // check
        assertTrue(expectedResult.equals(integrationResult, ABSOLUTE_ERROR_EXPONENTIAL));
    }

    /**
     * Checks that {@code integrate} returns expected result when rotation matrix exponential estimator.
     *
     * @throws WrongSizeException if a matrix cannot be built.
     * @throws IntegrationException if integration fails.
     */
    @Test
    void integrate_whenRotationMatrixExponentialEstimator_returnsExpectedResult() throws WrongSizeException,
            IntegrationException {
        // for single dimension functions, integral of f(t) = e^(a*t) is f(t) = 1/a*e^(a*t)
        // Consequently, for matrix function f(t) = e^(A*t) where A is a matrix, should be:
        // f(t) = A^-1 * e^(A*t)
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var a = randomizer.nextDouble(MIN_VALUE, MAX_VALUE);
        final var b = randomizer.nextDouble(a, MAX_VALUE);

        // for matrix A = [0    1]
        //                [-1   0]

        // f(t) = e^(A*t) = [cos(t)     sin(t)]
        //                  [-sin(t)    cos(t)]

        // matrix A is antisymmetric and orthonormal, consequently, its inverse is its transpose:
        // A^-1 = A^T = [0  -1]
        //              [1   0]

        // A * A^T = [0   1][0  -1] = [0*0 + 1*1    -1*0 + 1*0 ] = [1  0]
        //           [-1  0][1   0]   [-1*0 + 0*1   -1*-1 + 0*0]   [0  1]

        // Consequently, the integral of f(t) is:
        // F(t) = A^-1*e^(A*t) = [0  -1][cos(t)     sin(t)] = [sin(t)  -cos(t)]
        //                       [1   0][-sin(t)    cos(t)]   [cos(t)   sin(t)]

        // Finally, integral of f(t) between a and b will be:
        // F(b) - F(a) = [sin(b) - sin(a)       -cos(b) + cos(a)]
        //               [cos(b) - cos(a)        sin(b) - sin(a)]

        final var matrixA = new Matrix(2, 2);
        matrixA.setElementAtIndex(0, 0.0);
        matrixA.setElementAtIndex(1, -1.0);
        matrixA.setElementAtIndex(2, 1.0);
        matrixA.setElementAtIndex(3, 0.0);

        final var tmp = new Matrix(2, 2);

        final var exponentialMatrixEstimator = new ExponentialMatrixEstimator();

        final var listener = new MatrixSingleDimensionFunctionEvaluatorListener() {

            @Override
            public void evaluate(final double t, final Matrix result) throws EvaluationException {
                try {
                    // f(t) = e^(A*t) = [cost(t)  sin(t)]
                    //                  [-sin(t)  cos(t)]
                    tmp.copyFrom(matrixA);
                    tmp.multiplyByScalar(t);
                    exponentialMatrixEstimator.exponential(tmp, result);
                } catch (final AlgebraException ex) {
                    throw new EvaluationException(ex);
                }
            }

            @Override
            public int getRows() {
                return 2;
            }

            @Override
            public int getColumns() {
                return 2;
            }
        };

        // F(b) - F(a) = [sin(b) - sin(a)       -cos(b) + cos(a)]
        //               [cos(b) - cos(a)        sin(b) - sin(a)]
        final var expectedResult = new Matrix(2, 2);
        final var sinDiff = Math.sin(b) - Math.sin(a);
        final var cosDiff = Math.cos(b) - Math.cos(a);
        expectedResult.setElementAtIndex(0, sinDiff);
        expectedResult.setElementAtIndex(1, cosDiff);
        expectedResult.setElementAtIndex(2, -cosDiff);
        expectedResult.setElementAtIndex(3, sinDiff);

        final var integrator = new RombergDoubleExponentialRuleQuadratureMatrixIntegrator(a, b, listener);

        final var integrationResult = new Matrix(2, 2);
        integrator.integrate(integrationResult);

        // check
        assertTrue(expectedResult.equals(integrationResult, ABSOLUTE_ERROR_EXPONENTIAL));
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
                result.setElementAtIndex(0, Math.log(point) * Math.log(1.0 - point));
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

        final var integrator = new RombergDoubleExponentialRuleQuadratureMatrixIntegrator(0.0, 1.0, listener);

        final var expected = 2.0 - Math.PI * Math.PI / 6.0;

        final var integrationResult = new Matrix(1, 1);
        integrator.integrate(integrationResult);

        // check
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

        final var integrator = new RombergDoubleExponentialRuleQuadratureMatrixIntegrator(0.0, ALMOST_INFINITY,
                listener);

        final var integrationResult = new Matrix(2, 2);
        integrator.integrate(integrationResult);

        // check
        final var expected = 0.5 * Math.exp(Gamma.gammln(5.0 / 14.0));
        assertEquals(EXPECTED_IMPROPER_INTEGRAL, expected, ABSOLUTE_ERROR_IMPROPER_3);

        final var expectedResult = new Matrix(1, 1);
        expectedResult.setElementAtIndex(0, expected);
        assertFalse(expectedResult.equals(integrationResult, ABSOLUTE_ERROR_EXPONENTIAL));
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

        final var integrator = new RombergDoubleExponentialRuleQuadratureMatrixIntegrator(0.0, 1.0, listener);
        assertEquals(IntegratorType.ROMBERG, integrator.getIntegratorType());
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

        final var integrator = new RombergDoubleExponentialRuleQuadratureMatrixIntegrator(0.0, 1.0, listener);
        assertEquals(QuadratureType.DOUBLE_EXPONENTIAL_RULE, integrator.getQuadratureType());
    }

    /**
     * Asserts polynomial integration.
     *
     * @param degree degree.
     * @param error error.
     * @throws IntegrationException if integration fails.
     * @throws WrongSizeException if a matrix cannot be built.
     */
    private static void assertPolynomialIntegration(final int degree, final double error) throws IntegrationException,
            WrongSizeException {
        final var polynomial = buildPolynomial(degree);
        final var integrationPolynomial = polynomial.integrationAndReturnNew();

        // set integration interval
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var a = randomizer.nextDouble(MIN_VALUE, MAX_VALUE);
        final var b = randomizer.nextDouble(a, MAX_VALUE);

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

        final var integrator = new RombergDoubleExponentialRuleQuadratureMatrixIntegrator(a, b, listener);

        final var integrationResult = new Matrix(1, 1);
        integrator.integrate(integrationResult);

        // check
        final var expectedResult = new Matrix(1, 1);
        expectedResult.setElementAtIndex(0, expected);
        assertTrue(expectedResult.equals(integrationResult, error));
    }

    /**
     * Builds polynomial.
     *
     * @param degree degree.
     * @return build polynomial result.
     */
    private static Polynomial buildPolynomial(final int degree) {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var result = new Polynomial(1.0);
        for (var i = 0; i < degree; i++) {
            final var root = randomizer.nextDouble(MIN_VALUE, MAX_VALUE);
            final var poly = new Polynomial(-root, 1.0);
            result.multiply(poly);
        }

        return result;
    }

}
