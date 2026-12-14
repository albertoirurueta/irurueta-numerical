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
import static org.junit.jupiter.api.Assertions.assertInstanceOf;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.mockito.Mockito.CALLS_REAL_METHODS;
import static org.mockito.Mockito.mock;
import static org.mockito.Mockito.withSettings;

import com.irurueta.algebra.Matrix;
import com.irurueta.algebra.WrongSizeException;
import com.irurueta.statistics.UniformRandomizer;
import java.util.Random;

import org.junit.jupiter.api.Test;

/**
 * Unit tests for {@link SimpsonMatrixIntegrator}.
 */
class SimpsonMatrixIntegratorTest {

    /**
     * Seed of the random generators used by these tests, so that they are reproducible.
     */
    private static final long SEED = 3_720_253_117L;

    /**
     * Minimum value of randomly generated integration limits.
     */
    private static final double MIN_VALUE = -10.0;

    /**
     * Maximum value of randomly generated integration limits.
     */
    private static final double MAX_VALUE = 10.0;

    /**
     * Relative accuracy used by integrators.
     */
    private static final double EPS = 1e-6;

    /**
     * Very tight accuracy that cannot be reached within a small number of refinements.
     */
    private static final double TIGHT_EPS = 1e-14;

    /**
     * Lower limit of the integration interval used by the polynomial integration tests.
     */
    private static final double LOWER_LIMIT = 0.0;

    /**
     * Upper limit of the integration interval used by the polynomial integration tests.
     */
    private static final double UPPER_LIMIT = 1.0;

    /**
     * Expected integral of {@code f(x) = x^2} between {@link #LOWER_LIMIT} and {@link #UPPER_LIMIT}.
     */
    private static final double EXPECTED_SQUARE_INTEGRAL = 1.0 / 3.0;

    /**
     * Extrapolation ratio of trapezoidal quadratures.
     */
    private static final double RATIO = 4.0;

    /**
     * Maximum number of refinements that is too small to converge when using {@link #TIGHT_EPS}.
     */
    private static final int SMALL_JMAX = 6;

    /**
     * Tolerance used when comparing integration results.
     */
    private static final double ABSOLUTE_ERROR = 1e-6;

    /**
     * Expected default maximum number of iterations.
     */
    private static final int EXPECTED_DEFAULT_JMAX = 20;

    /**
     * Expected trapezoidal ratio.
     */
    private static final double EXPECTED_TRAPEZOIDAL_RATIO = 4.0;

    /**
     * Expected tripling maximum number of iterations.
     */
    private static final int EXPECTED_TRIPLING_JMAX = 14;

    /**
     * Expected tripling ratio.
     */
    private static final double EXPECTED_TRIPLING_RATIO = 9.0;

    /**
     * Checks that creating an integrator with accuracy and quadrature type returns the expected integrator.
     *
     * @throws WrongSizeException if a matrix cannot be built.
     */
    @Test
    void create_whenAccuracyAndQuadratureType_returnsExpectedIntegrator() throws WrongSizeException {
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

        var integrator = SimpsonMatrixIntegrator.create(a, b, listener, EPS, QuadratureType.TRAPEZOIDAL);
        assertInstanceOf(SimpsonTrapezoidalQuadratureMatrixIntegrator.class, integrator);
        assertEquals(IntegratorType.SIMPSON, integrator.getIntegratorType());
        assertEquals(QuadratureType.TRAPEZOIDAL, integrator.getQuadratureType());

        integrator = SimpsonMatrixIntegrator.create(a, b, listener, EPS, QuadratureType.MID_POINT);
        assertInstanceOf(SimpsonMidPointQuadratureMatrixIntegrator.class, integrator);
        assertEquals(IntegratorType.SIMPSON, integrator.getIntegratorType());
        assertEquals(QuadratureType.MID_POINT, integrator.getQuadratureType());

        integrator = SimpsonMatrixIntegrator.create(a, b, listener, EPS, QuadratureType.INFINITY_MID_POINT);
        assertInstanceOf(SimpsonInfinityMidPointQuadratureMatrixIntegrator.class, integrator);
        assertEquals(IntegratorType.SIMPSON, integrator.getIntegratorType());
        assertEquals(QuadratureType.INFINITY_MID_POINT, integrator.getQuadratureType());

        integrator = SimpsonMatrixIntegrator.create(a, b, listener, EPS, QuadratureType.LOWER_SQUARE_ROOT_MID_POINT);
        assertInstanceOf(SimpsonLowerSquareRootMidPointQuadratureMatrixIntegrator.class, integrator);
        assertEquals(IntegratorType.SIMPSON, integrator.getIntegratorType());
        assertEquals(QuadratureType.LOWER_SQUARE_ROOT_MID_POINT, integrator.getQuadratureType());

        integrator = SimpsonMatrixIntegrator.create(a, b, listener, EPS, QuadratureType.UPPER_SQUARE_ROOT_MID_POINT);
        assertInstanceOf(SimpsonUpperSquareRootMidPointQuadratureMatrixIntegrator.class, integrator);
        assertEquals(IntegratorType.SIMPSON, integrator.getIntegratorType());
        assertEquals(QuadratureType.UPPER_SQUARE_ROOT_MID_POINT, integrator.getQuadratureType());

        integrator = SimpsonMatrixIntegrator.create(a, b, listener, EPS, QuadratureType.DOUBLE_EXPONENTIAL_RULE);
        assertInstanceOf(SimpsonDoubleExponentialRuleQuadratureMatrixIntegrator.class, integrator);
        assertEquals(IntegratorType.SIMPSON, integrator.getIntegratorType());
        assertEquals(QuadratureType.DOUBLE_EXPONENTIAL_RULE, integrator.getQuadratureType());

        assertThrows(IllegalArgumentException.class, () -> SimpsonMatrixIntegrator.create(a, b, listener, EPS,
                QuadratureType.EXPONENTIAL_MID_POINT));
    }

    /**
     * Checks that creating an integrator with default accuracy and a quadrature type returns the expected integrator.
     *
     * @throws WrongSizeException if a matrix cannot be built.
     */
    @Test
    void create_whenDefaultAccuracyAndQuadratureType_returnsExpectedIntegrator() throws WrongSizeException {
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

        var integrator = SimpsonMatrixIntegrator.create(a, b, listener, QuadratureType.TRAPEZOIDAL);
        assertInstanceOf(SimpsonTrapezoidalQuadratureMatrixIntegrator.class, integrator);
        assertEquals(IntegratorType.SIMPSON, integrator.getIntegratorType());
        assertEquals(QuadratureType.TRAPEZOIDAL, integrator.getQuadratureType());

        integrator = SimpsonMatrixIntegrator.create(a, b, listener, QuadratureType.MID_POINT);
        assertInstanceOf(SimpsonMidPointQuadratureMatrixIntegrator.class, integrator);
        assertEquals(IntegratorType.SIMPSON, integrator.getIntegratorType());
        assertEquals(QuadratureType.MID_POINT, integrator.getQuadratureType());

        integrator = SimpsonMatrixIntegrator.create(a, b, listener, QuadratureType.INFINITY_MID_POINT);
        assertInstanceOf(SimpsonInfinityMidPointQuadratureMatrixIntegrator.class, integrator);
        assertEquals(IntegratorType.SIMPSON, integrator.getIntegratorType());
        assertEquals(QuadratureType.INFINITY_MID_POINT, integrator.getQuadratureType());

        integrator = SimpsonMatrixIntegrator.create(a, b, listener, QuadratureType.LOWER_SQUARE_ROOT_MID_POINT);
        assertInstanceOf(SimpsonLowerSquareRootMidPointQuadratureMatrixIntegrator.class, integrator);
        assertEquals(IntegratorType.SIMPSON, integrator.getIntegratorType());
        assertEquals(QuadratureType.LOWER_SQUARE_ROOT_MID_POINT, integrator.getQuadratureType());

        integrator = SimpsonMatrixIntegrator.create(a, b, listener, QuadratureType.UPPER_SQUARE_ROOT_MID_POINT);
        assertInstanceOf(SimpsonUpperSquareRootMidPointQuadratureMatrixIntegrator.class, integrator);
        assertEquals(IntegratorType.SIMPSON, integrator.getIntegratorType());
        assertEquals(QuadratureType.UPPER_SQUARE_ROOT_MID_POINT, integrator.getQuadratureType());

        integrator = SimpsonMatrixIntegrator.create(a, b, listener, QuadratureType.DOUBLE_EXPONENTIAL_RULE);
        assertInstanceOf(SimpsonDoubleExponentialRuleQuadratureMatrixIntegrator.class, integrator);
        assertEquals(IntegratorType.SIMPSON, integrator.getIntegratorType());
        assertEquals(QuadratureType.DOUBLE_EXPONENTIAL_RULE, integrator.getQuadratureType());

        assertThrows(IllegalArgumentException.class,
                () -> SimpsonMatrixIntegrator.create(a, b, listener, QuadratureType.EXPONENTIAL_MID_POINT));
    }

    /**
     * Checks that creating an integrator without quadrature type returns a trapezoidal integrator.
     *
     * @throws WrongSizeException if a matrix cannot be built.
     */
    @Test
    void create_whenNoQuadratureType_returnsExpectedIntegrator() throws WrongSizeException {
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

        var integrator = SimpsonMatrixIntegrator.create(a, b, listener, EPS);
        assertInstanceOf(SimpsonTrapezoidalQuadratureMatrixIntegrator.class, integrator);
        assertEquals(IntegratorType.SIMPSON, integrator.getIntegratorType());
        assertEquals(QuadratureType.TRAPEZOIDAL, integrator.getQuadratureType());

        integrator = SimpsonMatrixIntegrator.create(a, b, listener);
        assertInstanceOf(SimpsonTrapezoidalQuadratureMatrixIntegrator.class, integrator);
        assertEquals(IntegratorType.SIMPSON, integrator.getIntegratorType());
        assertEquals(QuadratureType.TRAPEZOIDAL, integrator.getQuadratureType());
    }

    /**
     * Checks the values of the public constants.
     */
    @Test
    void constants_whenRead_haveExpectedValues() {
        assertEquals(EXPECTED_TRAPEZOIDAL_RATIO, SimpsonMatrixIntegrator.TRAPEZOIDAL_RATIO, 0.0);
        assertEquals(EXPECTED_TRIPLING_RATIO, SimpsonMatrixIntegrator.TRIPLING_RATIO, 0.0);
        assertEquals(EXPECTED_DEFAULT_JMAX, SimpsonMatrixIntegrator.DEFAULT_JMAX);
        assertEquals(EXPECTED_TRIPLING_JMAX, SimpsonMatrixIntegrator.TRIPLING_JMAX);
    }

    /**
     * Checks that the default extrapolation ratio and refinements match the explicit trapezoidal values.
     *
     * @throws WrongSizeException   if a matrix cannot be built.
     * @throws IntegrationException if integration fails.
     */
    @Test
    void constructor_whenDefault_usesTrapezoidalBehavior() throws WrongSizeException, IntegrationException {
        final var defaultIntegrator = createIntegrator(EPS);
        final var explicitIntegrator = createIntegrator(EPS, SimpsonMatrixIntegrator.TRAPEZOIDAL_RATIO,
                SimpsonMatrixIntegrator.DEFAULT_JMAX);

        final var result = new Matrix(1, 1);
        defaultIntegrator.integrate(result);
        assertEquals(EXPECTED_SQUARE_INTEGRAL, result.getElementAt(0, 0), ABSOLUTE_ERROR);

        final var explicitResult = new Matrix(1, 1);
        explicitIntegrator.integrate(explicitResult);
        assertEquals(explicitResult.getElementAt(0, 0), result.getElementAt(0, 0), 0.0);
    }

    /**
     * Checks that integration fails when the maximum number of refinements is too small.
     *
     * @throws WrongSizeException if a matrix cannot be built.
     */
    @Test
    void integrate_whenJmaxTooSmall_throwsIntegrationException() throws WrongSizeException {
        final var integrator = createIntegrator(TIGHT_EPS, RATIO, SMALL_JMAX);

        final var result = new Matrix(1, 1);
        assertThrows(IntegrationException.class, () -> integrator.integrate(result));
    }

    /**
     * Creates a Simpson integrator of a trapezoidal quadrature of {@code f(x) = x^2}, using the default
     * extrapolation ratio and maximum number of refinements.
     *
     * @param eps required relative accuracy.
     * @return created integrator.
     * @throws WrongSizeException if a matrix cannot be built.
     */
    @SuppressWarnings("unchecked")
    private static SimpsonMatrixIntegrator<TrapezoidalMatrixQuadrature> createIntegrator(final double eps)
            throws WrongSizeException {
        return mock(SimpsonMatrixIntegrator.class, withSettings()
                .useConstructor(createQuadrature(), eps)
                .defaultAnswer(CALLS_REAL_METHODS));
    }

    /**
     * Creates a Simpson integrator of a trapezoidal quadrature of {@code f(x) = x^2}.
     *
     * @param eps   required relative accuracy.
     * @param ratio extrapolation ratio.
     * @param jmax  maximum number of refinements.
     * @return created integrator.
     * @throws WrongSizeException if a matrix cannot be built.
     */
    @SuppressWarnings("unchecked")
    private static SimpsonMatrixIntegrator<TrapezoidalMatrixQuadrature> createIntegrator(
            final double eps, final double ratio, final int jmax) throws WrongSizeException {
        return mock(SimpsonMatrixIntegrator.class, withSettings()
                .useConstructor(createQuadrature(), eps, ratio, jmax)
                .defaultAnswer(CALLS_REAL_METHODS));
    }

    /**
     * Creates a trapezoidal quadrature of {@code f(x) = x^2} between {@link #LOWER_LIMIT} and {@link #UPPER_LIMIT}.
     *
     * @return created quadrature.
     * @throws WrongSizeException if a matrix cannot be built.
     */
    private static TrapezoidalMatrixQuadrature createQuadrature() throws WrongSizeException {
        return new TrapezoidalMatrixQuadrature(LOWER_LIMIT, UPPER_LIMIT, createSquareListener());
    }

    /**
     * Creates a 1x1 matrix function evaluator of {@code f(x) = x^2}.
     *
     * @return created listener.
     */
    private static MatrixSingleDimensionFunctionEvaluatorListener createSquareListener() {
        return new MatrixSingleDimensionFunctionEvaluatorListener() {

            @Override
            public void evaluate(final double point, final Matrix result) {
                result.setElementAt(0, 0, point * point);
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
    }
}
