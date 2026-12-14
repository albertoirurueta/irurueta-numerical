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

import com.irurueta.numerical.SingleDimensionFunctionEvaluatorListener;
import com.irurueta.statistics.UniformRandomizer;
import java.util.Random;

import org.junit.jupiter.api.Test;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertInstanceOf;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.mockito.Mockito.CALLS_REAL_METHODS;
import static org.mockito.Mockito.mock;
import static org.mockito.Mockito.withSettings;

/**
 * Unit tests for {@link SimpsonIntegrator}.
 */
class SimpsonIntegratorTest {

    /**
     * Seed of the random generators used by these tests, so that they are reproducible.
     */
    private static final long SEED = 2_794_167_276L;

    /**
     * Min value.
     */
    private static final double MIN_VALUE = -10.0;

    /**
     * Max value.
     */
    private static final double MAX_VALUE = 10.0;

    /**
     * Eps.
     */
    private static final double EPS = 1e-6;

    /**
     * Very small accuracy that cannot be reached with a small number of refinements.
     */
    private static final double SMALL_EPS = 1e-14;

    /**
     * Maximum number of refinements that is too small to reach the requested accuracy.
     */
    private static final int SMALL_JMAX = 6;

    /**
     * Exact value of the integral of x^2 over [0, 1].
     */
    private static final double INTEGRAL_OF_SQUARE = 1.0 / 3.0;

    /**
     * Expected value of {@link SimpsonIntegrator#TRAPEZOIDAL_RATIO}.
     */
    private static final double EXPECTED_TRAPEZOIDAL_RATIO = 4.0;

    /**
     * Expected value of {@link SimpsonIntegrator#TRIPLING_RATIO}.
     */
    private static final double EXPECTED_TRIPLING_RATIO = 9.0;

    /**
     * Expected value of {@link SimpsonIntegrator#DEFAULT_JMAX}.
     */
    private static final int EXPECTED_DEFAULT_JMAX = 20;

    /**
     * Expected value of {@link SimpsonIntegrator#TRIPLING_JMAX}.
     */
    private static final int EXPECTED_TRIPLING_JMAX = 14;

    /**
     * Checks that create returns expected integrator when accuracy and quadrature type.
     */
    @Test
    void create_whenAccuracyAndQuadratureType_returnsExpectedIntegrator() {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var a = randomizer.nextDouble(MIN_VALUE, MAX_VALUE);
        final var b = randomizer.nextDouble(a, MAX_VALUE);

        final SingleDimensionFunctionEvaluatorListener listener = point -> 0.0;

        var integrator = SimpsonIntegrator.create(a, b, listener, EPS, QuadratureType.TRAPEZOIDAL);
        assertInstanceOf(SimpsonTrapezoidalQuadratureIntegrator.class, integrator);
        assertEquals(IntegratorType.SIMPSON, integrator.getIntegratorType());
        assertEquals(QuadratureType.TRAPEZOIDAL, integrator.getQuadratureType());

        integrator = SimpsonIntegrator.create(a, b, listener, EPS, QuadratureType.MID_POINT);
        assertInstanceOf(SimpsonMidPointQuadratureIntegrator.class, integrator);
        assertEquals(IntegratorType.SIMPSON, integrator.getIntegratorType());
        assertEquals(QuadratureType.MID_POINT, integrator.getQuadratureType());

        integrator = SimpsonIntegrator.create(a, b, listener, EPS, QuadratureType.INFINITY_MID_POINT);
        assertInstanceOf(SimpsonInfinityMidPointQuadratureIntegrator.class, integrator);
        assertEquals(IntegratorType.SIMPSON, integrator.getIntegratorType());
        assertEquals(QuadratureType.INFINITY_MID_POINT, integrator.getQuadratureType());

        integrator = SimpsonIntegrator.create(a, b, listener, EPS, QuadratureType.LOWER_SQUARE_ROOT_MID_POINT);
        assertInstanceOf(SimpsonLowerSquareRootMidPointQuadratureIntegrator.class, integrator);
        assertEquals(IntegratorType.SIMPSON, integrator.getIntegratorType());
        assertEquals(QuadratureType.LOWER_SQUARE_ROOT_MID_POINT, integrator.getQuadratureType());

        integrator = SimpsonIntegrator.create(a, b, listener, EPS, QuadratureType.UPPER_SQUARE_ROOT_MID_POINT);
        assertInstanceOf(SimpsonUpperSquareRootMidPointQuadratureIntegrator.class, integrator);
        assertEquals(IntegratorType.SIMPSON, integrator.getIntegratorType());
        assertEquals(QuadratureType.UPPER_SQUARE_ROOT_MID_POINT, integrator.getQuadratureType());

        integrator = SimpsonIntegrator.create(a, b, listener, EPS, QuadratureType.DOUBLE_EXPONENTIAL_RULE);
        assertInstanceOf(SimpsonDoubleExponentialRuleQuadratureIntegrator.class, integrator);
        assertEquals(IntegratorType.SIMPSON, integrator.getIntegratorType());
        assertEquals(QuadratureType.DOUBLE_EXPONENTIAL_RULE, integrator.getQuadratureType());

        assertThrows(IllegalArgumentException.class,
                () -> SimpsonIntegrator.create(a, b, listener, EPS, QuadratureType.EXPONENTIAL_MID_POINT));
    }

    /**
     * Checks that create returns expected integrator when default accuracy and quadrature type.
     */
    @Test
    void create_whenDefaultAccuracyAndQuadratureType_returnsExpectedIntegrator() {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var a = randomizer.nextDouble(MIN_VALUE, MAX_VALUE);
        final var b = randomizer.nextDouble(a, MAX_VALUE);

        final SingleDimensionFunctionEvaluatorListener listener = point -> 0.0;

        var integrator = SimpsonIntegrator.create(a, b, listener, QuadratureType.TRAPEZOIDAL);
        assertInstanceOf(SimpsonTrapezoidalQuadratureIntegrator.class, integrator);
        assertEquals(IntegratorType.SIMPSON, integrator.getIntegratorType());
        assertEquals(QuadratureType.TRAPEZOIDAL, integrator.getQuadratureType());

        integrator = SimpsonIntegrator.create(a, b, listener, QuadratureType.MID_POINT);
        assertInstanceOf(SimpsonMidPointQuadratureIntegrator.class, integrator);
        assertEquals(IntegratorType.SIMPSON, integrator.getIntegratorType());
        assertEquals(QuadratureType.MID_POINT, integrator.getQuadratureType());

        integrator = SimpsonIntegrator.create(a, b, listener, QuadratureType.INFINITY_MID_POINT);
        assertInstanceOf(SimpsonInfinityMidPointQuadratureIntegrator.class, integrator);
        assertEquals(IntegratorType.SIMPSON, integrator.getIntegratorType());
        assertEquals(QuadratureType.INFINITY_MID_POINT, integrator.getQuadratureType());

        integrator = SimpsonIntegrator.create(a, b, listener, QuadratureType.LOWER_SQUARE_ROOT_MID_POINT);
        assertInstanceOf(SimpsonLowerSquareRootMidPointQuadratureIntegrator.class, integrator);
        assertEquals(IntegratorType.SIMPSON, integrator.getIntegratorType());
        assertEquals(QuadratureType.LOWER_SQUARE_ROOT_MID_POINT, integrator.getQuadratureType());

        integrator = SimpsonIntegrator.create(a, b, listener, QuadratureType.UPPER_SQUARE_ROOT_MID_POINT);
        assertInstanceOf(SimpsonUpperSquareRootMidPointQuadratureIntegrator.class, integrator);
        assertEquals(IntegratorType.SIMPSON, integrator.getIntegratorType());
        assertEquals(QuadratureType.UPPER_SQUARE_ROOT_MID_POINT, integrator.getQuadratureType());

        integrator = SimpsonIntegrator.create(a, b, listener, QuadratureType.DOUBLE_EXPONENTIAL_RULE);
        assertInstanceOf(SimpsonDoubleExponentialRuleQuadratureIntegrator.class, integrator);
        assertEquals(IntegratorType.SIMPSON, integrator.getIntegratorType());
        assertEquals(QuadratureType.DOUBLE_EXPONENTIAL_RULE, integrator.getQuadratureType());

        assertThrows(IllegalArgumentException.class,
                () -> SimpsonIntegrator.create(a, b, listener, QuadratureType.EXPONENTIAL_MID_POINT));
    }

    /**
     * Checks that create returns expected integrator when no quadrature type.
     */
    @Test
    void create_whenNoQuadratureType_returnsExpectedIntegrator() {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var a = randomizer.nextDouble(MIN_VALUE, MAX_VALUE);
        final var b = randomizer.nextDouble(a, MAX_VALUE);

        final SingleDimensionFunctionEvaluatorListener listener = point -> 0.0;

        var integrator = SimpsonIntegrator.create(a, b, listener, EPS);
        assertInstanceOf(SimpsonTrapezoidalQuadratureIntegrator.class, integrator);
        assertEquals(IntegratorType.SIMPSON, integrator.getIntegratorType());
        assertEquals(QuadratureType.TRAPEZOIDAL, integrator.getQuadratureType());

        integrator = SimpsonIntegrator.create(a, b, listener);
        assertInstanceOf(SimpsonTrapezoidalQuadratureIntegrator.class, integrator);
        assertEquals(IntegratorType.SIMPSON, integrator.getIntegratorType());
        assertEquals(QuadratureType.TRAPEZOIDAL, integrator.getQuadratureType());
    }

    /**
     * Checks that the trapezoidal ratio constant has the expected value.
     */
    @Test
    void constants_whenTrapezoidalRatio_isFour() {
        assertEquals(EXPECTED_TRAPEZOIDAL_RATIO, SimpsonIntegrator.TRAPEZOIDAL_RATIO, 0.0);
    }

    /**
     * Checks that the tripling ratio constant has the expected value.
     */
    @Test
    void constants_whenTriplingRatio_isNine() {
        assertEquals(EXPECTED_TRIPLING_RATIO, SimpsonIntegrator.TRIPLING_RATIO, 0.0);
    }

    /**
     * Checks that the default maximum number of refinements constant has the expected value.
     */
    @Test
    void constants_whenDefaultJmax_isTwenty() {
        assertEquals(EXPECTED_DEFAULT_JMAX, SimpsonIntegrator.DEFAULT_JMAX);
    }

    /**
     * Checks that the tripling maximum number of refinements constant has the expected value.
     */
    @Test
    void constants_whenTriplingJmax_isFourteen() {
        assertEquals(EXPECTED_TRIPLING_JMAX, SimpsonIntegrator.TRIPLING_JMAX);
    }

    /**
     * Checks that default constructor behaves as the one using trapezoidal parameters.
     *
     * @throws IntegrationException if integration fails.
     */
    @Test
    void constructor_whenDefault_usesTrapezoidalBehavior() throws IntegrationException {
        final SingleDimensionFunctionEvaluatorListener listener = point -> point * point;

        final var defaultIntegrator = createIntegrator(new TrapezoidalQuadrature(0.0, 1.0, listener), EPS);
        final var explicitIntegrator = createIntegrator(new TrapezoidalQuadrature(0.0, 1.0, listener), EPS,
                SimpsonIntegrator.TRAPEZOIDAL_RATIO, SimpsonIntegrator.DEFAULT_JMAX);

        final var result = defaultIntegrator.integrate();
        assertEquals(INTEGRAL_OF_SQUARE, result, EPS);
        assertEquals(explicitIntegrator.integrate(), result, 0.0);
    }

    /**
     * Checks that integrate fails when the maximum number of refinements is too small.
     */
    @Test
    void integrate_whenJmaxTooSmall_throwsIntegrationException() {
        final SingleDimensionFunctionEvaluatorListener listener = point -> point * point;
        final var integrator = createIntegrator(new TrapezoidalQuadrature(0.0, 1.0, listener), SMALL_EPS,
                SimpsonIntegrator.TRAPEZOIDAL_RATIO, SMALL_JMAX);

        assertThrows(IntegrationException.class, integrator::integrate);
    }

    /**
     * Creates a Simpson integrator by mocking the abstract class and calling its real methods.
     *
     * @param quadrature quadrature to be used.
     * @param eps        accuracy.
     * @return integrator.
     */
    @SuppressWarnings("unchecked")
    private static SimpsonIntegrator<TrapezoidalQuadrature> createIntegrator(final TrapezoidalQuadrature quadrature,
                                                                              final double eps) {
        return (SimpsonIntegrator<TrapezoidalQuadrature>) mock(SimpsonIntegrator.class,
                withSettings().useConstructor(quadrature, eps).defaultAnswer(CALLS_REAL_METHODS));
    }

    /**
     * Creates a Simpson integrator by mocking the abstract class and calling its real methods.
     *
     * @param quadrature quadrature to be used.
     * @param eps        accuracy.
     * @param ratio      ratio between successive refinements.
     * @param jmax       maximum number of refinements.
     * @return integrator.
     */
    @SuppressWarnings("unchecked")
    private static SimpsonIntegrator<TrapezoidalQuadrature> createIntegrator(final TrapezoidalQuadrature quadrature,
                                                                              final double eps, final double ratio,
                                                                              final int jmax) {
        return (SimpsonIntegrator<TrapezoidalQuadrature>) mock(SimpsonIntegrator.class,
                withSettings().useConstructor(quadrature, eps, ratio, jmax).defaultAnswer(CALLS_REAL_METHODS));
    }
}
