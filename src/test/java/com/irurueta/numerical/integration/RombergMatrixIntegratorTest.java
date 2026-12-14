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

import com.irurueta.algebra.Matrix;
import com.irurueta.algebra.WrongSizeException;
import com.irurueta.statistics.UniformRandomizer;
import java.util.Random;

import org.junit.jupiter.api.Test;

import static org.junit.jupiter.api.Assertions.*;

/**
 * Unit tests for {@link RombergMatrixIntegrator}.
 */
class RombergMatrixIntegratorTest {

    /**
     * Seed of the random generators used by these tests, so that they are reproducible.
     */
    private static final long SEED = 1_176_346_578L;

    /**
     * Min value used by the tests.
     */
    private static final double MIN_VALUE = -10.0;

    /**
     * Max value used by the tests.
     */
    private static final double MAX_VALUE = 10.0;

    /**
     * Eps used by the tests.
     */
    private static final double EPS = 1e-6;

    /**
     * Checks that {@code create} returns expected integrator when accuracy and quadrature type.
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

        var integrator = RombergMatrixIntegrator.create(a, b, listener, EPS, QuadratureType.TRAPEZOIDAL);
        assertInstanceOf(RombergTrapezoidalQuadratureMatrixIntegrator.class, integrator);
        assertEquals(IntegratorType.ROMBERG, integrator.getIntegratorType());
        assertEquals(QuadratureType.TRAPEZOIDAL, integrator.getQuadratureType());

        integrator = RombergMatrixIntegrator.create(a, b, listener, EPS, QuadratureType.MID_POINT);
        assertInstanceOf(RombergMidPointQuadratureMatrixIntegrator.class, integrator);
        assertEquals(IntegratorType.ROMBERG, integrator.getIntegratorType());
        assertEquals(QuadratureType.MID_POINT, integrator.getQuadratureType());

        integrator = RombergMatrixIntegrator.create(a, b, listener, EPS, QuadratureType.INFINITY_MID_POINT);
        assertInstanceOf(RombergInfinityMidPointQuadratureMatrixIntegrator.class, integrator);
        assertEquals(IntegratorType.ROMBERG, integrator.getIntegratorType());
        assertEquals(QuadratureType.INFINITY_MID_POINT, integrator.getQuadratureType());

        integrator = RombergMatrixIntegrator.create(a, b, listener, EPS, QuadratureType.LOWER_SQUARE_ROOT_MID_POINT);
        assertInstanceOf(RombergLowerSquareRootMidPointQuadratureMatrixIntegrator.class, integrator);
        assertEquals(IntegratorType.ROMBERG, integrator.getIntegratorType());
        assertEquals(QuadratureType.LOWER_SQUARE_ROOT_MID_POINT, integrator.getQuadratureType());

        integrator = RombergMatrixIntegrator.create(a, b, listener, EPS, QuadratureType.UPPER_SQUARE_ROOT_MID_POINT);
        assertInstanceOf(RombergUpperSquareRootMidPointQuadratureMatrixIntegrator.class, integrator);
        assertEquals(IntegratorType.ROMBERG, integrator.getIntegratorType());
        assertEquals(QuadratureType.UPPER_SQUARE_ROOT_MID_POINT, integrator.getQuadratureType());

        integrator = RombergMatrixIntegrator.create(a, b, listener, EPS, QuadratureType.DOUBLE_EXPONENTIAL_RULE);
        assertInstanceOf(RombergDoubleExponentialRuleQuadratureMatrixIntegrator.class, integrator);
        assertEquals(IntegratorType.ROMBERG, integrator.getIntegratorType());
        assertEquals(QuadratureType.DOUBLE_EXPONENTIAL_RULE, integrator.getQuadratureType());

        integrator = RombergMatrixIntegrator.create(a, b, listener, EPS, QuadratureType.EXPONENTIAL_MID_POINT);
        assertInstanceOf(RombergExponentialMidPointQuadratureMatrixIntegrator.class, integrator);
        assertEquals(IntegratorType.ROMBERG, integrator.getIntegratorType());
        assertEquals(QuadratureType.EXPONENTIAL_MID_POINT, integrator.getQuadratureType());
    }

    /**
     * Checks that {@code create} returns expected integrator when default accuracy and quadrature type.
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

        var integrator = RombergMatrixIntegrator.create(a, b, listener, QuadratureType.TRAPEZOIDAL);
        assertInstanceOf(RombergTrapezoidalQuadratureMatrixIntegrator.class, integrator);
        assertEquals(IntegratorType.ROMBERG, integrator.getIntegratorType());
        assertEquals(QuadratureType.TRAPEZOIDAL, integrator.getQuadratureType());

        integrator = RombergMatrixIntegrator.create(a, b, listener, QuadratureType.MID_POINT);
        assertInstanceOf(RombergMidPointQuadratureMatrixIntegrator.class, integrator);
        assertEquals(IntegratorType.ROMBERG, integrator.getIntegratorType());
        assertEquals(QuadratureType.MID_POINT, integrator.getQuadratureType());

        integrator = RombergMatrixIntegrator.create(a, b, listener, QuadratureType.INFINITY_MID_POINT);
        assertInstanceOf(RombergInfinityMidPointQuadratureMatrixIntegrator.class, integrator);
        assertEquals(IntegratorType.ROMBERG, integrator.getIntegratorType());
        assertEquals(QuadratureType.INFINITY_MID_POINT, integrator.getQuadratureType());

        integrator = RombergMatrixIntegrator.create(a, b, listener, QuadratureType.LOWER_SQUARE_ROOT_MID_POINT);
        assertInstanceOf(RombergLowerSquareRootMidPointQuadratureMatrixIntegrator.class, integrator);
        assertEquals(IntegratorType.ROMBERG, integrator.getIntegratorType());
        assertEquals(QuadratureType.LOWER_SQUARE_ROOT_MID_POINT, integrator.getQuadratureType());

        integrator = RombergMatrixIntegrator.create(a, b, listener, QuadratureType.UPPER_SQUARE_ROOT_MID_POINT);
        assertInstanceOf(RombergUpperSquareRootMidPointQuadratureMatrixIntegrator.class, integrator);
        assertEquals(IntegratorType.ROMBERG, integrator.getIntegratorType());
        assertEquals(QuadratureType.UPPER_SQUARE_ROOT_MID_POINT, integrator.getQuadratureType());

        integrator = RombergMatrixIntegrator.create(a, b, listener, QuadratureType.DOUBLE_EXPONENTIAL_RULE);
        assertInstanceOf(RombergDoubleExponentialRuleQuadratureMatrixIntegrator.class, integrator);
        assertEquals(IntegratorType.ROMBERG, integrator.getIntegratorType());
        assertEquals(QuadratureType.DOUBLE_EXPONENTIAL_RULE, integrator.getQuadratureType());

        integrator = RombergMatrixIntegrator.create(a, b, listener, QuadratureType.EXPONENTIAL_MID_POINT);
        assertInstanceOf(RombergExponentialMidPointQuadratureMatrixIntegrator.class, integrator);
        assertEquals(IntegratorType.ROMBERG, integrator.getIntegratorType());
        assertEquals(QuadratureType.EXPONENTIAL_MID_POINT, integrator.getQuadratureType());
    }

    /**
     * Checks that {@code create} returns expected integrator when no quadrature type.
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

        var integrator = RombergMatrixIntegrator.create(a, b, listener, EPS);
        assertInstanceOf(RombergTrapezoidalQuadratureMatrixIntegrator.class, integrator);
        assertEquals(IntegratorType.ROMBERG, integrator.getIntegratorType());
        assertEquals(QuadratureType.TRAPEZOIDAL, integrator.getQuadratureType());

        integrator = RombergMatrixIntegrator.create(a, b, listener);
        assertInstanceOf(RombergTrapezoidalQuadratureMatrixIntegrator.class, integrator);
        assertEquals(IntegratorType.ROMBERG, integrator.getIntegratorType());
        assertEquals(QuadratureType.TRAPEZOIDAL, integrator.getQuadratureType());
    }
}
