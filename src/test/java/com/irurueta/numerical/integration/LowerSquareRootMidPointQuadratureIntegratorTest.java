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

import org.junit.jupiter.api.Test;

/**
 * Unit tests for {@link LowerSquareRootMidPointQuadratureIntegrator}.
 */
class LowerSquareRootMidPointQuadratureIntegratorTest {

    /**
     * Absolute error improper 1.
     */
    private static final double ABSOLUTE_ERROR_IMPROPER_1 = 1e-5;

    /**
     * Checks that integrate returns expected result when improper integrand with singularities.
     */
    @Test
    void integrate_whenImproperIntegrandWithSingularities_returnsExpectedResult() throws IntegrationException {
        final var expected = 2.0 - Math.PI * Math.PI / 6.0;

        final var integrator = new LowerSquareRootMidPointQuadratureIntegrator(0.0, 1.0,
                point -> Math.log(point) * Math.log(1 - point));
        final var result = integrator.integrate();

        assertEquals(expected, result, ABSOLUTE_ERROR_IMPROPER_1);
    }

    /**
     * Checks that get integrator type returns expected value when default.
     */
    @Test
    void getIntegratorType_whenDefault_returnsExpectedValue() {
        final var integrator = new LowerSquareRootMidPointQuadratureIntegrator(0.0, 1.0, null);
        assertEquals(IntegratorType.QUADRATURE, integrator.getIntegratorType());
    }

    /**
     * Checks that get quadrature type returns expected value when default.
     */
    @Test
    void getQuadratureType_whenDefault_returnsExpectedValue() {
        final var integrator = new LowerSquareRootMidPointQuadratureIntegrator(0.0, 1.0, null);
        assertEquals(QuadratureType.LOWER_SQUARE_ROOT_MID_POINT, integrator.getQuadratureType());
    }
}
