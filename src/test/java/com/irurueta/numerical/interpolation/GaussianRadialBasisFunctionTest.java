/*
 * Copyright (C) 2026 Alberto Irurueta Carro (alberto@irurueta.com)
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

import org.junit.jupiter.api.Test;

import static org.junit.jupiter.api.Assertions.assertEquals;

/**
 * Unit tests for {@link GaussianRadialBasisFunction}.
 */
class GaussianRadialBasisFunctionTest {

    /**
     * Scale used in tests.
     */
    private static final double SCALE = 2.0;

    /**
     * Distance used in tests.
     */
    private static final double DISTANCE = 3.0;

    /**
     * Absolute tolerance used in comparisons.
     */
    private static final double ABSOLUTE_ERROR = 1e-12;

    /**
     * Checks that the default constructor uses a unit scale.
     */
    @Test
    void constructor_whenDefault_usesUnitScale() {
        final var function = new GaussianRadialBasisFunction();

        assertEquals(Math.exp(-0.5 * DISTANCE * DISTANCE), function.evaluate(DISTANCE), ABSOLUTE_ERROR);
    }

    /**
     * Checks that the constructor with a scale uses the provided scale.
     */
    @Test
    void constructor_whenScale_usesScale() {
        final var function = new GaussianRadialBasisFunction(SCALE);

        final var value = DISTANCE / SCALE;
        assertEquals(Math.exp(-0.5 * value * value), function.evaluate(DISTANCE), ABSOLUTE_ERROR);
    }

    /**
     * Checks that evaluating at zero distance returns one.
     */
    @Test
    void evaluate_whenZeroDistance_returnsOne() {
        final var function = new GaussianRadialBasisFunction(SCALE);

        assertEquals(1.0, function.evaluate(0.0), 0.0);
    }

    /**
     * Checks that the function is symmetric.
     */
    @Test
    void evaluate_whenOppositeDistances_returnsSameValue() {
        final var function = new GaussianRadialBasisFunction(SCALE);

        assertEquals(function.evaluate(DISTANCE), function.evaluate(-DISTANCE), ABSOLUTE_ERROR);
    }
}
