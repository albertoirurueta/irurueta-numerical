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
package com.irurueta.numerical.integration;

import static org.junit.jupiter.api.Assertions.assertArrayEquals;
import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertThrows;

import org.junit.jupiter.api.Test;

/**
 * Unit tests for {@link QuadratureType}.
 */
class QuadratureTypeTest {

    /**
     * Checks that values returns all the expected constants in declaration order.
     */
    @Test
    void values_whenCalled_returnsExpectedConstants() {
        assertArrayEquals(new QuadratureType[]{
                QuadratureType.TRAPEZOIDAL,
                QuadratureType.MID_POINT,
                QuadratureType.INFINITY_MID_POINT,
                QuadratureType.LOWER_SQUARE_ROOT_MID_POINT,
                QuadratureType.UPPER_SQUARE_ROOT_MID_POINT,
                QuadratureType.EXPONENTIAL_MID_POINT,
                QuadratureType.DOUBLE_EXPONENTIAL_RULE},
                QuadratureType.values());
    }

    /**
     * Checks that valueOf returns the expected constant for each name.
     */
    @Test
    void valueOf_whenValidName_returnsExpectedConstant() {
        for (final var value : QuadratureType.values()) {
            assertEquals(value, QuadratureType.valueOf(value.name()));
        }
    }

    /**
     * Checks that valueOf fails when the name is unknown.
     */
    @Test
    void valueOf_whenUnknownName_throwsIllegalArgumentException() {
        assertThrows(IllegalArgumentException.class, () -> QuadratureType.valueOf("UNKNOWN"));
    }
}
