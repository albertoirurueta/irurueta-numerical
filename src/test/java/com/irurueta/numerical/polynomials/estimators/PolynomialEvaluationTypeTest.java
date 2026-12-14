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
package com.irurueta.numerical.polynomials.estimators;

import org.junit.jupiter.api.Test;

import static org.junit.jupiter.api.Assertions.assertArrayEquals;
import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertThrows;

/**
 * Unit tests for {@link PolynomialEvaluationType}.
 */
class PolynomialEvaluationTypeTest {

    /**
     * Name that does not match any enum constant.
     */
    private static final String UNKNOWN = "UNKNOWN";

    /**
     * Checks that all enum constants are available in declaration order.
     */
    @Test
    void values_whenCalled_returnsAllConstantsInOrder() {
        final var expected = new PolynomialEvaluationType[]{
                PolynomialEvaluationType.DIRECT_EVALUATION,
                PolynomialEvaluationType.DERIVATIVE_EVALUATION,
                PolynomialEvaluationType.INTEGRAL_EVALUATION,
                PolynomialEvaluationType.INTEGRAL_INTERVAL
        };

        assertArrayEquals(expected, PolynomialEvaluationType.values());
    }

    /**
     * Checks that every constant can be obtained from its name.
     */
    @Test
    void valueOf_whenValidName_returnsConstant() {
        assertEquals(PolynomialEvaluationType.DIRECT_EVALUATION, PolynomialEvaluationType.valueOf("DIRECT_EVALUATION"));
        assertEquals(PolynomialEvaluationType.DERIVATIVE_EVALUATION,
                PolynomialEvaluationType.valueOf("DERIVATIVE_EVALUATION"));
        assertEquals(PolynomialEvaluationType.INTEGRAL_EVALUATION,
                PolynomialEvaluationType.valueOf("INTEGRAL_EVALUATION"));
        assertEquals(PolynomialEvaluationType.INTEGRAL_INTERVAL, PolynomialEvaluationType.valueOf("INTEGRAL_INTERVAL"));
    }

    /**
     * Checks that an unknown name is rejected.
     */
    @Test
    void valueOf_whenUnknownName_throwsIllegalArgumentException() {
        assertThrows(IllegalArgumentException.class, () -> PolynomialEvaluationType.valueOf(UNKNOWN));
    }
}
