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

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.mockito.Mockito.CALLS_REAL_METHODS;
import static org.mockito.Mockito.mock;
import static org.mockito.Mockito.withSettings;

import org.junit.jupiter.api.Test;

/**
 * Unit tests for {@link MatrixQuadrature}.
 */
class MatrixQuadratureTest {

    /**
     * Value assigned to the number of stages.
     */
    private static final int N = 5;

    /**
     * Checks that getN returns zero for a newly created quadrature.
     */
    @Test
    void getN_whenNew_returnsZero() {
        final var quadrature = mock(MatrixQuadrature.class, withSettings().useConstructor()
                .defaultAnswer(CALLS_REAL_METHODS));

        assertEquals(0, quadrature.getN());
    }

    /**
     * Checks that getN returns the current number of stages.
     */
    @Test
    void getN_whenStagesSet_returnsExpectedValue() {
        final var quadrature = mock(MatrixQuadrature.class, withSettings().useConstructor()
                .defaultAnswer(CALLS_REAL_METHODS));
        quadrature.n = N;

        assertEquals(N, quadrature.getN());
    }
}
