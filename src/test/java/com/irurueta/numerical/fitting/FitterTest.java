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
package com.irurueta.numerical.fitting;

import org.junit.jupiter.api.Test;

import static org.junit.jupiter.api.Assertions.assertFalse;
import static org.junit.jupiter.api.Assertions.assertTrue;
import static org.mockito.Mockito.CALLS_REAL_METHODS;
import static org.mockito.Mockito.mock;
import static org.mockito.Mockito.withSettings;

/**
 * Unit tests for {@link Fitter}.
 */
class FitterTest {

    /**
     * Verifies that a fitter has no result available by default.
     */
    @Test
    void isResultAvailable_whenDefault_returnsFalse() {
        final var fitter = createFitter();

        assertFalse(fitter.isResultAvailable());
    }

    /**
     * Verifies that the result availability reflects the protected flag.
     */
    @Test
    void isResultAvailable_whenFlagSet_returnsTrue() {
        final var fitter = createFitter();
        fitter.resultAvailable = true;

        assertTrue(fitter.isResultAvailable());
    }

    /**
     * Creates a fitter by mocking the abstract class and calling its real methods.
     *
     * @return a fitter.
     */
    private static Fitter createFitter() {
        return mock(Fitter.class, withSettings().useConstructor().defaultAnswer(CALLS_REAL_METHODS));
    }
}
