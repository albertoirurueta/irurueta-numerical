/*
 * Copyright (C) 2016 Alberto Irurueta Carro (alberto@irurueta.com)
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
package com.irurueta.numerical.polynomials;

import org.junit.jupiter.api.Test;

import static org.junit.jupiter.api.Assertions.assertNotNull;

/**
 * Tests for {@link PolynomialsException}.
 */
class PolynomialsExceptionTest {

    /**
     * Message used to build exceptions.
     */
    private static final String MESSAGE = "message";

    /**
     * Checks that the empty constructor creates an instance.
     */
    @Test
    void constructor_whenEmpty_createsInstance() {
        final var ex = new PolynomialsException();
        assertNotNull(ex);
    }

    /**
     * Checks that the constructor with a message creates an instance.
     */
    @Test
    void constructor_whenMessage_createsInstance() {
        final var ex = new PolynomialsException(MESSAGE);
        assertNotNull(ex);
    }

    /**
     * Checks that the constructor with a cause creates an instance.
     */
    @Test
    void constructor_whenCause_createsInstance() {
        final var ex = new PolynomialsException(new Exception());
        assertNotNull(ex);
    }

    /**
     * Checks that the constructor with a message and a cause creates an instance.
     */
    @Test
    void constructor_whenMessageAndCause_createsInstance() {
        final var ex = new PolynomialsException(MESSAGE, new Exception());
        assertNotNull(ex);
    }
}
