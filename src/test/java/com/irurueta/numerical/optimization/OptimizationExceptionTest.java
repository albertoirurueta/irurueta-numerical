/*
 * Copyright (C) 2012 Alberto Irurueta Carro (alberto@irurueta.com)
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
package com.irurueta.numerical.optimization;

import org.junit.jupiter.api.Test;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertNotNull;
import static org.junit.jupiter.api.Assertions.assertNull;
import static org.junit.jupiter.api.Assertions.assertSame;

/**
 * Tests {@link OptimizationException}.
 */
class OptimizationExceptionTest {

    /**
     * Message used in tests.
     */
    private static final String MESSAGE = "message";

    /**
     * Checks the empty constructor.
     */
    @Test
    void constructor_whenNoArguments_createsInstance() {
        final var ex = new OptimizationException();

        assertNotNull(ex);
        assertNull(ex.getMessage());
        assertNull(ex.getCause());
    }

    /**
     * Checks the constructor with message.
     */
    @Test
    void constructor_whenMessage_createsInstance() {
        final var ex = new OptimizationException(MESSAGE);

        assertNotNull(ex);
        assertEquals(MESSAGE, ex.getMessage());
    }

    /**
     * Checks the constructor with cause.
     */
    @Test
    void constructor_whenCause_createsInstance() {
        final var cause = new Exception();
        final var ex = new OptimizationException(cause);

        assertNotNull(ex);
        assertSame(cause, ex.getCause());
    }

    /**
     * Checks the constructor with message and cause.
     */
    @Test
    void constructor_whenMessageAndCause_createsInstance() {
        final var cause = new Exception();
        final var ex = new OptimizationException(MESSAGE, cause);

        assertNotNull(ex);
        assertEquals(MESSAGE, ex.getMessage());
        assertSame(cause, ex.getCause());
    }
}
