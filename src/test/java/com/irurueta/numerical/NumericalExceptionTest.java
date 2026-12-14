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
package com.irurueta.numerical;

import org.junit.jupiter.api.Test;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertNotNull;
import static org.junit.jupiter.api.Assertions.assertNull;
import static org.junit.jupiter.api.Assertions.assertSame;

/**
 * Unit tests for {@link NumericalException}.
 */
class NumericalExceptionTest {

    /**
     * Message used in tests.
     */
    private static final String MESSAGE = "message";

    /**
     * Checks that the default constructor creates an instance.
     */
    @Test
    void constructor_whenDefault_createsInstance() {
        final var ex = new NumericalException();

        assertNotNull(ex);
        assertNull(ex.getMessage());
        assertNull(ex.getCause());
    }

    /**
     * Checks that the constructor with a message creates an instance keeping the message.
     */
    @Test
    void constructor_whenMessage_createsInstanceWithMessage() {
        final var ex = new NumericalException(MESSAGE);

        assertNotNull(ex);
        assertEquals(MESSAGE, ex.getMessage());
    }

    /**
     * Checks that the constructor with a cause creates an instance keeping the cause.
     */
    @Test
    void constructor_whenCause_createsInstanceWithCause() {
        final var cause = new Exception();
        final var ex = new NumericalException(cause);

        assertNotNull(ex);
        assertSame(cause, ex.getCause());
    }

    /**
     * Checks that the constructor with a message and a cause creates an instance keeping both.
     */
    @Test
    void constructor_whenMessageAndCause_createsInstanceWithMessageAndCause() {
        final var cause = new Exception();
        final var ex = new NumericalException(MESSAGE, cause);

        assertNotNull(ex);
        assertEquals(MESSAGE, ex.getMessage());
        assertSame(cause, ex.getCause());
    }
}
