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
import static org.junit.jupiter.api.Assertions.assertNotNull;
import static org.junit.jupiter.api.Assertions.assertNull;
import static org.junit.jupiter.api.Assertions.assertSame;

import org.junit.jupiter.api.Test;

/**
 * Unit tests for {@link IntegrationException}.
 */
class IntegrationExceptionTest {

    /**
     * Message used by exceptions under test.
     */
    private static final String MESSAGE = "message";

    /**
     * Checks that the default constructor creates an exception.
     */
    @Test
    void constructor_whenDefault_makesNewInstance() {
        final var ex = new IntegrationException();

        assertNotNull(ex);
        assertNull(ex.getMessage());
        assertNull(ex.getCause());
    }

    /**
     * Checks that the constructor with message keeps the message.
     */
    @Test
    void constructor_whenMessage_makesNewInstance() {
        final var ex = new IntegrationException(MESSAGE);

        assertNotNull(ex);
        assertEquals(MESSAGE, ex.getMessage());
    }

    /**
     * Checks that the constructor with cause keeps the cause.
     */
    @Test
    void constructor_whenCause_makesNewInstance() {
        final var cause = new Exception();
        final var ex = new IntegrationException(cause);

        assertNotNull(ex);
        assertSame(cause, ex.getCause());
    }

    /**
     * Checks that the constructor with message and cause keeps both.
     */
    @Test
    void constructor_whenMessageAndCause_makesNewInstance() {
        final var cause = new Exception();
        final var ex = new IntegrationException(MESSAGE, cause);

        assertNotNull(ex);
        assertEquals(MESSAGE, ex.getMessage());
        assertSame(cause, ex.getCause());
    }
}
