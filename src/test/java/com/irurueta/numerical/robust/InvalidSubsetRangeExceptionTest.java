/*
 * Copyright (C) 2013 Alberto Irurueta Carro (alberto@irurueta.com)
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
package com.irurueta.numerical.robust;

import org.junit.jupiter.api.Test;

import static org.junit.jupiter.api.Assertions.assertNotNull;

/**
 * Tests for {@link InvalidSubsetRangeException}.
 */
class InvalidSubsetRangeExceptionTest {

    /**
     * Message used to build exceptions.
     */
    private static final String MESSAGE = "message";

    /**
     * Checks that the empty constructor creates an exception.
     */
    @Test
    void constructor_whenEmpty_createsException() {
        final var ex = new InvalidSubsetRangeException();

        assertNotNull(ex);
    }

    /**
     * Checks that the constructor with a message creates an exception.
     */
    @Test
    void constructor_whenMessage_createsException() {
        final var ex = new InvalidSubsetRangeException(MESSAGE);

        assertNotNull(ex);
    }

    /**
     * Checks that the constructor with a cause creates an exception.
     */
    @Test
    void constructor_whenCause_createsException() {
        final var ex = new InvalidSubsetRangeException(new Exception());

        assertNotNull(ex);
    }

    /**
     * Checks that the constructor with a message and a cause creates an exception.
     */
    @Test
    void constructor_whenMessageAndCause_createsException() {
        final var ex = new InvalidSubsetRangeException(MESSAGE, new Exception());

        assertNotNull(ex);
    }
}
