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
package com.irurueta.numerical.optimization;

import com.irurueta.numerical.LockedException;
import com.irurueta.numerical.NotReadyException;
import org.junit.jupiter.api.Test;

import static org.junit.jupiter.api.Assertions.assertFalse;
import static org.junit.jupiter.api.Assertions.assertNull;
import static org.junit.jupiter.api.Assertions.assertSame;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;
import static org.mockito.Mockito.CALLS_REAL_METHODS;
import static org.mockito.Mockito.mock;
import static org.mockito.Mockito.withSettings;

/**
 * Unit tests for {@link Optimizer}.
 */
class OptimizerTest {

    /**
     * Verifies that a new optimizer is unlocked, not ready and has no listener.
     */
    @Test
    void constructor_whenDefault_isUnlockedNotReadyAndWithoutListener() {
        final var optimizer = createOptimizer();

        assertFalse(optimizer.isLocked());
        assertFalse(optimizer.isReady());
        assertNull(optimizer.getOnIterationCompletedListener());
    }

    /**
     * Verifies that the iteration listener can be set.
     *
     * @throws LockedException never happens.
     */
    @Test
    void setOnIterationCompletedListener_whenUnlocked_updatesListener() throws LockedException {
        final var optimizer = createOptimizer();
        final var listener = mock(OnIterationCompletedListener.class);

        optimizer.setOnIterationCompletedListener(listener);

        assertSame(listener, optimizer.getOnIterationCompletedListener());
    }

    /**
     * Verifies that the iteration listener cannot be changed while the optimizer is locked.
     */
    @Test
    void setOnIterationCompletedListener_whenLocked_throwsLockedException() {
        final var optimizer = createOptimizer();
        final var listener = mock(OnIterationCompletedListener.class);
        optimizer.locked = true;

        assertTrue(optimizer.isLocked());
        assertThrows(LockedException.class, () -> optimizer.setOnIterationCompletedListener(listener));
        assertNull(optimizer.getOnIterationCompletedListener());
    }

    /**
     * Verifies that the default minimization is not available.
     */
    @Test
    void minimize_whenDefaultImplementation_throwsNotReadyException() {
        final var optimizer = createOptimizer();

        assertThrows(NotReadyException.class, optimizer::minimize);
    }

    /**
     * Creates an optimizer by mocking the abstract class and calling its real methods.
     *
     * @return an optimizer.
     */
    private static Optimizer createOptimizer() {
        return mock(Optimizer.class, withSettings().useConstructor().defaultAnswer(CALLS_REAL_METHODS));
    }
}
