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
package com.irurueta.numerical.roots;

import com.irurueta.numerical.LockedException;
import com.irurueta.numerical.NotReadyException;
import org.junit.jupiter.api.Test;

import static org.junit.jupiter.api.Assertions.assertDoesNotThrow;
import static org.junit.jupiter.api.Assertions.assertFalse;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;
import static org.mockito.Mockito.CALLS_REAL_METHODS;
import static org.mockito.Mockito.mock;
import static org.mockito.Mockito.when;
import static org.mockito.Mockito.withSettings;

/**
 * Unit tests for {@link RootEstimator}.
 */
class RootEstimatorTest {

    /**
     * Verifies that a new estimator is unlocked and not ready.
     */
    @Test
    void constructor_whenDefault_isUnlockedAndNotReady() {
        final var estimator = createEstimator();

        assertFalse(estimator.isLocked());
        assertFalse(estimator.isReady());
    }

    /**
     * Verifies that the default estimation does nothing.
     */
    @Test
    void estimate_whenDefaultImplementation_doesNothing() {
        final var estimator = createEstimator();

        assertDoesNotThrow(estimator::estimate);
        assertFalse(estimator.isLocked());
    }

    /**
     * Verifies that a ready estimator becomes locked after checking readiness.
     *
     * @throws LockedException   never happens.
     * @throws NotReadyException never happens.
     */
    @Test
    void checkReadyAndLock_whenReadyAndUnlocked_locksEstimator() throws LockedException, NotReadyException {
        final var estimator = createEstimator();
        when(estimator.isReady()).thenReturn(true);

        estimator.checkReadyAndLock();

        assertTrue(estimator.isLocked());
    }

    /**
     * Verifies that a locked estimator cannot be locked again.
     */
    @Test
    void checkReadyAndLock_whenLocked_throwsLockedException() {
        final var estimator = createEstimator();
        when(estimator.isReady()).thenReturn(true);
        estimator.locked = true;

        assertThrows(LockedException.class, estimator::checkReadyAndLock);
    }

    /**
     * Verifies that an estimator that is not ready is not locked.
     */
    @Test
    void checkReadyAndLock_whenNotReady_throwsNotReadyException() {
        final var estimator = createEstimator();

        assertThrows(NotReadyException.class, estimator::checkReadyAndLock);
        assertFalse(estimator.isLocked());
    }

    /**
     * Creates an estimator by mocking the abstract class and calling its real methods.
     *
     * @return an estimator.
     */
    private static RootEstimator createEstimator() {
        return mock(RootEstimator.class, withSettings().useConstructor().defaultAnswer(CALLS_REAL_METHODS));
    }
}
