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
import com.irurueta.numerical.NotAvailableException;
import com.irurueta.numerical.SingleDimensionFunctionEvaluatorListener;
import org.junit.jupiter.api.Test;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertFalse;
import static org.junit.jupiter.api.Assertions.assertSame;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;
import static org.mockito.Mockito.CALLS_REAL_METHODS;
import static org.mockito.Mockito.mock;
import static org.mockito.Mockito.withSettings;

/**
 * Unit tests for {@link SingleRootEstimator}.
 */
class SingleRootEstimatorTest {

    /**
     * Root value used by tests.
     */
    private static final double ROOT = 1.5;

    /**
     * Function whose root is estimated.
     */
    private static final SingleDimensionFunctionEvaluatorListener LISTENER = point -> point - ROOT;

    /**
     * Verifies that the empty constructor leaves the estimator without listener or root.
     */
    @Test
    void constructor_whenEmpty_hasNoListenerNorRoot() {
        final var estimator = createEstimator();

        assertFalse(estimator.isListenerAvailable());
        assertFalse(estimator.isRootAvailable());
        assertFalse(estimator.isReady());
        assertFalse(estimator.isLocked());
    }

    /**
     * Verifies that the constructor with a listener stores it.
     *
     * @throws NotAvailableException never happens.
     */
    @Test
    void constructor_whenListener_storesListener() throws NotAvailableException {
        final var estimator = mock(SingleRootEstimator.class,
                withSettings().useConstructor(LISTENER).defaultAnswer(CALLS_REAL_METHODS));

        assertSame(LISTENER, estimator.getListener());
        assertTrue(estimator.isListenerAvailable());
        assertTrue(estimator.isReady());
        assertFalse(estimator.isRootAvailable());
    }

    /**
     * Verifies that the listener cannot be retrieved when it has not been set.
     */
    @Test
    void getListener_whenNotSet_throwsNotAvailableException() {
        final var estimator = createEstimator();

        assertThrows(NotAvailableException.class, estimator::getListener);
    }

    /**
     * Verifies that the listener can be set while unlocked.
     *
     * @throws LockedException       never happens.
     * @throws NotAvailableException never happens.
     */
    @Test
    void setListener_whenUnlocked_updatesListener() throws LockedException, NotAvailableException {
        final var estimator = createEstimator();

        estimator.setListener(LISTENER);

        assertSame(LISTENER, estimator.getListener());
        assertTrue(estimator.isReady());
    }

    /**
     * Verifies that the listener cannot be changed while locked.
     */
    @Test
    void setListener_whenLocked_throwsLockedException() {
        final var estimator = createEstimator();
        estimator.locked = true;

        assertThrows(LockedException.class, () -> estimator.setListener(LISTENER));
        assertFalse(estimator.isListenerAvailable());
    }

    /**
     * Verifies that the root is not available by default.
     */
    @Test
    void getRoot_whenNoRoot_throwsNotAvailableException() {
        final var estimator = createEstimator();

        assertThrows(NotAvailableException.class, estimator::getRoot);
    }

    /**
     * Verifies that the root is returned when available.
     *
     * @throws NotAvailableException never happens.
     */
    @Test
    void getRoot_whenRootAvailable_returnsRoot() throws NotAvailableException {
        final var estimator = createEstimator();
        estimator.root = ROOT;
        estimator.rootAvailable = true;

        assertTrue(estimator.isRootAvailable());
        assertEquals(ROOT, estimator.getRoot(), 0.0);
    }

    /**
     * Creates an estimator by mocking the abstract class and calling its real methods.
     *
     * @return an estimator.
     */
    private static SingleRootEstimator createEstimator() {
        return mock(SingleRootEstimator.class, withSettings().useConstructor().defaultAnswer(CALLS_REAL_METHODS));
    }
}
