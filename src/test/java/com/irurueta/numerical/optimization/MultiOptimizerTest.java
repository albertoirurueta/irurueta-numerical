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
import com.irurueta.numerical.MultiDimensionFunctionEvaluatorListener;
import com.irurueta.numerical.NotAvailableException;
import org.junit.jupiter.api.Test;

import static org.junit.jupiter.api.Assertions.assertArrayEquals;
import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertFalse;
import static org.junit.jupiter.api.Assertions.assertSame;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;
import static org.mockito.Mockito.CALLS_REAL_METHODS;
import static org.mockito.Mockito.mock;
import static org.mockito.Mockito.withSettings;

/**
 * Unit tests for {@link MultiOptimizer}.
 */
class MultiOptimizerTest {

    /**
     * Function value at the result used by tests.
     */
    private static final double EVALUATION_AT_RESULT = -2.5;

    /**
     * Function under optimization.
     */
    private static final MultiDimensionFunctionEvaluatorListener LISTENER = point -> point[0] * point[0];

    /**
     * Verifies that the empty constructor leaves the optimizer without listener or result.
     */
    @Test
    void constructor_whenEmpty_hasNoListenerNorResult() {
        final var optimizer = createOptimizer();

        assertFalse(optimizer.isListenerAvailable());
        assertFalse(optimizer.isResultAvailable());
        assertFalse(optimizer.isLocked());
        assertFalse(optimizer.isReady());
    }

    /**
     * Verifies that the constructor with a listener stores it.
     *
     * @throws NotAvailableException never happens.
     */
    @Test
    void constructor_whenListener_storesListener() throws NotAvailableException {
        final var optimizer = mock(MultiOptimizer.class,
                withSettings().useConstructor(LISTENER).defaultAnswer(CALLS_REAL_METHODS));

        assertTrue(optimizer.isListenerAvailable());
        assertSame(LISTENER, optimizer.getListener());
        assertFalse(optimizer.isResultAvailable());
    }

    /**
     * Verifies that the listener cannot be retrieved when it has not been set.
     */
    @Test
    void getListener_whenNotSet_throwsNotAvailableException() {
        final var optimizer = createOptimizer();

        assertThrows(NotAvailableException.class, optimizer::getListener);
    }

    /**
     * Verifies that the listener can be set while unlocked.
     *
     * @throws LockedException       never happens.
     * @throws NotAvailableException never happens.
     */
    @Test
    void setListener_whenUnlocked_updatesListener() throws LockedException, NotAvailableException {
        final var optimizer = createOptimizer();

        optimizer.setListener(LISTENER);

        assertSame(LISTENER, optimizer.getListener());
    }

    /**
     * Verifies that the listener cannot be changed while locked.
     */
    @Test
    void setListener_whenLocked_throwsLockedException() {
        final var optimizer = createOptimizer();
        optimizer.locked = true;

        assertThrows(LockedException.class, () -> optimizer.setListener(LISTENER));
        assertFalse(optimizer.isListenerAvailable());
    }

    /**
     * Verifies that the base implementation is never ready, even with a listener.
     */
    @Test
    void isReady_whenListenerAvailable_returnsFalse() {
        final var optimizer = mock(MultiOptimizer.class,
                withSettings().useConstructor(LISTENER).defaultAnswer(CALLS_REAL_METHODS));

        assertFalse(optimizer.isReady());
    }

    /**
     * Verifies that the result is not available by default.
     */
    @Test
    void getResult_whenNoResult_throwsNotAvailableException() {
        final var optimizer = createOptimizer();

        assertThrows(NotAvailableException.class, optimizer::getResult);
    }

    /**
     * Verifies that the evaluation at the result is not available by default.
     */
    @Test
    void getEvaluationAtResult_whenNoResult_throwsNotAvailableException() {
        final var optimizer = createOptimizer();

        assertThrows(NotAvailableException.class, optimizer::getEvaluationAtResult);
    }

    /**
     * Verifies that the result and its evaluation are returned when available.
     *
     * @throws NotAvailableException never happens.
     */
    @Test
    void getResult_whenResultAvailable_returnsResultAndEvaluation() throws NotAvailableException {
        final var optimizer = createOptimizer();
        final var result = new double[]{1.0, 2.0};
        optimizer.xmin = result;
        optimizer.fmin = EVALUATION_AT_RESULT;
        optimizer.resultAvailable = true;

        assertTrue(optimizer.isResultAvailable());
        assertArrayEquals(result, optimizer.getResult(), 0.0);
        assertEquals(EVALUATION_AT_RESULT, optimizer.getEvaluationAtResult(), 0.0);
    }

    /**
     * Creates an optimizer by mocking the abstract class and calling its real methods.
     *
     * @return an optimizer.
     */
    private static MultiOptimizer createOptimizer() {
        return mock(MultiOptimizer.class, withSettings().useConstructor().defaultAnswer(CALLS_REAL_METHODS));
    }
}
