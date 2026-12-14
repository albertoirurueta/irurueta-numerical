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

import com.irurueta.numerical.InvalidBracketRangeException;
import com.irurueta.numerical.LockedException;
import com.irurueta.numerical.NotAvailableException;
import com.irurueta.numerical.SingleDimensionFunctionEvaluatorListener;
import org.junit.jupiter.api.Test;
import org.mockito.exceptions.base.MockitoException;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertFalse;
import static org.junit.jupiter.api.Assertions.assertInstanceOf;
import static org.junit.jupiter.api.Assertions.assertSame;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;
import static org.mockito.Mockito.CALLS_REAL_METHODS;
import static org.mockito.Mockito.mock;
import static org.mockito.Mockito.withSettings;

/**
 * Unit tests for {@link DerivativeSingleRootEstimator}.
 */
class DerivativeSingleRootEstimatorTest {

    /**
     * Minimum evaluation point used in tests.
     */
    private static final double MIN_POINT = -1.0;

    /**
     * Maximum evaluation point used in tests.
     */
    private static final double MAX_POINT = 3.0;

    /**
     * Function whose root is estimated.
     */
    private static final SingleDimensionFunctionEvaluatorListener LISTENER = point -> point * point - 1.0;

    /**
     * Derivative of the function whose root is estimated.
     */
    private static final SingleDimensionFunctionEvaluatorListener DERIVATIVE_LISTENER = point -> 2.0 * point;

    /**
     * Verifies that the empty constructor leaves the estimator without derivative listener.
     */
    @Test
    void constructor_whenEmpty_hasNoDerivativeListener() {
        final var estimator = createEstimator();

        assertFalse(estimator.isDerivativeListenerAvailable());
        assertFalse(estimator.isListenerAvailable());
        assertTrue(estimator.isBracketAvailable());
        assertFalse(estimator.isReady());
    }

    /**
     * Verifies that the constructor with a listener and bracket leaves the derivative listener unset.
     *
     * @throws NotAvailableException never happens.
     */
    @Test
    void constructor_whenListenerAndBracket_hasNoDerivativeListener() throws NotAvailableException {
        final var estimator = mock(DerivativeSingleRootEstimator.class,
                withSettings().useConstructor(LISTENER, MIN_POINT, MAX_POINT).defaultAnswer(CALLS_REAL_METHODS));

        assertSame(LISTENER, estimator.getListener());
        assertEquals(MIN_POINT, estimator.getMinEvaluationPoint(), 0.0);
        assertEquals(MAX_POINT, estimator.getMaxEvaluationPoint(), 0.0);
        assertFalse(estimator.isDerivativeListenerAvailable());
        assertFalse(estimator.isReady());
    }

    /**
     * Verifies that the constructor with listeners and bracket stores them.
     *
     * @throws NotAvailableException never happens.
     */
    @Test
    void constructor_whenListenersAndBracket_storesThem() throws NotAvailableException {
        final var estimator = mock(DerivativeSingleRootEstimator.class,
                withSettings().useConstructor(LISTENER, DERIVATIVE_LISTENER, MIN_POINT, MAX_POINT)
                        .defaultAnswer(CALLS_REAL_METHODS));

        assertSame(LISTENER, estimator.getListener());
        assertSame(DERIVATIVE_LISTENER, estimator.getDerivativeListener());
        assertEquals(MIN_POINT, estimator.getMinEvaluationPoint(), 0.0);
        assertEquals(MAX_POINT, estimator.getMaxEvaluationPoint(), 0.0);
        assertTrue(estimator.isReady());
    }

    /**
     * Verifies that the constructors reject an invalid bracket.
     */
    @Test
    void constructor_whenInvalidBracket_throwsInvalidBracketRangeException() {
        final var settings = withSettings()
                .useConstructor(LISTENER, DERIVATIVE_LISTENER, MAX_POINT, MIN_POINT)
                .defaultAnswer(CALLS_REAL_METHODS);

        final var e = assertThrows(MockitoException.class, () -> mock(DerivativeSingleRootEstimator.class, settings));
        assertInstanceOf(InvalidBracketRangeException.class, rootCause(e));
    }

    /**
     * Verifies that the derivative listener is not available by default.
     */
    @Test
    void getDerivativeListener_whenNotSet_throwsNotAvailableException() {
        final var estimator = createEstimator();

        assertThrows(NotAvailableException.class, estimator::getDerivativeListener);
    }

    /**
     * Verifies that the derivative listener can be set while unlocked.
     *
     * @throws LockedException       never happens.
     * @throws NotAvailableException never happens.
     */
    @Test
    void setDerivativeListener_whenUnlocked_updatesDerivativeListener() throws LockedException,
            NotAvailableException {
        final var estimator = createEstimator();

        estimator.setDerivativeListener(DERIVATIVE_LISTENER);

        assertSame(DERIVATIVE_LISTENER, estimator.getDerivativeListener());
        assertTrue(estimator.isDerivativeListenerAvailable());
    }

    /**
     * Verifies that the derivative listener cannot be changed while locked.
     */
    @Test
    void setDerivativeListener_whenLocked_throwsLockedException() {
        final var estimator = createEstimator();
        estimator.locked = true;

        assertThrows(LockedException.class, () -> estimator.setDerivativeListener(DERIVATIVE_LISTENER));
        assertFalse(estimator.isDerivativeListenerAvailable());
    }

    /**
     * Verifies that the estimator is ready only when both listeners and bracket are available.
     *
     * @throws LockedException              never happens.
     * @throws InvalidBracketRangeException never happens.
     */
    @Test
    void isReady_whenListenersAndBracketSet_returnsTrue() throws LockedException, InvalidBracketRangeException {
        final var estimator = createEstimator();
        estimator.setListener(LISTENER);
        estimator.setBracket(MIN_POINT, MAX_POINT);
        assertFalse(estimator.isReady());

        estimator.setDerivativeListener(DERIVATIVE_LISTENER);

        assertTrue(estimator.isReady());
    }

    /**
     * Creates an estimator by mocking the abstract class and calling its real methods.
     *
     * @return an estimator.
     */
    private static DerivativeSingleRootEstimator createEstimator() {
        return mock(DerivativeSingleRootEstimator.class,
                withSettings().useConstructor().defaultAnswer(CALLS_REAL_METHODS));
    }

    /**
     * Returns the innermost cause of provided throwable, which is the exception
     * thrown by the real constructor when Mockito fails to create a mock.
     *
     * @param throwable throwable to inspect.
     * @return innermost cause, or provided throwable when it has no cause.
     */
    private static Throwable rootCause(final Throwable throwable) {
        var result = throwable;
        while (result.getCause() != null && result.getCause() != result) {
            result = result.getCause();
        }
        return result;
    }
}
