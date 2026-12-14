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

import com.irurueta.numerical.EvaluationException;
import com.irurueta.numerical.GradientFunctionEvaluatorListener;
import com.irurueta.numerical.LockedException;
import com.irurueta.numerical.MultiDimensionFunctionEvaluatorListener;
import com.irurueta.numerical.NotAvailableException;
import org.junit.jupiter.api.Test;
import org.mockito.exceptions.base.MockitoException;

import static org.junit.jupiter.api.Assertions.assertArrayEquals;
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
 * Unit tests for {@link DerivativeLineMultiOptimizer}.
 */
class DerivativeLineMultiOptimizerTest {

    /**
     * Coordinate of the minimum of the function under optimization.
     */
    private static final double TARGET = 1.0;

    /**
     * Factor of the gradient of the squared distance.
     */
    private static final double GRADIENT_FACTOR = 2.0;

    /**
     * Absolute error allowed when locating the minimum of a line.
     */
    private static final double ABSOLUTE_ERROR = 1e-6;

    /**
     * Offset added to the function by the replacement listener.
     */
    private static final double OFFSET = 5.0;

    /**
     * Function under optimization: squared distance to the point {@code (TARGET, TARGET)}.
     */
    private static final MultiDimensionFunctionEvaluatorListener LISTENER =
            point -> (point[0] - TARGET) * (point[0] - TARGET) + (point[1] - TARGET) * (point[1] - TARGET);

    /**
     * Gradient of the function under optimization.
     */
    private static final GradientFunctionEvaluatorListener GRADIENT_LISTENER = (params, result) -> {
        result[0] = GRADIENT_FACTOR * (params[0] - TARGET);
        result[1] = GRADIENT_FACTOR * (params[1] - TARGET);
    };

    /**
     * Direction length different from the start point length.
     */
    private static final int MISMATCHED_DIRECTION_LENGTH = 3;

    /**
     * Verifies that the empty constructor leaves the optimizer without listeners, start point or direction.
     */
    @Test
    void constructor_whenEmpty_hasNoListenersPointNorDirection() {
        final var optimizer = createOptimizer();

        assertFalse(optimizer.isListenerAvailable());
        assertFalse(optimizer.isGradientListenerAvailable());
        assertFalse(optimizer.isStartPointAvailable());
        assertFalse(optimizer.isDirectionAvailable());
        assertFalse(optimizer.isReady());
    }

    /**
     * Verifies that the constructor with listeners, start point and direction stores them.
     *
     * @throws NotAvailableException never happens.
     */
    @Test
    void constructor_whenListenersPointAndDirection_storesThem() throws NotAvailableException {
        final var point = new double[2];
        final var direction = new double[]{TARGET, TARGET};

        final var optimizer = createOptimizer(point, direction);

        assertSame(LISTENER, optimizer.getListener());
        assertSame(GRADIENT_LISTENER, optimizer.getGradientListener());
        assertSame(point, optimizer.getStartPoint());
        assertSame(direction, optimizer.getDirection());
        assertTrue(optimizer.isReady());
    }

    /**
     * Verifies that the constructor rejects a start point and direction of different lengths.
     */
    @Test
    void constructor_whenLengthMismatch_throwsIllegalArgumentException() {
        final var settings = withSettings()
                .useConstructor(LISTENER, GRADIENT_LISTENER, new double[2], new double[MISMATCHED_DIRECTION_LENGTH])
                .defaultAnswer(CALLS_REAL_METHODS);

        final var e = assertThrows(MockitoException.class, () -> mock(DerivativeLineMultiOptimizer.class, settings));
        assertInstanceOf(IllegalArgumentException.class, rootCause(e));
    }

    /**
     * Verifies that the start point is not available by default.
     */
    @Test
    void getStartPoint_whenNotSet_throwsNotAvailableException() {
        final var optimizer = createOptimizer();

        assertThrows(NotAvailableException.class, optimizer::getStartPoint);
    }

    /**
     * Verifies that the direction is not available by default.
     */
    @Test
    void getDirection_whenNotSet_throwsNotAvailableException() {
        final var optimizer = createOptimizer();

        assertThrows(NotAvailableException.class, optimizer::getDirection);
    }

    /**
     * Verifies that the gradient listener is not available by default.
     */
    @Test
    void getGradientListener_whenNotSet_throwsNotAvailableException() {
        final var optimizer = createOptimizer();

        assertThrows(NotAvailableException.class, optimizer::getGradientListener);
    }

    /**
     * Verifies that the gradient listener can be set while unlocked.
     *
     * @throws LockedException       never happens.
     * @throws NotAvailableException never happens.
     */
    @Test
    void setGradientListener_whenUnlocked_updatesGradientListener() throws LockedException, NotAvailableException {
        final var optimizer = createOptimizer();

        optimizer.setGradientListener(GRADIENT_LISTENER);

        assertSame(GRADIENT_LISTENER, optimizer.getGradientListener());
        assertTrue(optimizer.isGradientListenerAvailable());
    }

    /**
     * Verifies that the gradient listener cannot be changed while locked.
     */
    @Test
    void setGradientListener_whenLocked_throwsLockedException() {
        final var optimizer = createOptimizer();
        optimizer.locked = true;

        assertThrows(LockedException.class, () -> optimizer.setGradientListener(GRADIENT_LISTENER));
        assertFalse(optimizer.isGradientListenerAvailable());
    }

    /**
     * Verifies that a start point and direction can be set.
     *
     * @throws LockedException       never happens.
     * @throws NotAvailableException never happens.
     */
    @Test
    void setStartPointAndDirection_whenValid_updatesPointAndDirection() throws LockedException,
            NotAvailableException {
        final var optimizer = createOptimizer();
        final var point = new double[2];
        final var direction = new double[2];

        optimizer.setStartPointAndDirection(point, direction);

        assertSame(point, optimizer.getStartPoint());
        assertSame(direction, optimizer.getDirection());
    }

    /**
     * Verifies that a start point and direction of different lengths are rejected.
     */
    @Test
    void setStartPointAndDirection_whenLengthMismatch_throwsIllegalArgumentException() {
        final var optimizer = createOptimizer();
        final var point = new double[2];
        final var direction = new double[MISMATCHED_DIRECTION_LENGTH];

        assertThrows(IllegalArgumentException.class, () -> optimizer.setStartPointAndDirection(point, direction));
    }

    /**
     * Verifies that the start point and direction cannot be changed while locked.
     */
    @Test
    void setStartPointAndDirection_whenLocked_throwsLockedException() {
        final var optimizer = createOptimizer();
        final var point = new double[2];
        final var direction = new double[2];
        optimizer.locked = true;

        assertThrows(LockedException.class, () -> optimizer.setStartPointAndDirection(point, direction));
    }

    /**
     * Verifies that the optimizer is ready only when both listeners, start point and direction are available.
     *
     * @throws LockedException never happens.
     */
    @Test
    void isReady_whenAllInputsSet_returnsTrue() throws LockedException {
        final var optimizer = createOptimizer();
        optimizer.setListener(LISTENER);
        optimizer.setStartPointAndDirection(new double[2], new double[2]);
        assertFalse(optimizer.isReady());

        optimizer.setGradientListener(GRADIENT_LISTENER);

        assertTrue(optimizer.isReady());
    }

    /**
     * Verifies that a line minimization moves the start point to the minimum along the direction.
     *
     * @throws NotAvailableException never happens.
     */
    @Test
    void linmin_whenMinimumInLine_movesPointToMinimum() throws NotAvailableException {
        final var optimizer = createOptimizer(new double[2], new double[]{TARGET, TARGET});

        final var result = optimizer.linmin();

        assertEquals(0.0, result, ABSOLUTE_ERROR);
        assertArrayEquals(new double[]{TARGET, TARGET}, optimizer.getStartPoint(), ABSOLUTE_ERROR);
    }

    /**
     * Verifies that a line minimization can be repeated, reusing internal evaluators and updating the listeners.
     *
     * @throws LockedException never happens.
     */
    @Test
    void linmin_whenCalledTwiceWithDifferentListeners_usesNewListeners() throws LockedException {
        final var optimizer = createOptimizer(new double[2], new double[]{TARGET, TARGET});
        optimizer.linmin();

        final MultiDimensionFunctionEvaluatorListener shifted = p -> LISTENER.evaluate(p) + OFFSET;
        final GradientFunctionEvaluatorListener gradient = (params, result) ->
                GRADIENT_LISTENER.evaluateGradient(params, result);
        optimizer.setListener(shifted);
        optimizer.setGradientListener(gradient);
        optimizer.setStartPointAndDirection(new double[2], new double[]{TARGET, TARGET});
        final var result = optimizer.linmin();

        assertEquals(OFFSET, result, ABSOLUTE_ERROR);
    }

    /**
     * Verifies that the worst possible value is returned when the minimization fails.
     */
    @Test
    void linmin_whenEvaluationFails_returnsMaxValue() {
        final GradientFunctionEvaluatorListener failing = (params, result) -> {
            throw new EvaluationException();
        };
        final var optimizer = mock(DerivativeLineMultiOptimizer.class,
                withSettings().useConstructor(LISTENER, failing, new double[2], new double[]{TARGET, TARGET})
                        .defaultAnswer(CALLS_REAL_METHODS));

        final var result = optimizer.linmin();

        assertEquals(Double.MAX_VALUE, result, 0.0);
    }

    /**
     * Creates an optimizer by mocking the abstract class and calling its real methods.
     *
     * @return an optimizer.
     */
    private static DerivativeLineMultiOptimizer createOptimizer() {
        return mock(DerivativeLineMultiOptimizer.class,
                withSettings().useConstructor().defaultAnswer(CALLS_REAL_METHODS));
    }

    /**
     * Creates an optimizer with listeners, start point and direction.
     *
     * @param point     start point.
     * @param direction search direction.
     * @return an optimizer.
     */
    private static DerivativeLineMultiOptimizer createOptimizer(final double[] point, final double[] direction) {
        return mock(DerivativeLineMultiOptimizer.class,
                withSettings().useConstructor(LISTENER, GRADIENT_LISTENER, point, direction)
                        .defaultAnswer(CALLS_REAL_METHODS));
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
