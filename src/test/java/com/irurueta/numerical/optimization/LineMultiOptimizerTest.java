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
import com.irurueta.numerical.LockedException;
import com.irurueta.numerical.MultiDimensionFunctionEvaluatorListener;
import com.irurueta.numerical.NotAvailableException;
import org.junit.jupiter.api.Test;

import java.util.concurrent.atomic.AtomicInteger;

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
 * Unit tests for {@link LineMultiOptimizer}.
 */
class LineMultiOptimizerTest {

    /**
     * Coordinate of the minimum of the function under optimization.
     */
    private static final double TARGET = 1.0;

    /**
     * Absolute error allowed when locating the minimum of a line.
     */
    private static final double ABSOLUTE_ERROR = 1e-6;

    /**
     * Value returned by the listener once its first evaluation has failed.
     */
    private static final double FALLBACK_VALUE = 5.0;

    /**
     * Function under optimization: squared distance to the point {@code (TARGET, TARGET)}.
     */
    private static final MultiDimensionFunctionEvaluatorListener LISTENER =
            point -> (point[0] - TARGET) * (point[0] - TARGET) + (point[1] - TARGET) * (point[1] - TARGET);

    /**
     * Direction length different from the start point length.
     */
    private static final int MISMATCHED_DIRECTION_LENGTH = 3;

    /**
     * Verifies that the empty constructor leaves the optimizer without listener, start point or direction.
     */
    @Test
    void constructor_whenEmpty_hasNoListenerPointNorDirection() {
        final var optimizer = createOptimizer();

        assertFalse(optimizer.isListenerAvailable());
        assertFalse(optimizer.isStartPointAvailable());
        assertFalse(optimizer.isDirectionAvailable());
        assertFalse(optimizer.isReady());
    }

    /**
     * Verifies that the constructor with a listener stores it.
     *
     * @throws NotAvailableException never happens.
     */
    @Test
    void constructor_whenListener_storesListener() throws NotAvailableException {
        final var optimizer = mock(LineMultiOptimizer.class,
                withSettings().useConstructor(LISTENER).defaultAnswer(CALLS_REAL_METHODS));

        assertSame(LISTENER, optimizer.getListener());
        assertFalse(optimizer.isStartPointAvailable());
        assertFalse(optimizer.isDirectionAvailable());
        assertFalse(optimizer.isReady());
    }

    /**
     * Verifies that the constructor with listener, start point and direction stores them.
     *
     * @throws NotAvailableException never happens.
     */
    @Test
    void constructor_whenListenerPointAndDirection_storesThem() throws NotAvailableException {
        final var point = new double[2];
        final var direction = new double[]{TARGET, TARGET};

        final var optimizer = mock(LineMultiOptimizer.class,
                withSettings().useConstructor(LISTENER, point, direction).defaultAnswer(CALLS_REAL_METHODS));

        assertSame(LISTENER, optimizer.getListener());
        assertSame(point, optimizer.getStartPoint());
        assertSame(direction, optimizer.getDirection());
        assertTrue(optimizer.isReady());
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
     * Verifies that the optimizer is ready only when listener, start point and direction are available.
     *
     * @throws LockedException never happens.
     */
    @Test
    void isReady_whenListenerPointAndDirectionSet_returnsTrue() throws LockedException {
        final var optimizer = createOptimizer();
        optimizer.setListener(LISTENER);
        assertFalse(optimizer.isReady());

        optimizer.setStartPointAndDirection(new double[2], new double[2]);

        assertTrue(optimizer.isReady());
    }

    /**
     * Verifies that a line minimization moves the start point to the minimum along the direction.
     *
     * @throws NotAvailableException never happens.
     */
    @Test
    void linmin_whenMinimumInLine_movesPointToMinimum() throws NotAvailableException {
        final var point = new double[2];
        final var direction = new double[]{TARGET, TARGET};
        final var optimizer = mock(LineMultiOptimizer.class,
                withSettings().useConstructor(LISTENER, point, direction).defaultAnswer(CALLS_REAL_METHODS));

        final var result = optimizer.linmin();

        assertEquals(0.0, result, ABSOLUTE_ERROR);
        assertArrayEquals(new double[]{TARGET, TARGET}, optimizer.getStartPoint(), ABSOLUTE_ERROR);
    }

    /**
     * Verifies that a line minimization can be repeated, reusing internal evaluators and updating the listener.
     *
     * @throws LockedException       never happens.
     * @throws NotAvailableException never happens.
     */
    @Test
    void linmin_whenCalledTwiceWithDifferentListener_usesNewListener() throws LockedException,
            NotAvailableException {
        final var point = new double[2];
        final var direction = new double[]{TARGET, TARGET};
        final var optimizer = mock(LineMultiOptimizer.class,
                withSettings().useConstructor(LISTENER, point, direction).defaultAnswer(CALLS_REAL_METHODS));
        optimizer.linmin();

        final MultiDimensionFunctionEvaluatorListener shifted = p -> LISTENER.evaluate(p) + FALLBACK_VALUE;
        optimizer.setListener(shifted);
        optimizer.setStartPointAndDirection(new double[2], new double[]{TARGET, TARGET});
        final var result = optimizer.linmin();

        assertEquals(FALLBACK_VALUE, result, ABSOLUTE_ERROR);
    }

    /**
     * Verifies that the evaluation at the current point is returned when the minimization fails.
     */
    @Test
    void linmin_whenMinimizationFailsOnce_returnsEvaluationAtCurrentPoint() {
        final var calls = new AtomicInteger();
        final MultiDimensionFunctionEvaluatorListener listener = p -> {
            if (calls.getAndIncrement() == 0) {
                throw new EvaluationException();
            }
            return FALLBACK_VALUE;
        };
        final var optimizer = mock(LineMultiOptimizer.class,
                withSettings().useConstructor(listener, new double[2], new double[]{TARGET, TARGET})
                        .defaultAnswer(CALLS_REAL_METHODS));

        final var result = optimizer.linmin();

        assertEquals(FALLBACK_VALUE, result, 0.0);
    }

    /**
     * Verifies that the worst possible value is returned when every evaluation fails.
     */
    @Test
    void linmin_whenEveryEvaluationFails_returnsMaxValue() {
        final MultiDimensionFunctionEvaluatorListener listener = p -> {
            throw new EvaluationException();
        };
        final var optimizer = mock(LineMultiOptimizer.class,
                withSettings().useConstructor(listener, new double[2], new double[]{TARGET, TARGET})
                        .defaultAnswer(CALLS_REAL_METHODS));

        final var result = optimizer.linmin();

        assertEquals(Double.MAX_VALUE, result, 0.0);
    }

    /**
     * Creates an optimizer by mocking the abstract class and calling its real methods.
     *
     * @return an optimizer.
     */
    private static LineMultiOptimizer createOptimizer() {
        return mock(LineMultiOptimizer.class, withSettings().useConstructor().defaultAnswer(CALLS_REAL_METHODS));
    }
}
