/*
 * Copyright (C) 2012 Alberto Irurueta Carro (alberto@irurueta.com)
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

import com.irurueta.algebra.Matrix;
import com.irurueta.algebra.WrongSizeException;
import com.irurueta.numerical.LockedException;
import com.irurueta.numerical.MultiDimensionFunctionEvaluatorListener;
import com.irurueta.numerical.NotAvailableException;
import com.irurueta.statistics.UniformRandomizer;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.extension.ExtendWith;
import org.mockito.Mock;
import org.mockito.junit.jupiter.MockitoExtension;

import java.util.Arrays;
import java.util.Random;

import static org.junit.jupiter.api.Assertions.assertArrayEquals;
import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertFalse;
import static org.junit.jupiter.api.Assertions.assertNotNull;
import static org.junit.jupiter.api.Assertions.assertNull;
import static org.junit.jupiter.api.Assertions.assertSame;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;
import static org.mockito.ArgumentMatchers.any;
import static org.mockito.ArgumentMatchers.anyInt;
import static org.mockito.Mockito.atLeastOnce;
import static org.mockito.Mockito.clearInvocations;
import static org.mockito.Mockito.doAnswer;
import static org.mockito.Mockito.verify;
import static org.mockito.Mockito.verifyNoInteractions;

/**
 * Tests {@link PowellMultiOptimizer}.
 */
@ExtendWith(MockitoExtension.class)
class PowellMultiOptimizerTest {

    /**
     * Minimum number of dimensions.
     */
    private static final int MIN_DIMS = 2;

    /**
     * Maximum number of dimensions.
     */
    private static final int MAX_DIMS = 4;

    /**
     * Minimum value of random evaluation points.
     */
    private static final double MIN_EVAL_POINT = -1e3;

    /**
     * Maximum value of random evaluation points.
     */
    private static final double MAX_EVAL_POINT = 1e3;

    /**
     * Minimum value of random offsets.
     */
    private static final double MIN_OFFSET = -1e3;

    /**
     * Maximum value of random offsets.
     */
    private static final double MAX_OFFSET = 1e3;

    /**
     * Minimum value of random widths.
     */
    private static final double MIN_WIDTH = 1.0;

    /**
     * Maximum value of random widths.
     */
    private static final double MAX_WIDTH = 2.0;

    /**
     * Minimum value of random tolerances.
     */
    private static final double MIN_TOLERANCE = 3e-8;

    /**
     * Maximum value of random tolerances.
     */
    private static final double MAX_TOLERANCE = 3e-6;

    /**
     * Absolute error allowed when comparing function values.
     */
    private static final double ABSOLUTE_ERROR = 1e-6;

    /**
     * Number of times the minimization is repeated.
     */
    private static final int TIMES = 100;

    /**
     * Exponent of each term of the evaluated function.
     */
    private static final double EXPONENT = 2.0;
    /**
     * Seed of the random generators used by these tests, so that they are reproducible.
     */
    private static final long SEED = 2_061_394_087L;

    /**
     * Mocked listener notified on each completed iteration.
     */
    @Mock
    private OnIterationCompletedListener iterationListener;

    /**
     * Function evaluator being minimized.
     */
    private final MultiDimensionFunctionEvaluatorListener listener = this::evaluate;

    /**
     * Number of dimensions of the evaluated function.
     */
    private int ndims;

    /**
     * Location of the minimum of the evaluated function.
     */
    private double[] minimum;

    /**
     * Widths of the evaluated function.
     */
    private double[] width;

    /**
     * Offset of the evaluated function.
     */
    private double offset;

    /**
     * Checks the default constructor.
     *
     * @throws NotAvailableException if a value is unexpectedly not available.
     */
    @Test
    void constructor_whenNoArguments_setsDefaultValues() throws NotAvailableException {
        final var optimizer = new PowellMultiOptimizer();

        assertNotNull(optimizer);

        assertThrows(NotAvailableException.class, optimizer::getDirections);
        assertFalse(optimizer.areDirectionsAvailable());
        assertThrows(NotAvailableException.class, optimizer::getDirection);
        assertFalse(optimizer.isDirectionAvailable());
        assertFalse(optimizer.isReady());
        assertEquals(PowellMultiOptimizer.DEFAULT_TOLERANCE, optimizer.getTolerance(), 0.0);
        assertFalse(optimizer.isStartPointAvailable());
        assertThrows(NotAvailableException.class, optimizer::getStartPoint);
        assertThrows(NotAvailableException.class, optimizer::getListener);
        assertFalse(optimizer.isListenerAvailable());
        assertFalse(optimizer.isResultAvailable());
        assertThrows(NotAvailableException.class, optimizer::getResult);
        assertThrows(NotAvailableException.class, optimizer::getEvaluationAtResult);
        assertFalse(optimizer.isLocked());
        assertNull(optimizer.getOnIterationCompletedListener());
    }

    /**
     * Checks the constructor with listener and tolerance.
     *
     * @throws NotAvailableException if a value is unexpectedly not available.
     */
    @Test
    void constructor_whenListenerAndTolerance_setsValues() throws NotAvailableException {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        setRandomFunction(randomizer);
        final var tolerance = randomizer.nextDouble(MIN_TOLERANCE, MAX_TOLERANCE);

        final var optimizer = new PowellMultiOptimizer(listener, tolerance);

        assertNotNull(optimizer);

        assertThrows(NotAvailableException.class, optimizer::getDirections);
        assertFalse(optimizer.areDirectionsAvailable());
        assertThrows(NotAvailableException.class, optimizer::getDirection);
        assertFalse(optimizer.isDirectionAvailable());
        assertThrows(NotAvailableException.class, optimizer::getDirection);
        assertFalse(optimizer.isReady());
        assertEquals(tolerance, optimizer.getTolerance(), 0.0);
        assertFalse(optimizer.isStartPointAvailable());
        assertThrows(NotAvailableException.class, optimizer::getStartPoint);
        assertEquals(listener, optimizer.getListener());
        assertTrue(optimizer.isListenerAvailable());
        assertFalse(optimizer.isResultAvailable());
        assertThrows(NotAvailableException.class, optimizer::getResult);
        assertThrows(NotAvailableException.class, optimizer::getEvaluationAtResult);
        assertFalse(optimizer.isLocked());
        assertNull(optimizer.getOnIterationCompletedListener());
    }

    /**
     * Checks that the constructor with listener and tolerance rejects a negative tolerance.
     */
    @Test
    void constructor_whenListenerAndNegativeTolerance_throwsIllegalArgumentException() {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        setRandomFunction(randomizer);
        final var tolerance = randomizer.nextDouble(MIN_TOLERANCE, MAX_TOLERANCE);

        assertThrows(IllegalArgumentException.class, () -> new PowellMultiOptimizer(listener, -tolerance));
    }

    /**
     * Checks the constructor with listener, point, directions and tolerance.
     *
     * @throws WrongSizeException    if the directions matrix cannot be created.
     * @throws NotAvailableException if a value is unexpectedly not available.
     */
    @Test
    void constructor_whenListenerPointDirectionsAndTolerance_setsValues() throws WrongSizeException,
            NotAvailableException {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        setRandomFunction(randomizer);
        final var point = new double[ndims];
        final var setsOfDirections = new Matrix(ndims, ndims);
        randomizer.fill(point, MIN_EVAL_POINT, MAX_EVAL_POINT);
        final var tolerance = randomizer.nextDouble(MIN_TOLERANCE, MAX_TOLERANCE);

        final var optimizer = new PowellMultiOptimizer(listener, point, setsOfDirections, tolerance);

        assertNotNull(optimizer);

        assertEquals(setsOfDirections, optimizer.getDirections());
        assertTrue(optimizer.areDirectionsAvailable());
        assertThrows(NotAvailableException.class, optimizer::getDirection);
        assertFalse(optimizer.isDirectionAvailable());
        assertTrue(optimizer.isReady());
        assertEquals(tolerance, optimizer.getTolerance(), 0.0);
        assertTrue(optimizer.isStartPointAvailable());
        assertArrayEquals(point, optimizer.getStartPoint(), 0.0);
        assertEquals(listener, optimizer.getListener());
        assertTrue(optimizer.isListenerAvailable());
        assertFalse(optimizer.isResultAvailable());
        assertThrows(NotAvailableException.class, optimizer::getResult);
        assertThrows(NotAvailableException.class, optimizer::getEvaluationAtResult);
        assertFalse(optimizer.isLocked());
        assertNull(optimizer.getOnIterationCompletedListener());
    }

    /**
     * Checks that no directions are available by default.
     */
    @Test
    void getDirections_whenDefault_throwsNotAvailableException() {
        final var optimizer = new PowellMultiOptimizer();

        assertThrows(NotAvailableException.class, optimizer::getDirections);
        assertFalse(optimizer.areDirectionsAvailable());
    }

    /**
     * Checks that a point and directions are stored.
     *
     * @throws WrongSizeException    if the directions matrix cannot be created.
     * @throws LockedException       if the optimizer is locked.
     * @throws NotAvailableException if the directions are unexpectedly not available.
     */
    @Test
    void setPointAndDirections_whenValidValues_updatesDirections() throws WrongSizeException, LockedException,
            NotAvailableException {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var nDims = randomizer.nextInt(MIN_DIMS, MAX_DIMS);

        final var directions = new Matrix(nDims, nDims);
        final var point = new double[nDims];
        randomizer.fill(point, MIN_EVAL_POINT, MAX_EVAL_POINT);

        final var optimizer = new PowellMultiOptimizer();
        optimizer.setPointAndDirections(point, directions);

        assertEquals(directions, optimizer.getDirections());
        assertTrue(optimizer.areDirectionsAvailable());
    }

    /**
     * Checks that no direction is available by default.
     */
    @Test
    void getDirection_whenDefault_throwsNotAvailableException() {
        final var optimizer = new PowellMultiOptimizer();

        assertThrows(NotAvailableException.class, optimizer::getDirection);
        assertFalse(optimizer.isDirectionAvailable());
    }

    /**
     * Checks that a start point and direction are stored.
     *
     * @throws LockedException       if the optimizer is locked.
     * @throws NotAvailableException if the direction is unexpectedly not available.
     */
    @Test
    void setStartPointAndDirection_whenValidValues_updatesDirection() throws LockedException,
            NotAvailableException {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var nDims = randomizer.nextInt(MIN_DIMS, MAX_DIMS);

        final var point = new double[nDims];
        randomizer.fill(point, MIN_EVAL_POINT, MAX_EVAL_POINT);

        final var direction = new double[nDims];

        final var optimizer = new PowellMultiOptimizer();
        optimizer.setStartPointAndDirection(point, direction);

        assertArrayEquals(direction, optimizer.getDirection(), 0.0);
        assertTrue(optimizer.isDirectionAvailable());
    }

    /**
     * Checks that an optimizer without listener and start point is not ready.
     */
    @Test
    void isReady_whenNothingSet_returnsFalse() {
        final var optimizer = new PowellMultiOptimizer();

        assertFalse(optimizer.isReady());
    }

    /**
     * Checks that an optimizer with listener but without start point is not ready.
     *
     * @throws LockedException if the optimizer is locked.
     */
    @Test
    void isReady_whenOnlyListenerSet_returnsFalse() throws LockedException {
        final var optimizer = new PowellMultiOptimizer();

        optimizer.setListener(listener);

        assertFalse(optimizer.isReady());
    }

    /**
     * Checks that an optimizer with listener and start point is ready.
     *
     * @throws LockedException if the optimizer is locked.
     */
    @Test
    void isReady_whenListenerAndStartPointSet_returnsTrue() throws LockedException {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var dims = randomizer.nextInt(MIN_DIMS, MAX_DIMS);

        final var point = new double[dims];
        randomizer.fill(point, MIN_EVAL_POINT, MAX_EVAL_POINT);
        final var direction = new double[dims];

        final var optimizer = new PowellMultiOptimizer();
        optimizer.setListener(listener);
        optimizer.setStartPointAndDirection(point, direction);

        assertTrue(optimizer.isReady());
    }

    /**
     * Checks that no iteration listener is set by default.
     */
    @Test
    void getOnIterationCompletedListener_whenDefault_returnsNull() {
        final var optimizer = new PowellMultiOptimizer();

        assertNull(optimizer.getOnIterationCompletedListener());
    }

    /**
     * Checks that the iteration listener is stored.
     *
     * @throws LockedException if the optimizer is locked.
     */
    @Test
    void setOnIterationCompletedListener_whenValidValue_updatesValue() throws LockedException {
        final var optimizer = new PowellMultiOptimizer();

        optimizer.setOnIterationCompletedListener(iterationListener);

        assertSame(iterationListener, optimizer.getOnIterationCompletedListener());
    }

    /**
     * Checks that a valid tolerance is stored.
     *
     * @throws LockedException if the optimizer is locked.
     */
    @Test
    void setTolerance_whenValidValue_updatesValue() throws LockedException {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var tolerance = randomizer.nextDouble(MIN_TOLERANCE, MAX_TOLERANCE);

        final var optimizer = new PowellMultiOptimizer();
        optimizer.setTolerance(tolerance);

        assertEquals(tolerance, optimizer.getTolerance(), 0.0);
    }

    /**
     * Checks that a negative tolerance is rejected.
     */
    @Test
    void setTolerance_whenNegativeValue_throwsIllegalArgumentException() {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var tolerance = randomizer.nextDouble(MIN_TOLERANCE, MAX_TOLERANCE);

        final var optimizer = new PowellMultiOptimizer();

        assertThrows(IllegalArgumentException.class, () -> optimizer.setTolerance(-tolerance));
    }

    /**
     * Checks that no start point is available by default.
     */
    @Test
    void getStartPoint_whenDefault_throwsNotAvailableException() {
        final var optimizer = new PowellMultiOptimizer();

        assertThrows(NotAvailableException.class, optimizer::getStartPoint);
        assertFalse(optimizer.isStartPointAvailable());
    }

    /**
     * Checks that a start point is stored.
     *
     * @throws LockedException       if the optimizer is locked.
     * @throws NotAvailableException if the start point is unexpectedly not available.
     */
    @Test
    void setStartPointAndDirection_whenValidValues_updatesStartPoint() throws LockedException,
            NotAvailableException {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var dims = randomizer.nextInt(MIN_DIMS, MAX_DIMS);

        final var startPoint = new double[dims];
        final var direction = new double[dims];

        final var optimizer = new PowellMultiOptimizer();
        optimizer.setStartPointAndDirection(startPoint, direction);

        assertArrayEquals(startPoint, optimizer.getStartPoint(), 0.0);
        assertTrue(optimizer.isStartPointAvailable());
    }

    /**
     * Checks that no listener is available by default.
     */
    @Test
    void getListener_whenDefault_throwsNotAvailableException() {
        final var optimizer = new PowellMultiOptimizer();

        assertThrows(NotAvailableException.class, optimizer::getListener);
        assertFalse(optimizer.isListenerAvailable());
    }

    /**
     * Checks that a listener is stored.
     *
     * @throws LockedException if the optimizer is locked.
     */
    @Test
    void setListener_whenValidValue_makesListenerAvailable() throws LockedException {
        final var optimizer = new PowellMultiOptimizer();

        optimizer.setListener(listener);

        assertTrue(optimizer.isListenerAvailable());
    }

    /**
     * Checks that a new optimizer is not locked.
     */
    @Test
    void isLocked_whenDefault_returnsFalse() {
        final var optimizer = new PowellMultiOptimizer();

        assertFalse(optimizer.isLocked());
    }

    /**
     * Checks that minimizing finds the minimum and notifies the iteration listener.
     *
     * @throws Throwable if any error occurs.
     */
    @Test
    void minimize_whenReady_findsMinimumAndNotifiesListener() throws Throwable {
        doAnswer(invocation -> {
            assertIterationCompleted(invocation.getArgument(0), invocation.getArgument(1),
                    invocation.getArgument(2));
            return null;
        }).when(iterationListener).onIterationCompleted(any(), anyInt(), any());

        final var randomizer = new UniformRandomizer(new Random(SEED));
        for (var i = 0; i < TIMES; i++) {
            setRandomFunction(randomizer);

            final var point = new double[ndims];
            randomizer.fill(point, MIN_EVAL_POINT, MAX_EVAL_POINT);

            final var startPoint = Arrays.copyOf(point, ndims);

            final var optimizer = new PowellMultiOptimizer();
            optimizer.setListener(listener);
            optimizer.setStartPoint(startPoint);
            optimizer.setOnIterationCompletedListener(iterationListener);

            assertTrue(optimizer.isReady());
            assertFalse(optimizer.isResultAvailable());
            assertFalse(optimizer.isLocked());

            clearInvocations(iterationListener);
            verifyNoInteractions(iterationListener);

            optimizer.minimize();

            assertTrue(optimizer.isReady());
            assertTrue(optimizer.isResultAvailable());
            assertFalse(optimizer.isLocked());

            // get result
            final var result = optimizer.getResult();

            assertTrue(optimizer.isReady());
            assertTrue(optimizer.isResultAvailable());
            assertFalse(optimizer.isLocked());
            verify(iterationListener, atLeastOnce()).onIterationCompleted(any(), anyInt(), any());

            // check correctness of estimated result by comparing the difference of
            // function value at true minimum and the estimated minimum. If both are
            // very similar, then the algorithm will have converged

            // value at estimated result
            final var value1 = listener.evaluate(result);
            // returned value by optimizer (must be equal to value1)
            final var value2 = optimizer.getEvaluationAtResult();
            // value at true minimum
            final var value3 = listener.evaluate(minimum);
            // value at start point
            final var value4 = listener.evaluate(startPoint);

            assertEquals(value1, value2, 0.0);
            assertEquals(value1, value3, ABSOLUTE_ERROR);

            // check that indeed function has been minimized
            assertTrue(value1 <= value4);
        }
    }

    /**
     * Evaluates the function being minimized.
     *
     * @param point point where the function is evaluated.
     * @return function value at the given point.
     */
    private double evaluate(final double[] point) {
        final var dims = Math.min(Math.min(point.length, minimum.length), width.length);

        var value = 1.0;
        for (var i = 0; i < dims; i++) {
            value *= Math.pow(point[i] - minimum[i], EXPONENT) / width[i];
        }

        value += offset;

        return value;
    }

    /**
     * Sets a random function to be minimized.
     *
     * @param randomizer randomizer used to generate values.
     */
    private void setRandomFunction(final UniformRandomizer randomizer) {
        ndims = randomizer.nextInt(MIN_DIMS, MAX_DIMS);
        minimum = new double[ndims];
        width = new double[ndims];
        randomizer.fill(minimum, MIN_EVAL_POINT, MAX_EVAL_POINT);
        randomizer.fill(width, MIN_WIDTH, MAX_WIDTH);
        offset = randomizer.nextDouble(MIN_OFFSET, MAX_OFFSET);
    }

    /**
     * Checks the state of the optimizer when an iteration is completed.
     *
     * @param optimizer     optimizer notifying the iteration.
     * @param iteration     completed iteration.
     * @param maxIterations maximum number of iterations.
     */
    private static void assertIterationCompleted(final Optimizer optimizer, final int iteration,
                                                 final Integer maxIterations) {
        assertNotNull(optimizer);
        assertTrue(optimizer.isLocked());
        assertTrue(iteration >= 0);
        assertNotNull(maxIterations);
        assertTrue(iteration <= maxIterations);
    }
}
