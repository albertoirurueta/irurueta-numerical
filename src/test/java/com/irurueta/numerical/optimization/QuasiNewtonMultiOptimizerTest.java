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

import com.irurueta.numerical.GradientFunctionEvaluatorListener;
import com.irurueta.numerical.LockedException;
import com.irurueta.numerical.MultiDimensionFunctionEvaluatorListener;
import com.irurueta.numerical.NotAvailableException;
import com.irurueta.statistics.UniformRandomizer;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.extension.ExtendWith;
import org.mockito.Mock;
import org.mockito.junit.jupiter.MockitoExtension;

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
import static org.mockito.Mockito.atLeast;
import static org.mockito.Mockito.lenient;
import static org.mockito.Mockito.verify;
import static org.mockito.Mockito.verifyNoInteractions;

/**
 * Tests {@link QuasiNewtonMultiOptimizer}.
 */
@ExtendWith(MockitoExtension.class)
class QuasiNewtonMultiOptimizerTest {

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
     * Absolute error allowed when comparing values.
     */
    private static final double ABSOLUTE_ERROR = 1e-6;

    /**
     * Exponent of each term of the evaluated function.
     */
    private static final double EXPONENT = 2.0;
    /**
     * Seed of the random generators used by these tests, so that they are reproducible.
     */
    private static final long SEED = 6_693_181_142L;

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
     * Gradient evaluator of the function being minimized.
     */
    private final GradientFunctionEvaluatorListener gradientListener = this::evaluateGradient;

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
        final var optimizer = new QuasiNewtonMultiOptimizer();

        assertNotNull(optimizer);

        assertEquals(QuasiNewtonMultiOptimizer.DEFAULT_TOLERANCE, optimizer.getTolerance(), 0.0);
        assertFalse(optimizer.isStartPointAvailable());
        assertEquals(0, optimizer.getIterations());

        assertThrows(NotAvailableException.class, optimizer::getStartPoint);
        assertThrows(NotAvailableException.class, optimizer::getGradientListener);
        assertFalse(optimizer.isGradientListenerAvailable());
        assertThrows(NotAvailableException.class, optimizer::getListener);
        assertFalse(optimizer.isListenerAvailable());
        assertFalse(optimizer.isReady());
        assertFalse(optimizer.isResultAvailable());
        assertThrows(NotAvailableException.class, optimizer::getResult);
        assertThrows(NotAvailableException.class, optimizer::getEvaluationAtResult);
        assertFalse(optimizer.isLocked());
        assertNull(optimizer.getOnIterationCompletedListener());
    }

    /**
     * Checks the constructor with listeners and tolerance.
     *
     * @throws NotAvailableException if a value is unexpectedly not available.
     */
    @Test
    void constructor_whenListenersAndTolerance_setsValues() throws NotAvailableException {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var tolerance = randomizer.nextDouble(MIN_TOLERANCE, MAX_TOLERANCE);

        final var optimizer = new QuasiNewtonMultiOptimizer(listener, gradientListener, tolerance);

        assertNotNull(optimizer);
        assertEquals(tolerance, optimizer.getTolerance(), 0.0);
        assertFalse(optimizer.isStartPointAvailable());
        assertEquals(0, optimizer.getIterations());
        assertThrows(NotAvailableException.class, optimizer::getStartPoint);
        assertEquals(gradientListener, optimizer.getGradientListener());
        assertTrue(optimizer.isGradientListenerAvailable());
        assertEquals(listener, optimizer.getListener());
        assertTrue(optimizer.isListenerAvailable());
        assertFalse(optimizer.isReady());
        assertFalse(optimizer.isResultAvailable());
        assertThrows(NotAvailableException.class, optimizer::getResult);
        assertThrows(NotAvailableException.class, optimizer::getEvaluationAtResult);
        assertFalse(optimizer.isLocked());
        assertNull(optimizer.getOnIterationCompletedListener());
    }

    /**
     * Checks that the constructor with listeners and tolerance rejects a negative tolerance.
     */
    @Test
    void constructor_whenListenersAndNegativeTolerance_throwsIllegalArgumentException() {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var tolerance = randomizer.nextDouble(MIN_TOLERANCE, MAX_TOLERANCE);

        assertThrows(IllegalArgumentException.class, () -> new QuasiNewtonMultiOptimizer(listener, gradientListener,
                -tolerance));
    }

    /**
     * Checks the constructor with listeners, start point and tolerance.
     *
     * @throws NotAvailableException if a value is unexpectedly not available.
     */
    @Test
    void constructor_whenListenersStartPointAndTolerance_setsValues() throws NotAvailableException {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var tolerance = randomizer.nextDouble(MIN_TOLERANCE, MAX_TOLERANCE);
        setRandomFunction(randomizer);
        final var startPoint = new double[ndims];
        randomizer.fill(startPoint, MIN_EVAL_POINT, MAX_EVAL_POINT);

        final var optimizer = new QuasiNewtonMultiOptimizer(listener, gradientListener, startPoint, tolerance);

        assertNotNull(optimizer);
        assertEquals(tolerance, optimizer.getTolerance(), 0.0);
        assertTrue(optimizer.isStartPointAvailable());
        assertArrayEquals(startPoint, optimizer.getStartPoint(), ABSOLUTE_ERROR);
        assertEquals(gradientListener, optimizer.getGradientListener());
        assertTrue(optimizer.isGradientListenerAvailable());
        assertEquals(listener, optimizer.getListener());
        assertTrue(optimizer.isListenerAvailable());
        assertTrue(optimizer.isReady());
        assertFalse(optimizer.isResultAvailable());
        assertEquals(0, optimizer.getIterations());
        assertThrows(NotAvailableException.class, optimizer::getResult);
        assertThrows(NotAvailableException.class, optimizer::getEvaluationAtResult);
        assertFalse(optimizer.isLocked());
        assertNull(optimizer.getOnIterationCompletedListener());
    }

    /**
     * Checks that the constructor with listeners, start point and tolerance rejects a negative tolerance.
     */
    @Test
    void constructor_whenListenersStartPointAndNegativeTolerance_throwsIllegalArgumentException() {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var tolerance = randomizer.nextDouble(MIN_TOLERANCE, MAX_TOLERANCE);
        setRandomFunction(randomizer);
        final var startPoint = new double[ndims];
        randomizer.fill(startPoint, MIN_EVAL_POINT, MAX_EVAL_POINT);

        assertThrows(IllegalArgumentException.class, () -> new QuasiNewtonMultiOptimizer(listener, gradientListener,
                startPoint, -tolerance));
    }

    /**
     * Checks that an optimizer without anything set is not ready.
     */
    @Test
    void isReady_whenNothingSet_returnsFalse() {
        final var optimizer = new QuasiNewtonMultiOptimizer();

        // optimizer will be ready when listener, gradient listener and start
        // point are provided
        assertFalse(optimizer.isReady());
    }

    /**
     * Checks that an optimizer with only the start point is not ready.
     *
     * @throws LockedException if the optimizer is locked.
     */
    @Test
    void isReady_whenOnlyStartPointSet_returnsFalse() throws LockedException {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var nDims = randomizer.nextInt(MIN_DIMS, MAX_DIMS);
        final var startPoint = new double[nDims];

        final var optimizer = new QuasiNewtonMultiOptimizer();
        optimizer.setStartPoint(startPoint);

        assertFalse(optimizer.isReady());
    }

    /**
     * Checks that an optimizer without gradient listener is not ready.
     *
     * @throws LockedException if the optimizer is locked.
     */
    @Test
    void isReady_whenStartPointAndListenerSetWithoutGradientListener_returnsFalse() throws LockedException {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var nDims = randomizer.nextInt(MIN_DIMS, MAX_DIMS);
        final var startPoint = new double[nDims];

        final var optimizer = new QuasiNewtonMultiOptimizer();
        optimizer.setStartPoint(startPoint);
        optimizer.setListener(listener);

        assertFalse(optimizer.isReady());
    }

    /**
     * Checks that an optimizer with start point and both listeners is ready.
     *
     * @throws LockedException if the optimizer is locked.
     */
    @Test
    void isReady_whenStartPointAndListenersSet_returnsTrue() throws LockedException {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var nDims = randomizer.nextInt(MIN_DIMS, MAX_DIMS);
        final var startPoint = new double[nDims];

        final var optimizer = new QuasiNewtonMultiOptimizer();
        optimizer.setStartPoint(startPoint);
        optimizer.setListener(listener);
        optimizer.setGradientListener(gradientListener);

        assertTrue(optimizer.isReady());
    }

    /**
     * Checks the default tolerance.
     */
    @Test
    void getTolerance_whenDefault_returnsDefaultValue() {
        final var optimizer = new QuasiNewtonMultiOptimizer();

        assertEquals(QuasiNewtonMultiOptimizer.DEFAULT_TOLERANCE, optimizer.getTolerance(), 0.0);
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

        final var optimizer = new QuasiNewtonMultiOptimizer();
        optimizer.setTolerance(tolerance);

        assertEquals(tolerance, optimizer.getTolerance(), 0.0);
    }

    /**
     * Checks that no start point is available by default.
     */
    @Test
    void getStartPoint_whenDefault_throwsNotAvailableException() {
        final var optimizer = new QuasiNewtonMultiOptimizer();

        assertFalse(optimizer.isStartPointAvailable());
        assertThrows(NotAvailableException.class, optimizer::getStartPoint);
    }

    /**
     * Checks that a start point is stored, also when it is set more than once.
     *
     * @throws LockedException       if the optimizer is locked.
     * @throws NotAvailableException if the start point is unexpectedly not available.
     */
    @Test
    void setStartPoint_whenValidValue_updatesValue() throws LockedException, NotAvailableException {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var nDims = randomizer.nextInt(MIN_DIMS, MAX_DIMS);
        final var startPoint = new double[nDims];

        final var optimizer = new QuasiNewtonMultiOptimizer();
        optimizer.setStartPoint(startPoint);

        assertTrue(optimizer.isStartPointAvailable());
        assertArrayEquals(optimizer.getStartPoint(), startPoint, ABSOLUTE_ERROR);

        optimizer.setStartPoint(startPoint);

        assertTrue(optimizer.isStartPointAvailable());
        assertArrayEquals(optimizer.getStartPoint(), startPoint, ABSOLUTE_ERROR);
    }

    /**
     * Checks that no gradient listener is available by default.
     */
    @Test
    void getGradientListener_whenDefault_throwsNotAvailableException() {
        final var optimizer = new QuasiNewtonMultiOptimizer();

        assertFalse(optimizer.isGradientListenerAvailable());
        assertThrows(NotAvailableException.class, optimizer::getGradientListener);
    }

    /**
     * Checks that a gradient listener is stored.
     *
     * @throws LockedException       if the optimizer is locked.
     * @throws NotAvailableException if the listener is unexpectedly not available.
     */
    @Test
    void setGradientListener_whenValidValue_updatesValue() throws LockedException, NotAvailableException {
        final var optimizer = new QuasiNewtonMultiOptimizer();

        optimizer.setGradientListener(gradientListener);

        assertTrue(optimizer.isGradientListenerAvailable());
        assertEquals(optimizer.getGradientListener(), gradientListener);
    }

    /**
     * Checks that no listener is available by default.
     */
    @Test
    void getListener_whenDefault_throwsNotAvailableException() {
        final var optimizer = new QuasiNewtonMultiOptimizer();

        assertFalse(optimizer.isListenerAvailable());
        assertThrows(NotAvailableException.class, optimizer::getListener);
    }

    /**
     * Checks that a listener is stored.
     *
     * @throws LockedException       if the optimizer is locked.
     * @throws NotAvailableException if the listener is unexpectedly not available.
     */
    @Test
    void setListener_whenValidValue_updatesValue() throws LockedException, NotAvailableException {
        final var optimizer = new QuasiNewtonMultiOptimizer();

        optimizer.setListener(listener);

        assertTrue(optimizer.isListenerAvailable());
        assertEquals(optimizer.getListener(), listener);
    }

    /**
     * Checks that a new optimizer is not locked.
     */
    @Test
    void isLocked_whenDefault_returnsFalse() {
        final var optimizer = new QuasiNewtonMultiOptimizer();

        assertFalse(optimizer.isLocked());
    }

    /**
     * Checks that no iteration listener is set by default.
     */
    @Test
    void getOnIterationCompletedListener_whenDefault_returnsNull() {
        final var optimizer = new QuasiNewtonMultiOptimizer();

        assertNull(optimizer.getOnIterationCompletedListener());
    }

    /**
     * Checks that the iteration listener is stored.
     *
     * @throws LockedException if the optimizer is locked.
     */
    @Test
    void setOnIterationCompletedListener_whenValidValue_updatesValue() throws LockedException {
        final var optimizer = new QuasiNewtonMultiOptimizer();

        optimizer.setOnIterationCompletedListener(iterationListener);

        assertSame(iterationListener, optimizer.getOnIterationCompletedListener());
    }

    /**
     * Checks that minimizing finds the minimum and notifies the iteration listener, if it is notified at all.
     *
     * @throws Throwable if any error occurs.
     */
    @Test
    void minimize_whenReady_findsMinimumAndNotifiesListener() throws Throwable {
        // this algorithm might converge without completing any iteration
        lenient().doAnswer(invocation -> {
            assertIterationCompleted(invocation.getArgument(0), invocation.getArgument(1),
                    invocation.getArgument(2));
            return null;
        }).when(iterationListener).onIterationCompleted(any(), anyInt(), any());

        final var randomizer = new UniformRandomizer(new Random(SEED));
        setRandomFunction(randomizer);
        final var startPoint = new double[ndims];
        randomizer.fill(startPoint, MIN_EVAL_POINT, MAX_EVAL_POINT);

        final var optimizer = new QuasiNewtonMultiOptimizer(listener, gradientListener, startPoint,
                QuasiNewtonMultiOptimizer.DEFAULT_TOLERANCE);
        optimizer.setOnIterationCompletedListener(iterationListener);

        // check status
        assertTrue(optimizer.isReady());
        assertFalse(optimizer.isLocked());
        assertFalse(optimizer.isResultAvailable());
        assertThrows(NotAvailableException.class, optimizer::getResult);
        assertThrows(NotAvailableException.class, optimizer::getEvaluationAtResult);

        verifyNoInteractions(iterationListener);

        optimizer.minimize();

        // check status
        assertTrue(optimizer.isReady());
        assertFalse(optimizer.isLocked());
        assertTrue(optimizer.isResultAvailable());
        assertTrue(optimizer.getIterations() >= 0);
        verify(iterationListener, atLeast(0)).onIterationCompleted(any(), anyInt(), any());

        // pick result
        final var result = optimizer.getResult();
        final var valueAtResult = optimizer.getEvaluationAtResult();

        // check correctness of result

        // compute function value at true minimum
        final var valueAtMinimum = listener.evaluate(minimum);

        // compare values
        assertNotNull(result);
        assertEquals(valueAtResult, valueAtMinimum, ABSOLUTE_ERROR);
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
     * Evaluates the gradient of the function being minimized.
     *
     * @param params point where the gradient is evaluated.
     * @param result array where the gradient is stored.
     */
    private void evaluateGradient(final double[] params, final double[] result) {
        final var dims = Math.min(Math.min(params.length, minimum.length), width.length);

        for (var j = 0; j < dims; j++) {
            var value = 1.0;
            for (var i = 0; i < dims; i++) {
                if (i != j) {
                    value *= Math.pow(params[i] - minimum[i], EXPONENT) / width[i];
                } else {
                    value *= EXPONENT * (params[i] - minimum[i]) / width[i];
                }
            }

            result[j] = value;
        }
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
