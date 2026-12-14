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
import static org.mockito.Mockito.clearInvocations;
import static org.mockito.Mockito.lenient;
import static org.mockito.Mockito.verify;
import static org.mockito.Mockito.verifyNoInteractions;

/**
 * Tests {@link SimplexMultiOptimizer}.
 */
@ExtendWith(MockitoExtension.class)
class SimplexMultiOptimizerTest {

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
    private static final double MIN_EVAL_POINT = -10.0;

    /**
     * Maximum value of random evaluation points.
     */
    private static final double MAX_EVAL_POINT = 10.0;

    /**
     * Minimum value of random tolerances.
     */
    private static final double MIN_TOLERANCE = 3e-8;

    /**
     * Maximum value of random tolerances.
     */
    private static final double MAX_TOLERANCE = 1e-5;

    /**
     * Minimum value of random offsets.
     */
    private static final double MIN_OFFSET = -10.0;

    /**
     * Maximum value of random offsets.
     */
    private static final double MAX_OFFSET = 10.0;

    /**
     * Minimum value of random widths.
     */
    private static final double MIN_WIDTH = 1.0;

    /**
     * Maximum value of random widths.
     */
    private static final double MAX_WIDTH = 2.0;

    /**
     * Minimum value of random deltas.
     */
    private static final double MIN_DELTA = -1.0;

    /**
     * Maximum value of random deltas.
     */
    private static final double MAX_DELTA = 1.0;

    /**
     * Absolute error allowed when comparing function values.
     */
    private static final double ABSOLUTE_ERROR = 1e-4;

    /**
     * Number of times the minimization is repeated.
     */
    private static final int TIMES = 100;

    /**
     * Exponent of each term of the evaluated function.
     */
    private static final double EXPONENT = 2.0;

    /**
     * Factor applied to the delta bounds when generating the initial simplex delta in the minimization.
     */
    private static final double DELTA_FACTOR = 2.0;
    /**
     * Seed of the random generators used by these tests, so that they are reproducible.
     */
    private static final long SEED = 7_434_484_549L;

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
        final var optimizer = new SimplexMultiOptimizer();

        assertNotNull(optimizer);

        assertThrows(NotAvailableException.class, optimizer::getSimplex);
        assertFalse(optimizer.isSimplexAvailable());
        assertThrows(NotAvailableException.class, optimizer::getEvaluationsAtSimplex);
        assertFalse(optimizer.areFunctionEvaluationsAvailable());
        assertEquals(SimplexMultiOptimizer.DEFAULT_TOLERANCE, optimizer.getTolerance(), 0.0);
        assertFalse(optimizer.isReady());
        assertThrows(NotAvailableException.class, optimizer::getListener);
        assertFalse(optimizer.isListenerAvailable());
        assertFalse(optimizer.isResultAvailable());
        assertThrows(NotAvailableException.class, optimizer::getResult);
        assertThrows(NotAvailableException.class, optimizer::getEvaluationAtResult);
        assertFalse(optimizer.isLocked());
        assertNull(optimizer.getOnIterationCompletedListener());
    }

    /**
     * Checks the constructor with listener, start point, delta and tolerance.
     *
     * @throws NotAvailableException if a value is unexpectedly not available.
     */
    @Test
    void constructor_whenListenerStartPointDeltaAndTolerance_setsValues() throws NotAvailableException {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var tolerance = randomizer.nextDouble(MIN_TOLERANCE, MAX_TOLERANCE);
        ndims = randomizer.nextInt(MIN_DIMS, MAX_DIMS);
        final var startPoint = new double[ndims];
        randomizer.fill(startPoint, MIN_EVAL_POINT, MAX_EVAL_POINT);
        final var delta = randomizer.nextDouble(MIN_DELTA, MAX_DELTA);

        final var optimizer = new SimplexMultiOptimizer(listener, startPoint, delta, tolerance);

        assertNotNull(optimizer);

        assertNotNull(optimizer.getSimplex());
        assertTrue(optimizer.isSimplexAvailable());
        assertThrows(NotAvailableException.class, optimizer::getEvaluationsAtSimplex);
        assertFalse(optimizer.areFunctionEvaluationsAvailable());
        assertEquals(tolerance, optimizer.getTolerance(), 0.0);
        assertTrue(optimizer.isReady());
        assertEquals(listener, optimizer.getListener());
        assertTrue(optimizer.isListenerAvailable());
        assertFalse(optimizer.isResultAvailable());
        assertThrows(NotAvailableException.class, optimizer::getResult);
        assertThrows(NotAvailableException.class, optimizer::getEvaluationAtResult);
        assertFalse(optimizer.isLocked());
        assertNull(optimizer.getOnIterationCompletedListener());
    }

    /**
     * Checks that the constructor with a single delta rejects a negative tolerance.
     */
    @Test
    void constructor_whenListenerStartPointDeltaAndNegativeTolerance_throwsIllegalArgumentException() {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var tolerance = randomizer.nextDouble(MIN_TOLERANCE, MAX_TOLERANCE);
        ndims = randomizer.nextInt(MIN_DIMS, MAX_DIMS);
        final var startPoint = new double[ndims];
        randomizer.fill(startPoint, MIN_EVAL_POINT, MAX_EVAL_POINT);
        final var delta = randomizer.nextDouble(MIN_DELTA, MAX_DELTA);

        assertThrows(IllegalArgumentException.class, () -> new SimplexMultiOptimizer(listener, startPoint, delta,
                -tolerance));
    }

    /**
     * Checks the constructor with listener, start point, deltas and tolerance.
     *
     * @throws NotAvailableException if a value is unexpectedly not available.
     */
    @Test
    void constructor_whenListenerStartPointDeltasAndTolerance_setsValues() throws NotAvailableException {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var tolerance = randomizer.nextDouble(MIN_TOLERANCE, MAX_TOLERANCE);
        ndims = randomizer.nextInt(MIN_DIMS, MAX_DIMS);
        final var startPoint = new double[ndims];
        randomizer.fill(startPoint, MIN_EVAL_POINT, MAX_EVAL_POINT);
        final var deltas = new double[ndims];
        randomizer.fill(deltas, MIN_DELTA, MAX_DELTA);

        final var optimizer = new SimplexMultiOptimizer(listener, startPoint, deltas, tolerance);

        assertNotNull(optimizer);

        assertNotNull(optimizer.getSimplex());
        assertTrue(optimizer.isSimplexAvailable());
        assertThrows(NotAvailableException.class, optimizer::getEvaluationsAtSimplex);
        assertFalse(optimizer.areFunctionEvaluationsAvailable());
        assertEquals(tolerance, optimizer.getTolerance(), 0.0);
        assertTrue(optimizer.isReady());
        assertEquals(listener, optimizer.getListener());
        assertTrue(optimizer.isListenerAvailable());
        assertFalse(optimizer.isResultAvailable());
        assertThrows(NotAvailableException.class, optimizer::getResult);
        assertThrows(NotAvailableException.class, optimizer::getEvaluationAtResult);
        assertFalse(optimizer.isLocked());
        assertNull(optimizer.getOnIterationCompletedListener());
    }

    /**
     * Checks that the constructor with deltas rejects a negative tolerance.
     */
    @Test
    void constructor_whenListenerStartPointDeltasAndNegativeTolerance_throwsIllegalArgumentException() {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var tolerance = randomizer.nextDouble(MIN_TOLERANCE, MAX_TOLERANCE);
        ndims = randomizer.nextInt(MIN_DIMS, MAX_DIMS);
        final var startPoint = new double[ndims];
        randomizer.fill(startPoint, MIN_EVAL_POINT, MAX_EVAL_POINT);
        final var deltas = new double[ndims];
        randomizer.fill(deltas, MIN_DELTA, MAX_DELTA);

        assertThrows(IllegalArgumentException.class, () -> new SimplexMultiOptimizer(listener, startPoint, deltas,
                -tolerance));
    }

    /**
     * Checks that the constructor with deltas rejects deltas of the wrong size.
     */
    @Test
    void constructor_whenListenerStartPointAndBadDeltas_throwsIllegalArgumentException() {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var tolerance = randomizer.nextDouble(MIN_TOLERANCE, MAX_TOLERANCE);
        ndims = randomizer.nextInt(MIN_DIMS, MAX_DIMS);
        final var startPoint = new double[ndims];
        randomizer.fill(startPoint, MIN_EVAL_POINT, MAX_EVAL_POINT);
        final var badDeltas = new double[ndims + 1];

        assertThrows(IllegalArgumentException.class, () -> new SimplexMultiOptimizer(listener, startPoint,
                badDeltas, tolerance));
    }

    /**
     * Checks the constructor with listener, simplex and tolerance.
     *
     * @throws NotAvailableException if a value is unexpectedly not available.
     * @throws WrongSizeException    if the simplex cannot be created.
     */
    @Test
    void constructor_whenListenerSimplexAndTolerance_setsValues() throws NotAvailableException,
            WrongSizeException {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var tolerance = randomizer.nextDouble(MIN_TOLERANCE, MAX_TOLERANCE);
        ndims = randomizer.nextInt(MIN_DIMS, MAX_DIMS);
        final var simplex = Matrix.createWithUniformRandomValues(ndims + 1, ndims, MIN_EVAL_POINT,
                MAX_EVAL_POINT);

        final var optimizer = new SimplexMultiOptimizer(listener, simplex, tolerance);

        assertNotNull(optimizer);

        assertEquals(optimizer.getSimplex(), simplex);
        assertTrue(optimizer.isSimplexAvailable());
        assertThrows(NotAvailableException.class, optimizer::getEvaluationsAtSimplex);
        assertFalse(optimizer.areFunctionEvaluationsAvailable());
        assertEquals(tolerance, optimizer.getTolerance(), 0.0);
        assertTrue(optimizer.isReady());
        assertEquals(listener, optimizer.getListener());
        assertTrue(optimizer.isListenerAvailable());
        assertFalse(optimizer.isResultAvailable());
        assertThrows(NotAvailableException.class, optimizer::getResult);
        assertThrows(NotAvailableException.class, optimizer::getEvaluationAtResult);
        assertFalse(optimizer.isLocked());
        assertNull(optimizer.getOnIterationCompletedListener());
    }

    /**
     * Checks that the constructor with simplex rejects a negative tolerance.
     *
     * @throws WrongSizeException if the simplex cannot be created.
     */
    @Test
    void constructor_whenListenerSimplexAndNegativeTolerance_throwsIllegalArgumentException()
            throws WrongSizeException {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var tolerance = randomizer.nextDouble(MIN_TOLERANCE, MAX_TOLERANCE);
        ndims = randomizer.nextInt(MIN_DIMS, MAX_DIMS);
        final var simplex = Matrix.createWithUniformRandomValues(ndims + 1, ndims, MIN_EVAL_POINT,
                MAX_EVAL_POINT);

        assertThrows(IllegalArgumentException.class, () -> new SimplexMultiOptimizer(listener, simplex,
                -tolerance));
    }

    /**
     * Checks that no simplex is available by default.
     */
    @Test
    void getSimplex_whenDefault_throwsNotAvailableException() {
        final var optimizer = new SimplexMultiOptimizer();

        assertThrows(NotAvailableException.class, optimizer::getSimplex);
        assertFalse(optimizer.isSimplexAvailable());
    }

    /**
     * Checks that a simplex is created from a start point and a delta.
     *
     * @throws LockedException       if the optimizer is locked.
     * @throws NotAvailableException if the simplex is unexpectedly not available.
     */
    @Test
    void setSimplex_whenStartPointAndDelta_createsSimplex() throws LockedException, NotAvailableException {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        ndims = randomizer.nextInt(MIN_DIMS, MAX_DIMS);
        final var startPoint = new double[ndims];
        randomizer.fill(startPoint, MIN_EVAL_POINT, MAX_EVAL_POINT);
        final var delta = randomizer.nextDouble(MIN_DELTA, MAX_DELTA);

        final var optimizer = new SimplexMultiOptimizer();
        optimizer.setSimplex(startPoint, delta);

        assertNotNull(optimizer.getSimplex());
        assertTrue(optimizer.isSimplexAvailable());
    }

    /**
     * Checks that a simplex is created from a start point and deltas.
     *
     * @throws LockedException       if the optimizer is locked.
     * @throws NotAvailableException if the simplex is unexpectedly not available.
     */
    @Test
    void setSimplex_whenStartPointAndDeltas_createsSimplex() throws LockedException, NotAvailableException {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        ndims = randomizer.nextInt(MIN_DIMS, MAX_DIMS);
        final var startPoint = new double[ndims];
        randomizer.fill(startPoint, MIN_EVAL_POINT, MAX_EVAL_POINT);
        final var deltas = new double[ndims];
        randomizer.fill(deltas, MIN_DELTA, MAX_DELTA);

        final var optimizer = new SimplexMultiOptimizer();
        optimizer.setSimplex(startPoint, deltas);

        assertNotNull(optimizer.getSimplex());
        assertTrue(optimizer.isSimplexAvailable());
    }

    /**
     * Checks that deltas of the wrong size are rejected.
     */
    @Test
    void setSimplex_whenBadDeltas_throwsIllegalArgumentException() {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        ndims = randomizer.nextInt(MIN_DIMS, MAX_DIMS);
        final var startPoint = new double[ndims];
        randomizer.fill(startPoint, MIN_EVAL_POINT, MAX_EVAL_POINT);
        final var badDeltas = new double[ndims + 1];

        final var optimizer = new SimplexMultiOptimizer();

        assertThrows(IllegalArgumentException.class, () -> optimizer.setSimplex(startPoint, badDeltas));
    }

    /**
     * Checks that a simplex matrix is stored.
     *
     * @throws LockedException       if the optimizer is locked.
     * @throws NotAvailableException if the simplex is unexpectedly not available.
     * @throws WrongSizeException    if the simplex cannot be created.
     */
    @Test
    void setSimplex_whenMatrix_updatesValue() throws LockedException, NotAvailableException, WrongSizeException {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        ndims = randomizer.nextInt(MIN_DIMS, MAX_DIMS);
        final var simplex = Matrix.createWithUniformRandomValues(ndims + 1, ndims, MIN_EVAL_POINT,
                MAX_EVAL_POINT);

        final var optimizer = new SimplexMultiOptimizer();
        optimizer.setSimplex(simplex);

        assertEquals(simplex, optimizer.getSimplex());
        assertTrue(optimizer.isSimplexAvailable());
    }

    /**
     * Checks the default tolerance.
     */
    @Test
    void getTolerance_whenDefault_returnsDefaultValue() {
        final var optimizer = new SimplexMultiOptimizer();

        assertEquals(SimplexMultiOptimizer.DEFAULT_TOLERANCE, optimizer.getTolerance(), 0.0);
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

        final var optimizer = new SimplexMultiOptimizer();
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

        final var optimizer = new SimplexMultiOptimizer();

        assertThrows(IllegalArgumentException.class, () -> optimizer.setTolerance(-tolerance));
    }

    /**
     * Checks that an optimizer without anything set is not ready.
     */
    @Test
    void isReady_whenNothingSet_returnsFalse() {
        final var optimizer = new SimplexMultiOptimizer();

        assertFalse(optimizer.isReady());
    }

    /**
     * Checks that an optimizer with only the listener is not ready.
     *
     * @throws LockedException if the optimizer is locked.
     */
    @Test
    void isReady_whenOnlyListenerSet_returnsFalse() throws LockedException {
        final var optimizer = new SimplexMultiOptimizer();

        optimizer.setListener(listener);

        assertFalse(optimizer.isReady());
    }

    /**
     * Checks that an optimizer with listener and simplex is ready.
     *
     * @throws LockedException    if the optimizer is locked.
     * @throws WrongSizeException if the simplex cannot be created.
     */
    @Test
    void isReady_whenListenerAndSimplexSet_returnsTrue() throws LockedException, WrongSizeException {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        ndims = randomizer.nextInt(MIN_DIMS, MAX_DIMS);
        final var simplex = Matrix.createWithUniformRandomValues(ndims + 1, ndims, MIN_EVAL_POINT,
                MAX_EVAL_POINT);

        final var optimizer = new SimplexMultiOptimizer();
        optimizer.setListener(listener);
        optimizer.setSimplex(simplex);

        // now optimizer is ready
        assertTrue(optimizer.isReady());
    }

    /**
     * Checks that no iteration listener is set by default.
     */
    @Test
    void getOnIterationCompletedListener_whenDefault_returnsNull() {
        final var optimizer = new SimplexMultiOptimizer();

        assertNull(optimizer.getOnIterationCompletedListener());
    }

    /**
     * Checks that the iteration listener is stored.
     *
     * @throws LockedException if the optimizer is locked.
     */
    @Test
    void setOnIterationCompletedListener_whenValidValue_updatesValue() throws LockedException {
        final var optimizer = new SimplexMultiOptimizer();

        optimizer.setOnIterationCompletedListener(iterationListener);

        assertSame(iterationListener, optimizer.getOnIterationCompletedListener());
    }

    /**
     * Checks that no listener is available by default.
     */
    @Test
    void getListener_whenDefault_throwsNotAvailableException() {
        final var optimizer = new SimplexMultiOptimizer();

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
        final var optimizer = new SimplexMultiOptimizer();

        optimizer.setListener(listener);

        assertTrue(optimizer.isListenerAvailable());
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
        for (var t = 0; t < TIMES; t++) {
            ndims = randomizer.nextInt(MIN_DIMS, MAX_DIMS);

            minimum = new double[ndims];
            randomizer.fill(minimum, MIN_EVAL_POINT, MAX_EVAL_POINT);
            width = new double[ndims];
            randomizer.fill(width, MIN_WIDTH, MAX_WIDTH);
            offset = randomizer.nextDouble(MIN_OFFSET, MAX_OFFSET);

            final var startPoint = Arrays.copyOf(minimum, ndims);
            // add some noise to start point
            for (var i = 0; i < ndims; i++) {
                startPoint[i] += randomizer.nextDouble(MIN_DELTA, MAX_DELTA);
            }

            final var delta = randomizer.nextDouble(DELTA_FACTOR * MIN_DELTA, DELTA_FACTOR * MAX_DELTA);

            final var optimizer = new SimplexMultiOptimizer(listener, startPoint, delta,
                    SimplexMultiOptimizer.DEFAULT_TOLERANCE);
            optimizer.setOnIterationCompletedListener(iterationListener);

            assertFalse(optimizer.isLocked());
            assertTrue(optimizer.isReady());
            assertFalse(optimizer.isResultAvailable());
            assertTrue(optimizer.isListenerAvailable());
            assertTrue(optimizer.isSimplexAvailable());
            assertFalse(optimizer.areFunctionEvaluationsAvailable());
            assertThrows(NotAvailableException.class, optimizer::getEvaluationAtResult);
            assertThrows(NotAvailableException.class, optimizer::getResult);

            clearInvocations(iterationListener);
            verifyNoInteractions(iterationListener);

            // optimize
            optimizer.minimize();

            // check correctness
            assertFalse(optimizer.isLocked());
            assertTrue(optimizer.isReady());
            assertTrue(optimizer.isResultAvailable());
            assertTrue(optimizer.isListenerAvailable());
            assertTrue(optimizer.isSimplexAvailable());
            assertTrue(optimizer.areFunctionEvaluationsAvailable());
            verify(iterationListener, atLeast(0)).onIterationCompleted(any(), anyInt(), any());

            final var evaluationsAtSimplex = optimizer.getEvaluationsAtSimplex();
            final var evaluationAtResult = optimizer.getEvaluationAtResult();

            final var result = optimizer.getResult();

            // check correctness

            // check that obtained function value is close to that on the true
            // minimum
            final var evaluationAtMinimum = evaluate(minimum);

            assertEquals(evaluationAtResult, evaluationAtMinimum, ABSOLUTE_ERROR);

            assertNotNull(evaluationsAtSimplex);
            assertNotNull(result);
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
