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

import com.irurueta.numerical.InvalidBracketRangeException;
import com.irurueta.numerical.LockedException;
import com.irurueta.numerical.NotAvailableException;
import com.irurueta.numerical.NotReadyException;
import com.irurueta.numerical.SingleDimensionFunctionEvaluatorListener;
import com.irurueta.statistics.UniformRandomizer;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.extension.ExtendWith;
import org.mockito.Mock;
import org.mockito.junit.jupiter.MockitoExtension;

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
import static org.mockito.Mockito.atLeastOnce;
import static org.mockito.Mockito.doAnswer;
import static org.mockito.Mockito.verify;
import static org.mockito.Mockito.verifyNoInteractions;

/**
 * Tests {@link BrentSingleOptimizer}.
 */
@ExtendWith(MockitoExtension.class)
class BrentSingleOptimizerTest {

    /**
     * Minimum value of random evaluation points.
     */
    private static final double MIN_EVAL_POINT = -1e3;

    /**
     * Maximum value of random evaluation points.
     */
    private static final double MAX_EVAL_POINT = 1e3;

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
     * Factor of the minimum used as the closest bracket limit.
     */
    private static final double NEAR_FACTOR = 0.8;

    /**
     * Factor of the minimum used as the middle bracket point.
     */
    private static final double MIDDLE_FACTOR = 1.1;

    /**
     * Factor of the minimum used as the farthest bracket limit.
     */
    private static final double FAR_FACTOR = 1.5;
    /**
     * Seed of the random generators used by these tests, so that they are reproducible.
     */
    private static final long SEED = 5_525_346_397L;

    /**
     * Mocked listener notified on each completed iteration.
     */
    @Mock
    private OnIterationCompletedListener iterationListener;

    /**
     * Function evaluator of the parabola being minimized.
     */
    private final SingleDimensionFunctionEvaluatorListener functionEvaluator = this::evaluate;

    /**
     * Location of the minimum of the evaluated function.
     */
    private double minimum;

    /**
     * Offset of the evaluated function.
     */
    private double offset;

    /**
     * Width of the evaluated function.
     */
    private double width;

    /**
     * Checks the default constructor.
     *
     * @throws NotAvailableException if a value is unexpectedly not available.
     */
    @Test
    void constructor_whenNoArguments_setsDefaultValues() throws NotAvailableException {
        final var optimizer = new BrentSingleOptimizer();

        assertNotNull(optimizer);
        assertEquals(BrentSingleOptimizer.DEFAULT_TOLERANCE, optimizer.getTolerance(), 0.0);
        assertFalse(optimizer.isReady());
        assertTrue(optimizer.isBracketAvailable());
        assertEquals(BracketedSingleOptimizer.DEFAULT_MIN_EVAL_POINT, optimizer.getMinEvaluationPoint(), 0.0);
        assertEquals(BracketedSingleOptimizer.DEFAULT_MIDDLE_EVAL_POINT, optimizer.getMiddleEvaluationPoint(),
                0.0);
        assertEquals(BracketedSingleOptimizer.DEFAULT_MAX_EVAL_POINT, optimizer.getMaxEvaluationPoint(), 0.0);
        assertThrows(NotAvailableException.class, optimizer::getEvaluationAtMin);
        assertThrows(NotAvailableException.class, optimizer::getEvaluationAtMiddle);
        assertThrows(NotAvailableException.class, optimizer::getEvaluationAtMax);
        assertFalse(optimizer.areBracketEvaluationsAvailable());
        assertThrows(NotAvailableException.class, optimizer::getListener);
        assertFalse(optimizer.isListenerAvailable());
        assertFalse(optimizer.isResultAvailable());
        assertThrows(NotAvailableException.class, optimizer::getResult);
        assertThrows(NotAvailableException.class, optimizer::getEvaluationAtResult);
        assertFalse(optimizer.isLocked());
        assertNull(optimizer.getOnIterationCompletedListener());
    }

    /**
     * Checks the constructor with bracket and tolerance.
     *
     * @throws NotAvailableException        if a value is unexpectedly not available.
     * @throws InvalidBracketRangeException if the bracket is invalid.
     */
    @Test
    void constructor_whenBracketAndTolerance_setsValues() throws NotAvailableException, InvalidBracketRangeException {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var minEvalPoint = randomizer.nextDouble(MIN_EVAL_POINT, MAX_EVAL_POINT);
        final var middleEvalPoint = randomizer.nextDouble(minEvalPoint, MAX_EVAL_POINT);
        final var maxEvalPoint = randomizer.nextDouble(middleEvalPoint, MAX_EVAL_POINT);
        final var tolerance = randomizer.nextDouble(MIN_TOLERANCE, MAX_TOLERANCE);

        final var optimizer = new BrentSingleOptimizer(minEvalPoint, middleEvalPoint, maxEvalPoint, tolerance);

        assertNotNull(optimizer);
        assertEquals(tolerance, optimizer.getTolerance(), 0.0);
        assertFalse(optimizer.isReady());
        assertTrue(optimizer.isBracketAvailable());
        assertEquals(minEvalPoint, optimizer.getMinEvaluationPoint(), 0.0);
        assertEquals(middleEvalPoint, optimizer.getMiddleEvaluationPoint(), 0.0);
        assertEquals(maxEvalPoint, optimizer.getMaxEvaluationPoint(), 0.0);
        assertThrows(NotAvailableException.class, optimizer::getEvaluationAtMin);
        assertThrows(NotAvailableException.class, optimizer::getEvaluationAtMiddle);
        assertThrows(NotAvailableException.class, optimizer::getEvaluationAtMax);
        assertFalse(optimizer.areBracketEvaluationsAvailable());
        assertThrows(NotAvailableException.class, optimizer::getListener);
        assertFalse(optimizer.isListenerAvailable());
        assertFalse(optimizer.isResultAvailable());
        assertThrows(NotAvailableException.class, optimizer::getResult);
        assertThrows(NotAvailableException.class, optimizer::getEvaluationAtResult);
        assertFalse(optimizer.isLocked());
        assertNull(optimizer.getOnIterationCompletedListener());
    }

    /**
     * Checks that the constructor with bracket and tolerance rejects invalid brackets.
     */
    @Test
    void constructor_whenBracketAndToleranceAndInvalidBracket_throwsInvalidBracketRangeException() {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var minEvalPoint = randomizer.nextDouble(MIN_EVAL_POINT, MAX_EVAL_POINT);
        final var middleEvalPoint = randomizer.nextDouble(minEvalPoint, MAX_EVAL_POINT);
        final var maxEvalPoint = randomizer.nextDouble(middleEvalPoint, MAX_EVAL_POINT);
        final var tolerance = randomizer.nextDouble(MIN_TOLERANCE, MAX_TOLERANCE);

        assertThrows(InvalidBracketRangeException.class, () -> new BrentSingleOptimizer(maxEvalPoint, middleEvalPoint,
                minEvalPoint, tolerance));
        assertThrows(InvalidBracketRangeException.class, () -> new BrentSingleOptimizer(minEvalPoint, maxEvalPoint,
                middleEvalPoint, tolerance));
        assertThrows(InvalidBracketRangeException.class, () -> new BrentSingleOptimizer(maxEvalPoint, minEvalPoint,
                middleEvalPoint, tolerance));
        assertThrows(InvalidBracketRangeException.class, () -> new BrentSingleOptimizer(middleEvalPoint, minEvalPoint,
                maxEvalPoint, tolerance));
        assertThrows(InvalidBracketRangeException.class, () -> new BrentSingleOptimizer(middleEvalPoint, maxEvalPoint,
                minEvalPoint, tolerance));
    }

    /**
     * Checks that the constructor with bracket and tolerance rejects a negative tolerance.
     */
    @Test
    void constructor_whenBracketAndNegativeTolerance_throwsIllegalArgumentException() {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var minEvalPoint = randomizer.nextDouble(MIN_EVAL_POINT, MAX_EVAL_POINT);
        final var middleEvalPoint = randomizer.nextDouble(minEvalPoint, MAX_EVAL_POINT);
        final var maxEvalPoint = randomizer.nextDouble(middleEvalPoint, MAX_EVAL_POINT);
        final var tolerance = randomizer.nextDouble(MIN_TOLERANCE, MAX_TOLERANCE);

        assertThrows(IllegalArgumentException.class, () -> new BrentSingleOptimizer(minEvalPoint, middleEvalPoint,
                maxEvalPoint, -tolerance));
    }

    /**
     * Checks the constructor with listener, bracket and tolerance.
     *
     * @throws NotAvailableException        if a value is unexpectedly not available.
     * @throws InvalidBracketRangeException if the bracket is invalid.
     */
    @Test
    void constructor_whenListenerBracketAndTolerance_setsValues() throws NotAvailableException,
            InvalidBracketRangeException {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var minEvalPoint = randomizer.nextDouble(MIN_EVAL_POINT, MAX_EVAL_POINT);
        final var middleEvalPoint = randomizer.nextDouble(minEvalPoint, MAX_EVAL_POINT);
        final var maxEvalPoint = randomizer.nextDouble(middleEvalPoint, MAX_EVAL_POINT);
        final var tolerance = randomizer.nextDouble(MIN_TOLERANCE, MAX_TOLERANCE);

        final var optimizer = new BrentSingleOptimizer(functionEvaluator, minEvalPoint, middleEvalPoint,
                maxEvalPoint, tolerance);

        assertNotNull(optimizer);
        assertEquals(tolerance, optimizer.getTolerance(), 0.0);
        assertTrue(optimizer.isReady());
        assertTrue(optimizer.isBracketAvailable());
        assertEquals(minEvalPoint, optimizer.getMinEvaluationPoint(), 0.0);
        assertEquals(middleEvalPoint, optimizer.getMiddleEvaluationPoint(), 0.0);
        assertEquals(maxEvalPoint, optimizer.getMaxEvaluationPoint(), 0.0);
        assertThrows(NotAvailableException.class, optimizer::getEvaluationAtMin);
        assertThrows(NotAvailableException.class, optimizer::getEvaluationAtMiddle);
        assertThrows(NotAvailableException.class, optimizer::getEvaluationAtMax);
        assertFalse(optimizer.areBracketEvaluationsAvailable());
        assertEquals(functionEvaluator, optimizer.getListener());
        assertTrue(optimizer.isListenerAvailable());
        assertFalse(optimizer.isResultAvailable());
        assertThrows(NotAvailableException.class, optimizer::getResult);
        assertThrows(NotAvailableException.class, optimizer::getEvaluationAtResult);
        assertFalse(optimizer.isLocked());
        assertNull(optimizer.getOnIterationCompletedListener());
    }

    /**
     * Checks that the constructor with listener, bracket and tolerance rejects invalid brackets.
     */
    @Test
    void constructor_whenListenerBracketAndToleranceAndInvalidBracket_throwsInvalidBracketRangeException() {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var minEvalPoint = randomizer.nextDouble(MIN_EVAL_POINT, MAX_EVAL_POINT);
        final var middleEvalPoint = randomizer.nextDouble(minEvalPoint, MAX_EVAL_POINT);
        final var maxEvalPoint = randomizer.nextDouble(middleEvalPoint, MAX_EVAL_POINT);
        final var tolerance = randomizer.nextDouble(MIN_TOLERANCE, MAX_TOLERANCE);

        assertThrows(InvalidBracketRangeException.class, () -> new BrentSingleOptimizer(functionEvaluator,
                maxEvalPoint, middleEvalPoint, minEvalPoint, tolerance));
        assertThrows(InvalidBracketRangeException.class, () -> new BrentSingleOptimizer(functionEvaluator,
                minEvalPoint, maxEvalPoint, middleEvalPoint, tolerance));
        assertThrows(InvalidBracketRangeException.class, () -> new BrentSingleOptimizer(functionEvaluator,
                maxEvalPoint, minEvalPoint, middleEvalPoint, tolerance));
        assertThrows(InvalidBracketRangeException.class, () -> new BrentSingleOptimizer(functionEvaluator,
                middleEvalPoint, minEvalPoint, maxEvalPoint, tolerance));
        assertThrows(InvalidBracketRangeException.class, () -> new BrentSingleOptimizer(functionEvaluator,
                middleEvalPoint, maxEvalPoint, minEvalPoint, tolerance));
    }

    /**
     * Checks that the constructor with listener, bracket and tolerance rejects a negative tolerance.
     */
    @Test
    void constructor_whenListenerBracketAndNegativeTolerance_throwsIllegalArgumentException() {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var minEvalPoint = randomizer.nextDouble(MIN_EVAL_POINT, MAX_EVAL_POINT);
        final var middleEvalPoint = randomizer.nextDouble(minEvalPoint, MAX_EVAL_POINT);
        final var maxEvalPoint = randomizer.nextDouble(middleEvalPoint, MAX_EVAL_POINT);
        final var tolerance = randomizer.nextDouble(MIN_TOLERANCE, MAX_TOLERANCE);

        assertThrows(IllegalArgumentException.class, () -> new BrentSingleOptimizer(functionEvaluator,
                minEvalPoint, middleEvalPoint, maxEvalPoint, -tolerance));
    }

    /**
     * Checks the default tolerance.
     */
    @Test
    void getTolerance_whenDefault_returnsDefaultValue() {
        final var optimizer = new BrentSingleOptimizer();

        assertEquals(BrentSingleOptimizer.DEFAULT_TOLERANCE, optimizer.getTolerance(), 0.0);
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

        final var optimizer = new BrentSingleOptimizer();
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

        final var optimizer = new BrentSingleOptimizer();

        assertThrows(IllegalArgumentException.class, () -> optimizer.setTolerance(-tolerance));
    }

    /**
     * Checks the default bracket and its availability.
     *
     * @throws NotAvailableException if the bracket is unexpectedly not available.
     */
    @Test
    void getBracket_whenDefault_returnsDefaultValues() throws NotAvailableException {
        final var optimizer = new BrentSingleOptimizer();

        assertTrue(optimizer.isBracketAvailable());
        assertEquals(BracketedSingleOptimizer.DEFAULT_MIN_EVAL_POINT, optimizer.getMinEvaluationPoint(), 0.0);
        assertEquals(BracketedSingleOptimizer.DEFAULT_MIDDLE_EVAL_POINT, optimizer.getMiddleEvaluationPoint(),
                0.0);
        assertEquals(BracketedSingleOptimizer.DEFAULT_MAX_EVAL_POINT, optimizer.getMaxEvaluationPoint(), 0.0);
    }

    /**
     * Checks that a valid bracket is stored.
     *
     * @throws LockedException              if the optimizer is locked.
     * @throws InvalidBracketRangeException if the bracket is invalid.
     * @throws NotAvailableException        if the bracket is unexpectedly not available.
     */
    @Test
    void setBracket_whenValidBracket_updatesValues() throws LockedException, InvalidBracketRangeException,
            NotAvailableException {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var minEvalPoint = randomizer.nextDouble(MIN_EVAL_POINT, MAX_EVAL_POINT);
        final var middleEvalPoint = randomizer.nextDouble(minEvalPoint, MAX_EVAL_POINT);
        final var maxEvalPoint = randomizer.nextDouble(middleEvalPoint, MAX_EVAL_POINT);

        final var optimizer = new BrentSingleOptimizer();
        optimizer.setBracket(minEvalPoint, middleEvalPoint, maxEvalPoint);

        assertEquals(optimizer.getMinEvaluationPoint(), minEvalPoint, 0.0);
        assertEquals(optimizer.getMiddleEvaluationPoint(), middleEvalPoint, 0.0);
        assertEquals(optimizer.getMaxEvaluationPoint(), maxEvalPoint, 0.0);
    }

    /**
     * Checks that invalid brackets are rejected.
     */
    @Test
    void setBracket_whenInvalidBracket_throwsInvalidBracketRangeException() {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var minEvalPoint = randomizer.nextDouble(MIN_EVAL_POINT, MAX_EVAL_POINT);
        final var middleEvalPoint = randomizer.nextDouble(minEvalPoint, MAX_EVAL_POINT);
        final var maxEvalPoint = randomizer.nextDouble(middleEvalPoint, MAX_EVAL_POINT);

        final var optimizer = new BrentSingleOptimizer();

        assertThrows(InvalidBracketRangeException.class,
                () -> optimizer.setBracket(maxEvalPoint, middleEvalPoint, minEvalPoint));
        assertThrows(InvalidBracketRangeException.class,
                () -> optimizer.setBracket(minEvalPoint, maxEvalPoint, middleEvalPoint));
        assertThrows(InvalidBracketRangeException.class,
                () -> optimizer.setBracket(maxEvalPoint, minEvalPoint, middleEvalPoint));
        assertThrows(InvalidBracketRangeException.class,
                () -> optimizer.setBracket(middleEvalPoint, minEvalPoint, maxEvalPoint));
        assertThrows(InvalidBracketRangeException.class,
                () -> optimizer.setBracket(middleEvalPoint, maxEvalPoint, minEvalPoint));
    }

    /**
     * Checks that bracket evaluations are not available until computed.
     *
     * @throws InvalidBracketRangeException if the bracket is invalid.
     */
    @Test
    void getEvaluationAtBracket_whenNotEvaluated_throwsNotAvailableException() throws InvalidBracketRangeException {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var minEvalPoint = randomizer.nextDouble(MIN_EVAL_POINT, MAX_EVAL_POINT);
        final var middleEvalPoint = randomizer.nextDouble(minEvalPoint, MAX_EVAL_POINT);
        final var maxEvalPoint = randomizer.nextDouble(middleEvalPoint, MAX_EVAL_POINT);

        final var optimizer = new BrentSingleOptimizer(functionEvaluator, minEvalPoint, middleEvalPoint,
                maxEvalPoint, BrentSingleOptimizer.DEFAULT_TOLERANCE);

        assertThrows(NotAvailableException.class, optimizer::getEvaluationAtMin);
        assertThrows(NotAvailableException.class, optimizer::getEvaluationAtMiddle);
        assertThrows(NotAvailableException.class, optimizer::getEvaluationAtMax);
        assertFalse(optimizer.areBracketEvaluationsAvailable());
    }

    /**
     * Checks that evaluating the bracket makes its evaluations available.
     *
     * @throws Throwable if any error occurs.
     */
    @Test
    void evaluateBracket_whenBracketSet_makesEvaluationsAvailable() throws Throwable {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        setRandomFunction(randomizer);

        final var minEvalPoint = randomizer.nextDouble(MIN_EVAL_POINT, MAX_EVAL_POINT);
        final var middleEvalPoint = randomizer.nextDouble(minEvalPoint, MAX_EVAL_POINT);
        final var maxEvalPoint = randomizer.nextDouble(middleEvalPoint, MAX_EVAL_POINT);

        final var optimizer = new BrentSingleOptimizer(functionEvaluator, minEvalPoint, middleEvalPoint,
                maxEvalPoint, BrentSingleOptimizer.DEFAULT_TOLERANCE);

        optimizer.evaluateBracket();

        assertTrue(optimizer.areBracketEvaluationsAvailable());
        assertEquals(optimizer.getEvaluationAtMin(), evaluate(minEvalPoint), 0.0);
        assertEquals(optimizer.getEvaluationAtMiddle(), evaluate(middleEvalPoint), 0.0);
        assertEquals(optimizer.getEvaluationAtMax(), evaluate(maxEvalPoint), 0.0);
    }

    /**
     * Checks that computing the bracket surrounds the real minimum.
     *
     * @throws LockedException       if the optimizer is locked.
     * @throws NotReadyException     if the optimizer is not ready.
     * @throws OptimizationException if the bracket cannot be computed.
     * @throws NotAvailableException if a value is unexpectedly not available.
     */
    @Test
    void computeBracket_whenListenerSet_surroundsMinimum() throws LockedException, NotReadyException,
            OptimizationException, NotAvailableException {
        setRandomFunction(new UniformRandomizer(new Random(SEED)));

        final var optimizer = new BrentSingleOptimizer();
        optimizer.setListener(functionEvaluator);

        assertTrue(optimizer.isBracketAvailable());
        assertFalse(optimizer.areBracketEvaluationsAvailable());

        optimizer.computeBracket();

        assertTrue(optimizer.isBracketAvailable());
        assertTrue(optimizer.areBracketEvaluationsAvailable());

        // after computing bracket we can only ensure that ax < bx < cx and also
        // that fa > fb and fc > fb
        assertTrue(optimizer.getMinEvaluationPoint() <= optimizer.getMiddleEvaluationPoint());
        assertTrue(optimizer.getMiddleEvaluationPoint() <= optimizer.getMaxEvaluationPoint());
        assertTrue(optimizer.getEvaluationAtMin() >= optimizer.getEvaluationAtMiddle());
        assertTrue(optimizer.getEvaluationAtMax() >= optimizer.getEvaluationAtMiddle());

        // also bracket limits must surround the real minimum location, that is
        // ax < minimum and cx > minimum
        assertTrue(optimizer.getMinEvaluationPoint() <= minimum);
        assertTrue(optimizer.getMaxEvaluationPoint() >= minimum);
    }

    /**
     * Checks that no listener is available by default.
     */
    @Test
    void getListener_whenDefault_throwsNotAvailableException() {
        final var optimizer = new BrentSingleOptimizer();

        assertFalse(optimizer.isListenerAvailable());
        assertThrows(NotAvailableException.class, optimizer::getListener);
        assertFalse(optimizer.isReady());
    }

    /**
     * Checks that a listener is stored and makes the optimizer ready.
     *
     * @throws LockedException       if the optimizer is locked.
     * @throws NotAvailableException if the listener is unexpectedly not available.
     */
    @Test
    void setListener_whenValidValue_updatesValueAndMakesOptimizerReady() throws LockedException,
            NotAvailableException {
        final var optimizer = new BrentSingleOptimizer();

        optimizer.setListener(functionEvaluator);

        assertTrue(optimizer.isListenerAvailable());
        assertEquals(optimizer.getListener(), functionEvaluator);
        assertTrue(optimizer.isReady());
    }

    /**
     * Checks that a new optimizer is not locked.
     */
    @Test
    void isLocked_whenDefault_returnsFalse() {
        final var optimizer = new BrentSingleOptimizer();

        assertFalse(optimizer.isLocked());
    }

    /**
     * Checks that an optimizer without listener is not ready.
     */
    @Test
    void isReady_whenNoListener_returnsFalse() {
        final var optimizer = new BrentSingleOptimizer();

        assertFalse(optimizer.isReady());
    }

    /**
     * Checks that an optimizer with listener is ready.
     *
     * @throws LockedException if the optimizer is locked.
     */
    @Test
    void isReady_whenListenerSet_returnsTrue() throws LockedException {
        final var optimizer = new BrentSingleOptimizer();

        optimizer.setListener(functionEvaluator);

        assertTrue(optimizer.isReady());
    }

    /**
     * Checks that no iteration listener is set by default.
     */
    @Test
    void getOnIterationCompletedListener_whenDefault_returnsNull() {
        final var optimizer = new BrentSingleOptimizer();

        assertNull(optimizer.getOnIterationCompletedListener());
    }

    /**
     * Checks that the iteration listener is stored.
     *
     * @throws LockedException if the optimizer is locked.
     */
    @Test
    void setOnIterationCompletedListener_whenValidValue_updatesValue() throws LockedException {
        final var optimizer = new BrentSingleOptimizer();

        optimizer.setOnIterationCompletedListener(iterationListener);

        assertSame(iterationListener, optimizer.getOnIterationCompletedListener());
    }

    /**
     * Checks that minimizing finds the minimum and notifies the iteration listener.
     *
     * @throws Throwable if any error occurs.
     */
    @Test
    void minimize_whenBracketSet_findsMinimumAndNotifiesListener() throws Throwable {
        setRandomFunction(new UniformRandomizer(new Random(SEED)));
        doAnswer(invocation -> {
            assertIterationCompleted(invocation.getArgument(0), invocation.getArgument(1),
                    invocation.getArgument(2));
            return null;
        }).when(iterationListener).onIterationCompleted(any(), anyInt(), any());

        final var optimizer = new BrentSingleOptimizer();
        optimizer.setListener(functionEvaluator);
        optimizer.setOnIterationCompletedListener(iterationListener);

        assertFalse(optimizer.isResultAvailable());
        assertThrows(NotAvailableException.class, optimizer::getResult);

        if (minimum > 0.0) {
            optimizer.setBracket(NEAR_FACTOR * minimum, MIDDLE_FACTOR * minimum, FAR_FACTOR * minimum);
        } else {
            optimizer.setBracket(FAR_FACTOR * minimum, MIDDLE_FACTOR * minimum, NEAR_FACTOR * minimum);
        }

        verifyNoInteractions(iterationListener);

        optimizer.minimize();

        assertTrue(optimizer.isResultAvailable());
        assertEquals(optimizer.getResult(), minimum, optimizer.getTolerance());
        assertEquals(optimizer.getEvaluationAtResult(), evaluate(optimizer.getResult()), 0.0);
        verify(iterationListener, atLeastOnce()).onIterationCompleted(any(), anyInt(), any());
    }

    /**
     * Evaluates the parabola being minimized.
     *
     * @param point point where the function is evaluated.
     * @return function value at the given point.
     */
    private double evaluate(final double point) {
        return (point - minimum) * (point - minimum) / width + offset;
    }

    /**
     * Sets a random parabola to be minimized.
     *
     * @param randomizer randomizer used to generate values.
     */
    private void setRandomFunction(final UniformRandomizer randomizer) {
        minimum = randomizer.nextDouble(MIN_EVAL_POINT, MAX_EVAL_POINT);
        offset = randomizer.nextDouble(MIN_OFFSET, MAX_OFFSET);
        width = randomizer.nextDouble(MIN_WIDTH, MAX_WIDTH);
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
