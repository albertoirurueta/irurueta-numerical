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
 * Tests {@link DerivativeBrentSingleOptimizer}.
 */
@ExtendWith(MockitoExtension.class)
class DerivativeBrentSingleOptimizerTest {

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
    private static final long SEED = 1_979_269_366L;

    /**
     * Mocked listener notified on each completed iteration.
     */
    @Mock
    private OnIterationCompletedListener iterationListener;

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
     * Function evaluator of the parabola being minimized.
     */
    private final SingleDimensionFunctionEvaluatorListener listener =
            point -> (point - minimum) * (point - minimum) / width + offset;

    /**
     * Function evaluator of the derivative of the parabola being minimized.
     */
    private final SingleDimensionFunctionEvaluatorListener derivativeListener =
            point -> 2.0 / width * (point - minimum);

    /**
     * Checks the default constructor.
     *
     * @throws NotAvailableException if a value is unexpectedly not available.
     */
    @Test
    void constructor_whenNoArguments_setsDefaultValues() throws NotAvailableException {
        final var optimizer = new DerivativeBrentSingleOptimizer();

        assertNotNull(optimizer);
        assertEquals(DerivativeBrentSingleOptimizer.DEFAULT_TOLERANCE, optimizer.getTolerance(), 0.0);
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
        assertThrows(NotAvailableException.class, optimizer::getListener);
        assertFalse(optimizer.isListenerAvailable());
        assertNull(optimizer.getOnIterationCompletedListener());
    }

    /**
     * Checks the constructor with listeners, bracket and tolerance.
     *
     * @throws NotAvailableException        if a value is unexpectedly not available.
     * @throws InvalidBracketRangeException if the bracket is invalid.
     */
    @Test
    void constructor_whenListenersBracketAndTolerance_setsValues() throws NotAvailableException,
            InvalidBracketRangeException {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var minEvalPoint = randomizer.nextDouble(MIN_EVAL_POINT, MAX_EVAL_POINT);
        final var middleEvalPoint = randomizer.nextDouble(minEvalPoint, MAX_EVAL_POINT);
        final var maxEvalPoint = randomizer.nextDouble(middleEvalPoint, MAX_EVAL_POINT);
        final var tolerance = randomizer.nextDouble(MIN_TOLERANCE, MAX_TOLERANCE);

        final var optimizer = new DerivativeBrentSingleOptimizer(listener, derivativeListener, minEvalPoint,
                middleEvalPoint, maxEvalPoint, tolerance);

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
        assertEquals(optimizer.getListener(), listener);
        assertTrue(optimizer.isListenerAvailable());
        assertFalse(optimizer.isResultAvailable());
        assertThrows(NotAvailableException.class, optimizer::getResult);
        assertThrows(NotAvailableException.class, optimizer::getEvaluationAtResult);
        assertFalse(optimizer.isLocked());
        assertEquals(optimizer.getDerivativeListener(), derivativeListener);
        assertTrue(optimizer.isDerivativeListenerAvailable());
        assertNull(optimizer.getOnIterationCompletedListener());
    }

    /**
     * Checks that the constructor rejects invalid brackets, either with valid or invalid tolerance.
     */
    @Test
    void constructor_whenInvalidBracket_throwsInvalidBracketRangeException() {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var minEvalPoint = randomizer.nextDouble(MIN_EVAL_POINT, MAX_EVAL_POINT);
        final var middleEvalPoint = randomizer.nextDouble(minEvalPoint, MAX_EVAL_POINT);
        final var maxEvalPoint = randomizer.nextDouble(middleEvalPoint, MAX_EVAL_POINT);
        final var tolerance = randomizer.nextDouble(MIN_TOLERANCE, MAX_TOLERANCE);

        assertThrows(InvalidBracketRangeException.class, () -> new DerivativeBrentSingleOptimizer(listener,
                derivativeListener, maxEvalPoint, middleEvalPoint, minEvalPoint, tolerance));
        assertThrows(InvalidBracketRangeException.class, () -> new DerivativeBrentSingleOptimizer(listener,
                derivativeListener, minEvalPoint, maxEvalPoint, middleEvalPoint, tolerance));
        assertThrows(InvalidBracketRangeException.class, () -> new DerivativeBrentSingleOptimizer(listener,
                derivativeListener, maxEvalPoint, minEvalPoint, middleEvalPoint, tolerance));
        assertThrows(InvalidBracketRangeException.class, () -> new DerivativeBrentSingleOptimizer(listener,
                derivativeListener, middleEvalPoint, minEvalPoint, maxEvalPoint, tolerance));
        assertThrows(InvalidBracketRangeException.class, () -> new DerivativeBrentSingleOptimizer(listener,
                derivativeListener, middleEvalPoint, maxEvalPoint, minEvalPoint, tolerance));
        assertThrows(InvalidBracketRangeException.class, () -> new DerivativeBrentSingleOptimizer(listener,
                derivativeListener, maxEvalPoint, middleEvalPoint, minEvalPoint, -tolerance));
        assertThrows(InvalidBracketRangeException.class, () -> new DerivativeBrentSingleOptimizer(listener,
                derivativeListener, minEvalPoint, maxEvalPoint, middleEvalPoint, -tolerance));
        assertThrows(InvalidBracketRangeException.class, () -> new DerivativeBrentSingleOptimizer(listener,
                derivativeListener, maxEvalPoint, minEvalPoint, middleEvalPoint, -tolerance));
        assertThrows(InvalidBracketRangeException.class, () -> new DerivativeBrentSingleOptimizer(listener,
                derivativeListener, middleEvalPoint, minEvalPoint, maxEvalPoint, -tolerance));
        assertThrows(InvalidBracketRangeException.class, () -> new DerivativeBrentSingleOptimizer(listener,
                derivativeListener, middleEvalPoint, maxEvalPoint, minEvalPoint, -tolerance));
    }

    /**
     * Checks that the constructor rejects a negative tolerance.
     */
    @Test
    void constructor_whenNegativeTolerance_throwsIllegalArgumentException() {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var minEvalPoint = randomizer.nextDouble(MIN_EVAL_POINT, MAX_EVAL_POINT);
        final var middleEvalPoint = randomizer.nextDouble(minEvalPoint, MAX_EVAL_POINT);
        final var maxEvalPoint = randomizer.nextDouble(middleEvalPoint, MAX_EVAL_POINT);
        final var tolerance = randomizer.nextDouble(MIN_TOLERANCE, MAX_TOLERANCE);

        assertThrows(IllegalArgumentException.class, () -> new DerivativeBrentSingleOptimizer(listener,
                derivativeListener, minEvalPoint, middleEvalPoint, maxEvalPoint, -tolerance));
    }

    /**
     * Checks the default tolerance.
     */
    @Test
    void getTolerance_whenDefault_returnsDefaultValue() {
        final var optimizer = new DerivativeBrentSingleOptimizer();

        assertEquals(DerivativeBrentSingleOptimizer.DEFAULT_TOLERANCE, optimizer.getTolerance(), 0.0);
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

        final var optimizer = new DerivativeBrentSingleOptimizer();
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

        final var optimizer = new DerivativeBrentSingleOptimizer();

        assertThrows(IllegalArgumentException.class, () -> optimizer.setTolerance(-tolerance));
    }

    /**
     * Checks the default bracket and its availability.
     *
     * @throws NotAvailableException if the bracket is unexpectedly not available.
     */
    @Test
    void getBracket_whenDefault_returnsDefaultValues() throws NotAvailableException {
        final var optimizer = new DerivativeBrentSingleOptimizer();

        assertTrue(optimizer.isBracketAvailable());
        assertEquals(DerivativeBrentSingleOptimizer.DEFAULT_MIN_EVAL_POINT, optimizer.getMinEvaluationPoint(),
                0.0);
        assertEquals(DerivativeBrentSingleOptimizer.DEFAULT_MIDDLE_EVAL_POINT, optimizer.getMiddleEvaluationPoint(),
                0.0);
        assertEquals(DerivativeBrentSingleOptimizer.DEFAULT_MAX_EVAL_POINT, optimizer.getMaxEvaluationPoint(),
                0.0);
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

        final var optimizer = new DerivativeBrentSingleOptimizer();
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

        final var optimizer = new DerivativeBrentSingleOptimizer();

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

        final var optimizer = new DerivativeBrentSingleOptimizer(listener, derivativeListener, minEvalPoint,
                middleEvalPoint, maxEvalPoint, DerivativeBrentSingleOptimizer.DEFAULT_TOLERANCE);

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

        final var optimizer = new DerivativeBrentSingleOptimizer(listener, derivativeListener, minEvalPoint,
                middleEvalPoint, maxEvalPoint, DerivativeBrentSingleOptimizer.DEFAULT_TOLERANCE);

        optimizer.evaluateBracket();

        assertTrue(optimizer.areBracketEvaluationsAvailable());
        assertEquals(optimizer.getEvaluationAtMin(), listener.evaluate(minEvalPoint), 0.0);
        assertEquals(optimizer.getEvaluationAtMiddle(), listener.evaluate(middleEvalPoint), 0.0);
        assertEquals(optimizer.getEvaluationAtMax(), listener.evaluate(maxEvalPoint), 0.0);
    }

    /**
     * Checks that computing the bracket surrounds the real minimum.
     *
     * @throws InvalidBracketRangeException if the bracket is invalid.
     * @throws LockedException              if the optimizer is locked.
     * @throws NotReadyException            if the optimizer is not ready.
     * @throws OptimizationException        if the bracket cannot be computed.
     * @throws NotAvailableException        if a value is unexpectedly not available.
     */
    @Test
    void computeBracket_whenListenersSet_surroundsMinimum() throws InvalidBracketRangeException, LockedException,
            NotReadyException, OptimizationException, NotAvailableException {
        setRandomFunction(new UniformRandomizer(new Random(SEED)));

        final var optimizer = new DerivativeBrentSingleOptimizer(listener, derivativeListener,
                DerivativeBrentSingleOptimizer.DEFAULT_MIN_EVAL_POINT,
                DerivativeBrentSingleOptimizer.DEFAULT_MIDDLE_EVAL_POINT,
                DerivativeBrentSingleOptimizer.DEFAULT_MAX_EVAL_POINT,
                DerivativeBrentSingleOptimizer.DEFAULT_TOLERANCE);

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
        // ax < minimum and cv > minimum
        assertTrue(optimizer.getMinEvaluationPoint() <= minimum);
        assertTrue(optimizer.getMaxEvaluationPoint() >= minimum);
    }

    /**
     * Checks that no listener is available by default.
     */
    @Test
    void getListener_whenDefault_throwsNotAvailableException() {
        final var optimizer = new DerivativeBrentSingleOptimizer();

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
        final var optimizer = new DerivativeBrentSingleOptimizer();

        optimizer.setListener(listener);

        assertTrue(optimizer.isListenerAvailable());
        assertEquals(optimizer.getListener(), listener);
    }

    /**
     * Checks that no derivative listener is available by default.
     */
    @Test
    void getDerivativeListener_whenDefault_throwsNotAvailableException() {
        final var optimizer = new DerivativeBrentSingleOptimizer();

        assertFalse(optimizer.isDerivativeListenerAvailable());
        assertThrows(NotAvailableException.class, optimizer::getDerivativeListener);
    }

    /**
     * Checks that a derivative listener is stored.
     *
     * @throws LockedException       if the optimizer is locked.
     * @throws NotAvailableException if the listener is unexpectedly not available.
     */
    @Test
    void setDerivativeListener_whenValidValue_updatesValue() throws LockedException, NotAvailableException {
        final var optimizer = new DerivativeBrentSingleOptimizer();

        optimizer.setDerivativeListener(derivativeListener);

        assertTrue(optimizer.isDerivativeListenerAvailable());
        assertEquals(optimizer.getDerivativeListener(), derivativeListener);
    }

    /**
     * Checks that a new optimizer is not locked.
     */
    @Test
    void isLocked_whenDefault_returnsFalse() {
        final var optimizer = new DerivativeBrentSingleOptimizer();

        assertFalse(optimizer.isLocked());
    }

    /**
     * Checks that an optimizer without listeners is not ready.
     */
    @Test
    void isReady_whenNoListeners_returnsFalse() {
        final var optimizer = new DerivativeBrentSingleOptimizer();

        assertFalse(optimizer.isReady());
    }

    /**
     * Checks that an optimizer with only the function listener is not ready.
     *
     * @throws LockedException if the optimizer is locked.
     */
    @Test
    void isReady_whenOnlyListenerSet_returnsFalse() throws LockedException {
        final var optimizer = new DerivativeBrentSingleOptimizer();

        optimizer.setListener(listener);

        assertFalse(optimizer.isReady());
    }

    /**
     * Checks that an optimizer with both listeners is ready.
     *
     * @throws LockedException if the optimizer is locked.
     */
    @Test
    void isReady_whenBothListenersSet_returnsTrue() throws LockedException {
        final var optimizer = new DerivativeBrentSingleOptimizer();

        optimizer.setListener(listener);
        optimizer.setDerivativeListener(derivativeListener);

        assertTrue(optimizer.isReady());
    }

    /**
     * Checks that no iteration listener is set by default.
     */
    @Test
    void getOnIterationCompletedListener_whenDefault_returnsNull() {
        final var optimizer = new DerivativeBrentSingleOptimizer();

        assertNull(optimizer.getOnIterationCompletedListener());
    }

    /**
     * Checks that the iteration listener is stored.
     *
     * @throws LockedException if the optimizer is locked.
     */
    @Test
    void setOnIterationCompletedListener_whenValidValue_updatesValue() throws LockedException {
        final var optimizer = new DerivativeBrentSingleOptimizer();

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

        final var optimizer = new DerivativeBrentSingleOptimizer(listener, derivativeListener,
                DerivativeBrentSingleOptimizer.DEFAULT_MIN_EVAL_POINT,
                DerivativeBrentSingleOptimizer.DEFAULT_MIDDLE_EVAL_POINT,
                DerivativeBrentSingleOptimizer.DEFAULT_MAX_EVAL_POINT,
                DerivativeBrentSingleOptimizer.DEFAULT_TOLERANCE);
        optimizer.setOnIterationCompletedListener(iterationListener);

        assertFalse(optimizer.isResultAvailable());
        assertThrows(NotAvailableException.class, optimizer::getResult);
        assertThrows(NotAvailableException.class, optimizer::getEvaluationAtResult);

        if (minimum > 0.0) {
            optimizer.setBracket(NEAR_FACTOR * minimum, MIDDLE_FACTOR * minimum, FAR_FACTOR * minimum);
        } else {
            optimizer.setBracket(FAR_FACTOR * minimum, MIDDLE_FACTOR * minimum, NEAR_FACTOR * minimum);
        }

        verifyNoInteractions(iterationListener);

        optimizer.minimize();

        assertTrue(optimizer.isResultAvailable());
        assertEquals(optimizer.getResult(), minimum, optimizer.getTolerance());
        assertEquals(optimizer.getEvaluationAtResult(), listener.evaluate(optimizer.getResult()), 0.0);
        verify(iterationListener, atLeastOnce()).onIterationCompleted(any(), anyInt(), any());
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
