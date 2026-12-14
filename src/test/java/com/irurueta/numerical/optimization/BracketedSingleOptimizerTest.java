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
import com.irurueta.numerical.InvalidBracketRangeException;
import com.irurueta.numerical.LockedException;
import com.irurueta.numerical.NotAvailableException;
import com.irurueta.numerical.NotReadyException;
import com.irurueta.numerical.SingleDimensionFunctionEvaluatorListener;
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
 * Unit tests for {@link BracketedSingleOptimizer}.
 */
class BracketedSingleOptimizerTest {

    /**
     * Location of the minimum of the function under optimization.
     */
    private static final double MINIMUM_LOCATION = 2.0;

    /**
     * Minimum evaluation point used in tests.
     */
    private static final double MIN_POINT = 0.0;

    /**
     * Middle evaluation point used in tests.
     */
    private static final double MIDDLE_POINT = 1.0;

    /**
     * Maximum evaluation point used in tests.
     */
    private static final double MAX_POINT = 3.0;

    /**
     * Point used to retrieve a bracket from a single starting point.
     */
    private static final double START_POINT = -1.0;

    /**
     * Value of the function {@code (x - 2)^2} at {@link #MIN_POINT}.
     */
    private static final double EVALUATION_AT_MIN = 4.0;

    /**
     * Value of the function {@code (x - 2)^2} at {@link #MIDDLE_POINT} and {@link #MAX_POINT}.
     */
    private static final double EVALUATION_AT_MIDDLE_AND_MAX = 1.0;

    /**
     * Expected value of {@link BracketedSingleOptimizer#GOLD}.
     */
    private static final double EXPECTED_GOLD = 1.618034;

    /**
     * Expected value of {@link BracketedSingleOptimizer#GLIMIT}.
     */
    private static final double EXPECTED_GLIMIT = 100.0;

    /**
     * Expected value of {@link BracketedSingleOptimizer#TINY}.
     */
    private static final double EXPECTED_TINY = 1e-20;

    /**
     * Value used in helper method tests.
     */
    private static final double HELPER_VALUE = 2.5;

    /**
     * Function under optimization.
     */
    private static final SingleDimensionFunctionEvaluatorListener LISTENER =
            point -> (point - MINIMUM_LOCATION) * (point - MINIMUM_LOCATION);

    /**
     * Verifies the values of the public constants.
     */
    @Test
    void constants_whenAccessed_haveExpectedValues() {
        assertEquals(EXPECTED_GOLD, BracketedSingleOptimizer.GOLD, 0.0);
        assertEquals(EXPECTED_GLIMIT, BracketedSingleOptimizer.GLIMIT, 0.0);
        assertEquals(EXPECTED_TINY, BracketedSingleOptimizer.TINY, 0.0);
        assertEquals(-Double.MAX_VALUE, BracketedSingleOptimizer.DEFAULT_MIN_EVAL_POINT, 0.0);
        assertEquals(0.0, BracketedSingleOptimizer.DEFAULT_MIDDLE_EVAL_POINT, 0.0);
        assertEquals(Double.MAX_VALUE, BracketedSingleOptimizer.DEFAULT_MAX_EVAL_POINT, 0.0);
    }

    /**
     * Verifies that the empty constructor uses the default bracket.
     *
     * @throws NotAvailableException never happens.
     */
    @Test
    void constructor_whenEmpty_usesDefaultBracket() throws NotAvailableException {
        final var optimizer = createOptimizer();

        assertTrue(optimizer.isBracketAvailable());
        assertEquals(BracketedSingleOptimizer.DEFAULT_MIN_EVAL_POINT, optimizer.getMinEvaluationPoint(), 0.0);
        assertEquals(BracketedSingleOptimizer.DEFAULT_MIDDLE_EVAL_POINT, optimizer.getMiddleEvaluationPoint(), 0.0);
        assertEquals(BracketedSingleOptimizer.DEFAULT_MAX_EVAL_POINT, optimizer.getMaxEvaluationPoint(), 0.0);
        assertFalse(optimizer.areBracketEvaluationsAvailable());
        assertFalse(optimizer.isReady());
    }

    /**
     * Verifies that the constructor with a bracket stores it.
     *
     * @throws NotAvailableException never happens.
     */
    @Test
    void constructor_whenBracket_storesBracket() throws NotAvailableException {
        final var optimizer = mock(BracketedSingleOptimizer.class,
                withSettings().useConstructor(MIN_POINT, MIDDLE_POINT, MAX_POINT)
                        .defaultAnswer(CALLS_REAL_METHODS));

        assertEquals(MIN_POINT, optimizer.getMinEvaluationPoint(), 0.0);
        assertEquals(MIDDLE_POINT, optimizer.getMiddleEvaluationPoint(), 0.0);
        assertEquals(MAX_POINT, optimizer.getMaxEvaluationPoint(), 0.0);
    }

    /**
     * Verifies that the constructor with an invalid bracket is rejected.
     */
    @Test
    void constructor_whenInvalidBracket_throwsInvalidBracketRangeException() {
        final var settings = withSettings().useConstructor(MAX_POINT, MIDDLE_POINT, MIN_POINT)
                .defaultAnswer(CALLS_REAL_METHODS);

        final var e = assertThrows(MockitoException.class, () -> mock(BracketedSingleOptimizer.class, settings));
        assertInstanceOf(InvalidBracketRangeException.class, rootCause(e));
    }

    /**
     * Verifies that the constructor with listener and bracket stores them.
     *
     * @throws NotAvailableException never happens.
     */
    @Test
    void constructor_whenListenerAndBracket_storesListenerAndBracket() throws NotAvailableException {
        final var optimizer = mock(BracketedSingleOptimizer.class,
                withSettings().useConstructor(LISTENER, MIN_POINT, MIDDLE_POINT, MAX_POINT)
                        .defaultAnswer(CALLS_REAL_METHODS));

        assertSame(LISTENER, optimizer.getListener());
        assertEquals(MIN_POINT, optimizer.getMinEvaluationPoint(), 0.0);
        assertEquals(MIDDLE_POINT, optimizer.getMiddleEvaluationPoint(), 0.0);
        assertEquals(MAX_POINT, optimizer.getMaxEvaluationPoint(), 0.0);
        assertTrue(optimizer.isReady());
    }

    /**
     * Verifies that a valid bracket can be set.
     *
     * @throws LockedException              never happens.
     * @throws InvalidBracketRangeException never happens.
     * @throws NotAvailableException        never happens.
     */
    @Test
    void setBracket_whenValidBracket_updatesBracket() throws LockedException, InvalidBracketRangeException,
            NotAvailableException {
        final var optimizer = createOptimizer();

        optimizer.setBracket(MIN_POINT, MIDDLE_POINT, MAX_POINT);

        assertEquals(MIN_POINT, optimizer.getMinEvaluationPoint(), 0.0);
        assertEquals(MIDDLE_POINT, optimizer.getMiddleEvaluationPoint(), 0.0);
        assertEquals(MAX_POINT, optimizer.getMaxEvaluationPoint(), 0.0);
    }

    /**
     * Verifies that a bracket whose minimum is greater than its middle point is rejected.
     */
    @Test
    void setBracket_whenMinGreaterThanMiddle_throwsInvalidBracketRangeException() {
        final var optimizer = createOptimizer();

        assertThrows(InvalidBracketRangeException.class,
                () -> optimizer.setBracket(MIDDLE_POINT, MIN_POINT, MAX_POINT));
    }

    /**
     * Verifies that a bracket whose middle point is greater than its maximum is rejected.
     */
    @Test
    void setBracket_whenMiddleGreaterThanMax_throwsInvalidBracketRangeException() {
        final var optimizer = createOptimizer();

        assertThrows(InvalidBracketRangeException.class,
                () -> optimizer.setBracket(MIN_POINT, MAX_POINT, MIDDLE_POINT));
    }

    /**
     * Verifies that the bracket cannot be changed while locked.
     */
    @Test
    void setBracket_whenLocked_throwsLockedException() {
        final var optimizer = createOptimizer();
        optimizer.locked = true;

        assertThrows(LockedException.class, () -> optimizer.setBracket(MIN_POINT, MIDDLE_POINT, MAX_POINT));
    }

    /**
     * Verifies that bracket evaluations are not available by default.
     */
    @Test
    void getEvaluations_whenNotComputed_throwNotAvailableException() {
        final var optimizer = createOptimizer();

        assertThrows(NotAvailableException.class, optimizer::getEvaluationAtMin);
        assertThrows(NotAvailableException.class, optimizer::getEvaluationAtMiddle);
        assertThrows(NotAvailableException.class, optimizer::getEvaluationAtMax);
    }

    /**
     * Verifies that a bracket enclosing the minimum is computed from two points.
     *
     * @throws Exception never happens.
     */
    @Test
    void computeBracket_whenTwoPoints_findsBracketEnclosingMinimum() throws Exception {
        final var optimizer = createReadyOptimizer();

        optimizer.computeBracket(MIN_POINT, MIDDLE_POINT);

        assertTrue(optimizer.areBracketEvaluationsAvailable());
        assertFalse(optimizer.isLocked());
        final var fa = optimizer.getEvaluationAtMin();
        final var fb = optimizer.getEvaluationAtMiddle();
        final var fc = optimizer.getEvaluationAtMax();
        assertTrue(fb <= fa);
        assertTrue(fb <= fc);
        assertEquals(LISTENER.evaluate(optimizer.getMiddleEvaluationPoint()), fb, 0.0);
        final var min = Math.min(optimizer.getMinEvaluationPoint(), optimizer.getMaxEvaluationPoint());
        final var max = Math.max(optimizer.getMinEvaluationPoint(), optimizer.getMaxEvaluationPoint());
        assertTrue(min <= MINIMUM_LOCATION && MINIMUM_LOCATION <= max);
    }

    /**
     * Verifies that a bracket is computed when the initial points are given in descending order of the function.
     *
     * @throws Exception never happens.
     */
    @Test
    void computeBracket_whenFunctionIncreasesFromMinToMiddle_findsBracket() throws Exception {
        final var optimizer = createReadyOptimizer();

        optimizer.computeBracket(MAX_POINT + 1.0, MAX_POINT + 2.0);

        assertTrue(optimizer.areBracketEvaluationsAvailable());
        assertTrue(optimizer.getEvaluationAtMiddle() <= optimizer.getEvaluationAtMin());
        assertTrue(optimizer.getEvaluationAtMiddle() <= optimizer.getEvaluationAtMax());
    }

    /**
     * Verifies that a bracket can be computed from a single starting point.
     *
     * @throws Exception never happens.
     */
    @Test
    void computeBracket_whenSinglePoint_findsBracket() throws Exception {
        final var optimizer = createReadyOptimizer();

        optimizer.computeBracket(START_POINT);

        assertTrue(optimizer.areBracketEvaluationsAvailable());
        assertTrue(optimizer.getEvaluationAtMiddle() <= optimizer.getEvaluationAtMax());
    }

    /**
     * Verifies that a bracket can be computed using default limits.
     *
     * @throws Exception never happens.
     */
    @Test
    void computeBracket_whenNoArguments_marksEvaluationsAvailable() throws Exception {
        final var optimizer = createReadyOptimizer();

        optimizer.computeBracket();

        assertTrue(optimizer.areBracketEvaluationsAvailable());
        assertFalse(optimizer.isLocked());
    }

    /**
     * Verifies that computing a bracket fails while locked.
     */
    @Test
    void computeBracket_whenLocked_throwsLockedException() {
        final var optimizer = createReadyOptimizer();
        optimizer.locked = true;

        assertThrows(LockedException.class, () -> optimizer.computeBracket(MIN_POINT, MIDDLE_POINT));
    }

    /**
     * Verifies that computing a bracket fails when no listener is available.
     */
    @Test
    void computeBracket_whenNotReady_throwsNotReadyException() {
        final var optimizer = createOptimizer();

        assertThrows(NotReadyException.class, () -> optimizer.computeBracket(MIN_POINT, MIDDLE_POINT));
    }

    /**
     * Verifies that computing a bracket fails when the minimum is greater than the middle point.
     */
    @Test
    void computeBracket_whenMinGreaterThanMiddle_throwsInvalidBracketRangeException() {
        final var optimizer = createReadyOptimizer();

        assertThrows(InvalidBracketRangeException.class, () -> optimizer.computeBracket(MIDDLE_POINT, MIN_POINT));
    }

    /**
     * Verifies that evaluation failures are reported as optimization failures and the optimizer is unlocked.
     *
     * @throws Exception never happens.
     */
    @Test
    void computeBracket_whenEvaluationFails_throwsOptimizationException() throws Exception {
        final var optimizer = createOptimizer();
        optimizer.setListener(point -> {
            throw new EvaluationException();
        });

        assertThrows(OptimizationException.class, () -> optimizer.computeBracket(MIN_POINT, MIDDLE_POINT));
        assertFalse(optimizer.isLocked());
    }

    /**
     * Verifies that bracket evaluations are computed for the current bracket.
     *
     * @throws Exception never happens.
     */
    @Test
    void evaluateBracket_whenReady_computesEvaluations() throws Exception {
        final var optimizer = createReadyOptimizer();
        optimizer.setBracket(MIN_POINT, MIDDLE_POINT, MAX_POINT);

        optimizer.evaluateBracket();

        assertTrue(optimizer.areBracketEvaluationsAvailable());
        assertEquals(EVALUATION_AT_MIN, optimizer.getEvaluationAtMin(), 0.0);
        assertEquals(EVALUATION_AT_MIDDLE_AND_MAX, optimizer.getEvaluationAtMiddle(), 0.0);
        assertEquals(EVALUATION_AT_MIDDLE_AND_MAX, optimizer.getEvaluationAtMax(), 0.0);
        assertFalse(optimizer.isLocked());
    }

    /**
     * Verifies that evaluating the bracket fails while locked.
     */
    @Test
    void evaluateBracket_whenLocked_throwsLockedException() {
        final var optimizer = createReadyOptimizer();
        optimizer.locked = true;

        assertThrows(LockedException.class, optimizer::evaluateBracket);
    }

    /**
     * Verifies that evaluating the bracket fails when no listener is available.
     */
    @Test
    void evaluateBracket_whenNotReady_throwsNotReadyException() {
        final var optimizer = createOptimizer();

        assertThrows(NotReadyException.class, optimizer::evaluateBracket);
    }

    /**
     * Verifies that evaluation failures are reported as optimization failures.
     *
     * @throws Exception never happens.
     */
    @Test
    void evaluateBracket_whenEvaluationFails_throwsOptimizationException() throws Exception {
        final var optimizer = createOptimizer();
        optimizer.setListener(point -> {
            throw new EvaluationException();
        });

        assertThrows(OptimizationException.class, optimizer::evaluateBracket);
        assertFalse(optimizer.isLocked());
    }

    /**
     * Verifies the sign helper for every combination of signs.
     */
    @Test
    void sign_whenAnySignCombination_returnsMagnitudeOfFirstWithSignOfSecond() {
        final var optimizer = createOptimizer();

        assertEquals(HELPER_VALUE, optimizer.sign(HELPER_VALUE, 1.0), 0.0);
        assertEquals(HELPER_VALUE, optimizer.sign(-HELPER_VALUE, 1.0), 0.0);
        assertEquals(-HELPER_VALUE, optimizer.sign(HELPER_VALUE, -1.0), 0.0);
        assertEquals(-HELPER_VALUE, optimizer.sign(-HELPER_VALUE, -1.0), 0.0);
        assertEquals(HELPER_VALUE, optimizer.sign(HELPER_VALUE, 0.0), 0.0);
    }

    /**
     * Verifies the shift2 helper.
     */
    @Test
    void shift2_whenCalled_shiftsValues() {
        final var optimizer = createOptimizer();
        final var a = new double[]{1.0};
        final var b = new double[]{2.0};

        optimizer.shift2(a, b, HELPER_VALUE);

        assertArrayEquals(new double[]{2.0}, a, 0.0);
        assertArrayEquals(new double[]{HELPER_VALUE}, b, 0.0);
    }

    /**
     * Verifies the shift3 helper.
     */
    @Test
    void shift3_whenCalled_shiftsValues() {
        final var optimizer = createOptimizer();
        final var a = new double[]{1.0};
        final var b = new double[]{2.0};
        final var c = new double[]{3.0};

        optimizer.shift3(a, b, c, HELPER_VALUE);

        assertArrayEquals(new double[]{2.0}, a, 0.0);
        assertArrayEquals(new double[]{3.0}, b, 0.0);
        assertArrayEquals(new double[]{HELPER_VALUE}, c, 0.0);
    }

    /**
     * Verifies the mov3 helper.
     */
    @Test
    void mov3_whenCalled_assignsValues() {
        final var optimizer = createOptimizer();
        final var a = new double[1];
        final var b = new double[1];
        final var c = new double[1];

        optimizer.mov3(a, b, c, 1.0, 2.0, HELPER_VALUE);

        assertArrayEquals(new double[]{1.0}, a, 0.0);
        assertArrayEquals(new double[]{2.0}, b, 0.0);
        assertArrayEquals(new double[]{HELPER_VALUE}, c, 0.0);
    }

    /**
     * Creates an optimizer by mocking the abstract class and calling its real methods.
     *
     * @return an optimizer.
     */
    private static BracketedSingleOptimizer createOptimizer() {
        return mock(BracketedSingleOptimizer.class,
                withSettings().useConstructor().defaultAnswer(CALLS_REAL_METHODS));
    }

    /**
     * Creates an optimizer having a listener.
     *
     * @return an optimizer ready to compute brackets.
     */
    private static BracketedSingleOptimizer createReadyOptimizer() {
        return mock(BracketedSingleOptimizer.class,
                withSettings().useConstructor(LISTENER, MIN_POINT, MIDDLE_POINT, MAX_POINT)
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
