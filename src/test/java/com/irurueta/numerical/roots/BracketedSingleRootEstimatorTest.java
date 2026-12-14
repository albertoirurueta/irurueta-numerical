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
import static org.junit.jupiter.api.Assertions.assertNotNull;
import static org.junit.jupiter.api.Assertions.assertSame;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;
import static org.mockito.Mockito.CALLS_REAL_METHODS;
import static org.mockito.Mockito.mock;
import static org.mockito.Mockito.withSettings;

/**
 * Unit tests for {@link BracketedSingleRootEstimator}.
 */
class BracketedSingleRootEstimatorTest {

    /**
     * Root of the function under test.
     */
    private static final double ROOT = 1.5;

    /**
     * Minimum evaluation point used in tests.
     */
    private static final double MIN_POINT = -1.0;

    /**
     * Maximum evaluation point used in tests.
     */
    private static final double MAX_POINT = 3.0;

    /**
     * Initial point of the bracket search that does not contain the root.
     */
    private static final double START_POINT = 1.0;

    /**
     * Expected value of {@link BracketedSingleRootEstimator#NTRY}.
     */
    private static final int EXPECTED_NTRY = 50;

    /**
     * Expected value of {@link BracketedSingleRootEstimator#FACTOR}.
     */
    private static final double EXPECTED_FACTOR = 1.6;

    /**
     * Expected value of {@link BracketedSingleRootEstimator#BRACKET_EPS}.
     */
    private static final double EXPECTED_BRACKET_EPS = 1e-8;

    /**
     * Value used in helper method tests.
     */
    private static final double HELPER_VALUE = 2.5;

    /**
     * Function whose root is estimated.
     */
    private static final SingleDimensionFunctionEvaluatorListener LISTENER = point -> point - ROOT;

    /**
     * Function without roots.
     */
    private static final SingleDimensionFunctionEvaluatorListener CONSTANT_LISTENER = point -> 1.0;

    /**
     * Verifies the values of the public constants.
     */
    @Test
    void constants_whenAccessed_haveExpectedValues() {
        assertEquals(EXPECTED_NTRY, BracketedSingleRootEstimator.NTRY);
        assertEquals(EXPECTED_FACTOR, BracketedSingleRootEstimator.FACTOR, 0.0);
        assertEquals(-Double.MAX_VALUE, BracketedSingleRootEstimator.DEFAULT_MIN_EVAL_POINT, 0.0);
        assertEquals(Double.MAX_VALUE, BracketedSingleRootEstimator.DEFAULT_MAX_EVAL_POINT, 0.0);
        assertEquals(EXPECTED_BRACKET_EPS, BracketedSingleRootEstimator.BRACKET_EPS, 0.0);
    }

    /**
     * Verifies that the empty constructor uses the default bracket.
     *
     * @throws NotAvailableException never happens.
     */
    @Test
    void constructor_whenEmpty_usesDefaultBracket() throws NotAvailableException {
        final var estimator = createEstimator();

        assertTrue(estimator.isBracketAvailable());
        assertEquals(BracketedSingleRootEstimator.DEFAULT_MIN_EVAL_POINT, estimator.getMinEvaluationPoint(), 0.0);
        assertEquals(BracketedSingleRootEstimator.DEFAULT_MAX_EVAL_POINT, estimator.getMaxEvaluationPoint(), 0.0);
        assertFalse(estimator.isReady());
    }

    /**
     * Verifies that the constructor with listener and bracket stores them.
     *
     * @throws NotAvailableException never happens.
     */
    @Test
    void constructor_whenListenerAndBracket_storesThem() throws NotAvailableException {
        final var estimator = createReadyEstimator();

        assertSame(LISTENER, estimator.getListener());
        assertEquals(MIN_POINT, estimator.getMinEvaluationPoint(), 0.0);
        assertEquals(MAX_POINT, estimator.getMaxEvaluationPoint(), 0.0);
        assertTrue(estimator.isReady());
    }

    /**
     * Verifies that the constructor rejects an invalid bracket.
     */
    @Test
    void constructor_whenInvalidBracket_throwsInvalidBracketRangeException() {
        final var settings = withSettings().useConstructor(LISTENER, MAX_POINT, MIN_POINT)
                .defaultAnswer(CALLS_REAL_METHODS);

        final var e = assertThrows(MockitoException.class, () -> mock(BracketedSingleRootEstimator.class, settings));
        assertInstanceOf(InvalidBracketRangeException.class, rootCause(e));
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
        final var estimator = createEstimator();

        estimator.setBracket(MIN_POINT, MAX_POINT);

        assertEquals(MIN_POINT, estimator.getMinEvaluationPoint(), 0.0);
        assertEquals(MAX_POINT, estimator.getMaxEvaluationPoint(), 0.0);
    }

    /**
     * Verifies that a bracket whose minimum is not lower than its maximum is rejected.
     */
    @Test
    void setBracket_whenMinNotLowerThanMax_throwsInvalidBracketRangeException() {
        final var estimator = createEstimator();

        assertThrows(InvalidBracketRangeException.class, () -> estimator.setBracket(MAX_POINT, MIN_POINT));
        assertThrows(InvalidBracketRangeException.class, () -> estimator.setBracket(MIN_POINT, MIN_POINT));
    }

    /**
     * Verifies that the bracket cannot be changed while locked.
     */
    @Test
    void setBracket_whenLocked_throwsLockedException() {
        final var estimator = createEstimator();
        estimator.locked = true;

        assertThrows(LockedException.class, () -> estimator.setBracket(MIN_POINT, MAX_POINT));
    }

    /**
     * Verifies that the bracket limits cannot be retrieved when the bracket is unavailable.
     */
    @Test
    void getEvaluationPoints_whenBracketUnavailable_throwNotAvailableException() {
        final var estimator = createEstimator();
        estimator.bracketAvailable = false;

        assertFalse(estimator.isBracketAvailable());
        assertThrows(NotAvailableException.class, estimator::getMinEvaluationPoint);
        assertThrows(NotAvailableException.class, estimator::getMaxEvaluationPoint);
    }

    /**
     * Verifies that a bracket containing the root is computed from two points.
     *
     * @throws Exception never happens.
     */
    @Test
    void computeBracket_whenTwoPoints_findsBracketContainingRoot() throws Exception {
        final var estimator = createReadyEstimator();

        estimator.computeBracket(0.0, START_POINT);

        final var min = estimator.getMinEvaluationPoint();
        final var max = estimator.getMaxEvaluationPoint();
        assertTrue(LISTENER.evaluate(min) * LISTENER.evaluate(max) < 0.0);
        assertFalse(estimator.isLocked());
    }

    /**
     * Verifies that the lower point is expanded when its evaluation is closer to zero than the upper one.
     *
     * @throws Exception never happens.
     */
    @Test
    void computeBracket_whenLowerPointCloserToRoot_expandsLowerPoint() throws Exception {
        final var estimator = createReadyEstimator();

        estimator.computeBracket(ROOT + 1.0, ROOT + 2.0);

        final var min = estimator.getMinEvaluationPoint();
        final var max = estimator.getMaxEvaluationPoint();
        assertTrue(LISTENER.evaluate(min) * LISTENER.evaluate(max) < 0.0);
    }

    /**
     * Verifies that a bracket can be computed from a single point.
     *
     * @throws Exception never happens.
     */
    @Test
    void computeBracket_whenSinglePoint_findsBracketContainingRoot() throws Exception {
        final var estimator = createReadyEstimator();

        estimator.computeBracket(START_POINT);

        final var min = estimator.getMinEvaluationPoint();
        final var max = estimator.getMaxEvaluationPoint();
        assertTrue(LISTENER.evaluate(min) * LISTENER.evaluate(max) < 0.0);
    }

    /**
     * Verifies that a bracket can be computed without arguments.
     *
     * @throws Exception never happens.
     */
    @Test
    void computeBracket_whenNoArguments_findsBracketContainingRoot() throws Exception {
        final var estimator = createReadyEstimator();

        estimator.computeBracket();

        final var min = estimator.getMinEvaluationPoint();
        final var max = estimator.getMaxEvaluationPoint();
        assertTrue(LISTENER.evaluate(min) * LISTENER.evaluate(max) < 0.0);
    }

    /**
     * Verifies that computing a bracket fails while locked.
     */
    @Test
    void computeBracket_whenLocked_throwsLockedException() {
        final var estimator = createReadyEstimator();
        estimator.locked = true;

        assertThrows(LockedException.class, () -> estimator.computeBracket(0.0, START_POINT));
    }

    /**
     * Verifies that computing a bracket fails when no listener is available.
     */
    @Test
    void computeBracket_whenNotReady_throwsNotReadyException() {
        final var estimator = createEstimator();

        assertThrows(NotReadyException.class, () -> estimator.computeBracket(0.0, START_POINT));
        assertThrows(NotReadyException.class, estimator::computeBracket);
    }

    /**
     * Verifies that computing a bracket fails when the minimum is not lower than the maximum.
     */
    @Test
    void computeBracket_whenMinNotLowerThanMax_throwsInvalidBracketRangeException() {
        final var estimator = createReadyEstimator();

        assertThrows(InvalidBracketRangeException.class, () -> estimator.computeBracket(START_POINT, 0.0));
        assertThrows(InvalidBracketRangeException.class, () -> estimator.computeBracket(START_POINT, START_POINT));
    }

    /**
     * Verifies that a failure to find a sign change is reported and the estimator is unlocked.
     *
     * @throws Exception never happens.
     */
    @Test
    void computeBracket_whenNoSignChange_throwsRootEstimationException() throws Exception {
        final var estimator = createEstimator();
        estimator.setListener(CONSTANT_LISTENER);

        assertThrows(RootEstimationException.class, () -> estimator.computeBracket(0.0, START_POINT));
        assertFalse(estimator.isLocked());
    }

    /**
     * Verifies that evaluation failures are reported as root estimation failures with their cause.
     *
     * @throws Exception never happens.
     */
    @Test
    void computeBracket_whenEvaluationFails_throwsRootEstimationException() throws Exception {
        final var estimator = createEstimator();
        estimator.setListener(point -> {
            throw new EvaluationException();
        });

        final var exception = assertThrows(RootEstimationException.class,
                () -> estimator.computeBracket(0.0, START_POINT));

        assertNotNull(exception.getCause());
        assertFalse(estimator.isLocked());
    }

    /**
     * Verifies the swap helper.
     */
    @Test
    void swap_whenCalled_exchangesFirstElements() {
        final var estimator = createEstimator();
        final var a = new double[]{MIN_POINT};
        final var b = new double[]{MAX_POINT};

        estimator.swap(a, b);

        assertArrayEquals(new double[]{MAX_POINT}, a, 0.0);
        assertArrayEquals(new double[]{MIN_POINT}, b, 0.0);
    }

    /**
     * Verifies the sign helper for every combination of signs.
     */
    @Test
    void sign_whenAnySignCombination_returnsMagnitudeOfFirstWithSignOfSecond() {
        final var estimator = createEstimator();

        assertEquals(HELPER_VALUE, estimator.sign(HELPER_VALUE, 1.0), 0.0);
        assertEquals(HELPER_VALUE, estimator.sign(-HELPER_VALUE, 1.0), 0.0);
        assertEquals(-HELPER_VALUE, estimator.sign(HELPER_VALUE, -1.0), 0.0);
        assertEquals(-HELPER_VALUE, estimator.sign(-HELPER_VALUE, -1.0), 0.0);
        assertEquals(HELPER_VALUE, estimator.sign(HELPER_VALUE, 0.0), 0.0);
    }

    /**
     * Creates an estimator by mocking the abstract class and calling its real methods.
     *
     * @return an estimator.
     */
    private static BracketedSingleRootEstimator createEstimator() {
        return mock(BracketedSingleRootEstimator.class,
                withSettings().useConstructor().defaultAnswer(CALLS_REAL_METHODS));
    }

    /**
     * Creates an estimator having a listener and a bracket.
     *
     * @return an estimator.
     */
    private static BracketedSingleRootEstimator createReadyEstimator() {
        return mock(BracketedSingleRootEstimator.class,
                withSettings().useConstructor(LISTENER, MIN_POINT, MAX_POINT).defaultAnswer(CALLS_REAL_METHODS));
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
