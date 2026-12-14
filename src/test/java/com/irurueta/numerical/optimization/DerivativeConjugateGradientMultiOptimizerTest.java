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
import static org.mockito.Mockito.atLeastOnce;
import static org.mockito.Mockito.clearInvocations;
import static org.mockito.Mockito.doAnswer;
import static org.mockito.Mockito.verify;
import static org.mockito.Mockito.verifyNoInteractions;

/**
 * Tests {@link DerivativeConjugateGradientMultiOptimizer}.
 */
@ExtendWith(MockitoExtension.class)
class DerivativeConjugateGradientMultiOptimizerTest {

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
     * Minimum value of random offsets.
     */
    private static final double MIN_OFFSET = 0.0;

    /**
     * Maximum value of random offsets.
     */
    private static final double MAX_OFFSET = 1.0;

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
    private static final double ABSOLUTE_ERROR = 2e-3;

    /**
     * Minimum value of random direction components.
     */
    private static final double MIN_DIRECTION = -1.0;

    /**
     * Maximum value of random direction components.
     */
    private static final double MAX_DIRECTION = 1.0;

    /**
     * Number of times the minimization is repeated.
     */
    private static final int TIMES = 100;

    /**
     * Scale of the quadratic used in the regression test.
     */
    private static final double QUADRATIC_SCALE = 1e-4;

    /**
     * One half factor of the quadratic used in the regression test.
     */
    private static final double QUADRATIC_HALF = 0.5;

    /**
     * Start point of the regression test.
     */
    private static final double[] QUADRATIC_START_POINT = {5.0, 5.0, -5.0, 5.0};

    /**
     * Tolerance used in the regression test.
     */
    private static final double QUADRATIC_TOLERANCE = 1e-12;

    /**
     * Absolute error allowed in the regression test.
     */
    private static final double QUADRATIC_ERROR = 1e-4;

    /**
     * Exponent of each term of the evaluated function.
     */
    private static final double EXPONENT = 2.0;
    /**
     * Seed of the random generators used by these tests, so that they are reproducible.
     */
    private static final long SEED = 1_496_488_929L;

    /**
     * Mocked listener notified on each completed iteration.
     */
    @Mock
    private OnIterationCompletedListener iterationListener;

    /**
     * Function evaluator being minimized.
     */
    private final MultiDimensionFunctionEvaluatorListener functionEvaluator = this::evaluate;

    /**
     * Gradient evaluator of the function being minimized.
     */
    private final GradientFunctionEvaluatorListener gradientEvaluator = this::evaluateGradient;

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
        final var optimizer = new DerivativeConjugateGradientMultiOptimizer();

        assertNotNull(optimizer);
        assertFalse(optimizer.isReady());
        assertEquals(DerivativeConjugateGradientMultiOptimizer.DEFAULT_TOLERANCE, optimizer.getTolerance(), 0.0);
        assertThrows(NotAvailableException.class, optimizer::getGradientListener);
        assertFalse(optimizer.isGradientListenerAvailable());
        assertEquals(DerivativeConjugateGradientMultiOptimizer.DEFAULT_USE_POLAK_RIBIERE,
                optimizer.isPolakRibiereEnabled());
        assertFalse(optimizer.isStartPointAvailable());
        assertThrows(NotAvailableException.class, optimizer::getStartPoint);
        assertFalse(optimizer.isDirectionAvailable());
        assertThrows(NotAvailableException.class, optimizer::getDirection);
        assertThrows(NotAvailableException.class, optimizer::getListener);
        assertFalse(optimizer.isListenerAvailable());
        assertFalse(optimizer.isResultAvailable());
        assertThrows(NotAvailableException.class, optimizer::getResult);
        assertThrows(NotAvailableException.class, optimizer::getEvaluationAtResult);
        assertNull(optimizer.getOnIterationCompletedListener());
    }

    /**
     * Checks the constructor with listeners, start point, direction, tolerance and Polak-Ribiere flag.
     *
     * @throws NotAvailableException if a value is unexpectedly not available.
     */
    @Test
    void constructor_whenListenersStartPointDirectionToleranceAndFlag_setsValues() throws NotAvailableException {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var usePolakRibiere = randomizer.nextBoolean();
        final var tolerance = randomizer.nextDouble(MIN_TOLERANCE, MAX_TOLERANCE);
        setRandomFunction(randomizer);

        final var startPoint = new double[ndims];
        randomizer.fill(startPoint, MIN_EVAL_POINT, MAX_EVAL_POINT);
        final var direction = new double[ndims];
        randomizer.fill(direction, MIN_DIRECTION, MAX_DIRECTION);

        final var optimizer = new DerivativeConjugateGradientMultiOptimizer(functionEvaluator,
                gradientEvaluator, startPoint, direction, tolerance, usePolakRibiere);

        assertNotNull(optimizer);
        assertTrue(optimizer.isReady());
        assertEquals(tolerance, optimizer.getTolerance(), 0.0);
        assertEquals(gradientEvaluator, optimizer.getGradientListener());
        assertTrue(optimizer.isGradientListenerAvailable());
        assertEquals(usePolakRibiere, optimizer.isPolakRibiereEnabled());
        assertTrue(optimizer.isStartPointAvailable());
        assertArrayEquals(startPoint, optimizer.getStartPoint(), 0.0);
        assertTrue(optimizer.isDirectionAvailable());
        assertArrayEquals(direction, optimizer.getDirection(), 0.0);
        assertEquals(functionEvaluator, optimizer.getListener());
        assertTrue(optimizer.isListenerAvailable());
        assertFalse(optimizer.isResultAvailable());
        assertThrows(NotAvailableException.class, optimizer::getResult);
        assertThrows(NotAvailableException.class, optimizer::getEvaluationAtResult);
        assertNull(optimizer.getOnIterationCompletedListener());
    }

    /**
     * Checks that the constructor rejects a negative tolerance.
     */
    @Test
    void constructor_whenNegativeTolerance_throwsIllegalArgumentException() {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var usePolakRibiere = randomizer.nextBoolean();
        final var tolerance = randomizer.nextDouble(MIN_TOLERANCE, MAX_TOLERANCE);
        setRandomFunction(randomizer);

        final var startPoint = new double[ndims];
        randomizer.fill(startPoint, MIN_EVAL_POINT, MAX_EVAL_POINT);
        final var direction = new double[ndims];
        randomizer.fill(direction, MIN_DIRECTION, MAX_DIRECTION);

        assertThrows(IllegalArgumentException.class, () -> new DerivativeConjugateGradientMultiOptimizer(
                functionEvaluator, gradientEvaluator, startPoint, direction, -tolerance, usePolakRibiere));
    }

    /**
     * Checks that an optimizer without listeners and start point is not ready.
     */
    @Test
    void isReady_whenNothingSet_returnsFalse() {
        final var optimizer = new DerivativeConjugateGradientMultiOptimizer();

        assertFalse(optimizer.isReady());
    }

    /**
     * Checks that an optimizer with only the function listener is not ready.
     *
     * @throws LockedException if the optimizer is locked.
     */
    @Test
    void isReady_whenOnlyListenerSet_returnsFalse() throws LockedException {
        final var optimizer = new DerivativeConjugateGradientMultiOptimizer();

        optimizer.setListener(functionEvaluator);

        assertFalse(optimizer.isReady());
    }

    /**
     * Checks that an optimizer without start point is not ready.
     *
     * @throws LockedException if the optimizer is locked.
     */
    @Test
    void isReady_whenBothListenersSetWithoutStartPoint_returnsFalse() throws LockedException {
        final var optimizer = new DerivativeConjugateGradientMultiOptimizer();

        optimizer.setListener(functionEvaluator);
        optimizer.setGradientListener(gradientEvaluator);

        assertFalse(optimizer.isReady());
    }

    /**
     * Checks that an optimizer with both listeners and start point is ready.
     *
     * @throws LockedException if the optimizer is locked.
     */
    @Test
    void isReady_whenListenersAndStartPointSet_returnsTrue() throws LockedException {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        setRandomFunction(randomizer);
        final var startPoint = new double[ndims];
        randomizer.fill(startPoint, MIN_EVAL_POINT, MAX_EVAL_POINT);

        final var optimizer = new DerivativeConjugateGradientMultiOptimizer();
        optimizer.setListener(functionEvaluator);
        optimizer.setGradientListener(gradientEvaluator);
        optimizer.setStartPoint(startPoint);

        // once both listeners and start point are available, optimizer becomes ready
        assertTrue(optimizer.isReady());
    }

    /**
     * Checks the default tolerance.
     */
    @Test
    void getTolerance_whenDefault_returnsDefaultValue() {
        final var optimizer = new DerivativeConjugateGradientMultiOptimizer();

        assertEquals(DerivativeConjugateGradientMultiOptimizer.DEFAULT_TOLERANCE, optimizer.getTolerance(), 0.0);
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

        final var optimizer = new DerivativeConjugateGradientMultiOptimizer();
        optimizer.setTolerance(tolerance);

        assertEquals(optimizer.getTolerance(), tolerance, 0.0);
    }

    /**
     * Checks that a negative tolerance is rejected.
     */
    @Test
    void setTolerance_whenNegativeValue_throwsIllegalArgumentException() {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var tolerance = randomizer.nextDouble(MIN_TOLERANCE, MAX_TOLERANCE);

        final var optimizer = new DerivativeConjugateGradientMultiOptimizer();

        assertThrows(IllegalArgumentException.class, () -> optimizer.setTolerance(-tolerance));
    }

    /**
     * Checks that no gradient listener is available by default.
     */
    @Test
    void getGradientListener_whenDefault_throwsNotAvailableException() {
        final var optimizer = new DerivativeConjugateGradientMultiOptimizer();

        assertThrows(NotAvailableException.class, optimizer::getGradientListener);
        assertFalse(optimizer.isGradientListenerAvailable());
    }

    /**
     * Checks that a gradient listener is stored.
     *
     * @throws LockedException       if the optimizer is locked.
     * @throws NotAvailableException if the listener is unexpectedly not available.
     */
    @Test
    void setGradientListener_whenValidValue_updatesValue() throws LockedException, NotAvailableException {
        final var optimizer = new DerivativeConjugateGradientMultiOptimizer();

        optimizer.setGradientListener(gradientEvaluator);

        assertEquals(optimizer.getGradientListener(), gradientEvaluator);
        assertTrue(optimizer.isGradientListenerAvailable());
    }

    /**
     * Checks the default Polak-Ribiere flag.
     */
    @Test
    void isPolakRibiereEnabled_whenDefault_returnsDefaultValue() {
        final var optimizer = new DerivativeConjugateGradientMultiOptimizer();

        assertEquals(DerivativeConjugateGradientMultiOptimizer.DEFAULT_USE_POLAK_RIBIERE,
                optimizer.isPolakRibiereEnabled());
    }

    /**
     * Checks that Polak-Ribiere can be disabled.
     *
     * @throws LockedException if the optimizer is locked.
     */
    @Test
    void setUsePolakRibiere_whenFalse_disablesPolakRibiere() throws LockedException {
        final var optimizer = new DerivativeConjugateGradientMultiOptimizer();

        optimizer.setUsePolakRibiere(false);

        assertFalse(optimizer.isPolakRibiereEnabled());
    }

    /**
     * Checks that Polak-Ribiere can be enabled.
     *
     * @throws LockedException if the optimizer is locked.
     */
    @Test
    void setUsePolakRibiere_whenTrue_enablesPolakRibiere() throws LockedException {
        final var optimizer = new DerivativeConjugateGradientMultiOptimizer();

        optimizer.setUsePolakRibiere(true);

        assertTrue(optimizer.isPolakRibiereEnabled());
    }

    /**
     * Checks that no start point is available by default.
     */
    @Test
    void getStartPoint_whenDefault_throwsNotAvailableException() {
        final var optimizer = new DerivativeConjugateGradientMultiOptimizer();

        assertFalse(optimizer.isStartPointAvailable());
        assertThrows(NotAvailableException.class, optimizer::getStartPoint);
    }

    /**
     * Checks that a start point is stored.
     *
     * @throws LockedException       if the optimizer is locked.
     * @throws NotAvailableException if the start point is unexpectedly not available.
     */
    @Test
    void setStartPoint_whenValidValue_updatesValue() throws LockedException, NotAvailableException {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var nDims = randomizer.nextInt(MIN_DIMS, MAX_DIMS);

        final var startPoint = new double[nDims];
        randomizer.fill(startPoint, MIN_EVAL_POINT, MAX_EVAL_POINT);

        final var optimizer = new DerivativeConjugateGradientMultiOptimizer();
        optimizer.setStartPoint(startPoint);

        assertTrue(optimizer.isStartPointAvailable());
        assertArrayEquals(optimizer.getStartPoint(), startPoint, 0.0);
    }

    /**
     * Checks that no direction is available by default.
     */
    @Test
    void getDirection_whenDefault_throwsNotAvailableException() {
        final var optimizer = new DerivativeConjugateGradientMultiOptimizer();

        assertFalse(optimizer.isDirectionAvailable());
        assertThrows(NotAvailableException.class, optimizer::getDirection);
    }

    /**
     * Checks that a start point and direction are stored.
     *
     * @throws LockedException       if the optimizer is locked.
     * @throws NotAvailableException if a value is unexpectedly not available.
     */
    @Test
    void setStartPointAndDirection_whenValidValues_updatesStartPointAndDirection() throws LockedException,
            NotAvailableException {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var nDims = randomizer.nextInt(MIN_DIMS, MAX_DIMS);

        final var startPoint = new double[nDims];
        randomizer.fill(startPoint, MIN_EVAL_POINT, MAX_EVAL_POINT);
        final var direction = new double[nDims];
        randomizer.fill(direction, MIN_DIRECTION, MAX_DIRECTION);

        final var optimizer = new DerivativeConjugateGradientMultiOptimizer();

        assertFalse(optimizer.isStartPointAvailable());
        assertFalse(optimizer.isDirectionAvailable());
        assertThrows(NotAvailableException.class, optimizer::getStartPoint);
        assertThrows(NotAvailableException.class, optimizer::getDirection);

        optimizer.setStartPointAndDirection(startPoint, direction);

        assertTrue(optimizer.isStartPointAvailable());
        assertTrue(optimizer.isDirectionAvailable());
        assertArrayEquals(startPoint, optimizer.getStartPoint(), 0.0);
        assertArrayEquals(direction, optimizer.getDirection(), 0.0);
    }

    /**
     * Checks that a start point and direction of different sizes are rejected.
     */
    @Test
    void setStartPointAndDirection_whenDifferentSizes_throwsIllegalArgumentException() {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var nDims = randomizer.nextInt(MIN_DIMS, MAX_DIMS);

        final var direction = new double[nDims];
        randomizer.fill(direction, MIN_DIRECTION, MAX_DIRECTION);
        final var wrongStartPoint = new double[nDims + 1];

        final var optimizer = new DerivativeConjugateGradientMultiOptimizer();

        assertThrows(IllegalArgumentException.class,
                () -> optimizer.setStartPointAndDirection(wrongStartPoint, direction));
    }

    /**
     * Checks that no listener is available by default.
     */
    @Test
    void getListener_whenDefault_throwsNotAvailableException() {
        final var optimizer = new DerivativeConjugateGradientMultiOptimizer();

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
        final var optimizer = new DerivativeConjugateGradientMultiOptimizer();

        optimizer.setListener(functionEvaluator);

        assertTrue(optimizer.isListenerAvailable());
        assertEquals(optimizer.getListener(), functionEvaluator);
    }

    /**
     * Checks that a new optimizer is not locked.
     */
    @Test
    void isLocked_whenDefault_returnsFalse() {
        final var optimizer = new DerivativeConjugateGradientMultiOptimizer();

        assertFalse(optimizer.isLocked());
    }

    /**
     * Checks that no iteration listener is set by default.
     */
    @Test
    void getOnIterationCompletedListener_whenDefault_returnsNull() {
        final var optimizer = new DerivativeConjugateGradientMultiOptimizer();

        assertNull(optimizer.getOnIterationCompletedListener());
    }

    /**
     * Checks that the iteration listener is stored.
     *
     * @throws LockedException if the optimizer is locked.
     */
    @Test
    void setOnIterationCompletedListener_whenValidValue_updatesValue() throws LockedException {
        final var optimizer = new DerivativeConjugateGradientMultiOptimizer();

        optimizer.setOnIterationCompletedListener(iterationListener);

        assertSame(iterationListener, optimizer.getOnIterationCompletedListener());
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

        // we repeat the process because depending on the start point this
        // algorithm is not very accurate
        final var randomizer = new UniformRandomizer(new Random(SEED));
        for (var i = 0; i < TIMES; i++) {
            setRandomFunction(randomizer);

            final var startPoint = new double[ndims];
            randomizer.fill(startPoint, MIN_EVAL_POINT, MAX_EVAL_POINT);

            final var optimizer = new DerivativeConjugateGradientMultiOptimizer();
            optimizer.setListener(functionEvaluator);
            optimizer.setGradientListener(gradientEvaluator);
            optimizer.setStartPoint(startPoint);
            optimizer.setOnIterationCompletedListener(iterationListener);

            assertFalse(optimizer.isLocked());
            assertTrue(optimizer.isReady());
            assertFalse(optimizer.isResultAvailable());

            assertThrows(NotAvailableException.class, optimizer::getResult);

            clearInvocations(iterationListener);
            verifyNoInteractions(iterationListener);

            optimizer.minimize();

            // check correctness of result
            assertFalse(optimizer.isLocked());
            assertTrue(optimizer.isReady());
            assertTrue(optimizer.isResultAvailable());
            verify(iterationListener, atLeastOnce()).onIterationCompleted(any(), anyInt(), any());

            final var result = optimizer.getResult();

            // check that function at estimated result and at true minimum have
            // almost the same value
            final var valueMin = evaluate(minimum);
            final var valueResult = evaluate(result);

            assertEquals(valueMin, valueResult, ABSOLUTE_ERROR);
        }
    }

    /**
     * Regression test: the Polak-Ribiere coefficient must be sum((g_new - g_old) * g_new) / sum(g_old^2). A missing
     * parenthesis previously computed sum(g_new - g_old * g_new), which adds the plain sum of gradient components.
     * That term does not scale with the squared gradient, so on a quadratic with small gradients it inflates the
     * coefficient and spoils the conjugate directions. On an n-dimensional quadratic, conjugate gradient with an
     * accurate line search converges in about n iterations.
     *
     * @throws Throwable if any error occurs.
     */
    @Test
    void minimize_whenQuadraticWithPolakRibiere_convergesInFewIterations() throws Throwable {
        final double[][] a = {
                {4.0, 1.0, 0.0, 0.0},
                {1.0, 3.0, 0.5, 0.0},
                {0.0, 0.5, 2.0, 0.3},
                {0.0, 0.0, 0.3, 1.0}};
        final double[] expectedMinimum = {1.0, -2.0, 3.0, -4.0};
        final var n = expectedMinimum.length;

        final MultiDimensionFunctionEvaluatorListener quadratic = point -> {
            var value = 0.0;
            for (var i = 0; i < n; i++) {
                for (var j = 0; j < n; j++) {
                    value += (point[i] - expectedMinimum[i]) * a[i][j] * (point[j] - expectedMinimum[j]);
                }
            }
            return QUADRATIC_HALF * QUADRATIC_SCALE * value;
        };
        final GradientFunctionEvaluatorListener quadraticGradient = (point, result) -> {
            for (var i = 0; i < n; i++) {
                var value = 0.0;
                for (var j = 0; j < n; j++) {
                    value += a[i][j] * (point[j] - expectedMinimum[j]);
                }
                result[i] = QUADRATIC_SCALE * value;
            }
        };

        final var optimizer = new DerivativeConjugateGradientMultiOptimizer();
        optimizer.setListener(quadratic);
        optimizer.setGradientListener(quadraticGradient);
        optimizer.setStartPoint(QUADRATIC_START_POINT.clone());
        optimizer.setTolerance(QUADRATIC_TOLERANCE);
        optimizer.setUsePolakRibiere(true);

        optimizer.minimize();

        assertTrue(optimizer.getIterations() <= n + 1,
                "expected at most " + (n + 1) + " iterations, got " + optimizer.getIterations());
        final var result = optimizer.getResult();
        for (var i = 0; i < n; i++) {
            assertEquals(expectedMinimum[i], result[i], QUADRATIC_ERROR);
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
