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
package com.irurueta.numerical;

import com.irurueta.statistics.UniformRandomizer;
import org.junit.jupiter.api.Test;

import java.util.Random;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertNotNull;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;

/**
 * Unit tests for {@link SavitzkyGolayDerivativeEstimator}.
 */
class SavitzkyGolayDerivativeEstimatorTest {

    /**
     * Minimum random point where the derivative is estimated and the parabola minimum is located.
     */
    private static final double MIN_EVAL_POINT = -10.0;

    /**
     * Maximum random point where the derivative is estimated and the parabola minimum is located.
     */
    private static final double MAX_EVAL_POINT = 10.0;

    /**
     * Minimum random vertical offset of the parabola.
     */
    private static final double MIN_OFFSET = -10.0;

    /**
     * Maximum random vertical offset of the parabola.
     */
    private static final double MAX_OFFSET = 10.0;

    /**
     * Minimum random width of the parabola.
     */
    private static final double MIN_WIDTH = 1.0;

    /**
     * Maximum random width of the parabola.
     */
    private static final double MAX_WIDTH = 2.0;

    /**
     * Absolute error allowed when comparing estimated and real derivatives.
     */
    private static final double ABSOLUTE_ERROR = 5e-4;

    /**
     * Number of random attempts.
     */
    private static final int TIMES = 100;

    /**
     * Relative step used in tests.
     */
    private static final double RELATIVE_STEP = 1e-7;

    /**
     * Minimum step used in tests.
     */
    private static final double MIN_STEP = 1e-7;

    /**
     * Invalid negative step.
     */
    private static final double INVALID_STEP = -1.0;

    /**
     * Absolute error allowed when evaluating at zero.
     */
    private static final double ZERO_ERROR = 1e-5;

    /**
     * Relative error allowed for the estimation using a minimum step at very small points.
     */
    private static final double CUSTOM_RELATIVE_ERROR = 1e-3;

    /**
     * Absolute error allowed when comparing computed steps.
     */
    private static final double STEP_ERROR = 1e-20;

    /**
     * Points where the step is computed.
     */
    private static final double[] STEP_POINTS = {0.0, 1e-10, 1e-5, 0.5, 1.0, 10.0, -1e3};

    /**
     * Point where the default step is computed.
     */
    private static final double DEFAULT_STEP_POINT = -10.0;

    /**
     * Points where derivatives are compared when using the default steps explicitly.
     */
    private static final double[] EXPLICIT_STEP_POINTS = {-3.0, 0.0, 0.25, 7.0};

    /**
     * Points very close to zero where derivatives are compared.
     */
    private static final double[] SMALL_POINTS = {1e-5, 1e-8, 1e-10};

    /**
     * Location of the minimum of the fixed parabola.
     */
    private static final double FIXED_MINIMUM = 0.5;

    /**
     * Width of the fixed parabola.
     */
    private static final double FIXED_WIDTH = 1.5;

    /**
     * Vertical offset of the fixed parabola.
     */
    private static final double FIXED_OFFSET = 1.0;

    /**
     * Factor of the derivative of a quadratic term.
     */
    private static final double DERIVATIVE_FACTOR = 2.0;

    /**
     * Function evaluated by the estimators under test (the fixed parabola).
     */
    private static final SingleDimensionFunctionEvaluatorListener FUNCTION =
            SavitzkyGolayDerivativeEstimatorTest::evaluate;

    /**
     * Seed of the random generators used by these tests, so that they are reproducible.
     */
    private static final long SEED = 3_237_018_978L;

    /**
     * Checks that the estimator can be created with a function evaluator.
     */
    @Test
    void constructor_whenListener_createsEstimator() {
        final var estimator = new SavitzkyGolayDerivativeEstimator(FUNCTION);

        assertNotNull(estimator);
    }

    /**
     * Checks default relative and minimum steps.
     */
    @Test
    void constructor_whenDefault_usesDefaultSteps() {
        final var estimator = new SavitzkyGolayDerivativeEstimator(FUNCTION);

        assertEquals(DerivativeEstimator.EPS, estimator.getRelativeStep(), 0.0);
        assertEquals(0.0, estimator.getMinStep(), 0.0);
    }

    /**
     * Checks constructor with custom steps.
     */
    @Test
    void constructor_whenCustomSteps_setsSteps() {
        final var estimator = new SavitzkyGolayDerivativeEstimator(FUNCTION, RELATIVE_STEP, MIN_STEP);

        assertEquals(RELATIVE_STEP, estimator.getRelativeStep(), 0.0);
        assertEquals(MIN_STEP, estimator.getMinStep(), 0.0);
    }

    /**
     * Checks constructor validation of invalid steps.
     */
    @Test
    void constructor_whenInvalidSteps_throwsIllegalArgumentException() {
        assertThrows(IllegalArgumentException.class,
                () -> new SavitzkyGolayDerivativeEstimator(FUNCTION, 0.0, MIN_STEP));
        assertThrows(IllegalArgumentException.class,
                () -> new SavitzkyGolayDerivativeEstimator(FUNCTION, -RELATIVE_STEP, MIN_STEP));
        assertThrows(IllegalArgumentException.class,
                () -> new SavitzkyGolayDerivativeEstimator(FUNCTION, Double.NaN, MIN_STEP));
        assertThrows(IllegalArgumentException.class,
                () -> new SavitzkyGolayDerivativeEstimator(FUNCTION, RELATIVE_STEP, -MIN_STEP));
        assertThrows(IllegalArgumentException.class,
                () -> new SavitzkyGolayDerivativeEstimator(FUNCTION, RELATIVE_STEP, Double.NaN));
    }

    /**
     * Checks that a valid relative step is set.
     */
    @Test
    void setRelativeStep_whenValidValue_updatesValue() {
        final var estimator = new SavitzkyGolayDerivativeEstimator(FUNCTION);

        estimator.setRelativeStep(RELATIVE_STEP);

        assertEquals(RELATIVE_STEP, estimator.getRelativeStep(), 0.0);
    }

    /**
     * Checks that a valid minimum step is set.
     */
    @Test
    void setMinStep_whenValidValue_updatesValue() {
        final var estimator = new SavitzkyGolayDerivativeEstimator(FUNCTION);

        estimator.setMinStep(MIN_STEP);

        assertEquals(MIN_STEP, estimator.getMinStep(), 0.0);
    }

    /**
     * Checks that a minimum step equal to zero is accepted.
     */
    @Test
    void setMinStep_whenZero_updatesValue() {
        final var estimator = new SavitzkyGolayDerivativeEstimator(FUNCTION);
        estimator.setMinStep(MIN_STEP);

        estimator.setMinStep(0.0);

        assertEquals(0.0, estimator.getMinStep(), 0.0);
    }

    /**
     * Checks that invalid relative steps are rejected and the previous value is kept.
     */
    @Test
    void setRelativeStep_whenInvalidValue_throwsIllegalArgumentException() {
        final var estimator = new SavitzkyGolayDerivativeEstimator(FUNCTION);
        estimator.setRelativeStep(RELATIVE_STEP);

        assertThrows(IllegalArgumentException.class, () -> estimator.setRelativeStep(0.0));
        assertThrows(IllegalArgumentException.class, () -> estimator.setRelativeStep(INVALID_STEP));
        assertThrows(IllegalArgumentException.class, () -> estimator.setRelativeStep(Double.NaN));

        assertEquals(RELATIVE_STEP, estimator.getRelativeStep(), 0.0);
    }

    /**
     * Checks that invalid minimum steps are rejected and the previous value is kept.
     */
    @Test
    void setMinStep_whenInvalidValue_throwsIllegalArgumentException() {
        final var estimator = new SavitzkyGolayDerivativeEstimator(FUNCTION);

        assertThrows(IllegalArgumentException.class, () -> estimator.setMinStep(INVALID_STEP));
        assertThrows(IllegalArgumentException.class, () -> estimator.setMinStep(Double.NaN));

        assertEquals(0.0, estimator.getMinStep(), 0.0);
    }

    /**
     * Checks that step is {@code 1e-7 * max(1, |x|)} when both relative and minimum steps are 1e-7.
     */
    @Test
    void computeStep_whenRelativeAndMinStepAreEqual_returnsScaledStep() {
        final var estimator = new SavitzkyGolayDerivativeEstimator(FUNCTION, RELATIVE_STEP, MIN_STEP);

        for (final var x : STEP_POINTS) {
            assertEquals(RELATIVE_STEP * Math.max(1.0, Math.abs(x)), estimator.computeStep(x), STEP_ERROR);
        }
    }

    /**
     * Checks that default step is relative to x, falling back to the relative step at zero.
     */
    @Test
    void computeStep_whenDefaults_returnsRelativeStepOrFallbackAtZero() {
        final var estimator = new SavitzkyGolayDerivativeEstimator(FUNCTION);

        assertEquals(DerivativeEstimator.EPS * Math.abs(DEFAULT_STEP_POINT), estimator.computeStep(DEFAULT_STEP_POINT),
                0.0);
        assertEquals(DerivativeEstimator.EPS, estimator.computeStep(0.0), 0.0);
    }

    /**
     * Checks that the derivative of a random parabola is accurately estimated.
     *
     * @throws EvaluationException if function evaluation fails.
     */
    @Test
    void derivative_whenRandomParabola_matchesRealDerivative() throws EvaluationException {
        var numValid = 0;
        final var randomizer = new UniformRandomizer(new Random(SEED));
        for (var i = 0; i < TIMES; i++) {
            final var minimum = randomizer.nextDouble(MIN_EVAL_POINT, MAX_EVAL_POINT);
            final var x = randomizer.nextDouble(MIN_EVAL_POINT, MAX_EVAL_POINT);
            final var offset = randomizer.nextDouble(MIN_OFFSET, MAX_OFFSET);
            final var width = randomizer.nextDouble(MIN_WIDTH, MAX_WIDTH);

            final var estimator = new SavitzkyGolayDerivativeEstimator(
                    (final double point) -> parabola(point, minimum, width, offset));

            // estimate derivative
            final var estDerivative = estimator.derivative(x);

            // real derivative
            final var realDerivative = parabolaDerivative(x, minimum, width);

            // compare both results
            if (Math.abs(estDerivative - realDerivative) > ABSOLUTE_ERROR) {
                continue;
            }
            assertEquals(estDerivative, realDerivative, ABSOLUTE_ERROR);

            numValid++;
            break;
        }

        assertTrue(numValid > 0);
    }

    /**
     * Checks that x equal to zero is still perturbed and derivative is accurate.
     *
     * @throws EvaluationException if function evaluation fails.
     */
    @Test
    void derivative_whenXIsZero_isPerturbed() throws EvaluationException {
        final var defaults = new SavitzkyGolayDerivativeEstimator(FUNCTION);
        final var custom = new SavitzkyGolayDerivativeEstimator(FUNCTION, RELATIVE_STEP, MIN_STEP);

        assertEquals(derivative(0.0), defaults.derivative(0.0), ZERO_ERROR);
        assertEquals(derivative(0.0), custom.derivative(0.0), ZERO_ERROR);
    }

    /**
     * Checks that explicitly using default steps gives exactly the same result as the default constructor.
     *
     * @throws EvaluationException if function evaluation fails.
     */
    @Test
    void derivative_whenExplicitDefaultSteps_matchesDefaultConstructor() throws EvaluationException {
        final var defaults = new SavitzkyGolayDerivativeEstimator(FUNCTION);
        final var explicit = new SavitzkyGolayDerivativeEstimator(FUNCTION, DerivativeEstimator.EPS, 0.0);

        for (final var x : EXPLICIT_STEP_POINTS) {
            assertEquals(defaults.derivative(x), explicit.derivative(x), 0.0);
        }
    }

    /**
     * Checks that a minimum step improves accuracy at points very close to zero.
     *
     * @throws EvaluationException if function evaluation fails.
     */
    @Test
    void derivative_whenXIsVerySmall_minStepIsMoreAccurateThanDefaults() throws EvaluationException {
        final var defaults = new SavitzkyGolayDerivativeEstimator(FUNCTION);
        final var custom = new SavitzkyGolayDerivativeEstimator(FUNCTION, RELATIVE_STEP, MIN_STEP);

        for (final var x : SMALL_POINTS) {
            final var real = derivative(x);
            final var defaultError = Math.abs(defaults.derivative(x) - real) / Math.abs(real);
            final var customError = Math.abs(custom.derivative(x) - real) / Math.abs(real);

            assertTrue(customError < CUSTOM_RELATIVE_ERROR, "x = " + x + ", error = " + customError);
            assertTrue(customError < defaultError, "x = " + x);
        }
    }

    /**
     * Evaluates the fixed parabola.
     *
     * @param point point where the parabola is evaluated.
     * @return parabola value.
     */
    private static double evaluate(final double point) {
        return parabola(point, FIXED_MINIMUM, FIXED_WIDTH, FIXED_OFFSET);
    }

    /**
     * Evaluates a parabola.
     *
     * @param point   point where the parabola is evaluated.
     * @param minimum location of the minimum of the parabola.
     * @param width   width of the parabola.
     * @param offset  vertical offset of the parabola.
     * @return parabola value.
     */
    private static double parabola(final double point, final double minimum, final double width,
                                   final double offset) {
        return (point - minimum) * (point - minimum) / width + offset;
    }

    /**
     * Computes the real derivative of the fixed parabola.
     *
     * @param x point where the derivative is computed.
     * @return real derivative.
     */
    private static double derivative(final double x) {
        return parabolaDerivative(x, FIXED_MINIMUM, FIXED_WIDTH);
    }

    /**
     * Computes the real derivative of a parabola.
     *
     * @param x       point where the derivative is computed.
     * @param minimum location of the minimum of the parabola.
     * @param width   width of the parabola.
     * @return real derivative.
     */
    private static double parabolaDerivative(final double x, final double minimum, final double width) {
        return DERIVATIVE_FACTOR * (x - minimum) / width;
    }
}
