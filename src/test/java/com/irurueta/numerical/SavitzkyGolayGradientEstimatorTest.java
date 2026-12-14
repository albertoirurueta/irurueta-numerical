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

import java.util.ArrayList;
import java.util.List;
import java.util.Random;
import java.util.function.Function;

import static org.junit.jupiter.api.Assertions.assertArrayEquals;
import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertFalse;
import static org.junit.jupiter.api.Assertions.assertNotEquals;
import static org.junit.jupiter.api.Assertions.assertNotNull;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;

/**
 * Unit tests for {@link SavitzkyGolayGradientEstimator}.
 */
class SavitzkyGolayGradientEstimatorTest {

    /**
     * Minimum random number of dimensions.
     */
    private static final int MIN_DIMS = 1;

    /**
     * Maximum random number of dimensions (exclusive).
     */
    private static final int MAX_DIMS = 3;

    /**
     * Minimum random value of points and paraboloid minimum.
     */
    private static final double MIN_EVAL_POINT = -10.0;

    /**
     * Maximum random value of points and paraboloid minimum.
     */
    private static final double MAX_EVAL_POINT = 10.0;

    /**
     * Seed of the random generator used by the random paraboloid test, so that it is reproducible.
     */
    private static final long SEED = 1_618_033_988L;

    /**
     * Smallest absolute value of each coordinate of the random evaluation point. With the default settings
     * (relative step only, no minimum step) the step collapses for coordinates close to zero and precision is
     * lost, as documented in {@link GradientEstimator}; small values are covered by the minimum-step tests.
     */
    private static final double MIN_ABS_EVAL_POINT = 0.01;

    /**
     * Allowed error of the estimated gradient, relative to the magnitude of the real gradient.
     */
    private static final double RELATIVE_GRADIENT_ERROR = 1e-3;

    /**
     * Minimum random paraboloid offset.
     */
    private static final double MIN_OFFSET = -10.0;

    /**
     * Maximum random paraboloid offset.
     */
    private static final double MAX_OFFSET = 10.0;

    /**
     * Minimum random paraboloid width.
     */
    private static final double MIN_WIDTH = 1.0;

    /**
     * Maximum random paraboloid width.
     */
    private static final double MAX_WIDTH = 2.0;

    /**
     * Absolute error allowed when comparing estimated and real gradients.
     */
    private static final double ABSOLUTE_ERROR = 1e-2;

    /**
     * Number of random repetitions.
     */
    private static final int TIMES = 100;

    /**
     * Relative step and minimum step used to obtain steps equal to 1e-7 * max(1, |x|).
     */
    private static final double CUSTOM_STEP = 1e-7;

    /**
     * Minimum step used when it must differ from the relative step.
     */
    private static final double CUSTOM_MIN_STEP = 2.0 * CUSTOM_STEP;

    /**
     * Exponent of the paraboloid terms, also the factor of their derivative.
     */
    private static final double EXPONENT = 2.0;

    /**
     * Function evaluated by the estimators under test when the function itself is irrelevant.
     */
    private static final MultiDimensionFunctionEvaluatorListener EXP_FUNCTION =
            SavitzkyGolayGradientEstimatorTest::exp;

    /**
     * Machine precision constant used by default as relative step.
     */
    private static final double DEFAULT_EPS = GradientEstimator.EPS;

    /**
     * Position, among the points evaluated by the estimator, of the first perturbed one.
     */
    private static final int PERTURBED_INDEX = 1;

    /**
     * Relative tolerance when comparing expected steps with the steps actually applied.
     */
    private static final double RELATIVE_STEP_ERROR = 1e-6;

    /**
     * Small non-zero parameter values where default steps collapse.
     */
    private static final double[] SMALL_VALUES = {1e-5, 1e-8, 1e-10};

    /**
     * Parameter values used to check computed steps.
     */
    private static final double[] STEP_VALUES = {0.0, 1e-9, 1e-3, 1.0, 50.0, -50.0};

    /**
     * Maximum error expected when minimum step is configured.
     */
    private static final double SMALL_VALUE_ERROR = 1e-3;

    /**
     * Checks that the estimator can be created with a function evaluator.
     */
    @Test
    void constructor_whenListener_createsEstimator() {
        final var estimator = new SavitzkyGolayGradientEstimator(EXP_FUNCTION);

        assertNotNull(estimator);
    }

    /**
     * Checks that the gradient of a random paraboloid is accurately estimated.
     *
     * @throws EvaluationException if an error occurs.
     */
    @Test
    void gradient_whenRandomParaboloid_matchesRealGradient() throws EvaluationException {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        for (var t = 0; t < TIMES; t++) {
            final var ndims = randomizer.nextInt(MIN_DIMS, MAX_DIMS);

            final var minimum = new double[ndims];
            final var point = new double[ndims];
            randomizer.fill(minimum, MIN_EVAL_POINT, MAX_EVAL_POINT);
            fillAwayFromZero(randomizer, point);
            final var offset = randomizer.nextDouble(MIN_OFFSET, MAX_OFFSET);
            final var width = new double[ndims];
            randomizer.fill(width, MIN_WIDTH, MAX_WIDTH);

            final var estimator = new SavitzkyGolayGradientEstimator(
                    (final double[] p) -> paraboloid(p, minimum, width, offset));

            final var gradient1 = estimator.gradient(point);
            final var gradient2 = new double[ndims];
            estimator.gradient(point, gradient2);

            // check correctness
            final var gradient3 = paraboloidGradient(point, minimum, width);

            assertEquals(gradient1.length, ndims);
            assertEquals(gradient2.length, ndims);
            assertEquals(gradient3.length, ndims);
            for (var i = 0; i < ndims; i++) {
                // gradients reach 1e5, so the tolerance is relative to their magnitude
                final var tolerance = RELATIVE_GRADIENT_ERROR * Math.max(1.0, Math.abs(gradient3[i]));
                assertEquals(gradient3[i], gradient1[i], tolerance);
                assertEquals(gradient3[i], gradient2[i], tolerance);
                assertEquals(gradient1[i], gradient2[i], 0.0);
            }
        }
    }

    /**
     * Checks default settings.
     */
    @Test
    void constructor_whenDefault_hasDefaultSettings() {
        final var estimator = new SavitzkyGolayGradientEstimator(EXP_FUNCTION);

        assertEquals(DEFAULT_EPS, estimator.getRelativeStep(), 0.0);
        assertEquals(0.0, estimator.getMinStep(), 0.0);
    }

    /**
     * Checks that settings are stored by the constructor.
     */
    @Test
    void constructor_whenCustomSettings_setsValues() {
        final var estimator = new SavitzkyGolayGradientEstimator(EXP_FUNCTION, CUSTOM_STEP, CUSTOM_MIN_STEP);

        assertEquals(CUSTOM_STEP, estimator.getRelativeStep(), 0.0);
        assertEquals(CUSTOM_MIN_STEP, estimator.getMinStep(), 0.0);
    }

    /**
     * Checks that an invalid relative step is rejected by the constructor.
     */
    @Test
    void constructor_whenInvalidRelativeStep_throwsIllegalArgumentException() {
        assertThrows(IllegalArgumentException.class, () -> new SavitzkyGolayGradientEstimator(EXP_FUNCTION, 0.0, 0.0));
        assertThrows(IllegalArgumentException.class,
                () -> new SavitzkyGolayGradientEstimator(EXP_FUNCTION, -CUSTOM_STEP, 0.0));
        assertThrows(IllegalArgumentException.class,
                () -> new SavitzkyGolayGradientEstimator(EXP_FUNCTION, Double.NaN, 0.0));
    }

    /**
     * Checks that an invalid minimum step is rejected by the constructor.
     */
    @Test
    void constructor_whenInvalidMinStep_throwsIllegalArgumentException() {
        assertThrows(IllegalArgumentException.class,
                () -> new SavitzkyGolayGradientEstimator(EXP_FUNCTION, CUSTOM_STEP, -CUSTOM_STEP));
        assertThrows(IllegalArgumentException.class,
                () -> new SavitzkyGolayGradientEstimator(EXP_FUNCTION, CUSTOM_STEP, Double.NaN));
    }

    /**
     * Checks that relative step can be set and invalid values are rejected leaving the value unchanged.
     */

    /**
     * Checks that a valid relative step is set.
     */
    @Test
    void setRelativeStep_whenValidValue_updatesValue() {
        final var estimator = new SavitzkyGolayGradientEstimator(EXP_FUNCTION);

        estimator.setRelativeStep(CUSTOM_STEP);

        assertEquals(CUSTOM_STEP, estimator.getRelativeStep(), 0.0);
    }

    /**
     * Checks that invalid relative steps are rejected leaving the value unchanged.
     */
    @Test
    void setRelativeStep_whenInvalidValue_throwsIllegalArgumentException() {
        final var estimator = new SavitzkyGolayGradientEstimator(EXP_FUNCTION);
        estimator.setRelativeStep(CUSTOM_STEP);

        assertThrows(IllegalArgumentException.class, () -> estimator.setRelativeStep(0.0));
        assertThrows(IllegalArgumentException.class, () -> estimator.setRelativeStep(-CUSTOM_STEP));
        assertThrows(IllegalArgumentException.class, () -> estimator.setRelativeStep(Double.NaN));
        assertEquals(CUSTOM_STEP, estimator.getRelativeStep(), 0.0);
    }

    /**
     * Checks that a valid minimum step is set.
     */
    @Test
    void setMinStep_whenValidValue_updatesValue() {
        final var estimator = new SavitzkyGolayGradientEstimator(EXP_FUNCTION);

        estimator.setMinStep(CUSTOM_STEP);

        assertEquals(CUSTOM_STEP, estimator.getMinStep(), 0.0);
    }

    /**
     * Checks that a minimum step equal to zero is accepted.
     */
    @Test
    void setMinStep_whenZero_updatesValue() {
        final var estimator = new SavitzkyGolayGradientEstimator(EXP_FUNCTION);
        estimator.setMinStep(CUSTOM_STEP);

        estimator.setMinStep(0.0);

        assertEquals(0.0, estimator.getMinStep(), 0.0);
    }

    /**
     * Checks that invalid minimum steps are rejected leaving the value unchanged.
     */
    @Test
    void setMinStep_whenInvalidValue_throwsIllegalArgumentException() {
        final var estimator = new SavitzkyGolayGradientEstimator(EXP_FUNCTION);

        assertThrows(IllegalArgumentException.class, () -> estimator.setMinStep(-CUSTOM_STEP));
        assertThrows(IllegalArgumentException.class, () -> estimator.setMinStep(Double.NaN));
        assertEquals(0.0, estimator.getMinStep(), 0.0);
    }

    /**
     * Checks that minimum step can be set and invalid values are rejected leaving the value unchanged.
     */

    /**
     * Checks that with relative and minimum steps equal to 1e-7 the step is 1e-7 * max(1, |x|).
     *
     * @throws EvaluationException if function cannot be evaluated.
     */
    @Test
    void gradient_whenCustomSettings_usesRelativeStepWithMinimum() throws EvaluationException {
        for (final var x : STEP_VALUES) {
            final var points = evaluatedPoints(
                    (final var listener) -> new SavitzkyGolayGradientEstimator(listener, CUSTOM_STEP, CUSTOM_STEP), x);

            final var expected = CUSTOM_STEP * Math.max(1.0, Math.abs(x));
            final var applied = points.get(PERTURBED_INDEX) - x;
            assertEquals(expected, applied, expected * RELATIVE_STEP_ERROR);
        }
    }

    /**
     * Checks that with default settings the step is EPS * |x|, and EPS when x is zero.
     *
     * @throws EvaluationException if function cannot be evaluated.
     */
    @Test
    void gradient_whenDefaultSettings_usesLegacyStep() throws EvaluationException {
        for (final var x : STEP_VALUES) {
            final var points = evaluatedPoints(
                    (final var listener) -> new SavitzkyGolayGradientEstimator(listener), x);

            final var expected = x == 0.0 ? DEFAULT_EPS : DEFAULT_EPS * Math.abs(x);
            final var applied = points.get(PERTURBED_INDEX) - x;
            assertEquals(expected, applied, expected * RELATIVE_STEP_ERROR);
        }
    }

    /**
     * Checks that explicitly providing default settings gives identical results to the default constructor.
     *
     * @throws EvaluationException if function cannot be evaluated.
     */
    @Test
    void gradient_whenExplicitDefaultSettings_resultsAreIdentical() throws EvaluationException {
        final MultiDimensionFunctionEvaluatorListener listener = SavitzkyGolayGradientEstimatorTest::exp;
        final var defaultEstimator = new SavitzkyGolayGradientEstimator(listener);
        final var explicitEstimator = new SavitzkyGolayGradientEstimator(listener, DEFAULT_EPS, 0.0);

        for (final var x : STEP_VALUES) {
            final var point = new double[]{x};
            assertArrayEquals(defaultEstimator.gradient(point), explicitEstimator.gradient(point), 0.0);
        }
    }

    /**
     * Checks that a zero valued parameter is still perturbed, both with default and custom settings.
     *
     * @throws EvaluationException if function cannot be evaluated.
     */
    @Test
    void gradient_whenZeroParameter_isStillPerturbed() throws EvaluationException {
        final var defaultPoints = evaluatedPoints(
                (final var listener) -> new SavitzkyGolayGradientEstimator(listener), 0.0);
        assertNotEquals(0.0, defaultPoints.get(PERTURBED_INDEX), 0.0);

        final var customPoints = evaluatedPoints(
                (final var listener) -> new SavitzkyGolayGradientEstimator(listener, CUSTOM_STEP, 0.0), 0.0);
        assertNotEquals(0.0, customPoints.get(PERTURBED_INDEX), 0.0);
        assertEquals(CUSTOM_STEP, customPoints.get(PERTURBED_INDEX), CUSTOM_STEP * RELATIVE_STEP_ERROR);

        final var minPoints = evaluatedPoints(
                (final var listener) -> new SavitzkyGolayGradientEstimator(listener, DEFAULT_EPS, CUSTOM_STEP), 0.0);
        assertEquals(CUSTOM_STEP, minPoints.get(PERTURBED_INDEX), CUSTOM_STEP * RELATIVE_STEP_ERROR);
    }

    /**
     * Checks that for small non-zero parameters a minimum step is more accurate than default settings.
     *
     * @throws EvaluationException if function cannot be evaluated.
     */
    @Test
    void gradient_whenSmallParameterAndMinStep_isMoreAccurateThanDefault() throws EvaluationException {
        final MultiDimensionFunctionEvaluatorListener listener = SavitzkyGolayGradientEstimatorTest::exp;
        for (final var x : SMALL_VALUES) {
            final var defaultError = expError(new SavitzkyGolayGradientEstimator(listener), x);
            final var minStepError = expError(
                    new SavitzkyGolayGradientEstimator(listener, CUSTOM_STEP, CUSTOM_STEP), x);

            assertTrue(minStepError < SMALL_VALUE_ERROR, "x=" + x + " error=" + minStepError);
            assertFalse(defaultError <= minStepError, "x=" + x + " default=" + defaultError);
        }
    }

    /**
     * Evaluates a paraboloid.
     *
     * @param point   point where the paraboloid is evaluated.
     * @param minimum location of the minimum of the paraboloid.
     * @param width   width of the paraboloid along each dimension.
     * @param offset  vertical offset of the paraboloid.
     * @return paraboloid value.
     */
    private static double paraboloid(final double[] point, final double[] minimum, final double[] width,
                                     final double offset) {
        final var dims = Math.min(Math.min(point.length, minimum.length), width.length);

        var value = 1.0;
        for (var i = 0; i < dims; i++) {
            value *= Math.pow(point[i] - minimum[i], EXPONENT) / width[i];
        }

        value += offset;

        return value;
    }

    /**
     * Computes the real gradient of a paraboloid.
     *
     * @param params  point where the gradient is computed.
     * @param minimum location of the minimum of the paraboloid.
     * @param width   width of the paraboloid along each dimension.
     * @return real gradient.
     */
    private static double[] paraboloidGradient(final double[] params, final double[] minimum, final double[] width) {
        final var dims = Math.min(Math.min(params.length, minimum.length), width.length);

        final var gradient = new double[dims];

        for (var j = 0; j < dims; j++) {
            var value = 1.0;
            for (var i = 0; i < dims; i++) {
                if (i != j) {
                    value *= Math.pow(params[i] - minimum[i], EXPONENT) / width[i];
                } else {
                    value *= EXPONENT * (params[i] - minimum[i]) / width[i];
                }
            }

            gradient[j] = value;
        }

        return gradient;
    }

    /**
     * Evaluates exp(x) on the first coordinate of provided point.
     *
     * @param point point to evaluate.
     * @return evaluated value.
     */
    private static double exp(final double[] point) {
        return Math.exp(point[0]);
    }

    /**
     * Estimates the gradient of exp(x) at provided value using provided estimator factory and returns
     * the absolute error respect to the analytical gradient.
     *
     * @param estimator estimator to be used.
     * @param x         point where gradient is estimated.
     * @return absolute error.
     * @throws EvaluationException if function cannot be evaluated.
     */
    private static double expError(final GradientEstimator estimator, final double x) throws EvaluationException {
        final var gradient = estimator.gradient(new double[]{x});
        return Math.abs(gradient[0] - Math.exp(x));
    }

    /**
     * Gets the first coordinate of the points where a function is evaluated when estimating the gradient
     * at provided value.
     *
     * @param factory factory creating the estimator from a recording listener.
     * @param x       point where gradient is estimated.
     * @return list containing the first coordinate of each evaluated point, in evaluation order.
     * @throws EvaluationException if function cannot be evaluated.
     */
    private static List<Double> evaluatedPoints(
            final Function<MultiDimensionFunctionEvaluatorListener, GradientEstimator> factory,
            final double x) throws EvaluationException {
        final var points = new ArrayList<Double>();
        final MultiDimensionFunctionEvaluatorListener recorder = (final double[] point) -> {
            points.add(point[0]);
            return exp(point);
        };
        factory.apply(recorder).gradient(new double[]{x});
        return points;
    }

    /**
     * Fills provided point with random coordinates whose absolute value lies between
     * {@link #MIN_ABS_EVAL_POINT} and {@link #MAX_EVAL_POINT}, with a random sign.
     *
     * @param randomizer randomizer to use.
     * @param point      point to be filled.
     */
    private static void fillAwayFromZero(final UniformRandomizer randomizer, final double[] point) {
        for (var i = 0; i < point.length; i++) {
            final var magnitude = randomizer.nextDouble(MIN_ABS_EVAL_POINT, MAX_EVAL_POINT);
            point[i] = randomizer.nextBoolean() ? magnitude : -magnitude;
        }
    }
}
