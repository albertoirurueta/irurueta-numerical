/*
 * Copyright (C) 2015 Alberto Irurueta Carro (alberto@irurueta.com)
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

import com.irurueta.algebra.Matrix;
import com.irurueta.algebra.WrongSizeException;
import com.irurueta.statistics.UniformRandomizer;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

import java.util.ArrayList;
import java.util.List;
import java.util.Random;
import java.util.concurrent.atomic.AtomicInteger;
import java.util.function.IntSupplier;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertNotEquals;
import static org.junit.jupiter.api.Assertions.assertNotNull;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;

/**
 * Unit tests for {@link JacobianEstimator}.
 */
class JacobianEstimatorTest {

    /**
     * Minimum random number of dimensions.
     */
    private static final int MIN_DIMS = 2;

    /**
     * Maximum random number of dimensions (exclusive).
     */
    private static final int MAX_DIMS = 3;

    /**
     * Minimum random number of variables.
     */
    private static final int MIN_VARS = 1;

    /**
     * Maximum random number of variables (exclusive when random, inclusive when fixed).
     */
    private static final int MAX_VARS = 4;

    /**
     * Minimum random value of points and function minimums.
     */
    private static final double MIN_EVAL_POINT = -10.0;

    /**
     * Maximum random value of points and function minimums.
     */
    private static final double MAX_EVAL_POINT = 10.0;

    /**
     * Minimum random function offset.
     */
    private static final double MIN_OFFSET = 0.0;

    /**
     * Maximum random function offset.
     */
    private static final double MAX_OFFSET = 1.0;

    /**
     * Minimum random function width.
     */
    private static final double MIN_WIDTH = 1.0;

    /**
     * Maximum random function width.
     */
    private static final double MAX_WIDTH = 10.0;

    /**
     * Absolute error allowed when comparing estimated and real Jacobians.
     */
    private static final double ABSOLUTE_ERROR = 1e-1;

    /**
     * Number of random repetitions.
     */
    private static final int TIMES = 100;

    /**
     * Default relative step expected for a new estimator.
     */
    private static final double DEFAULT_RELATIVE_STEP = 1e-8;

    /**
     * Default minimum step expected for a new estimator.
     */
    private static final double DEFAULT_MIN_STEP = 0.0;

    /**
     * Custom step used both as relative and as minimum step.
     */
    private static final double CUSTOM_STEP = 1e-7;

    /**
     * Custom minimum step that differs from the custom relative step.
     */
    private static final double CUSTOM_MIN_STEP = 2.0 * CUSTOM_STEP;

    /**
     * Tolerance when comparing a step with its nominal value, accounting for rounding of the perturbed parameter.
     */
    private static final double STEP_TOLERANCE = 1e-13;

    /**
     * Constant offset of the linear function used by the small parameter case.
     */
    private static final double LINEAR_OFFSET = 1.0;

    /**
     * Slope of the linear function used by the small parameter case.
     */
    private static final double LINEAR_SLOPE = 3.0;

    /**
     * Small parameter values used to compare the accuracy of different steps.
     */
    private static final double[] SMALL_PARAMETERS = {1e-5, 1e-7, 1e-10};

    /**
     * Maximum error expected from the estimation using a minimum step of {@link #CUSTOM_STEP}.
     */
    private static final double SMALL_PARAMETER_ERROR = 1e-6;

    /**
     * Number of dimensions used by tests recording perturbations.
     */
    private static final int RECORDING_DIMS = 3;

    /**
     * Point used to check that steps are scaled by the magnitude of each parameter.
     */
    private static final double[] SCALED_STEP_POINT = {0.5, -3.0, 20.0};

    /**
     * Exponent of the quadratic terms, also the factor of their derivative.
     */
    private static final double EXPONENT = 2.0;

    /**
     * Invalid negative step.
     */
    private static final double NEGATIVE_STEP = -1e-8;

    /**
     * Seed of the random generators used by these tests, so that they are reproducible.
     */
    private static final long SEED = 6_879_665_331L;

    /**
     * Checks that the estimator can be created with a function evaluator.
     */
    @Test
    void constructor_whenListener_createsEstimator() {
        final var estimator = new JacobianEstimator(linear());

        assertNotNull(estimator);
    }

    /**
     * Checks that a new estimator uses the default steps.
     */
    @Test
    void constructor_whenDefault_usesDefaultSteps() {
        final var estimator = new JacobianEstimator(linear());

        assertEquals(DEFAULT_RELATIVE_STEP, JacobianEstimator.EPS, 0.0);
        assertEquals(JacobianEstimator.EPS, estimator.getRelativeStep(), 0.0);
        assertEquals(DEFAULT_MIN_STEP, estimator.getMinStep(), 0.0);
    }

    /**
     * Checks that the constructor stores valid steps.
     */
    @Test
    void constructor_whenValidSteps_storesSteps() {
        final var estimator = new JacobianEstimator(linear(), CUSTOM_STEP, CUSTOM_MIN_STEP);

        assertEquals(CUSTOM_STEP, estimator.getRelativeStep(), 0.0);
        assertEquals(CUSTOM_MIN_STEP, estimator.getMinStep(), 0.0);
    }

    /**
     * Checks that the constructor rejects a non strictly positive relative step.
     *
     * @param relativeStep invalid relative step.
     */
    @ParameterizedTest
    @ValueSource(doubles = {0.0, NEGATIVE_STEP, Double.NaN, Double.POSITIVE_INFINITY})
    void constructor_whenInvalidRelativeStep_throwsIllegalArgumentException(final double relativeStep) {
        final var listener = linear();

        assertThrows(IllegalArgumentException.class, () -> new JacobianEstimator(listener, relativeStep, 0.0));
    }

    /**
     * Checks that the constructor rejects a negative minimum step.
     *
     * @param minStep invalid minimum step.
     */
    @ParameterizedTest
    @ValueSource(doubles = {NEGATIVE_STEP, Double.NaN, Double.POSITIVE_INFINITY})
    void constructor_whenInvalidMinStep_throwsIllegalArgumentException(final double minStep) {
        final var listener = linear();

        assertThrows(IllegalArgumentException.class, () -> new JacobianEstimator(listener, CUSTOM_STEP, minStep));
    }

    /**
     * Checks that a valid relative step is stored.
     */
    @Test
    void setRelativeStep_whenValidValue_updatesValue() {
        final var estimator = new JacobianEstimator(linear());

        estimator.setRelativeStep(CUSTOM_STEP);

        assertEquals(CUSTOM_STEP, estimator.getRelativeStep(), 0.0);
    }

    /**
     * Checks that a minimum step equal to zero is stored.
     */
    @Test
    void setMinStep_whenZero_updatesValue() {
        final var estimator = new JacobianEstimator(linear());
        estimator.setMinStep(CUSTOM_STEP);

        estimator.setMinStep(0.0);

        assertEquals(0.0, estimator.getMinStep(), 0.0);
    }

    /**
     * Checks that a valid minimum step is stored.
     */
    @Test
    void setMinStep_whenValidValue_updatesValue() {
        final var estimator = new JacobianEstimator(linear());

        estimator.setMinStep(CUSTOM_STEP);

        assertEquals(CUSTOM_STEP, estimator.getMinStep(), 0.0);
    }

    /**
     * Checks that the relative step setter rejects non strictly positive values and keeps previous value.
     *
     * @param relativeStep invalid relative step.
     */
    @ParameterizedTest
    @ValueSource(doubles = {0.0, NEGATIVE_STEP, Double.NaN, Double.POSITIVE_INFINITY})
    void setRelativeStep_whenInvalidValue_throwsIllegalArgumentException(final double relativeStep) {
        final var estimator = new JacobianEstimator(linear());

        assertThrows(IllegalArgumentException.class, () -> estimator.setRelativeStep(relativeStep));
        assertEquals(JacobianEstimator.EPS, estimator.getRelativeStep(), 0.0);
    }

    /**
     * Checks that the minimum step setter rejects negative values and keeps previous value.
     *
     * @param minStep invalid minimum step.
     */
    @ParameterizedTest
    @ValueSource(doubles = {NEGATIVE_STEP, Double.NaN, Double.POSITIVE_INFINITY})
    void setMinStep_whenInvalidValue_throwsIllegalArgumentException(final double minStep) {
        final var estimator = new JacobianEstimator(linear());

        assertThrows(IllegalArgumentException.class, () -> estimator.setMinStep(minStep));
        assertEquals(DEFAULT_MIN_STEP, estimator.getMinStep(), 0.0);
    }

    /**
     * Checks that the Jacobian of random quadratic functions is accurately estimated.
     *
     * @throws EvaluationException if function evaluation fails.
     * @throws WrongSizeException  if matrices cannot be created.
     */
    @Test
    void jacobian_whenRandomQuadraticFunction_matchesRealJacobian() throws EvaluationException, WrongSizeException {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        for (var t = 0; t < TIMES; t++) {
            final var ndims = randomizer.nextInt(MIN_DIMS, MAX_DIMS);
            final var nvars = randomizer.nextInt(MIN_VARS, MAX_VARS);

            final var minimums = Matrix.createWithUniformRandomValues(nvars, ndims, MIN_EVAL_POINT, MAX_EVAL_POINT);
            final var point = new double[ndims];
            randomizer.fill(point, MIN_EVAL_POINT, MAX_EVAL_POINT);
            final var offsets = new double[nvars];
            randomizer.fill(offsets, MIN_OFFSET, MAX_OFFSET);

            final var widths = Matrix.createWithUniformRandomValues(nvars, ndims, MIN_WIDTH, MAX_WIDTH);

            final var estimator = new JacobianEstimator(quadratic(minimums, widths, offsets));

            final var jacobian1 = estimator.jacobian(point);
            final var jacobian2 = new Matrix(nvars, ndims);
            estimator.jacobian(point, jacobian2);

            // check correctness
            final var jacobian3 = jacobian(point, minimums, widths, nvars);
            assertNotNull(jacobian3);
            for (var j = 0; j < nvars; j++) {
                for (var i = 0; i < ndims; i++) {
                    assertEquals(jacobian1.getElementAt(j, i), jacobian3.getElementAt(j, i), ABSOLUTE_ERROR);
                    assertEquals(jacobian2.getElementAt(j, i), jacobian3.getElementAt(j, i), ABSOLUTE_ERROR);
                }
            }
        }
    }

    /**
     * Checks that with default steps results are bit-for-bit equal to the original step rule.
     *
     * @throws EvaluationException if function evaluation fails.
     * @throws WrongSizeException  if matrices cannot be created.
     */
    @Test
    void jacobian_whenDefaultSteps_matchesOriginalRuleExactly() throws EvaluationException, WrongSizeException {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        for (var t = 0; t < TIMES; t++) {
            final var listener = zeroMinimumQuadratic(RECORDING_DIMS, MAX_VARS, null);
            final var point = new double[RECORDING_DIMS];
            randomizer.fill(point, MIN_EVAL_POINT, MAX_EVAL_POINT);
            point[0] = 0.0;

            final var estimator = new JacobianEstimator(listener);
            final var result = estimator.jacobian(point);
            final var expected = originalRuleJacobian(listener, point);

            for (var i = 0; i < MAX_VARS; i++) {
                for (var j = 0; j < RECORDING_DIMS; j++) {
                    assertEquals(expected.getElementAt(i, j), result.getElementAt(i, j), 0.0);
                }
            }
        }
    }

    /**
     * Checks that a parameter exactly equal to zero still gets a non-zero step with default values.
     *
     * @throws EvaluationException if function evaluation fails.
     * @throws WrongSizeException  if matrices cannot be created.
     */
    @Test
    void jacobian_whenParameterIsZeroAndDefaultSteps_usesNonZeroStep()
            throws EvaluationException, WrongSizeException {
        final var recordedPoints = new ArrayList<double[]>();
        final var point = new double[RECORDING_DIMS];
        final var estimator = new JacobianEstimator(zeroMinimumQuadratic(RECORDING_DIMS, 1, recordedPoints));

        estimator.jacobian(point);

        assertEquals(RECORDING_DIMS + 1, recordedPoints.size());
        for (var j = 0; j < RECORDING_DIMS; j++) {
            final var step = recordedPoints.get(j + 1)[j] - point[j];
            assertNotEquals(0.0, step);
            assertEquals(JacobianEstimator.EPS, step, 0.0);
        }
    }

    /**
     * Checks that using the same relative and minimum step yields a step of {@code step * max(1, |x|)}.
     *
     * @throws EvaluationException if function evaluation fails.
     * @throws WrongSizeException  if matrices cannot be created.
     */
    @Test
    void jacobian_whenRelativeAndMinStepAreEqual_usesStepTimesMaxOfOneAndAbsoluteValue()
            throws EvaluationException, WrongSizeException {
        final var recordedPoints = new ArrayList<double[]>();
        final var point = SCALED_STEP_POINT.clone();
        final var estimator = new JacobianEstimator(zeroMinimumQuadratic(RECORDING_DIMS, 1, recordedPoints),
                CUSTOM_STEP, CUSTOM_STEP);

        estimator.jacobian(point);

        assertEquals(RECORDING_DIMS + 1, recordedPoints.size());
        for (var j = 0; j < RECORDING_DIMS; j++) {
            final var step = recordedPoints.get(j + 1)[j] - point[j];
            final var expected = CUSTOM_STEP * Math.max(1.0, Math.abs(point[j]));
            assertEquals(expected, step, STEP_TOLERANCE);
        }
    }

    /**
     * Checks that for small parameters a minimum step is closer to the analytical Jacobian than defaults.
     *
     * @throws EvaluationException if function evaluation fails.
     */
    @Test
    void jacobian_whenSmallParametersAndMinStep_isMoreAccurateThanDefaults() throws EvaluationException {
        final var listener = linear();
        final var defaults = new JacobianEstimator(listener);
        final var withMinStep = new JacobianEstimator(listener, CUSTOM_STEP, CUSTOM_STEP);

        for (final var value : SMALL_PARAMETERS) {
            final var point = new double[]{value};

            final var defaultsError = Math.abs(defaults.jacobian(point).getElementAt(0, 0) - LINEAR_SLOPE);
            final var minStepError = Math.abs(withMinStep.jacobian(point).getElementAt(0, 0) - LINEAR_SLOPE);

            assertTrue(minStepError < defaultsError);
            assertTrue(minStepError < SMALL_PARAMETER_ERROR);
        }
    }

    /**
     * Checks that the estimator can be reused when the number of function variables changes.
     *
     * @throws EvaluationException if function evaluation fails.
     * @throws WrongSizeException  if matrices cannot be created.
     */
    @Test
    void jacobian_whenNumberOfVariablesChanges_resizesInternalBuffers()
            throws EvaluationException, WrongSizeException {
        final var point = new double[RECORDING_DIMS];
        final var numberOfVariables = new AtomicInteger(MIN_VARS);
        final var minimums = new Matrix(MAX_VARS, RECORDING_DIMS);
        final var widths = Matrix.createWithUniformRandomValues(MAX_VARS, RECORDING_DIMS, MIN_WIDTH, MAX_WIDTH);
        final var estimator = new JacobianEstimator(
                quadratic(minimums, widths, new double[MAX_VARS], numberOfVariables::get, null));

        assertEquals(MIN_VARS, estimator.jacobian(point).getRows());

        numberOfVariables.set(MAX_VARS);
        assertEquals(MAX_VARS, estimator.jacobian(point).getRows());
    }

    /**
     * Creates a function whose number of variables is the length of the offsets array.
     *
     * @param minimums matrix containing the location of the minimum of each variable along each dimension.
     * @param widths   matrix containing the width of each variable along each dimension.
     * @param offsets  vertical offset of each variable.
     * @return function evaluator.
     */
    private static MultiVariateFunctionEvaluatorListener quadratic(
            final Matrix minimums, final Matrix widths, final double[] offsets) {
        return quadratic(minimums, widths, offsets, () -> offsets.length, null);
    }

    /**
     * Creates a quadratic function, where each variable is a product of parabolas plus an offset.
     *
     * @param minimums          matrix containing the location of the minimum of each variable along each dimension.
     * @param widths            matrix containing the width of each variable along each dimension.
     * @param offsets           vertical offset of each variable.
     * @param numberOfVariables supplier of the number of variables of the function.
     * @param recordedPoints    when not null, every evaluated point is recorded here.
     * @return function evaluator.
     */
    private static MultiVariateFunctionEvaluatorListener quadratic(
            final Matrix minimums, final Matrix widths, final double[] offsets, final IntSupplier numberOfVariables,
            final List<double[]> recordedPoints) {
        return new MultiVariateFunctionEvaluatorListener() {
            @Override
            public void evaluate(final double[] point, final double[] result) {
                if (recordedPoints != null) {
                    recordedPoints.add(point.clone());
                }

                final var dims = Math.min(Math.min(point.length, minimums.getColumns()), widths.getColumns());
                final var vars = result.length;

                for (var j = 0; j < vars; j++) {
                    var value = 1.0;
                    for (var i = 0; i < dims; i++) {
                        value *= Math.pow(point[i] - minimums.getElementAt(j, i), EXPONENT)
                                / widths.getElementAt(j, i);
                    }

                    value += offsets[j];

                    result[j] = value;
                }
            }

            @Override
            public int getNumberOfVariables() {
                return numberOfVariables.getAsInt();
            }
        };
    }

    /**
     * Creates a quadratic function with all minimums located at the origin and zero offsets.
     *
     * @param dims           number of input dimensions.
     * @param vars           number of function variables.
     * @param recordedPoints when not null, every evaluated point is recorded here.
     * @return function evaluator.
     * @throws WrongSizeException if matrices cannot be created.
     */
    private static MultiVariateFunctionEvaluatorListener zeroMinimumQuadratic(
            final int dims, final int vars, final List<double[]> recordedPoints) throws WrongSizeException {
        final var minimums = new Matrix(vars, dims);
        final var widths = Matrix.createWithUniformRandomValues(vars, dims, MIN_WIDTH, MAX_WIDTH);
        return quadratic(minimums, widths, new double[vars], () -> vars, recordedPoints);
    }

    /**
     * Creates a function of a single variable, which is a linear function of the first parameter.
     *
     * @return function evaluator.
     */
    private static MultiVariateFunctionEvaluatorListener linear() {
        return new MultiVariateFunctionEvaluatorListener() {
            @Override
            public void evaluate(final double[] point, final double[] result) {
                result[0] = LINEAR_OFFSET + LINEAR_SLOPE * point[0];
            }

            @Override
            public int getNumberOfVariables() {
                return 1;
            }
        };
    }

    /**
     * Estimates the Jacobian using the original step rule: {@code EPS * |x|}, or {@code EPS} if zero.
     *
     * @param listener function evaluator.
     * @param point    input point.
     * @return estimated Jacobian.
     * @throws WrongSizeException if matrix cannot be created.
     * @throws EvaluationException if function evaluation fails.
     */
    private static Matrix originalRuleJacobian(
            final MultiVariateFunctionEvaluatorListener listener, final double[] point)
            throws WrongSizeException, EvaluationException {
        final var nvars = listener.getNumberOfVariables();
        final var numdims = point.length;
        final var fold = new double[nvars];
        final var fh = new double[nvars];
        final var xh = point.clone();
        final var result = new Matrix(nvars, numdims);

        listener.evaluate(point, fold);
        for (var j = 0; j < numdims; j++) {
            final var temp = point[j];
            var h = DEFAULT_RELATIVE_STEP * Math.abs(temp);
            if (h == 0.0) {
                h = DEFAULT_RELATIVE_STEP;
            }
            xh[j] = temp + h;
            h = xh[j] - temp;
            listener.evaluate(xh, fh);
            xh[j] = temp;
            for (var i = 0; i < nvars; i++) {
                result.setElementAt(i, j, (fh[i] - fold[i]) / h);
            }
        }
        return result;
    }

    /**
     * Computes the real Jacobian of a quadratic function.
     *
     * @param params   point where the Jacobian is computed.
     * @param minimums matrix containing the location of the minimum of each variable along each dimension.
     * @param widths   matrix containing the width of each variable along each dimension.
     * @param vars     number of function variables.
     * @return real Jacobian, or null if the matrix cannot be created.
     */
    private static Matrix jacobian(final double[] params, final Matrix minimums, final Matrix widths,
                                   final int vars) {
        final var dims = Math.min(Math.min(params.length, minimums.getColumns()), widths.getColumns());

        try {
            final var jacobian = new Matrix(vars, dims);
            for (var k = 0; k < vars; k++) {
                for (var j = 0; j < dims; j++) {
                    var value = 1.0;
                    for (var i = 0; i < dims; i++) {
                        if (i != j) {
                            value *= Math.pow(params[i] - minimums.getElementAt(k, i), EXPONENT)
                                    / widths.getElementAt(k, i);
                        } else {
                            value *= EXPONENT * (params[i] - minimums.getElementAt(k, i)) / widths.getElementAt(k, i);
                        }
                    }

                    jacobian.setElementAt(k, j, value);
                }
            }

            return jacobian;
        } catch (final WrongSizeException e) {
            return null;
        }
    }
}
