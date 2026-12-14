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

/**
 * Unit tests for {@link DirectionalDerivativeEvaluator}.
 */
class DirectionalDerivativeEvaluatorTest {

    /**
     * Minimum random number of dimensions.
     */
    private static final int MIN_DIMS = 2;

    /**
     * Maximum random number of dimensions (exclusive).
     */
    private static final int MAX_DIMS = 5;

    /**
     * Minimum random value of points and paraboloid minimum.
     */
    private static final double MIN_EVAL_POINT = -1e3;

    /**
     * Maximum random value of points and paraboloid minimum.
     */
    private static final double MAX_EVAL_POINT = 1e3;

    /**
     * Minimum random value of direction components.
     */
    private static final double MIN_DIRECTION = -1.0;

    /**
     * Maximum random value of direction components.
     */
    private static final double MAX_DIRECTION = 1.0;

    /**
     * Minimum random paraboloid offset.
     */
    private static final double MIN_OFFSET = -1e3;

    /**
     * Maximum random paraboloid offset.
     */
    private static final double MAX_OFFSET = 1e3;

    /**
     * Minimum random paraboloid width.
     */
    private static final double MIN_WIDTH = 1.0;

    /**
     * Maximum random paraboloid width.
     */
    private static final double MAX_WIDTH = 2.0;

    /**
     * Exponent of the paraboloid terms, also the factor of their derivative.
     */
    private static final double EXPONENT = 2.0;

    /**
     * Seed of the random generators used by these tests, so that they are reproducible.
     */
    private static final long SEED = 1_282_469_494L;

    /**
     * Checks that the evaluator can be created.
     */
    @Test
    void constructor_whenValidArguments_createsEvaluator() {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var ndims = randomizer.nextInt(MIN_DIMS, MAX_DIMS);

        final var minimum = new double[ndims];
        final var point = new double[ndims];
        final var direction = new double[ndims];
        final var width = new double[ndims];
        randomizer.fill(minimum, MIN_EVAL_POINT, MAX_EVAL_POINT);
        randomizer.fill(point, MIN_EVAL_POINT, MAX_EVAL_POINT);
        randomizer.fill(direction, MIN_DIRECTION, MAX_DIRECTION);
        randomizer.fill(width, MIN_WIDTH, MAX_WIDTH);
        final var offset = randomizer.nextDouble(MIN_OFFSET, MAX_OFFSET);
        final MultiDimensionFunctionEvaluatorListener listener =
                (final double[] p) -> paraboloid(p, minimum, width, offset);
        final GradientFunctionEvaluatorListener gradientListener =
                (final double[] params, final double[] result) -> paraboloidGradient(params, minimum, width, result);

        final var evaluator = new DirectionalDerivativeEvaluator(listener, gradientListener, point, direction);

        assertNotNull(evaluator);
    }

    /**
     * Checks that evaluating along the direction matches evaluating the function at the displaced point.
     *
     * @throws Throwable if evaluation fails.
     */
    @Test
    void evaluateAt_whenRandomPointAndDirection_returnsFunctionAtDisplacedPoint() throws Throwable {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var ndims = randomizer.nextInt(MIN_DIMS, MAX_DIMS);

        final var minimum = new double[ndims];
        final var point = new double[ndims];
        final var direction = new double[ndims];
        final var width = new double[ndims];
        randomizer.fill(minimum, MIN_EVAL_POINT, MAX_EVAL_POINT);
        randomizer.fill(point, MIN_EVAL_POINT, MAX_EVAL_POINT);
        randomizer.fill(direction, MIN_DIRECTION, MAX_DIRECTION);
        randomizer.fill(width, MIN_WIDTH, MAX_WIDTH);
        final var offset = randomizer.nextDouble(MIN_OFFSET, MAX_OFFSET);
        final MultiDimensionFunctionEvaluatorListener listener =
                (final double[] p) -> paraboloid(p, minimum, width, offset);
        final GradientFunctionEvaluatorListener gradientListener =
                (final double[] params, final double[] result) -> paraboloidGradient(params, minimum, width, result);
        final var x = randomizer.nextDouble(MIN_EVAL_POINT, MAX_EVAL_POINT);

        final var evaluator = new DirectionalDerivativeEvaluator(listener, gradientListener, point, direction);

        final var value = evaluator.evaluateAt(x);

        // check correctness
        final var xt = new double[ndims];
        for (var i = 0; i < ndims; i++) {
            xt[i] = point[i] + x * direction[i];
        }

        final var value2 = listener.evaluate(xt);

        assertEquals(value, value2, 0.0);
    }

    /**
     * Checks that differentiating along the direction matches the projection of the gradient onto the direction.
     *
     * @throws Throwable if evaluation fails.
     */
    @Test
    void differentiateAt_whenRandomPointAndDirection_returnsDirectionalDerivative() throws Throwable {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var ndims = randomizer.nextInt(MIN_DIMS, MAX_DIMS);

        final var minimum = new double[ndims];
        final var point = new double[ndims];
        final var direction = new double[ndims];
        final var width = new double[ndims];
        randomizer.fill(minimum, MIN_EVAL_POINT, MAX_EVAL_POINT);
        randomizer.fill(point, MIN_EVAL_POINT, MAX_EVAL_POINT);
        randomizer.fill(direction, MIN_DIRECTION, MAX_DIRECTION);
        randomizer.fill(width, MIN_WIDTH, MAX_WIDTH);
        final var offset = randomizer.nextDouble(MIN_OFFSET, MAX_OFFSET);
        final MultiDimensionFunctionEvaluatorListener listener =
                (final double[] p) -> paraboloid(p, minimum, width, offset);
        final GradientFunctionEvaluatorListener gradientListener =
                (final double[] params, final double[] result) -> paraboloidGradient(params, minimum, width, result);
        final var x = randomizer.nextDouble(MIN_EVAL_POINT, MAX_EVAL_POINT);

        final var evaluator = new DirectionalDerivativeEvaluator(listener, gradientListener, point, direction);

        final var diff = evaluator.differentiateAt(x);

        // check correctness
        final var xt = new double[ndims];
        for (var i = 0; i < ndims; i++) {
            xt[i] = point[i] + x * direction[i];
        }

        final var gradient = new double[ndims];
        gradientListener.evaluateGradient(xt, gradient);

        var diff2 = 0.0;
        for (var i = 0; i < ndims; i++) {
            diff2 += gradient[i] * direction[i];
        }

        assertEquals(diff, diff2, 0.0);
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
     * Computes the gradient of a paraboloid.
     *
     * @param params  point where the gradient is computed.
     * @param minimum location of the minimum of the paraboloid.
     * @param width   width of the paraboloid along each dimension.
     * @param result  array where the gradient is stored.
     */
    private static void paraboloidGradient(final double[] params, final double[] minimum, final double[] width,
                                           final double[] result) {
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
}
