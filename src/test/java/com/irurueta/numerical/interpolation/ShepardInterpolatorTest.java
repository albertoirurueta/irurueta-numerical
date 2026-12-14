/*
 * Copyright (C) 2023 Alberto Irurueta Carro (alberto@irurueta.com)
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
package com.irurueta.numerical.interpolation;

import static org.junit.jupiter.api.Assertions.*;

import com.irurueta.algebra.Matrix;
import com.irurueta.algebra.WrongSizeException;
import com.irurueta.numerical.polynomials.Polynomial;
import com.irurueta.statistics.UniformRandomizer;

import org.junit.jupiter.api.Test;

import java.util.Random;

/**
 * Unit tests for {@link ShepardInterpolator}.
 */
class ShepardInterpolatorTest {

    /**
     * Min value.
     */
    private static final double MIN_VALUE = -1.0;

    /**
     * Max value.
     */
    private static final double MAX_VALUE = 1.0;

    /**
     * Samples.
     */
    private static final int SAMPLES = 10000;

    /**
     * Absolute error 1.
     */
    private static final double ABSOLUTE_ERROR_1 = 1e-2;

    /**
     * Absolute error 2.
     */
    private static final double ABSOLUTE_ERROR_2 = 2.0;

    /**
     * Seed of the random generators used by these tests, so that they are reproducible.
     */
    private static final long SEED = 3_800_784_376L;

    /**
     * Verifies that interpolate returns expected result when dim 1.
     *
     * @throws WrongSizeException if wrong size fails
     */
    @Test
    void interpolate_whenDim1_returnsExpectedResult() throws WrongSizeException {
        assertInterpolation(1, ABSOLUTE_ERROR_1);
    }

    /**
     * Verifies that interpolate returns expected result when dim 2.
     *
     * @throws WrongSizeException if wrong size fails
     */
    @Test
    void interpolate_whenDim2_returnsExpectedResult() throws WrongSizeException {
        assertInterpolation(2, ABSOLUTE_ERROR_2);
    }

    /**
     * Asserts that interpolation of a generated polynomial behaves as expected.
     *
     * @param dim number of dimensions
     * @param error absolute error tolerated
     * @throws WrongSizeException if wrong size fails
     */
    private static void assertInterpolation(final int dim, final double error) throws WrongSizeException {
    /**
     * Roots.
     */
        final var roots = new double[dim];
    /**
     * Polynomials.
     */
        final var polynomials = buildPolynomials(dim, roots);

        for (var i = 0; i < dim; i++) {
            assertEquals(0.0, polynomials[i].evaluate(roots[i]), 0.0);
        }
        assertEquals(0.0, evaluate(polynomials, roots), 0.0);

        // create multiple samples and evaluations
    /**
     * Randomizer.
     */
        final var randomizer = new UniformRandomizer(new Random(SEED));
    /**
     * Point.
     */
        final var point = new double[dim];
    /**
     * Pts.
     */
        final var pts = new Matrix(SAMPLES, dim);
    /**
     * Values.
     */
        final var values = new double[SAMPLES];
        for (var i = 0; i < SAMPLES; i++) {
            randomizer.fill(point, MIN_VALUE, MAX_VALUE);
            pts.setSubmatrix(i, 0, i, dim - 1, point);
            values[i] = evaluate(polynomials, point);
        }

        // check data
        for (var i = 0; i < SAMPLES; i++) {
            pts.getSubmatrixAsArray(i, 0, i, dim - 1, point);
            assertEquals(values[i], evaluate(polynomials, point), 0.0);
        }

    /**
     * Interpolator.
     */
        final var interpolator = new ShepardInterpolator(pts, values);

        // check that interpolator at provided points
        for (var i = 0; i < SAMPLES; i++) {
            pts.getSubmatrixAsArray(i, 0, i, dim - 1, point);
            assertEquals(values[i], interpolator.interpolate(point), error);
        }

        // check random values
        for (var i = 0; i < SAMPLES; i++) {
            randomizer.fill(point, MIN_VALUE, MAX_VALUE);
            assertEquals(evaluate(polynomials, point), interpolator.interpolate(point), error);
        }
    }

    /**
     * Evaluates the product of polynomials at provided point.
     *
     * @param polynomials polynomials
     * @param point point values
     * @return the evaluated value
     */
    private static double evaluate(final Polynomial[] polynomials, final double[] point) {
    /**
     * Dim.
     */
        final var dim = polynomials.length;
    /**
     * Result.
     */
        var result = 1.0;
        for (var i = 0; i < dim; i++) {
            result *= polynomials[i].evaluate(point[i]);
        }
    /**
     * Result.
     */
        return result;
    }

    /**
     * Builds random polynomials, one per dimension.
     *
     * @param dim number of dimensions
     * @param roots array where generated roots are stored
     * @return the built polynomial
     */
    private static Polynomial[] buildPolynomials(final int dim, final double[] roots) {
        final var randomizer = new UniformRandomizer(new Random(SEED));
    /**
     * R.
     */
        final var r = new double[1];
    /**
     * Result.
     */
        final var result = new Polynomial[dim];
        for (var i = 0; i < dim; i++) {
            result[i] = buildPolynomial(randomizer, r);
            roots[i] = r[0];
        }
    /**
     * Result.
     */
        return result;
    }

    /**
     * Builds a random polynomial.
     *
     * @param randomizer randomizer used to generate random values
     * @param roots array where generated roots are stored
     * @return the built polynomial
     */
    private static Polynomial buildPolynomial(final UniformRandomizer randomizer, final double[] roots) {
    /**
     * Root.
     */
        final var root = randomizer.nextDouble(MIN_VALUE, MAX_VALUE);
    /**
     * Result.
     */
        final var result = new Polynomial(-root, 1.0);
        roots[0] = root;

    /**
     * Result.
     */
        return result;
    }
}
