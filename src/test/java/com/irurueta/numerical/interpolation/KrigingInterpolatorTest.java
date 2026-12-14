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

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertTrue;

import com.irurueta.algebra.Matrix;
import com.irurueta.algebra.WrongSizeException;
import com.irurueta.numerical.polynomials.Polynomial;
import com.irurueta.statistics.UniformRandomizer;

import org.junit.jupiter.api.Test;

import java.util.Random;

/**
 * Unit tests for {@link KrigingInterpolator}.
 */
class KrigingInterpolatorTest {

    /**
     * Min value.
     */
    private static final double MIN_VALUE = -1.0e-3;

    /**
     * Max value.
     */
    private static final double MAX_VALUE = 1.0e-3;

    /**
     * Samples.
     */
    private static final int SAMPLES = 100;

    /**
     * Absolute error 1.
     */
    private static final double ABSOLUTE_ERROR_1 = 1e-2;

    /**
     * Absolute error 2.
     */
    private static final double ABSOLUTE_ERROR_2 = 1e-1;

    /**
     * Seed of the random generators used by these tests, so that they are reproducible.
     */
    private static final long SEED = 4_666_669_379L;

    /**
     * Verifies that interpolate returns expected result when dim 1.
     *
     * @throws WrongSizeException if wrong size fails
     * @throws InterpolationException if interpolation fails
     */
    @Test
    void interpolate_whenDim1_returnsExpectedResult() throws WrongSizeException, InterpolationException {
        assertInterpolation(1, ABSOLUTE_ERROR_1);
    }

    /**
     * Verifies that interpolate returns expected result when dim 2.
     *
     * @throws WrongSizeException if wrong size fails
     * @throws InterpolationException if interpolation fails
     */
    @Test
    void interpolate_whenDim2_returnsExpectedResult() throws WrongSizeException, InterpolationException {
        assertInterpolation(2, ABSOLUTE_ERROR_2);
    }

    /**
     * Asserts that interpolation of a generated polynomial behaves as expected.
     *
     * @param dim number of dimensions
     * @param error absolute error tolerated
     * @throws WrongSizeException if wrong size fails
     * @throws InterpolationException if interpolation fails
     */
    private static void assertInterpolation(final int dim, final double error) throws WrongSizeException,
            InterpolationException {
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
        for (int i = 0; i < SAMPLES; i++) {
            pts.getSubmatrixAsArray(i, 0, i, dim - 1, point);
            assertEquals(values[i], evaluate(polynomials, point), 0.0);
        }

    /**
     * Interpolator.
     */
        final var interpolator = new KrigingInterpolator(pts, values);

        assertEquals(dim, interpolator.getNdim());
        assertEquals(SAMPLES, interpolator.getNpt());

        // check that interpolator at provided points
        for (var i = 0; i < SAMPLES; i++) {
            pts.getSubmatrixAsArray(i, 0, i, dim - 1, point);
    /**
     * Value.
     */
            final var value = interpolator.interpolate(point);
            assertEquals(value, interpolator.getLastVal(), 0.0);
            assertTrue(interpolator.getLastErr() >= 0.0);
            assertEquals(values[i], value, error);
        }

        // check random values
    /**
     * Last error.
     */
        final var lastError = new double[1];
        for (var i = 0; i < SAMPLES; i++) {
            randomizer.fill(point, MIN_VALUE, MAX_VALUE);
    /**
     * Value.
     */
            final var value = interpolator.interpolate(point);
            assertEquals(evaluate(polynomials, point), value, error);
            assertEquals(value, interpolator.interpolate(point, lastError), 0.0);
    /**
     * Last err.
     */
            final var lastErr = interpolator.getLastErr();
            assertTrue(lastErr >= 0.0);
            assertEquals(lastErr, lastError[0], 0.0);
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
