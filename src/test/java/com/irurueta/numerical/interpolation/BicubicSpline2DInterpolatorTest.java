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

import com.irurueta.algebra.Matrix;
import com.irurueta.algebra.WrongSizeException;
import com.irurueta.numerical.polynomials.Polynomial;
import com.irurueta.sorting.Sorter;
import com.irurueta.sorting.SortingException;
import com.irurueta.statistics.UniformRandomizer;

import org.junit.jupiter.api.Test;

import java.util.Arrays;
import java.util.Random;

/**
 * Unit tests for {@link BicubicSpline2DInterpolator}.
 */
class BicubicSpline2DInterpolatorTest {

    /**
     * Min value.
     */
    private static final double MIN_VALUE = -100.0;

    /**
     * Max value.
     */
    private static final double MAX_VALUE = 100.0;

    /**
     * Samples.
     */
    private static final int SAMPLES = 10;

    /**
     * Absolute error 1.
     */
    private static final double ABSOLUTE_ERROR_1 = 1e-5;

    /**
     * Seed of the random generators used by these tests, so that they are reproducible.
     */
    private static final long SEED = 2_874_130_409L;

    /**
     * Verifies that interpolate returns expected result when first degree 2d polynomial.
     *
     * @throws SortingException if sorting fails
     * @throws WrongSizeException if wrong size fails
     * @throws InterpolationException if interpolation fails
     */
    @Test
    void interpolate_whenFirstDegree2DPolynomial_returnsExpectedResult() throws SortingException, WrongSizeException,
            InterpolationException {
        assertInterpolation(SAMPLES);
    }

    /**
     * Verifies that interpolate returns expected result when first degree 2d polynomial minimum samples.
     *
     * @throws SortingException if sorting fails
     * @throws WrongSizeException if wrong size fails
     * @throws InterpolationException if interpolation fails
     */
    @Test
    void interpolate_whenFirstDegree2DPolynomialMinimumSamples_returnsExpectedResult() throws SortingException,
            WrongSizeException, InterpolationException {
        assertInterpolation(2);
    }

    /**
     * Asserts that interpolation of a generated polynomial behaves as expected.
     *
     * @param samples number of samples
     * @throws WrongSizeException if wrong size fails
     * @throws SortingException if sorting fails
     * @throws InterpolationException if interpolation fails
     */
    private static void assertInterpolation(final int samples) throws WrongSizeException, SortingException,
            InterpolationException {
        final var randomizer = new UniformRandomizer(new Random(SEED));
    /**
     * Roots 1.
     */
        final var roots1 = new double[1];
    /**
     * Polynomial 1.
     */
        final var polynomial1 = buildPolynomial(randomizer, roots1);

    /**
     * Roots 2.
     */
        final var roots2 = new double[1];
    /**
     * Polynomial 2.
     */
        final var polynomial2 = buildPolynomial(randomizer, roots2);

        for (var i = 0; i < 1; i++) {
            assertEquals(0.0, polynomial1.evaluate(roots1[i]), ABSOLUTE_ERROR_1);
            assertEquals(0.0, polynomial2.evaluate(roots2[i]), ABSOLUTE_ERROR_1);
        }

        // create multiple samples and evaluations
    /**
     * Unordered x1.
     */
        final var unorderedX1 = new double[samples];
    /**
     * Unordered x2.
     */
        final var unorderedX2 = new double[samples];
        for (var i = 0; i < samples; i++) {
            unorderedX1[i] = randomizer.nextDouble(MIN_VALUE, MAX_VALUE);
            unorderedX2[i] = randomizer.nextDouble(MIN_VALUE, MAX_VALUE);
        }

        // order values by ascending x and create evaluations
    /**
     * X 1.
     */
        final var x1 = Arrays.copyOf(unorderedX1, samples);
    /**
     * X 2.
     */
        final var x2 = Arrays.copyOf(unorderedX2, samples);
    /**
     * Y.
     */
        final var y = new Matrix(samples, samples);
    /**
     * Sorter.
     */
        final var sorter = Sorter.<Double>create();
        sorter.sort(x1);
        sorter.sort(x2);
        for (var i = 0; i < samples; i++) {
            for (var j = 0; j < samples; j++) {
                y.setElementAt(i, j, polynomial1.evaluate(x1[i]) * polynomial2.evaluate(x2[j]));
            }
        }

        // check data
        for (var i = 0; i < samples; i++) {
            for (var j = 0; j < samples; j++) {
                assertEquals(y.getElementAt(i, j), polynomial1.evaluate(x1[i]) * polynomial2.evaluate(x2[j]),
                        0.0);
            }
        }

    /**
     * Interpolator.
     */
        final var interpolator = new BicubicSpline2DInterpolator(x1, x2, y);

        assertEquals(samples, interpolator.getM());
        assertEquals(samples, interpolator.getN());

        // check that interpolator passes through provided points
        for (var i = 0; i < samples; i++) {
            for (var j = 0; j < samples; j++) {
                assertEquals(y.getElementAt(i, j), interpolator.interpolate(x1[i], x2[j]), 0.0);
            }
        }

        // check random values
        for (var i = 0; i < SAMPLES; i++) {
    /**
     * Xi.
     */
            final var xi = randomizer.nextDouble(MIN_VALUE, MAX_VALUE);
            for (var j = 0; j < SAMPLES; j++) {
    /**
     * Xj.
     */
                final var xj = randomizer.nextDouble(MIN_VALUE, MAX_VALUE);
                assertEquals(polynomial1.evaluate(xi) * polynomial2.evaluate(xj),
                        interpolator.interpolate(xi, xj), ABSOLUTE_ERROR_1);
            }
        }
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
