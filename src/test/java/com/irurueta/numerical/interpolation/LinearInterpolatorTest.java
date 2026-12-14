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
import static org.junit.jupiter.api.Assertions.assertThrows;

import com.irurueta.numerical.polynomials.Polynomial;
import com.irurueta.sorting.Sorter;
import com.irurueta.sorting.SortingException;
import com.irurueta.statistics.UniformRandomizer;

import org.junit.jupiter.api.Test;

import java.util.Arrays;
import java.util.Random;

/**
 * Unit tests for {@link LinearInterpolator}.
 */
class LinearInterpolatorTest {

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
    private static final int SAMPLES = 1000;

    /**
     * Degree.
     */
    private static final int DEGREE = 1;

    /**
     * Min samples.
     */
    private static final int MIN_SAMPLES = 2;

    /**
     * Absolute error.
     */
    private static final double ABSOLUTE_ERROR = 1e-11;

    /**
     * Seed of the random generators used by these tests, so that they are reproducible.
     */
    private static final long SEED = 1_829_526_393L;

    /**
     * Verifies that interpolate returns expected result when first degree polynomial.
     *
     * @throws InterpolationException if interpolation fails
     * @throws SortingException if sorting fails
     */
    @Test
    void interpolate_whenFirstDegreePolynomial_returnsExpectedResult() throws InterpolationException, SortingException {
        assertInterpolation(SAMPLES);
    }

    /**
     * Verifies that interpolate returns expected result when first degree polynomial minimum samples.
     *
     * @throws InterpolationException if interpolation fails
     * @throws SortingException if sorting fails
     */
    @Test
    void interpolate_whenFirstDegreePolynomialMinimumSamples_returnsExpectedResult() throws InterpolationException,
            SortingException {
        assertInterpolation(MIN_SAMPLES);
    }

    /**
     * Verifies that interpolate throws illegal argument exception when mismatched length.
     */
    @Test
    void interpolate_whenMismatchedLength_throwsIllegalArgumentException() {
    /**
     * X.
     */
        final var x = new double[SAMPLES];
    /**
     * Y.
     */
        final var y = new double[SAMPLES + 1];
        assertThrows(IllegalArgumentException.class, () -> new LinearInterpolator(x, y));
    }

    /**
     * Verifies that interpolate throws illegal argument exception when not enough samples.
     */
    @Test
    void interpolate_whenNotEnoughSamples_throwsIllegalArgumentException() {
    /**
     * X.
     */
        final var x = new double[1];
    /**
     * Y.
     */
        final var y = new double[1];
        assertThrows(IllegalArgumentException.class, () -> new LinearInterpolator(x, y));
    }

    /**
     * Asserts that interpolation of a generated polynomial behaves as expected.
     *
     * @param samples number of samples
     * @throws InterpolationException if interpolation fails
     * @throws SortingException if sorting fails
     */
    private static void assertInterpolation(final int samples) throws InterpolationException, SortingException {
        final var randomizer = new UniformRandomizer(new Random(SEED));
    /**
     * Roots.
     */
        final var roots = new double[DEGREE];
    /**
     * Polynomial.
     */
        final var polynomial = buildPolynomial(randomizer, roots);

        for (var i = 0; i < DEGREE; i++) {
            assertEquals(0.0, polynomial.evaluate(roots[i]), 0.0);
        }

        // create multiple samples and evaluations
    /**
     * Unordered x.
     */
        final var unorderedX = new double[samples];
    /**
     * Unordered y.
     */
        final var unorderedY = new double[samples];
        for (var i = 0; i < samples; i++) {
            unorderedX[i] = randomizer.nextDouble(MIN_VALUE, MAX_VALUE);
            unorderedY[i] = polynomial.evaluate(unorderedX[i]);
        }

        // order values by ascending x
    /**
     * X.
     */
        final var x = Arrays.copyOf(unorderedX, samples);
    /**
     * Y.
     */
        final var y = new double[samples];
    /**
     * Indices.
     */
        final var indices = Sorter.create().sortWithIndices(x);
        for (var i = 0; i < samples; i++) {
            y[i] = unorderedY[indices[i]];
        }

        // check data
        for (var i = 0; i < samples; i++) {
            assertEquals(y[i], polynomial.evaluate(x[i]), 0.0);
        }

    /**
     * Interpolator.
     */
        final var interpolator = new LinearInterpolator(x, y);

        // check that interpolator passes through provided points
        for (var i = 0; i < samples; i++) {
            assertEquals(y[i], interpolator.interpolate(x[i]), ABSOLUTE_ERROR);
        }

        // check random values
        for (var i = 0; i < SAMPLES; i++) {
    /**
     * Xi.
     */
            final var xi = randomizer.nextDouble(MIN_VALUE, MAX_VALUE);
            assertEquals(polynomial.evaluate(xi), interpolator.interpolate(xi), ABSOLUTE_ERROR);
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
     * Result.
     */
        final var result = new Polynomial(1.0);
        for (var i = 0; i < DEGREE; i++) {
    /**
     * Root.
     */
            final var root = randomizer.nextDouble(MIN_VALUE, MAX_VALUE);
    /**
     * Poly.
     */
            final var poly = new Polynomial(-root, 1.0);
            result.multiply(poly);

            roots[i] = root;
        }

    /**
     * Result.
     */
        return result;
    }
}
