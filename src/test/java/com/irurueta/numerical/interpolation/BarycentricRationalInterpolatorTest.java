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

import com.irurueta.numerical.polynomials.Polynomial;
import com.irurueta.sorting.Sorter;
import com.irurueta.sorting.SortingException;
import com.irurueta.statistics.UniformRandomizer;

import org.junit.jupiter.api.Test;

import java.util.Arrays;
import java.util.Random;

/**
 * Unit tests for {@link BarycentricRationalInterpolator}.
 */
class BarycentricRationalInterpolatorTest {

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
     * Polynomial degree of 3.
     */
    private static final int DEGREE_3 = 3;

    /**
     * Polynomial degree of 4.
     */
    private static final int DEGREE_4 = 4;

    /**
     * Polynomial degree of 5.
     */
    private static final int DEGREE_5 = 5;

    /**
     * Seed of the random generators used by these tests, so that they are reproducible.
     */
    private static final long SEED = 5_691_951_297L;

    /**
     * Verifies that interpolate returns expected result when first degree polynomial.
     *
     * @throws SortingException if sorting fails
     */
    @Test
    void interpolate_whenFirstDegreePolynomial_returnsExpectedResult() throws SortingException {
        assertInterpolation(1);
    }

    /**
     * Verifies that interpolate returns expected result when second degree polynomial.
     *
     * @throws SortingException if sorting fails
     */
    @Test
    void interpolate_whenSecondDegreePolynomial_returnsExpectedResult() throws SortingException {
        assertInterpolation(2);
    }

    /**
     * Verifies that interpolate returns expected result when third degree polynomial.
     *
     * @throws SortingException if sorting fails
     */
    @Test
    void interpolate_whenThirdDegreePolynomial_returnsExpectedResult() throws SortingException {
        assertInterpolation(DEGREE_3);
    }

    /**
     * Verifies that interpolate returns expected result when fourth degree polynomial.
     *
     * @throws SortingException if sorting fails
     */
    @Test
    void interpolate_whenFourthDegreePolynomial_returnsExpectedResult() throws SortingException {
        assertInterpolation(DEGREE_4);
    }

    /**
     * Verifies that interpolate returns expected result when fifth degree polynomial.
     *
     * @throws SortingException if sorting fails
     */
    @Test
    void interpolate_whenFifthDegreePolynomial_returnsExpectedResult() throws SortingException {
        assertInterpolation(DEGREE_5);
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
        assertThrows(IllegalArgumentException.class, () -> new BarycentricRationalInterpolator(x, y, 1));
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
        assertThrows(IllegalArgumentException.class, () -> new BarycentricRationalInterpolator(x, y, 1));
    }

    /**
     * Verifies that interpolate throws illegal argument exception when too many points to take into account.
     */
    @Test
    void interpolate_whenTooManyPointsToTakeIntoAccount_throwsIllegalArgumentException() {
    /**
     * X.
     */
        final var x = new double[SAMPLES];
    /**
     * Y.
     */
        final var y = new double[SAMPLES];
        assertThrows(IllegalArgumentException.class, () -> new BarycentricRationalInterpolator(x, y, SAMPLES + 1));
    }

    /**
     * Asserts that interpolation of a generated polynomial behaves as expected.
     *
     * @param degree degree of the polynomial
     * @throws SortingException if sorting fails
     */
    private static void assertInterpolation(final int degree) throws SortingException {
        final var randomizer = new UniformRandomizer(new Random(SEED));
    /**
     * Roots.
     */
        final var roots = new double[degree];
    /**
     * Poles.
     */
        final var poles = new double[degree];
    /**
     * Num polynomial.
     */
        final var numPolynomial = buildPolynomial(randomizer, degree, roots);
    /**
     * Denom polynomial.
     */
        final var denomPolynomial = buildPolynomial(randomizer, degree, poles);

        // create multiple samples and evaluations
    /**
     * Unordered x.
     */
        final var unorderedX = new double[SAMPLES];
    /**
     * Unordered y.
     */
        final var unorderedY = new double[SAMPLES];
        for (var i = 0; i < SAMPLES; i++) {
            unorderedX[i] = randomizer.nextDouble(MIN_VALUE, MAX_VALUE);
            unorderedY[i] = numPolynomial.evaluate(unorderedX[i]) / denomPolynomial.evaluate(unorderedX[i]);
        }

        // order values by ascending x
    /**
     * X.
     */
        final var x = Arrays.copyOf(unorderedX, SAMPLES);
    /**
     * Y.
     */
        final var y = new double[SAMPLES];
    /**
     * Indices.
     */
        final var indices = Sorter.create().sortWithIndices(x);
        for (var i = 0; i < SAMPLES; i++) {
            y[i] = unorderedY[indices[i]];
        }

        // check data
        for (var i = 0; i < SAMPLES; i++) {
            assertEquals(y[i], numPolynomial.evaluate(x[i]) / denomPolynomial.evaluate(x[i]), 0.0);
        }

    /**
     * Interpolator.
     */
        final var interpolator = new BarycentricRationalInterpolator(x, y, degree + 1);

        // check that interpolator passes through provided points
        for (var i = 0; i < SAMPLES; i++) {
            assertEquals(y[i], interpolator.interpolate(x[i]), 0.0);
        }
    }

    /**
     * Builds a random polynomial.
     *
     * @param randomizer randomizer used to generate random values
     * @param degree degree of the polynomial
     * @param roots array where generated roots are stored
     * @return the built polynomial
     */
    private static Polynomial buildPolynomial(final UniformRandomizer randomizer,
            final int degree, final double[] roots) {
    /**
     * Result.
     */
        final var result = new Polynomial(1.0);
        for (var i = 0; i < degree; i++) {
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
