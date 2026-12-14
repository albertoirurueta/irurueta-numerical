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
 * Unit tests for {@link CurveInterpolator}.
 */
class CurveInterpolatorTest {

    /**
     * Min value.
     */
    private static final double MIN_VALUE = -1.0;

    /**
     * Max value.
     */
    private static final double MAX_VALUE = 1.0;

    /**
     * Interpolations.
     */
    private static final int INTERPOLATIONS = 1000;

    /**
     * Absolute error.
     */
    private static final double ABSOLUTE_ERROR = 3.0;

    /**
     * Seed of the random generators used by these tests, so that they are reproducible.
     */
    private static final long SEED = 7_185_605_351L;

    /**
     * Verifies that interpolate returns expected result when first degree polynomial 1.
     *
     * @throws InterpolationException if interpolation fails
     * @throws WrongSizeException if wrong size fails
     */
    @Test
    void interpolate_whenFirstDegreePolynomial1_returnsExpectedResult() throws InterpolationException,
            WrongSizeException {
        assertInterpolation(1);
    }

    /**
     * Verifies that interpolate returns expected result when first degree polynomial 2.
     *
     * @throws InterpolationException if interpolation fails
     * @throws WrongSizeException if wrong size fails
     */
    @Test
    void interpolate_whenFirstDegreePolynomial2_returnsExpectedResult() throws InterpolationException,
            WrongSizeException {
        assertInterpolation(2);
    }


    /**
     * Asserts that interpolation of a generated polynomial behaves as expected.
     *
     * @param dims number of dimensions
     * @throws WrongSizeException if wrong size fails
     * @throws InterpolationException if interpolation fails
     */
    private static void assertInterpolation(final int dims) throws WrongSizeException, InterpolationException {
        final var randomizer = new UniformRandomizer(new Random(SEED));
    /**
     * Polynomials.
     */
        final var polynomials = new Polynomial[dims];
        for (var i = 0; i < dims; i++) {
            polynomials[i] = buildPolynomial(randomizer);
        }

        // create multiple points
    /**
     * N points.
     */
        final var nPoints = 1 + 1;
    /**
     * Points.
     */
        final var points = new Matrix(nPoints, dims);
        for (var i = 0; i < nPoints; i++) {
    /**
     * X.
     */
            final var x = (double) i / (double) nPoints;
            for (var j = 0; j < dims; j++) {
                points.setElementAt(i, j, polynomials[j].evaluate(x));
            }
        }

    /**
     * Interpolator.
     */
        final var interpolator = new CurveInterpolator(points);

        // check random values
        for (var i = 0; i < INTERPOLATIONS; i++) {
    /**
     * X.
     */
            final var x = randomizer.nextDouble(0.0, 1.0);
    /**
     * Result.
     */
            final var result = interpolator.interpolate(x);
    /**
     * Expected.
     */
            final var expected = new double[dims];
            for (var j = 0; j < dims; j++) {
                expected[j] = polynomials[j].evaluate(x);
            }

            assertArrayEquals(expected, result, ABSOLUTE_ERROR);
        }
    }

    /**
     * Builds a random polynomial.
     *
     * @param randomizer randomizer used to generate random values
     * @return the built polynomial
     */
    private static Polynomial buildPolynomial(final UniformRandomizer randomizer) {
    /**
     * Root.
     */
        final var root = randomizer.nextDouble(MIN_VALUE, MAX_VALUE);

        return new Polynomial(-root, 1.0);
    }
}
