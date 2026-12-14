/*
 * Copyright (C) 2026 Alberto Irurueta Carro (alberto@irurueta.com)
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

import com.irurueta.numerical.polynomials.Polynomial;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;

import static org.junit.jupiter.api.Assertions.assertArrayEquals;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.mockito.Answers.CALLS_REAL_METHODS;
import static org.mockito.ArgumentMatchers.any;
import static org.mockito.Mockito.doAnswer;
import static org.mockito.Mockito.doThrow;
import static org.mockito.Mockito.mock;
import static org.mockito.Mockito.withSettings;

/**
 * Unit tests for {@link InterpolatingPolynomialEstimator}.
 */
class InterpolatingPolynomialEstimatorTest {

    /**
     * Abscissa values.
     */
    private static final double[] X = {1.0, 2.0, 3.0};

    /**
     * Ordinate values.
     */
    private static final double[] Y = {4.0, 5.0, 6.0};

    /**
     * Coefficients written by the stubbed abstract method.
     */
    private static final double[] COEFFICIENTS = {7.0, 8.0, 9.0};

    /**
     * Estimator under test, with its abstract method stubbed to write {@link #COEFFICIENTS}.
     */
    private InterpolatingPolynomialEstimator estimator;

    /**
     * Prepares the estimator.
     *
     * @throws InterpolationException never thrown, declared by the stubbed method.
     */
    @BeforeEach
    void setUp() throws InterpolationException {
        estimator = mock(InterpolatingPolynomialEstimator.class,
                withSettings().useConstructor().defaultAnswer(CALLS_REAL_METHODS));
        doAnswer(invocation -> {
            final var cof = invocation.getArgument(2, double[].class);
            System.arraycopy(COEFFICIENTS, 0, cof, 0, cof.length);
            return null;
        }).when(estimator).estimate(any(double[].class), any(double[].class), any(double[].class));
    }

    /**
     * Checks that estimate returns a new polynomial with the estimated coefficients.
     *
     * @throws InterpolationException if estimation fails.
     */
    @Test
    void estimate_whenArrays_returnsPolynomial() throws InterpolationException {
        final var result = estimator.estimate(X, Y);

        assertArrayEquals(COEFFICIENTS, result.getPolyParams());
    }

    /**
     * Checks that estimate stores the estimated coefficients in the provided polynomial.
     *
     * @throws InterpolationException if estimation fails.
     */
    @Test
    void estimate_whenResultPolynomial_storesCoefficients() throws InterpolationException {
        final var result = new Polynomial(X.length);

        estimator.estimate(X, Y, result);

        assertArrayEquals(COEFFICIENTS, result.getPolyParams());
    }

    /**
     * Checks that estimateCoefficients returns the estimated coefficients.
     *
     * @throws InterpolationException if estimation fails.
     */
    @Test
    void estimateCoefficients_whenArrays_returnsCoefficients() throws InterpolationException {
        assertArrayEquals(COEFFICIENTS, estimator.estimateCoefficients(X, Y));
    }

    /**
     * Checks that interpolation failures are propagated.
     *
     * @throws InterpolationException never thrown, declared by the stubbed method.
     */
    @Test
    void estimate_whenInterpolationFails_throwsInterpolationException() throws InterpolationException {
        doThrow(new InterpolationException()).when(estimator)
                .estimate(any(double[].class), any(double[].class), any(double[].class));

        assertThrows(InterpolationException.class, () -> estimator.estimate(X, Y));
        assertThrows(InterpolationException.class, () -> estimator.estimateCoefficients(X, Y));
    }
}
