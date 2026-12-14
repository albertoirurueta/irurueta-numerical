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
package com.irurueta.numerical;

import org.junit.jupiter.api.Test;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;

/**
 * Unit tests for {@link DoubleFactorialEstimator}.
 */
class DoubleFactorialEstimatorTest {

    /**
     * Default cache size of the estimator.
     */
    private static final int DEFAULT_CACHE_SIZE = 171;

    /**
     * Invalid cache size that is too large.
     */
    private static final int TOO_LARGE_CACHE_SIZE = 172;

    /**
     * Invalid cache size that is too small.
     */
    private static final int TOO_SMALL_CACHE_SIZE = 0;

    /**
     * Invalid negative value to compute the factorial of.
     */
    private static final int NEGATIVE_VALUE = -1;

    /**
     * Checks that the default constructor sets the expected cache size.
     */
    @Test
    void constructor_whenDefault_setsExpectedCache() {
        final var estimator = new DoubleFactorialEstimator();

        assertEquals(DEFAULT_CACHE_SIZE, estimator.getCacheSize());
    }

    /**
     * Checks that the constructor fails when the cache size is too small.
     */
    @Test
    void constructor_whenSmallValue_throwsIllegalArgumentException() {
        assertThrows(IllegalArgumentException.class, () -> new DoubleFactorialEstimator(TOO_SMALL_CACHE_SIZE));
    }

    /**
     * Checks that the constructor fails when the cache size is too large.
     */
    @Test
    void constructor_whenLargeValue_throwsIllegalArgumentException() {
        assertThrows(IllegalArgumentException.class, () -> new DoubleFactorialEstimator(TOO_LARGE_CACHE_SIZE));
    }

    /**
     * Checks that factorials of all cached values match the expected ones and are non-decreasing.
     */
    @Test
    void factorial_whenValidValue_returnsExpectedValue() {
        final var estimator = new DoubleFactorialEstimator();

        final var cacheSize = estimator.getCacheSize();
        var previous = 0.0;
        for (var i = 0; i < cacheSize; i++) {
            final var factorial = estimator.factorial(i);
            final var expected = fact(i);
            assertEquals(expected, factorial, 0.0);
            assertTrue(factorial >= previous);
            previous = factorial;
        }
    }

    /**
     * Checks that the factorial of a negative value fails.
     */
    @Test
    void factorial_whenSmallValue_throwsIllegalArgumentException() {
        final var estimator = new DoubleFactorialEstimator();

        assertThrows(IllegalArgumentException.class, () -> estimator.factorial(NEGATIVE_VALUE));
    }

    /**
     * Checks that the factorial of a value beyond the cache size fails.
     */
    @Test
    void factorial_whenLargeValue_throwsIllegalArgumentException() {
        final var estimator = new DoubleFactorialEstimator();

        final var cacheSize = estimator.getCacheSize();
        assertThrows(IllegalArgumentException.class, () -> estimator.factorial(cacheSize));
    }

    /**
     * Computes the factorial of a value by direct multiplication.
     *
     * @param value value to compute the factorial of.
     * @return factorial of provided value.
     */
    private static double fact(final long value) {
        var result = 1.0;
        if (value > 0) {
            for (var i = 1; i <= value; i++) {
                result *= i;
            }
        }
        return result;
    }
}
