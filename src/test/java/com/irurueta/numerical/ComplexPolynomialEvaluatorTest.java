/*
 * Copyright (C) 2016 Alberto Irurueta Carro (alberto@irurueta.com)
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

import com.irurueta.algebra.Complex;
import com.irurueta.statistics.UniformRandomizer;
import org.junit.jupiter.api.Test;

import java.util.Random;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertSame;

/**
 * Unit tests for {@link ComplexPolynomialEvaluator}.
 */
class ComplexPolynomialEvaluatorTest {

    /**
     * Minimum random value.
     */
    private static final double MIN_RANDOM_VALUE = -100.0;

    /**
     * Maximum random value.
     */
    private static final double MAX_RANDOM_VALUE = 100.0;

    /**
     * Minimum random length of polynomial parameters.
     */
    private static final int MIN_LENGTH = 1;

    /**
     * Maximum random length of polynomial parameters.
     */
    private static final int MAX_LENGTH = 5;

    /**
     * Seed of the random generators used by these tests, so that they are reproducible.
     */
    private static final long SEED = 2_681_578_425L;

    /**
     * Checks that the constructor keeps the provided polynomial parameters.
     */
    @Test
    void constructor_whenPolyParams_keepsPolyParams() {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var length = randomizer.nextInt(MIN_LENGTH, MAX_LENGTH);

        final var polyParams = new Complex[length];

        final var evaluator = new ComplexPolynomialEvaluator(polyParams);

        // check correctness
        assertSame(polyParams, evaluator.getPolyParams());
    }

    /**
     * Checks that evaluation matches the static polynomial evaluator.
     */
    @Test
    void evaluate_whenRandomPolynomial_returnsPolynomialEvaluatorValue() {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var length = randomizer.nextInt(MIN_LENGTH, MAX_LENGTH);

        final var polyParams = new Complex[length];
        for (var i = 0; i < polyParams.length; i++) {
            polyParams[i] = new Complex(randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE),
                    randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE));
        }

        final var x = new Complex(randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE),
                randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE));

        final var evaluator = new ComplexPolynomialEvaluator(polyParams);

        assertEquals(evaluator.evaluate(x), PolynomialEvaluator.evaluate(polyParams, x));
    }
}
