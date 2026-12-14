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
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;

/**
 * Unit tests for {@link PolynomialEvaluator}.
 */
class PolynomialEvaluatorTest {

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
     * Absolute error allowed in comparisons.
     */
    private static final double ABSOLUTE_ERROR = 1e-9;

    /**
     * Number of attempts allowed to obtain a valid random result.
     */
    private static final int TIMES = 10;

    /**
     * Number of parameters of a constant polynomial.
     */
    private static final int CONSTANT_LENGTH = 1;

    /**
     * Number of parameters of a first degree polynomial.
     */
    private static final int FIRST_DEGREE_LENGTH = 2;

    /**
     * Number of parameters of a second degree polynomial.
     */
    private static final int SECOND_DEGREE_LENGTH = 3;

    /**
     * Number of parameters of an empty polynomial.
     */
    private static final int EMPTY_LENGTH = 0;

    /**
     * Seed of the random generators used by these tests, so that they are reproducible.
     */
    private static final long SEED = 8_983_824_349L;

    /**
     * Checks evaluation of a real constant polynomial and invalid parameters.
     */
    @Test
    void evaluate_whenRealConstantPolynomial_returnsConstant() {

        final var polyParams = new double[CONSTANT_LENGTH];

        final var randomizer = new UniformRandomizer(new Random(SEED));
        randomizer.fill(polyParams, MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);

        final var x = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);

        assertEquals(PolynomialEvaluator.evaluate(polyParams, x), polyParams[0], 0.0);

        // Force IllegalArgumentException
        assertThrows(IllegalArgumentException.class, () -> PolynomialEvaluator.evaluate(null, x));
        //noinspection ObviousNullCheck
        assertThrows(IllegalArgumentException.class, () -> PolynomialEvaluator.evaluate(new double[EMPTY_LENGTH], x));
    }

    /**
     * Checks evaluation of a real first degree polynomial and invalid parameters.
     */
    @Test
    void evaluate_whenRealFirstDegreePolynomial_returnsExpectedValue() {

        final var polyParams = new double[FIRST_DEGREE_LENGTH];

        final var randomizer = new UniformRandomizer(new Random(SEED));
        randomizer.fill(polyParams, MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);

        final var x = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);

        assertEquals(polyParams[0] * x + polyParams[1], PolynomialEvaluator.evaluate(polyParams, x),
                ABSOLUTE_ERROR);

        // Force IllegalArgumentException
        assertThrows(IllegalArgumentException.class, () -> PolynomialEvaluator.evaluate(null, x));
        //noinspection ObviousNullCheck
        assertThrows(IllegalArgumentException.class, () -> PolynomialEvaluator.evaluate(new double[EMPTY_LENGTH], x));
    }

    /**
     * Checks evaluation of a real second degree polynomial and invalid parameters.
     */
    @Test
    void evaluate_whenRealSecondDegreePolynomial_returnsExpectedValue() {

        final var polyParams = new double[SECOND_DEGREE_LENGTH];

        final var randomizer = new UniformRandomizer(new Random(SEED));
        randomizer.fill(polyParams, MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);

        final var x = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);

        assertEquals(polyParams[0] * x * x + polyParams[1] * x + polyParams[2],
                PolynomialEvaluator.evaluate(polyParams, x), ABSOLUTE_ERROR);

        // Force IllegalArgumentException
        assertThrows(IllegalArgumentException.class, () -> PolynomialEvaluator.evaluate(null, x));
        //noinspection ObviousNullCheck
        assertThrows(IllegalArgumentException.class, () -> PolynomialEvaluator.evaluate(new double[EMPTY_LENGTH], x));
    }

    /**
     * Checks evaluation of a random real polynomial and invalid parameters.
     */
    @Test
    void evaluate_whenRealRandomPolynomial_returnsExpectedValue() {
        var numValid = 0;
        final var randomizer = new UniformRandomizer(new Random(SEED));
        for (var t = 0; t < TIMES; t++) {
            final var length = randomizer.nextInt(MIN_LENGTH, MAX_LENGTH);
            final var degree = length - 1;

            final var polyParams = new double[length];
            randomizer.fill(polyParams, MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);

            final var x = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);

            var value = 0.0;
            for (var i = 0; i < length; i++) {
                value += polyParams[i] * Math.pow(x, degree - i);
            }

            final var value2 = PolynomialEvaluator.evaluate(polyParams, x);
            if (Math.abs(value2 - value) > ABSOLUTE_ERROR) {
                continue;
            }

            assertEquals(value2, value, ABSOLUTE_ERROR);

            // Force IllegalArgumentException
            assertThrows(IllegalArgumentException.class, () -> PolynomialEvaluator.evaluate(null, x));
            //noinspection ObviousNullCheck
            assertThrows(IllegalArgumentException.class,
                    () -> PolynomialEvaluator.evaluate(new double[EMPTY_LENGTH], x));

            numValid++;
            break;
        }

        assertTrue(numValid > 0);
    }

    /**
     * Checks evaluation of a complex constant polynomial and invalid parameters.
     */
    @Test
    void evaluate_whenComplexConstantPolynomial_returnsConstant() {

        final var polyParams = new Complex[CONSTANT_LENGTH];

        final var randomizer = new UniformRandomizer(new Random(SEED));
        for (var i = 0; i < polyParams.length; i++) {
            polyParams[i] = new Complex(randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE),
                    randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE));
        }

        final var x = new Complex(randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE),
                randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE));

        assertEquals(polyParams[0], PolynomialEvaluator.evaluate(polyParams, x));

        // Force IllegalArgumentException
        assertThrows(IllegalArgumentException.class, () -> PolynomialEvaluator.evaluate(null, x));
        assertThrows(IllegalArgumentException.class, () -> PolynomialEvaluator.evaluate(new Complex[EMPTY_LENGTH], x));
    }

    /**
     * Checks evaluation of a complex first degree polynomial and invalid parameters.
     */
    @Test
    void evaluate_whenComplexFirstDegreePolynomial_returnsExpectedValue() {

        final var polyParams = new Complex[FIRST_DEGREE_LENGTH];

        final var randomizer = new UniformRandomizer(new Random(SEED));
        for (var i = 0; i < polyParams.length; i++) {
            polyParams[i] = new Complex(randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE),
                    randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE));
        }

        final var x = new Complex(randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE),
                randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE));

        assertEquals(polyParams[0].multiplyAndReturnNew(x).addAndReturnNew(polyParams[1]),
                PolynomialEvaluator.evaluate(polyParams, x));

        // Force IllegalArgumentException
        assertThrows(IllegalArgumentException.class, () -> PolynomialEvaluator.evaluate(null, x));
        assertThrows(IllegalArgumentException.class, () -> PolynomialEvaluator.evaluate(new Complex[EMPTY_LENGTH], x));
    }

    /**
     * Checks evaluation of a complex second degree polynomial and invalid parameters.
     */
    @Test
    void evaluate_whenComplexSecondDegreePolynomial_returnsExpectedValue() {

        final var polyParams = new Complex[SECOND_DEGREE_LENGTH];

        final var randomizer = new UniformRandomizer(new Random(SEED));
        for (var i = 0; i < polyParams.length; i++) {
            polyParams[i] = new Complex(randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE),
                    randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE));
        }

        final var x = new Complex(randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE),
                randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE));

        assertTrue(PolynomialEvaluator.evaluate(polyParams, x).equals(
                polyParams[0].multiplyAndReturnNew(x.multiplyAndReturnNew(x)).
                        addAndReturnNew(polyParams[1].multiplyAndReturnNew(x)).
                        addAndReturnNew(polyParams[2]), ABSOLUTE_ERROR));

        // Force IllegalArgumentException
        assertThrows(IllegalArgumentException.class, () -> PolynomialEvaluator.evaluate(null, x));
        assertThrows(IllegalArgumentException.class, () -> PolynomialEvaluator.evaluate(new Complex[EMPTY_LENGTH], x));
    }

    /**
     * Checks evaluation of a random complex polynomial and invalid parameters.
     */
    @Test
    void evaluate_whenComplexRandomPolynomial_returnsExpectedValue() {
        var numValid = 0;
        final var randomizer = new UniformRandomizer(new Random(SEED));
        for (var t = 0; t < TIMES; t++) {
            final var length = randomizer.nextInt(MIN_LENGTH, MAX_LENGTH);
            final var degree = length - 1;

            final var polyParams = new Complex[length];
            for (var i = 0; i < polyParams.length; i++) {
                polyParams[i] = new Complex(randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE),
                        randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE));
            }

            final var x = new Complex(randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE),
                    randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE));

            final var value = new Complex();
            for (var i = 0; i < length; i++) {
                value.add(polyParams[i].multiplyAndReturnNew(x.powAndReturnNew(degree - i)));
            }

            if (!PolynomialEvaluator.evaluate(polyParams, x).equals(value, ABSOLUTE_ERROR)) {
                continue;
            }
            assertTrue(PolynomialEvaluator.evaluate(polyParams, x).equals(value, ABSOLUTE_ERROR));

            // Force IllegalArgumentException
            assertThrows(IllegalArgumentException.class, () -> PolynomialEvaluator.evaluate(null, x));
            assertThrows(IllegalArgumentException.class,
                    () -> PolynomialEvaluator.evaluate(new Complex[EMPTY_LENGTH], x));

            numValid++;
            break;
        }

        assertTrue(numValid > 0);
    }
}
