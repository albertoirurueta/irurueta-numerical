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
package com.irurueta.numerical.polynomials.estimators;

import com.irurueta.numerical.SerializationHelper;
import com.irurueta.statistics.UniformRandomizer;
import org.junit.jupiter.api.Test;

import java.io.IOException;
import java.util.Random;

import static org.junit.jupiter.api.Assertions.assertArrayEquals;
import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertNull;
import static org.junit.jupiter.api.Assertions.assertSame;
import static org.junit.jupiter.api.Assertions.assertThrows;

/**
 * Tests for {@link IntegralPolynomialEvaluation}.
 */
class IntegralPolynomialEvaluationTest {

    /**
     * Seed of the random generators used by these tests, so that they are reproducible.
     */
    private static final long SEED = 6_991_747_641L;

    /**
     * Minimum random value.
     */
    private static final double MIN_RANDOM_VALUE = -10.0;

    /**
     * Maximum random value.
     */
    private static final double MAX_RANDOM_VALUE = 10.0;

    /**
     * Minimum integral order.
     */
    private static final int MIN_ORDER = 1;

    /**
     * Maximum integral order.
     */
    private static final int MAX_ORDER = 5;

    /**
     * Default integral order.
     */
    private static final int DEFAULT_ORDER = 1;

    /**
     * Invalid integral order.
     */
    private static final int INVALID_ORDER = 0;

    /**
     * Number of integration constants.
     */
    private static final int NUM_CONSTANTS = 1;

    /**
     * Checks that the empty constructor sets default values.
     */
    @Test
    void constructor_whenEmpty_setsDefaultValues() {
        final var eval = new IntegralPolynomialEvaluation();

        assertEquals(0.0, eval.getEvaluation(), 0.0);
        assertEquals(0.0, eval.getX(), 0.0);
        assertNull(eval.getConstants());
        assertEquals(DEFAULT_ORDER, eval.getIntegralOrder());
        assertEquals(PolynomialEvaluationType.INTEGRAL_EVALUATION, eval.getType());
    }

    /**
     * Checks that the constructor with values, constants and order sets the provided values.
     */
    @Test
    void constructor_whenValuesConstantsAndOrder_setsValues() {
        final var randomizer = new UniformRandomizer(new Random(SEED));

        final var x = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
        final var evaluation = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
        final var constants = new double[NUM_CONSTANTS];
        randomizer.fill(constants, MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
        final var order = randomizer.nextInt(MIN_ORDER, MAX_ORDER);

        final var eval = new IntegralPolynomialEvaluation(x, evaluation, constants, order);

        assertEquals(evaluation, eval.getEvaluation(), 0.0);
        assertEquals(x, eval.getX(), 0.0);
        assertSame(constants, eval.getConstants());
        assertEquals(order, eval.getIntegralOrder());
        assertEquals(PolynomialEvaluationType.INTEGRAL_EVALUATION, eval.getType());
    }

    /**
     * Checks that the constructor with values and constants uses the default order.
     */
    @Test
    void constructor_whenValuesAndConstants_usesDefaultOrder() {
        final var randomizer = new UniformRandomizer(new Random(SEED));

        final var x = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
        final var evaluation = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
        final var constants = new double[NUM_CONSTANTS];
        randomizer.fill(constants, MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);

        final var eval = new IntegralPolynomialEvaluation(x, evaluation, constants);

        assertEquals(evaluation, eval.getEvaluation(), 0.0);
        assertEquals(x, eval.getX(), 0.0);
        assertSame(constants, eval.getConstants());
        assertEquals(DEFAULT_ORDER, eval.getIntegralOrder());
        assertEquals(PolynomialEvaluationType.INTEGRAL_EVALUATION, eval.getType());
    }

    /**
     * Checks that the constructor with values and order has no constants.
     */
    @Test
    void constructor_whenValuesAndOrder_hasNoConstants() {
        final var randomizer = new UniformRandomizer(new Random(SEED));

        final var x = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
        final var evaluation = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
        final var order = randomizer.nextInt(MIN_ORDER, MAX_ORDER);

        final var eval = new IntegralPolynomialEvaluation(x, evaluation, order);

        assertEquals(evaluation, eval.getEvaluation(), 0.0);
        assertEquals(x, eval.getX(), 0.0);
        assertNull(eval.getConstants());
        assertEquals(order, eval.getIntegralOrder());
        assertEquals(PolynomialEvaluationType.INTEGRAL_EVALUATION, eval.getType());
    }

    /**
     * Checks that the constructor with values only uses the default order and has no constants.
     */
    @Test
    void constructor_whenValuesOnly_usesDefaultOrderAndHasNoConstants() {
        final var randomizer = new UniformRandomizer(new Random(SEED));

        final var x = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
        final var evaluation = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);

        final var eval = new IntegralPolynomialEvaluation(x, evaluation);

        assertEquals(evaluation, eval.getEvaluation(), 0.0);
        assertEquals(x, eval.getX(), 0.0);
        assertNull(eval.getConstants());
        assertEquals(DEFAULT_ORDER, eval.getIntegralOrder());
        assertEquals(PolynomialEvaluationType.INTEGRAL_EVALUATION, eval.getType());
    }

    /**
     * Checks that the default x value is zero.
     */
    @Test
    void getX_whenDefault_returnsDefaultValue() {
        final var eval = new IntegralPolynomialEvaluation();

        assertEquals(0.0, eval.getX(), 0.0);
    }

    /**
     * Checks that a new x value is stored.
     */
    @Test
    void setX_whenValidValue_updatesValue() {
        final var eval = new IntegralPolynomialEvaluation();

        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var x = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
        eval.setX(x);

        assertEquals(x, eval.getX(), 0.0);
    }

    /**
     * Checks that there are no constants by default.
     */
    @Test
    void getConstants_whenDefault_returnsNull() {
        final var eval = new IntegralPolynomialEvaluation();

        assertNull(eval.getConstants());
    }

    /**
     * Checks that new constants are stored.
     */
    @Test
    void setConstant_whenValidValue_updatesValue() {
        final var eval = new IntegralPolynomialEvaluation();

        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var constants = new double[NUM_CONSTANTS];
        randomizer.fill(constants, MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
        eval.setConstant(constants);

        assertSame(constants, eval.getConstants());
    }

    /**
     * Checks that the default integral order is one.
     */
    @Test
    void getIntegralOrder_whenDefault_returnsDefaultValue() {
        final var eval = new IntegralPolynomialEvaluation();

        assertEquals(DEFAULT_ORDER, eval.getIntegralOrder());
    }

    /**
     * Checks that a new integral order is stored.
     */
    @Test
    void setIntegralOrder_whenValidValue_updatesValue() {
        final var eval = new IntegralPolynomialEvaluation();

        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var order = randomizer.nextInt(MIN_ORDER, MAX_ORDER);
        eval.setIntegralOrder(order);

        assertEquals(order, eval.getIntegralOrder());
    }

    /**
     * Checks that an invalid integral order is rejected.
     */
    @Test
    void setIntegralOrder_whenInvalidValue_throwsIllegalArgumentException() {
        final var eval = new IntegralPolynomialEvaluation();

        assertThrows(IllegalArgumentException.class, () -> eval.setIntegralOrder(INVALID_ORDER));
    }

    /**
     * Checks that an evaluation keeps its values after serialization and deserialization.
     *
     * @throws IOException            if serialization fails.
     * @throws ClassNotFoundException if deserialization fails.
     */
    @Test
    void serializeDeserialize_whenValuesSet_keepsValues() throws IOException, ClassNotFoundException {
        final var randomizer = new UniformRandomizer(new Random(SEED));

        final var x = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
        final var evaluation = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
        final var constants = new double[NUM_CONSTANTS];
        randomizer.fill(constants, MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
        final var order = randomizer.nextInt(MIN_ORDER, MAX_ORDER);

        final var eval1 = new IntegralPolynomialEvaluation(x, evaluation, constants, order);

        assertEquals(evaluation, eval1.getEvaluation(), 0.0);
        assertEquals(x, eval1.getX(), 0.0);
        assertSame(constants, eval1.getConstants());
        assertEquals(order, eval1.getIntegralOrder());
        assertEquals(PolynomialEvaluationType.INTEGRAL_EVALUATION, eval1.getType());

        final var bytes = SerializationHelper.serialize(eval1);
        final var eval2 = SerializationHelper.<IntegralPolynomialEvaluation>deserialize(bytes);

        assertEquals(evaluation, eval2.getEvaluation(), 0.0);
        assertEquals(x, eval2.getX(), 0.0);
        assertArrayEquals(constants, eval2.getConstants(), 0.0);
        assertEquals(order, eval2.getIntegralOrder());
        assertEquals(PolynomialEvaluationType.INTEGRAL_EVALUATION, eval2.getType());
    }
}
