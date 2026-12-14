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

import static org.junit.jupiter.api.Assertions.assertEquals;

/**
 * Tests for {@link IntegralIntervalPolynomialEvaluation}.
 */
class IntegralIntervalPolynomialEvaluationTest {

    /**
     * Seed of the random generators used by these tests, so that they are reproducible.
     */
    private static final long SEED = 1_400_979_517L;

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
     * Checks that the empty constructor sets default values.
     */
    @Test
    void constructor_whenEmpty_setsDefaultValues() {
        final var eval = new IntegralIntervalPolynomialEvaluation();

        assertEquals(0.0, eval.getEvaluation(), 0.0);
        assertEquals(0.0, eval.getStartX(), 0.0);
        assertEquals(0.0, eval.getEndX(), 0.0);
        assertEquals(DEFAULT_ORDER, eval.getIntegralOrder());
        assertEquals(PolynomialEvaluationType.INTEGRAL_INTERVAL, eval.getType());
    }

    /**
     * Checks that the constructor with values and order sets the provided values.
     */
    @Test
    void constructor_whenValuesAndOrder_setsValues() {
        final var randomizer = new UniformRandomizer(new Random(SEED));

        final var startX = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
        final var endX = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
        final var evaluation = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
        final var order = randomizer.nextInt(MIN_ORDER, MAX_ORDER);

        final var eval = new IntegralIntervalPolynomialEvaluation(startX, endX, evaluation, order);

        assertEquals(evaluation, eval.getEvaluation(), 0.0);
        assertEquals(startX, eval.getStartX(), 0.0);
        assertEquals(endX, eval.getEndX(), 0.0);
        assertEquals(order, eval.getIntegralOrder());
        assertEquals(PolynomialEvaluationType.INTEGRAL_INTERVAL, eval.getType());
    }

    /**
     * Checks that the constructor without order uses the default order.
     */
    @Test
    void constructor_whenValuesWithoutOrder_usesDefaultOrder() {
        final var randomizer = new UniformRandomizer(new Random(SEED));

        final var startX = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
        final var endX = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
        final var evaluation = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);

        final var eval = new IntegralIntervalPolynomialEvaluation(startX, endX, evaluation);

        assertEquals(evaluation, eval.getEvaluation(), 0.0);
        assertEquals(startX, eval.getStartX(), 0.0);
        assertEquals(endX, eval.getEndX(), 0.0);
        assertEquals(DEFAULT_ORDER, eval.getIntegralOrder());
        assertEquals(PolynomialEvaluationType.INTEGRAL_INTERVAL, eval.getType());
    }

    /**
     * Checks that the default start x value is zero.
     */
    @Test
    void getStartX_whenDefault_returnsDefaultValue() {
        final var eval = new IntegralIntervalPolynomialEvaluation();

        assertEquals(0.0, eval.getStartX(), 0.0);
    }

    /**
     * Checks that a new start x value is stored.
     */
    @Test
    void setStartX_whenValidValue_updatesValue() {
        final var eval = new IntegralIntervalPolynomialEvaluation();

        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var startX = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
        eval.setStartX(startX);

        assertEquals(startX, eval.getStartX(), 0.0);
    }

    /**
     * Checks that the default end x value is zero.
     */
    @Test
    void getEndX_whenDefault_returnsDefaultValue() {
        final var eval = new IntegralIntervalPolynomialEvaluation();

        assertEquals(0.0, eval.getEndX(), 0.0);
    }

    /**
     * Checks that a new end x value is stored.
     */
    @Test
    void setEndX_whenValidValue_updatesValue() {
        final var eval = new IntegralIntervalPolynomialEvaluation();

        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var endX = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
        eval.setEndX(endX);

        assertEquals(endX, eval.getEndX(), 0.0);
    }

    /**
     * Checks that the default integral order is one.
     */
    @Test
    void getIntegralOrder_whenDefault_returnsDefaultValue() {
        final var eval = new IntegralIntervalPolynomialEvaluation();

        assertEquals(DEFAULT_ORDER, eval.getIntegralOrder());
    }

    /**
     * Checks that a new integral order is stored.
     */
    @Test
    void setIntegralOrder_whenValidValue_updatesValue() {
        final var eval = new IntegralIntervalPolynomialEvaluation();

        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var order = randomizer.nextInt(MIN_ORDER, MAX_ORDER);
        eval.setIntegralOrder(order);

        assertEquals(order, eval.getIntegralOrder());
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

        final var startX = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
        final var endX = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
        final var evaluation = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
        final var order = randomizer.nextInt(MIN_ORDER, MAX_ORDER);

        final var eval1 = new IntegralIntervalPolynomialEvaluation(startX, endX, evaluation, order);

        assertEquals(evaluation, eval1.getEvaluation(), 0.0);
        assertEquals(startX, eval1.getStartX(), 0.0);
        assertEquals(endX, eval1.getEndX(), 0.0);
        assertEquals(order, eval1.getIntegralOrder());
        assertEquals(PolynomialEvaluationType.INTEGRAL_INTERVAL, eval1.getType());

        final var bytes = SerializationHelper.serialize(eval1);
        final var eval2 = SerializationHelper.<IntegralIntervalPolynomialEvaluation>deserialize(bytes);

        assertEquals(evaluation, eval2.getEvaluation(), 0.0);
        assertEquals(startX, eval2.getStartX(), 0.0);
        assertEquals(endX, eval2.getEndX(), 0.0);
        assertEquals(order, eval2.getIntegralOrder());
        assertEquals(PolynomialEvaluationType.INTEGRAL_INTERVAL, eval2.getType());
    }
}
