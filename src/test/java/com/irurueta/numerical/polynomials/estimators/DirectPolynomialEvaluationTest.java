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
 * Tests for {@link DirectPolynomialEvaluation}.
 */
class DirectPolynomialEvaluationTest {

    /**
     * Seed of the random generators used by these tests, so that they are reproducible.
     */
    private static final long SEED = 8_996_413_031L;

    /**
     * Minimum random value.
     */
    private static final double MIN_RANDOM_VALUE = -10.0;

    /**
     * Maximum random value.
     */
    private static final double MAX_RANDOM_VALUE = 10.0;

    /**
     * Checks that the empty constructor sets default values.
     */
    @Test
    void constructor_whenEmpty_setsDefaultValues() {
        final var eval = new DirectPolynomialEvaluation();

        assertEquals(0.0, eval.getX(), 0.0);
        assertEquals(0.0, eval.getEvaluation(), 0.0);
        assertEquals(PolynomialEvaluationType.DIRECT_EVALUATION, eval.getType());
    }

    /**
     * Checks that the constructor with values sets the provided values.
     */
    @Test
    void constructor_whenValues_setsValues() {
        final var randomizer = new UniformRandomizer(new Random(SEED));

        final var x = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
        final var evaluation = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);

        final var eval = new DirectPolynomialEvaluation(x, evaluation);

        assertEquals(x, eval.getX(), 0.0);
        assertEquals(evaluation, eval.getEvaluation(), 0.0);
    }

    /**
     * Checks that the default x value is zero.
     */
    @Test
    void getX_whenDefault_returnsDefaultValue() {
        final var eval = new DirectPolynomialEvaluation();

        assertEquals(0.0, eval.getX(), 0.0);
    }

    /**
     * Checks that a new x value is stored.
     */
    @Test
    void setX_whenValidValue_updatesValue() {
        final var eval = new DirectPolynomialEvaluation();

        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var x = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
        eval.setX(x);

        assertEquals(x, eval.getX(), 0.0);
    }

    /**
     * Checks that the default evaluation value is zero.
     */
    @Test
    void getEvaluation_whenDefault_returnsDefaultValue() {
        final var eval = new DirectPolynomialEvaluation();

        assertEquals(0.0, eval.getEvaluation(), 0.0);
    }

    /**
     * Checks that a new evaluation value is stored.
     */
    @Test
    void setEvaluation_whenValidValue_updatesValue() {
        final var eval = new DirectPolynomialEvaluation();

        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var evaluation = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
        eval.setEvaluation(evaluation);

        assertEquals(evaluation, eval.getEvaluation(), 0.0);
    }

    /**
     * Checks that an evaluation keeps its values after serialization and deserialization.
     *
     * @throws IOException            if serialization fails.
     * @throws ClassNotFoundException if deserialization fails.
     */
    @Test
    void serializeDeserialize_whenValuesSet_keepsValues() throws IOException, ClassNotFoundException {
        final var eval1 = new DirectPolynomialEvaluation();

        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var x = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
        eval1.setX(x);
        final var evaluation = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
        eval1.setEvaluation(evaluation);

        assertEquals(x, eval1.getX(), 0.0);
        assertEquals(evaluation, eval1.getEvaluation(), 0.0);

        final var bytes = SerializationHelper.serialize(eval1);
        final var eval2 = SerializationHelper.<DirectPolynomialEvaluation>deserialize(bytes);

        assertEquals(eval2.getX(), x, 0.0);
        assertEquals(eval2.getEvaluation(), evaluation, 0.0);
    }
}
