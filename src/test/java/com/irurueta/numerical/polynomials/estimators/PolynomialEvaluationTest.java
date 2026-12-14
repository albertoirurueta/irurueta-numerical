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
package com.irurueta.numerical.polynomials.estimators;

import org.junit.jupiter.api.Test;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.mockito.Answers.CALLS_REAL_METHODS;
import static org.mockito.Mockito.mock;
import static org.mockito.Mockito.withSettings;

/**
 * Unit tests for {@link PolynomialEvaluation}.
 */
class PolynomialEvaluationTest {

    /**
     * Evaluation value used in tests.
     */
    private static final double EVALUATION = 1.5;

    /**
     * Another evaluation value used in tests.
     */
    private static final double OTHER_EVALUATION = -2.5;

    /**
     * Checks that the default constructor sets a zero evaluation.
     */
    @Test
    void constructor_whenDefault_setsZeroEvaluation() {
        final var evaluation = mock(PolynomialEvaluation.class,
                withSettings().useConstructor().defaultAnswer(CALLS_REAL_METHODS));

        assertEquals(0.0, evaluation.getEvaluation(), 0.0);
    }

    /**
     * Checks that the constructor with a value keeps the evaluation.
     */
    @Test
    void constructor_whenEvaluation_keepsEvaluation() {
        final var evaluation = mock(PolynomialEvaluation.class,
                withSettings().useConstructor(EVALUATION).defaultAnswer(CALLS_REAL_METHODS));

        assertEquals(EVALUATION, evaluation.getEvaluation(), 0.0);
    }

    /**
     * Checks that the evaluation can be replaced.
     */
    @Test
    void setEvaluation_whenValue_replacesEvaluation() {
        final var evaluation = mock(PolynomialEvaluation.class,
                withSettings().useConstructor(EVALUATION).defaultAnswer(CALLS_REAL_METHODS));

        evaluation.setEvaluation(OTHER_EVALUATION);

        assertEquals(OTHER_EVALUATION, evaluation.getEvaluation(), 0.0);
    }
}
