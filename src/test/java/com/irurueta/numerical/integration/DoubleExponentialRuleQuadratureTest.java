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
package com.irurueta.numerical.integration;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertNotEquals;

import com.irurueta.numerical.EvaluationException;
import com.irurueta.numerical.SingleDimensionFunctionEvaluatorListener;
import com.irurueta.numerical.polynomials.Polynomial;
import com.irurueta.statistics.UniformRandomizer;
import java.util.Random;

import org.junit.jupiter.api.Test;

/**
 * Unit tests for {@link DoubleExponentialRuleQuadrature}.
 */
class DoubleExponentialRuleQuadratureTest {

    /**
     * Seed of the random generators used by these tests, so that they are reproducible.
     */
    private static final long SEED = 3_155_794_808L;

    /**
     * Min value.
     */
    private static final double MIN_VALUE = -10.0;

    /**
     * Max value.
     */
    private static final double MAX_VALUE = 10.0;

    /**
     * Checks that next returns not zero value when polynomial.
     */
    @Test
    void next_whenPolynomial_returnsNotZeroValue() throws EvaluationException {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var a = randomizer.nextDouble(MIN_VALUE, MAX_VALUE);
        final var b = randomizer.nextDouble(a, MAX_VALUE);

        final var polynomial = buildPolynomial();

        final var quadrature = new DoubleExponentialRuleQuadrature(polynomial::evaluate, a, b);

        assertNotEquals(0.0, quadrature.next());
    }

    /**
     * Checks that get type returns expected value when default.
     */
    @Test
    void getType_whenDefault_returnsExpectedValue() {
        final var quadrature = new DoubleExponentialRuleQuadrature((SingleDimensionFunctionEvaluatorListener) null,
                0.0, 1.0);
        assertEquals(QuadratureType.DOUBLE_EXPONENTIAL_RULE, quadrature.getType());
    }

    /**
     * Build polynomial.
     *
     * @return the polynomial.
     */
    private static Polynomial buildPolynomial() {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var root = randomizer.nextDouble(MIN_VALUE, MAX_VALUE);
        return new Polynomial(-root, 1.0);
    }
}
