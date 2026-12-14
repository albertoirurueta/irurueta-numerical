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

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.extension.ExtendWith;
import org.mockito.Mock;
import org.mockito.junit.jupiter.MockitoExtension;

import java.util.ArrayList;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertFalse;
import static org.junit.jupiter.api.Assertions.assertInstanceOf;
import static org.junit.jupiter.api.Assertions.assertNull;
import static org.junit.jupiter.api.Assertions.assertSame;

/**
 * Tests for {@link PolynomialEstimator}.
 */
@ExtendWith(MockitoExtension.class)
class PolynomialEstimatorTest {

    /**
     * Expected minimum number of evaluations required to estimate a polynomial of degree 2.
     */
    private static final int EXPECTED_MIN_EVALUATIONS = 3;

    /**
     * Listener used to build estimators.
     */
    @Mock
    private PolynomialEstimatorListener listener;

    /**
     * Checks the behaviour of create when no type: creates lmse estimators.
     */
    @Test
    void create_whenNoType_createsLmseEstimators() {
        // default type
        var estimator = PolynomialEstimator.create();

        // check correctness
        assertInstanceOf(LMSEPolynomialEstimator.class, estimator);
        assertEquals(1, estimator.getDegree());
        assertNull(estimator.getEvaluations());
        assertFalse(estimator.isReady());
        assertEquals(2, estimator.getMinNumberOfEvaluations());
        assertFalse(estimator.isLocked());
        assertNull(estimator.getListener());
        assertEquals(PolynomialEstimatorType.LMSE_POLYNOMIAL_ESTIMATOR, estimator.getType());

        // default type with degree
        estimator = PolynomialEstimator.create(2);

        // check correctness
        assertInstanceOf(LMSEPolynomialEstimator.class, estimator);
        assertEquals(2, estimator.getDegree());
        assertNull(estimator.getEvaluations());
        assertFalse(estimator.isReady());
        assertEquals(EXPECTED_MIN_EVALUATIONS, estimator.getMinNumberOfEvaluations());
        assertFalse(estimator.isLocked());
        assertNull(estimator.getListener());
        assertEquals(PolynomialEstimatorType.LMSE_POLYNOMIAL_ESTIMATOR, estimator.getType());

        // default type with evaluations
        final var evaluations = new ArrayList<PolynomialEvaluation>();
        estimator = PolynomialEstimator.create(evaluations);

        // check correctness
        assertInstanceOf(LMSEPolynomialEstimator.class, estimator);
        assertEquals(1, estimator.getDegree());
        assertSame(evaluations, estimator.getEvaluations());
        assertFalse(estimator.isReady());
        assertEquals(2, estimator.getMinNumberOfEvaluations());
        assertFalse(estimator.isLocked());
        assertNull(estimator.getListener());
        assertEquals(PolynomialEstimatorType.LMSE_POLYNOMIAL_ESTIMATOR, estimator.getType());

        // default type with listener
        estimator = PolynomialEstimator.create(listener);

        // check correctness
        assertInstanceOf(LMSEPolynomialEstimator.class, estimator);
        assertEquals(1, estimator.getDegree());
        assertNull(estimator.getEvaluations());
        assertFalse(estimator.isReady());
        assertEquals(2, estimator.getMinNumberOfEvaluations());
        assertFalse(estimator.isLocked());
        assertSame(listener, estimator.getListener());
        assertEquals(PolynomialEstimatorType.LMSE_POLYNOMIAL_ESTIMATOR, estimator.getType());

        // default type with degree and evaluations
        estimator = PolynomialEstimator.create(2, evaluations);

        // check correctness
        assertInstanceOf(LMSEPolynomialEstimator.class, estimator);
        assertEquals(2, estimator.getDegree());
        assertSame(evaluations, estimator.getEvaluations());
        assertFalse(estimator.isReady());
        assertEquals(EXPECTED_MIN_EVALUATIONS, estimator.getMinNumberOfEvaluations());
        assertFalse(estimator.isLocked());
        assertNull(estimator.getListener());
        assertEquals(PolynomialEstimatorType.LMSE_POLYNOMIAL_ESTIMATOR, estimator.getType());

        // default type with degree and listener
        estimator = PolynomialEstimator.create(2, listener);

        // check correctness
        assertInstanceOf(LMSEPolynomialEstimator.class, estimator);
        assertEquals(2, estimator.getDegree());
        assertNull(estimator.getEvaluations());
        assertFalse(estimator.isReady());
        assertEquals(EXPECTED_MIN_EVALUATIONS, estimator.getMinNumberOfEvaluations());
        assertFalse(estimator.isLocked());
        assertSame(listener, estimator.getListener());
        assertEquals(PolynomialEstimatorType.LMSE_POLYNOMIAL_ESTIMATOR, estimator.getType());

        // default type with evaluations and listener
        estimator = PolynomialEstimator.create(evaluations, listener);

        // check correctness
        assertInstanceOf(LMSEPolynomialEstimator.class, estimator);
        assertEquals(1, estimator.getDegree());
        assertSame(evaluations, estimator.getEvaluations());
        assertFalse(estimator.isReady());
        assertEquals(2, estimator.getMinNumberOfEvaluations());
        assertFalse(estimator.isLocked());
        assertSame(listener, estimator.getListener());
        assertEquals(PolynomialEstimatorType.LMSE_POLYNOMIAL_ESTIMATOR, estimator.getType());

        // default type with degree, evaluations and listener
        estimator = PolynomialEstimator.create(2, evaluations, listener);

        // check correctness
        assertInstanceOf(LMSEPolynomialEstimator.class, estimator);
        assertEquals(2, estimator.getDegree());
        assertSame(evaluations, estimator.getEvaluations());
        assertFalse(estimator.isReady());
        assertEquals(EXPECTED_MIN_EVALUATIONS, estimator.getMinNumberOfEvaluations());
        assertFalse(estimator.isLocked());
        assertSame(listener, estimator.getListener());
        assertEquals(PolynomialEstimatorType.LMSE_POLYNOMIAL_ESTIMATOR, estimator.getType());
    }

    /**
     * Checks the behaviour of create when lmse type: creates lmse estimators.
     */
    @Test
    void create_whenLmseType_createsLmseEstimators() {
        // default type
        var estimator = PolynomialEstimator.create(PolynomialEstimatorType.LMSE_POLYNOMIAL_ESTIMATOR);

        // check correctness
        assertInstanceOf(LMSEPolynomialEstimator.class, estimator);
        assertEquals(1, estimator.getDegree());
        assertNull(estimator.getEvaluations());
        assertFalse(estimator.isReady());
        assertEquals(2, estimator.getMinNumberOfEvaluations());
        assertFalse(estimator.isLocked());
        assertNull(estimator.getListener());
        assertEquals(PolynomialEstimatorType.LMSE_POLYNOMIAL_ESTIMATOR, estimator.getType());

        // default type with degree
        estimator = PolynomialEstimator.create(2, PolynomialEstimatorType.LMSE_POLYNOMIAL_ESTIMATOR);

        // check correctness
        assertInstanceOf(LMSEPolynomialEstimator.class, estimator);
        assertEquals(2, estimator.getDegree());
        assertNull(estimator.getEvaluations());
        assertFalse(estimator.isReady());
        assertEquals(EXPECTED_MIN_EVALUATIONS, estimator.getMinNumberOfEvaluations());
        assertFalse(estimator.isLocked());
        assertNull(estimator.getListener());
        assertEquals(PolynomialEstimatorType.LMSE_POLYNOMIAL_ESTIMATOR, estimator.getType());

        // default type with evaluations
        final var evaluations = new ArrayList<PolynomialEvaluation>();
        estimator = PolynomialEstimator.create(evaluations, PolynomialEstimatorType.LMSE_POLYNOMIAL_ESTIMATOR);

        // check correctness
        assertInstanceOf(LMSEPolynomialEstimator.class, estimator);
        assertEquals(1, estimator.getDegree());
        assertSame(evaluations, estimator.getEvaluations());
        assertFalse(estimator.isReady());
        assertEquals(2, estimator.getMinNumberOfEvaluations());
        assertFalse(estimator.isLocked());
        assertNull(estimator.getListener());
        assertEquals(PolynomialEstimatorType.LMSE_POLYNOMIAL_ESTIMATOR, estimator.getType());

        // default type with listener
        estimator = PolynomialEstimator.create(listener, PolynomialEstimatorType.LMSE_POLYNOMIAL_ESTIMATOR);

        // check correctness
        assertInstanceOf(LMSEPolynomialEstimator.class, estimator);
        assertEquals(1, estimator.getDegree());
        assertNull(estimator.getEvaluations());
        assertFalse(estimator.isReady());
        assertEquals(2, estimator.getMinNumberOfEvaluations());
        assertFalse(estimator.isLocked());
        assertSame(listener, estimator.getListener());
        assertEquals(PolynomialEstimatorType.LMSE_POLYNOMIAL_ESTIMATOR, estimator.getType());

        // default type with degree and evaluations
        estimator = PolynomialEstimator.create(2, evaluations,
                PolynomialEstimatorType.LMSE_POLYNOMIAL_ESTIMATOR);

        // check correctness
        assertInstanceOf(LMSEPolynomialEstimator.class, estimator);
        assertEquals(2, estimator.getDegree());
        assertSame(evaluations, estimator.getEvaluations());
        assertFalse(estimator.isReady());
        assertEquals(EXPECTED_MIN_EVALUATIONS, estimator.getMinNumberOfEvaluations());
        assertFalse(estimator.isLocked());
        assertNull(estimator.getListener());
        assertEquals(PolynomialEstimatorType.LMSE_POLYNOMIAL_ESTIMATOR, estimator.getType());

        // default type with degree and listener
        estimator = PolynomialEstimator.create(2, listener,
                PolynomialEstimatorType.LMSE_POLYNOMIAL_ESTIMATOR);

        // check correctness
        assertInstanceOf(LMSEPolynomialEstimator.class, estimator);
        assertEquals(2, estimator.getDegree());
        assertNull(estimator.getEvaluations());
        assertFalse(estimator.isReady());
        assertEquals(EXPECTED_MIN_EVALUATIONS, estimator.getMinNumberOfEvaluations());
        assertFalse(estimator.isLocked());
        assertSame(listener, estimator.getListener());
        assertEquals(PolynomialEstimatorType.LMSE_POLYNOMIAL_ESTIMATOR, estimator.getType());

        // default type with evaluations and listener
        estimator = PolynomialEstimator.create(evaluations, listener,
                PolynomialEstimatorType.LMSE_POLYNOMIAL_ESTIMATOR);

        // check correctness
        assertInstanceOf(LMSEPolynomialEstimator.class, estimator);
        assertEquals(1, estimator.getDegree());
        assertSame(evaluations, estimator.getEvaluations());
        assertFalse(estimator.isReady());
        assertEquals(2, estimator.getMinNumberOfEvaluations());
        assertFalse(estimator.isLocked());
        assertSame(listener, estimator.getListener());
        assertEquals(PolynomialEstimatorType.LMSE_POLYNOMIAL_ESTIMATOR, estimator.getType());

        // default type with degree, evaluations and listener
        estimator = PolynomialEstimator.create(2, evaluations, listener,
                PolynomialEstimatorType.LMSE_POLYNOMIAL_ESTIMATOR);

        // check correctness
        assertInstanceOf(LMSEPolynomialEstimator.class, estimator);
        assertEquals(2, estimator.getDegree());
        assertSame(evaluations, estimator.getEvaluations());
        assertFalse(estimator.isReady());
        assertEquals(EXPECTED_MIN_EVALUATIONS, estimator.getMinNumberOfEvaluations());
        assertFalse(estimator.isLocked());
        assertSame(listener, estimator.getListener());
        assertEquals(PolynomialEstimatorType.LMSE_POLYNOMIAL_ESTIMATOR, estimator.getType());
    }

    /**
     * Checks the behaviour of create when weighted type: creates weighted estimators.
     */
    @Test
    void create_whenWeightedType_createsWeightedEstimators() {
        // default type
        var estimator = PolynomialEstimator.create(PolynomialEstimatorType.WEIGHTED_POLYNOMIAL_ESTIMATOR);

        // check correctness
        assertInstanceOf(WeightedPolynomialEstimator.class, estimator);
        assertEquals(1, estimator.getDegree());
        assertNull(estimator.getEvaluations());
        assertFalse(estimator.isReady());
        assertEquals(2, estimator.getMinNumberOfEvaluations());
        assertFalse(estimator.isLocked());
        assertNull(estimator.getListener());
        assertEquals(PolynomialEstimatorType.WEIGHTED_POLYNOMIAL_ESTIMATOR, estimator.getType());

        // default type with degree
        estimator = PolynomialEstimator.create(2, PolynomialEstimatorType.WEIGHTED_POLYNOMIAL_ESTIMATOR);

        // check correctness
        assertInstanceOf(WeightedPolynomialEstimator.class, estimator);
        assertEquals(2, estimator.getDegree());
        assertNull(estimator.getEvaluations());
        assertFalse(estimator.isReady());
        assertEquals(EXPECTED_MIN_EVALUATIONS, estimator.getMinNumberOfEvaluations());
        assertFalse(estimator.isLocked());
        assertNull(estimator.getListener());
        assertEquals(PolynomialEstimatorType.WEIGHTED_POLYNOMIAL_ESTIMATOR, estimator.getType());

        // default type with evaluations
        final var evaluations = new ArrayList<PolynomialEvaluation>();
        estimator = PolynomialEstimator.create(evaluations, PolynomialEstimatorType.WEIGHTED_POLYNOMIAL_ESTIMATOR);

        // check correctness
        assertInstanceOf(WeightedPolynomialEstimator.class, estimator);
        assertEquals(1, estimator.getDegree());
        assertSame(evaluations, estimator.getEvaluations());
        assertFalse(estimator.isReady());
        assertEquals(2, estimator.getMinNumberOfEvaluations());
        assertFalse(estimator.isLocked());
        assertNull(estimator.getListener());
        assertEquals(PolynomialEstimatorType.WEIGHTED_POLYNOMIAL_ESTIMATOR, estimator.getType());

        // default type with listener
        estimator = PolynomialEstimator.create(listener, PolynomialEstimatorType.WEIGHTED_POLYNOMIAL_ESTIMATOR);

        // check correctness
        assertInstanceOf(WeightedPolynomialEstimator.class, estimator);
        assertEquals(1, estimator.getDegree());
        assertNull(estimator.getEvaluations());
        assertFalse(estimator.isReady());
        assertEquals(2, estimator.getMinNumberOfEvaluations());
        assertFalse(estimator.isLocked());
        assertSame(listener, estimator.getListener());
        assertEquals(PolynomialEstimatorType.WEIGHTED_POLYNOMIAL_ESTIMATOR, estimator.getType());

        // default type with degree and evaluations
        estimator = PolynomialEstimator.create(2, evaluations, PolynomialEstimatorType.WEIGHTED_POLYNOMIAL_ESTIMATOR);

        // check correctness
        assertInstanceOf(WeightedPolynomialEstimator.class, estimator);
        assertEquals(2, estimator.getDegree());
        assertSame(evaluations, estimator.getEvaluations());
        assertFalse(estimator.isReady());
        assertEquals(EXPECTED_MIN_EVALUATIONS, estimator.getMinNumberOfEvaluations());
        assertFalse(estimator.isLocked());
        assertNull(estimator.getListener());
        assertEquals(PolynomialEstimatorType.WEIGHTED_POLYNOMIAL_ESTIMATOR, estimator.getType());

        // default type with degree and listener
        estimator = PolynomialEstimator.create(2, listener,
                PolynomialEstimatorType.WEIGHTED_POLYNOMIAL_ESTIMATOR);

        // check correctness
        assertInstanceOf(WeightedPolynomialEstimator.class, estimator);
        assertEquals(2, estimator.getDegree());
        assertNull(estimator.getEvaluations());
        assertFalse(estimator.isReady());
        assertEquals(EXPECTED_MIN_EVALUATIONS, estimator.getMinNumberOfEvaluations());
        assertFalse(estimator.isLocked());
        assertSame(listener, estimator.getListener());
        assertEquals(PolynomialEstimatorType.WEIGHTED_POLYNOMIAL_ESTIMATOR, estimator.getType());

        // default type with evaluations and listener
        estimator = PolynomialEstimator.create(evaluations, listener,
                PolynomialEstimatorType.WEIGHTED_POLYNOMIAL_ESTIMATOR);

        // check correctness
        assertInstanceOf(WeightedPolynomialEstimator.class, estimator);
        assertEquals(1, estimator.getDegree());
        assertSame(evaluations, estimator.getEvaluations());
        assertFalse(estimator.isReady());
        assertEquals(2, estimator.getMinNumberOfEvaluations());
        assertFalse(estimator.isLocked());
        assertSame(listener, estimator.getListener());
        assertEquals(PolynomialEstimatorType.WEIGHTED_POLYNOMIAL_ESTIMATOR, estimator.getType());

        // default type with degree, evaluations and listener
        estimator = PolynomialEstimator.create(2, evaluations, listener,
                PolynomialEstimatorType.WEIGHTED_POLYNOMIAL_ESTIMATOR);

        // check correctness
        assertInstanceOf(WeightedPolynomialEstimator.class, estimator);
        assertEquals(2, estimator.getDegree());
        assertSame(evaluations, estimator.getEvaluations());
        assertFalse(estimator.isReady());
        assertEquals(EXPECTED_MIN_EVALUATIONS, estimator.getMinNumberOfEvaluations());
        assertFalse(estimator.isLocked());
        assertSame(listener, estimator.getListener());
        assertEquals(PolynomialEstimatorType.WEIGHTED_POLYNOMIAL_ESTIMATOR, estimator.getType());
    }
}
