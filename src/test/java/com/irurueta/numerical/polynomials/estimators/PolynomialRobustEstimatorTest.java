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

import com.irurueta.numerical.LockedException;
import com.irurueta.numerical.robust.RobustEstimatorMethod;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.extension.ExtendWith;
import org.mockito.Mock;
import org.mockito.junit.jupiter.MockitoExtension;

import java.util.ArrayList;

import static com.irurueta.numerical.polynomials.estimators.PolynomialRobustEstimator.DEFAULT_PROGRESS_DELTA;
import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertFalse;
import static org.junit.jupiter.api.Assertions.assertInstanceOf;
import static org.junit.jupiter.api.Assertions.assertNull;
import static org.junit.jupiter.api.Assertions.assertSame;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;

/**
 * Tests for {@link PolynomialRobustEstimator}.
 */
@ExtendWith(MockitoExtension.class)
class PolynomialRobustEstimatorTest {

    /**
     * Expected minimum number of evaluations required to estimate a polynomial of degree 2.
     */
    private static final int EXPECTED_MIN_EVALUATIONS = 3;

    /**
     * Seed used for reproducible estimations.
     */
    private static final long SEED = 8_697_176_655L;

    /**
     * Field listener.
     */
    @Mock
    private PolynomialRobustEstimatorListener listener;

    /**
     * Checks the behaviour of create when no method: creates prosac estimators.
     */
    @Test
    void create_whenNoMethod_createsProsacEstimators() {
        // test empty creator
        var estimator = PolynomialRobustEstimator.create();

        // check
        assertInstanceOf(PROSACPolynomialRobustEstimator.class, estimator);
        assertNull(estimator.getEvaluations());
        assertEquals(2, estimator.getMinNumberOfEvaluations());
        assertNull(estimator.getListener());
        assertFalse(estimator.isLocked());
        assertEquals(DEFAULT_PROGRESS_DELTA, estimator.getProgressDelta(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_CONFIDENCE, estimator.getConfidence(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_MAX_ITERATIONS, estimator.getMaxIterations());
        assertEquals(PolynomialRobustEstimator.DEFAULT_USE_GEOMETRIC_DISTANCE, estimator.isGeometricDistanceUsed());
        assertEquals(PolynomialEstimator.MIN_DEGREE, estimator.getDegree());
        assertFalse(estimator.isReady());
        assertNull(estimator.getQualityScores());
        assertEquals(RobustEstimatorMethod.PROSAC, estimator.getMethod());

        // test creator with degree
        estimator = PolynomialRobustEstimator.create(2);

        // check
        assertInstanceOf(PROSACPolynomialRobustEstimator.class, estimator);
        assertNull(estimator.getEvaluations());
        assertEquals(EXPECTED_MIN_EVALUATIONS, estimator.getMinNumberOfEvaluations());
        assertNull(estimator.getListener());
        assertFalse(estimator.isLocked());
        assertEquals(DEFAULT_PROGRESS_DELTA, estimator.getProgressDelta(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_CONFIDENCE, estimator.getConfidence(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_MAX_ITERATIONS, estimator.getMaxIterations());
        assertEquals(PolynomialRobustEstimator.DEFAULT_USE_GEOMETRIC_DISTANCE, estimator.isGeometricDistanceUsed());
        assertEquals(2, estimator.getDegree());
        assertFalse(estimator.isReady());
        assertNull(estimator.getQualityScores());
        assertEquals(RobustEstimatorMethod.PROSAC, estimator.getMethod());

        // Force IllegalArgumentException
        assertThrows(IllegalArgumentException.class, () -> PolynomialRobustEstimator.create(0));

        // test creator with evaluations
        final var evaluations = new ArrayList<PolynomialEvaluation>();
        evaluations.add(new DirectPolynomialEvaluation());
        evaluations.add(new DirectPolynomialEvaluation());
        estimator = PolynomialRobustEstimator.create(evaluations);

        // check
        assertInstanceOf(PROSACPolynomialRobustEstimator.class, estimator);
        assertSame(evaluations, estimator.getEvaluations());
        assertEquals(2, estimator.getMinNumberOfEvaluations());
        assertNull(estimator.getListener());
        assertFalse(estimator.isLocked());
        assertEquals(DEFAULT_PROGRESS_DELTA, estimator.getProgressDelta(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_CONFIDENCE, estimator.getConfidence(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_MAX_ITERATIONS, estimator.getMaxIterations());
        assertEquals(PolynomialRobustEstimator.DEFAULT_USE_GEOMETRIC_DISTANCE, estimator.isGeometricDistanceUsed());
        assertEquals(PolynomialEstimator.MIN_DEGREE, estimator.getDegree());
        assertFalse(estimator.isReady());
        assertNull(estimator.getQualityScores());
        assertEquals(RobustEstimatorMethod.PROSAC, estimator.getMethod());

        // Force IllegalArgumentException
        final var wrongEvaluations = new ArrayList<PolynomialEvaluation>();
        assertThrows(IllegalArgumentException.class, () -> PolynomialRobustEstimator.create(wrongEvaluations));

        // test creator with listener
        estimator = PolynomialRobustEstimator.create(listener);

        // check
        assertInstanceOf(PROSACPolynomialRobustEstimator.class, estimator);
        assertNull(estimator.getEvaluations());
        assertEquals(2, estimator.getMinNumberOfEvaluations());
        assertSame(listener, estimator.getListener());
        assertFalse(estimator.isLocked());
        assertEquals(DEFAULT_PROGRESS_DELTA, estimator.getProgressDelta(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_CONFIDENCE, estimator.getConfidence(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_MAX_ITERATIONS, estimator.getMaxIterations());
        assertEquals(PolynomialRobustEstimator.DEFAULT_USE_GEOMETRIC_DISTANCE, estimator.isGeometricDistanceUsed());
        assertEquals(PolynomialEstimator.MIN_DEGREE, estimator.getDegree());
        assertFalse(estimator.isReady());
        assertNull(estimator.getQualityScores());
        assertEquals(RobustEstimatorMethod.PROSAC, estimator.getMethod());

        // test creator with degree and evaluations
        evaluations.add(new DirectPolynomialEvaluation());
        estimator = PolynomialRobustEstimator.create(2, evaluations);

        // check
        assertInstanceOf(PROSACPolynomialRobustEstimator.class, estimator);
        assertSame(estimator.getEvaluations(), evaluations);
        assertEquals(EXPECTED_MIN_EVALUATIONS, estimator.getMinNumberOfEvaluations());
        assertNull(estimator.getListener());
        assertFalse(estimator.isLocked());
        assertEquals(DEFAULT_PROGRESS_DELTA, estimator.getProgressDelta(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_CONFIDENCE, estimator.getConfidence(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_MAX_ITERATIONS, estimator.getMaxIterations());
        assertEquals(PolynomialRobustEstimator.DEFAULT_USE_GEOMETRIC_DISTANCE, estimator.isGeometricDistanceUsed());
        assertEquals(2, estimator.getDegree());
        assertFalse(estimator.isReady());
        assertNull(estimator.getQualityScores());
        assertEquals(RobustEstimatorMethod.PROSAC, estimator.getMethod());

        // Force IllegalArgumentException
        assertThrows(IllegalArgumentException.class, () -> PolynomialRobustEstimator.create(0, evaluations));
        assertThrows(IllegalArgumentException.class, () -> PolynomialRobustEstimator.create(2,
                wrongEvaluations));

        // test creator with degree and listener
        estimator = PolynomialRobustEstimator.create(2, listener);

        // check
        assertInstanceOf(PROSACPolynomialRobustEstimator.class, estimator);
        assertNull(estimator.getEvaluations());
        assertEquals(EXPECTED_MIN_EVALUATIONS, estimator.getMinNumberOfEvaluations());
        assertSame(listener, estimator.getListener());
        assertFalse(estimator.isLocked());
        assertEquals(DEFAULT_PROGRESS_DELTA, estimator.getProgressDelta(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_CONFIDENCE, estimator.getConfidence(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_MAX_ITERATIONS, estimator.getMaxIterations());
        assertEquals(PolynomialRobustEstimator.DEFAULT_USE_GEOMETRIC_DISTANCE, estimator.isGeometricDistanceUsed());
        assertEquals(2, estimator.getDegree());
        assertFalse(estimator.isReady());
        assertNull(estimator.getQualityScores());
        assertEquals(RobustEstimatorMethod.PROSAC, estimator.getMethod());

        // Force IllegalArgumentException
        assertThrows(IllegalArgumentException.class, () -> PolynomialRobustEstimator.create(0, listener));

        // test creator with evaluations and listener
        estimator = PolynomialRobustEstimator.create(evaluations, listener);

        // check
        assertInstanceOf(PROSACPolynomialRobustEstimator.class, estimator);
        assertSame(estimator.getEvaluations(), evaluations);
        assertEquals(2, estimator.getMinNumberOfEvaluations());
        assertSame(listener, estimator.getListener());
        assertFalse(estimator.isLocked());
        assertEquals(DEFAULT_PROGRESS_DELTA, estimator.getProgressDelta(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_CONFIDENCE, estimator.getConfidence(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_MAX_ITERATIONS, estimator.getMaxIterations());
        assertEquals(PolynomialRobustEstimator.DEFAULT_USE_GEOMETRIC_DISTANCE, estimator.isGeometricDistanceUsed());
        assertEquals(1, estimator.getDegree());
        assertFalse(estimator.isReady());
        assertNull(estimator.getQualityScores());
        assertEquals(RobustEstimatorMethod.PROSAC, estimator.getMethod());

        // Force IllegalArgumentException
        assertThrows(IllegalArgumentException.class, () -> PolynomialRobustEstimator.create(wrongEvaluations,
                listener));

        // test creator with degree, evaluations and listener
        estimator = PolynomialRobustEstimator.create(2, evaluations, listener);

        // check
        assertInstanceOf(PROSACPolynomialRobustEstimator.class, estimator);
        assertSame(evaluations, estimator.getEvaluations());
        assertEquals(EXPECTED_MIN_EVALUATIONS, estimator.getMinNumberOfEvaluations());
        assertSame(listener, estimator.getListener());
        assertFalse(estimator.isLocked());
        assertEquals(DEFAULT_PROGRESS_DELTA, estimator.getProgressDelta(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_CONFIDENCE, estimator.getConfidence(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_MAX_ITERATIONS, estimator.getMaxIterations());
        assertEquals(PolynomialRobustEstimator.DEFAULT_USE_GEOMETRIC_DISTANCE, estimator.isGeometricDistanceUsed());
        assertEquals(2, estimator.getDegree());
        assertFalse(estimator.isReady());
        assertNull(estimator.getQualityScores());
        assertEquals(RobustEstimatorMethod.PROSAC, estimator.getMethod());

        // Force IllegalArgumentException
        assertThrows(IllegalArgumentException.class, () -> PolynomialRobustEstimator.create(0, evaluations,
                listener));
        assertThrows(IllegalArgumentException.class, () -> PolynomialRobustEstimator.create(2, wrongEvaluations,
                listener));
    }

    /**
     * Checks the behaviour of create when ransac method: creates ransac estimators.
     */
    @Test
    void create_whenRansacMethod_createsRansacEstimators() {
        // test creator with method
        var estimator = PolynomialRobustEstimator.create(RobustEstimatorMethod.RANSAC);

        // check
        assertInstanceOf(RANSACPolynomialRobustEstimator.class, estimator);
        assertNull(estimator.getEvaluations());
        assertEquals(2, estimator.getMinNumberOfEvaluations());
        assertNull(estimator.getListener());
        assertFalse(estimator.isLocked());
        assertEquals(DEFAULT_PROGRESS_DELTA, estimator.getProgressDelta(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_CONFIDENCE, estimator.getConfidence(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_MAX_ITERATIONS, estimator.getMaxIterations());
        assertEquals(PolynomialRobustEstimator.DEFAULT_USE_GEOMETRIC_DISTANCE, estimator.isGeometricDistanceUsed());
        assertEquals(PolynomialEstimator.MIN_DEGREE, estimator.getDegree());
        assertFalse(estimator.isReady());
        assertNull(estimator.getQualityScores());
        assertEquals(RobustEstimatorMethod.RANSAC, estimator.getMethod());

        // test creator with degree and method
        estimator = PolynomialRobustEstimator.create(2, RobustEstimatorMethod.RANSAC);

        // check
        assertInstanceOf(RANSACPolynomialRobustEstimator.class, estimator);
        assertNull(estimator.getEvaluations());
        assertEquals(EXPECTED_MIN_EVALUATIONS, estimator.getMinNumberOfEvaluations());
        assertNull(estimator.getListener());
        assertFalse(estimator.isLocked());
        assertEquals(DEFAULT_PROGRESS_DELTA, estimator.getProgressDelta(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_CONFIDENCE, estimator.getConfidence(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_MAX_ITERATIONS, estimator.getMaxIterations());
        assertEquals(PolynomialRobustEstimator.DEFAULT_USE_GEOMETRIC_DISTANCE, estimator.isGeometricDistanceUsed());
        assertEquals(2, estimator.getDegree());
        assertFalse(estimator.isReady());
        assertNull(estimator.getQualityScores());
        assertEquals(RobustEstimatorMethod.RANSAC, estimator.getMethod());

        // Force IllegalArgumentException
        assertThrows(IllegalArgumentException.class, () -> PolynomialRobustEstimator.create(0,
                RobustEstimatorMethod.RANSAC));

        // test creator with evaluations and method
        final var evaluations = new ArrayList<PolynomialEvaluation>();
        evaluations.add(new DirectPolynomialEvaluation());
        evaluations.add(new DirectPolynomialEvaluation());
        estimator = PolynomialRobustEstimator.create(evaluations, RobustEstimatorMethod.RANSAC);

        // check
        assertInstanceOf(RANSACPolynomialRobustEstimator.class, estimator);
        assertSame(estimator.getEvaluations(), evaluations);
        assertEquals(2, estimator.getMinNumberOfEvaluations());
        assertNull(estimator.getListener());
        assertFalse(estimator.isLocked());
        assertEquals(DEFAULT_PROGRESS_DELTA, estimator.getProgressDelta(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_CONFIDENCE, estimator.getConfidence(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_MAX_ITERATIONS, estimator.getMaxIterations());
        assertEquals(PolynomialRobustEstimator.DEFAULT_USE_GEOMETRIC_DISTANCE, estimator.isGeometricDistanceUsed());
        assertEquals(PolynomialEstimator.MIN_DEGREE, estimator.getDegree());
        assertTrue(estimator.isReady());
        assertNull(estimator.getQualityScores());
        assertEquals(RobustEstimatorMethod.RANSAC, estimator.getMethod());

        // Force IllegalArgumentException
        final var wrongEvals = new ArrayList<PolynomialEvaluation>();
        assertThrows(IllegalArgumentException.class, () -> PolynomialRobustEstimator.create(wrongEvals,
                RobustEstimatorMethod.RANSAC));

        // test creator with listener and method
        estimator = PolynomialRobustEstimator.create(listener, RobustEstimatorMethod.RANSAC);

        // check
        assertInstanceOf(RANSACPolynomialRobustEstimator.class, estimator);
        assertNull(estimator.getEvaluations());
        assertEquals(2, estimator.getMinNumberOfEvaluations());
        assertSame(listener, estimator.getListener());
        assertFalse(estimator.isLocked());
        assertEquals(DEFAULT_PROGRESS_DELTA, estimator.getProgressDelta(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_CONFIDENCE, estimator.getConfidence(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_MAX_ITERATIONS, estimator.getMaxIterations());
        assertEquals(PolynomialRobustEstimator.DEFAULT_USE_GEOMETRIC_DISTANCE, estimator.isGeometricDistanceUsed());
        assertEquals(PolynomialEstimator.MIN_DEGREE, estimator.getDegree());
        assertFalse(estimator.isReady());
        assertNull(estimator.getQualityScores());
        assertEquals(RobustEstimatorMethod.RANSAC, estimator.getMethod());

        // test creator with degree, evaluations and method
        evaluations.add(new DirectPolynomialEvaluation());
        estimator = PolynomialRobustEstimator.create(2, evaluations, RobustEstimatorMethod.RANSAC);

        // check
        assertInstanceOf(RANSACPolynomialRobustEstimator.class, estimator);
        assertSame(evaluations, estimator.getEvaluations());
        assertEquals(EXPECTED_MIN_EVALUATIONS, estimator.getMinNumberOfEvaluations());
        assertNull(estimator.getListener());
        assertFalse(estimator.isLocked());
        assertEquals(DEFAULT_PROGRESS_DELTA, estimator.getProgressDelta(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_CONFIDENCE, estimator.getConfidence(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_MAX_ITERATIONS, estimator.getMaxIterations());
        assertEquals(PolynomialRobustEstimator.DEFAULT_USE_GEOMETRIC_DISTANCE, estimator.isGeometricDistanceUsed());
        assertEquals(2, estimator.getDegree());
        assertTrue(estimator.isReady());
        assertNull(estimator.getQualityScores());
        assertEquals(RobustEstimatorMethod.RANSAC, estimator.getMethod());

        // Force IllegalArgumentException
        assertThrows(IllegalArgumentException.class, () -> PolynomialRobustEstimator.create(0, evaluations,
                RobustEstimatorMethod.RANSAC));
        assertThrows(IllegalArgumentException.class, () -> PolynomialRobustEstimator.create(2, wrongEvals,
                RobustEstimatorMethod.RANSAC));

        // test creator with degree, listener and method
        estimator = PolynomialRobustEstimator.create(2, listener, RobustEstimatorMethod.RANSAC);

        // check
        assertInstanceOf(RANSACPolynomialRobustEstimator.class, estimator);
        assertNull(estimator.getEvaluations());
        assertEquals(EXPECTED_MIN_EVALUATIONS, estimator.getMinNumberOfEvaluations());
        assertSame(listener, estimator.getListener());
        assertFalse(estimator.isLocked());
        assertEquals(DEFAULT_PROGRESS_DELTA, estimator.getProgressDelta(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_CONFIDENCE, estimator.getConfidence(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_MAX_ITERATIONS, estimator.getMaxIterations());
        assertEquals(PolynomialRobustEstimator.DEFAULT_USE_GEOMETRIC_DISTANCE, estimator.isGeometricDistanceUsed());
        assertEquals(2, estimator.getDegree());
        assertFalse(estimator.isReady());
        assertNull(estimator.getQualityScores());
        assertEquals(RobustEstimatorMethod.RANSAC, estimator.getMethod());

        // Force IllegalArgumentException
        assertThrows(IllegalArgumentException.class, () -> PolynomialRobustEstimator.create(0, listener,
                RobustEstimatorMethod.RANSAC));

        // test creator with evaluations and listener
        estimator = PolynomialRobustEstimator.create(evaluations, listener, RobustEstimatorMethod.RANSAC);

        // check
        assertInstanceOf(RANSACPolynomialRobustEstimator.class, estimator);
        assertSame(evaluations, estimator.getEvaluations());
        assertEquals(2, estimator.getMinNumberOfEvaluations());
        assertSame(listener, estimator.getListener());
        assertFalse(estimator.isLocked());
        assertEquals(DEFAULT_PROGRESS_DELTA, estimator.getProgressDelta(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_CONFIDENCE, estimator.getConfidence(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_MAX_ITERATIONS, estimator.getMaxIterations());
        assertEquals(PolynomialRobustEstimator.DEFAULT_USE_GEOMETRIC_DISTANCE, estimator.isGeometricDistanceUsed());
        assertEquals(1, estimator.getDegree());
        assertTrue(estimator.isReady());
        assertNull(estimator.getQualityScores());
        assertEquals(RobustEstimatorMethod.RANSAC, estimator.getMethod());

        // Force IllegalArgumentException
        assertThrows(IllegalArgumentException.class, () -> PolynomialRobustEstimator.create(wrongEvals, listener,
                RobustEstimatorMethod.RANSAC));

        // test creator with degree, evaluations, listener and method
        estimator = PolynomialRobustEstimator.create(2, evaluations, listener, RobustEstimatorMethod.RANSAC);

        // check
        assertInstanceOf(RANSACPolynomialRobustEstimator.class, estimator);
        assertSame(evaluations, estimator.getEvaluations());
        assertEquals(EXPECTED_MIN_EVALUATIONS, estimator.getMinNumberOfEvaluations());
        assertSame(listener, estimator.getListener());
        assertFalse(estimator.isLocked());
        assertEquals(DEFAULT_PROGRESS_DELTA, estimator.getProgressDelta(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_CONFIDENCE, estimator.getConfidence(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_MAX_ITERATIONS, estimator.getMaxIterations());
        assertEquals(PolynomialRobustEstimator.DEFAULT_USE_GEOMETRIC_DISTANCE, estimator.isGeometricDistanceUsed());
        assertEquals(2, estimator.getDegree());
        assertTrue(estimator.isReady());
        assertNull(estimator.getQualityScores());
        assertEquals(RobustEstimatorMethod.RANSAC, estimator.getMethod());

        // Force IllegalArgumentException
        assertThrows(IllegalArgumentException.class, () -> PolynomialRobustEstimator.create(0, evaluations,
                listener, RobustEstimatorMethod.RANSAC));
        assertThrows(IllegalArgumentException.class, () -> PolynomialRobustEstimator.create(2, wrongEvals,
                listener, RobustEstimatorMethod.RANSAC));
    }

    /**
     * Checks the behaviour of create when lmeds method: creates lmeds estimators.
     */
    @Test
    void create_whenLmedsMethod_createsLmedsEstimators() {
        // test creator with method
        var estimator = PolynomialRobustEstimator.create(RobustEstimatorMethod.LMEDS);

        // check
        assertInstanceOf(LMedSPolynomialRobustEstimator.class, estimator);
        assertNull(estimator.getEvaluations());
        assertEquals(2, estimator.getMinNumberOfEvaluations());
        assertNull(estimator.getListener());
        assertFalse(estimator.isLocked());
        assertEquals(DEFAULT_PROGRESS_DELTA, estimator.getProgressDelta(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_CONFIDENCE, estimator.getConfidence(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_MAX_ITERATIONS, estimator.getMaxIterations());
        assertEquals(PolynomialRobustEstimator.DEFAULT_USE_GEOMETRIC_DISTANCE, estimator.isGeometricDistanceUsed());
        assertEquals(PolynomialEstimator.MIN_DEGREE, estimator.getDegree());
        assertFalse(estimator.isReady());
        assertNull(estimator.getQualityScores());
        assertEquals(RobustEstimatorMethod.LMEDS, estimator.getMethod());

        // test creator with degree and method
        estimator = PolynomialRobustEstimator.create(2, RobustEstimatorMethod.LMEDS);

        // check
        assertInstanceOf(LMedSPolynomialRobustEstimator.class, estimator);
        assertNull(estimator.getEvaluations());
        assertEquals(EXPECTED_MIN_EVALUATIONS, estimator.getMinNumberOfEvaluations());
        assertNull(estimator.getListener());
        assertFalse(estimator.isLocked());
        assertEquals(DEFAULT_PROGRESS_DELTA, estimator.getProgressDelta(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_CONFIDENCE, estimator.getConfidence(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_MAX_ITERATIONS, estimator.getMaxIterations());
        assertEquals(PolynomialRobustEstimator.DEFAULT_USE_GEOMETRIC_DISTANCE, estimator.isGeometricDistanceUsed());
        assertEquals(2, estimator.getDegree());
        assertFalse(estimator.isReady());
        assertNull(estimator.getQualityScores());
        assertEquals(RobustEstimatorMethod.LMEDS, estimator.getMethod());

        // Force IllegalArgumentException
        assertThrows(IllegalArgumentException.class, () -> PolynomialRobustEstimator.create(0,
                RobustEstimatorMethod.LMEDS));

        // test creator with evaluations and method
        final var evaluations = new ArrayList<PolynomialEvaluation>();
        evaluations.add(new DirectPolynomialEvaluation());
        evaluations.add(new DirectPolynomialEvaluation());
        estimator = PolynomialRobustEstimator.create(evaluations, RobustEstimatorMethod.LMEDS);

        // check
        assertInstanceOf(LMedSPolynomialRobustEstimator.class, estimator);
        assertSame(evaluations, estimator.getEvaluations());
        assertEquals(2, estimator.getMinNumberOfEvaluations());
        assertNull(estimator.getListener());
        assertFalse(estimator.isLocked());
        assertEquals(DEFAULT_PROGRESS_DELTA, estimator.getProgressDelta(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_CONFIDENCE, estimator.getConfidence(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_MAX_ITERATIONS, estimator.getMaxIterations());
        assertEquals(PolynomialRobustEstimator.DEFAULT_USE_GEOMETRIC_DISTANCE, estimator.isGeometricDistanceUsed());
        assertEquals(PolynomialEstimator.MIN_DEGREE, estimator.getDegree());
        assertTrue(estimator.isReady());
        assertNull(estimator.getQualityScores());
        assertEquals(RobustEstimatorMethod.LMEDS, estimator.getMethod());

        // Force IllegalArgumentException
        final var wrongEvals = new ArrayList<PolynomialEvaluation>();
        assertThrows(IllegalArgumentException.class, () -> PolynomialRobustEstimator.create(wrongEvals,
                RobustEstimatorMethod.LMEDS));

        // test creator with listener and method
        estimator = PolynomialRobustEstimator.create(listener, RobustEstimatorMethod.LMEDS);

        // check
        assertInstanceOf(LMedSPolynomialRobustEstimator.class, estimator);
        assertNull(estimator.getEvaluations());
        assertEquals(2, estimator.getMinNumberOfEvaluations());
        assertSame(listener, estimator.getListener());
        assertFalse(estimator.isLocked());
        assertEquals(DEFAULT_PROGRESS_DELTA, estimator.getProgressDelta(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_CONFIDENCE, estimator.getConfidence(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_MAX_ITERATIONS, estimator.getMaxIterations());
        assertEquals(PolynomialRobustEstimator.DEFAULT_USE_GEOMETRIC_DISTANCE, estimator.isGeometricDistanceUsed());
        assertEquals(PolynomialEstimator.MIN_DEGREE, estimator.getDegree());
        assertFalse(estimator.isReady());
        assertNull(estimator.getQualityScores());
        assertEquals(RobustEstimatorMethod.LMEDS, estimator.getMethod());

        // test creator with degree, evaluations and method
        evaluations.add(new DirectPolynomialEvaluation());
        estimator = PolynomialRobustEstimator.create(2, evaluations, RobustEstimatorMethod.LMEDS);

        // check
        assertInstanceOf(LMedSPolynomialRobustEstimator.class, estimator);
        assertSame(evaluations, estimator.getEvaluations());
        assertEquals(EXPECTED_MIN_EVALUATIONS, estimator.getMinNumberOfEvaluations());
        assertNull(estimator.getListener());
        assertFalse(estimator.isLocked());
        assertEquals(DEFAULT_PROGRESS_DELTA, estimator.getProgressDelta(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_CONFIDENCE, estimator.getConfidence(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_MAX_ITERATIONS, estimator.getMaxIterations());
        assertEquals(PolynomialRobustEstimator.DEFAULT_USE_GEOMETRIC_DISTANCE, estimator.isGeometricDistanceUsed());
        assertEquals(2, estimator.getDegree());
        assertTrue(estimator.isReady());
        assertNull(estimator.getQualityScores());
        assertEquals(RobustEstimatorMethod.LMEDS, estimator.getMethod());

        // Force IllegalArgumentException
        assertThrows(IllegalArgumentException.class, () -> PolynomialRobustEstimator.create(0, evaluations,
                RobustEstimatorMethod.LMEDS));
        assertThrows(IllegalArgumentException.class, () -> PolynomialRobustEstimator.create(2, wrongEvals,
                RobustEstimatorMethod.LMEDS));

        // test creator with degree, listener and method
        estimator = PolynomialRobustEstimator.create(2, listener, RobustEstimatorMethod.LMEDS);

        // check
        assertInstanceOf(LMedSPolynomialRobustEstimator.class, estimator);
        assertNull(estimator.getEvaluations());
        assertEquals(EXPECTED_MIN_EVALUATIONS, estimator.getMinNumberOfEvaluations());
        assertSame(listener, estimator.getListener());
        assertFalse(estimator.isLocked());
        assertEquals(DEFAULT_PROGRESS_DELTA, estimator.getProgressDelta(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_CONFIDENCE, estimator.getConfidence(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_MAX_ITERATIONS, estimator.getMaxIterations());
        assertEquals(PolynomialRobustEstimator.DEFAULT_USE_GEOMETRIC_DISTANCE, estimator.isGeometricDistanceUsed());
        assertEquals(2, estimator.getDegree());
        assertFalse(estimator.isReady());
        assertNull(estimator.getQualityScores());
        assertEquals(RobustEstimatorMethod.LMEDS, estimator.getMethod());

        // Force IllegalArgumentException
        assertThrows(IllegalArgumentException.class, () -> PolynomialRobustEstimator.create(0, listener,
                RobustEstimatorMethod.LMEDS));

        // test creator with evaluations and listener
        estimator = PolynomialRobustEstimator.create(evaluations, listener, RobustEstimatorMethod.LMEDS);

        // check
        assertInstanceOf(LMedSPolynomialRobustEstimator.class, estimator);
        assertSame(evaluations, estimator.getEvaluations());
        assertEquals(2, estimator.getMinNumberOfEvaluations());
        assertSame(listener, estimator.getListener());
        assertFalse(estimator.isLocked());
        assertEquals(DEFAULT_PROGRESS_DELTA, estimator.getProgressDelta(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_CONFIDENCE, estimator.getConfidence(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_MAX_ITERATIONS, estimator.getMaxIterations());
        assertEquals(PolynomialRobustEstimator.DEFAULT_USE_GEOMETRIC_DISTANCE, estimator.isGeometricDistanceUsed());
        assertEquals(1, estimator.getDegree());
        assertTrue(estimator.isReady());
        assertNull(estimator.getQualityScores());
        assertEquals(RobustEstimatorMethod.LMEDS, estimator.getMethod());

        // Force IllegalArgumentException
        assertThrows(IllegalArgumentException.class, () -> PolynomialRobustEstimator.create(wrongEvals, listener,
                RobustEstimatorMethod.LMEDS));

        // test creator with degree, evaluations, listener and method
        estimator = PolynomialRobustEstimator.create(2, evaluations, listener, RobustEstimatorMethod.LMEDS);

        // check
        assertInstanceOf(LMedSPolynomialRobustEstimator.class, estimator);
        assertSame(evaluations, estimator.getEvaluations());
        assertEquals(EXPECTED_MIN_EVALUATIONS, estimator.getMinNumberOfEvaluations());
        assertSame(listener, estimator.getListener());
        assertFalse(estimator.isLocked());
        assertEquals(DEFAULT_PROGRESS_DELTA, estimator.getProgressDelta(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_CONFIDENCE, estimator.getConfidence(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_MAX_ITERATIONS, estimator.getMaxIterations());
        assertEquals(PolynomialRobustEstimator.DEFAULT_USE_GEOMETRIC_DISTANCE, estimator.isGeometricDistanceUsed());
        assertEquals(2, estimator.getDegree());
        assertTrue(estimator.isReady());
        assertNull(estimator.getQualityScores());
        assertEquals(RobustEstimatorMethod.LMEDS, estimator.getMethod());

        // Force IllegalArgumentException
        assertThrows(IllegalArgumentException.class, () -> PolynomialRobustEstimator.create(0, evaluations,
                listener, RobustEstimatorMethod.LMEDS));
        assertThrows(IllegalArgumentException.class, () -> PolynomialRobustEstimator.create(2, wrongEvals,
                listener, RobustEstimatorMethod.LMEDS));
    }

    /**
     * Checks the behaviour of create when msac method: creates msac estimators.
     */
    @Test
    void create_whenMsacMethod_createsMsacEstimators() {
        // test creator with method
        var estimator = PolynomialRobustEstimator.create(RobustEstimatorMethod.MSAC);

        // check
        assertInstanceOf(MSACPolynomialRobustEstimator.class, estimator);
        assertNull(estimator.getEvaluations());
        assertEquals(2, estimator.getMinNumberOfEvaluations());
        assertNull(estimator.getListener());
        assertFalse(estimator.isLocked());
        assertEquals(DEFAULT_PROGRESS_DELTA, estimator.getProgressDelta(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_CONFIDENCE, estimator.getConfidence(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_MAX_ITERATIONS, estimator.getMaxIterations());
        assertEquals(PolynomialRobustEstimator.DEFAULT_USE_GEOMETRIC_DISTANCE, estimator.isGeometricDistanceUsed());
        assertEquals(PolynomialEstimator.MIN_DEGREE, estimator.getDegree());
        assertFalse(estimator.isReady());
        assertNull(estimator.getQualityScores());
        assertEquals(RobustEstimatorMethod.MSAC, estimator.getMethod());

        // test creator with degree and method
        estimator = PolynomialRobustEstimator.create(2, RobustEstimatorMethod.MSAC);

        // check
        assertInstanceOf(MSACPolynomialRobustEstimator.class, estimator);
        assertNull(estimator.getEvaluations());
        assertEquals(EXPECTED_MIN_EVALUATIONS, estimator.getMinNumberOfEvaluations());
        assertNull(estimator.getListener());
        assertFalse(estimator.isLocked());
        assertEquals(DEFAULT_PROGRESS_DELTA, estimator.getProgressDelta(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_CONFIDENCE, estimator.getConfidence(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_MAX_ITERATIONS, estimator.getMaxIterations());
        assertEquals(PolynomialRobustEstimator.DEFAULT_USE_GEOMETRIC_DISTANCE, estimator.isGeometricDistanceUsed());
        assertEquals(2, estimator.getDegree());
        assertFalse(estimator.isReady());
        assertNull(estimator.getQualityScores());
        assertEquals(RobustEstimatorMethod.MSAC, estimator.getMethod());

        // Force IllegalArgumentException
        assertThrows(IllegalArgumentException.class, () -> PolynomialRobustEstimator.create(0,
                RobustEstimatorMethod.MSAC));

        // test creator with evaluations and method
        final var evaluations = new ArrayList<PolynomialEvaluation>();
        evaluations.add(new DirectPolynomialEvaluation());
        evaluations.add(new DirectPolynomialEvaluation());
        estimator = PolynomialRobustEstimator.create(evaluations, RobustEstimatorMethod.MSAC);

        // check
        assertInstanceOf(MSACPolynomialRobustEstimator.class, estimator);
        assertSame(estimator.getEvaluations(), evaluations);
        assertEquals(2, estimator.getMinNumberOfEvaluations());
        assertNull(estimator.getListener());
        assertFalse(estimator.isLocked());
        assertEquals(DEFAULT_PROGRESS_DELTA, estimator.getProgressDelta(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_CONFIDENCE, estimator.getConfidence(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_MAX_ITERATIONS, estimator.getMaxIterations());
        assertEquals(PolynomialRobustEstimator.DEFAULT_USE_GEOMETRIC_DISTANCE, estimator.isGeometricDistanceUsed());
        assertEquals(PolynomialEstimator.MIN_DEGREE, estimator.getDegree());
        assertTrue(estimator.isReady());
        assertNull(estimator.getQualityScores());
        assertEquals(RobustEstimatorMethod.MSAC, estimator.getMethod());

        // Force IllegalArgumentException
        final var wrongEvaluations = new ArrayList<PolynomialEvaluation>();
        assertThrows(IllegalArgumentException.class, () -> PolynomialRobustEstimator.create(wrongEvaluations,
                RobustEstimatorMethod.MSAC));

        // test creator with listener and method
        estimator = PolynomialRobustEstimator.create(listener, RobustEstimatorMethod.MSAC);

        // check
        assertInstanceOf(MSACPolynomialRobustEstimator.class, estimator);
        assertNull(estimator.getEvaluations());
        assertEquals(2, estimator.getMinNumberOfEvaluations());
        assertSame(listener, estimator.getListener());
        assertFalse(estimator.isLocked());
        assertEquals(DEFAULT_PROGRESS_DELTA, estimator.getProgressDelta(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_CONFIDENCE, estimator.getConfidence(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_MAX_ITERATIONS, estimator.getMaxIterations());
        assertEquals(PolynomialRobustEstimator.DEFAULT_USE_GEOMETRIC_DISTANCE, estimator.isGeometricDistanceUsed());
        assertEquals(PolynomialEstimator.MIN_DEGREE, estimator.getDegree());
        assertFalse(estimator.isReady());
        assertNull(estimator.getQualityScores());
        assertEquals(RobustEstimatorMethod.MSAC, estimator.getMethod());

        // test creator with degree, evaluations and method
        evaluations.add(new DirectPolynomialEvaluation());
        estimator = PolynomialRobustEstimator.create(2, evaluations, RobustEstimatorMethod.MSAC);

        // check
        assertInstanceOf(MSACPolynomialRobustEstimator.class, estimator);
        assertSame(estimator.getEvaluations(), evaluations);
        assertEquals(EXPECTED_MIN_EVALUATIONS, estimator.getMinNumberOfEvaluations());
        assertNull(estimator.getListener());
        assertFalse(estimator.isLocked());
        assertEquals(DEFAULT_PROGRESS_DELTA, estimator.getProgressDelta(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_CONFIDENCE, estimator.getConfidence(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_MAX_ITERATIONS, estimator.getMaxIterations());
        assertEquals(PolynomialRobustEstimator.DEFAULT_USE_GEOMETRIC_DISTANCE, estimator.isGeometricDistanceUsed());
        assertEquals(2, estimator.getDegree());
        assertTrue(estimator.isReady());
        assertNull(estimator.getQualityScores());
        assertEquals(RobustEstimatorMethod.MSAC, estimator.getMethod());

        // Force IllegalArgumentException
        assertThrows(IllegalArgumentException.class, () -> PolynomialRobustEstimator.create(0, evaluations,
                RobustEstimatorMethod.MSAC));
        assertThrows(IllegalArgumentException.class, () -> PolynomialRobustEstimator.create(2, wrongEvaluations,
                RobustEstimatorMethod.MSAC));

        // test creator with degree, listener and method
        estimator = PolynomialRobustEstimator.create(2, listener, RobustEstimatorMethod.MSAC);

        // check
        assertInstanceOf(MSACPolynomialRobustEstimator.class, estimator);
        assertNull(estimator.getEvaluations());
        assertEquals(EXPECTED_MIN_EVALUATIONS, estimator.getMinNumberOfEvaluations());
        assertSame(listener, estimator.getListener());
        assertFalse(estimator.isLocked());
        assertEquals(DEFAULT_PROGRESS_DELTA, estimator.getProgressDelta(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_CONFIDENCE, estimator.getConfidence(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_MAX_ITERATIONS, estimator.getMaxIterations());
        assertEquals(PolynomialRobustEstimator.DEFAULT_USE_GEOMETRIC_DISTANCE, estimator.isGeometricDistanceUsed());
        assertEquals(2, estimator.getDegree());
        assertFalse(estimator.isReady());
        assertNull(estimator.getQualityScores());
        assertEquals(RobustEstimatorMethod.MSAC, estimator.getMethod());

        // Force IllegalArgumentException
        assertThrows(IllegalArgumentException.class, () -> PolynomialRobustEstimator.create(0, listener,
                RobustEstimatorMethod.MSAC));

        // test creator with evaluations and listener
        estimator = PolynomialRobustEstimator.create(evaluations, listener, RobustEstimatorMethod.MSAC);

        // check
        assertInstanceOf(MSACPolynomialRobustEstimator.class, estimator);
        assertSame(evaluations, estimator.getEvaluations());
        assertEquals(2, estimator.getMinNumberOfEvaluations());
        assertSame(listener, estimator.getListener());
        assertFalse(estimator.isLocked());
        assertEquals(DEFAULT_PROGRESS_DELTA, estimator.getProgressDelta(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_CONFIDENCE, estimator.getConfidence(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_MAX_ITERATIONS, estimator.getMaxIterations());
        assertEquals(PolynomialRobustEstimator.DEFAULT_USE_GEOMETRIC_DISTANCE, estimator.isGeometricDistanceUsed());
        assertEquals(1, estimator.getDegree());
        assertTrue(estimator.isReady());
        assertNull(estimator.getQualityScores());
        assertEquals(RobustEstimatorMethod.MSAC, estimator.getMethod());

        // Force IllegalArgumentException
        assertThrows(IllegalArgumentException.class, () -> PolynomialRobustEstimator.create(wrongEvaluations,
                listener, RobustEstimatorMethod.MSAC));

        // test creator with degree, evaluations, listener and method
        estimator = PolynomialRobustEstimator.create(2, evaluations, listener, RobustEstimatorMethod.MSAC);

        // check
        assertInstanceOf(MSACPolynomialRobustEstimator.class, estimator);
        assertSame(evaluations, estimator.getEvaluations());
        assertEquals(EXPECTED_MIN_EVALUATIONS, estimator.getMinNumberOfEvaluations());
        assertSame(listener, estimator.getListener());
        assertFalse(estimator.isLocked());
        assertEquals(DEFAULT_PROGRESS_DELTA, estimator.getProgressDelta(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_CONFIDENCE, estimator.getConfidence(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_MAX_ITERATIONS, estimator.getMaxIterations());
        assertEquals(PolynomialRobustEstimator.DEFAULT_USE_GEOMETRIC_DISTANCE, estimator.isGeometricDistanceUsed());
        assertEquals(2, estimator.getDegree());
        assertTrue(estimator.isReady());
        assertNull(estimator.getQualityScores());
        assertEquals(RobustEstimatorMethod.MSAC, estimator.getMethod());

        // Force IllegalArgumentException
        assertThrows(IllegalArgumentException.class, () -> PolynomialRobustEstimator.create(0, evaluations,
                listener, RobustEstimatorMethod.MSAC));
        assertThrows(IllegalArgumentException.class, () -> PolynomialRobustEstimator.create(2, wrongEvaluations,
                listener, RobustEstimatorMethod.MSAC));
    }

    /**
     * Checks the behaviour of create when prosac method: creates prosac estimators.
     */
    @Test
    void create_whenProsacMethod_createsProsacEstimators() {
        // test empty creator
        var estimator = PolynomialRobustEstimator.create(RobustEstimatorMethod.PROSAC);

        // check
        assertInstanceOf(PROSACPolynomialRobustEstimator.class, estimator);
        assertNull(estimator.getEvaluations());
        assertEquals(2, estimator.getMinNumberOfEvaluations());
        assertNull(estimator.getListener());
        assertFalse(estimator.isLocked());
        assertEquals(DEFAULT_PROGRESS_DELTA, estimator.getProgressDelta(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_CONFIDENCE, estimator.getConfidence(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_MAX_ITERATIONS, estimator.getMaxIterations());
        assertEquals(PolynomialRobustEstimator.DEFAULT_USE_GEOMETRIC_DISTANCE, estimator.isGeometricDistanceUsed());
        assertEquals(PolynomialEstimator.MIN_DEGREE, estimator.getDegree());
        assertFalse(estimator.isReady());
        assertNull(estimator.getQualityScores());
        assertEquals(RobustEstimatorMethod.PROSAC, estimator.getMethod());

        // test creator with degree
        estimator = PolynomialRobustEstimator.create(2, RobustEstimatorMethod.PROSAC);

        // check
        assertInstanceOf(PROSACPolynomialRobustEstimator.class, estimator);
        assertNull(estimator.getEvaluations());
        assertEquals(EXPECTED_MIN_EVALUATIONS, estimator.getMinNumberOfEvaluations());
        assertNull(estimator.getListener());
        assertFalse(estimator.isLocked());
        assertEquals(DEFAULT_PROGRESS_DELTA, estimator.getProgressDelta(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_CONFIDENCE, estimator.getConfidence(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_MAX_ITERATIONS, estimator.getMaxIterations());
        assertEquals(PolynomialRobustEstimator.DEFAULT_USE_GEOMETRIC_DISTANCE, estimator.isGeometricDistanceUsed());
        assertEquals(2, estimator.getDegree());
        assertFalse(estimator.isReady());
        assertNull(estimator.getQualityScores());
        assertEquals(RobustEstimatorMethod.PROSAC, estimator.getMethod());

        // Force IllegalArgumentException
        assertThrows(IllegalArgumentException.class, () -> PolynomialRobustEstimator.create(0,
                RobustEstimatorMethod.PROSAC));

        // test creator with evaluations
        final var evaluations = new ArrayList<PolynomialEvaluation>();
        evaluations.add(new DirectPolynomialEvaluation());
        evaluations.add(new DirectPolynomialEvaluation());
        estimator = PolynomialRobustEstimator.create(evaluations, RobustEstimatorMethod.PROSAC);

        // check
        assertInstanceOf(PROSACPolynomialRobustEstimator.class, estimator);
        assertSame(evaluations, estimator.getEvaluations());
        assertEquals(2, estimator.getMinNumberOfEvaluations());
        assertNull(estimator.getListener());
        assertFalse(estimator.isLocked());
        assertEquals(DEFAULT_PROGRESS_DELTA, estimator.getProgressDelta(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_CONFIDENCE, estimator.getConfidence(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_MAX_ITERATIONS, estimator.getMaxIterations());
        assertEquals(PolynomialRobustEstimator.DEFAULT_USE_GEOMETRIC_DISTANCE, estimator.isGeometricDistanceUsed());
        assertEquals(PolynomialEstimator.MIN_DEGREE, estimator.getDegree());
        assertFalse(estimator.isReady());
        assertNull(estimator.getQualityScores());
        assertEquals(RobustEstimatorMethod.PROSAC, estimator.getMethod());

        // Force IllegalArgumentException
        final var wrongEvaluations = new ArrayList<PolynomialEvaluation>();
        assertThrows(IllegalArgumentException.class, () -> PolynomialRobustEstimator.create(wrongEvaluations,
                RobustEstimatorMethod.PROSAC));

        // test creator with listener
        estimator = PolynomialRobustEstimator.create(listener, RobustEstimatorMethod.PROSAC);

        // check
        assertInstanceOf(PROSACPolynomialRobustEstimator.class, estimator);
        assertNull(estimator.getEvaluations());
        assertEquals(2, estimator.getMinNumberOfEvaluations());
        assertSame(listener, estimator.getListener());
        assertFalse(estimator.isLocked());
        assertEquals(DEFAULT_PROGRESS_DELTA, estimator.getProgressDelta(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_CONFIDENCE, estimator.getConfidence(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_MAX_ITERATIONS, estimator.getMaxIterations());
        assertEquals(PolynomialRobustEstimator.DEFAULT_USE_GEOMETRIC_DISTANCE, estimator.isGeometricDistanceUsed());
        assertEquals(PolynomialEstimator.MIN_DEGREE, estimator.getDegree());
        assertFalse(estimator.isReady());
        assertNull(estimator.getQualityScores());
        assertEquals(RobustEstimatorMethod.PROSAC, estimator.getMethod());

        // test creator with degree and evaluations
        evaluations.add(new DirectPolynomialEvaluation());
        estimator = PolynomialRobustEstimator.create(2, evaluations, RobustEstimatorMethod.PROSAC);

        // check
        assertInstanceOf(PROSACPolynomialRobustEstimator.class, estimator);
        assertSame(estimator.getEvaluations(), evaluations);
        assertEquals(EXPECTED_MIN_EVALUATIONS, estimator.getMinNumberOfEvaluations());
        assertNull(estimator.getListener());
        assertFalse(estimator.isLocked());
        assertEquals(DEFAULT_PROGRESS_DELTA, estimator.getProgressDelta(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_CONFIDENCE, estimator.getConfidence(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_MAX_ITERATIONS, estimator.getMaxIterations());
        assertEquals(PolynomialRobustEstimator.DEFAULT_USE_GEOMETRIC_DISTANCE, estimator.isGeometricDistanceUsed());
        assertEquals(2, estimator.getDegree());
        assertFalse(estimator.isReady());
        assertNull(estimator.getQualityScores());
        assertEquals(RobustEstimatorMethod.PROSAC, estimator.getMethod());

        // Force IllegalArgumentException
        assertThrows(IllegalArgumentException.class, () -> PolynomialRobustEstimator.create(0, evaluations,
                RobustEstimatorMethod.PROSAC));
        assertThrows(IllegalArgumentException.class, () -> PolynomialRobustEstimator.create(2, wrongEvaluations,
                RobustEstimatorMethod.PROSAC));

        // test creator with degree and listener
        estimator = PolynomialRobustEstimator.create(2, listener, RobustEstimatorMethod.PROSAC);

        // check
        assertInstanceOf(PROSACPolynomialRobustEstimator.class, estimator);
        assertNull(estimator.getEvaluations());
        assertEquals(EXPECTED_MIN_EVALUATIONS, estimator.getMinNumberOfEvaluations());
        assertSame(listener, estimator.getListener());
        assertFalse(estimator.isLocked());
        assertEquals(DEFAULT_PROGRESS_DELTA, estimator.getProgressDelta(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_CONFIDENCE, estimator.getConfidence(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_MAX_ITERATIONS, estimator.getMaxIterations());
        assertEquals(PolynomialRobustEstimator.DEFAULT_USE_GEOMETRIC_DISTANCE, estimator.isGeometricDistanceUsed());
        assertEquals(2, estimator.getDegree());
        assertFalse(estimator.isReady());
        assertNull(estimator.getQualityScores());
        assertEquals(RobustEstimatorMethod.PROSAC, estimator.getMethod());

        // Force IllegalArgumentException
        assertThrows(IllegalArgumentException.class, () -> PolynomialRobustEstimator.create(0, listener,
                RobustEstimatorMethod.PROSAC));

        // test creator with evaluations and listener
        estimator = PolynomialRobustEstimator.create(evaluations, listener, RobustEstimatorMethod.PROSAC);

        // check
        assertInstanceOf(PROSACPolynomialRobustEstimator.class, estimator);
        assertSame(evaluations, estimator.getEvaluations());
        assertEquals(2, estimator.getMinNumberOfEvaluations());
        assertSame(listener, estimator.getListener());
        assertFalse(estimator.isLocked());
        assertEquals(DEFAULT_PROGRESS_DELTA, estimator.getProgressDelta(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_CONFIDENCE, estimator.getConfidence(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_MAX_ITERATIONS, estimator.getMaxIterations());
        assertEquals(PolynomialRobustEstimator.DEFAULT_USE_GEOMETRIC_DISTANCE, estimator.isGeometricDistanceUsed());
        assertEquals(1, estimator.getDegree());
        assertFalse(estimator.isReady());
        assertNull(estimator.getQualityScores());
        assertEquals(RobustEstimatorMethod.PROSAC, estimator.getMethod());

        // Force IllegalArgumentException
        assertThrows(IllegalArgumentException.class, () -> PolynomialRobustEstimator.create(wrongEvaluations,
                listener, RobustEstimatorMethod.PROSAC));

        // test creator with degree, evaluations and listener
        estimator = PolynomialRobustEstimator.create(2, evaluations, listener, RobustEstimatorMethod.PROSAC);

        // check
        assertInstanceOf(PROSACPolynomialRobustEstimator.class, estimator);
        assertSame(evaluations, estimator.getEvaluations());
        assertEquals(EXPECTED_MIN_EVALUATIONS, estimator.getMinNumberOfEvaluations());
        assertSame(listener, estimator.getListener());
        assertFalse(estimator.isLocked());
        assertEquals(DEFAULT_PROGRESS_DELTA, estimator.getProgressDelta(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_CONFIDENCE, estimator.getConfidence(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_MAX_ITERATIONS, estimator.getMaxIterations());
        assertEquals(PolynomialRobustEstimator.DEFAULT_USE_GEOMETRIC_DISTANCE, estimator.isGeometricDistanceUsed());
        assertEquals(2, estimator.getDegree());
        assertFalse(estimator.isReady());
        assertNull(estimator.getQualityScores());
        assertEquals(RobustEstimatorMethod.PROSAC, estimator.getMethod());

        // Force IllegalArgumentException
        assertThrows(IllegalArgumentException.class, () -> PolynomialRobustEstimator.create(0, evaluations,
                listener, RobustEstimatorMethod.PROSAC));
        assertThrows(IllegalArgumentException.class, () -> PolynomialRobustEstimator.create(2, wrongEvaluations,
                listener, RobustEstimatorMethod.PROSAC));
    }

    /**
     * Checks the behaviour of create when promeds method: creates promeds estimators.
     */
    @Test
    void create_whenPromedsMethod_createsPromedsEstimators() {
        // test empty creator
        var estimator = PolynomialRobustEstimator.create(RobustEstimatorMethod.PROMEDS);

        // check
        assertInstanceOf(PROMedSPolynomialRobustEstimator.class, estimator);
        assertNull(estimator.getEvaluations());
        assertEquals(2, estimator.getMinNumberOfEvaluations());
        assertNull(estimator.getListener());
        assertFalse(estimator.isLocked());
        assertEquals(DEFAULT_PROGRESS_DELTA, estimator.getProgressDelta(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_CONFIDENCE, estimator.getConfidence(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_MAX_ITERATIONS, estimator.getMaxIterations());
        assertEquals(PolynomialRobustEstimator.DEFAULT_USE_GEOMETRIC_DISTANCE, estimator.isGeometricDistanceUsed());
        assertEquals(PolynomialEstimator.MIN_DEGREE, estimator.getDegree());
        assertFalse(estimator.isReady());
        assertNull(estimator.getQualityScores());
        assertEquals(RobustEstimatorMethod.PROMEDS, estimator.getMethod());

        // test creator with degree
        estimator = PolynomialRobustEstimator.create(2, RobustEstimatorMethod.PROMEDS);

        // check
        assertInstanceOf(PROMedSPolynomialRobustEstimator.class, estimator);
        assertNull(estimator.getEvaluations());
        assertEquals(EXPECTED_MIN_EVALUATIONS, estimator.getMinNumberOfEvaluations());
        assertNull(estimator.getListener());
        assertFalse(estimator.isLocked());
        assertEquals(DEFAULT_PROGRESS_DELTA, estimator.getProgressDelta(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_CONFIDENCE, estimator.getConfidence(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_MAX_ITERATIONS, estimator.getMaxIterations());
        assertEquals(PolynomialRobustEstimator.DEFAULT_USE_GEOMETRIC_DISTANCE, estimator.isGeometricDistanceUsed());
        assertEquals(2, estimator.getDegree());
        assertFalse(estimator.isReady());
        assertNull(estimator.getQualityScores());
        assertEquals(RobustEstimatorMethod.PROMEDS, estimator.getMethod());

        // Force IllegalArgumentException
        assertThrows(IllegalArgumentException.class, () -> PolynomialRobustEstimator.create(0,
                RobustEstimatorMethod.PROMEDS));

        // test creator with evaluations
        final var evaluations = new ArrayList<PolynomialEvaluation>();
        evaluations.add(new DirectPolynomialEvaluation());
        evaluations.add(new DirectPolynomialEvaluation());
        estimator = PolynomialRobustEstimator.create(evaluations, RobustEstimatorMethod.PROMEDS);

        // check
        assertInstanceOf(PROMedSPolynomialRobustEstimator.class, estimator);
        assertSame(estimator.getEvaluations(), evaluations);
        assertEquals(2, estimator.getMinNumberOfEvaluations());
        assertNull(estimator.getListener());
        assertFalse(estimator.isLocked());
        assertEquals(DEFAULT_PROGRESS_DELTA, estimator.getProgressDelta(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_CONFIDENCE, estimator.getConfidence(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_MAX_ITERATIONS, estimator.getMaxIterations());
        assertEquals(PolynomialRobustEstimator.DEFAULT_USE_GEOMETRIC_DISTANCE, estimator.isGeometricDistanceUsed());
        assertEquals(PolynomialEstimator.MIN_DEGREE, estimator.getDegree());
        assertFalse(estimator.isReady());
        assertNull(estimator.getQualityScores());
        assertEquals(RobustEstimatorMethod.PROMEDS, estimator.getMethod());

        // Force IllegalArgumentException
        final var wrongEvaluations = new ArrayList<PolynomialEvaluation>();
        assertThrows(IllegalArgumentException.class, () -> PolynomialRobustEstimator.create(wrongEvaluations,
                RobustEstimatorMethod.PROMEDS));

        // test creator with listener
        estimator = PolynomialRobustEstimator.create(listener, RobustEstimatorMethod.PROMEDS);

        // check
        assertInstanceOf(PROMedSPolynomialRobustEstimator.class, estimator);
        assertNull(estimator.getEvaluations());
        assertEquals(2, estimator.getMinNumberOfEvaluations());
        assertSame(listener, estimator.getListener());
        assertFalse(estimator.isLocked());
        assertEquals(DEFAULT_PROGRESS_DELTA, estimator.getProgressDelta(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_CONFIDENCE, estimator.getConfidence(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_MAX_ITERATIONS, estimator.getMaxIterations());
        assertEquals(PolynomialRobustEstimator.DEFAULT_USE_GEOMETRIC_DISTANCE, estimator.isGeometricDistanceUsed());
        assertEquals(PolynomialEstimator.MIN_DEGREE, estimator.getDegree());
        assertFalse(estimator.isReady());
        assertNull(estimator.getQualityScores());
        assertEquals(RobustEstimatorMethod.PROMEDS, estimator.getMethod());

        // test creator with degree and evaluations
        evaluations.add(new DirectPolynomialEvaluation());
        estimator = PolynomialRobustEstimator.create(2, evaluations, RobustEstimatorMethod.PROMEDS);

        // check
        assertInstanceOf(PROMedSPolynomialRobustEstimator.class, estimator);
        assertSame(evaluations, estimator.getEvaluations());
        assertEquals(EXPECTED_MIN_EVALUATIONS, estimator.getMinNumberOfEvaluations());
        assertNull(estimator.getListener());
        assertFalse(estimator.isLocked());
        assertEquals(DEFAULT_PROGRESS_DELTA, estimator.getProgressDelta(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_CONFIDENCE, estimator.getConfidence(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_MAX_ITERATIONS, estimator.getMaxIterations());
        assertEquals(PolynomialRobustEstimator.DEFAULT_USE_GEOMETRIC_DISTANCE, estimator.isGeometricDistanceUsed());
        assertEquals(2, estimator.getDegree());
        assertFalse(estimator.isReady());
        assertNull(estimator.getQualityScores());
        assertEquals(RobustEstimatorMethod.PROMEDS, estimator.getMethod());

        // Force IllegalArgumentException
        assertThrows(IllegalArgumentException.class, () -> PolynomialRobustEstimator.create(0, evaluations,
                RobustEstimatorMethod.PROMEDS));
        assertThrows(IllegalArgumentException.class, () -> PolynomialRobustEstimator.create(2, wrongEvaluations,
                RobustEstimatorMethod.PROMEDS));

        // test creator with degree and listener
        estimator = PolynomialRobustEstimator.create(2, listener, RobustEstimatorMethod.PROMEDS);

        // check
        assertInstanceOf(PROMedSPolynomialRobustEstimator.class, estimator);
        assertNull(estimator.getEvaluations());
        assertEquals(EXPECTED_MIN_EVALUATIONS, estimator.getMinNumberOfEvaluations());
        assertSame(listener, estimator.getListener());
        assertFalse(estimator.isLocked());
        assertEquals(DEFAULT_PROGRESS_DELTA, estimator.getProgressDelta(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_CONFIDENCE, estimator.getConfidence(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_MAX_ITERATIONS, estimator.getMaxIterations());
        assertEquals(PolynomialRobustEstimator.DEFAULT_USE_GEOMETRIC_DISTANCE, estimator.isGeometricDistanceUsed());
        assertEquals(2, estimator.getDegree());
        assertFalse(estimator.isReady());
        assertNull(estimator.getQualityScores());
        assertEquals(RobustEstimatorMethod.PROMEDS, estimator.getMethod());

        // Force IllegalArgumentException
        assertThrows(IllegalArgumentException.class, () -> PolynomialRobustEstimator.create(0, listener,
                RobustEstimatorMethod.PROMEDS));

        // test creator with evaluations and listener
        estimator = PolynomialRobustEstimator.create(evaluations, listener, RobustEstimatorMethod.PROMEDS);

        // check
        assertInstanceOf(PROMedSPolynomialRobustEstimator.class, estimator);
        assertSame(evaluations, estimator.getEvaluations());
        assertEquals(2, estimator.getMinNumberOfEvaluations());
        assertSame(listener, estimator.getListener());
        assertFalse(estimator.isLocked());
        assertEquals(DEFAULT_PROGRESS_DELTA, estimator.getProgressDelta(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_CONFIDENCE, estimator.getConfidence(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_MAX_ITERATIONS, estimator.getMaxIterations());
        assertEquals(PolynomialRobustEstimator.DEFAULT_USE_GEOMETRIC_DISTANCE, estimator.isGeometricDistanceUsed());
        assertEquals(1, estimator.getDegree());
        assertFalse(estimator.isReady());
        assertNull(estimator.getQualityScores());
        assertEquals(RobustEstimatorMethod.PROMEDS, estimator.getMethod());

        // Force IllegalArgumentException
        assertThrows(IllegalArgumentException.class, () -> PolynomialRobustEstimator.create(wrongEvaluations,
                listener, RobustEstimatorMethod.PROMEDS));

        // test creator with degree, evaluations and listener
        estimator = PolynomialRobustEstimator.create(2, evaluations, listener,
                RobustEstimatorMethod.PROMEDS);

        // check
        assertInstanceOf(PROMedSPolynomialRobustEstimator.class, estimator);
        assertSame(evaluations, estimator.getEvaluations());
        assertEquals(EXPECTED_MIN_EVALUATIONS, estimator.getMinNumberOfEvaluations());
        assertSame(listener, estimator.getListener());
        assertFalse(estimator.isLocked());
        assertEquals(DEFAULT_PROGRESS_DELTA, estimator.getProgressDelta(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_CONFIDENCE, estimator.getConfidence(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_MAX_ITERATIONS, estimator.getMaxIterations());
        assertEquals(PolynomialRobustEstimator.DEFAULT_USE_GEOMETRIC_DISTANCE, estimator.isGeometricDistanceUsed());
        assertEquals(2, estimator.getDegree());
        assertFalse(estimator.isReady());
        assertNull(estimator.getQualityScores());
        assertEquals(RobustEstimatorMethod.PROMEDS, estimator.getMethod());

        // Force IllegalArgumentException
        assertThrows(IllegalArgumentException.class, () -> PolynomialRobustEstimator.create(0, evaluations,
                listener, RobustEstimatorMethod.PROMEDS));
        assertThrows(IllegalArgumentException.class, () -> PolynomialRobustEstimator.create(2, wrongEvaluations,
                listener, RobustEstimatorMethod.PROMEDS));
    }

    /**
     * Checks the behaviour of getSeed and setSeed: the seed is null by default and can be stored and cleared.
     *
     * @throws LockedException if an error occurs.
     */
    @Test
    void setSeed_whenNotLocked_updatesValue() throws LockedException {
        final var estimator = new RANSACPolynomialRobustEstimator();

        assertNull(estimator.getSeed());

        estimator.setSeed(SEED);
        assertEquals(SEED, estimator.getSeed());

        estimator.setSeed(null);
        assertNull(estimator.getSeed());
    }

    /**
     * Checks the behaviour of setSeed when locked: throws LockedException.
     */
    @Test
    void setSeed_whenLocked_throwsLockedException() {
        final var estimator = new RANSACPolynomialRobustEstimator();
        estimator.locked = true;

        assertThrows(LockedException.class, () -> estimator.setSeed(SEED));
        assertNull(estimator.getSeed());
    }
}
