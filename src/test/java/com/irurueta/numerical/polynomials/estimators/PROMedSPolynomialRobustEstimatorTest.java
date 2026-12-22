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
import com.irurueta.numerical.NotReadyException;
import com.irurueta.numerical.polynomials.Polynomial;
import com.irurueta.numerical.robust.RobustEstimatorException;
import com.irurueta.numerical.robust.RobustEstimatorMethod;
import com.irurueta.statistics.GaussianRandomizer;
import com.irurueta.statistics.UniformRandomizer;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.extension.ExtendWith;
import org.mockito.Mock;
import org.mockito.junit.jupiter.MockitoExtension;

import java.util.ArrayList;
import java.util.Random;

import static org.junit.jupiter.api.Assertions.assertArrayEquals;
import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertFalse;
import static org.junit.jupiter.api.Assertions.assertNull;
import static org.junit.jupiter.api.Assertions.assertSame;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;
import static org.mockito.ArgumentMatchers.any;
import static org.mockito.ArgumentMatchers.anyFloat;
import static org.mockito.ArgumentMatchers.anyInt;
import static org.mockito.ArgumentMatchers.eq;
import static org.mockito.Mockito.atLeast;
import static org.mockito.Mockito.atLeastOnce;
import static org.mockito.Mockito.clearInvocations;
import static org.mockito.Mockito.never;
import static org.mockito.Mockito.verify;

/**
 * Tests for {@link PROMedSPolynomialRobustEstimator}.
 */
@ExtendWith(MockitoExtension.class)
class PROMedSPolynomialRobustEstimatorTest {

    /**
     * Seed of the random generators used by these tests, so that they are reproducible.
     */
    private static final long SEED = 1_402_267_587L;

    /**
     * Constant min random value.
     */
    private static final double MIN_RANDOM_VALUE = -10.0;
    /**
     * Constant max random value.
     */
    private static final double MAX_RANDOM_VALUE = 10.0;

    /**
     * Constant absolute error.
     */
    private static final double ABSOLUTE_ERROR = 1e-8;

    /**
     * Constant percentage outlier.
     */
    private static final int PERCENTAGE_OUTLIER = 20;

    /**
     * Constant min evaluations.
     */
    private static final int MIN_EVALUATIONS = 500;
    /**
     * Constant max evaluations.
     */
    private static final int MAX_EVALUATIONS = 1000;

    /**
     * Constant std error.
     */
    private static final double STD_ERROR = 100.0;

    /**
     * Constant min score error.
     */
    private static final double MIN_SCORE_ERROR = -0.3;
    /**
     * Constant max score error.
     */
    private static final double MAX_SCORE_ERROR = 0.3;

    /**
     * Constant times.
     */
    private static final int TIMES = 10;

    /**
     * Progress delta used to test progress notification configuration.
     */
    private static final float PROGRESS_DELTA = 0.5f;

    /**
     * Confidence used to test robust estimator configuration.
     */
    private static final double CONFIDENCE = 0.5;

    /**
     * Maximum number of iterations used to test robust estimator configuration.
     */
    private static final int MAX_ITERATIONS = 10;

    /**
     * Upper bound (exclusive) of the random percentage used to decide whether an evaluation is an outlier.
     */
    private static final int MAX_PERCENTAGE = 100;

    /**
     * Field listener.
     */
    @Mock
    private PolynomialRobustEstimatorListener listener;

    /**
     * Checks the behaviour of constructor when empty: sets default values.
     */
    @Test
    void constructor_whenEmpty_setsDefaultValues() {
        // test empty constructor
        final var estimator = new PROMedSPolynomialRobustEstimator();

        // check correctness
        assertEquals(PROMedSPolynomialRobustEstimator.DEFAULT_STOP_THRESHOLD, estimator.getStopThreshold(), 0.0);
        assertEquals(RobustEstimatorMethod.PROMEDS, estimator.getMethod());
        assertNull(estimator.getEvaluations());
        assertEquals(PolynomialEstimator.getMinNumberOfEvaluations(PolynomialEstimator.MIN_DEGREE),
                estimator.getMinNumberOfEvaluations());
        assertNull(estimator.getListener());
        assertFalse(estimator.isLocked());
        assertEquals(PolynomialRobustEstimator.DEFAULT_PROGRESS_DELTA, estimator.getProgressDelta(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_CONFIDENCE, estimator.getConfidence(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_MAX_ITERATIONS, estimator.getMaxIterations());
        assertEquals(PolynomialRobustEstimator.DEFAULT_USE_GEOMETRIC_DISTANCE, estimator.isGeometricDistanceUsed());
        assertEquals(PolynomialEstimator.MIN_DEGREE, estimator.getDegree());
        assertFalse(estimator.isReady());
        assertNull(estimator.getQualityScores());
    }

    /**
     * Checks the behaviour of constructor when degree: sets values.
     */
    @Test
    void constructor_whenDegree_setsValues() {
        // test constructor with degree
        final var estimator = new PROMedSPolynomialRobustEstimator(2);

        // check correctness
        assertEquals(PROMedSPolynomialRobustEstimator.DEFAULT_STOP_THRESHOLD, estimator.getStopThreshold(), 0.0);
        assertEquals(RobustEstimatorMethod.PROMEDS, estimator.getMethod());
        assertNull(estimator.getEvaluations());
        assertEquals(PolynomialEstimator.getMinNumberOfEvaluations(2), estimator.getMinNumberOfEvaluations());
        assertNull(estimator.getListener());
        assertFalse(estimator.isLocked());
        assertEquals(PolynomialRobustEstimator.DEFAULT_PROGRESS_DELTA, estimator.getProgressDelta(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_CONFIDENCE, estimator.getConfidence(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_MAX_ITERATIONS, estimator.getMaxIterations());
        assertEquals(PolynomialRobustEstimator.DEFAULT_USE_GEOMETRIC_DISTANCE, estimator.isGeometricDistanceUsed());
        assertEquals(2, estimator.getDegree());
        assertFalse(estimator.isReady());
        assertNull(estimator.getQualityScores());
    }

    /**
     * Checks the behaviour of constructor when degree are invalid: throws illegal argument exception.
     */
    @Test
    void constructor_whenDegreeAreInvalid_throwsIllegalArgumentException() {
        // Force IllegalArgumentException
        assertThrows(IllegalArgumentException.class, () -> new PROMedSPolynomialRobustEstimator(0));
    }

    /**
     * Checks the behaviour of constructor when evaluations: sets values.
     */
    @Test
    void constructor_whenEvaluations_setsValues() {
        // test constructor with evaluations
        final var evaluations = new ArrayList<PolynomialEvaluation>();
        evaluations.add(new DirectPolynomialEvaluation());
        evaluations.add(new DirectPolynomialEvaluation());
        final var estimator = new PROMedSPolynomialRobustEstimator(evaluations);

        // check correctness
        assertEquals(PROMedSPolynomialRobustEstimator.DEFAULT_STOP_THRESHOLD, estimator.getStopThreshold(), 0.0);
        assertEquals(RobustEstimatorMethod.PROMEDS, estimator.getMethod());
        assertSame(evaluations, estimator.getEvaluations());
        assertEquals(PolynomialEstimator.getMinNumberOfEvaluations(PolynomialEstimator.MIN_DEGREE),
                estimator.getMinNumberOfEvaluations());
        assertNull(estimator.getListener());
        assertFalse(estimator.isLocked());
        assertEquals(PolynomialRobustEstimator.DEFAULT_PROGRESS_DELTA, estimator.getProgressDelta(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_CONFIDENCE, estimator.getConfidence(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_MAX_ITERATIONS, estimator.getMaxIterations());
        assertEquals(PolynomialRobustEstimator.DEFAULT_USE_GEOMETRIC_DISTANCE, estimator.isGeometricDistanceUsed());
        assertEquals(PolynomialEstimator.MIN_DEGREE, estimator.getDegree());
        assertFalse(estimator.isReady());
        assertNull(estimator.getQualityScores());
    }

    /**
     * Checks the behaviour of constructor when evaluations are invalid: throws illegal argument exception.
     */
    @Test
    void constructor_whenEvaluationsAreInvalid_throwsIllegalArgumentException() {
        // Force IllegalArgumentException
        final var wrongEvaluations = new ArrayList<PolynomialEvaluation>();
        assertThrows(IllegalArgumentException.class, () -> new PROMedSPolynomialRobustEstimator(wrongEvaluations));
    }

    /**
     * Checks the behaviour of constructor when listener: sets values.
     */
    @Test
    void constructor_whenListener_setsValues() {
        // test constructor with listener
        final var estimator = new PROMedSPolynomialRobustEstimator(listener);

        // check correctness
        assertEquals(PROMedSPolynomialRobustEstimator.DEFAULT_STOP_THRESHOLD, estimator.getStopThreshold(), 0.0);
        assertEquals(RobustEstimatorMethod.PROMEDS, estimator.getMethod());
        assertNull(estimator.getEvaluations());
        assertEquals(PolynomialEstimator.getMinNumberOfEvaluations(PolynomialEstimator.MIN_DEGREE),
                estimator.getMinNumberOfEvaluations());
        assertSame(listener, estimator.getListener());
        assertFalse(estimator.isLocked());
        assertEquals(PolynomialRobustEstimator.DEFAULT_PROGRESS_DELTA, estimator.getProgressDelta(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_CONFIDENCE, estimator.getConfidence(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_MAX_ITERATIONS, estimator.getMaxIterations());
        assertEquals(PolynomialRobustEstimator.DEFAULT_USE_GEOMETRIC_DISTANCE, estimator.isGeometricDistanceUsed());
        assertEquals(PolynomialEstimator.MIN_DEGREE, estimator.getDegree());
        assertFalse(estimator.isReady());
        assertNull(estimator.getQualityScores());
    }

    /**
     * Checks the behaviour of constructor when degree and evaluations: sets values.
     */
    @Test
    void constructor_whenDegreeAndEvaluations_setsValues() {
        final var evaluations = new ArrayList<PolynomialEvaluation>();
        evaluations.add(new DirectPolynomialEvaluation());
        evaluations.add(new DirectPolynomialEvaluation());

        // test constructor with degree and evaluations
        evaluations.add(new DirectPolynomialEvaluation());
        final var estimator = new PROMedSPolynomialRobustEstimator(2, evaluations);

        // check correctness
        assertEquals(PROMedSPolynomialRobustEstimator.DEFAULT_STOP_THRESHOLD, estimator.getStopThreshold(), 0.0);
        assertEquals(RobustEstimatorMethod.PROMEDS, estimator.getMethod());
        assertSame(evaluations, estimator.getEvaluations());
        assertEquals(PolynomialEstimator.getMinNumberOfEvaluations(2), estimator.getMinNumberOfEvaluations());
        assertNull(estimator.getListener());
        assertFalse(estimator.isLocked());
        assertEquals(PolynomialRobustEstimator.DEFAULT_PROGRESS_DELTA, estimator.getProgressDelta(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_CONFIDENCE, estimator.getConfidence(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_MAX_ITERATIONS, estimator.getMaxIterations());
        assertEquals(PolynomialRobustEstimator.DEFAULT_USE_GEOMETRIC_DISTANCE, estimator.isGeometricDistanceUsed());
        assertEquals(2, estimator.getDegree());
        assertFalse(estimator.isReady());
        assertNull(estimator.getQualityScores());
    }

    /**
     * Checks the behaviour of constructor when degree and evaluations are invalid: throws illegal argument exception.
     */
    @Test
    void constructor_whenDegreeAndEvaluationsAreInvalid_throwsIllegalArgumentException() {
        final var evaluations = new ArrayList<PolynomialEvaluation>();
        evaluations.add(new DirectPolynomialEvaluation());
        evaluations.add(new DirectPolynomialEvaluation());
        evaluations.add(new DirectPolynomialEvaluation());
        final var wrongEvaluations = new ArrayList<PolynomialEvaluation>();

        // Force IllegalArgumentException
        assertThrows(IllegalArgumentException.class, () -> new PROMedSPolynomialRobustEstimator(0, evaluations));
        assertThrows(IllegalArgumentException.class, () -> new PROMedSPolynomialRobustEstimator(2,
                wrongEvaluations));
    }

    /**
     * Checks the behaviour of constructor when degree and listener: sets values.
     */
    @Test
    void constructor_whenDegreeAndListener_setsValues() {
        // test constructor with degree and listener
        final var estimator = new PROMedSPolynomialRobustEstimator(2, listener);

        // check correctness
        assertEquals(PROMedSPolynomialRobustEstimator.DEFAULT_STOP_THRESHOLD, estimator.getStopThreshold(), 0.0);
        assertEquals(RobustEstimatorMethod.PROMEDS, estimator.getMethod());
        assertNull(estimator.getEvaluations());
        assertEquals(PolynomialEstimator.getMinNumberOfEvaluations(2), estimator.getMinNumberOfEvaluations());
        assertSame(listener, estimator.getListener());
        assertFalse(estimator.isLocked());
        assertEquals(PolynomialRobustEstimator.DEFAULT_PROGRESS_DELTA, estimator.getProgressDelta(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_CONFIDENCE, estimator.getConfidence(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_MAX_ITERATIONS, estimator.getMaxIterations());
        assertEquals(PolynomialRobustEstimator.DEFAULT_USE_GEOMETRIC_DISTANCE, estimator.isGeometricDistanceUsed());
        assertEquals(2, estimator.getDegree());
        assertFalse(estimator.isReady());
        assertNull(estimator.getQualityScores());
    }

    /**
     * Checks the behaviour of constructor when degree and listener are invalid: throws illegal argument exception.
     */
    @Test
    void constructor_whenDegreeAndListenerAreInvalid_throwsIllegalArgumentException() {
        // Force IllegalArgumentException
        assertThrows(IllegalArgumentException.class,
                () -> new PROMedSPolynomialRobustEstimator(0, listener));
    }

    /**
     * Checks the behaviour of constructor when evaluations and listener: sets values.
     */
    @Test
    void constructor_whenEvaluationsAndListener_setsValues() {
        final var evaluations = new ArrayList<PolynomialEvaluation>();
        evaluations.add(new DirectPolynomialEvaluation());
        evaluations.add(new DirectPolynomialEvaluation());
        evaluations.add(new DirectPolynomialEvaluation());

        // test constructor with evaluations and listener
        final var estimator = new PROMedSPolynomialRobustEstimator(evaluations, listener);

        // check correctness
        assertEquals(PROMedSPolynomialRobustEstimator.DEFAULT_STOP_THRESHOLD, estimator.getStopThreshold(), 0.0);
        assertEquals(RobustEstimatorMethod.PROMEDS, estimator.getMethod());
        assertSame(evaluations, estimator.getEvaluations());
        assertEquals(PolynomialEstimator.getMinNumberOfEvaluations(PolynomialEstimator.MIN_DEGREE),
                estimator.getMinNumberOfEvaluations());
        assertSame(listener, estimator.getListener());
        assertFalse(estimator.isLocked());
        assertEquals(PolynomialRobustEstimator.DEFAULT_PROGRESS_DELTA, estimator.getProgressDelta(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_CONFIDENCE, estimator.getConfidence(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_MAX_ITERATIONS, estimator.getMaxIterations());
        assertEquals(PolynomialRobustEstimator.DEFAULT_USE_GEOMETRIC_DISTANCE, estimator.isGeometricDistanceUsed());
        assertEquals(PolynomialEstimator.MIN_DEGREE, estimator.getDegree());
        assertFalse(estimator.isReady());
        assertNull(estimator.getQualityScores());
    }

    /**
     * Checks the behaviour of constructor when evaluations and listener are invalid: throws illegal argument exception.
     */
    @Test
    void constructor_whenEvaluationsAndListenerAreInvalid_throwsIllegalArgumentException() {
        final var wrongEvaluations = new ArrayList<PolynomialEvaluation>();

        // Force IllegalArgumentException
        assertThrows(IllegalArgumentException.class, () -> new PROMedSPolynomialRobustEstimator(wrongEvaluations,
                listener));
    }

    /**
     * Checks the behaviour of constructor when degree evaluations and listener: sets values.
     */
    @Test
    void constructor_whenDegreeEvaluationsAndListener_setsValues() {
        final var evaluations = new ArrayList<PolynomialEvaluation>();
        evaluations.add(new DirectPolynomialEvaluation());
        evaluations.add(new DirectPolynomialEvaluation());
        evaluations.add(new DirectPolynomialEvaluation());

        // test constructor with degree, evaluations and listener
        final var estimator = new PROMedSPolynomialRobustEstimator(2, evaluations, listener);

        // check correctness
        assertEquals(PROMedSPolynomialRobustEstimator.DEFAULT_STOP_THRESHOLD, estimator.getStopThreshold(), 0.0);
        assertEquals(RobustEstimatorMethod.PROMEDS, estimator.getMethod());
        assertSame(evaluations, estimator.getEvaluations());
        assertEquals(PolynomialEstimator.getMinNumberOfEvaluations(2), estimator.getMinNumberOfEvaluations());
        assertSame(listener, estimator.getListener());
        assertFalse(estimator.isLocked());
        assertEquals(PolynomialRobustEstimator.DEFAULT_PROGRESS_DELTA, estimator.getProgressDelta(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_CONFIDENCE, estimator.getConfidence(), 0.0);
        assertEquals(PolynomialRobustEstimator.DEFAULT_MAX_ITERATIONS, estimator.getMaxIterations());
        assertEquals(PolynomialRobustEstimator.DEFAULT_USE_GEOMETRIC_DISTANCE, estimator.isGeometricDistanceUsed());
        assertEquals(2, estimator.getDegree());
        assertFalse(estimator.isReady());
        assertNull(estimator.getQualityScores());
    }

    /**
     * Checks the behaviour of constructor when degree evaluations and listener are invalid: throws illegal argument exception.
     */
    @Test
    void constructor_whenDegreeEvaluationsAndListenerAreInvalid_throwsIllegalArgumentException() {
        final var evaluations = new ArrayList<PolynomialEvaluation>();
        evaluations.add(new DirectPolynomialEvaluation());
        evaluations.add(new DirectPolynomialEvaluation());
        evaluations.add(new DirectPolynomialEvaluation());
        final var wrongEvaluations = new ArrayList<PolynomialEvaluation>();

        // Force IllegalArgumentException
        assertThrows(IllegalArgumentException.class, () -> new PROMedSPolynomialRobustEstimator(0, evaluations,
                listener));
        assertThrows(IllegalArgumentException.class, () -> new PROMedSPolynomialRobustEstimator(2,
                wrongEvaluations, listener));
    }

    /**
     * Checks the behaviour of get threshold when default: returns default value.
     *
     * @throws LockedException if an error occurs.
     */
    @Test
    void getThreshold_whenDefault_returnsDefaultValue() throws LockedException {
        final var estimator = new PROMedSPolynomialRobustEstimator();

        // check default value
        assertEquals(PROMedSPolynomialRobustEstimator.DEFAULT_STOP_THRESHOLD, estimator.getStopThreshold(), 0.0);
    }

    /**
     * Checks the behaviour of set threshold when valid value: updates value.
     *
     * @throws LockedException if an error occurs.
     */
    @Test
    void setThreshold_whenValidValue_updatesValue() throws LockedException {
        final var estimator = new PROMedSPolynomialRobustEstimator();

        // set new value
        estimator.setStopThreshold(1.0);

        // check correctness
        assertEquals(1.0, estimator.getStopThreshold(), 0.0);
    }

    /**
     * Checks the behaviour of set threshold when invalid value: throws illegal argument exception.
     *
     * @throws LockedException if an error occurs.
     */
    @Test
    void setThreshold_whenInvalidValue_throwsIllegalArgumentException() throws LockedException {
        final var estimator = new PROMedSPolynomialRobustEstimator();

        // Force IllegalArgumentException
        assertThrows(IllegalArgumentException.class, () -> estimator.setStopThreshold(0.0));
    }

    /**
     * Checks the behaviour of get evaluations when default: returns default value.
     *
     * @throws LockedException if an error occurs.
     */
    @Test
    void getEvaluations_whenDefault_returnsDefaultValue() throws LockedException {
        final var estimator = new PROMedSPolynomialRobustEstimator();

        // check default value
        assertNull(estimator.getEvaluations());
    }

    /**
     * Checks the behaviour of set evaluations when valid value: updates value.
     *
     * @throws LockedException if an error occurs.
     */
    @Test
    void setEvaluations_whenValidValue_updatesValue() throws LockedException {
        final var estimator = new PROMedSPolynomialRobustEstimator();

        // set new value
        final var evaluations = new ArrayList<PolynomialEvaluation>();
        evaluations.add(new DirectPolynomialEvaluation());
        evaluations.add(new DirectPolynomialEvaluation());
        estimator.setEvaluations(evaluations);

        // check correctness
        assertSame(evaluations, estimator.getEvaluations());
    }

    /**
     * Checks the behaviour of set evaluations when invalid value: throws illegal argument exception.
     *
     * @throws LockedException if an error occurs.
     */
    @Test
    void setEvaluations_whenInvalidValue_throwsIllegalArgumentException() throws LockedException {
        final var estimator = new PROMedSPolynomialRobustEstimator();

        // Force IllegalArgumentException
        assertThrows(IllegalArgumentException.class, () -> estimator.setEvaluations(null));
        final var wrong = new ArrayList<PolynomialEvaluation>();
        assertThrows(IllegalArgumentException.class, () -> estimator.setEvaluations(wrong));
    }

    /**
     * Checks the behaviour of get listener when default: returns default value.
     */
    @Test
    void getListener_whenDefault_returnsDefaultValue() {
        final var estimator = new PROMedSPolynomialRobustEstimator();

        // check default value
        assertNull(estimator.getListener());
    }

    /**
     * Checks the behaviour of set listener when valid value: updates value.
     */
    @Test
    void setListener_whenValidValue_updatesValue() {
        final var estimator = new PROMedSPolynomialRobustEstimator();

        // set new value
        estimator.setListener(listener);

        // check correctness
        assertSame(estimator.getListener(), listener);
    }

    /**
     * Checks the behaviour of get progress delta when default: returns default value.
     *
     * @throws LockedException if an error occurs.
     */
    @Test
    void getProgressDelta_whenDefault_returnsDefaultValue() throws LockedException {
        final var estimator = new PROMedSPolynomialRobustEstimator();

        // check default value
        assertEquals(PolynomialRobustEstimator.DEFAULT_PROGRESS_DELTA, estimator.getProgressDelta(), 0.0);
    }

    /**
     * Checks the behaviour of set progress delta when valid value: updates value.
     *
     * @throws LockedException if an error occurs.
     */
    @Test
    void setProgressDelta_whenValidValue_updatesValue() throws LockedException {
        final var estimator = new PROMedSPolynomialRobustEstimator();

        // set new value
        estimator.setProgressDelta(PROGRESS_DELTA);

        // check correctness
        assertEquals(PROGRESS_DELTA, estimator.getProgressDelta(), 0.0);
    }

    /**
     * Checks the behaviour of set progress delta when invalid value: throws illegal argument exception.
     *
     * @throws LockedException if an error occurs.
     */
    @Test
    void setProgressDelta_whenInvalidValue_throwsIllegalArgumentException() throws LockedException {
        final var estimator = new PROMedSPolynomialRobustEstimator();

        // Force IllegalArgumentException
        assertThrows(IllegalArgumentException.class, () -> estimator.setProgressDelta(-1.0f));
        assertThrows(IllegalArgumentException.class, () -> estimator.setProgressDelta(2.0f));
    }

    /**
     * Checks the behaviour of get confidence when default: returns default value.
     *
     * @throws LockedException if an error occurs.
     */
    @Test
    void getConfidence_whenDefault_returnsDefaultValue() throws LockedException {
        final var estimator = new PROMedSPolynomialRobustEstimator();

        // check default value
        assertEquals(PolynomialRobustEstimator.DEFAULT_CONFIDENCE, estimator.getConfidence(), 0.0);
    }

    /**
     * Checks the behaviour of set confidence when valid value: updates value.
     *
     * @throws LockedException if an error occurs.
     */
    @Test
    void setConfidence_whenValidValue_updatesValue() throws LockedException {
        final var estimator = new PROMedSPolynomialRobustEstimator();

        // set new value
        estimator.setConfidence(CONFIDENCE);

        // check correctness
        assertEquals(CONFIDENCE, estimator.getConfidence(), 0.0);
    }

    /**
     * Checks the behaviour of set confidence when invalid value: throws illegal argument exception.
     *
     * @throws LockedException if an error occurs.
     */
    @Test
    void setConfidence_whenInvalidValue_throwsIllegalArgumentException() throws LockedException {
        final var estimator = new PROMedSPolynomialRobustEstimator();

        // Force IllegalArgumentException
        assertThrows(IllegalArgumentException.class, () -> estimator.setConfidence(-1.0));
        assertThrows(IllegalArgumentException.class, () -> estimator.setConfidence(2.0));
    }

    /**
     * Checks the behaviour of get max iterations when default: returns default value.
     *
     * @throws LockedException if an error occurs.
     */
    @Test
    void getMaxIterations_whenDefault_returnsDefaultValue() throws LockedException {
        final var estimator = new PROMedSPolynomialRobustEstimator();

        // check default value
        assertEquals(PolynomialRobustEstimator.DEFAULT_MAX_ITERATIONS, estimator.getMaxIterations());
    }

    /**
     * Checks the behaviour of set max iterations when valid value: updates value.
     *
     * @throws LockedException if an error occurs.
     */
    @Test
    void setMaxIterations_whenValidValue_updatesValue() throws LockedException {
        final var estimator = new PROMedSPolynomialRobustEstimator();

        // set new value
        estimator.setMaxIterations(MAX_ITERATIONS);

        // check correctness
        assertEquals(MAX_ITERATIONS, estimator.getMaxIterations());
    }

    /**
     * Checks the behaviour of set max iterations when invalid value: throws illegal argument exception.
     *
     * @throws LockedException if an error occurs.
     */
    @Test
    void setMaxIterations_whenInvalidValue_throwsIllegalArgumentException() throws LockedException {
        final var estimator = new PROMedSPolynomialRobustEstimator();

        // Force IllegalArgumentException
        assertThrows(IllegalArgumentException.class, () -> estimator.setMaxIterations(0));
    }

    /**
     * Checks the behaviour of is geometric distance used when default: returns default value.
     *
     * @throws LockedException if an error occurs.
     */
    @Test
    void isGeometricDistanceUsed_whenDefault_returnsDefaultValue() throws LockedException {
        final var estimator = new PROMedSPolynomialRobustEstimator();

        // check default value
        assertEquals(PolynomialRobustEstimator.DEFAULT_USE_GEOMETRIC_DISTANCE, estimator.isGeometricDistanceUsed());
    }

    /**
     * Checks the behaviour of set geometric distance used when valid value: updates value.
     *
     * @throws LockedException if an error occurs.
     */
    @Test
    void setGeometricDistanceUsed_whenValidValue_updatesValue() throws LockedException {
        final var estimator = new PROMedSPolynomialRobustEstimator();

        // set new value
        estimator.setGeometricDistanceUsed(!PolynomialRobustEstimator.DEFAULT_USE_GEOMETRIC_DISTANCE);

        // check correctness
        assertEquals(estimator.isGeometricDistanceUsed(), !PolynomialRobustEstimator.DEFAULT_USE_GEOMETRIC_DISTANCE);
    }

    /**
     * Checks the behaviour of get degree when default: returns default value.
     *
     * @throws LockedException if an error occurs.
     */
    @Test
    void getDegree_whenDefault_returnsDefaultValue() throws LockedException {
        final var estimator = new PROMedSPolynomialRobustEstimator();

        // check default value
        assertEquals(PolynomialEstimator.MIN_DEGREE, estimator.getDegree());
    }

    /**
     * Checks the behaviour of set degree when valid value: updates value.
     *
     * @throws LockedException if an error occurs.
     */
    @Test
    void setDegree_whenValidValue_updatesValue() throws LockedException {
        final var estimator = new PROMedSPolynomialRobustEstimator();

        // set new value
        estimator.setDegree(2);

        // check correctness
        assertEquals(2, estimator.getDegree());
    }

    /**
     * Checks the behaviour of set degree when invalid value: throws illegal argument exception.
     *
     * @throws LockedException if an error occurs.
     */
    @Test
    void setDegree_whenInvalidValue_throwsIllegalArgumentException() throws LockedException {
        final var estimator = new PROMedSPolynomialRobustEstimator();

        // Force IllegalArgumentException
        assertThrows(IllegalArgumentException.class, () -> estimator.setDegree(0));
    }

    /**
     * Checks the behaviour of get quality scores when default: returns default value.
     *
     * @throws LockedException if an error occurs.
     */
    @Test
    void getQualityScores_whenDefault_returnsDefaultValue() throws LockedException {
        final var estimator = new PROMedSPolynomialRobustEstimator();

        // check default value
        assertNull(estimator.getQualityScores());
    }

    /**
     * Checks the behaviour of set quality scores when valid value: updates value.
     *
     * @throws LockedException if an error occurs.
     */
    @Test
    void setQualityScores_whenValidValue_updatesValue() throws LockedException {
        final var estimator = new PROMedSPolynomialRobustEstimator();

        // set new value
        final var scores = new double[2];
        estimator.setQualityScores(scores);

        // check correctness
        assertSame(scores, estimator.getQualityScores());
    }

    /**
     * Checks the behaviour of set quality scores when invalid value: throws illegal argument exception.
     *
     * @throws LockedException if an error occurs.
     */
    @Test
    void setQualityScores_whenInvalidValue_throwsIllegalArgumentException() throws LockedException {
        final var estimator = new PROMedSPolynomialRobustEstimator();

        // Force IllegalArgumentException
        final var wrong = new double[1];
        assertThrows(IllegalArgumentException.class, () -> estimator.setQualityScores(wrong));
    }

    /**
     * Checks the behaviour of estimate when direct evaluations algebraic distance: returns expected polynomial.
     *
     * @throws LockedException if an error occurs.
     * @throws NotReadyException if an error occurs.
     * @throws RobustEstimatorException if an error occurs.
     */
    @Test
    void estimate_whenDirectEvaluationsAlgebraicDistance_returnsExpectedPolynomial()
            throws LockedException, NotReadyException,
            RobustEstimatorException {

        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var errorRandomizer = new GaussianRandomizer(new Random(SEED + 1), 0.0, STD_ERROR);

        for (var t = 0; t < TIMES; t++) {
            final var estimator = new PROMedSPolynomialRobustEstimator();
            estimator.setListener(listener);

            // check default values
            assertEquals(1, estimator.getDegree());
            assertFalse(estimator.isReady());
            assertFalse(estimator.isGeometricDistanceUsed());

            // Force NotReadyException
            assertThrows(NotReadyException.class, estimator::estimate);

            // create random 1st degree polynomial
            final var polyParams = new double[2];
            randomizer.fill(polyParams, MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);

            final var polynomial = new Polynomial(polyParams);

            final var numEvaluations = randomizer.nextInt(MIN_EVALUATIONS, MAX_EVALUATIONS);
            final var evaluations = new ArrayList<PolynomialEvaluation>();
            final var qualityScores = new double[numEvaluations];
            for (var i = 0; i < numEvaluations; i++) {
                final var scoreError = randomizer.nextDouble(MIN_SCORE_ERROR, MAX_SCORE_ERROR);
                qualityScores[i] = 1.0 + scoreError;

                final var x = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
                final var value = polynomial.evaluate(x);

                final double valueWithError;
                if (randomizer.nextInt(0, MAX_PERCENTAGE) < PERCENTAGE_OUTLIER) {
                    // evaluation is outlier
                    final var error = errorRandomizer.nextDouble();
                    valueWithError = value + error;
                    qualityScores[i] = 1.0 / (1.0 + Math.abs(error)) + scoreError;
                } else {
                    valueWithError = value;
                }

                final var eval = new DirectPolynomialEvaluation(x, valueWithError);
                evaluations.add(eval);
            }

            estimator.setEvaluations(evaluations);
            estimator.setQualityScores(qualityScores);

            estimator.setListener(listener);

            clearInvocations(listener);
            verify(listener, never()).onEstimateStart(any());
            verify(listener, never()).onEstimateEnd(any());
            verify(listener, never()).onEstimateNextIteration(any(), anyInt());
            verify(listener, never()).onEstimateProgressChange(any(), anyFloat());
            assertTrue(estimator.isReady());
            assertFalse(estimator.isLocked());

            // estimate
            final var polynomial2 = estimator.estimate();

            // check correctness
            assertArrayEquals(polynomial2.getPolyParams(), polyParams, ABSOLUTE_ERROR);
            verify(listener).onEstimateStart(estimator);
            verify(listener).onEstimateEnd(estimator);
            verify(listener, atLeastOnce()).onEstimateNextIteration(eq(estimator), anyInt());
            verify(listener, atLeast(0)).onEstimateProgressChange(eq(estimator), anyFloat());
        }
    }

    /**
     * Checks the behaviour of estimate when direct and derivative evaluations algebraic distance: returns expected polynomial.
     *
     * @throws LockedException if an error occurs.
     * @throws NotReadyException if an error occurs.
     * @throws RobustEstimatorException if an error occurs.
     */
    @Test
    void estimate_whenDirectAndDerivativeEvaluationsAlgebraicDistance_returnsExpectedPolynomial()
            throws LockedException, NotReadyException,
            RobustEstimatorException {

        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var errorRandomizer = new GaussianRandomizer(new Random(SEED + 1), 0.0, STD_ERROR);

        for (var t = 0; t < TIMES; t++) {
            final var estimator = new PROMedSPolynomialRobustEstimator();
            estimator.setListener(listener);

            // check default values
            assertEquals(1, estimator.getDegree());
            assertFalse(estimator.isReady());
            assertFalse(estimator.isGeometricDistanceUsed());

            // Force NotReadyException
            assertThrows(NotReadyException.class, estimator::estimate);

            // create random 1st degree polynomial
            final var polyParams = new double[2];
            randomizer.fill(polyParams, MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);

            final var polynomial = new Polynomial(polyParams);

            var numEvaluations = randomizer.nextInt(MIN_EVALUATIONS, MAX_EVALUATIONS);
            if (numEvaluations % 2 != 0) {
                numEvaluations++;
            }

            final var evaluations = new ArrayList<PolynomialEvaluation>();
            final var qualityScores = new double[numEvaluations];
            int j = 0;
            for (var i = 0; i < numEvaluations / 2; i++) {
                final var scoreError = randomizer.nextDouble(MIN_SCORE_ERROR, MAX_SCORE_ERROR);
                qualityScores[j] = 1.0 + scoreError;

                final var x = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
                final var value = polynomial.evaluate(x);

                final double valueWithError;
                if (randomizer.nextInt(0, MAX_PERCENTAGE) < PERCENTAGE_OUTLIER) {
                    // evaluation is outlier
                    final var error = errorRandomizer.nextDouble();
                    valueWithError = value + error;
                    qualityScores[j] = 1.0 / (1.0 + Math.abs(error)) + scoreError;
                } else {
                    valueWithError = value;
                }

                final var eval = new DirectPolynomialEvaluation(x, valueWithError);
                evaluations.add(eval);
                j++;
            }
            for (var i = 0; i < numEvaluations / 2; i++) {
                final var scoreError = randomizer.nextDouble(MIN_SCORE_ERROR, MAX_SCORE_ERROR);
                qualityScores[j] = 1.0 + scoreError;

                final var x = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
                final var value = polynomial.evaluateDerivative(x);

                final double valueWithError;
                if (randomizer.nextInt(0, MAX_PERCENTAGE) < PERCENTAGE_OUTLIER) {
                    // evaluation is outlier
                    final var error = errorRandomizer.nextDouble();
                    valueWithError = value + error;
                    qualityScores[j] = 1.0 / (1.0 + Math.abs(error)) + scoreError;
                } else {
                    valueWithError = value;
                }

                final var eval = new DerivativePolynomialEvaluation(x, valueWithError, 1);
                evaluations.add(eval);
                j++;
            }

            estimator.setEvaluations(evaluations);
            estimator.setQualityScores(qualityScores);

            estimator.setListener(listener);

            clearInvocations(listener);
            verify(listener, never()).onEstimateStart(any());
            verify(listener, never()).onEstimateEnd(any());
            verify(listener, never()).onEstimateNextIteration(any(), anyInt());
            verify(listener, never()).onEstimateProgressChange(any(), anyFloat());
            assertTrue(estimator.isReady());
            assertFalse(estimator.isLocked());

            // estimate
            final var polynomial2 = estimator.estimate();

            // check correctness
            assertArrayEquals(polynomial2.getPolyParams(), polyParams, ABSOLUTE_ERROR);
            verify(listener).onEstimateStart(estimator);
            verify(listener).onEstimateEnd(estimator);
            verify(listener, atLeastOnce()).onEstimateNextIteration(eq(estimator), anyInt());
            verify(listener, atLeast(0)).onEstimateProgressChange(eq(estimator), anyFloat());
        }
    }

    /**
     * Checks the behaviour of estimate when integral evaluations algebraic distance: returns expected polynomial.
     *
     * @throws LockedException if an error occurs.
     * @throws NotReadyException if an error occurs.
     * @throws RobustEstimatorException if an error occurs.
     */
    @Test
    void estimate_whenIntegralEvaluationsAlgebraicDistance_returnsExpectedPolynomial()
            throws LockedException, NotReadyException,
            RobustEstimatorException {

        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var errorRandomizer = new GaussianRandomizer(new Random(SEED + 1), 0.0, STD_ERROR);

        for (var t = 0; t < TIMES; t++) {
            final var estimator = new PROMedSPolynomialRobustEstimator();
            estimator.setListener(listener);

            // check default values
            assertEquals(1, estimator.getDegree());
            assertFalse(estimator.isReady());
            assertFalse(estimator.isGeometricDistanceUsed());

            // Force NotReadyException
            assertThrows(NotReadyException.class, estimator::estimate);

            // create random 1st degree polynomial
            final var polyParams = new double[2];
            randomizer.fill(polyParams, MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);

            final var polynomial = new Polynomial(polyParams);

            final var numEvaluations = randomizer.nextInt(MIN_EVALUATIONS, MAX_EVALUATIONS);
            final var evaluations = new ArrayList<PolynomialEvaluation>();
            final var qualityScores = new double[numEvaluations];
            for (var i = 0; i < numEvaluations; i++) {
                final var scoreError = randomizer.nextDouble(MIN_SCORE_ERROR, MAX_SCORE_ERROR);
                qualityScores[i] = 1.0 + scoreError;

                final var x = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
                final var constant = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
                final var integral = polynomial.integrationAndReturnNew(constant);
                final var value = integral.evaluate(x);

                final double valueWithError;
                if (randomizer.nextInt(0, MAX_PERCENTAGE) < PERCENTAGE_OUTLIER) {
                    // evaluation is outlier
                    final var error = errorRandomizer.nextDouble();
                    valueWithError = value + error;
                    qualityScores[i] = 1.0 / (1.0 + Math.abs(error)) + scoreError;
                } else {
                    valueWithError = value;
                }

                final var eval = new IntegralPolynomialEvaluation(x, valueWithError, new double[]{constant},
                        1);
                evaluations.add(eval);
            }

            estimator.setEvaluations(evaluations);
            estimator.setQualityScores(qualityScores);

            estimator.setListener(listener);

            clearInvocations(listener);
            verify(listener, never()).onEstimateStart(any());
            verify(listener, never()).onEstimateEnd(any());
            verify(listener, never()).onEstimateNextIteration(any(), anyInt());
            verify(listener, never()).onEstimateProgressChange(any(), anyFloat());
            assertTrue(estimator.isReady());
            assertFalse(estimator.isLocked());

            // estimate
            final var polynomial2 = estimator.estimate();

            // check correctness
            assertArrayEquals(polynomial2.getPolyParams(), polyParams, ABSOLUTE_ERROR);
            verify(listener).onEstimateStart(estimator);
            verify(listener).onEstimateEnd(estimator);
            verify(listener, atLeastOnce()).onEstimateNextIteration(eq(estimator), anyInt());
            verify(listener, atLeast(0)).onEstimateProgressChange(eq(estimator), anyFloat());
        }
    }

    /**
     * Checks the behaviour of estimate when integral interval evaluations algebraic distance: returns expected polynomial.
     *
     * @throws LockedException if an error occurs.
     * @throws NotReadyException if an error occurs.
     * @throws RobustEstimatorException if an error occurs.
     */
    @Test
    void estimate_whenIntegralIntervalEvaluationsAlgebraicDistance_returnsExpectedPolynomial()
            throws LockedException, NotReadyException,
            RobustEstimatorException {

        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var errorRandomizer = new GaussianRandomizer(new Random(SEED + 1), 0.0, STD_ERROR);

        for (var t = 0; t < TIMES; t++) {
            final var estimator = new PROMedSPolynomialRobustEstimator();
            estimator.setListener(listener);

            // check default values
            assertEquals(1, estimator.getDegree());
            assertFalse(estimator.isReady());
            assertFalse(estimator.isGeometricDistanceUsed());

            // Force NotReadyException
            assertThrows(NotReadyException.class, estimator::estimate);

            // create random 1st degree polynomial
            final var polyParams = new double[2];
            randomizer.fill(polyParams, MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);

            final var polynomial = new Polynomial(polyParams);

            final var numEvaluations = randomizer.nextInt(MIN_EVALUATIONS, MAX_EVALUATIONS);
            final var evaluations = new ArrayList<PolynomialEvaluation>();
            final var qualityScores = new double[numEvaluations];
            for (var i = 0; i < numEvaluations; i++) {
                final var scoreError = randomizer.nextDouble(MIN_SCORE_ERROR, MAX_SCORE_ERROR);
                qualityScores[i] = 1.0 + scoreError;

                final var startX = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
                final var endX = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
                final var value = polynomial.integrateInterval(startX, endX);

                final double valueWithError;
                if (randomizer.nextInt(0, MAX_PERCENTAGE) < PERCENTAGE_OUTLIER) {
                    // evaluation is outlier
                    final var error = errorRandomizer.nextDouble();
                    valueWithError = value + error;
                    qualityScores[i] = 1.0 / (1.0 + Math.abs(error)) + scoreError;
                } else {
                    valueWithError = value;
                }

                final var eval = new IntegralIntervalPolynomialEvaluation(startX, endX, valueWithError, 1);
                evaluations.add(eval);
            }

            estimator.setEvaluations(evaluations);
            estimator.setQualityScores(qualityScores);

            estimator.setListener(listener);

            clearInvocations(listener);
            verify(listener, never()).onEstimateStart(any());
            verify(listener, never()).onEstimateEnd(any());
            verify(listener, never()).onEstimateNextIteration(any(), anyInt());
            verify(listener, never()).onEstimateProgressChange(any(), anyFloat());
            assertTrue(estimator.isReady());
            assertFalse(estimator.isLocked());

            // estimate
            final var polynomial2 = estimator.estimate();

            // check correctness
            assertArrayEquals(polyParams, polynomial2.getPolyParams(), ABSOLUTE_ERROR);
            verify(listener).onEstimateStart(estimator);
            verify(listener).onEstimateEnd(estimator);
            verify(listener, atLeastOnce()).onEstimateNextIteration(eq(estimator), anyInt());
            verify(listener, atLeast(0)).onEstimateProgressChange(eq(estimator), anyFloat());
        }
    }

    /**
     * Checks the behaviour of estimate when direct evaluations geometric distance: returns expected polynomial.
     *
     * @throws LockedException if an error occurs.
     * @throws NotReadyException if an error occurs.
     * @throws RobustEstimatorException if an error occurs.
     */
    @Test
    void estimate_whenDirectEvaluationsGeometricDistance_returnsExpectedPolynomial()
            throws LockedException, NotReadyException,
            RobustEstimatorException {

        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var errorRandomizer = new GaussianRandomizer(new Random(SEED + 1), 0.0, STD_ERROR);

        for (var t = 0; t < TIMES; t++) {
            final var estimator = new PROMedSPolynomialRobustEstimator();
            estimator.setListener(listener);
            estimator.setGeometricDistanceUsed(true);

            // check default values
            assertEquals(1, estimator.getDegree());
            assertFalse(estimator.isReady());
            assertTrue(estimator.isGeometricDistanceUsed());

            // Force NotReadyException
            assertThrows(NotReadyException.class, estimator::estimate);

            // create random 1st degree polynomial
            final var polyParams = new double[2];
            randomizer.fill(polyParams, MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);

            final var polynomial = new Polynomial(polyParams);

            final var numEvaluations = randomizer.nextInt(MIN_EVALUATIONS, MAX_EVALUATIONS);
            final var evaluations = new ArrayList<PolynomialEvaluation>();
            final var qualityScores = new double[numEvaluations];
            for (var i = 0; i < numEvaluations; i++) {
                final var scoreError = randomizer.nextDouble(MIN_SCORE_ERROR, MAX_SCORE_ERROR);
                qualityScores[i] = 1.0 + scoreError;

                final var x = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
                final var value = polynomial.evaluate(x);

                final double valueWithError;
                if (randomizer.nextInt(0, MAX_PERCENTAGE) < PERCENTAGE_OUTLIER) {
                    // evaluation is outlier
                    final var error = errorRandomizer.nextDouble();
                    valueWithError = value + error;
                    qualityScores[i] = 1.0 / (1.0 + Math.abs(error)) + scoreError;
                } else {
                    valueWithError = value;
                }

                final var eval = new DirectPolynomialEvaluation(x, valueWithError);
                evaluations.add(eval);
            }

            estimator.setEvaluations(evaluations);
            estimator.setQualityScores(qualityScores);

            estimator.setListener(listener);

            clearInvocations(listener);
            verify(listener, never()).onEstimateStart(any());
            verify(listener, never()).onEstimateEnd(any());
            verify(listener, never()).onEstimateNextIteration(any(), anyInt());
            verify(listener, never()).onEstimateProgressChange(any(), anyFloat());
            assertTrue(estimator.isReady());
            assertFalse(estimator.isLocked());

            // estimate
            final var polynomial2 = estimator.estimate();

            // check correctness
            assertArrayEquals(polynomial2.getPolyParams(), polyParams, ABSOLUTE_ERROR);
            verify(listener).onEstimateStart(estimator);
            verify(listener).onEstimateEnd(estimator);
            verify(listener, atLeastOnce()).onEstimateNextIteration(eq(estimator), anyInt());
            verify(listener, atLeast(0)).onEstimateProgressChange(eq(estimator), anyFloat());
        }
    }

    /**
     * Checks the behaviour of estimate when direct and derivative evaluations geometric distance: returns expected polynomial.
     *
     * @throws LockedException if an error occurs.
     * @throws NotReadyException if an error occurs.
     * @throws RobustEstimatorException if an error occurs.
     */
    @Test
    void estimate_whenDirectAndDerivativeEvaluationsGeometricDistance_returnsExpectedPolynomial()
            throws LockedException, NotReadyException,
            RobustEstimatorException {

        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var errorRandomizer = new GaussianRandomizer(new Random(SEED + 1), 0.0, STD_ERROR);

        for (var t = 0; t < TIMES; t++) {
            final var estimator = new PROMedSPolynomialRobustEstimator();
            estimator.setListener(listener);
            estimator.setGeometricDistanceUsed(true);

            // check default values
            assertEquals(1, estimator.getDegree());
            assertFalse(estimator.isReady());
            assertTrue(estimator.isGeometricDistanceUsed());

            // Force NotReadyException
            assertThrows(NotReadyException.class, estimator::estimate);

            // create random 1st degree polynomial
            final var polyParams = new double[2];
            randomizer.fill(polyParams, MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);

            final var polynomial = new Polynomial(polyParams);

            var numEvaluations = randomizer.nextInt(MIN_EVALUATIONS, MAX_EVALUATIONS);
            if (numEvaluations % 2 != 0) {
                numEvaluations++;
            }

            final var evaluations = new ArrayList<PolynomialEvaluation>();
            final var qualityScores = new double[numEvaluations];
            var j = 0;
            for (var i = 0; i < numEvaluations / 2; i++) {
                final var scoreError = randomizer.nextDouble(MIN_SCORE_ERROR, MAX_SCORE_ERROR);
                qualityScores[j] = 1.0 + scoreError;

                final var x = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
                final var value = polynomial.evaluate(x);

                final double valueWithError;
                if (randomizer.nextInt(0, MAX_PERCENTAGE) < PERCENTAGE_OUTLIER) {
                    // evaluation is outlier
                    final var error = errorRandomizer.nextDouble();
                    valueWithError = value + error;
                    qualityScores[i] = 1.0 / (1.0 + Math.abs(error)) + scoreError;
                } else {
                    valueWithError = value;
                }

                final var eval = new DirectPolynomialEvaluation(x, valueWithError);
                evaluations.add(eval);
                j++;
            }
            for (var i = 0; i < numEvaluations / 2; i++) {
                final var scoreError = randomizer.nextDouble(MIN_SCORE_ERROR, MAX_SCORE_ERROR);
                qualityScores[j] = 1.0 + scoreError;

                final var x = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
                final var value = polynomial.evaluateDerivative(x);

                final double valueWithError;
                if (randomizer.nextInt(0, MAX_PERCENTAGE) < PERCENTAGE_OUTLIER) {
                    // evaluation is outlier
                    final var error = errorRandomizer.nextDouble();
                    valueWithError = value + error;
                    qualityScores[j] = 1.0 / (1.0 + Math.abs(error)) + scoreError;
                } else {
                    valueWithError = value;
                }

                final var eval = new DerivativePolynomialEvaluation(x, valueWithError, 1);
                evaluations.add(eval);
                j++;
            }

            estimator.setEvaluations(evaluations);
            estimator.setQualityScores(qualityScores);

            estimator.setListener(listener);

            clearInvocations(listener);
            verify(listener, never()).onEstimateStart(any());
            verify(listener, never()).onEstimateEnd(any());
            verify(listener, never()).onEstimateNextIteration(any(), anyInt());
            verify(listener, never()).onEstimateProgressChange(any(), anyFloat());
            assertTrue(estimator.isReady());
            assertFalse(estimator.isLocked());

            // estimate
            final var polynomial2 = estimator.estimate();

            // check correctness
            assertArrayEquals(polynomial2.getPolyParams(), polyParams, ABSOLUTE_ERROR);
            verify(listener).onEstimateStart(estimator);
            verify(listener).onEstimateEnd(estimator);
            verify(listener, atLeastOnce()).onEstimateNextIteration(eq(estimator), anyInt());
            verify(listener, atLeast(0)).onEstimateProgressChange(eq(estimator), anyFloat());
        }
    }

    /**
     * Checks the behaviour of estimate when the same seed is used: returns the same result.
     *
     * @throws LockedException if an error occurs.
     * @throws NotReadyException if an error occurs.
     * @throws RobustEstimatorException if an error occurs.
     */
    @Test
    void estimate_whenSameSeed_returnsSameResult() throws LockedException, NotReadyException,
            RobustEstimatorException {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var errorRandomizer = new GaussianRandomizer(new Random(SEED + 1), 0.0, STD_ERROR);

        final var polyParams = new double[2];
        randomizer.fill(polyParams, MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
        final var polynomial = new Polynomial(polyParams);

        final var numEvaluations = randomizer.nextInt(MIN_EVALUATIONS, MAX_EVALUATIONS);
        final var evaluations = new ArrayList<PolynomialEvaluation>();
        for (var i = 0; i < numEvaluations; i++) {
            final var x = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
            final var value = polynomial.evaluate(x);

            final double valueWithError;
            if (randomizer.nextInt(0, MAX_PERCENTAGE) < PERCENTAGE_OUTLIER) {
                valueWithError = value + errorRandomizer.nextDouble();
            } else {
                valueWithError = value;
            }
            evaluations.add(new DirectPolynomialEvaluation(x, valueWithError));
        }
        final var qualityScores = new double[numEvaluations];
        randomizer.fill(qualityScores, 1.0, 2.0);
        final var estimator1 = new PROMedSPolynomialRobustEstimator();
        final var estimator2 = new PROMedSPolynomialRobustEstimator();
        estimator1.setListener(listener);
        estimator2.setListener(listener);
        estimator1.setEvaluations(evaluations);
        estimator2.setEvaluations(evaluations);
        estimator1.setQualityScores(qualityScores);
        estimator2.setQualityScores(qualityScores);
        estimator1.setSeed(SEED);
        estimator2.setSeed(SEED);

        final var result1 = estimator1.estimate();
        final var result2 = estimator2.estimate();

        assertArrayEquals(result1.getPolyParams(), result2.getPolyParams(), 0.0);
    }
}
