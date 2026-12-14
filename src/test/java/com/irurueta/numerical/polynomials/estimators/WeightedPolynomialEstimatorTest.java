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
import static org.mockito.Mockito.doAnswer;
import static org.mockito.Mockito.never;
import static org.mockito.Mockito.verify;

/**
 * Tests for {@link WeightedPolynomialEstimator}.
 */
@ExtendWith(MockitoExtension.class)
class WeightedPolynomialEstimatorTest {

    /**
     * Seed of the random generators used by these tests, so that they are reproducible.
     */
    private static final long SEED = 6_808_265_074L;

    /**
     * Constant min random value.
     */
    private static final double MIN_RANDOM_VALUE = -10.0;
    /**
     * Constant max random value.
     */
    private static final double MAX_RANDOM_VALUE = 10.0;

    /**
     * Constant min degree.
     */
    private static final int MIN_DEGREE = 1;
    /**
     * Constant max degree.
     */
    private static final int MAX_DEGREE = 5;

    /**
     * Constant absolute error.
     */
    private static final double ABSOLUTE_ERROR = 1e-8;

    /**
     * Expected minimum number of evaluations required to estimate a polynomial of degree 2.
     */
    private static final int EXPECTED_MIN_EVALUATIONS = 3;

    /**
     * Maximum number of evaluations used to test the setter.
     */
    private static final int LARGE_MAX_EVALUATIONS = 100;

    /**
     * Expected default maximum number of evaluations.
     */
    private static final int DEFAULT_MAX_EVALUATIONS = 50;

    /**
     * Minimum random weight assigned to evaluations.
     */
    private static final double MIN_WEIGHT = 0.5;

    /**
     * Number of parameters of a polynomial of degree 2.
     */
    private static final int QUADRATIC_PARAMS_LENGTH = 3;

    /**
     * Field listener.
     */
    @Mock
    private PolynomialEstimatorListener listener;

    /**
     * Checks the behaviour of constructor when empty: sets default values.
     */
    @Test
    void constructor_whenEmpty_setsDefaultValues() {
        // empty constructor
        final var estimator = new WeightedPolynomialEstimator();

        // check correctness
        assertNull(estimator.getWeights());
        assertFalse(estimator.areWeightsAvailable());
        assertEquals(WeightedPolynomialEstimator.DEFAULT_MAX_EVALUATIONS, estimator.getMaxEvaluations());
        assertEquals(WeightedPolynomialEstimator.DEFAULT_SORT_WEIGHTS, estimator.isSortWeightsEnabled());
        assertEquals(1, estimator.getDegree());
        assertNull(estimator.getEvaluations());
        assertFalse(estimator.isReady());
        assertEquals(2, estimator.getMinNumberOfEvaluations());
        assertFalse(estimator.isLocked());
        assertNull(estimator.getListener());
        assertEquals(PolynomialEstimatorType.WEIGHTED_POLYNOMIAL_ESTIMATOR, estimator.getType());
    }

    /**
     * Checks the behaviour of constructor when degree: sets degree.
     */
    @Test
    void constructor_whenDegree_setsDegree() {
        // test constructor with degree
        final var estimator = new WeightedPolynomialEstimator(2);

        // check correctness
        assertNull(estimator.getWeights());
        assertFalse(estimator.areWeightsAvailable());
        assertEquals(WeightedPolynomialEstimator.DEFAULT_MAX_EVALUATIONS, estimator.getMaxEvaluations());
        assertEquals(WeightedPolynomialEstimator.DEFAULT_SORT_WEIGHTS, estimator.isSortWeightsEnabled());
        assertEquals(2, estimator.getDegree());
        assertNull(estimator.getEvaluations());
        assertFalse(estimator.isReady());
        assertEquals(EXPECTED_MIN_EVALUATIONS, estimator.getMinNumberOfEvaluations());
        assertFalse(estimator.isLocked());
        assertNull(estimator.getListener());
        assertEquals(PolynomialEstimatorType.WEIGHTED_POLYNOMIAL_ESTIMATOR, estimator.getType());
    }

    /**
     * Checks the behaviour of constructor when invalid degree: throws illegal argument exception.
     */
    @Test
    void constructor_whenInvalidDegree_throwsIllegalArgumentException() {
        // Force IllegalArgumentException
        assertThrows(IllegalArgumentException.class, () -> new WeightedPolynomialEstimator(0));
    }

    /**
     * Checks the behaviour of constructor when evaluations and weights: sets values.
     */
    @Test
    void constructor_whenEvaluationsAndWeights_setsValues() {
        // test constructor with evaluations and weights
        final var evaluations = new ArrayList<PolynomialEvaluation>();
        evaluations.add(new DirectPolynomialEvaluation());
        final var weights = new double[1];
        final var estimator = new WeightedPolynomialEstimator(evaluations, weights);

        // check correctness
        assertSame(weights, estimator.getWeights());
        assertTrue(estimator.areWeightsAvailable());
        assertEquals(WeightedPolynomialEstimator.DEFAULT_MAX_EVALUATIONS, estimator.getMaxEvaluations());
        assertEquals(WeightedPolynomialEstimator.DEFAULT_SORT_WEIGHTS, estimator.isSortWeightsEnabled());
        assertEquals(1, estimator.getDegree());
        assertSame(evaluations, estimator.getEvaluations());
        assertFalse(estimator.isReady());
        assertEquals(2, estimator.getMinNumberOfEvaluations());
        assertFalse(estimator.isLocked());
        assertNull(estimator.getListener());
        assertEquals(PolynomialEstimatorType.WEIGHTED_POLYNOMIAL_ESTIMATOR, estimator.getType());
    }

    /**
     * Checks the behaviour of constructor when invalid evaluations or weights: throws illegal argument exception.
     */
    @Test
    void constructor_whenInvalidEvaluationsOrWeights_throwsIllegalArgumentException() {
        final var evaluations = new ArrayList<PolynomialEvaluation>();
        evaluations.add(new DirectPolynomialEvaluation());
        final var weights = new double[1];

        // Force IllegalArgumentException
        final var wrongEvaluations = new ArrayList<PolynomialEvaluation>();
        assertThrows(IllegalArgumentException.class, () -> new WeightedPolynomialEstimator(null, weights));
        assertThrows(IllegalArgumentException.class, () -> new WeightedPolynomialEstimator(evaluations, null));
        assertThrows(IllegalArgumentException.class, () -> new WeightedPolynomialEstimator(wrongEvaluations, weights));
        assertThrows(IllegalArgumentException.class, () -> new WeightedPolynomialEstimator(evaluations, new double[2]));
    }

    /**
     * Checks the behaviour of constructor when listener: sets listener.
     */
    @Test
    void constructor_whenListener_setsListener() {
        // test constructor with listener
        final var estimator = new WeightedPolynomialEstimator(listener);

        // check correctness
        assertNull(estimator.getWeights());
        assertFalse(estimator.areWeightsAvailable());
        assertEquals(WeightedPolynomialEstimator.DEFAULT_MAX_EVALUATIONS, estimator.getMaxEvaluations());
        assertEquals(WeightedPolynomialEstimator.DEFAULT_SORT_WEIGHTS, estimator.isSortWeightsEnabled());
        assertEquals(1, estimator.getDegree());
        assertNull(estimator.getEvaluations());
        assertFalse(estimator.isReady());
        assertEquals(2, estimator.getMinNumberOfEvaluations());
        assertFalse(estimator.isLocked());
        assertSame(listener, estimator.getListener());
        assertEquals(PolynomialEstimatorType.WEIGHTED_POLYNOMIAL_ESTIMATOR, estimator.getType());
    }

    /**
     * Checks the behaviour of constructor when degree evaluations and weights: sets values.
     */
    @Test
    void constructor_whenDegreeEvaluationsAndWeights_setsValues() {
        final var evaluations = new ArrayList<PolynomialEvaluation>();
        evaluations.add(new DirectPolynomialEvaluation());
        final var weights = new double[1];

        // test constructor with degree, evaluations and weights
        final var estimator = new WeightedPolynomialEstimator(2, evaluations, weights);

        // check correctness
        assertSame(weights, estimator.getWeights());
        assertTrue(estimator.areWeightsAvailable());
        assertEquals(WeightedPolynomialEstimator.DEFAULT_MAX_EVALUATIONS, estimator.getMaxEvaluations());
        assertEquals(WeightedPolynomialEstimator.DEFAULT_SORT_WEIGHTS, estimator.isSortWeightsEnabled());
        assertEquals(2, estimator.getDegree());
        assertSame(estimator.getEvaluations(), evaluations);
        assertFalse(estimator.isReady());
        assertEquals(EXPECTED_MIN_EVALUATIONS, estimator.getMinNumberOfEvaluations());
        assertFalse(estimator.isLocked());
        assertNull(estimator.getListener());
        assertEquals(PolynomialEstimatorType.WEIGHTED_POLYNOMIAL_ESTIMATOR, estimator.getType());
    }

    /**
     * Checks the behaviour of constructor when invalid degree evaluations or weights: throws illegal argument exception.
     */
    @Test
    void constructor_whenInvalidDegreeEvaluationsOrWeights_throwsIllegalArgumentException() {
        final var evaluations = new ArrayList<PolynomialEvaluation>();
        evaluations.add(new DirectPolynomialEvaluation());
        final var weights = new double[1];
        final var wrongEvaluations = new ArrayList<PolynomialEvaluation>();

        // Force IllegalArgumentException
        assertThrows(IllegalArgumentException.class, () -> new WeightedPolynomialEstimator(2, null,
                weights));
        assertThrows(IllegalArgumentException.class, () -> new WeightedPolynomialEstimator(2, evaluations,
                null));
        assertThrows(IllegalArgumentException.class, () -> new WeightedPolynomialEstimator(2, wrongEvaluations,
                weights));
        assertThrows(IllegalArgumentException.class, () -> new WeightedPolynomialEstimator(2, evaluations,
                new double[2]));
    }

    /**
     * Checks the behaviour of constructor when degree and listener: sets values.
     */
    @Test
    void constructor_whenDegreeAndListener_setsValues() {
        // test degree and listener
        final var estimator = new WeightedPolynomialEstimator(2, listener);

        // check correctness
        assertNull(estimator.getWeights());
        assertFalse(estimator.areWeightsAvailable());
        assertEquals(WeightedPolynomialEstimator.DEFAULT_MAX_EVALUATIONS, estimator.getMaxEvaluations());
        assertEquals(WeightedPolynomialEstimator.DEFAULT_SORT_WEIGHTS, estimator.isSortWeightsEnabled());
        assertEquals(2, estimator.getDegree());
        assertNull(estimator.getEvaluations());
        assertFalse(estimator.isReady());
        assertEquals(EXPECTED_MIN_EVALUATIONS, estimator.getMinNumberOfEvaluations());
        assertFalse(estimator.isLocked());
        assertSame(listener, estimator.getListener());
        assertEquals(PolynomialEstimatorType.WEIGHTED_POLYNOMIAL_ESTIMATOR, estimator.getType());
    }

    /**
     * Checks the behaviour of constructor when invalid degree and listener: throws illegal argument exception.
     */
    @Test
    void constructor_whenInvalidDegreeAndListener_throwsIllegalArgumentException() {
        // Force IllegalArgumentException
        assertThrows(IllegalArgumentException.class, () -> new WeightedPolynomialEstimator(0, listener));
    }

    /**
     * Checks the behaviour of constructor when evaluations weights and listener: sets values.
     */
    @Test
    void constructor_whenEvaluationsWeightsAndListener_setsValues() {
        final var evaluations = new ArrayList<PolynomialEvaluation>();
        evaluations.add(new DirectPolynomialEvaluation());
        final var weights = new double[1];

        // test evaluations, weights and listener
        final var estimator = new WeightedPolynomialEstimator(evaluations, weights, listener);

        // check correctness
        assertSame(weights, estimator.getWeights());
        assertTrue(estimator.areWeightsAvailable());
        assertEquals(WeightedPolynomialEstimator.DEFAULT_MAX_EVALUATIONS, estimator.getMaxEvaluations());
        assertEquals(WeightedPolynomialEstimator.DEFAULT_SORT_WEIGHTS, estimator.isSortWeightsEnabled());
        assertEquals(1, estimator.getDegree());
        assertSame(evaluations, estimator.getEvaluations());
        assertFalse(estimator.isReady());
        assertEquals(2, estimator.getMinNumberOfEvaluations());
        assertFalse(estimator.isLocked());
        assertSame(listener, estimator.getListener());
        assertEquals(PolynomialEstimatorType.WEIGHTED_POLYNOMIAL_ESTIMATOR, estimator.getType());
    }

    /**
     * Checks the behaviour of constructor when invalid evaluations or weights and listener: throws illegal argument exception.
     */
    @Test
    void constructor_whenInvalidEvaluationsOrWeightsAndListener_throwsIllegalArgumentException() {
        final var evaluations = new ArrayList<PolynomialEvaluation>();
        evaluations.add(new DirectPolynomialEvaluation());
        final var weights = new double[1];
        final var wrongEvaluations = new ArrayList<PolynomialEvaluation>();

        // Force IllegalArgumentException
        assertThrows(IllegalArgumentException.class, () -> new WeightedPolynomialEstimator(null, weights,
                listener));
        assertThrows(IllegalArgumentException.class, () -> new WeightedPolynomialEstimator(evaluations, null,
                listener));
        assertThrows(IllegalArgumentException.class, () -> new WeightedPolynomialEstimator(wrongEvaluations, weights,
                listener));
        assertThrows(IllegalArgumentException.class, () -> new WeightedPolynomialEstimator(evaluations, new double[2],
                listener));
    }

    /**
     * Checks the behaviour of constructor when degree evaluations weights and listener: sets values.
     */
    @Test
    void constructor_whenDegreeEvaluationsWeightsAndListener_setsValues() {
        final var evaluations = new ArrayList<PolynomialEvaluation>();
        evaluations.add(new DirectPolynomialEvaluation());
        final var weights = new double[1];

        // test constructor with degree, evaluations, weights and listener
        final var estimator = new WeightedPolynomialEstimator(2, evaluations, weights, listener);

        // check correctness
        assertSame(weights, estimator.getWeights());
        assertTrue(estimator.areWeightsAvailable());
        assertEquals(WeightedPolynomialEstimator.DEFAULT_MAX_EVALUATIONS, estimator.getMaxEvaluations());
        assertEquals(WeightedPolynomialEstimator.DEFAULT_SORT_WEIGHTS, estimator.isSortWeightsEnabled());
        assertEquals(2, estimator.getDegree());
        assertSame(evaluations, estimator.getEvaluations());
        assertFalse(estimator.isReady());
        assertEquals(EXPECTED_MIN_EVALUATIONS, estimator.getMinNumberOfEvaluations());
        assertFalse(estimator.isLocked());
        assertSame(listener, estimator.getListener());
        assertEquals(PolynomialEstimatorType.WEIGHTED_POLYNOMIAL_ESTIMATOR, estimator.getType());
    }

    /**
     * Checks the behaviour of constructor when invalid degree evaluations or weights and listener: throws illegal argument exception.
     */
    @Test
    void constructor_whenInvalidDegreeEvaluationsOrWeightsAndListener_throwsIllegalArgumentException() {
        final var evaluations = new ArrayList<PolynomialEvaluation>();
        evaluations.add(new DirectPolynomialEvaluation());
        final var weights = new double[1];
        final var wrongEvaluations = new ArrayList<PolynomialEvaluation>();

        // Force IllegalArgumentException
        assertThrows(IllegalArgumentException.class, () -> new WeightedPolynomialEstimator(2, null,
                weights));
        assertThrows(IllegalArgumentException.class, () -> new WeightedPolynomialEstimator(2, evaluations,
                null));
        assertThrows(IllegalArgumentException.class, () -> new WeightedPolynomialEstimator(2, wrongEvaluations,
                weights));
        assertThrows(IllegalArgumentException.class, () -> new WeightedPolynomialEstimator(2, evaluations,
                new double[2]));
    }

    /**
     * Checks the behaviour of get max evaluations when default: returns default value.
     *
     * @throws LockedException if an error occurs.
     */
    @Test
    void getMaxEvaluations_whenDefault_returnsDefaultValue() throws LockedException {
        final var estimator = new WeightedPolynomialEstimator();

        // check default value
        assertEquals(WeightedPolynomialEstimator.DEFAULT_MAX_EVALUATIONS, estimator.getMaxEvaluations());
    }

    /**
     * Checks the behaviour of set max evaluations when valid value: updates value.
     *
     * @throws LockedException if an error occurs.
     */
    @Test
    void setMaxEvaluations_whenValidValue_updatesValue() throws LockedException {
        final var estimator = new WeightedPolynomialEstimator();

        // set new value
        estimator.setMaxEvaluations(LARGE_MAX_EVALUATIONS);

        // check correctness
        assertEquals(LARGE_MAX_EVALUATIONS, estimator.getMaxEvaluations());
    }

    /**
     * Checks the behaviour of set max evaluations when invalid value: throws illegal argument exception.
     *
     * @throws LockedException if an error occurs.
     */
    @Test
    void setMaxEvaluations_whenInvalidValue_throwsIllegalArgumentException() throws LockedException {
        final var estimator = new WeightedPolynomialEstimator();

        // Force IllegalArgumentException
        assertThrows(IllegalArgumentException.class, () -> estimator.setMaxEvaluations(1));
    }

    /**
     * Checks the behaviour of is sort weights enabled when default: returns default value.
     *
     * @throws LockedException if an error occurs.
     */
    @Test
    void isSortWeightsEnabled_whenDefault_returnsDefaultValue() throws LockedException {
        final var estimator = new WeightedPolynomialEstimator();

        // check default value
        assertEquals(WeightedPolynomialEstimator.DEFAULT_SORT_WEIGHTS, estimator.isSortWeightsEnabled());
    }

    /**
     * Checks the behaviour of set sort weights enabled when new value: updates value.
     *
     * @throws LockedException if an error occurs.
     */
    @Test
    void setSortWeightsEnabled_whenNewValue_updatesValue() throws LockedException {
        final var estimator = new WeightedPolynomialEstimator();

        // set new value
        estimator.setSortWeightsEnabled(!WeightedPolynomialEstimator.DEFAULT_SORT_WEIGHTS);

        // check correctness
        assertEquals(estimator.isSortWeightsEnabled(), !WeightedPolynomialEstimator.DEFAULT_SORT_WEIGHTS);
    }

    /**
     * Checks the behaviour of get weights when default: returns null.
     *
     * @throws LockedException if an error occurs.
     */
    @Test
    void getWeights_whenDefault_returnsNull() throws LockedException {
        final var estimator = new WeightedPolynomialEstimator();

        assertNull(estimator.getWeights());
        assertNull(estimator.getEvaluations());
    }

    /**
     * Checks the behaviour of set evaluations and weights when valid values: updates values.
     *
     * @throws LockedException if an error occurs.
     */
    @Test
    void setEvaluationsAndWeights_whenValidValues_updatesValues() throws LockedException {
        final var estimator = new WeightedPolynomialEstimator();

        // set new values
        final var evaluations = new ArrayList<PolynomialEvaluation>();
        evaluations.add(new DirectPolynomialEvaluation());
        final var weights = new double[1];
        estimator.setEvaluationsAndWeights(evaluations, weights);

        // check correctness
        assertSame(evaluations, estimator.getEvaluations());
        assertSame(weights, estimator.getWeights());
    }

    /**
     * Checks the behaviour of set evaluations and weights when invalid values: throws illegal argument exception.
     *
     * @throws LockedException if an error occurs.
     */
    @Test
    void setEvaluationsAndWeights_whenInvalidValues_throwsIllegalArgumentException() throws LockedException {
        final var estimator = new WeightedPolynomialEstimator();
        final var evaluations = new ArrayList<PolynomialEvaluation>();
        evaluations.add(new DirectPolynomialEvaluation());
        final var weights = new double[1];

        // Force IllegalArgumentException
        assertThrows(IllegalArgumentException.class, () -> estimator.setEvaluations(evaluations));
        assertThrows(IllegalArgumentException.class, () -> estimator.setDegreeAndEvaluations(2, evaluations));

        final var wrongEvaluations = new ArrayList<PolynomialEvaluation>();
        assertThrows(IllegalArgumentException.class, () -> estimator.setEvaluationsAndWeights(null,
                weights));
        assertThrows(IllegalArgumentException.class, () -> estimator.setEvaluationsAndWeights(evaluations,
                null));
        assertThrows(IllegalArgumentException.class, () -> estimator.setEvaluationsAndWeights(wrongEvaluations,
                weights));
        assertThrows(IllegalArgumentException.class, () -> estimator.setEvaluationsAndWeights(evaluations,
                new double[2]));
    }

    /**
     * Checks the behaviour of get degree when default: returns default value.
     *
     * @throws LockedException if an error occurs.
     */
    @Test
    void getDegree_whenDefault_returnsDefaultValue() throws LockedException {
        final var estimator = new WeightedPolynomialEstimator();

        // check default value
        assertEquals(1, estimator.getDegree());
    }

    /**
     * Checks the behaviour of set degree when valid value: updates value.
     *
     * @throws LockedException if an error occurs.
     */
    @Test
    void setDegree_whenValidValue_updatesValue() throws LockedException {
        final var estimator = new WeightedPolynomialEstimator();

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
        final var estimator = new WeightedPolynomialEstimator();

        // Force IllegalArgumentException
        assertThrows(IllegalArgumentException.class, () -> estimator.setDegree(0));
    }

    /**
     * Checks the behaviour of get degree when default evaluations and weights: returns default values.
     *
     * @throws LockedException if an error occurs.
     */
    @Test
    void getDegree_whenDefaultEvaluationsAndWeights_returnsDefaultValues() throws LockedException {
        final var estimator = new WeightedPolynomialEstimator();

        assertEquals(WeightedPolynomialEstimator.MIN_DEGREE, estimator.getDegree());
        assertNull(estimator.getWeights());
        assertNull(estimator.getEvaluations());
    }

    /**
     * Checks the behaviour of set degree evaluations and weights when valid values: updates values.
     *
     * @throws LockedException if an error occurs.
     */
    @Test
    void setDegreeEvaluationsAndWeights_whenValidValues_updatesValues() throws LockedException {
        final var estimator = new WeightedPolynomialEstimator();

        // set new values
        final var evaluations = new ArrayList<PolynomialEvaluation>();
        evaluations.add(new DirectPolynomialEvaluation());
        final var weights = new double[1];
        estimator.setDegreeEvaluationsAndWeights(2, evaluations, weights);

        // check correctness
        assertEquals(2, estimator.getDegree());
        assertSame(evaluations, estimator.getEvaluations());
        assertSame(weights, estimator.getWeights());
    }

    /**
     * Checks the behaviour of set degree evaluations and weights when invalid values: throws illegal argument exception.
     *
     * @throws LockedException if an error occurs.
     */
    @Test
    void setDegreeEvaluationsAndWeights_whenInvalidValues_throwsIllegalArgumentException() throws LockedException {
        final var estimator = new WeightedPolynomialEstimator();
        final var evaluations = new ArrayList<PolynomialEvaluation>();
        evaluations.add(new DirectPolynomialEvaluation());
        final var weights = new double[1];

        // Force IllegalArgumentException
        assertThrows(IllegalArgumentException.class, () -> estimator.setEvaluations(evaluations));
        assertThrows(IllegalArgumentException.class, () -> estimator.setDegreeAndEvaluations(2, evaluations));
        assertThrows(IllegalArgumentException.class, () -> estimator.setDegreeEvaluationsAndWeights(0,
                evaluations, weights));

        final var wrongEvaluations = new ArrayList<PolynomialEvaluation>();
        assertThrows(IllegalArgumentException.class, () -> estimator.setDegreeEvaluationsAndWeights(2,
                null, weights));
        assertThrows(IllegalArgumentException.class, () -> estimator.setDegreeEvaluationsAndWeights(2,
                evaluations, null));
        assertThrows(IllegalArgumentException.class, () -> estimator.setDegreeEvaluationsAndWeights(2,
                wrongEvaluations, weights));
        assertThrows(IllegalArgumentException.class, () -> estimator.setDegreeEvaluationsAndWeights(2,
                evaluations, new double[2]));
    }

    /**
     * Checks the behaviour of is ready when enough evaluations and weights: returns true.
     *
     * @throws LockedException if an error occurs.
     */
    @Test
    void isReady_whenEnoughEvaluationsAndWeights_returnsTrue() throws LockedException {
        final var estimator = new WeightedPolynomialEstimator();

        // check default value
        assertEquals(1, estimator.getDegree());
        assertFalse(estimator.isReady());

        // create random 1st degree polynomial
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var polyParams = new double[2];
        randomizer.fill(polyParams, MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);

        final var polynomial = new Polynomial(polyParams);

        assertEquals(1, polynomial.getDegree());

        assertEquals(2, estimator.getMinNumberOfEvaluations());
        final var evaluations = new ArrayList<PolynomialEvaluation>();
        final var weights = new double[2];
        for (var i = 0; i < estimator.getMinNumberOfEvaluations(); i++) {
            final var x = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
            final var value = polynomial.evaluate(x);

            final var eval = new DirectPolynomialEvaluation(x, value);
            evaluations.add(eval);
            weights[i] = 1.0;
        }

        estimator.setEvaluationsAndWeights(evaluations, weights);

        assertTrue(estimator.isReady());
    }

    /**
     * Checks the behaviour of get min number of evaluations when degree set: returns degree plus one.
     */
    @Test
    void getMinNumberOfEvaluations_whenDegreeSet_returnsDegreePlusOne() {
        final var randomizer = new UniformRandomizer(new Random(SEED));

        final var degree = randomizer.nextInt(MIN_DEGREE, MAX_DEGREE);
        assertEquals(PolynomialEstimator.getMinNumberOfEvaluations(degree), degree + 1);

        // Force IllegalArgumentException
        assertThrows(IllegalArgumentException.class, () -> PolynomialEstimator.getMinNumberOfEvaluations(0));

        final var estimator = new WeightedPolynomialEstimator(degree);
        assertEquals(degree + 1, estimator.getMinNumberOfEvaluations());
    }

    /**
     * Checks the behaviour of get listener when default: returns null.
     *
     * @throws LockedException if an error occurs.
     */
    @Test
    void getListener_whenDefault_returnsNull() throws LockedException {
        final var estimator = new WeightedPolynomialEstimator();

        // check default value
        assertNull(estimator.getListener());
    }

    /**
     * Checks the behaviour of set listener when valid value: updates value.
     *
     * @throws LockedException if an error occurs.
     */
    @Test
    void setListener_whenValidValue_updatesValue() throws LockedException {
        final var estimator = new WeightedPolynomialEstimator();

        // set new value
        estimator.setListener(listener);

        // check correctness
        assertSame(listener, estimator.getListener());
    }

    /**
     * Checks the behaviour of estimate when direct evaluations: returns expected polynomial.
     *
     * @throws LockedException if an error occurs.
     * @throws NotReadyException if an error occurs.
     * @throws PolynomialEstimationException if an error occurs.
     */
    @Test
    void estimate_whenDirectEvaluations_returnsExpectedPolynomial()
            throws LockedException, NotReadyException, PolynomialEstimationException {
        final var estimator = new WeightedPolynomialEstimator();

        // check default values
        assertEquals(1, estimator.getDegree());
        assertFalse(estimator.isReady());
        assertEquals(DEFAULT_MAX_EVALUATIONS, estimator.getMaxEvaluations());

        // Force NotReadyException
        assertThrows(NotReadyException.class, estimator::estimate);

        // create random 1st degree polynomial
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var polyParams = new double[2];
        randomizer.fill(polyParams, MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);

        final var polynomial = new Polynomial(polyParams);

        assertEquals(1, polynomial.getDegree());

        assertEquals(2, estimator.getMinNumberOfEvaluations());
        final var evaluations = new ArrayList<PolynomialEvaluation>();
        final var weights = new double[2 * estimator.getMinNumberOfEvaluations()];
        for (var i = 0; i < 2 * estimator.getMinNumberOfEvaluations(); i++) {
            final var x = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
            final var value = polynomial.evaluate(x);

            final var eval = new DirectPolynomialEvaluation(x, value);
            evaluations.add(eval);

            weights[i] = randomizer.nextDouble(MIN_WEIGHT, 1.0);
        }

        estimator.setEvaluationsAndWeights(evaluations, weights);

        assertTrue(estimator.isReady());
        assertSame(polyParams, polynomial.getPolyParams());

        estimator.setListener(listener);
        stubLockedChecks();

        verify(listener, never()).onEstimateStart(any());
        verify(listener, never()).onEstimateEnd(any());

        // estimate
        final var polynomial2 = estimator.estimate();

        // check correctness
        assertArrayEquals(polyParams, polynomial2.getPolyParams(), ABSOLUTE_ERROR);
        verify(listener).onEstimateStart(estimator);
        verify(listener).onEstimateEnd(estimator);
    }

    /**
     * Checks the behaviour of estimate when direct and derivative evaluations: returns expected polynomial.
     *
     * @throws LockedException if an error occurs.
     * @throws NotReadyException if an error occurs.
     * @throws PolynomialEstimationException if an error occurs.
     */
    @Test
    void estimate_whenDirectAndDerivativeEvaluations_returnsExpectedPolynomial()
            throws LockedException, NotReadyException,
            PolynomialEstimationException {
        final var estimator = new WeightedPolynomialEstimator();

        // check default values
        assertEquals(1, estimator.getDegree());
        assertFalse(estimator.isReady());
        assertEquals(DEFAULT_MAX_EVALUATIONS, estimator.getMaxEvaluations());

        // Force NotReadyException
        assertThrows(NotReadyException.class, estimator::estimate);

        // create random 1st degree polynomial
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var polyParams = new double[2];
        randomizer.fill(polyParams, MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);

        final var polynomial = new Polynomial(polyParams);

        assertEquals(1, polynomial.getDegree());

        assertEquals(2, estimator.getMinNumberOfEvaluations());
        final var evaluations = new ArrayList<PolynomialEvaluation>();
        final var weights = new double[4 * estimator.getMinNumberOfEvaluations()];
        for (var i = 0; i < 2 * estimator.getMinNumberOfEvaluations(); i++) {
            final var x = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
            final var value = polynomial.evaluate(x);

            final var eval = new DirectPolynomialEvaluation(x, value);
            evaluations.add(eval);

            weights[i] = randomizer.nextDouble(MIN_WEIGHT, 1.0);
        }
        for (var i = 0; i < 2 * estimator.getMinNumberOfEvaluations(); i++) {
            final var x = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
            final var value = polynomial.evaluateDerivative(x);
            final var eval = new DerivativePolynomialEvaluation(x, value, 1);
            evaluations.add(eval);
            weights[2 * estimator.getMinNumberOfEvaluations() + i] = randomizer.nextDouble(MIN_WEIGHT, 1.0);
        }

        estimator.setEvaluationsAndWeights(evaluations, weights);

        assertTrue(estimator.isReady());
        assertSame(polyParams, polynomial.getPolyParams());

        estimator.setListener(listener);
        stubLockedChecks();

        verify(listener, never()).onEstimateStart(any());
        verify(listener, never()).onEstimateEnd(any());

        // estimate
        final var polynomial2 = estimator.estimate();

        // check correctness
        assertArrayEquals(polyParams, polynomial2.getPolyParams(), ABSOLUTE_ERROR);
        verify(listener).onEstimateStart(estimator);
        verify(listener).onEstimateEnd(estimator);
    }

    /**
     * Checks the behaviour of estimate when integral evaluations: returns expected polynomial.
     *
     * @throws LockedException if an error occurs.
     * @throws NotReadyException if an error occurs.
     * @throws PolynomialEstimationException if an error occurs.
     */
    @Test
    void estimate_whenIntegralEvaluations_returnsExpectedPolynomial() throws LockedException, NotReadyException,
            PolynomialEstimationException {
        final var estimator = new WeightedPolynomialEstimator();

        // check default values
        assertEquals(1, estimator.getDegree());
        assertFalse(estimator.isReady());
        assertEquals(DEFAULT_MAX_EVALUATIONS, estimator.getMaxEvaluations());

        // Force NotReadyException
        assertThrows(NotReadyException.class, estimator::estimate);

        // create random 1st degree polynomial
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var polyParams = new double[2];
        randomizer.fill(polyParams, MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);

        final var polynomial = new Polynomial(polyParams);

        assertEquals(1, polynomial.getDegree());

        assertEquals(2, estimator.getMinNumberOfEvaluations());
        final var evaluations = new ArrayList<PolynomialEvaluation>();
        final var weights = new double[2 * estimator.getMinNumberOfEvaluations()];
        for (var i = 0; i < 2 * estimator.getMinNumberOfEvaluations(); i++) {
            final var x = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
            final var constant = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
            final var integral = polynomial.integrationAndReturnNew(constant);
            final var value = integral.evaluate(x);

            final var eval = new IntegralPolynomialEvaluation(x, value, new double[]{constant}, 1);
            evaluations.add(eval);

            weights[i] = randomizer.nextDouble(MIN_WEIGHT, 1.0);
        }

        estimator.setEvaluationsAndWeights(evaluations, weights);

        assertTrue(estimator.isReady());
        assertSame(polyParams, polynomial.getPolyParams());

        estimator.setListener(listener);
        stubLockedChecks();

        verify(listener, never()).onEstimateStart(any());
        verify(listener, never()).onEstimateEnd(any());

        // estimate
        final var polynomial2 = estimator.estimate();

        // check correctness
        assertArrayEquals(polynomial2.getPolyParams(), polyParams, ABSOLUTE_ERROR);
        verify(listener).onEstimateStart(estimator);
        verify(listener).onEstimateEnd(estimator);
    }

    /**
     * Checks the behaviour of estimate when integral interval evaluations: returns expected polynomial.
     *
     * @throws LockedException if an error occurs.
     * @throws NotReadyException if an error occurs.
     * @throws PolynomialEstimationException if an error occurs.
     */
    @Test
    void estimate_whenIntegralIntervalEvaluations_returnsExpectedPolynomial() throws LockedException, NotReadyException,
            PolynomialEstimationException {
        final var estimator = new WeightedPolynomialEstimator();

        // check default values
        assertEquals(1, estimator.getDegree());
        assertFalse(estimator.isReady());
        assertEquals(DEFAULT_MAX_EVALUATIONS, estimator.getMaxEvaluations());

        // Force NotReadyException
        assertThrows(NotReadyException.class, estimator::estimate);

        // create random 1st degree polynomial
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var polyParams = new double[2];
        randomizer.fill(polyParams, MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);

        final var polynomial = new Polynomial(polyParams);

        assertEquals(1, polynomial.getDegree());

        assertEquals(2, estimator.getMinNumberOfEvaluations());
        final var evaluations = new ArrayList<PolynomialEvaluation>();
        final var weights = new double[2 * estimator.getMinNumberOfEvaluations()];
        for (var i = 0; i < 2 * estimator.getMinNumberOfEvaluations(); i++) {
            final var startX = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
            final var endX = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
            final var value = polynomial.integrateInterval(startX, endX);

            final var eval = new IntegralIntervalPolynomialEvaluation(startX, endX, value, 1);
            eval.setConstants(new double[]{0.0});
            evaluations.add(eval);

            weights[i] = randomizer.nextDouble(MIN_WEIGHT, 1.0);
        }

        estimator.setEvaluationsAndWeights(evaluations, weights);

        assertTrue(estimator.isReady());
        assertSame(polynomial.getPolyParams(), polyParams);

        estimator.setListener(listener);
        stubLockedChecks();

        verify(listener, never()).onEstimateStart(any());
        verify(listener, never()).onEstimateEnd(any());

        // estimate
        final var polynomial2 = estimator.estimate();

        // check correctness
        assertArrayEquals(polynomial2.getPolyParams(), polyParams, ABSOLUTE_ERROR);
        verify(listener).onEstimateStart(estimator);
        verify(listener).onEstimateEnd(estimator);
    }

    /**
     * Checks the behaviour of estimate when direct evaluations and second degree: returns expected polynomial.
     *
     * @throws LockedException if an error occurs.
     * @throws NotReadyException if an error occurs.
     * @throws PolynomialEstimationException if an error occurs.
     */
    @Test
    void estimate_whenDirectEvaluationsAndSecondDegree_returnsExpectedPolynomial()
            throws LockedException, NotReadyException,
            PolynomialEstimationException {
        final var estimator = new WeightedPolynomialEstimator(2);

        // check default values
        assertEquals(2, estimator.getDegree());
        assertFalse(estimator.isReady());
        assertEquals(DEFAULT_MAX_EVALUATIONS, estimator.getMaxEvaluations());

        // Force NotReadyException
        assertThrows(NotReadyException.class, estimator::estimate);

        // create random 1st degree polynomial
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var polyParams = new double[QUADRATIC_PARAMS_LENGTH];
        randomizer.fill(polyParams, MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);

        final var polynomial = new Polynomial(polyParams);

        assertEquals(2, polynomial.getDegree());

        assertEquals(EXPECTED_MIN_EVALUATIONS, estimator.getMinNumberOfEvaluations());
        final var evaluations = new ArrayList<PolynomialEvaluation>();
        final var weights = new double[2 * estimator.getMinNumberOfEvaluations()];
        for (var i = 0; i < 2 * estimator.getMinNumberOfEvaluations(); i++) {
            final var x = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
            final var value = polynomial.evaluate(x);

            final var eval = new DirectPolynomialEvaluation(x, value);
            evaluations.add(eval);

            weights[i] = randomizer.nextDouble(MIN_WEIGHT, 1.0);
        }

        estimator.setEvaluationsAndWeights(evaluations, weights);

        assertTrue(estimator.isReady());
        assertSame(polyParams, polynomial.getPolyParams());

        estimator.setListener(listener);
        stubLockedChecks();

        verify(listener, never()).onEstimateStart(any());
        verify(listener, never()).onEstimateEnd(any());

        // estimate
        final var polynomial2 = estimator.estimate();

        // check correctness
        assertArrayEquals(polyParams, polynomial2.getPolyParams(), ABSOLUTE_ERROR);
        verify(listener).onEstimateStart(estimator);
        verify(listener).onEstimateEnd(estimator);
    }

    /**
     * Checks the behaviour of estimate when second order integral evaluations and second degree: returns expected polynomial.
     *
     * @throws LockedException if an error occurs.
     * @throws NotReadyException if an error occurs.
     * @throws PolynomialEstimationException if an error occurs.
     */
    @Test
    void estimate_whenSecondOrderIntegralEvaluationsAndSecondDegree_returnsExpectedPolynomial()
            throws LockedException, NotReadyException,
            PolynomialEstimationException {
        final var estimator = new WeightedPolynomialEstimator(2);

        // check default values
        assertEquals(2, estimator.getDegree());
        assertFalse(estimator.isReady());
        assertEquals(DEFAULT_MAX_EVALUATIONS, estimator.getMaxEvaluations());

        // Force NotReadyException
        assertThrows(NotReadyException.class, estimator::estimate);

        // create random 1st degree polynomial
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var polyParams = new double[QUADRATIC_PARAMS_LENGTH];
        randomizer.fill(polyParams, MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);

        final var polynomial = new Polynomial(polyParams);

        assertEquals(2, polynomial.getDegree());

        assertEquals(EXPECTED_MIN_EVALUATIONS, estimator.getMinNumberOfEvaluations());
        final var evaluations = new ArrayList<PolynomialEvaluation>();
        final var weights = new double[2 * estimator.getMinNumberOfEvaluations()];
        for (var i = 0; i < 2 * estimator.getMinNumberOfEvaluations(); i++) {
            final var x = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
            final var constants = new double[2];
            randomizer.fill(constants, MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
            final var integral = polynomial.nthIntegrationAndReturnNew(2, constants);
            final var value = integral.evaluate(x);

            final var eval = new IntegralPolynomialEvaluation(x, value, constants, 2);
            evaluations.add(eval);

            weights[i] = randomizer.nextDouble(MIN_WEIGHT, 1.0);
        }

        estimator.setEvaluationsAndWeights(evaluations, weights);

        assertTrue(estimator.isReady());
        assertSame(polyParams, polynomial.getPolyParams());

        estimator.setListener(listener);
        stubLockedChecks();

        verify(listener, never()).onEstimateStart(any());
        verify(listener, never()).onEstimateEnd(any());

        // estimate
        final var polynomial2 = estimator.estimate();

        // check correctness
        assertArrayEquals(polyParams, polynomial2.getPolyParams(), ABSOLUTE_ERROR);
        verify(listener).onEstimateStart(estimator);
        verify(listener).onEstimateEnd(estimator);
    }

    /**
     * Checks the behaviour of estimate when second order integral interval evaluations and second degree: returns expected polynomial.
     *
     * @throws LockedException if an error occurs.
     * @throws NotReadyException if an error occurs.
     * @throws PolynomialEstimationException if an error occurs.
     */
    @Test
    void estimate_whenSecondOrderIntegralIntervalEvaluationsAndSecondDegree_returnsExpectedPolynomial()
            throws LockedException, NotReadyException,
            PolynomialEstimationException {
        final var estimator = new WeightedPolynomialEstimator();

        // check default values
        assertEquals(1, estimator.getDegree());
        assertFalse(estimator.isReady());
        assertEquals(DEFAULT_MAX_EVALUATIONS, estimator.getMaxEvaluations());

        // Force NotReadyException
        assertThrows(NotReadyException.class, estimator::estimate);

        // create random 1st degree polynomial
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var polyParams = new double[2];
        randomizer.fill(polyParams, MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);

        final var polynomial = new Polynomial(polyParams);

        assertEquals(1, polynomial.getDegree());

        assertEquals(2, estimator.getMinNumberOfEvaluations());
        final var evaluations = new ArrayList<PolynomialEvaluation>();
        final var weights = new double[2 * estimator.getMinNumberOfEvaluations()];
        for (var i = 0; i < 2 * estimator.getMinNumberOfEvaluations(); i++) {
            final var startX = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
            final var endX = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
            final var constants = new double[2];
            randomizer.fill(constants, MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);

            final var value = polynomial.nthOrderIntegrateInterval(startX, endX, 2, constants);

            final var eval = new IntegralIntervalPolynomialEvaluation(startX, endX, value, 2);
            eval.setConstants(constants);
            evaluations.add(eval);

            weights[i] = randomizer.nextDouble(MIN_WEIGHT, 1.0);
        }

        estimator.setEvaluationsAndWeights(evaluations, weights);

        assertTrue(estimator.isReady());
        assertSame(polyParams, polynomial.getPolyParams());

        estimator.setListener(listener);
        stubLockedChecks();

        verify(listener, never()).onEstimateStart(any());
        verify(listener, never()).onEstimateEnd(any());

        // estimate
        final var polynomial2 = estimator.estimate();

        // check correctness
        assertArrayEquals(polyParams, polynomial2.getPolyParams(), ABSOLUTE_ERROR);
        verify(listener).onEstimateStart(estimator);
        verify(listener).onEstimateEnd(estimator);
    }

    /**
     * Stubs the listener so that the estimator is verified to be locked while start and end callbacks run.
     */
    private void stubLockedChecks() {
        doAnswer((final var invocation) -> {
            checkIsLocked(invocation.getArgument(0));
            return null;
        }).when(listener).onEstimateStart(any());
        doAnswer((final var invocation) -> {
            checkIsLocked(invocation.getArgument(0));
            return null;
        }).when(listener).onEstimateEnd(any());
    }

    /**
     * Checks that the estimator is locked and rejects configuration changes.
     *
     * @param estimator estimator being checked.
     */
    private void checkIsLocked(final PolynomialEstimator estimator) {
        assertTrue(estimator.isLocked());

        // Force LockedException
        assertThrows(LockedException.class, () -> estimator.setDegree(2));
        assertThrows(LockedException.class, () -> ((WeightedPolynomialEstimator) estimator).setEvaluationsAndWeights(
                null, null));
        assertThrows(LockedException.class, () -> ((WeightedPolynomialEstimator) estimator).
                setDegreeEvaluationsAndWeights(2, null, null));
        assertThrows(LockedException.class, () -> ((WeightedPolynomialEstimator) estimator).setMaxEvaluations(1));
        assertThrows(LockedException.class, () -> ((WeightedPolynomialEstimator) estimator).setSortWeightsEnabled(
                false));
        assertThrows(LockedException.class, () -> estimator.setListener(null));
        assertThrows(LockedException.class, estimator::estimate);
    }
}
