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
 * Tests for {@link LMSEPolynomialEstimator}.
 */
@ExtendWith(MockitoExtension.class)
class LMSEPolynomialEstimatorTest {

    /**
     * Seed of the random generators used by these tests, so that they are reproducible.
     */
    private static final long SEED = 5_881_678_240L;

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
        final var estimator = new LMSEPolynomialEstimator();

        // check correctness
        assertEquals(1, estimator.getDegree());
        assertNull(estimator.getEvaluations());
        assertFalse(estimator.isReady());
        assertEquals(2, estimator.getMinNumberOfEvaluations());
        assertFalse(estimator.isLocked());
        assertNull(estimator.getListener());
        assertFalse(estimator.isLMSESolutionAllowed());
        assertEquals(PolynomialEstimatorType.LMSE_POLYNOMIAL_ESTIMATOR, estimator.getType());
    }

    /**
     * Checks the behaviour of constructor when degree: sets degree.
     */
    @Test
    void constructor_whenDegree_setsDegree() {
        // constructor with degree
        final var estimator = new LMSEPolynomialEstimator(2);

        // check correctness
        assertEquals(2, estimator.getDegree());
        assertNull(estimator.getEvaluations());
        assertFalse(estimator.isReady());
        assertEquals(EXPECTED_MIN_EVALUATIONS, estimator.getMinNumberOfEvaluations());
        assertFalse(estimator.isLocked());
        assertNull(estimator.getListener());
        assertFalse(estimator.isLMSESolutionAllowed());
        assertEquals(PolynomialEstimatorType.LMSE_POLYNOMIAL_ESTIMATOR, estimator.getType());
    }

    /**
     * Checks the behaviour of constructor when invalid degree: throws illegal argument exception.
     */
    @Test
    void constructor_whenInvalidDegree_throwsIllegalArgumentException() {
        // Force IllegalArgumentException
        assertThrows(IllegalArgumentException.class, () -> new LMSEPolynomialEstimator(0));
    }

    /**
     * Checks the behaviour of constructor when evaluations: sets evaluations.
     */
    @Test
    void constructor_whenEvaluations_setsEvaluations() {
        // constructor with evaluations
        final var evaluations = new ArrayList<PolynomialEvaluation>();
        final var estimator = new LMSEPolynomialEstimator(evaluations);

        // check correctness
        assertEquals(1, estimator.getDegree());
        assertSame(evaluations, estimator.getEvaluations());
        assertFalse(estimator.isReady());
        assertEquals(2, estimator.getMinNumberOfEvaluations());
        assertFalse(estimator.isLocked());
        assertNull(estimator.getListener());
        assertFalse(estimator.isLMSESolutionAllowed());
        assertEquals(PolynomialEstimatorType.LMSE_POLYNOMIAL_ESTIMATOR, estimator.getType());
    }

    /**
     * Checks the behaviour of constructor when listener: sets listener.
     */
    @Test
    void constructor_whenListener_setsListener() {
        // constructor with listener
        final var estimator = new LMSEPolynomialEstimator(listener);

        // check correctness
        assertEquals(1, estimator.getDegree());
        assertNull(estimator.getEvaluations());
        assertFalse(estimator.isReady());
        assertEquals(2, estimator.getMinNumberOfEvaluations());
        assertFalse(estimator.isLocked());
        assertSame(listener, estimator.getListener());
        assertFalse(estimator.isLMSESolutionAllowed());
        assertEquals(PolynomialEstimatorType.LMSE_POLYNOMIAL_ESTIMATOR, estimator.getType());
    }

    /**
     * Checks the behaviour of constructor when degree and evaluations: sets values.
     */
    @Test
    void constructor_whenDegreeAndEvaluations_setsValues() {
        final var evaluations = new ArrayList<PolynomialEvaluation>();

        // constructor with degree and evaluations
        final var estimator = new LMSEPolynomialEstimator(2, evaluations);

        // check correctness
        assertEquals(2, estimator.getDegree());
        assertSame(estimator.getEvaluations(), evaluations);
        assertFalse(estimator.isReady());
        assertEquals(EXPECTED_MIN_EVALUATIONS, estimator.getMinNumberOfEvaluations());
        assertFalse(estimator.isLocked());
        assertNull(estimator.getListener());
        assertFalse(estimator.isLMSESolutionAllowed());
        assertEquals(PolynomialEstimatorType.LMSE_POLYNOMIAL_ESTIMATOR, estimator.getType());
    }

    /**
     * Checks the behaviour of constructor when invalid degree and evaluations: throws illegal argument exception.
     */
    @Test
    void constructor_whenInvalidDegreeAndEvaluations_throwsIllegalArgumentException() {
        final var evaluations = new ArrayList<PolynomialEvaluation>();

        // Force IllegalArgumentException
        assertThrows(IllegalArgumentException.class, () -> new LMSEPolynomialEstimator(0, evaluations));
    }

    /**
     * Checks the behaviour of constructor when degree and listener: sets values.
     */
    @Test
    void constructor_whenDegreeAndListener_setsValues() {
        // constructor with degree and listener
        final var estimator = new LMSEPolynomialEstimator(2, listener);

        // check correctness
        assertEquals(2, estimator.getDegree());
        assertNull(estimator.getEvaluations());
        assertFalse(estimator.isReady());
        assertEquals(EXPECTED_MIN_EVALUATIONS, estimator.getMinNumberOfEvaluations());
        assertFalse(estimator.isLocked());
        assertSame(listener, estimator.getListener());
        assertFalse(estimator.isLMSESolutionAllowed());
        assertEquals(PolynomialEstimatorType.LMSE_POLYNOMIAL_ESTIMATOR, estimator.getType());
    }

    /**
     * Checks the behaviour of constructor when invalid degree and listener: throws illegal argument exception.
     */
    @Test
    void constructor_whenInvalidDegreeAndListener_throwsIllegalArgumentException() {
        // Force IllegalArgumentException
        assertThrows(IllegalArgumentException.class, () -> new LMSEPolynomialEstimator(0, listener));
    }

    /**
     * Checks the behaviour of constructor when evaluations and listener: sets values.
     */
    @Test
    void constructor_whenEvaluationsAndListener_setsValues() {
        final var evaluations = new ArrayList<PolynomialEvaluation>();

        // constructor with evaluations and listener
        final var estimator = new LMSEPolynomialEstimator(evaluations, listener);

        // check correctness
        assertEquals(1, estimator.getDegree());
        assertSame(evaluations, estimator.getEvaluations());
        assertFalse(estimator.isReady());
        assertEquals(2, estimator.getMinNumberOfEvaluations());
        assertFalse(estimator.isLocked());
        assertSame(listener, estimator.getListener());
        assertFalse(estimator.isLMSESolutionAllowed());
        assertEquals(PolynomialEstimatorType.LMSE_POLYNOMIAL_ESTIMATOR, estimator.getType());
    }

    /**
     * Checks the behaviour of constructor when degree evaluations and listener: sets values.
     */
    @Test
    void constructor_whenDegreeEvaluationsAndListener_setsValues() {
        final var evaluations = new ArrayList<PolynomialEvaluation>();

        // constructor with degree, evaluations and listener
        final var estimator = new LMSEPolynomialEstimator(2, evaluations, listener);

        // check correctness
        assertEquals(2, estimator.getDegree());
        assertSame(evaluations, estimator.getEvaluations());
        assertFalse(estimator.isReady());
        assertEquals(EXPECTED_MIN_EVALUATIONS, estimator.getMinNumberOfEvaluations());
        assertFalse(estimator.isLocked());
        assertSame(listener, estimator.getListener());
        assertFalse(estimator.isLMSESolutionAllowed());
        assertEquals(PolynomialEstimatorType.LMSE_POLYNOMIAL_ESTIMATOR, estimator.getType());
    }

    /**
     * Checks the behaviour of constructor when invalid degree evaluations and listener: throws illegal argument exception.
     */
    @Test
    void constructor_whenInvalidDegreeEvaluationsAndListener_throwsIllegalArgumentException() {
        final var evaluations = new ArrayList<PolynomialEvaluation>();

        // Force IllegalArgumentException
        assertThrows(IllegalArgumentException.class, () -> new LMSEPolynomialEstimator(0, evaluations,
                listener));
    }

    /**
     * Checks the behaviour of is lmsesolution allowed when default: returns false.
     *
     * @throws LockedException if an error occurs.
     */
    @Test
    void isLMSESolutionAllowed_whenDefault_returnsFalse() throws LockedException {
        final var estimator = new LMSEPolynomialEstimator();

        // check default value
        assertFalse(estimator.isLMSESolutionAllowed());
    }

    /**
     * Checks the behaviour of set lmsesolution allowed when true: updates value.
     *
     * @throws LockedException if an error occurs.
     */
    @Test
    void setLMSESolutionAllowed_whenTrue_updatesValue() throws LockedException {
        final var estimator = new LMSEPolynomialEstimator();

        // set new value
        estimator.setLMSESolutionAllowed(true);

        // check correctness
        assertTrue(estimator.isLMSESolutionAllowed());
    }

    /**
     * Checks the behaviour of get degree when default: returns default value.
     *
     * @throws LockedException if an error occurs.
     */
    @Test
    void getDegree_whenDefault_returnsDefaultValue() throws LockedException {
        final var estimator = new LMSEPolynomialEstimator();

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
        final var estimator = new LMSEPolynomialEstimator();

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
        final var estimator = new LMSEPolynomialEstimator();

        // Force IllegalArgumentException
        assertThrows(IllegalArgumentException.class, () -> estimator.setDegree(0));
    }

    /**
     * Checks the behaviour of get evaluations when default: returns null.
     *
     * @throws LockedException if an error occurs.
     */
    @Test
    void getEvaluations_whenDefault_returnsNull() throws LockedException {
        final var estimator = new LMSEPolynomialEstimator();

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
        final var estimator = new LMSEPolynomialEstimator();

        // set new value
        final var evaluations = new ArrayList<PolynomialEvaluation>();
        estimator.setEvaluations(evaluations);

        // check correctness
        assertSame(evaluations, estimator.getEvaluations());
    }

    /**
     * Checks the behaviour of set degree and evaluations when valid values: updates values.
     *
     * @throws LockedException if an error occurs.
     */
    @Test
    void setDegreeAndEvaluations_whenValidValues_updatesValues() throws LockedException {
        final var estimator = new LMSEPolynomialEstimator();

        // check default values
        assertEquals(1, estimator.getDegree());
        assertNull(estimator.getEvaluations());

        // set new values
        final var evaluations = new ArrayList<PolynomialEvaluation>();
        estimator.setDegreeAndEvaluations(2, evaluations);

        // check correctness
        assertEquals(2, estimator.getDegree());
        assertSame(evaluations, estimator.getEvaluations());
    }

    /**
     * Checks the behaviour of set degree and evaluations when invalid degree: throws illegal argument exception.
     *
     * @throws LockedException if an error occurs.
     */
    @Test
    void setDegreeAndEvaluations_whenInvalidDegree_throwsIllegalArgumentException() throws LockedException {
        final var estimator = new LMSEPolynomialEstimator();
        final var evaluations = new ArrayList<PolynomialEvaluation>();

        // Force IllegalArgumentException
        assertThrows(IllegalArgumentException.class, () -> estimator.setDegreeAndEvaluations(0, evaluations));
    }

    /**
     * Checks the behaviour of is ready when enough evaluations: returns true.
     *
     * @throws LockedException if an error occurs.
     */
    @Test
    void isReady_whenEnoughEvaluations_returnsTrue() throws LockedException {
        final var estimator = new LMSEPolynomialEstimator();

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
        for (var i = 0; i < estimator.getMinNumberOfEvaluations(); i++) {
            final var x = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
            final var value = polynomial.evaluate(x);

            final var eval = new DirectPolynomialEvaluation(x, value);
            evaluations.add(eval);
        }

        estimator.setEvaluations(evaluations);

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

        final var estimator = new LMSEPolynomialEstimator(degree);
        assertEquals(degree + 1, estimator.getMinNumberOfEvaluations());
    }

    /**
     * Checks the behaviour of get listener when default: returns null.
     *
     * @throws LockedException if an error occurs.
     */
    @Test
    void getListener_whenDefault_returnsNull() throws LockedException {
        final var estimator = new LMSEPolynomialEstimator();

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
        final var estimator = new LMSEPolynomialEstimator();

        // set new value
        estimator.setListener(listener);

        // check correctness
        assertSame(listener, estimator.getListener());
    }

    /**
     * Checks the behaviour of estimate when direct evaluations and lmse not allowed: returns expected polynomial.
     *
     * @throws LockedException if an error occurs.
     * @throws NotReadyException if an error occurs.
     * @throws PolynomialEstimationException if an error occurs.
     */
    @Test
    void estimate_whenDirectEvaluationsAndLmseNotAllowed_returnsExpectedPolynomial()
            throws LockedException, NotReadyException,
            PolynomialEstimationException {
        final var estimator = new LMSEPolynomialEstimator();

        // check default values
        assertEquals(1, estimator.getDegree());
        assertFalse(estimator.isReady());
        assertFalse(estimator.isLMSESolutionAllowed());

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
        for (var i = 0; i < estimator.getMinNumberOfEvaluations(); i++) {
            final var x = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
            final var value = polynomial.evaluate(x);

            final var eval = new DirectPolynomialEvaluation(x, value);
            evaluations.add(eval);
        }

        estimator.setEvaluations(evaluations);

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
     * Checks the behaviour of estimate when direct evaluations and lmse allowed: returns expected polynomial.
     *
     * @throws LockedException if an error occurs.
     * @throws NotReadyException if an error occurs.
     * @throws PolynomialEstimationException if an error occurs.
     */
    @Test
    void estimate_whenDirectEvaluationsAndLmseAllowed_returnsExpectedPolynomial()
            throws LockedException, NotReadyException,
            PolynomialEstimationException {
        final var estimator = new LMSEPolynomialEstimator();
        estimator.setLMSESolutionAllowed(true);

        // check default values
        assertEquals(1, estimator.getDegree());
        assertFalse(estimator.isReady());
        assertTrue(estimator.isLMSESolutionAllowed());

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
        for (var i = 0; i < 2 * estimator.getMinNumberOfEvaluations(); i++) {
            final var x = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
            final var value = polynomial.evaluate(x);

            final var eval = new DirectPolynomialEvaluation(x, value);
            evaluations.add(eval);
        }

        estimator.setEvaluations(evaluations);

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
     * Checks the behaviour of estimate when direct and derivative evaluations and lmse not allowed: returns expected polynomial.
     *
     * @throws LockedException if an error occurs.
     * @throws NotReadyException if an error occurs.
     * @throws PolynomialEstimationException if an error occurs.
     */
    @Test
    void estimate_whenDirectAndDerivativeEvaluationsAndLmseNotAllowed_returnsExpectedPolynomial()
            throws LockedException, NotReadyException,
            PolynomialEstimationException {
        final var estimator = new LMSEPolynomialEstimator();

        // check default values
        assertEquals(1, estimator.getDegree());
        assertFalse(estimator.isReady());
        assertFalse(estimator.isLMSESolutionAllowed());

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
        for (var i = 0; i < estimator.getMinNumberOfEvaluations() - 1; i++) {
            final var x = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
            final var value = polynomial.evaluate(x);

            final var eval = new DirectPolynomialEvaluation(x, value);
            evaluations.add(eval);
        }
        final var x = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
        final var value = polynomial.evaluateDerivative(x);
        final var eval = new DerivativePolynomialEvaluation(x, value, 1);
        evaluations.add(eval);

        estimator.setEvaluations(evaluations);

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
     * Checks the behaviour of estimate when direct and derivative evaluation and lmse allowed: returns expected polynomial.
     *
     * @throws LockedException if an error occurs.
     * @throws NotReadyException if an error occurs.
     * @throws PolynomialEstimationException if an error occurs.
     */
    @Test
    void estimate_whenDirectAndDerivativeEvaluationAndLmseAllowed_returnsExpectedPolynomial()
            throws LockedException, NotReadyException,
            PolynomialEstimationException {
        final var estimator = new LMSEPolynomialEstimator();
        estimator.setLMSESolutionAllowed(true);

        // check default values
        assertEquals(1, estimator.getDegree());
        assertFalse(estimator.isReady());
        assertTrue(estimator.isLMSESolutionAllowed());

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
        for (var i = 0; i < 2 * estimator.getMinNumberOfEvaluations(); i++) {
            final var x = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
            final var value = polynomial.evaluate(x);

            final var eval = new DirectPolynomialEvaluation(x, value);
            evaluations.add(eval);
        }
        for (var i = 0; i < 2 * estimator.getMinNumberOfEvaluations(); i++) {
            final var x = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
            final var value = polynomial.evaluateDerivative(x);
            final var eval = new DerivativePolynomialEvaluation(x, value, 1);
            evaluations.add(eval);
        }

        estimator.setEvaluations(evaluations);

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
     * Checks the behaviour of estimate when integral evaluations and lmse not allowed: returns expected polynomial.
     *
     * @throws LockedException if an error occurs.
     * @throws NotReadyException if an error occurs.
     * @throws PolynomialEstimationException if an error occurs.
     */
    @Test
    void estimate_whenIntegralEvaluationsAndLmseNotAllowed_returnsExpectedPolynomial()
            throws LockedException, NotReadyException,
            PolynomialEstimationException {
        final var estimator = new LMSEPolynomialEstimator();

        // check default values
        assertEquals(1, estimator.getDegree());
        assertFalse(estimator.isReady());
        assertFalse(estimator.isLMSESolutionAllowed());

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
        for (var i = 0; i < estimator.getMinNumberOfEvaluations(); i++) {
            final var x = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
            final var constant = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
            final var integral = polynomial.integrationAndReturnNew(constant);
            final var value = integral.evaluate(x);

            final var eval = new IntegralPolynomialEvaluation(x, value, new double[]{constant}, 1);
            evaluations.add(eval);
        }

        estimator.setEvaluations(evaluations);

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
     * Checks the behaviour of estimate when integral evaluations and lmse allowed: returns expected polynomial.
     *
     * @throws LockedException if an error occurs.
     * @throws NotReadyException if an error occurs.
     * @throws PolynomialEstimationException if an error occurs.
     */
    @Test
    void estimate_whenIntegralEvaluationsAndLmseAllowed_returnsExpectedPolynomial()
            throws LockedException, NotReadyException,
            PolynomialEstimationException {
        final var estimator = new LMSEPolynomialEstimator();
        estimator.setLMSESolutionAllowed(true);

        // check default values
        assertEquals(1, estimator.getDegree());
        assertFalse(estimator.isReady());
        assertTrue(estimator.isLMSESolutionAllowed());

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
        for (var i = 0; i < 2 * estimator.getMinNumberOfEvaluations(); i++) {
            final var x = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
            final var constant = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
            final var integral = polynomial.integrationAndReturnNew(constant);
            final var value = integral.evaluate(x);

            final var eval = new IntegralPolynomialEvaluation(x, value, new double[]{constant}, 1);
            evaluations.add(eval);
        }

        estimator.setEvaluations(evaluations);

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
     * Checks the behaviour of estimate when integral interval evaluations and lmse not allowed: returns expected polynomial.
     *
     * @throws LockedException if an error occurs.
     * @throws NotReadyException if an error occurs.
     * @throws PolynomialEstimationException if an error occurs.
     */
    @Test
    void estimate_whenIntegralIntervalEvaluationsAndLmseNotAllowed_returnsExpectedPolynomial()
            throws LockedException, NotReadyException,
            PolynomialEstimationException {
        final var estimator = new LMSEPolynomialEstimator();

        // check default values
        assertEquals(1, estimator.getDegree());
        assertFalse(estimator.isReady());
        assertFalse(estimator.isLMSESolutionAllowed());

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
        for (var i = 0; i < estimator.getMinNumberOfEvaluations(); i++) {
            final var startX = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
            final var endX = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
            final var value = polynomial.integrateInterval(startX, endX);

            final var eval = new IntegralIntervalPolynomialEvaluation(startX, endX, value, 1);
            eval.setConstants(new double[]{0.0});
            evaluations.add(eval);
        }

        estimator.setEvaluations(evaluations);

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
     * Checks the behaviour of estimate when integral interval evaluations and lmse allowed: returns expected polynomial.
     *
     * @throws LockedException if an error occurs.
     * @throws NotReadyException if an error occurs.
     * @throws PolynomialEstimationException if an error occurs.
     */
    @Test
    void estimate_whenIntegralIntervalEvaluationsAndLmseAllowed_returnsExpectedPolynomial()
            throws LockedException, NotReadyException,
            PolynomialEstimationException {
        final var estimator = new LMSEPolynomialEstimator();
        estimator.setLMSESolutionAllowed(true);

        // check default values
        assertEquals(1, estimator.getDegree());
        assertFalse(estimator.isReady());
        assertTrue(estimator.isLMSESolutionAllowed());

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
        for (var i = 0; i < 2 * estimator.getMinNumberOfEvaluations(); i++) {
            final var startX = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
            final var endX = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
            final var value = polynomial.integrateInterval(startX, endX);

            final var eval = new IntegralIntervalPolynomialEvaluation(startX, endX, value, 1);
            eval.setConstants(new double[]{0.0});
            evaluations.add(eval);
        }

        estimator.setEvaluations(evaluations);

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
     * Checks the behaviour of estimate when direct evaluations and lmse not allowed and second degree: returns expected polynomial.
     *
     * @throws LockedException if an error occurs.
     * @throws NotReadyException if an error occurs.
     * @throws PolynomialEstimationException if an error occurs.
     */
    @Test
    void estimate_whenDirectEvaluationsAndLmseNotAllowedAndSecondDegree_returnsExpectedPolynomial()
            throws LockedException, NotReadyException,
            PolynomialEstimationException {

        final var estimator = new LMSEPolynomialEstimator(2);

        // check default values
        assertEquals(2, estimator.getDegree());
        assertFalse(estimator.isReady());
        assertFalse(estimator.isLMSESolutionAllowed());

        // Force NotReadyException
        assertThrows(NotReadyException.class, estimator::estimate);

        // create random 2nd degree polynomial
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var polyParams = new double[QUADRATIC_PARAMS_LENGTH];
        randomizer.fill(polyParams, MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);

        final var polynomial = new Polynomial(polyParams);

        assertEquals(2, polynomial.getDegree());

        assertEquals(EXPECTED_MIN_EVALUATIONS, estimator.getMinNumberOfEvaluations());
        final var evaluations = new ArrayList<PolynomialEvaluation>();
        for (var i = 0; i < estimator.getMinNumberOfEvaluations(); i++) {
            final var x = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
            final var value = polynomial.evaluate(x);

            final var eval = new DirectPolynomialEvaluation(x, value);
            evaluations.add(eval);
        }

        estimator.setEvaluations(evaluations);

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
     * Checks the behaviour of estimate when direct evaluations and lmse allowed and second degree: returns expected polynomial.
     *
     * @throws LockedException if an error occurs.
     * @throws NotReadyException if an error occurs.
     * @throws PolynomialEstimationException if an error occurs.
     */
    @Test
    void estimate_whenDirectEvaluationsAndLmseAllowedAndSecondDegree_returnsExpectedPolynomial()
            throws LockedException, NotReadyException,
            PolynomialEstimationException {

        final var estimator = new LMSEPolynomialEstimator(2);
        estimator.setLMSESolutionAllowed(true);

        // check default values
        assertEquals(2, estimator.getDegree());
        assertFalse(estimator.isReady());
        assertTrue(estimator.isLMSESolutionAllowed());

        // Force NotReadyException
        assertThrows(NotReadyException.class, estimator::estimate);

        // create random 2nd degree polynomial
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var polyParams = new double[QUADRATIC_PARAMS_LENGTH];
        randomizer.fill(polyParams, MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);

        final var polynomial = new Polynomial(polyParams);

        assertEquals(2, polynomial.getDegree());

        assertEquals(EXPECTED_MIN_EVALUATIONS, estimator.getMinNumberOfEvaluations());
        final var evaluations = new ArrayList<PolynomialEvaluation>();
        for (var i = 0; i < 2 * estimator.getMinNumberOfEvaluations(); i++) {
            final var x = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
            final var value = polynomial.evaluate(x);

            final var eval = new DirectPolynomialEvaluation(x, value);
            evaluations.add(eval);
        }

        estimator.setEvaluations(evaluations);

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
     * Checks the behaviour of estimate when direct and second order derivative evaluations and lmse not allowed and second degree: returns expected polynomial.
     *
     * @throws LockedException if an error occurs.
     * @throws NotReadyException if an error occurs.
     * @throws PolynomialEstimationException if an error occurs.
     */
    @Test
    void estimate_whenDirectAndSecondOrderDerivativeEvaluationsAndLmseNotAllowedAndSecondDegree_returnsPolynomial()
            throws LockedException,
            NotReadyException, PolynomialEstimationException {

        final var estimator = new LMSEPolynomialEstimator(2);

        // check default values
        assertEquals(2, estimator.getDegree());
        assertFalse(estimator.isReady());
        assertFalse(estimator.isLMSESolutionAllowed());

        // Force NotReadyException
        assertThrows(NotReadyException.class, estimator::estimate);

        // create random 2nd degree polynomial
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var polyParams = new double[QUADRATIC_PARAMS_LENGTH];
        randomizer.fill(polyParams, MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);

        final var polynomial = new Polynomial(polyParams);

        assertEquals(2, polynomial.getDegree());

        assertEquals(EXPECTED_MIN_EVALUATIONS, estimator.getMinNumberOfEvaluations());
        final var evaluations = new ArrayList<PolynomialEvaluation>();
        for (var i = 0; i < estimator.getMinNumberOfEvaluations() - 2; i++) {
            final var x = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
            final var value = polynomial.evaluate(x);

            final var eval = new DirectPolynomialEvaluation(x, value);
            evaluations.add(eval);
        }

        var x = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
        var value = polynomial.evaluateDerivative(x);
        var eval = new DerivativePolynomialEvaluation(x, value, 1);
        evaluations.add(eval);

        x = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
        value = polynomial.evaluateSecondDerivative(x);
        eval = new DerivativePolynomialEvaluation(x, value, 2);
        evaluations.add(eval);

        estimator.setEvaluations(evaluations);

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
     * Checks the behaviour of estimate when direct and second order derivative evaluation and lmse allowed and second degree: returns expected polynomial.
     *
     * @throws LockedException if an error occurs.
     * @throws NotReadyException if an error occurs.
     * @throws PolynomialEstimationException if an error occurs.
     */
    @Test
    void estimate_whenDirectAndSecondOrderDerivativeEvaluationAndLmseAllowedAndSecondDegree_returnsExpectedPolynomial()
            throws LockedException,
            NotReadyException, PolynomialEstimationException {

        final var estimator = new LMSEPolynomialEstimator(2);
        estimator.setLMSESolutionAllowed(true);

        // check default values
        assertEquals(2, estimator.getDegree());
        assertFalse(estimator.isReady());
        assertTrue(estimator.isLMSESolutionAllowed());

        // Force NotReadyException
        assertThrows(NotReadyException.class, estimator::estimate);

        // create random 2nd degree polynomial
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var polyParams = new double[QUADRATIC_PARAMS_LENGTH];
        randomizer.fill(polyParams, MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);

        final var polynomial = new Polynomial(polyParams);

        assertEquals(2, polynomial.getDegree());

        assertEquals(EXPECTED_MIN_EVALUATIONS, estimator.getMinNumberOfEvaluations());
        final var evaluations = new ArrayList<PolynomialEvaluation>();
        for (var i = 0; i < 2 * estimator.getMinNumberOfEvaluations(); i++) {
            final var x = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
            final var value = polynomial.evaluate(x);

            final var eval = new DirectPolynomialEvaluation(x, value);
            evaluations.add(eval);
        }

        var x = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
        var value = polynomial.evaluateDerivative(x);
        var eval = new DerivativePolynomialEvaluation(x, value, 1);
        evaluations.add(eval);

        x = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
        value = polynomial.evaluateSecondDerivative(x);
        eval = new DerivativePolynomialEvaluation(x, value, 2);
        evaluations.add(eval);

        estimator.setEvaluations(evaluations);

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
     * Checks the behaviour of estimate when second order integral evaluations and lmse not allowed: returns expected polynomial.
     *
     * @throws LockedException if an error occurs.
     * @throws NotReadyException if an error occurs.
     * @throws PolynomialEstimationException if an error occurs.
     */
    @Test
    void estimate_whenSecondOrderIntegralEvaluationsAndLmseNotAllowed_returnsExpectedPolynomial()
            throws LockedException, NotReadyException,
            PolynomialEstimationException {
        final var estimator = new LMSEPolynomialEstimator();

        // check default values
        assertEquals(1, estimator.getDegree());
        assertFalse(estimator.isReady());
        assertFalse(estimator.isLMSESolutionAllowed());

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
        for (var i = 0; i < estimator.getMinNumberOfEvaluations(); i++) {
            final var x = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
            final var constants = new double[2];
            randomizer.fill(constants, MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
            final var integral = polynomial.nthIntegrationAndReturnNew(2, constants);
            final var value = integral.evaluate(x);

            final var eval = new IntegralPolynomialEvaluation(x, value, constants, 2);
            evaluations.add(eval);
        }

        estimator.setEvaluations(evaluations);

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
     * Checks the behaviour of estimate when second order integral evaluation and lmse allowed: returns expected polynomial.
     *
     * @throws LockedException if an error occurs.
     * @throws NotReadyException if an error occurs.
     * @throws PolynomialEstimationException if an error occurs.
     */
    @Test
    void estimate_whenSecondOrderIntegralEvaluationAndLmseAllowed_returnsExpectedPolynomial()
            throws LockedException, NotReadyException,
            PolynomialEstimationException {
        final var estimator = new LMSEPolynomialEstimator();
        estimator.setLMSESolutionAllowed(true);

        // check default values
        assertEquals(1, estimator.getDegree());
        assertFalse(estimator.isReady());
        assertTrue(estimator.isLMSESolutionAllowed());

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
        for (var i = 0; i < 2 * estimator.getMinNumberOfEvaluations(); i++) {
            final var x = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
            final var constants = new double[2];
            randomizer.fill(constants, MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
            final var integral = polynomial.nthIntegrationAndReturnNew(2, constants);
            final var value = integral.evaluate(x);

            final var eval = new IntegralPolynomialEvaluation(x, value, constants, 2);
            evaluations.add(eval);
        }

        estimator.setEvaluations(evaluations);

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
     * Checks the behaviour of estimate when second order integral interval evaluations and lmse not allowed: returns expected polynomial.
     *
     * @throws LockedException if an error occurs.
     * @throws NotReadyException if an error occurs.
     * @throws PolynomialEstimationException if an error occurs.
     */
    @Test
    void estimate_whenSecondOrderIntegralIntervalEvaluationsAndLmseNotAllowed_returnsExpectedPolynomial()
            throws LockedException,
            NotReadyException, PolynomialEstimationException {
        final var estimator = new LMSEPolynomialEstimator();

        // check default values
        assertEquals(1, estimator.getDegree());
        assertFalse(estimator.isReady());
        assertFalse(estimator.isLMSESolutionAllowed());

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
        for (var i = 0; i < estimator.getMinNumberOfEvaluations(); i++) {
            final var startX = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
            final var endX = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
            final var constants = new double[2];
            randomizer.fill(constants, MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);

            final var value = polynomial.nthOrderIntegrateInterval(startX, endX, 2, constants);

            final var eval = new IntegralIntervalPolynomialEvaluation(startX, endX, value, 2);
            eval.setConstants(constants);
            evaluations.add(eval);
        }

        estimator.setEvaluations(evaluations);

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
     * Checks the behaviour of estimate when second order integral interval evaluation and lmse allowed: returns expected polynomial.
     *
     * @throws LockedException if an error occurs.
     * @throws NotReadyException if an error occurs.
     * @throws PolynomialEstimationException if an error occurs.
     */
    @Test
    void estimate_whenSecondOrderIntegralIntervalEvaluationAndLmseAllowed_returnsExpectedPolynomial()
            throws LockedException, NotReadyException,
            PolynomialEstimationException {
        final var estimator = new LMSEPolynomialEstimator();
        estimator.setLMSESolutionAllowed(true);

        // check default values
        assertEquals(1, estimator.getDegree());
        assertFalse(estimator.isReady());
        assertTrue(estimator.isLMSESolutionAllowed());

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
        for (var i = 0; i < 2 * estimator.getMinNumberOfEvaluations(); i++) {
            final var startX = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
            final double endX = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
            final var constants = new double[2];
            randomizer.fill(constants, MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);

            final var value = polynomial.nthOrderIntegrateInterval(startX, endX, 2, constants);

            final var eval = new IntegralIntervalPolynomialEvaluation(startX, endX, value, 2);
            eval.setConstants(constants);
            evaluations.add(eval);
        }

        estimator.setEvaluations(evaluations);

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
        assertThrows(LockedException.class, () -> estimator.setEvaluations(null));
        assertThrows(LockedException.class, () -> estimator.setListener(null));
        assertThrows(LockedException.class, estimator::estimate);
        assertThrows(LockedException.class, () -> ((LMSEPolynomialEstimator) estimator).setLMSESolutionAllowed(true));
    }
}
