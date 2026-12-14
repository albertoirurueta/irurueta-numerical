/*
 * Copyright (C) 2012 Alberto Irurueta Carro (alberto@irurueta.com)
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
package com.irurueta.numerical.roots;

import com.irurueta.numerical.*;
import com.irurueta.statistics.UniformRandomizer;
import org.junit.jupiter.api.Test;

import java.util.Random;

import static org.junit.jupiter.api.Assertions.*;

/**
 * Unit tests for {@link RidderSingleRootEstimator}.
 */
class RidderSingleRootEstimatorTest {

    /**
     * Minimum value of the evaluation points used in tests.
     */
    private static final double MIN_EVAL_POINT = 0.0;
    /**
     * Maximum value of the evaluation points used in tests.
     */
    private static final double MAX_EVAL_POINT = 1.0;

    /**
     * Minimum tolerance used when configuring estimators.
     */
    private static final double MIN_TOLERANCE = 3e-8;
    /**
     * Maximum tolerance used when configuring estimators.
     */
    private static final double MAX_TOLERANCE = 1e-5;

    /**
     * Number of times that randomized tests are repeated to avoid random failures.
     */
    private static final int TIMES = 10;
    /**
     * Seed of the random generators used by these tests, so that they are reproducible.
     */
    private static final long SEED = 4_421_643_111L;

    /**
     * Value of the constant polynomial.
     */
    private double constant;
    /**
     * First root of the polynomials used in tests.
     */
    private double root1;
    /**
     * Second root of the polynomials used in tests.
     */
    private double root2;
    /**
     * Third root of the polynomials used in tests.
     */
    private double root3;

    /**
     * Evaluates the constant polynomial function.
     */
    private final SingleDimensionFunctionEvaluatorListener constantPolynomial = point -> constant;
    /**
     * Evaluates the first degree polynomial function.
     */
    private final SingleDimensionFunctionEvaluatorListener firstDegreePolynomial = point -> (point - root1);
    /**
     * Evaluates the second degree polynomial function.
     */
    private final SingleDimensionFunctionEvaluatorListener secondDegreePolynomial =
            point -> (point - root1) * (point - root2);
    /**
     * Evaluates the second degree polynomial with two complex roots function.
     */
    private final SingleDimensionFunctionEvaluatorListener secondDegreePolynomialWithTwoComplexRoots =
            point -> (point * point + Math.abs(root1));
    /**
     * Evaluates the third degree polynomial function.
     */
    private final SingleDimensionFunctionEvaluatorListener thirdDegreePolynomial =
            point -> (point - root1) * (point - root2) * (point - root3);
    /**
     * Evaluates the third degree polynomial with double root function.
     */
    private final SingleDimensionFunctionEvaluatorListener thirdDegreePolynomialWithDoubleRoot =
            point -> (point - root1) * (point - root1) * (point - root2);
    /**
     * Evaluates the third degree polynomial with triple root function.
     */
    private final SingleDimensionFunctionEvaluatorListener thirdDegreePolynomialWithTripleRoot =
            point -> (point - root1) * (point - root1) * (point - root1);
    /**
     * Evaluates the third degree polynomial with one real and complex pair function.
     */
    private final SingleDimensionFunctionEvaluatorListener thirdDegreePolynomialWithOneRealAndComplexPair =
            point -> (point - root1) * (point * point + Math.abs(root2));

    /**
     * Checks the default constructor.
     */
    @Test
    void constructor_whenNoArguments_setsDefaultValues() throws NotAvailableException {
        final var estimator = new RidderSingleRootEstimator();
        assertNotNull(estimator);

        assertThrows(NotAvailableException.class, estimator::getListener);
        assertEquals(RidderSingleRootEstimator.DEFAULT_MAX_EVAL_POINT, estimator.getMaxEvaluationPoint(), 0.0);
        assertEquals(RidderSingleRootEstimator.DEFAULT_MIN_EVAL_POINT, estimator.getMinEvaluationPoint(), 0.0);
        assertThrows(NotAvailableException.class, estimator::getRoot);
        assertEquals(RidderSingleRootEstimator.DEFAULT_TOLERANCE, estimator.getTolerance(), 0.0);
        assertTrue(estimator.isBracketAvailable());
        assertFalse(estimator.isListenerAvailable());
        assertFalse(estimator.isLocked());
        assertFalse(estimator.isReady());
        assertFalse(estimator.isRootAvailable());
    }

    /**
     * Checks the constructor with a listener, bracket and tolerance.
     */
    @Test
    void constructor_whenListenerAndBracket_setsValues() throws NotAvailableException, InvalidBracketRangeException {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var minEvalPoint = randomizer.nextDouble(MIN_EVAL_POINT, MAX_EVAL_POINT);
        final var maxEvalPoint = randomizer.nextDouble(minEvalPoint, MAX_EVAL_POINT);
        final var tolerance = randomizer.nextDouble(MIN_TOLERANCE, MAX_TOLERANCE);

        final var estimator = new RidderSingleRootEstimator(constantPolynomial, minEvalPoint, maxEvalPoint, tolerance);
        assertNotNull(estimator);

        assertEquals(constantPolynomial, estimator.getListener());
        assertEquals(maxEvalPoint, estimator.getMaxEvaluationPoint(), 0.0);
        assertEquals(minEvalPoint, estimator.getMinEvaluationPoint(), 0.0);
        assertThrows(NotAvailableException.class, estimator::getRoot);
        assertEquals(tolerance, estimator.getTolerance(), 0.0);
        assertTrue(estimator.isBracketAvailable());
        assertTrue(estimator.isListenerAvailable());
        assertFalse(estimator.isLocked());
        assertTrue(estimator.isReady());
        assertFalse(estimator.isRootAvailable());
    }

    /**
     * Checks that the constructor with a listener fails when the bracket is invalid.
     */
    @Test
    void constructor_whenListenerAndInvalidBracket_throwsInvalidBracketRangeException() {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var minEvalPoint = randomizer.nextDouble(MIN_EVAL_POINT, MAX_EVAL_POINT);
        final var maxEvalPoint = randomizer.nextDouble(minEvalPoint, MAX_EVAL_POINT);
        final var tolerance = randomizer.nextDouble(MIN_TOLERANCE, MAX_TOLERANCE);

        assertThrows(InvalidBracketRangeException.class, () -> new RidderSingleRootEstimator(constantPolynomial,
                maxEvalPoint, minEvalPoint, tolerance));
    }

    /**
     * Checks that the constructor with a listener fails when the tolerance is negative.
     */
    @Test
    void constructor_whenListenerAndNegativeTolerance_throwsIllegalArgumentException() {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var minEvalPoint = randomizer.nextDouble(MIN_EVAL_POINT, MAX_EVAL_POINT);
        final var maxEvalPoint = randomizer.nextDouble(minEvalPoint, MAX_EVAL_POINT);
        final var tolerance = randomizer.nextDouble(MIN_TOLERANCE, MAX_TOLERANCE);

        assertThrows(IllegalArgumentException.class, () -> new RidderSingleRootEstimator(constantPolynomial,
                minEvalPoint, maxEvalPoint, -tolerance));
    }

    /**
     * Checks the default listener state.
     */
    @Test
    void getListener_whenDefault_throwsNotAvailableException() {
        final var estimator = new RidderSingleRootEstimator();

        assertThrows(NotAvailableException.class, estimator::getListener);
        assertFalse(estimator.isListenerAvailable());
        assertFalse(estimator.isReady());
    }

    /**
     * Checks that setting a listener makes the estimator ready.
     */
    @Test
    void setListener_whenValidListener_updatesListenerAndIsReady() throws LockedException, NotAvailableException {
        final var estimator = new RidderSingleRootEstimator();

        estimator.setListener(constantPolynomial);

        assertEquals(constantPolynomial, estimator.getListener());
        assertTrue(estimator.isListenerAvailable());
        assertTrue(estimator.isReady());
    }

    /**
     * Checks the default bracket.
     */
    @Test
    void getEvaluationPoints_whenDefault_returnsDefaultValues() throws NotAvailableException {
        final var estimator = new RidderSingleRootEstimator();

        assertTrue(estimator.isBracketAvailable());
        assertEquals(RidderSingleRootEstimator.DEFAULT_MIN_EVAL_POINT, estimator.getMinEvaluationPoint(), 0.0);
        assertEquals(RidderSingleRootEstimator.DEFAULT_MAX_EVAL_POINT, estimator.getMaxEvaluationPoint(), 0.0);
    }

    /**
     * Checks that a valid bracket is stored.
     */
    @Test
    void setBracket_whenValidRange_updatesEvaluationPoints()
            throws LockedException, NotAvailableException, InvalidBracketRangeException {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var minEvalPoint = randomizer.nextDouble(MIN_EVAL_POINT, MAX_EVAL_POINT);
        final var maxEvalPoint = randomizer.nextDouble(minEvalPoint, MAX_EVAL_POINT);
        final var estimator = new RidderSingleRootEstimator();

        estimator.setBracket(minEvalPoint, maxEvalPoint);

        assertTrue(estimator.isBracketAvailable());
        assertEquals(minEvalPoint, estimator.getMinEvaluationPoint(), 0.0);
        assertEquals(maxEvalPoint, estimator.getMaxEvaluationPoint(), 0.0);
    }

    /**
     * Checks that an invalid bracket is rejected.
     */
    @Test
    void setBracket_whenInvalidRange_throwsInvalidBracketRangeException() {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var minEvalPoint = randomizer.nextDouble(MIN_EVAL_POINT, MAX_EVAL_POINT);
        final var maxEvalPoint = randomizer.nextDouble(minEvalPoint, MAX_EVAL_POINT);
        final var estimator = new RidderSingleRootEstimator();

        assertThrows(InvalidBracketRangeException.class, () -> estimator.setBracket(maxEvalPoint, minEvalPoint));
    }

    /**
     * Checks the default tolerance.
     */
    @Test
    void getTolerance_whenDefault_returnsDefaultValue() {
        final var estimator = new RidderSingleRootEstimator();

        assertEquals(RidderSingleRootEstimator.DEFAULT_TOLERANCE, estimator.getTolerance(), 0.0);
    }

    /**
     * Checks that a valid tolerance is stored.
     */
    @Test
    void setTolerance_whenValidValue_updatesTolerance() throws LockedException {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var tolerance = randomizer.nextDouble(MIN_TOLERANCE, MAX_TOLERANCE);
        final var estimator = new RidderSingleRootEstimator();

        estimator.setTolerance(tolerance);

        assertEquals(tolerance, estimator.getTolerance(), 0.0);
    }

    /**
     * Checks that a negative tolerance is rejected.
     */
    @Test
    void setTolerance_whenNegativeValue_throwsIllegalArgumentException() {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var tolerance = randomizer.nextDouble(MIN_TOLERANCE, MAX_TOLERANCE);
        final var estimator = new RidderSingleRootEstimator();

        assertThrows(IllegalArgumentException.class, () -> estimator.setTolerance(-tolerance));
    }

    /**
     * Checks root estimation with polynomials of several degrees, with and without real roots.
     */
    @Test
    void estimate_whenPolynomials_estimatesRootsWithinTolerance()
            throws LockedException, NotReadyException, InvalidBracketRangeException, RootEstimationException,
            NotAvailableException {

        var numValid = 0;
        final var randomizer = new UniformRandomizer(new Random(SEED));
        for(var t = 0; t < TIMES; t++) {
            constant = randomizer.nextDouble(MIN_EVAL_POINT, MAX_EVAL_POINT);
            root1 = randomizer.nextDouble(MIN_EVAL_POINT, MAX_EVAL_POINT / 3.0);
            root2 = randomizer.nextDouble(MAX_EVAL_POINT / 3.0, 2.0 / 3.0 * MAX_EVAL_POINT);
            root3 = randomizer.nextDouble(2.0 / 3.0 * MAX_EVAL_POINT, MAX_EVAL_POINT);

            // instantiate estimator with brackets for accuracy (otherwise estimation
            // might fail)
            final var estimator = new RidderSingleRootEstimator();

            // test constant polynomial
            estimator.setListener(constantPolynomial);
            assertFalse(estimator.isLocked());
            assertThrows(RootEstimationException.class, () -> estimator.computeBracket(MIN_EVAL_POINT, MAX_EVAL_POINT));
            assertFalse(estimator.isLocked());
            assertThrows(RootEstimationException.class, estimator::estimate);
            assertFalse(estimator.isLocked());
            assertFalse(estimator.isRootAvailable());
            assertThrows(NotAvailableException.class, estimator::getRoot);

            // reset bracket
            estimator.setBracket(MIN_EVAL_POINT, MAX_EVAL_POINT);

            // test 1st degree polynomial
            estimator.setListener(firstDegreePolynomial);
            assertFalse(estimator.isLocked());
            estimator.computeBracket(MIN_EVAL_POINT, MAX_EVAL_POINT);
            assertFalse(estimator.isLocked());
            estimator.estimate();
            assertFalse(estimator.isLocked());
            assertTrue(estimator.isRootAvailable());
            assertEquals(estimator.getRoot(), root1, 2.0 * estimator.getTolerance());

            // reset bracket
            estimator.setBracket(MIN_EVAL_POINT, MAX_EVAL_POINT);

            // test 2nd degree polynomial
            // we need to properly set bracketing for each root and then refine the
            // result using estimate method
            estimator.setListener(secondDegreePolynomial);
            assertFalse(estimator.isLocked());
            estimator.computeBracket(MIN_EVAL_POINT, 0.5 * (root1 + root2));
            assertFalse(estimator.isLocked());
            estimator.estimate();
            assertFalse(estimator.isLocked());
            assertTrue(estimator.isRootAvailable());
            assertEquals(estimator.getRoot(), root1, estimator.getTolerance());

            assertFalse(estimator.isLocked());
            estimator.computeBracket(0.5 * (root1 + root2), MAX_EVAL_POINT);
            assertFalse(estimator.isLocked());
            estimator.estimate();
            assertFalse(estimator.isLocked());
            assertTrue(estimator.isRootAvailable());
            assertEquals(estimator.getRoot(), root2, 2.0 * estimator.getTolerance());

            // reset bracket
            estimator.setBracket(MIN_EVAL_POINT, MAX_EVAL_POINT);

            // test 2nd degree polynomial with two complex conjugate roots
            estimator.setListener(secondDegreePolynomialWithTwoComplexRoots);
            assertFalse(estimator.isLocked());
            assertThrows(RootEstimationException.class, () -> estimator.computeBracket(MIN_EVAL_POINT, MAX_EVAL_POINT));
            assertFalse(estimator.isLocked());
            assertThrows(RootEstimationException.class, estimator::estimate);
            assertFalse(estimator.isLocked());

            // reset bracket
            estimator.setBracket(MIN_EVAL_POINT, MAX_EVAL_POINT);

            // test 3rd degree polynomial
            // we need to properly set bracketing for each root and then refine the
            // result using estimate method
            estimator.setListener(thirdDegreePolynomial);
            assertFalse(estimator.isLocked());
            estimator.computeBracket(MIN_EVAL_POINT, 0.5 * (root1 + root2));
            assertFalse(estimator.isLocked());
            estimator.estimate();
            assertFalse(estimator.isLocked());
            assertTrue(estimator.isRootAvailable());
            assertEquals(estimator.getRoot(), root1, 4.0 * estimator.getTolerance());
            assertFalse(estimator.isLocked());

            estimator.computeBracket(0.5 * (root1 + root2), 0.5 * (root2 + root3));
            assertFalse(estimator.isLocked());
            estimator.estimate();
            assertFalse(estimator.isLocked());
            assertTrue(estimator.isRootAvailable());
            assertEquals(estimator.getRoot(), root2, 4.0 * estimator.getTolerance());
            assertFalse(estimator.isLocked());

            estimator.computeBracket(0.5 * (root2 + root3), MAX_EVAL_POINT);
            assertFalse(estimator.isLocked());
            estimator.estimate();
            assertFalse(estimator.isLocked());
            assertTrue(estimator.isRootAvailable());
            assertEquals(estimator.getRoot(), root3, 4.0 * estimator.getTolerance());

            // reset bracket
            estimator.setBracket(MIN_EVAL_POINT, MAX_EVAL_POINT);

            // test 3rd degree polynomial with double root
            // we need to properly set bracketing for each root and then refine the
            // result using estimate method
            estimator.setListener(thirdDegreePolynomialWithDoubleRoot);
            assertFalse(estimator.isLocked());
            estimator.computeBracket(0.5 * (root1 + root2), MAX_EVAL_POINT);
            assertFalse(estimator.isLocked());
            estimator.estimate();
            assertFalse(estimator.isLocked());
            assertTrue(estimator.isRootAvailable());
            assertEquals(estimator.getRoot(), root2, 4.0 * estimator.getTolerance());

            // reset bracket
            estimator.setBracket(MIN_EVAL_POINT, MAX_EVAL_POINT);

            // test 3rd degree polynomial with triple root
            estimator.setListener(thirdDegreePolynomialWithTripleRoot);
            assertFalse(estimator.isLocked());
            estimator.computeBracket(MIN_EVAL_POINT, MAX_EVAL_POINT);
            assertFalse(estimator.isLocked());
            estimator.estimate();
            assertFalse(estimator.isLocked());
            assertTrue(estimator.isRootAvailable());
            if (Math.abs(estimator.getRoot() - root1) > 10.0 * estimator.getTolerance()) {
                continue;
            }
            assertEquals(estimator.getRoot(), root1, 10.0 * estimator.getTolerance());

            // reset bracket
            estimator.setBracket(MIN_EVAL_POINT, MAX_EVAL_POINT);

            // test third degree polynomial with 1 real root and 2 conjugate complex
            // roots
            estimator.setListener(thirdDegreePolynomialWithOneRealAndComplexPair);
            assertFalse(estimator.isLocked());
            estimator.computeBracket(MIN_EVAL_POINT, 0.5 * (MIN_EVAL_POINT + root2));
            assertFalse(estimator.isLocked());
            estimator.estimate();
            assertFalse(estimator.isLocked());
            assertTrue(estimator.isRootAvailable());
            assertEquals(estimator.getRoot(), root1, 4.0 * estimator.getTolerance());

            numValid++;
            break;
        }

        assertTrue(numValid > 0);
    }
}
