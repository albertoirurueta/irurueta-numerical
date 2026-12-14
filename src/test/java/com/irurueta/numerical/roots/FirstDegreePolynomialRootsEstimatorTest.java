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

import com.irurueta.algebra.ArrayUtils;
import com.irurueta.algebra.Complex;
import com.irurueta.numerical.LockedException;
import com.irurueta.numerical.NotAvailableException;
import com.irurueta.numerical.NotReadyException;
import com.irurueta.statistics.UniformRandomizer;
import org.junit.jupiter.api.Test;

import java.util.Random;

import static org.junit.jupiter.api.Assertions.*;

/**
 * Unit tests for {@link FirstDegreePolynomialRootsEstimator}.
 */
class FirstDegreePolynomialRootsEstimatorTest {

    /**
     * Minimum value of the evaluation points used in tests.
     */
    private static final double MIN_EVAL_POINT = 0.0;
    /**
     * Maximum value of the evaluation points used in tests.
     */
    private static final double MAX_EVAL_POINT = 1.0;

    /**
     * Tolerance used when comparing estimated roots with expected values.
     */
    private static final double TOLERANCE = 3e-8;

    /**
     * Number of times that randomized tests are repeated to avoid random failures.
     */
    private static final int TIMES = 100;

    /**
     * Length of a polynomial parameters array having a trailing zero coefficient.
     */
    private static final int EXTENDED_PARAMS_LENGTH = 3;
    /**
     * Seed of the random generators used by these tests, so that they are reproducible.
     */
    private static final long SEED = 8_498_694_201L;

    /**
     * Checks the default constructor.
     */
    @Test
    void constructor_whenNoArguments_setsDefaultValues() {
        final var estimator = new FirstDegreePolynomialRootsEstimator();
        assertNotNull(estimator);

        assertFalse(estimator.arePolynomialParametersAvailable());
        assertFalse(estimator.areRootsAvailable());
        assertThrows(NotReadyException.class, estimator::estimate);
        assertThrows(NotAvailableException.class, estimator::getPolynomialParameters);
        assertFalse(estimator.isLocked());
        assertFalse(estimator.isReady());
        assertThrows(NotReadyException.class, estimator::isFirstDegree);
        assertTrue(estimator.isRealSolution());
    }

    /**
     * Checks the constructor with valid polynomial parameters.
     */
    @Test
    void constructor_whenValidParameters_setsPolynomialParameters() throws NotAvailableException, NotReadyException {
        final var polyParams = new double[2];
        // to ensure it's of the expected degree
        polyParams[1] = 1.0;

        final var estimator = new FirstDegreePolynomialRootsEstimator(polyParams);
        assertNotNull(estimator);

        assertTrue(estimator.arePolynomialParametersAvailable());
        assertFalse(estimator.areRootsAvailable());
        assertEquals(estimator.getRealPolynomialParameters(), polyParams);
        assertThrows(NotAvailableException.class, estimator::getPolynomialParameters);
        assertThrows(NotAvailableException.class, estimator::getRoots);
        assertFalse(estimator.isLocked());
        assertTrue(estimator.isReady());
        assertTrue(estimator.isFirstDegree());
        assertTrue(estimator.isReady());
    }

    /**
     * Checks that the constructor fails when the polynomial parameters have the wrong length.
     */
    @Test
    void constructor_whenInvalidParameters_throwsIllegalArgumentException() {
        final var badPolyParams = new double[1];

        assertThrows(IllegalArgumentException.class, () -> new FirstDegreePolynomialRootsEstimator(badPolyParams));
    }

    /**
     * Checks the default polynomial parameters.
     */
    @Test
    void getPolynomialParameters_whenDefault_throwsNotAvailableException() {
        final var estimator = new FirstDegreePolynomialRootsEstimator();

        assertThrows(NotAvailableException.class, estimator::getPolynomialParameters);
        assertThrows(NotAvailableException.class, estimator::getRealPolynomialParameters);
        assertFalse(estimator.arePolynomialParametersAvailable());
    }

    /**
     * Checks that valid polynomial parameters are stored.
     */
    @Test
    void setPolynomialParameters_whenValidParameters_updatesParameters()
            throws LockedException, NotAvailableException {
        final var polyParams = new double[2];
        polyParams[1] = 1.0;
        final var polyParams2 = new double[EXTENDED_PARAMS_LENGTH];
        polyParams2[1] = 1.0;
        polyParams2[2] = 0.0;
        final var estimator = new FirstDegreePolynomialRootsEstimator();

        estimator.setPolynomialParameters(polyParams);

        assertEquals(estimator.getRealPolynomialParameters(), polyParams);
        assertThrows(NotAvailableException.class, estimator::getPolynomialParameters);

        estimator.setPolynomialParameters(polyParams2);

        assertEquals(estimator.getRealPolynomialParameters(), polyParams2);
        assertThrows(NotAvailableException.class, estimator::getPolynomialParameters);
    }

    /**
     * Checks that polynomial parameters of the wrong degree or length are rejected.
     */
    @Test
    void setPolynomialParameters_whenInvalidParameters_throwsIllegalArgumentException() {
        final var badPolyParams = new double[1];
        final var badPolyParams2 = new double[2];
        badPolyParams2[1] = 0.0;
        final var estimator = new FirstDegreePolynomialRootsEstimator();

        assertThrows(IllegalArgumentException.class, () -> estimator.setPolynomialParameters(badPolyParams));
        assertThrows(IllegalArgumentException.class, () -> estimator.setPolynomialParameters(badPolyParams2));
    }

    /**
     * Checks that complex parameters are rejected.
     */
    @Test
    void setPolynomialParameters_whenComplexParameters_throwsIllegalArgumentException() {
        final var estimator = new FirstDegreePolynomialRootsEstimator();

        // attempting to use complex parameters will also raise an IllegalArgumentException
        assertThrows(IllegalArgumentException.class, () -> estimator.setPolynomialParameters(new Complex[2]));
    }

    /**
     * Checks root estimation of random polynomials of several degrees.
     */
    @Test
    void estimate_whenRandomPolynomials_estimatesRoots()
            throws LockedException, NotReadyException, NotAvailableException {

        final var randomizer = new UniformRandomizer(new Random(SEED));
        for (var t = 0; t < TIMES; t++) {

            final var realRoot1 = randomizer.nextDouble(MIN_EVAL_POINT, MAX_EVAL_POINT);

            final var root1 = new Complex();
            root1.setReal(randomizer.nextDouble(MIN_EVAL_POINT, MAX_EVAL_POINT));
            root1.setImaginary(randomizer.nextDouble(MIN_EVAL_POINT, MAX_EVAL_POINT));

            final var estimator = new FirstDegreePolynomialRootsEstimator();

            final Complex[] roots;

            // attempt set parameters for constant
            final var polyParams = generateConstantPolynomialParams(realRoot1);
            assertFalse(FirstDegreePolynomialRootsEstimator.isFirstDegree(
                    polyParams));
            assertThrows(IllegalArgumentException.class, () -> estimator.setPolynomialParameters(polyParams));
            assertThrows(NotReadyException.class, estimator::isFirstDegree);
            assertThrows(NotReadyException.class, estimator::estimate);

            // check correctness
            assertFalse(estimator.areRootsAvailable());

            // set parameters for first degree polynomial with real root
            final var polyParams2 = generateFirstDegreePolynomialParams(realRoot1);
            assertTrue(FirstDegreePolynomialRootsEstimator.isFirstDegree(polyParams2));
            estimator.setPolynomialParameters(polyParams2);
            assertTrue(estimator.isFirstDegree());
            assertTrue(estimator.isRealSolution());
            estimator.estimate();

            // check correctness
            assertTrue(estimator.areRootsAvailable());
            roots = estimator.getRoots();

            assertEquals(1, roots.length);
            assertTrue(roots[0].equals(new Complex(realRoot1), TOLERANCE));
        }
    }

    /**
     * Computes the Euclidean norm of a vector.
     *
     * @param v vector to compute the norm for.
     * @return norm of the vector.
     */
    private static double vectorNorm(final double[] v) {
        var normValue = 0.0;
        for (final var value : v) {
            // square norm
            normValue += value * value;
        }

        return Math.sqrt(normValue);
    }

    /**
     * Generates the parameters of a constant polynomial.
     *
     * @param param constant value of the polynomial.
     * @return polynomial parameters.
     */
    private static double[] generateConstantPolynomialParams(final double param) {

        final var out = new double[1];
        out[0] = param;
        return out;
    }

    /**
     * Generates the normalized parameters of a first degree polynomial with the given root.
     *
     * @param root1 root of the polynomial.
     * @return polynomial parameters.
     */
    private static double[] generateFirstDegreePolynomialParams(final double root1) {

        final var out = new double[2];
        // p(x) = x - root1
        out[1] = 1.0;
        out[0] = -root1;

        final var normValue = vectorNorm(out);
        // normalize vector of complex values
        ArrayUtils.multiplyByScalar(out, 1.0 / normValue, out);
        return out;
    }
}
