/*
 * Copyright (C) 2015 Alberto Irurueta Carro (alberto@irurueta.com)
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
package com.irurueta.numerical.fitting;

import com.irurueta.numerical.NotReadyException;
import com.irurueta.statistics.GaussianRandomizer;
import com.irurueta.statistics.UniformRandomizer;
import org.junit.jupiter.api.Test;

import java.util.Random;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertFalse;
import static org.junit.jupiter.api.Assertions.assertNull;
import static org.junit.jupiter.api.Assertions.assertSame;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;

/**
 * Unit tests for {@link StraightLineFitter}.
 */
class StraightLineFitterTest {

    /**
     * Minimum value for randomly generated line parameters.
     */
    private static final double MIN_PARAM_VALUE = -100.0;
    /**
     * Maximum value for randomly generated line parameters.
     */
    private static final double MAX_PARAM_VALUE = 100.0;

    /**
     * Minimum value for the randomly generated standard deviation.
     */
    private static final double MIN_SIGMA_VALUE = 1e-3;
    /**
     * Maximum value for the randomly generated standard deviation.
     */
    private static final double MAX_SIGMA_VALUE = 3.0;

    /**
     * Minimum number of randomly generated points.
     */
    private static final int MIN_POINTS = 1000;
    /**
     * Maximum number of randomly generated points.
     */
    private static final int MAX_POINTS = 10000;

    /**
     * Minimum value for randomly generated data.
     */
    private static final double MIN_DATA_VALUE = -100.0;
    /**
     * Maximum value for randomly generated data.
     */
    private static final double MAX_DATA_VALUE = 100.0;

    /**
     * Absolute error tolerance used when comparing estimated values.
     */
    private static final double ABSOLUTE_ERROR = 1e-1;

    /**
     * Factor applied to the absolute error when data is fitted using standard deviations.
     */
    private static final double SIGMA_ERROR_FACTOR = 2.0;

    /**
     * Length of the arrays used to check input data.
     */
    private static final int DATA_LENGTH = 2;

    /**
     * Length of arrays that are shorter than the expected input data.
     */
    private static final int SHORT_DATA_LENGTH = 1;
    /**
     * Seed of the random generators used by these tests, so that they are reproducible.
     */
    private static final long SEED = 8_974_318_236L;

    /**
     * Checks that the constructor without arguments leaves the fitter with default values.
     */
    @Test
    void constructor_whenNoArguments_setsDefaultValues() {
        final var fitter = new StraightLineFitter();

        assertFalse(fitter.isResultAvailable());
        assertNull(fitter.getX());
        assertNull(fitter.getY());
        assertNull(fitter.getSig());
        assertFalse(fitter.isReady());
        assertDefaultResults(fitter);
    }

    /**
     * Checks that the constructor with input data keeps the provided arrays and leaves the fitter ready.
     */
    @Test
    void constructor_whenInputData_setsInputDataAndDefaultResults() {
        final var x = new double[DATA_LENGTH];
        final var y = new double[DATA_LENGTH];

        final var fitter = new StraightLineFitter(x, y);

        assertFalse(fitter.isResultAvailable());
        assertSame(x, fitter.getX());
        assertSame(y, fitter.getY());
        assertNull(fitter.getSig());
        assertTrue(fitter.isReady());
        assertDefaultResults(fitter);
    }

    /**
     * Checks that the constructor with input data throws when arrays have different lengths.
     */
    @Test
    void constructor_whenInputDataWithDifferentLengths_throwsIllegalArgumentException() {
        final var y = new double[DATA_LENGTH];
        final var shortX = new double[SHORT_DATA_LENGTH];

        assertThrows(IllegalArgumentException.class, () -> new StraightLineFitter(shortX, y));
    }

    /**
     * Checks that the constructor with input data and sigmas keeps the provided arrays and leaves the fitter ready.
     */
    @Test
    void constructor_whenInputDataAndSigmas_setsInputDataAndDefaultResults() {
        final var x = new double[DATA_LENGTH];
        final var y = new double[DATA_LENGTH];
        final var sig = new double[DATA_LENGTH];

        final var fitter = new StraightLineFitter(x, y, sig);

        assertFalse(fitter.isResultAvailable());
        assertSame(x, fitter.getX());
        assertSame(y, fitter.getY());
        assertSame(sig, fitter.getSig());
        assertTrue(fitter.isReady());
        assertDefaultResults(fitter);
    }

    /**
     * Checks that the constructor with input data and sigmas throws when sigmas have a different length.
     */
    @Test
    void constructor_whenSigmasWithDifferentLength_throwsIllegalArgumentException() {
        final var x = new double[DATA_LENGTH];
        final var y = new double[DATA_LENGTH];
        final var shortSig = new double[SHORT_DATA_LENGTH];

        assertThrows(IllegalArgumentException.class, () -> new StraightLineFitter(x, y, shortSig));
    }

    /**
     * Checks that a new fitter has no input data and is not ready.
     */
    @Test
    void getX_whenDefault_returnsNullAndIsNotReady() {
        final var fitter = new StraightLineFitter();

        assertNull(fitter.getX());
        assertNull(fitter.getY());
        assertNull(fitter.getSig());
        assertFalse(fitter.isReady());
    }

    /**
     * Checks that setting input data updates the fitter and makes it ready.
     */
    @Test
    void setInputData_whenValidData_updatesDataAndIsReady() {
        final var fitter = new StraightLineFitter();

        final var x = new double[DATA_LENGTH];
        final var y = new double[DATA_LENGTH];

        fitter.setInputData(x, y);

        assertSame(x, fitter.getX());
        assertSame(y, fitter.getY());
        assertNull(fitter.getSig());
        assertTrue(fitter.isReady());
    }

    /**
     * Checks that setting input data with arrays of different lengths throws.
     */
    @Test
    void setInputData_whenDifferentLengths_throwsIllegalArgumentException() {
        final var fitter = new StraightLineFitter();

        final var y = new double[DATA_LENGTH];
        final var shortX = new double[SHORT_DATA_LENGTH];

        assertThrows(IllegalArgumentException.class, () -> fitter.setInputData(shortX, y));
    }

    /**
     * Checks that a new fitter has no input data when standard deviations are queried.
     */
    @Test
    void getSig_whenDefault_returnsNullAndIsNotReady() {
        final var fitter = new StraightLineFitter();

        assertNull(fitter.getX());
        assertNull(fitter.getY());
        assertNull(fitter.getSig());
        assertFalse(fitter.isReady());
    }

    /**
     * Checks that setting input data and standard deviations updates the fitter and makes it ready.
     */
    @Test
    void setInputDataAndStandardDeviations_whenValidData_updatesDataAndIsReady() {
        final var fitter = new StraightLineFitter();

        final var x = new double[DATA_LENGTH];
        final var y = new double[DATA_LENGTH];
        final var sig = new double[DATA_LENGTH];

        fitter.setInputDataAndStandardDeviations(x, y, sig);

        assertSame(x, fitter.getX());
        assertSame(y, fitter.getY());
        assertSame(sig, fitter.getSig());
        assertTrue(fitter.isReady());
    }

    /**
     * Checks that setting null standard deviations keeps the fitter ready without sigmas.
     */
    @Test
    void setInputDataAndStandardDeviations_whenNullSigmas_clearsSigmasAndIsReady() {
        final var fitter = new StraightLineFitter();

        final var x = new double[DATA_LENGTH];
        final var y = new double[DATA_LENGTH];
        final var sig = new double[DATA_LENGTH];

        fitter.setInputDataAndStandardDeviations(x, y, sig);
        fitter.setInputDataAndStandardDeviations(x, y, null);

        assertSame(x, fitter.getX());
        assertSame(y, fitter.getY());
        assertNull(fitter.getSig());
        assertTrue(fitter.isReady());
    }

    /**
     * Checks that setting input data and standard deviations with different lengths throws.
     */
    @Test
    void setInputDataAndStandardDeviations_whenDifferentLengths_throwsIllegalArgumentException() {
        final var fitter = new StraightLineFitter();

        final var x = new double[DATA_LENGTH];
        final var y = new double[DATA_LENGTH];
        final var sig = new double[DATA_LENGTH];
        final var shortX = new double[SHORT_DATA_LENGTH];
        final var shortSig = new double[SHORT_DATA_LENGTH];

        assertThrows(IllegalArgumentException.class, () -> fitter.setInputDataAndStandardDeviations(shortX, y, sig));
        assertThrows(IllegalArgumentException.class, () -> fitter.setInputDataAndStandardDeviations(x, y, shortSig));
    }

    /**
     * Checks that fitting without input data throws.
     */
    @Test
    void fit_whenNotReady_throwsNotReadyException() {
        final var fitter = new StraightLineFitter();

        assertFalse(fitter.isReady());
        assertThrows(NotReadyException.class, fitter::fit);
    }

    /**
     * Checks that data without sigmas is fitted to a line.
     *
     * @throws FittingException if fitting fails.
     * @throws NotReadyException if the fitter is not ready.
     */
    @Test
    void fit_whenNoSigmas_estimatesLineParameters() throws FittingException, NotReadyException {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var a = randomizer.nextDouble(MIN_PARAM_VALUE, MAX_PARAM_VALUE);
        final var b = randomizer.nextDouble(MIN_PARAM_VALUE, MAX_PARAM_VALUE);
        final var sigma = randomizer.nextDouble(MIN_SIGMA_VALUE, MAX_SIGMA_VALUE);

        final var errorRandomizer = new GaussianRandomizer(new Random(SEED + 1), 0.0, sigma);

        // generate data
        final var nPoints = randomizer.nextInt(MIN_POINTS, MAX_POINTS);
        final var x = new double[nPoints];
        final var y = new double[nPoints];
        for (var i = 0; i < nPoints; i++) {
            x[i] = randomizer.nextDouble(MIN_DATA_VALUE, MAX_DATA_VALUE);
            y[i] = a + b * x[i] + errorRandomizer.nextDouble();
        }

        final var fitter = new StraightLineFitter(x, y);

        // check default values
        assertFalse(fitter.isResultAvailable());
        assertSame(x, fitter.getX());
        assertSame(y, fitter.getY());
        assertNull(fitter.getSig());
        assertTrue(fitter.isReady());
        assertEquals(0.0, fitter.getA(), 0.0);
        assertEquals(0.0, fitter.getB(), 0.0);
        assertEquals(0.0, fitter.getSigA(), 0.0);
        assertEquals(0.0, fitter.getSigB(), 0.0);
        assertEquals(0.0, fitter.getChi2(), 0.0);
        assertEquals(1.0, fitter.getQ(), 0.0);
        assertEquals(0.0, fitter.getSigdat(), 0.0);

        // fit data
        fitter.fit();

        // check correctness
        assertTrue(fitter.isResultAvailable());
        assertEquals(a, fitter.getA(), ABSOLUTE_ERROR);
        assertEquals(b, fitter.getB(), ABSOLUTE_ERROR);
        assertEquals(sigma, fitter.getSigdat(), ABSOLUTE_ERROR);
        assertTrue(fitter.getChi2() > 0);
        assertTrue(fitter.getQ() > 0);
        assertTrue(fitter.getSigA() > 0);
        assertEquals(fitter.getSigA(), fitter.getSigB() * Math.abs(fitter.getA()), ABSOLUTE_ERROR);
        assertTrue(fitter.getSigB() > 0);
    }

    /**
     * Checks that data with sigmas is fitted to a line.
     *
     * @throws FittingException if fitting fails.
     * @throws NotReadyException if the fitter is not ready.
     */
    @Test
    void fit_whenSigmas_estimatesLineParameters() throws FittingException, NotReadyException {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var a = randomizer.nextDouble(MIN_PARAM_VALUE, MAX_PARAM_VALUE);
        final var b = randomizer.nextDouble(MIN_PARAM_VALUE, MAX_PARAM_VALUE);
        final var sigma = randomizer.nextDouble(MIN_SIGMA_VALUE, MAX_SIGMA_VALUE);

        final var errorRandomizer = new GaussianRandomizer(new Random(SEED + 1), 0.0, sigma);

        // generate data
        final var nPoints = randomizer.nextInt(MIN_POINTS, MAX_POINTS);
        final var x = new double[nPoints];
        final var y = new double[nPoints];
        final var sig = new double[nPoints];
        for (var i = 0; i < nPoints; i++) {
            x[i] = randomizer.nextDouble(MIN_DATA_VALUE, MAX_DATA_VALUE);
            y[i] = a + b * x[i] + errorRandomizer.nextDouble();
            sig[i] = sigma;
        }

        final var fitter = new StraightLineFitter(x, y, sig);

        // check default values
        assertFalse(fitter.isResultAvailable());
        assertSame(x, fitter.getX());
        assertSame(y, fitter.getY());
        assertSame(sig, fitter.getSig());
        assertTrue(fitter.isReady());
        assertEquals(0.0, fitter.getA(), 0.0);
        assertEquals(0.0, fitter.getB(), 0.0);
        assertEquals(0.0, fitter.getSigA(), 0.0);
        assertEquals(0.0, fitter.getSigB(), 0.0);
        assertEquals(0.0, fitter.getChi2(), 0.0);
        assertEquals(1.0, fitter.getQ(), 0.0);
        assertEquals(0.0, fitter.getSigdat(), 0.0);

        // fit data
        fitter.fit();

        // check correctness
        assertTrue(fitter.isResultAvailable());
        assertEquals(a, fitter.getA(), SIGMA_ERROR_FACTOR * ABSOLUTE_ERROR);
        assertEquals(b, fitter.getB(), SIGMA_ERROR_FACTOR * ABSOLUTE_ERROR);
        assertEquals(0.0, fitter.getSigdat(), 0.0);
        assertTrue(fitter.getChi2() > 0);
        assertTrue(fitter.getQ() > 0);
        assertTrue(fitter.getSigA() > 0);
        assertEquals(fitter.getSigA(), fitter.getSigB() * Math.abs(fitter.getA()), ABSOLUTE_ERROR);
        assertTrue(fitter.getSigB() > 0);
    }

    /**
     * Asserts that fitting results have their default values.
     *
     * @param fitter fitter to be checked.
     */
    private static void assertDefaultResults(final StraightLineFitter fitter) {
        assertEquals(0.0, fitter.getA(), 0.0);
        assertEquals(0.0, fitter.getB(), 0.0);
        assertEquals(0.0, fitter.getSigA(), 0.0);
        assertEquals(0.0, fitter.getSigB(), 0.0);
        assertEquals(0.0, fitter.getChi2(), 0.0);
        assertEquals(1.0, fitter.getQ(), 0.0);
        assertEquals(0.0, fitter.getSigdat(), 0.0);
    }
}
