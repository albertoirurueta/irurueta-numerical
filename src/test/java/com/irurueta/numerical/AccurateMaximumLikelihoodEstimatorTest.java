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
package com.irurueta.numerical;

import com.irurueta.statistics.GaussianRandomizer;
import com.irurueta.statistics.UniformRandomizer;
import org.junit.jupiter.api.Test;

import java.util.Random;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertFalse;
import static org.junit.jupiter.api.Assertions.assertNotNull;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;

/**
 * Unit tests for {@link AccurateMaximumLikelihoodEstimator}.
 */
class AccurateMaximumLikelihoodEstimatorTest {

    /**
     * Number of samples of the generated input data.
     */
    private static final int NUMBER_OF_SAMPLES = 100000;

    /**
     * Minimum random mean of the input data.
     */
    private static final double MIN_MEAN = 1.0;

    /**
     * Maximum random mean of the input data.
     */
    private static final double MAX_MEAN = 10.0;

    /**
     * Minimum random standard deviation of the input data.
     */
    private static final double MIN_STD = 1.0;

    /**
     * Maximum random standard deviation of the input data.
     */
    private static final double MAX_STD = 5.0;

    /**
     * Minimum random Gaussian sigma.
     */
    private static final double MIN_GAUSSIAN_SIGMA = 0.5;

    /**
     * Maximum random Gaussian sigma.
     */
    private static final double MAX_GAUSSIAN_SIGMA = 2.0;

    /**
     * Relative error allowed in the estimated mean.
     */
    private static final double RELATIVE_ERROR = 0.2;

    /**
     * Minimum value used when setting a min/max range.
     */
    private static final double MIN_VALUE = -1.0;

    /**
     * Maximum value used when setting a min/max range.
     */
    private static final double MAX_VALUE = 1.0;

    /**
     * Length of the input data used when its content is irrelevant.
     */
    private static final int INPUT_LENGTH = 10;

    /**
     * Seed of the random generators used by these tests, so that they are reproducible.
     */
    private static final long SEED = 1_158_618_725L;

    /**
     * Checks that all constructors create estimators with the expected configuration.
     *
     * @throws NotAvailableException if an error occurs.
     */
    @Test
    void constructor_whenVariousArguments_createsConfiguredEstimator() throws NotAvailableException {

        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var mean = randomizer.nextDouble(MIN_MEAN, MAX_MEAN);
        final var standardDeviation = randomizer.nextDouble(MIN_STD, MAX_STD);
        final var gaussianSigma = randomizer.nextDouble(MIN_GAUSSIAN_SIGMA, MAX_GAUSSIAN_SIGMA);

        final var inputData = new double[NUMBER_OF_SAMPLES];

        // initialize input data with gaussian data
        final var gaussianRandomizer = new GaussianRandomizer(new Random(SEED + 1), mean, standardDeviation);
        var minValue = Double.MAX_VALUE;
        var maxValue = -Double.MAX_VALUE;
        for (var i = 0; i < NUMBER_OF_SAMPLES; i++) {
            inputData[i] = gaussianRandomizer.nextDouble();
            if (inputData[i] < minValue) {
                minValue = inputData[i];
            }
            if (inputData[i] > maxValue) {
                maxValue = inputData[i];
            }
        }

        final var useHistogramInitialSolution = randomizer.nextBoolean();

        // instantiate with empty constructor
        var estimator = new AccurateMaximumLikelihoodEstimator();
        assertNotNull(estimator);

        assertEquals(MaximumLikelihoodEstimatorMethod.ACCURATE_MAXIMUM_LIKELIHOOD_ESTIMATOR, estimator.getMethod());
        assertEquals(AccurateMaximumLikelihoodEstimator.DEFAULT_GAUSSIAN_SIGMA, estimator.getGaussianSigma(),
                0.0);
        assertEquals(AccurateMaximumLikelihoodEstimator.DEFAULT_USE_HISTOGRAM_INITIAL_SOLUTION,
                estimator.isHistogramInitialSolutionUsed());
        assertThrows(NotAvailableException.class, estimator::getMinValue);
        assertThrows(NotAvailableException.class, estimator::getMaxValue);
        assertFalse(estimator.areMinMaxValuesAvailable());
        assertFalse(estimator.isLocked());
        assertThrows(NotAvailableException.class, estimator::getInputData);
        assertFalse(estimator.isInputDataAvailable());
        assertFalse(estimator.isReady());
        assertThrows(NotReadyException.class, estimator::estimate);

        // Instantiate with gaussian sigma and use histogram initial solution
        estimator = new AccurateMaximumLikelihoodEstimator(gaussianSigma, useHistogramInitialSolution);

        assertEquals(MaximumLikelihoodEstimatorMethod.ACCURATE_MAXIMUM_LIKELIHOOD_ESTIMATOR, estimator.getMethod());
        assertEquals(gaussianSigma, estimator.getGaussianSigma(), 0.0);
        assertEquals(estimator.isHistogramInitialSolutionUsed(), useHistogramInitialSolution);
        assertThrows(NotAvailableException.class, estimator::getMinValue);
        assertThrows(NotAvailableException.class, estimator::getMaxValue);
        assertFalse(estimator.areMinMaxValuesAvailable());
        assertFalse(estimator.isLocked());
        assertThrows(NotAvailableException.class, estimator::getInputData);
        assertFalse(estimator.isInputDataAvailable());
        assertFalse(estimator.isReady());
        assertThrows(NotReadyException.class, estimator::estimate);

        // Force IllegalArgumentException
        assertThrows(IllegalArgumentException.class, () -> new AccurateMaximumLikelihoodEstimator(0.0,
                useHistogramInitialSolution));

        // Instantiate with input data, gaussian sigma and use histogram initial
        // solution
        estimator = new AccurateMaximumLikelihoodEstimator(inputData, gaussianSigma, useHistogramInitialSolution);

        assertEquals(MaximumLikelihoodEstimatorMethod.ACCURATE_MAXIMUM_LIKELIHOOD_ESTIMATOR, estimator.getMethod());
        assertEquals(gaussianSigma, estimator.getGaussianSigma(), 0.0);
        assertEquals(useHistogramInitialSolution, estimator.isHistogramInitialSolutionUsed());
        assertThrows(NotAvailableException.class, estimator::getMinValue);
        assertThrows(NotAvailableException.class, estimator::getMaxValue);
        assertFalse(estimator.areMinMaxValuesAvailable());
        assertFalse(estimator.isLocked());
        assertEquals(inputData, estimator.getInputData());
        assertTrue(estimator.isInputDataAvailable());
        assertTrue(estimator.isReady());

        // Force IllegalArgumentException
        assertThrows(IllegalArgumentException.class, () -> new AccurateMaximumLikelihoodEstimator(inputData,
                0.0, useHistogramInitialSolution));

        // Instantiate with min, max values, input data, gaussian sigma and
        // use histogram initial solution
        estimator = new AccurateMaximumLikelihoodEstimator(minValue, maxValue, inputData, gaussianSigma,
                useHistogramInitialSolution);

        assertEquals(MaximumLikelihoodEstimatorMethod.ACCURATE_MAXIMUM_LIKELIHOOD_ESTIMATOR, estimator.getMethod());
        assertEquals(gaussianSigma, estimator.getGaussianSigma(), 0.0);
        assertEquals(estimator.isHistogramInitialSolutionUsed(), useHistogramInitialSolution);
        assertEquals(minValue, estimator.getMinValue(), 0.0);
        assertEquals(maxValue, estimator.getMaxValue(), 0.0);
        assertTrue(estimator.areMinMaxValuesAvailable());
        assertFalse(estimator.isLocked());
        assertEquals(inputData, estimator.getInputData());
        assertTrue(estimator.isInputDataAvailable());
        assertTrue(estimator.isReady());

        // Force IllegalArgumentException
        final var minValue2 = minValue;
        final var maxValue2 = maxValue;
        assertThrows(IllegalArgumentException.class, () -> new AccurateMaximumLikelihoodEstimator(maxValue2, minValue2,
                inputData, gaussianSigma, useHistogramInitialSolution));
        assertThrows(IllegalArgumentException.class, () -> new AccurateMaximumLikelihoodEstimator(minValue2, maxValue2,
                inputData, 0.0, useHistogramInitialSolution));
    }

    /**
     * Checks the estimation method.
     */
    @Test
    void getMethod_whenDefault_returnsAccurateMethod() {
        final var estimator = new AccurateMaximumLikelihoodEstimator();

        assertEquals(MaximumLikelihoodEstimatorMethod.ACCURATE_MAXIMUM_LIKELIHOOD_ESTIMATOR, estimator.getMethod());
    }

    /**
     * Checks the default Gaussian sigma.
     */
    @Test
    void getGaussianSigma_whenDefault_returnsDefaultValue() {
        final var estimator = new AccurateMaximumLikelihoodEstimator();

        assertEquals(AccurateMaximumLikelihoodEstimator.DEFAULT_GAUSSIAN_SIGMA, estimator.getGaussianSigma(), 0.0);
    }

    /**
     * Checks that a valid Gaussian sigma is set.
     *
     * @throws LockedException if an error occurs.
     */
    @Test
    void setGaussianSigma_whenValidValue_updatesValue() throws LockedException {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var gaussianSigma = randomizer.nextDouble(MIN_GAUSSIAN_SIGMA, MAX_GAUSSIAN_SIGMA);

        final var estimator = new AccurateMaximumLikelihoodEstimator();
        estimator.setGaussianSigma(gaussianSigma);

        assertEquals(gaussianSigma, estimator.getGaussianSigma(), 0.0);
    }

    /**
     * Checks that a non-positive Gaussian sigma is rejected.
     */
    @Test
    void setGaussianSigma_whenInvalidValue_throwsIllegalArgumentException() {
        final var estimator = new AccurateMaximumLikelihoodEstimator();

        assertThrows(IllegalArgumentException.class, () -> estimator.setGaussianSigma(0.0));
    }

    /**
     * Checks that the minimum value is not available by default.
     */
    @Test
    void getMinValue_whenNotSet_throwsNotAvailableException() {
        final var estimator = new AccurateMaximumLikelihoodEstimator();

        assertThrows(NotAvailableException.class, estimator::getMinValue);
    }

    /**
     * Checks that the maximum value is not available by default.
     */
    @Test
    void getMaxValue_whenNotSet_throwsNotAvailableException() {
        final var estimator = new AccurateMaximumLikelihoodEstimator();

        assertThrows(NotAvailableException.class, estimator::getMaxValue);
    }

    /**
     * Checks that min and max values are not available by default.
     */
    @Test
    void areMinMaxValuesAvailable_whenNotSet_returnsFalse() {
        final var estimator = new AccurateMaximumLikelihoodEstimator();

        assertFalse(estimator.areMinMaxValuesAvailable());
    }

    /**
     * Checks that valid min and max values are set.
     *
     * @throws LockedException if an error occurs.
     * @throws NotAvailableException if an error occurs.
     */
    @Test
    void setMinMaxValues_whenValidValues_updatesValues() throws LockedException, NotAvailableException {
        final var estimator = new AccurateMaximumLikelihoodEstimator();
        estimator.setMinMaxValues(MIN_VALUE, MAX_VALUE);

        assertEquals(MIN_VALUE, estimator.getMinValue(), 0.0);
        assertEquals(MAX_VALUE, estimator.getMaxValue(), 0.0);
        assertTrue(estimator.areMinMaxValuesAvailable());
    }

    /**
     * Checks that a range where min is greater than max is rejected.
     */
    @Test
    void setMinMaxValues_whenInvalidRange_throwsIllegalArgumentException() {
        final var estimator = new AccurateMaximumLikelihoodEstimator();

        assertThrows(IllegalArgumentException.class, () -> estimator.setMinMaxValues(MAX_VALUE, MIN_VALUE));
    }

    /**
     * Checks that a new estimator is not locked.
     */
    @Test
    void isLocked_whenDefault_returnsFalse() {
        final var estimator = new AccurateMaximumLikelihoodEstimator();

        assertFalse(estimator.isLocked());
    }

    /**
     * Checks that input data is not available by default.
     */
    @Test
    void getInputData_whenNotSet_throwsNotAvailableException() {
        final var estimator = new AccurateMaximumLikelihoodEstimator();

        assertThrows(NotAvailableException.class, estimator::getInputData);
    }

    /**
     * Checks that input data is not flagged as available by default.
     */
    @Test
    void isInputDataAvailable_whenNotSet_returnsFalse() {
        final var estimator = new AccurateMaximumLikelihoodEstimator();

        assertFalse(estimator.isInputDataAvailable());
    }

    /**
     * Checks that input data is set.
     *
     * @throws LockedException if an error occurs.
     * @throws NotAvailableException if an error occurs.
     */
    @Test
    void setInputData_whenValidData_updatesInputData() throws LockedException, NotAvailableException {
        final var inputData = new double[INPUT_LENGTH];

        final var estimator = new AccurateMaximumLikelihoodEstimator();
        estimator.setInputData(inputData);

        assertEquals(inputData, estimator.getInputData());
        assertTrue(estimator.isInputDataAvailable());
    }

    /**
     * Checks that the estimator is not ready without input data.
     */
    @Test
    void isReady_whenNoInputData_returnsFalse() {
        final var estimator = new AccurateMaximumLikelihoodEstimator();

        assertFalse(estimator.isReady());
    }

    /**
     * Checks that the estimator is ready once input data is set.
     *
     * @throws LockedException if an error occurs.
     */
    @Test
    void isReady_whenInputDataSet_returnsTrue() throws LockedException {
        final var estimator = new AccurateMaximumLikelihoodEstimator();
        estimator.setInputData(new double[INPUT_LENGTH]);

        assertTrue(estimator.isReady());
    }

    /**
     * Checks the default flag.
     */
    @Test
    void isHistogramInitialSolutionUsed_whenDefault_returnsDefaultValue() {
        final var estimator = new AccurateMaximumLikelihoodEstimator();

        assertEquals(AccurateMaximumLikelihoodEstimator.DEFAULT_USE_HISTOGRAM_INITIAL_SOLUTION,
                estimator.isHistogramInitialSolutionUsed());
    }

    /**
     * Checks that the flag can be disabled.
     *
     * @throws LockedException if an error occurs.
     */
    @Test
    void setHistogramInitialSolutionUsed_whenDisabled_updatesValue() throws LockedException {
        final var estimator = new AccurateMaximumLikelihoodEstimator();
        estimator.setHistogramInitialSolutionUsed(false);

        assertFalse(estimator.isHistogramInitialSolutionUsed());
    }

    /**
     * Checks that the flag can be enabled.
     *
     * @throws LockedException if an error occurs.
     */
    @Test
    void setHistogramInitialSolutionUsed_whenEnabled_updatesValue() throws LockedException {
        final var estimator = new AccurateMaximumLikelihoodEstimator();
        estimator.setHistogramInitialSolutionUsed(true);

        assertTrue(estimator.isHistogramInitialSolutionUsed());
    }

    /**
     * Checks that the mean of Gaussian data is estimated and that estimation fails when not ready.
     *
     * @throws LockedException if an error occurs.
     * @throws NotReadyException if an error occurs.
     */
    @Test
    void estimate_whenGaussianInputData_returnsExpectedMean() throws LockedException, NotReadyException {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var mean = randomizer.nextDouble(MIN_MEAN, MAX_MEAN);
        final var standardDeviation = randomizer.nextDouble(MIN_STD, MAX_STD);

        final var inputData = new double[NUMBER_OF_SAMPLES];

        // initialize input data with gaussian data
        final var gaussianRandomizer = new GaussianRandomizer(new Random(SEED + 1), mean, standardDeviation);
        var minValue = Double.MAX_VALUE;
        var maxValue = -Double.MAX_VALUE;
        for (var i = 0; i < NUMBER_OF_SAMPLES; i++) {
            inputData[i] = gaussianRandomizer.nextDouble();
            if (inputData[i] < minValue) {
                minValue = inputData[i];
            }
            if (inputData[i] > maxValue) {
                maxValue = inputData[i];
            }
        }

        var estimator = new AccurateMaximumLikelihoodEstimator();
        estimator.setInputData(inputData);

        assertTrue(estimator.isReady());
        assertFalse(estimator.isLocked());

        final var estimatedMean = estimator.estimate();
        assertFalse(estimator.isLocked());

        assertEquals(mean, estimatedMean, RELATIVE_ERROR * estimatedMean);

        // Force NotReadyException
        estimator = new AccurateMaximumLikelihoodEstimator();
        assertFalse(estimator.isReady());
        assertThrows(NotReadyException.class, estimator::estimate);
    }
}
