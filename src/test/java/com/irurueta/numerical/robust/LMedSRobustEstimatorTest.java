/*
 * Copyright (C) 2013 Alberto Irurueta Carro (alberto@irurueta.com)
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
package com.irurueta.numerical.robust;

import com.irurueta.numerical.LockedException;
import com.irurueta.numerical.NotReadyException;
import com.irurueta.statistics.UniformRandomizer;
import org.junit.jupiter.api.Test;

import java.util.List;
import java.util.Random;

import static org.junit.jupiter.api.Assertions.*;
import static org.mockito.ArgumentMatchers.any;
import static org.mockito.ArgumentMatchers.anyFloat;
import static org.mockito.ArgumentMatchers.anyInt;
import static org.mockito.Mockito.doAnswer;
import static org.mockito.Mockito.mock;
import static org.mockito.Mockito.never;
import static org.mockito.Mockito.times;
import static org.mockito.Mockito.verify;
import static org.mockito.Mockito.when;

/**
 * Tests for {@link LMedSRobustEstimator}.
 */
class LMedSRobustEstimatorTest {

    /**
     * Seed given to the estimators under test.
     */
    private static final long ESTIMATOR_SEED = 4_321L;

    /**
     * Seed of the random generators used by these tests, so that they are reproducible.
     */
    private static final long SEED = 1_783_836_853L;

    /**
     * Minimum number of samples.
     */
    private static final int MIN_POINTS = 500;

    /**
     * Maximum number of samples.
     */
    private static final int MAX_POINTS = 1000;

    /**
     * Minimum error added to outlier samples.
     */
    private static final double MIN_ERROR = 1e-5;

    /**
     * Maximum error added to outlier samples.
     */
    private static final double MAX_ERROR = 1.0;

    /**
     * Minimum value of the maximum number of iterations.
     */
    private static final int MIN_MAX_ITERATIONS = 500;

    /**
     * Maximum value of the maximum number of iterations.
     */
    private static final int MAX_MAX_ITERATIONS = 5000;

    /**
     * Minimum random value.
     */
    private static final double MIN_RANDOM_VALUE = -10.0;

    /**
     * Maximum random value.
     */
    private static final double MAX_RANDOM_VALUE = 10.0;

    /**
     * Absolute error tolerance when comparing estimated parameters.
     */
    private static final double ABSOLUTE_ERROR = 1e-6;

    /**
     * Percentage of samples that are outliers.
     */
    private static final int PERCENTAGE_OUTLIER = 20;

    /**
     * Number of parameters of the estimated line (slope and intercept).
     */
    private static final int NUM_PARAMS = 2;

    /**
     * Number of times estimation is attempted.
     */
    private static final int TIMES = 100;

    /**
     * Valid value in the [0, 1] range, also used as an arbitrary value when checking locked setters.
     */
    private static final double HALF = 0.5;

    /**
     * Valid progress delta, also used as an arbitrary value when checking locked setters.
     */
    private static final float HALF_FLOAT = 0.5f;

    /**
     * Value below the valid range.
     */
    private static final double NEGATIVE_VALUE = -1.0;

    /**
     * Progress delta below the valid range.
     */
    private static final float NEGATIVE_FLOAT = -1.0f;

    /**
     * Value above the valid probability range, but still valid for factors.
     */
    private static final double LARGE_VALUE = 2.0;

    /**
     * Progress delta above the valid range.
     */
    private static final float LARGE_FLOAT = 2.0f;

    /**
     * Arbitrary value used when checking that setters fail while locked.
     */
    private static final double LOCKED_VALUE = 1.0;

    /**
     * Arbitrary number of iterations used when checking that setters fail while locked.
     */
    private static final int LOCKED_ITERATIONS = 1;

    /**
     * Upper bound (exclusive) of random percentages.
     */
    private static final int MAX_PERCENTAGE = 100;

    /**
     * Checks that default values are set when no arguments are provided to the constructor.
     */
    @Test
    void constructor_whenNoArguments_setsDefaultValues() {
        final var estimator = new LMedSRobustEstimator<double[]>();
        assertNull(estimator.getListener());
        assertFalse(estimator.isListenerAvailable());
        assertFalse(estimator.isLocked());
        assertEquals(RobustEstimator.DEFAULT_PROGRESS_DELTA, estimator.getProgressDelta(), 0.0);
        assertEquals(RobustEstimatorMethod.LMEDS, estimator.getMethod());
        assertFalse(estimator.isReady());
        assertEquals(LMedSRobustEstimator.DEFAULT_CONFIDENCE, estimator.getConfidence(), 0.0);
        assertEquals(LMedSRobustEstimator.DEFAULT_MAX_ITERATIONS, estimator.getMaxIterations());
        assertEquals(LMedSRobustEstimator.DEFAULT_MAX_ITERATIONS, estimator.getNIters());
        assertNull(estimator.getBestResult());
        assertNull(estimator.getInliersData());
        assertNull(estimator.getBestInliersData());
        assertEquals(LMedSRobustEstimator.DEFAULT_STOP_THRESHOLD, estimator.getStopThreshold(), 0.0);
        assertEquals(LMedSRobustEstimator.DEFAULT_INLIER_FACTOR, estimator.getInlierFactor(), 0.0);
    }

    /**
     * Checks that the listener is set when provided to the constructor.
     */
    @Test
    void constructor_whenListener_setsListener() {
        final var listener = createRandomListener();
        final var estimator = new LMedSRobustEstimator<>(listener);
        assertEquals(listener, estimator.getListener());
        assertTrue(estimator.isListenerAvailable());
        assertFalse(estimator.isLocked());
        assertEquals(RobustEstimator.DEFAULT_PROGRESS_DELTA, estimator.getProgressDelta(), 0.0);
        assertEquals(RobustEstimatorMethod.LMEDS, estimator.getMethod());
        assertEquals(estimator.isReady(), listener.isReady());
        assertTrue(estimator.isReady());
        assertEquals(LMedSRobustEstimator.DEFAULT_CONFIDENCE, estimator.getConfidence(), 0.0);
        assertEquals(LMedSRobustEstimator.DEFAULT_MAX_ITERATIONS, estimator.getMaxIterations());
        assertEquals(LMedSRobustEstimator.DEFAULT_MAX_ITERATIONS, estimator.getNIters());
        assertNull(estimator.getBestResult());
        assertNull(estimator.getInliersData());
        assertNull(estimator.getBestInliersData());
        assertEquals(LMedSRobustEstimator.DEFAULT_STOP_THRESHOLD, estimator.getStopThreshold(), 0.0);
        assertEquals(LMedSRobustEstimator.DEFAULT_INLIER_FACTOR, estimator.getInlierFactor(), 0.0);
    }

    /**
     * Checks that no listener is available by default.
     */
    @Test
    void getListener_whenDefault_returnsNullAndIsNotReady() {
        final var estimator = new LMedSRobustEstimator<double[]>();

        assertNull(estimator.getListener());
        assertFalse(estimator.isListenerAvailable());
        assertFalse(estimator.isReady());
    }

    /**
     * Checks that the listener is updated and the estimator becomes ready.
     */
    @Test
    void setListener_whenListener_updatesListenerAndIsReady() throws LockedException {
        final var estimator = new LMedSRobustEstimator<double[]>();
        final var listener = createRandomListener();

        estimator.setListener(listener);

        assertEquals(listener, estimator.getListener());
        assertTrue(estimator.isListenerAvailable());
        assertTrue(estimator.isReady());
    }

    /**
     * Checks that the default progress delta is returned by default.
     */
    @Test
    void getProgressDelta_whenDefault_returnsDefaultValue() {
        final var estimator = new LMedSRobustEstimator<double[]>();

        assertEquals(RobustEstimator.DEFAULT_PROGRESS_DELTA, estimator.getProgressDelta(), 0.0);
    }

    /**
     * Checks that the progress delta is updated when a valid value is provided.
     */
    @Test
    void setProgressDelta_whenValidValue_updatesValue() throws LockedException {
        final var estimator = new LMedSRobustEstimator<double[]>();
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var progressDelta = randomizer.nextFloat(0.0f, 1.0f);
        estimator.setProgressDelta(progressDelta);

        assertEquals(progressDelta, estimator.getProgressDelta(), 0.0);
    }

    /**
     * Checks that an invalid progress delta is rejected.
     */
    @Test
    void setProgressDelta_whenInvalidValue_throwsIllegalArgumentException() {
        final var estimator = new LMedSRobustEstimator<double[]>();

        assertThrows(IllegalArgumentException.class, () -> estimator.setProgressDelta(NEGATIVE_FLOAT));
        assertThrows(IllegalArgumentException.class, () -> estimator.setProgressDelta(LARGE_FLOAT));
    }

    /**
     * Checks that the default confidence is returned by default.
     */
    @Test
    void getConfidence_whenDefault_returnsDefaultValue() {
        final var estimator = new LMedSRobustEstimator<double[]>();

        assertEquals(LMedSRobustEstimator.DEFAULT_CONFIDENCE, estimator.getConfidence(), 0.0);
    }

    /**
     * Checks that the confidence is updated when a valid value is provided.
     */
    @Test
    void setConfidence_whenValidValue_updatesValue() throws LockedException {
        final var estimator = new LMedSRobustEstimator<double[]>();
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var confidence = randomizer.nextDouble(0.0, 1.0);
        estimator.setConfidence(confidence);

        assertEquals(confidence, estimator.getConfidence(), 0.0);
    }

    /**
     * Checks that an invalid confidence is rejected.
     */
    @Test
    void setConfidence_whenInvalidValue_throwsIllegalArgumentException() {
        final var estimator = new LMedSRobustEstimator<double[]>();

        assertThrows(IllegalArgumentException.class, () -> estimator.setConfidence(NEGATIVE_VALUE));
        assertThrows(IllegalArgumentException.class, () -> estimator.setConfidence(LARGE_VALUE));
    }

    /**
     * Checks that the default maximum number of iterations is returned by default.
     */
    @Test
    void getMaxIterations_whenDefault_returnsDefaultValue() {
        final var estimator = new LMedSRobustEstimator<double[]>();

        assertEquals(LMedSRobustEstimator.DEFAULT_MAX_ITERATIONS, estimator.getMaxIterations());
    }

    /**
     * Checks that the maximum number of iterations is updated when a valid value is provided.
     */
    @Test
    void setMaxIterations_whenValidValue_updatesValue() throws LockedException {
        final var estimator = new LMedSRobustEstimator<double[]>();
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var maxIterations = randomizer.nextInt(MIN_MAX_ITERATIONS, MAX_MAX_ITERATIONS);
        estimator.setMaxIterations(maxIterations);

        assertEquals(maxIterations, estimator.getMaxIterations());
    }

    /**
     * Checks that an invalid maximum number of iterations is rejected.
     */
    @Test
    void setMaxIterations_whenInvalidValue_throwsIllegalArgumentException() {
        final var estimator = new LMedSRobustEstimator<double[]>();

        assertThrows(IllegalArgumentException.class, () -> estimator.setMaxIterations(0));
    }

    /**
     * Checks that the default stop threshold is returned by default.
     */
    @Test
    void getStopThreshold_whenDefault_returnsDefaultValue() {
        final var estimator = new LMedSRobustEstimator<double[]>();

        assertEquals(LMedSRobustEstimator.DEFAULT_STOP_THRESHOLD, estimator.getStopThreshold(), 0.0);
    }

    /**
     * Checks that the stop threshold is updated when a valid value is provided.
     */
    @Test
    void setStopThreshold_whenValidValue_updatesValue() throws LockedException {
        final var estimator = new LMedSRobustEstimator<double[]>();
        estimator.setStopThreshold(LARGE_VALUE);

        assertEquals(LARGE_VALUE, estimator.getStopThreshold(), 0.0);
    }

    /**
     * Checks that an invalid stop threshold is rejected.
     */
    @Test
    void setStopThreshold_whenInvalidValue_throwsIllegalArgumentException() {
        final var estimator = new LMedSRobustEstimator<double[]>();

        assertThrows(IllegalArgumentException.class, () -> estimator.setStopThreshold(NEGATIVE_VALUE));
    }

    /**
     * Checks that the default inlier factor is returned by default.
     */
    @Test
    void getInlierFactor_whenDefault_returnsDefaultValue() {
        final var estimator = new LMedSRobustEstimator<double[]>();

        assertEquals(LMedSRobustEstimator.DEFAULT_INLIER_FACTOR, estimator.getInlierFactor(), 0.0);
    }

    /**
     * Checks that the inlier factor is updated when a valid value is provided.
     */
    @Test
    void setInlierFactor_whenValidValue_updatesValue() throws LockedException {
        final var estimator = new LMedSRobustEstimator<double[]>();
        estimator.setInlierFactor(LARGE_VALUE);

        assertEquals(LARGE_VALUE, estimator.getInlierFactor(), 0.0);
    }

    /**
     * Checks that an invalid inlier factor is rejected.
     */
    @Test
    void setInlierFactor_whenInvalidValue_throwsIllegalArgumentException() {
        final var estimator = new LMedSRobustEstimator<double[]>();

        assertThrows(IllegalArgumentException.class, () -> estimator.setInlierFactor(0.0));
    }

    /**
     * Checks that estimation fails when the estimator is not ready.
     */
    @Test
    void estimate_whenNotReady_throwsNotReadyException() {
        final var estimator = new LMedSRobustEstimator<double[]>();

        assertThrows(NotReadyException.class, estimator::estimate);
    }

    /**
     * Checks that parameters and inliers data are estimated.
     */
    @Test
    void estimate_whenReady_returnsEstimatedParamsAndInliersData()
            throws LockedException, NotReadyException, RobustEstimatorException {
        for (var i = 0; i < TIMES; i++) {
            final var samples = createSamples(randomNumSamples(), PERCENTAGE_OUTLIER);
            final var listener = createListener(samples);
            final var estimator = new LMedSRobustEstimator<double[]>();

            estimator.setListener(listener);
            verify(listener, never()).onEstimateStart(any());
            verify(listener, never()).onEstimateEnd(any());
            assertFalse(estimator.isLocked());

            final var params = estimator.estimate();

            assertNotNull(estimator.getBestResult());
            assertNotNull(estimator.getBestInliersData());

            assertFalse(estimator.isLocked());
            verify(listener, times(1)).onEstimateStart(estimator);
            verify(listener, times(1)).onEstimateEnd(estimator);

            assertEquals(params.length, samples.params().length);
            assertEquals(NUM_PARAMS, params.length);

            assertArrayEquals(params, samples.params(), ABSOLUTE_ERROR);

            final var inliersData = estimator.getBestInliersData();
            assertNotNull(inliersData);
            assertSame(inliersData, estimator.getInliersData());
            assertTrue(inliersData.getNumInliers() > 0);
            assertNotNull(inliersData.getInliers());
            assertNotNull(inliersData.getResiduals());
        }
    }

    /**
     * Checks that two estimators with the same seed return the same result.
     */
    @Test
    void estimate_whenSameSeed_returnsSameResult()
            throws LockedException, NotReadyException, RobustEstimatorException {
        final var samples = createSamples(randomNumSamples(), PERCENTAGE_OUTLIER);

        final var estimator1 = createSeededEstimator(samples);
        final var estimator2 = createSeededEstimator(samples);

        final var params1 = estimator1.estimate();
        final var params2 = estimator2.estimate();

        assertArrayEquals(params1, params2, 0.0);
        assertSameInliersData(estimator1, estimator2);
        assertEquals(estimator1.getNIters(), estimator2.getNIters());
    }

    /**
     * Checks that a seeded estimator returns the same result when it is used twice.
     */
    @Test
    void estimate_whenCalledTwiceWithSeed_returnsSameResult()
            throws LockedException, NotReadyException, RobustEstimatorException {
        final var samples = createSamples(randomNumSamples(), PERCENTAGE_OUTLIER);
        final var estimator = createSeededEstimator(samples);

        final var params1 = estimator.estimate();
        final var inliers1 = estimator.getInliersData();
        final var nIters1 = estimator.getNIters();
        // the listener checks that progress never decreases, so a fresh one is used for the second run
        estimator.setListener(createListener(samples));
        final var params2 = estimator.estimate();

        assertArrayEquals(params1, params2, 0.0);
        assertEquals(inliers1.getInliers(), estimator.getInliersData().getInliers());
        assertArrayEquals(inliers1.getResiduals(), estimator.getInliersData().getResiduals(), 0.0);
        assertEquals(nIters1, estimator.getNIters());
    }

    /**
     * Checks that a listener returning negative residuals gives the same result as one returning positive residuals,
     * and that outliers are still rejected.
     */
    @Test
    void estimate_whenNegativeResiduals_returnsSameResultAsPositiveResiduals()
            throws LockedException, NotReadyException, RobustEstimatorException {
        final var samples = createSamples(randomNumSamples(), PERCENTAGE_OUTLIER);
        final var estimator1 = createSeededEstimator(samples);
        final var estimator2 = createSeededEstimator(samples);
        final var listener = createListener(samples);
        // doAnswer, because when(...) would call the answer already stubbed with null arguments
        doAnswer((final var invocation) -> -computeResidual(samples,
                invocation.getArgument(0), invocation.getArgument(1)))
                .when(listener).computeResidual(any(), anyInt());
        estimator2.setListener(listener);

        final var params1 = estimator1.estimate();
        final var params2 = estimator2.estimate();

        assertArrayEquals(params1, params2, 0.0);
        assertSameInliersData(estimator1, estimator2);
        assertEquals(estimator1.getNIters(), estimator2.getNIters());
        // outliers are still rejected
        assertTrue(estimator2.getInliersData().getNumInliers() < samples.numSamples());
    }

    /**
     * Creates an estimator with a seed that keeps inliers and residuals.
     *
     * @param samples synthetic samples used by the listener.
     * @return seeded estimator.
     * @throws LockedException if the estimator is locked.
     */
    private static LMedSRobustEstimator<double[]> createSeededEstimator(final Samples samples)
            throws LockedException {
        final var estimator = new LMedSRobustEstimator<double[]>(createListener(samples));
        estimator.setSeed(ESTIMATOR_SEED);
        return estimator;
    }

    /**
     * Asserts that two estimators have equal inliers data.
     *
     * @param estimator1 first estimator.
     * @param estimator2 second estimator.
     */
    private static void assertSameInliersData(final LMedSRobustEstimator<double[]> estimator1,
            final LMedSRobustEstimator<double[]> estimator2) {
        final var inliers1 = estimator1.getInliersData();
        final var inliers2 = estimator2.getInliersData();
        assertEquals(inliers1.getInliers(), inliers2.getInliers());
        assertArrayEquals(inliers1.getResiduals(), inliers2.getResiduals(), 0.0);
    }

    /**
     * Creates a mocked listener estimating a line, which checks that the estimator is locked while it notifies.
     *
     * @param samples synthetic samples used by the listener.
     * @return mocked listener.
     */
    @SuppressWarnings("unchecked")
    private static LMedSRobustEstimatorListener<double[]> createListener(final Samples samples) {
        final LMedSRobustEstimatorListener<double[]> listener = mock(LMedSRobustEstimatorListener.class);
        when(listener.getTotalSamples()).thenReturn(samples.numSamples());
        when(listener.getSubsetSize()).thenReturn(NUM_PARAMS);
        when(listener.isReady()).thenReturn(true);
        when(listener.computeResidual(any(), anyInt())).thenAnswer(
                (final var invocation) -> computeResidual(samples,
                    invocation.getArgument(0), invocation.getArgument(1)));
        doAnswer((final var invocation) -> {
            estimatePreliminarSolutions(samples, invocation.getArgument(0), invocation.getArgument(1));
            return null;
        }).when(listener).estimatePreliminarSolutions(any(), any());
        doAnswer((final var invocation) -> {
            checkLocked(invocation.getArgument(0), listener);
            return null;
        }).when(listener).onEstimateStart(any());
        doAnswer((final var invocation) -> {
            checkLocked(invocation.getArgument(0), listener);
            return null;
        }).when(listener).onEstimateEnd(any());
        doAnswer((final var invocation) -> {
            final LMedSRobustEstimator<double[]> estimator = invocation.getArgument(0);
            checkLocked(estimator, listener);
            assertTrue((int) invocation.getArgument(1) > 0);
            assertTrue(estimator.getNIters() >= 0);
            assertNotNull(estimator.getBestResult());
            assertNotNull(estimator.getBestInliersData());
            return null;
        }).when(listener).onEstimateNextIteration(any(), anyInt());
        final var previousProgress = new float[1];
        doAnswer((final var invocation) -> {
            checkLocked(invocation.getArgument(0), listener);
            final var progress = (float) invocation.getArgument(1);
            assertTrue(progress >= 0.0f);
            assertTrue(progress <= 1.0f);
            assertTrue(progress >= previousProgress[0]);
            previousProgress[0] = progress;
            return null;
        }).when(listener).onEstimateProgressChange(any(), anyFloat());
        return listener;
    }

    /**
     * Creates a mocked listener with random synthetic samples.
     *
     * @return mocked listener.
     */
    private static LMedSRobustEstimatorListener<double[]> createRandomListener() {
        final var samples = createSamples(randomNumSamples(), PERCENTAGE_OUTLIER);
        return createListener(samples);
    }

    /**
     * Creates synthetic samples of a random line.
     *
     * @param numSamples number of samples.
     * @param percentageOutliers percentage of outliers.
     * @return synthetic samples.
     */
    private static Samples createSamples(final int numSamples, final int percentageOutliers) {
        final var params = computeParams();
        final var xs = new double[numSamples];
        final var ys = new double[numSamples];
        computeSamples(params, numSamples, percentageOutliers, ys, xs);
        return new Samples(params, xs, ys, numSamples);
    }

    /**
     * Gets a random number of samples.
     *
     * @return number of samples.
     */
    private static int randomNumSamples() {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        return randomizer.nextInt(MIN_POINTS, MAX_POINTS);
    }

    /**
     * Estimates the line passing through two samples.
     *
     * Only two samples x and y are required to determine a and b, since:
     * y1 = a * x1 + b, y2 = a * x2 + b, so a = (y2 - y1) / (x2 - x1) and b = y1 - a * x1.
     *
     * @param samples synthetic samples.
     * @param samplesIndices indices of the samples used for the estimation.
     * @param solutions list where the solution is added.
     */
    private static void estimatePreliminarSolutions(final Samples samples, final int[] samplesIndices,
                                                    final List<double[]> solutions) {
        if (samplesIndices.length != NUM_PARAMS) {
            throw new IllegalArgumentException();
        }
        final var index1 = samplesIndices[0];
        final var index2 = samplesIndices[1];

        final var y1 = samples.ys()[index1];
        final var y2 = samples.ys()[index2];
        final var x1 = samples.xs()[index1];
        final var x2 = samples.xs()[index2];

        final var a = (y2 - y1) / (x2 - x1);
        final var b = y1 - a * x1;

        final var solution = new double[NUM_PARAMS];
        solution[0] = a;
        solution[1] = b;

        solutions.add(solution);
    }

    /**
     * Computes the residual of a sample for the current estimation.
     *
     * @param samples synthetic samples.
     * @param currentEstimation current estimation of the line parameters.
     * @param i sample index.
     * @return residual.
     */
    private static double computeResidual(final Samples samples, final double[] currentEstimation, final int i) {
        final var a = currentEstimation[0];
        final var b = currentEstimation[1];

        final var estimatedY = a * samples.xs()[i] + b;
        final var y = samples.ys()[i];

        return Math.abs(estimatedY - y);
    }

    /**
     * Checks that the estimator is locked and cannot be modified.
     *
     * @param estimator estimator being checked.
     * @param listener listener of the estimator.
     */
    private static void checkLocked(final LMedSRobustEstimator<double[]> estimator,
            final LMedSRobustEstimatorListener<double[]> listener) {
        assertTrue(estimator.isLocked());
        // test that estimator cannot be modified while locked
        assertThrows(LockedException.class, () -> estimator.setConfidence(HALF));
        assertThrows(LockedException.class, () -> estimator.setListener(listener));
        assertThrows(LockedException.class, () -> estimator.setMaxIterations(LOCKED_ITERATIONS));
        assertThrows(LockedException.class, () -> estimator.setProgressDelta(HALF_FLOAT));
        assertThrows(LockedException.class, () -> estimator.setStopThreshold(LOCKED_VALUE));
        assertThrows(LockedException.class, () -> estimator.setInlierFactor(LOCKED_VALUE));
    }

    /**
     * Computes random parameters a and b of the equation y = a * x + b.
     *
     * @return random parameters.
     */
    private static double[] computeParams() {
        // we will estimate parameters a and b for equation y = a*x + b
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var params = new double[NUM_PARAMS];
        // a parameter
        params[0] = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
        // b parameter
        params[1] = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
        return params;
    }

    /**
     * Computes samples of a line, adding errors to outliers.
     *
     * @param params line parameters.
     * @param numSamples number of samples.
     * @param percentageOutliers percentage of outliers.
     * @param ys array where y values are stored.
     * @param xs array where x values are stored.
     */
    private static void computeSamples(final double[] params, final int numSamples, final int percentageOutliers,
                                       final double[] ys, final double[] xs) {

        final var randomizer = new UniformRandomizer(new Random(SEED));
        for (var i = 0; i < numSamples; i++) {
            // compute x values
            xs[i] = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
            // compute exact y values
            ys[i] = params[0] * xs[i] + params[1];
            if (randomizer.nextInt(0, MAX_PERCENTAGE) < percentageOutliers) {
                // is outlier, so we add a certain amount of error
                final var error = randomizer.nextDouble(MIN_ERROR, MAX_ERROR);
                ys[i] += error;
            }
        }
    }

    /**
     * Synthetic samples of a line y = a * x + b.
     *
     * @param params line parameters.
     * @param xs x values.
     * @param ys y values.
     * @param numSamples number of samples.
     */
    private record Samples(double[] params, double[] xs, double[] ys, int numSamples) {
    }
}
