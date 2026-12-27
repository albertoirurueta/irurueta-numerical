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
 * Tests for {@link PROSACRobustEstimator}.
 */
class PROSACRobustEstimatorTest {

    /**
     * Seed given to the estimators under test.
     */
    private static final long ESTIMATOR_SEED = 4_321L;

    /**
     * Seed of the random generators used by these tests, so that they are reproducible.
     */
    private static final long SEED = 8_735_650_960L;

    /**
     * Minimum number of samples.
     */
    private static final int MIN_POINTS = 500;

    /**
     * Maximum number of samples.
     */
    private static final int MAX_POINTS = 1000;

    /**
     * Threshold used to determine inliers.
     */
    private static final double THRESHOLD = 1e-6;

    /**
     * Minimum error added to outlier samples.
     */
    private static final double MIN_ERROR = 1e-5;

    /**
     * Maximum error added to outlier samples.
     */
    private static final double MAX_ERROR = 1.0;

    /**
     * Minimum error added to quality scores, so they are not totally related to sample error.
     */
    private static final double MIN_SCORE_ERROR = -0.3;

    /**
     * Maximum error added to quality scores, so they are not totally related to sample error.
     */
    private static final double MAX_SCORE_ERROR = 0.3;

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
        final var estimator = new PROSACRobustEstimator<double[]>();
        assertNull(estimator.getListener());
        assertFalse(estimator.isListenerAvailable());
        assertFalse(estimator.isLocked());
        assertEquals(RobustEstimator.DEFAULT_PROGRESS_DELTA, estimator.getProgressDelta(), 0.0);
        assertEquals(RobustEstimatorMethod.PROSAC, estimator.getMethod());
        assertFalse(estimator.isReady());
        assertEquals(PROSACRobustEstimator.DEFAULT_CONFIDENCE, estimator.getConfidence(), 0.0);
        assertEquals(PROSACRobustEstimator.DEFAULT_MAX_ITERATIONS, estimator.getMaxIterations());
        assertEquals(PROSACRobustEstimator.DEFAULT_MAX_ITERATIONS, estimator.getNIters());
        assertNull(estimator.getBestResult());
        assertEquals(PROSACRobustEstimator.DEFAULT_MAX_OUTLIERS_PROPORTION, estimator.getMaxOutliersProportion(),
                0.0);
        assertEquals(PROSACRobustEstimator.DEFAULT_ETA0, estimator.getEta0(), 0.0);
        assertEquals(PROSACRobustEstimator.DEFAULT_BETA, estimator.getBeta(), 0.0);
        assertNull(estimator.getInliersData());
        assertNull(estimator.getBestInliersData());
        assertEquals(PROSACRobustEstimator.DEFAULT_COMPUTE_AND_KEEP_INLIERS,
                estimator.isComputeAndKeepInliersEnabled());
        assertEquals(PROSACRobustEstimator.DEFAULT_COMPUTE_AND_KEEP_RESIDUALS,
                estimator.isComputeAndKeepResidualsEnabled());
    }

    /**
     * Checks that the listener is set when provided to the constructor.
     */
    @Test
    void constructor_whenListener_setsListener() {
        final var listener = createRandomListener();
        final var estimator = new PROSACRobustEstimator<>(listener);
        assertEquals(listener, estimator.getListener());
        assertTrue(estimator.isListenerAvailable());
        assertFalse(estimator.isLocked());
        assertEquals(RobustEstimator.DEFAULT_PROGRESS_DELTA, estimator.getProgressDelta(), 0.0);
        assertEquals(RobustEstimatorMethod.PROSAC, estimator.getMethod());
        assertTrue(estimator.isReady());
        assertEquals(PROSACRobustEstimator.DEFAULT_CONFIDENCE, estimator.getConfidence(), 0.0);
        assertEquals(PROSACRobustEstimator.DEFAULT_MAX_ITERATIONS, estimator.getMaxIterations());
        assertEquals(PROSACRobustEstimator.DEFAULT_MAX_ITERATIONS, estimator.getNIters());
        assertNull(estimator.getBestResult());
        assertEquals(PROSACRobustEstimator.DEFAULT_MAX_OUTLIERS_PROPORTION, estimator.getMaxOutliersProportion(),
                0.0);
        assertEquals(PROSACRobustEstimator.DEFAULT_ETA0, estimator.getEta0(), 0.0);
        assertEquals(PROSACRobustEstimator.DEFAULT_BETA, estimator.getBeta(), 0.0);
        assertNull(estimator.getInliersData());
        assertNull(estimator.getBestInliersData());
        assertEquals(PROSACRobustEstimator.DEFAULT_COMPUTE_AND_KEEP_INLIERS,
                estimator.isComputeAndKeepInliersEnabled());
        assertEquals(PROSACRobustEstimator.DEFAULT_COMPUTE_AND_KEEP_RESIDUALS,
                estimator.isComputeAndKeepResidualsEnabled());
    }

    /**
     * Checks that no listener is available by default.
     */
    @Test
    void getListener_whenDefault_returnsNullAndIsNotReady() {
        final var estimator = new PROSACRobustEstimator<double[]>();

        assertNull(estimator.getListener());
        assertFalse(estimator.isListenerAvailable());
        assertFalse(estimator.isReady());
    }

    /**
     * Checks that the listener is updated and the estimator becomes ready.
     */
    @Test
    void setListener_whenListener_updatesListenerAndIsReady() throws LockedException {
        final var estimator = new PROSACRobustEstimator<double[]>();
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
        final var estimator = new PROSACRobustEstimator<double[]>();

        assertEquals(RobustEstimator.DEFAULT_PROGRESS_DELTA, estimator.getProgressDelta(), 0.0);
    }

    /**
     * Checks that the progress delta is updated when a valid value is provided.
     */
    @Test
    void setProgressDelta_whenValidValue_updatesValue() throws LockedException {
        final var estimator = new PROSACRobustEstimator<double[]>();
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
        final var estimator = new PROSACRobustEstimator<double[]>();

        assertThrows(IllegalArgumentException.class, () -> estimator.setProgressDelta(NEGATIVE_FLOAT));
        assertThrows(IllegalArgumentException.class, () -> estimator.setProgressDelta(LARGE_FLOAT));
    }

    /**
     * Checks that the default confidence is returned by default.
     */
    @Test
    void getConfidence_whenDefault_returnsDefaultValue() {
        final var estimator = new PROSACRobustEstimator<double[]>();

        assertEquals(PROSACRobustEstimator.DEFAULT_CONFIDENCE, estimator.getConfidence(), 0.0);
    }

    /**
     * Checks that the confidence is updated when a valid value is provided.
     */
    @Test
    void setConfidence_whenValidValue_updatesValue() throws LockedException {
        final var estimator = new PROSACRobustEstimator<double[]>();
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
        final var estimator = new PROSACRobustEstimator<double[]>();

        assertThrows(IllegalArgumentException.class, () -> estimator.setConfidence(NEGATIVE_VALUE));
        assertThrows(IllegalArgumentException.class, () -> estimator.setConfidence(LARGE_VALUE));
    }

    /**
     * Checks that the default maximum number of iterations is returned by default.
     */
    @Test
    void getMaxIterations_whenDefault_returnsDefaultValue() {
        final var estimator = new PROSACRobustEstimator<double[]>();

        assertEquals(PROSACRobustEstimator.DEFAULT_MAX_ITERATIONS, estimator.getMaxIterations());
    }

    /**
     * Checks that the maximum number of iterations is updated when a valid value is provided.
     */
    @Test
    void setMaxIterations_whenValidValue_updatesValue() throws LockedException {
        final var estimator = new PROSACRobustEstimator<double[]>();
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
        final var estimator = new PROSACRobustEstimator<double[]>();

        assertThrows(IllegalArgumentException.class, () -> estimator.setMaxIterations(0));
    }

    /**
     * Checks that the default maximum outliers proportion is returned by default.
     */
    @Test
    void getMaxOutliersProportion_whenDefault_returnsDefaultValue() {
        final var estimator = new PROSACRobustEstimator<double[]>();

        assertEquals(PROSACRobustEstimator.DEFAULT_MAX_OUTLIERS_PROPORTION, estimator.getMaxOutliersProportion(), 0.0);
    }

    /**
     * Checks that the maximum outliers proportion is updated when a valid value is provided.
     */
    @Test
    void setMaxOutliersProportion_whenValidValue_updatesValue() throws LockedException {
        final var estimator = new PROSACRobustEstimator<double[]>();
        estimator.setMaxOutliersProportion(HALF);

        assertEquals(HALF, estimator.getMaxOutliersProportion(), 0.0);
    }

    /**
     * Checks that an invalid maximum outliers proportion is rejected.
     */
    @Test
    void setMaxOutliersProportion_whenInvalidValue_throwsIllegalArgumentException() {
        final var estimator = new PROSACRobustEstimator<double[]>();

        assertThrows(IllegalArgumentException.class, () -> estimator.setMaxOutliersProportion(NEGATIVE_VALUE));
        assertThrows(IllegalArgumentException.class, () -> estimator.setMaxOutliersProportion(LARGE_VALUE));
    }

    /**
     * Checks that the default eta0 is returned by default.
     */
    @Test
    void getEta0_whenDefault_returnsDefaultValue() {
        final var estimator = new PROSACRobustEstimator<double[]>();

        assertEquals(PROSACRobustEstimator.DEFAULT_ETA0, estimator.getEta0(), 0.0);
    }

    /**
     * Checks that the eta0 is updated when a valid value is provided.
     */
    @Test
    void setEta0_whenValidValue_updatesValue() throws LockedException {
        final var estimator = new PROSACRobustEstimator<double[]>();
        estimator.setEta0(HALF);

        assertEquals(HALF, estimator.getEta0(), 0.0);
    }

    /**
     * Checks that an invalid eta0 is rejected.
     */
    @Test
    void setEta0_whenInvalidValue_throwsIllegalArgumentException() {
        final var estimator = new PROSACRobustEstimator<double[]>();

        assertThrows(IllegalArgumentException.class, () -> estimator.setEta0(NEGATIVE_VALUE));
        assertThrows(IllegalArgumentException.class, () -> estimator.setEta0(LARGE_VALUE));
    }

    /**
     * Checks that the default beta is returned by default.
     */
    @Test
    void getBeta_whenDefault_returnsDefaultValue() {
        final var estimator = new PROSACRobustEstimator<double[]>();

        assertEquals(PROSACRobustEstimator.DEFAULT_BETA, estimator.getBeta(), 0.0);
    }

    /**
     * Checks that the beta is updated when a valid value is provided.
     */
    @Test
    void setBeta_whenValidValue_updatesValue() throws LockedException {
        final var estimator = new PROSACRobustEstimator<double[]>();
        estimator.setBeta(HALF);

        assertEquals(HALF, estimator.getBeta(), 0.0);
    }

    /**
     * Checks that an invalid beta is rejected.
     */
    @Test
    void setBeta_whenInvalidValue_throwsIllegalArgumentException() {
        final var estimator = new PROSACRobustEstimator<double[]>();

        assertThrows(IllegalArgumentException.class, () -> estimator.setBeta(NEGATIVE_VALUE));
        assertThrows(IllegalArgumentException.class, () -> estimator.setBeta(LARGE_VALUE));
    }

    /**
     * Checks that computing and keeping inliers is disabled by default.
     */
    @Test
    void isComputeAndKeepInliersEnabled_whenDefault_returnsFalse() {
        final var estimator = new PROSACRobustEstimator<double[]>();

        assertFalse(estimator.isComputeAndKeepInliersEnabled());
    }

    /**
     * Checks that computing and keeping inliers can be enabled.
     */
    @Test
    void setComputeAndKeepInliersEnabled_whenEnabled_updatesValue() throws LockedException {
        final var estimator = new PROSACRobustEstimator<double[]>();

        estimator.setComputeAndKeepInliersEnabled(true);

        assertTrue(estimator.isComputeAndKeepInliersEnabled());
    }

    /**
     * Checks that computing and keeping residuals is disabled by default.
     */
    @Test
    void isComputeAndKeepResidualsEnabled_whenDefault_returnsFalse() {
        final var estimator = new PROSACRobustEstimator<double[]>();

        assertFalse(estimator.isComputeAndKeepResidualsEnabled());
    }

    /**
     * Checks that computing and keeping residuals can be enabled.
     */
    @Test
    void setComputeAndKeepResidualsEnabled_whenEnabled_updatesValue() throws LockedException {
        final var estimator = new PROSACRobustEstimator<double[]>();

        estimator.setComputeAndKeepResidualsEnabled(true);

        assertTrue(estimator.isComputeAndKeepResidualsEnabled());
    }

    /**
     * Checks that estimation fails when the estimator is not ready.
     */
    @Test
    void estimate_whenNotReady_throwsNotReadyException() {
        final var estimator = new PROSACRobustEstimator<double[]>();

        assertThrows(NotReadyException.class, estimator::estimate);
    }

    /**
     * Checks that parameters are estimated when inliers and residuals are not kept.
     */
    @Test
    void estimate_whenReadyAndInliersNotKept_returnsEstimatedParams()
            throws LockedException, NotReadyException, RobustEstimatorException {
        for (var i = 0; i < TIMES; i++) {
            final var samples = createSamples(randomNumSamples(), PERCENTAGE_OUTLIER);
            final var listener = createListener(samples, THRESHOLD);
            final var estimator = new PROSACRobustEstimator<double[]>();

            estimator.setComputeAndKeepInliersEnabled(false);
            estimator.setComputeAndKeepResidualsEnabled(false);

            estimator.setListener(listener);
            verify(listener, never()).onEstimateStart(any());
            verify(listener, never()).onEstimateEnd(any());
            assertFalse(estimator.isLocked());

            final var params = estimator.estimate();

            assertFalse(estimator.isLocked());
            verify(listener, times(1)).onEstimateStart(estimator);
            verify(listener, times(1)).onEstimateEnd(estimator);

            assertEquals(params.length, samples.params().length);
            assertEquals(NUM_PARAMS, params.length);

            assertArrayEquals(params, samples.params(), ABSOLUTE_ERROR);

            assertNull(estimator.getBestInliersData());
            assertNull(estimator.getInliersData());
        }
    }

    /**
     * Checks that parameters and inliers data are estimated when inliers and residuals are kept.
     */
    @Test
    void estimate_whenReadyAndInliersKept_returnsEstimatedParamsAndInliersData()
            throws LockedException, NotReadyException, RobustEstimatorException {
        for (var i = 0; i < TIMES; i++) {
            final var samples = createSamples(randomNumSamples(), PERCENTAGE_OUTLIER);
            final var listener = createListener(samples, THRESHOLD);
            final var estimator = new PROSACRobustEstimator<double[]>();

            estimator.setComputeAndKeepInliersEnabled(true);
            estimator.setComputeAndKeepResidualsEnabled(true);

            estimator.setListener(listener);
            verify(listener, never()).onEstimateStart(any());
            verify(listener, never()).onEstimateEnd(any());
            assertFalse(estimator.isLocked());

            final var params = estimator.estimate();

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
        estimator.setListener(createListener(samples, THRESHOLD));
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
        final var listener = createListener(samples, THRESHOLD);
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
    private static PROSACRobustEstimator<double[]> createSeededEstimator(final Samples samples)
            throws LockedException {
        final var estimator = new PROSACRobustEstimator<double[]>(createListener(samples, THRESHOLD));
        estimator.setComputeAndKeepInliersEnabled(true);
        estimator.setComputeAndKeepResidualsEnabled(true);
        estimator.setSeed(ESTIMATOR_SEED);
        return estimator;
    }

    /**
     * Asserts that two estimators have equal inliers data.
     *
     * @param estimator1 first estimator.
     * @param estimator2 second estimator.
     */
    private static void assertSameInliersData(final PROSACRobustEstimator<double[]> estimator1,
            final PROSACRobustEstimator<double[]> estimator2) {
        final var inliers1 = estimator1.getInliersData();
        final var inliers2 = estimator2.getInliersData();
        assertEquals(inliers1.getInliers(), inliers2.getInliers());
        assertArrayEquals(inliers1.getResiduals(), inliers2.getResiduals(), 0.0);
    }

    /**
     * Creates a mocked listener estimating a line, which checks that the estimator is locked while it notifies.
     *
     * @param samples synthetic samples used by the listener.
     * @param threshold threshold used to determine inliers.
     * @return mocked listener.
     */
    @SuppressWarnings("unchecked")
    private static PROSACRobustEstimatorListener<double[]> createListener(final Samples samples,
            final double threshold) {
        final PROSACRobustEstimatorListener<double[]> listener = mock(PROSACRobustEstimatorListener.class);
        when(listener.getTotalSamples()).thenReturn(samples.numSamples());
        when(listener.getSubsetSize()).thenReturn(NUM_PARAMS);
        when(listener.getThreshold()).thenReturn(threshold);
        when(listener.getQualityScores()).thenReturn(samples.qualityScores());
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
            final PROSACRobustEstimator<double[]> estimator = invocation.getArgument(0);
            checkLocked(estimator, listener);
            assertTrue((int) invocation.getArgument(1) > 0);
            assertTrue(estimator.getNIters() >= 0);
            assertNotNull(estimator.getBestResult());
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
    private static PROSACRobustEstimatorListener<double[]> createRandomListener() {
        final var samples = createSamples(randomNumSamples(), PERCENTAGE_OUTLIER);
        return createListener(samples, THRESHOLD);
    }

    /**
     * Creates synthetic samples of a random line, together with their quality scores.
     *
     * @param numSamples number of samples.
     * @param percentageOutliers percentage of outliers.
     * @return synthetic samples.
     */
    private static Samples createSamples(final int numSamples, final int percentageOutliers) {
        final var params = computeParams();
        final var xs = new double[numSamples];
        final var ys = new double[numSamples];
        final var qualityScores = new double[numSamples];
        computeSamplesAndQualityScores(params, numSamples, percentageOutliers, ys, xs, qualityScores);
        return new Samples(params, xs, ys, qualityScores, numSamples);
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
    private static void checkLocked(final PROSACRobustEstimator<double[]> estimator,
            final PROSACRobustEstimatorListener<double[]> listener) {
        assertTrue(estimator.isLocked());
        // test that estimator cannot be modified while locked
        assertThrows(LockedException.class, () -> estimator.setConfidence(HALF));
        assertThrows(LockedException.class, () -> estimator.setListener(listener));
        assertThrows(LockedException.class, () -> estimator.setMaxIterations(LOCKED_ITERATIONS));
        assertThrows(LockedException.class, () -> estimator.setProgressDelta(HALF_FLOAT));
        assertThrows(LockedException.class, () -> estimator.setMaxOutliersProportion(HALF));
        assertThrows(LockedException.class, () -> estimator.setEta0(HALF));
        assertThrows(LockedException.class, () -> estimator.setBeta(HALF));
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
     * Computes samples of a line, adding errors to outliers, and their quality scores.
     *
     * @param params line parameters.
     * @param numSamples number of samples.
     * @param percentageOutliers percentage of outliers.
     * @param ys array where y values are stored.
     * @param xs array where x values are stored.
     * @param qualityScores array where quality scores are stored.
     */
    private static void computeSamplesAndQualityScores(
            final double[] params, final int numSamples, final int percentageOutliers, final double[] ys,
            final double[] xs, final double[] qualityScores) {

        final var randomizer = new UniformRandomizer(new Random(SEED));
        for (var i = 0; i < numSamples; i++) {
            // compute x values
            xs[i] = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
            // compute exact y values
            ys[i] = params[0] * xs[i] + params[1];
            final var scoreError = randomizer.nextDouble(MIN_SCORE_ERROR, MAX_SCORE_ERROR);
            // inliers score can also have error
            qualityScores[i] = 1.0 + scoreError;
            if (randomizer.nextInt(0, MAX_PERCENTAGE) < percentageOutliers) {
                // is outlier, so we add a certain amount of error
                final var error = randomizer.nextDouble(MIN_ERROR, MAX_ERROR);
                // add sample error
                ys[i] += error;
                // quality score is (1 / (1 + error)) + scoreError
                qualityScores[i] = 1.0 / (1.0 + error) + scoreError;
            }
        }
    }

    /**
     * Synthetic samples of a line y = a * x + b, with quality scores.
     *
     * @param params line parameters.
     * @param xs x values.
     * @param ys y values.
     * @param qualityScores quality scores of the samples.
     * @param numSamples number of samples.
     */
    private record Samples(double[] params, double[] xs, double[] ys, double[] qualityScores,
                           int numSamples) {
    }
}
