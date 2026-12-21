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

/**
 * Base class of robust estimators based on random sampling (RANSAC, LMedS,
 * MSAC, PROSAC and PROMedS), which need a confidence level, a maximum number
 * of iterations and keep track of the best result found so far.
 * This class is not meant to be used directly.
 *
 * @param <T> type of object to be estimated.
 */
abstract class ConfidenceRobustEstimator<T> extends RobustEstimator<T> {

    /**
     * Constant defining default confidence of the estimated result, which is
     * 99%. This means that with a probability of 99% estimation will be
     * accurate because chosen sub-samples will be inliers.
     */
    static final double DEFAULT_CONFIDENCE = 0.99;

    /**
     * Default maximum allowed number of iterations.
     */
    static final int DEFAULT_MAX_ITERATIONS = 5000;

    /**
     * Minimum allowed confidence value.
     */
    static final double MIN_CONFIDENCE = 0.0;

    /**
     * Maximum allowed confidence value.
     */
    static final double MAX_CONFIDENCE = 1.0;

    /**
     * Minimum allowed number of iterations.
     */
    static final int MIN_ITERATIONS = 1;

    /**
     * Amount of confidence expressed as a value between 0 and 1.0 (which is
     * equivalent to 100%). The amount of confidence indicates the probability
     * that the estimated result is correct. Usually this value will be close
     * to 1.0, but not exactly 1.0.
     */
    private double confidence;

    /**
     * Maximum allowed number of iterations. When the maximum number of
     * iterations is exceeded, result will not be available, however an
     * approximate result will be available for retrieval.
     */
    private int maxIterations;

    /**
     * Instance in charge of picking random subsets of samples.
     */
    private SubsetSelector subsetSelector;

    /**
     * Indicates whether the current subset selector was created from a seed.
     */
    private boolean subsetSelectorSeeded;

    /**
     * Number of iterations to be done to obtain required confidence.
     */
    private int nIters;

    /**
     * Best solution that has been found so far during an estimation.
     */
    private T bestResult;

    /**
     * Constructor.
     */
    ConfidenceRobustEstimator() {
        super();
        confidence = DEFAULT_CONFIDENCE;
        maxIterations = DEFAULT_MAX_ITERATIONS;
        nIters = maxIterations;
        bestResult = null;
    }

    /**
     * Constructor with listener.
     *
     * @param listener listener to be notified of events such as when estimation
     *                 starts, ends or its progress significantly changes.
     */
    ConfidenceRobustEstimator(final RobustEstimatorListener<T> listener) {
        super(listener);
        confidence = DEFAULT_CONFIDENCE;
        maxIterations = DEFAULT_MAX_ITERATIONS;
        nIters = maxIterations;
        bestResult = null;
    }

    /**
     * Returns amount of confidence expressed as a value between 0 and 1.0
     * (which is equivalent to 100%). The amount of confidence indicates the
     * probability that the estimated result is correct. Usually this value will
     * be close to 1.0, but not exactly 1.0.
     *
     * @return amount of confidence as a value between 0.0 and 1.0.
     */
    public double getConfidence() {
        return confidence;
    }

    /**
     * Sets amount of confidence expressed as a value between 0 and 1.0 (which
     * is equivalent to 100%). The amount of confidence indicates the
     * probability that the estimated result is correct. Usually this value will
     * be close to 1.0, but not exactly 1.0.
     *
     * @param confidence confidence to be set as a value between 0.0 and 1.0.
     * @throws IllegalArgumentException if provided value is not between 0.0 and
     *                                  1.0.
     * @throws LockedException          if this estimator is locked because an estimation
     *                                  is being computed.
     */
    public void setConfidence(final double confidence) throws LockedException {
        checkNotLocked();
        if (confidence < MIN_CONFIDENCE || confidence > MAX_CONFIDENCE) {
            throw new IllegalArgumentException();
        }
        this.confidence = confidence;
    }

    /**
     * Maximum allowed number of iterations. When the maximum number of
     * iterations is exceeded, result will not be available, however an
     * approximate result will be available for retrieval.
     *
     * @return maximum allowed number of iterations.
     */
    public int getMaxIterations() {
        return maxIterations;
    }

    /**
     * Sets maximum allowed number of iterations. When the maximum number of
     * iterations is exceeded, result will not be available, however an
     * approximate result will be available for retrieval.
     *
     * @param maxIterations maximum allowed number of iterations to be set.
     * @throws IllegalArgumentException if provided value is less than 1.
     * @throws LockedException          if this estimator is locked because an estimation
     *                                  is being computed.
     */
    public void setMaxIterations(final int maxIterations) throws LockedException {
        checkNotLocked();
        if (maxIterations < MIN_ITERATIONS) {
            throw new IllegalArgumentException();
        }
        this.maxIterations = maxIterations;
    }

    /**
     * Returns number of iterations to be done to obtain required confidence.
     *
     * @return number of iterations to be done to obtain required confidence.
     */
    public int getNIters() {
        return nIters;
    }

    /**
     * Returns best solution that has been found so far during an estimation.
     *
     * @return best solution that has been found so far during an estimation.
     */
    public T getBestResult() {
        return bestResult;
    }

    /**
     * Checks that this estimator is not locked because an estimation is being
     * computed.
     *
     * @throws LockedException if this estimator is locked.
     */
    final void checkNotLocked() throws LockedException {
        if (isLocked()) {
            throw new LockedException();
        }
    }

    /**
     * Sets number of iterations to be done to obtain required confidence.
     *
     * @param newNIters number of iterations.
     */
    void setNIters(final int newNIters) {
        nIters = newNIters;
    }

    /**
     * Sets best solution that has been found so far during an estimation.
     *
     * @param bestResult best solution found so far.
     */
    void setBestResult(final T bestResult) {
        this.bestResult = bestResult;
    }

    /**
     * Prepares the subset selector. When a seed is set, a new seeded selector is always created so
     * the random sequence restarts on every estimation. Otherwise, an unseeded selector is created the
     * first time that it is needed, or when the previous one was seeded, and its number of samples is
     * updated afterwards.
     *
     * @param totalSamples total number of samples.
     */
    void prepareSubsetSelector(final int totalSamples) {
        final var currentSeed = getSeed();
        if (currentSeed != null) {
            // seeded: restart the random sequence on every estimation so runs are reproducible
            subsetSelector = SubsetSelector.create(totalSamples, currentSeed);
            subsetSelectorSeeded = true;
        } else if (subsetSelector == null || subsetSelectorSeeded) {
            // create new unseeded subset selector (a seeded one is discarded once the seed is cleared)
            subsetSelector = SubsetSelector.create(totalSamples);
            subsetSelectorSeeded = false;
        } else {
            // set number of samples to current subset selector
            subsetSelector.setNumSamples(totalSamples);
        }
    }

    /**
     * Returns instance in charge of picking random subsets of samples.
     *
     * @return subset selector.
     */
    SubsetSelector getSubsetSelector() {
        return subsetSelector;
    }

    /**
     * Notifies the listener of a progress change if it has varied more than
     * the progress delta since the last notification.
     *
     * @param listener         listener to be notified.
     * @param currentIter      current iteration.
     * @param totalIters       number of iterations expected to be needed.
     * @param previousProgress progress when the listener was last notified.
     * @return progress when the listener was last notified, after this call.
     */
    float notifyProgress(
            final RobustEstimatorListener<T> listener, final int currentIter, final int totalIters,
            final float previousProgress) {
        final float progress;
        if (totalIters > 0) {
            progress = Math.min((float) currentIter / (float) totalIters, 1.0f);
        } else {
            progress = 1.0f;
        }
        if (progress - previousProgress > progressDelta) {
            listener.onEstimateProgressChange(this, progress);
            return progress;
        }
        return previousProgress;
    }
}
