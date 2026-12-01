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
import java.util.ArrayList;
import java.util.BitSet;

/**
 * This class implements RANSAC (RANdom SAmple Consensus) algorithm to robustly
 * estimate a data model.
 * RANSAC is based on the idea that given a proportion of outliers (that is
 * estimated while the algorithm is run), it is needed a certain number of
 * random sub-samples to obtain required data with a certain level of confidence.
 * To determine whether a sample is an outlier or not, provided constant
 * threshold is used. If a threshold cannot be determined beforehand, then it
 * is better to use LMedS algorithm, at the expense of slightly less accurate
 * results.
 *
 * @param <T> type of object to be estimated.
 */
@SuppressWarnings("DuplicatedCode")
public class RANSACRobustEstimator<T> extends ConfidenceRobustEstimator<T> {

    /**
     * Constant defining default confidence of the estimated result, which is
     * 99%. This means that with a probability of 99% estimation will be
     * accurate because chosen sub-samples will be inliers.
     */
    public static final double DEFAULT_CONFIDENCE = ConfidenceRobustEstimator.DEFAULT_CONFIDENCE;

    /**
     * Default maximum allowed number of iterations.
     */
    public static final int DEFAULT_MAX_ITERATIONS = ConfidenceRobustEstimator.DEFAULT_MAX_ITERATIONS;

    /**
     * Minimum allowed confidence value.
     */
    public static final double MIN_CONFIDENCE = ConfidenceRobustEstimator.MIN_CONFIDENCE;

    /**
     * Maximum allowed confidence value.
     */
    public static final double MAX_CONFIDENCE = ConfidenceRobustEstimator.MAX_CONFIDENCE;

    /**
     * Minimum allowed number of iterations.
     */
    public static final int MIN_ITERATIONS = ConfidenceRobustEstimator.MIN_ITERATIONS;

    /**
     * Minimum allowed threshold to determine inliers.
     */
    public static final double MIN_THRESHOLD = 0.0;

    /**
     * Indicates that by default inliers will only be computed but not kept.
     */
    public static final boolean DEFAULT_COMPUTE_AND_KEEP_INLIERS = false;

    /**
     * Indicates that by default residuals will only be computed but not kept.
     */
    public static final boolean DEFAULT_COMPUTE_AND_KEEP_RESIDUALS = false;

    /**
     * Data related to inliers found for best result.
     */
    private RANSACInliersData bestInliersData;

    /**
     * Indicates whether inliers must be computed and kept.
     */
    private boolean computeAndKeepInliers;

    /**
     * Indicates whether residuals must be computed and kept.
     */
    private boolean computeAndKeepResiduals;

    /**
     * Constructor.
     */
    public RANSACRobustEstimator() {
        super();
        bestInliersData = null;
        computeAndKeepInliers = DEFAULT_COMPUTE_AND_KEEP_INLIERS;
        computeAndKeepResiduals = DEFAULT_COMPUTE_AND_KEEP_RESIDUALS;
    }

    /**
     * Constructor with listener.
     *
     * @param listener listener to be notified of events such as when estimation
     *                 starts, ends or its progress significantly changes, as well as in charge
     *                 of picking samples and doing per-iteration estimations.
     */
    public RANSACRobustEstimator(final RANSACRobustEstimatorListener<T> listener) {
        super(listener);
        bestInliersData = null;
        computeAndKeepInliers = DEFAULT_COMPUTE_AND_KEEP_INLIERS;
        computeAndKeepResiduals = DEFAULT_COMPUTE_AND_KEEP_RESIDUALS;
    }

    /**
     * Gets data related to inliers found for best result.
     *
     * @return data related to inliers found for best result.
     */
    public RANSACInliersData getBestInliersData() {
        return bestInliersData;
    }

    /**
     * Indicates whether inliers must be computed and kept.
     *
     * @return true if inliers must be computed and kept, false if inliers
     * only need to be computed but not kept.
     */
    public boolean isComputeAndKeepInliersEnabled() {
        return computeAndKeepInliers;
    }

    /**
     * Specifies whether inliers must be computed and kept.
     *
     * @param newComputeAndKeepInliers true if inliers must be computed and kept,
     *                              false if inliers only need to be computed but not kept.
     * @throws LockedException if estimator is locked.
     */
    public void setComputeAndKeepInliersEnabled(final boolean newComputeAndKeepInliers) throws LockedException {
        checkNotLocked();
        this.computeAndKeepInliers = newComputeAndKeepInliers;
    }

    /**
     * Indicates whether residuals must be computed and kept.
     *
     * @return true if residuals must be computed and kept, false if residuals
     * only need to be computed but not kept.
     */
    public boolean isComputeAndKeepResidualsEnabled() {
        return computeAndKeepResiduals;
    }

    /**
     * Specifies whether residuals must be computed and kept.
     *
     * @param newComputeAndKeepResiduals true if residuals must be computed and
     *                                kept, false if residuals only need to be computed but not kept.
     * @throws LockedException if estimator is locked.
     */
    public void setComputeAndKeepResidualsEnabled(final boolean newComputeAndKeepResiduals) throws LockedException {
        checkNotLocked();
        this.computeAndKeepResiduals = newComputeAndKeepResiduals;
    }

    /**
     * Indicates if estimator is ready to start the estimation process.
     *
     * @return true if ready, false otherwise.
     */
    @Override
    public boolean isReady() {
        if (!super.isReady()) {
            return false;
        }
        return listener instanceof RANSACRobustEstimatorListener;
    }

    /**
     * Robustly estimates an instance of T.
     *
     * @return estimated object.
     * @throws LockedException          if robust estimator is locked.
     * @throws NotReadyException        if provided input data is not enough to start
     *                                  the estimation.
     * @throws RobustEstimatorException if estimation fails for any reason
     *                                  (i.e. numerical instability, no solution available, etc).
     */
    @Override
    public T estimate() throws LockedException, NotReadyException, RobustEstimatorException {
        checkNotLocked();
        if (!isReady()) {
            throw new NotReadyException();
        }

        try {
            final var listener = (RANSACRobustEstimatorListener<T>) this.listener;

            locked = true;

            listener.onEstimateStart(this);

            final var totalSamples = listener.getTotalSamples();
            final var subsetSize = listener.getSubsetSize();
            final var threshold = listener.getThreshold();
            // only positive thresholds are allowed
            if (threshold < MIN_THRESHOLD) {
                throw new RobustEstimatorException();
            }

            var bestNumInliers = 0;
            setNIters(Integer.MAX_VALUE);
            var currentIter = 0;
            // reusable list that will contain preliminary solutions on each
            // iteration
            final var iterResults = new ArrayList<T>();
            setBestResult(null);
            int currentInliers;
            var previousProgress = 0.0f;
            final var subsetIndices = new int[subsetSize];

            BitSet inliers = null;
            double[] residuals = null;
            if (computeAndKeepInliers || computeAndKeepResiduals) {
                bestInliersData = new RANSACInliersData(totalSamples, computeAndKeepInliers, computeAndKeepResiduals);

                if (computeAndKeepInliers) {
                    inliers = new BitSet(totalSamples);
                }
                if (computeAndKeepResiduals) {
                    residuals = new double[totalSamples];
                }
            }

            prepareSubsetSelector(totalSamples);
            final var subsetSelector = getSubsetSelector();
            final var maxIterations = getMaxIterations();

            while ((getNIters() > currentIter) && (currentIter < maxIterations)) {
                // generate a random subset of samples
                subsetSelector.computeRandomSubsets(subsetSize, subsetIndices);

                // clear list of preliminary solutions before calling listener
                iterResults.clear();
                // compute solution for current iteration
                listener.estimatePreliminarSolutions(subsetIndices, iterResults);

                for (final var iterResult : iterResults) {
                    // compute number of inliers
                    currentInliers = 0;
                    for (var i = 0; i < totalSamples; i++) {
                        final var error = listener.computeResidual(iterResult, i);
                        if (error <= threshold) {
                            currentInliers++;
                            // keep inlier data if needed
                            if (inliers != null) {
                                inliers.set(i);
                            }
                        } else {
                            // outlier
                            if (inliers != null) {
                                inliers.clear(i);
                            }
                        }

                        if (residuals != null) {
                            residuals[i] = error;
                        }
                    }

                    // save result that produces the largest number of inliers
                    // and update number of iterations
                    if (currentInliers > bestNumInliers) {
                        // update best number of inliers
                        bestNumInliers = currentInliers;
                        // keep current result
                        setBestResult(iterResult);

                        // update best inlier data
                        if (bestInliersData != null) {
                            bestInliersData.update(inliers, residuals, bestNumInliers);
                        }

                        // recompute number of times the algorithm needs to be
                        // executed depending on current number of inliers to
                        // achieve with probability mConfidence that we have
                        // inliers and probability 1 - mConfidence that we have
                        // outliers
                        final var newNIters = RobustEstimatorUtils.computeIterations(
                                (double) bestNumInliers / (double) totalSamples, subsetSize, getConfidence());
                        if (newNIters < getNIters()) {
                            setNIters(newNIters);
                        }
                    }
                }

                previousProgress = notifyProgress(listener, currentIter, getNIters(), previousProgress);
                currentIter++;

                listener.onEstimateNextIteration(this, currentIter);
            }

            // no solution could be found after completing all iterations
            final var bestResult = getBestResult();
            if (bestResult == null) {
                throw new RobustEstimatorException();
            }

            listener.onEstimateEnd(this);

            return bestResult;
        } catch (final SubsetSelectorException e) {
            throw new RobustEstimatorException(e);
        } finally {
            locked = false;
        }
    }

    /**
     * Returns data about inliers once estimation has been done.
     *
     * @return data about inliers or null if estimation has not been done.
     */
    @Override
    public InliersData getInliersData() {
        return getBestInliersData();
    }


    /**
     * Returns method being used for robust estimation.
     *
     * @return method being used for robust estimation.
     */
    @Override
    public RobustEstimatorMethod getMethod() {
        return RobustEstimatorMethod.RANSAC;
    }

    /**
     * Contains data related to estimated inliers.
     */
    public static class RANSACInliersData extends KeptInliersData {

        /**
         * Constructor.
         *
         * @param totalSamples  total number of samples.
         * @param keepInliers   true to keep inliers, false otherwise.
         * @param keepResiduals true to keep residuals, false otherwise.
         */
        protected RANSACInliersData(final int totalSamples, final boolean keepInliers, final boolean keepResiduals) {
            super(totalSamples, keepInliers, keepResiduals);
        }
    }
}
