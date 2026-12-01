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
package com.irurueta.numerical.robust;

import com.irurueta.numerical.LockedException;
import com.irurueta.numerical.NotReadyException;
import com.irurueta.sorting.SortingException;
import java.util.ArrayList;
import java.util.BitSet;

/**
 * This class implements PROSAC (PROgressive random SAmple Consensus) algorithm
 * to robustly estimate a data model.
 * This algorithm is an improvement over RANSAC that can be used whenever a
 * certain measure of quality is known for each sample of data.
 * The measure of quality does not need to be precise, only needs to give a
 * certain idea whether a given sample is likely to be better than another one
 * (by having a higher quality score).
 * Whenever RANSAC is being used but quality of measures is known, PROSAC should
 * be used instead, since this algorithm offers a result with a comparable
 * precision to that obtained with RANSAC but having a much smaller
 * computational cost.
 * The large improvement in computational cost is achieved thanks to the fact
 * that by taking into account the quality measures, sub-samples can be
 * prioritized so that more likely to be inliers are picked first.
 * <p>
 * This implementation is based on:
 * <a href="http://devernay.free.fr/vision/src/prosac.c">http://devernay.free.fr/vision/src/prosac.c</a>
 *
 * @param <T> type of object to be estimated.
 */
@SuppressWarnings("Duplicates")
public class PROSACRobustEstimator<T> extends ProgressiveRobustEstimator<T> {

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
     * Default maximum allowed outliers proportion in the input data. This is
     * used do determine the number of required iterations.
     */
    public static final double DEFAULT_MAX_OUTLIERS_PROPORTION =
            ProgressiveRobustEstimator.DEFAULT_MAX_OUTLIERS_PROPORTION;

    /**
     * Minimum allowed value for maximum allowed outliers proportion in the
     * input data.
     */
    public static final double MIN_MAX_OUTLIERS_PROPORTION = ProgressiveRobustEstimator.MIN_MAX_OUTLIERS_PROPORTION;

    /**
     * Maximum allowed value for maximum allowed outliers proportion in the
     * input data.
     */
    public static final double MAX_MAX_OUTLIERS_PROPORTION = ProgressiveRobustEstimator.MAX_MAX_OUTLIERS_PROPORTION;

    /**
     * Defines the default value for the maximum probability that a solution
     * with more than inliersNStar in U_nStar exist and was not found after k
     * samples.
     */
    public static final double DEFAULT_ETA0 = ProgressiveRobustEstimator.DEFAULT_ETA0;

    /**
     * Minimum allowed value for eta0.
     */
    public static final double MIN_ETA0 = ProgressiveRobustEstimator.MIN_ETA0;

    /**
     * Maximum allowed value for eta0.
     */
    public static final double MAX_ETA0 = ProgressiveRobustEstimator.MAX_ETA0;

    /**
     * Defines the default value for beta, which is the probability that a
     * match is declared inlier by mistake, i.e. the ratio of the "inlier"
     * surface by the total surface. The inlier surface is a disc with radius
     * 1.96s for homography/displacement computation, or a band with width
     * 1.96*s*2 for epipolar geometry (s is the detection noise), and the total
     * surface is the surface of the image.
     */
    public static final double DEFAULT_BETA = ProgressiveRobustEstimator.DEFAULT_BETA;

    /**
     * Minimum allowed value for beta.
     */
    public static final double MIN_BETA = ProgressiveRobustEstimator.MIN_BETA;

    /**
     * Maximum allowed value for beta.
     */
    public static final double MAX_BETA = ProgressiveRobustEstimator.MAX_BETA;

    /**
     * Chi squared.
     */
    public static final double CHI_SQUARED = RobustEstimatorUtils.CHI_SQUARED;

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
    private PROSACInliersData bestInliersData;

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
    public PROSACRobustEstimator() {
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
    public PROSACRobustEstimator(final PROSACRobustEstimatorListener<T> listener) {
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
    public PROSACInliersData getBestInliersData() {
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
        return listener instanceof PROSACRobustEstimatorListener;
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
            final var listener = (PROSACRobustEstimatorListener<T>) this.listener;
            final var confidence = getConfidence();
            final var maxIterations = getMaxIterations();
            final var maxOutliersProportion = getMaxOutliersProportion();
            final var eta0 = getEta0();
            final var beta = getBeta();

            locked = true;

            listener.onEstimateStart(this);

            // N = CORRESPONDENCES
            final var totalSamples = listener.getTotalSamples();
            final var subsetSize = listener.getSubsetSize();
            final var threshold = listener.getThreshold();
            // only positive thresholds are allowed
            if (threshold < MIN_THRESHOLD) {
                throw new RobustEstimatorException();
            }

            final var qualityScores = listener.getQualityScores();
            // check for invalid quality scores length
            if (qualityScores.length != totalSamples) {
                throw new RobustEstimatorException();
            }
            // obtain indices referring to original samples position after sorting
            // quality scores in descending order
            final var sortedIndices = RobustEstimatorUtils.computeSortedQualityIndices(listener.getQualityScores());

            // reusable list that will contain preliminary solutions on each
            // iteration
            final var iterResults = new ArrayList<T>();
            setBestResult(null);
            var previousProgress = 0.0f;
            // subset indices obtained from a subset selector
            final var subsetIndices = new int[subsetSize];
            // subset indices referred to the real samples positions after taking
            // into account the sorted indices obtained from quality scores
            final var transformedSubsetIndices = new int[subsetSize];
            // array containing inliers efficiently
            final var inliers = new BitSet(totalSamples);

            // T_N
            final var nIters = Math.min(
                    RobustEstimatorUtils.computeIterations(1.0 - maxOutliersProportion, subsetSize, confidence),
                    maxIterations);
            setNIters(nIters);

            // termination state (termination length, number of inliers within it and
            // number of samples to draw to reach the maximality constraint)
            final var termination = new ProgressiveTermination(totalSamples, nIters);
            // best number of inliers found so far
            // (store the model that goes with it)
            var inliersBest = 0;
            final var inliersMin = (int) ((1.0 - maxOutliersProportion) * totalSamples);
            // iteration number (t)
            var currentIter = 0;
            // (n) we draw samples from the set U_n
            // of the top n (sampleSize) data points
            var sampleSize = subsetSize;
            // average number of samples "{M_i}_{i=1}^{tn}"
            // that contains samples from U_n only
            double tn = nIters;
            // integer version of tn
            var tnPrime = 1;

            double[] residuals = null;
            if (computeAndKeepInliers || computeAndKeepResiduals) {
                bestInliersData = new PROSACInliersData(totalSamples, computeAndKeepInliers, computeAndKeepResiduals);

                if (computeAndKeepResiduals) {
                    residuals = new double[totalSamples];
                }
            }

            // initialize tn
            for (var i = 0; i < subsetSize; i++) {
                tn *= (double) (sampleSize - i) / (double) (totalSamples - i);
            }

            prepareSubsetSelector(totalSamples);
            final var subsetSelector = getSubsetSelector();

            while (((inliersBest < inliersMin) || (currentIter < termination.getKNStar())) && (nIters > currentIter)
                    && (currentIter < maxIterations)) {
                previousProgress = notifyProgress(listener, currentIter, termination.getKNStar(), previousProgress);
                currentIter++;

                // choice of the hypothesis generation set

                // The growth function is defined as
                // g(t) = min{n : tnPrime > t} where n is sampleSize
                // Thus sampleSize should be incremented if currentIter > tnPrime
                if ((currentIter > tnPrime) && (sampleSize < termination.getSampleSizeStar())) {
                    var tnPlus1 = tn * (sampleSize + 1) / (sampleSize + 1 - subsetSize);
                    sampleSize++;
                    tnPrime += (int) Math.ceil(tnPlus1 - tn);
                    tn = tnPlus1;
                }

                // Draw semi-random sample
                if (currentIter > tnPrime) {
                    // during the finishing stage (sampleSize == sampleSizeStar &&
                    // currentIter > tnPrime), draw a standard RANSAC sample
                    // The sample contains subsetSize points selected from U_n at
                    // random
                    subsetSelector.computeRandomSubsets(subsetSize, subsetIndices);
                } else {
                    // The sample contains subsetSize-1 points selected from
                    // U_sampleSize_1 at random and u_sampleSize

                    subsetSelector.computeRandomSubsetsInRange(0, sampleSize, subsetSize, true,
                            subsetIndices);
                }

                RobustEstimatorUtils.transformIndices(subsetIndices, sortedIndices, transformedSubsetIndices);

                // clear list of preliminary solutions before calling listener
                iterResults.clear();
                // compute solution for current iteration
                listener.estimatePreliminarSolutions(transformedSubsetIndices, iterResults);

                // total number of inliers for a
                // given result
                int inliersCurrent;
                for (final var iterResult : iterResults) {
                    // compute inliers
                    inliersCurrent = computeInliers(iterResult, threshold, inliers, totalSamples, listener, residuals);

                    if (inliersCurrent > inliersBest) {
                        // update best number of inliers
                        inliersBest = inliersCurrent;
                        // keep current result
                        setBestResult(iterResult);

                        // update best inlier data
                        if (bestInliersData != null) {
                            bestInliersData.update(inliers, residuals, inliersBest);
                        }

                        // select new termination length if possible only when a new
                        // sample is better than the others found so far
                        termination.update(
                                totalSamples, subsetSize, inliersCurrent, inliers, sortedIndices, beta, eta0);
                    }
                }

                listener.onEstimateNextIteration(this, currentIter);
            }

            // no solution could be found after completing all iterations
            final var bestResult = getBestResult();
            if (bestResult == null) {
                throw new RobustEstimatorException();
            }

            listener.onEstimateEnd(this);

            return bestResult;
        } catch (final SubsetSelectorException | SortingException e) {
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
        return RobustEstimatorMethod.PROSAC;
    }


    /**
     * Computes inliers data for current iteration.
     *
     * @param <T>          type of result to be estimated.
     * @param iterResult   result to be tested on current iteration.
     * @param threshold    threshold to determine whether samples are inliers or
     *                     not.
     * @param inliers      bitset indicating which samples are inliers. This is
     *                     indicated in their original position before sorting.
     * @param totalSamples total number of samples.
     * @param listener     listener to obtain residuals for samples.
     * @param residuals    array where residuals must be stored (if provided).
     * @return inliers data.
     */
    private static <T> int computeInliers(
            final T iterResult, final double threshold, final BitSet inliers, final int totalSamples,
            final PROSACRobustEstimatorListener<T> listener, final double[] residuals) {

        var numInliers = 0;
        double residual;
        for (var i = 0; i < totalSamples; i++) {
            residual = Math.abs(listener.computeResidual(iterResult, i));
            if (residual < threshold) {
                numInliers++;
                inliers.set(i);
            } else {
                inliers.clear(i);
            }
            if (residuals != null) {
                residuals[i] = residual;
            }
        }

        return numInliers;
    }


    /**
     * Contains data related to estimated inliers.
     */
    public static class PROSACInliersData extends KeptInliersData {

        /**
         * Constructor.
         *
         * @param totalSamples  total number of samples.
         * @param keepInliers   true to keep inliers, false otherwise.
         * @param keepResiduals true to keep residuals, false otherwise.
         */
        public PROSACInliersData(final int totalSamples, final boolean keepInliers, final boolean keepResiduals) {
            super(totalSamples, keepInliers, keepResiduals);
        }
    }
}
