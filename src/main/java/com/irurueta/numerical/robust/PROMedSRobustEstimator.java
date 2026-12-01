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
import com.irurueta.sorting.Sorter;
import com.irurueta.sorting.SortingException;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.BitSet;

/**
 * This class implements PROMedS (PROgressive least Median Sample) algorithm
 * to robustly estimate a data model.
 * This algorithm is a mixture between LMedS and PROSAC, taking the best of
 * both.
 * Firstly, it has the advantage that no threshold is required to be set
 * beforehand, the same as LMedS. Threshold to determine inliers is computed
 * dynamically, which helps for an easier setup that is problem independent and
 * depending on the accuracy of the inliers, results will be more accurate than
 * RANSAC or PROSAC, just the same as LMedS.
 * On the other hand, if certain information about the quality of the samples
 * is available, as in PROSAC, the algorithm takes advantage of this additional
 * information to prioritize the samples with higher quality in order to find
 * a solution much faster than RANSAC or LMedS.
 * Finally, if by any chance a threshold to determine inliers is also used, the
 * algorithm will try to get the solution that better fits in a pure median of
 * residuals model or in a threshold based one to determine inliers.
 * Hence, PROMedS can be as fast as PROSAC (which is typically about 100x faster
 * than RANSAC or LMedS), can obtain the same accuracy as LMedS (which can be
 * much better than RANSAC or PROSAC in certain scenarios), and has an easier
 * setup, which is problem independent because no threshold is required to be
 * known beforehand although one can be provided as well.
 *
 * @param <T> type of object to be estimated.
 */
@SuppressWarnings("Duplicates")
public class PROMedSRobustEstimator<T> extends ProgressiveRobustEstimator<T> {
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
     * Indicates whether the algorithm must stop prematurely when dynamically
     * computed threshold using median of residuals has a value lower than
     * provided threshold in listener.
     * When this flag is enabled accuracy of PROMedS worsens to a lever similar
     * to PROSAC but the number of iterations is reduced (i.e. less
     * computational cost). If more accuracy is desired at the expense of some
     * additional computation cost, then disable this flag.
     * By default, stop threshold is enabled, so that computational cost is
     * similar to RANSAC and only accuracy gets better if inliers are more
     * accurate.
     */
    public static final boolean DEFAULT_STOP_THRESHOLD_ENABLED = true;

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
     * Default factor to normalize threshold to determine inliers. This factor
     * can be used to increase or lower the dynamically computed threshold so
     * that the algorithm becomes more or less accurate. The stricter the
     * threshold (lower factor), the more time the algorithm will need to
     * converge, if it can converge. By default, the factor is 1.0, which makes
     * the threshold to be computed as the median of residuals.
     */
    // 1.5 would also be reasonable
    public static final double DEFAULT_INLIER_FACTOR = 1.0;

    /**
     * Minimum allowed value for inlier factor.
     */
    public static final double MIN_INLER_FACTOR = 0.0;

    /**
     * Indicates whether the inlier threshold will be used to find inliers along
     * with their median of residuals.
     */
    public static final boolean DEFAULT_USE_INLIER_THRESHOLD = true;

    /**
     * Constant to estimate standard deviation of residuals based on their
     * median.
     */
    public static final double STD_CONSTANT = RobustEstimatorUtils.STD_CONSTANT;

    /**
     * Chi squared.
     */
    public static final double CHI_SQUARED = RobustEstimatorUtils.CHI_SQUARED;

    /**
     * Data related to inliers found for best result.
     */
    private PROMedSInliersData bestInliersData;

    /**
     * Indicates whether the algorithm must stop prematurely when dynamically
     * computed threshold using median of residuals has a value lower than
     * provided threshold in listener.
     * When this flag is enabled accuracy of PROMedS worsens to a lever similar
     * to PROSAC but the number of iterations is reduced (i.e. less
     * computational cost). If more accuracy is desired at the expense of some
     * additional computation cost, then disable this flag.
     */
    private boolean stopThresholdEnabled;

    /**
     * Factor to normalize threshold to determine inliers. This factor can be
     * used to increase or lower the dynamically computed threshold so that the
     * algorithm becomes more or less accurate. The stricter the threshold
     * (lower factor), the more time the algorithm will need to converge, if
     * it can converge. By default, the factor is 1.0, which makes the threshold
     * to be computed as the median of residuals.
     */
    private double inlierFactor;

    /**
     * Flag indicating whether thresholds to determine inliers are used, or if
     * only median of residuals is used. When true, the algorithm will try
     * to fit the best model, otherwise only median of residuals will be used.
     */
    private boolean useInlierThresholds;

    /**
     * Constructor.
     */
    public PROMedSRobustEstimator() {
        super();
        bestInliersData = null;
        stopThresholdEnabled = DEFAULT_STOP_THRESHOLD_ENABLED;
        inlierFactor = DEFAULT_INLIER_FACTOR;
        useInlierThresholds = DEFAULT_USE_INLIER_THRESHOLD;
    }

    /**
     * Constructor with listener.
     *
     * @param listener listener to be notified of events such as when estimation
     *                 starts, ends or its progress significantly changes, as well as in charge
     *                 of picking samples and doing per-iteration estimations.
     */
    public PROMedSRobustEstimator(final PROMedSRobustEstimatorListener<T> listener) {
        super(listener);
        bestInliersData = null;
        stopThresholdEnabled = DEFAULT_STOP_THRESHOLD_ENABLED;
        inlierFactor = DEFAULT_INLIER_FACTOR;
        useInlierThresholds = DEFAULT_USE_INLIER_THRESHOLD;
    }

    /**
     * Returns boolean indicating whether the algorithm must stop prematurely
     * when dynamically computed threshold using median of residuals has a value
     * lower than provided threshold in listener.
     * When this flag is enabled accuracy of PROMedS worsens to a lever similar
     * to PROSAC but the number of iterations is reduced (i.e. less
     * computational cost). If more accuracy is desired at the expense of some
     * additional computation cost, then disable this flag.
     *
     * @return true if stop threshold is enabled, false otherwise.
     */
    public boolean isStopThresholdEnabled() {
        return stopThresholdEnabled;
    }

    /**
     * Sets boolean indicating whether the algorithm must stop prematurely when
     * dynamically computed threshold using median of residuals has a value
     * lower than provided threshold in listener.
     * When this flag is enabled accuracy of PROMedS worsens to a lever similar
     * to PROSAC but the number of iterations is reduced (i.e. less
     * computational cost). If more accuracy is desired at the expense of some
     * additional computation cost, then disable this flag.
     *
     * @param stopThresholdEnabled true if stop threshold is enabled, false
     *                             otherwise.
     * @throws LockedException if this estimator is locked because an estimation
     *                         is being computed.
     */
    public void setStopThresholdEnabled(final boolean stopThresholdEnabled) throws LockedException {
        if (isLocked()) {
            throw new LockedException();
        }
        this.stopThresholdEnabled = stopThresholdEnabled;
    }

    /**
     * Returns factor to normalize or adjust threshold to determine inliers.
     * This factor can be used to increase or lower the dynamically computed
     * threshold so that the algorithm becomes more or less accurate. The
     * stricter the threshold (lower factor), the more time the algorithm will
     * need to converge, if it can converge. By default, the factor is 1.0, which
     * makes the threshold to be computed as the median of residuals.
     *
     * @return factor to normalize threshold to determine inliers.
     */
    public double getInlierFactor() {
        return inlierFactor;
    }

    /**
     * Sets factor to normalize or adjust threshold to determine inliers.
     * This factor can be used to increase or lower the dynamically computed
     * threshold so that the algorithm becomes more or less accurate. The
     * stricter the threshold (lower factor), the more time the algorithm will
     * need to converge, if it can converge. By default, the factor is 1.0, which
     * makes the threshold to be computed as the median of residuals.
     *
     * @param inlierFactor inlier factor to be set.
     * @throws IllegalArgumentException if provided value is less or equal than
     *                                  0.0.
     * @throws LockedException          if this estimator is locked because an estimation
     *                                  is being computed.
     */
    public void setInlierFactor(final double inlierFactor) throws LockedException {
        if (isLocked()) {
            throw new LockedException();
        }
        if (inlierFactor <= MIN_INLER_FACTOR) {
            throw new IllegalArgumentException();
        }
        this.inlierFactor = inlierFactor;
    }

    /**
     * Returns flag indicating whether thresholds to determine inliers are used,
     * or if only median of residuals is used. When true, the algorithm will try
     * to fit the best model, otherwise only median of residuals will be used.
     *
     * @return true if best model is used (threshold or median), otherwise only
     * median of residuals will be used.
     */
    public boolean isUseInlierThresholds() {
        return useInlierThresholds;
    }

    /**
     * Sets flag indicating whether thresholds to determine inliers are used, or
     * if only median of residuals is used. When true, the algorithm will try to
     * fit the best model, otherwise only median of residuals will be used.
     *
     * @param useInlierThresholds true if best model is used (threshold or
     *                            median), oitherwise only median of residuals will be used.
     * @throws LockedException if this estimator is locked because an estimation
     *                         is being computed.
     */
    public void setUseInlierThresholds(final boolean useInlierThresholds) throws LockedException {
        if (isLocked()) {
            throw new LockedException();
        }

        this.useInlierThresholds = useInlierThresholds;
    }

    /**
     * Returns data related to inliers found for best result.
     *
     * @return data related to inliers found for best result.
     */
    protected PROMedSInliersData getBestInliersData() {
        return bestInliersData;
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
        return listener instanceof PROMedSRobustEstimatorListener;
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
        if (isLocked()) {
            throw new LockedException();
        }
        if (!isReady()) {
            throw new NotReadyException();
        }

        try {
            var listener = (PROMedSRobustEstimatorListener<T>) this.listener;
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

            final var qualityScores = listener.getQualityScores();
            // check for invalid quality scores length
            if (qualityScores.length != totalSamples) {
                throw new RobustEstimatorException();
            }

            var inlierThreshold = 0.0;
            if (useInlierThresholds) {
                inlierThreshold = listener.getThreshold();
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
            final var residualsTemp = new double[totalSamples];
            // subset indices referred to the real samples positions after taking
            // into account the sorted indices obtained from quality scores
            final var transformedSubsetIndices = new int[subsetSize];
            // array containing inliers efficiently
            final var inliers = new BitSet(totalSamples);

            // T_N
            final var iters = Math.min(
                    RobustEstimatorUtils.computeIterations(1.0 - maxOutliersProportion, subsetSize, confidence),
                    maxIterations);
            setNIters(iters);

            // termination state (termination length, number of inliers within it and
            // number of samples to draw to reach the maximality constraint)
            final var termination = new ProgressiveTermination(totalSamples, iters);
            // best number of inliers found so far
            // (store the model that goes with it)
            var inliersBest = -1;
            // threshold to stop algorithm
            var threshold = Double.MAX_VALUE;
            final var inliersMin = (int) ((1.0 - maxOutliersProportion) * totalSamples);
            // iteration number (t)
            var currentIter = 0;
            // (n) we draw samples from the set U_n
            // of the top n (sampleSize) data points
            var sampleSize = subsetSize;
            // average number of samples "{M_i}_{i=1}^{Tn}"
            // that contains samples from U_n only
            double tn = iters;
            // integer version of Tn
            var tnPrime = 1;

            // initialize Tn
            for (var i = 0; i < subsetSize; i++) {
                tn *= (double) (sampleSize - i) / (double) (totalSamples - i);
            }

            prepareSubsetSelector(totalSamples);
            final var subsetSelector = getSubsetSelector();

            // data related to inliers
            var inliersData = new PROMedSInliersData(totalSamples);
            // settings used to determine inliers
            final var inlierSettings = new InlierSettings(subsetSize, inlierFactor, useInlierThresholds,
                    inlierThreshold);
            // sorter to compute medians
            final var sorter = Sorter.<Double>create();

            // indicates if result improved
            boolean improved;
            var continueIteration = true;

            // iterate until the expected number of inliers or the estimated
            // number of iterations is reached
            while (continueIteration) {
                previousProgress = notifyProgress(listener, currentIter, termination.getKNStar(), previousProgress);
                currentIter++;

                // choice of the hypothesis generation set

                // The growth function is defined as
                // g(t) = min{n : TnPrime > t} where n is sampleSize
                // Thus sampleSize should be incremented if currentIter > TnPrime
                if ((currentIter > tnPrime) && (sampleSize < termination.getSampleSizeStar())) {
                    final var TnPlus1 = tn * (sampleSize + 1) / (sampleSize + 1 - subsetSize);
                    sampleSize++;
                    tnPrime += (int) Math.ceil(TnPlus1 - tn);
                    tn = TnPlus1;
                }

                // Draw semi-random sample
                if (currentIter > tnPrime) {
                    // during the finishing stage (sampleSize == sampleSizeStar &&
                    // currentIter > TnPrime), draw a standard RANSAC sample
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

                // iterate over all solutions that have been found
                improved = false;
                for (final var iterResult : iterResults) {
                    // compute inliers
                    computeInliers(iterResult, inlierSettings, residualsTemp, listener, sorter,
                            inliersData);
                    inliersCurrent = inliersData.getNumInliers();

                    if (inliersData.isMedianResidualImproved()) {
                        improved = true;

                        // keep current solution
                        setBestResult(iterResult);

                        // update estimated thresholds to be used as stop
                        // criterion
                        threshold = inliersData.getEstimatedThreshold();
                    }

                    if (inliersCurrent > inliersBest) {
                        // update best number of inliers
                        inliersBest = inliersCurrent;
                        // keep current solution
                        setBestResult(iterResult);

                        keepInliersData(inliersData);
                        // create new instance after keeping inlier data
                        inliersData = inliersData.createCopy();

                        // select new termination length if possible only when a new
                        // sample is better than the others found so far
                        termination.update(
                                totalSamples, subsetSize, inliersCurrent, inliers, sortedIndices, beta, eta0);
                    }
                }

                continueIteration = (currentIter < maxIterations);
                if (useInlierThresholds && stopThresholdEnabled) {
                    // if inlier threshold is being used, and stop threshold is
                    // enabled, then stop the algorithm if threshold determined
                    // by median of residuals has a value lower than inlier
                    // threshold
                    continueIteration &= (threshold > inlierThreshold);
                }

                if (!improved) {
                    continueIteration &= ((inliersBest < inliersMin) || (currentIter < termination.getKNStar()))
                            && (currentIter < iters);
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
        return RobustEstimatorMethod.PROMEDS;
    }

    /**
     * Computes inliers data for current iteration.
     *
     * @param <T>                 type of result to be estimated.
     * @param iterResult          result to be tested on current iteration.
     * @param settings            settings used to determine inliers (subset size, inlier
     *                            factor and thresholds).
     * @param residualsTemp       temporal array to store residuals, since median
     *                            computation requires modifying the original array.
     * @param listener            listener to obtain residuals for samples.
     * @param sorter              sorter instance to compute median of residuals.
     * @param inliersData         inliers data to be reused on each iteration
     */
    private static <T> void computeInliers(
            final T iterResult, final InlierSettings settings, final double[] residualsTemp,
            final LMedSRobustEstimatorListener<T> listener, final Sorter<Double> sorter,
            final PROMedSInliersData inliersData) {

        final var subsetSize = settings.subsetSize;
        final var inlierFactor = settings.inlierFactor;
        final var useInlierThresholds = settings.useInlierThresholds;
        final var inlierThreshold = settings.inlierThreshold;

        final var residuals = inliersData.getResiduals();
        final var lmedsInliers = inliersData.getInliersLMedS();
        final var msacInliers = inliersData.getInliersMSAC();
        var bestMedianResidual = inliersData.getBestMedianResidual();
        var medianResidualImproved = false;

        final var totalSamples = residuals.length;

        RobustEstimatorUtils.computeAbsoluteResiduals(iterResult, listener, residuals);

        final var medianResidual = RobustEstimatorUtils.median(residuals, residualsTemp, sorter);
        if (medianResidual < bestMedianResidual) {
            bestMedianResidual = medianResidual;
            medianResidualImproved = true;
        }

        final var standardDeviation = RobustEstimatorUtils.standardDeviation(totalSamples, subsetSize,
                medianResidual);
        final var normEstimatedThreshold = inlierFactor * medianResidual;

        // determine which points are inliers
        var numInliers = 0;
        // by default if thresholds are not used
        var lmedsInlierModelEnabled = true;
        if (useInlierThresholds) {
            var numInliersMsac = 0;
            var numInliersLmedS = 0;
            for (var i = 0; i < totalSamples; i++) {
                if (residuals[i] <= normEstimatedThreshold) {
                    numInliersLmedS++;
                    lmedsInliers.set(i);
                } else {
                    lmedsInliers.clear(i);
                }
                if (residuals[i] <= inlierThreshold) {
                    numInliersMsac++;
                    msacInliers.set(i);
                } else {
                    msacInliers.clear(i);
                }
            }

            // keep model with smaller number of inliers (to be more restrictive)
            lmedsInlierModelEnabled = numInliersLmedS < numInliersMsac;
            numInliers = lmedsInlierModelEnabled ? numInliersLmedS : numInliersMsac;
        } else {

            for (var i = 0; i < totalSamples; i++) {
                if (residuals[i] <= normEstimatedThreshold) {
                    numInliers++;
                    lmedsInliers.set(i);
                } else {
                    lmedsInliers.clear(i);
                }
            }
        }

        // store values in inliers data, only if residuals improve
        if (medianResidualImproved) {
            inliersData.update(bestMedianResidual, standardDeviation, lmedsInlierModelEnabled, residuals, numInliers,
                    medianResidual, normEstimatedThreshold);
        } else {
            inliersData.medianResidualImproved = false;
        }
    }

    /**
     * Keeps inliers data stored.
     *
     * @param inliersData inliers data to be stored.
     */
    private void keepInliersData(final PROMedSInliersData inliersData) {
        // keep the best inliers data corresponding to best solution,
        // in case it can be useful along with the result
        bestInliersData = inliersData;
    }

    /**
     * Contains data related to inliers estimated in one iteration.
     */
    public static class PROMedSInliersData extends InliersData {
        /**
         * Best median of error found so far taking into account all provided
         * samples.
         */
        private double bestMedianResidual;

        /**
         * Standard deviation of error among all provided samples respect to
         * currently estimated result.
         */
        private double standardDeviation;

        /**
         * Inliers considering LMedS model.
         */
        private BitSet inliersLmeds;

        /**
         * Inliers considering MSAC model.
         */
        private BitSet inliersMsac;

        /**
         * Indicates whether LMedS or MSAC inlier model is enabled.
         */
        private boolean lmedsInlierModelEnabled;

        /**
         * Median of error found on current iteration among all provided
         * samples.
         */
        private double medianResidual;

        /**
         * Estimated threshold to determine whether samples are inliers or not.
         */
        private double estimatedThreshold;

        /**
         * Indicates whether median residual computed in current iteration has
         * improved respect to previous iterations.
         */
        private boolean medianResidualImproved;

        /**
         * Constructor.
         *
         * @param totalSamples total number of samples.
         */
        PROMedSInliersData(final int totalSamples) {
            bestMedianResidual = standardDeviation = medianResidual = estimatedThreshold = Double.MAX_VALUE;
            inliersLmeds = new BitSet(totalSamples);
            inliersMsac = new BitSet(totalSamples);
            lmedsInlierModelEnabled = true;
            residuals = new double[totalSamples];
            numInliers = 0;
            medianResidualImproved = false;
        }

        /**
         * Returns efficient array indicating which samples are considered
         * inliers and which ones aren't.
         *
         * @return array indicating which samples are considered inliers and
         * which ones aren't.
         */
        @Override
        public BitSet getInliers() {
            return lmedsInlierModelEnabled ? inliersLmeds : inliersMsac;
        }

        /**
         * Creates a copy of inlier data.
         *
         * @return copy of inlier data.
         */
        PROMedSInliersData createCopy() {
            final var result = new PROMedSInliersData(residuals.length);
            result.bestMedianResidual = bestMedianResidual;
            result.standardDeviation = standardDeviation;
            result.medianResidual = medianResidual;
            result.estimatedThreshold = estimatedThreshold;
            result.inliersLmeds = (BitSet) inliersLmeds.clone();
            result.inliersMsac = (BitSet) inliersMsac.clone();
            result.lmedsInlierModelEnabled = lmedsInlierModelEnabled;
            result.residuals = Arrays.copyOf(residuals, residuals.length);
            result.numInliers = numInliers;
            result.medianResidualImproved = medianResidualImproved;

            return result;
        }

        /**
         * Returns best median of error found so far taking into account all
         * provided samples.
         *
         * @return best median of error found so far taking into account all
         * provided samples.
         */
        double getBestMedianResidual() {
            return bestMedianResidual;
        }

        /**
         * Returns standard deviation of error among all provided samples
         * respect to currently estimated result.
         *
         * @return standard deviation of error among all provided samples
         * respect to currently estimated result.
         */
        double getStandardDeviation() {
            return standardDeviation;
        }

        /**
         * Returns inliers considering LMedS model.
         *
         * @return inliers considering LMedS model.
         */
        BitSet getInliersLMedS() {
            return inliersLmeds;
        }

        /**
         * Returns inliers considering MSAC model.
         *
         * @return inliers considering MSAC model.
         */
        BitSet getInliersMSAC() {
            return inliersMsac;
        }

        /**
         * Returns boolean indicating whether LMedS or MSAC inlier model is
         * enabled. If true, estimated threshold was used to determine inliers,
         * if false only median of residuals was used.
         *
         * @return true if LMedS model is used, false if MSAC model is used.
         */
        boolean isLMedSInlierModelEnabled() {
            return lmedsInlierModelEnabled;
        }

        /**
         * Returns estimated threshold to determine whether samples are inliers
         * or not.
         *
         * @return estimated threshold to determine whether samples are inliers
         * or not.
         */
        public double getEstimatedThreshold() {
            return estimatedThreshold;
        }

        /**
         * Returns boolean indicating whether median residual computed in
         * current iteration has improved respect to previous iterations.
         *
         * @return true if median residual improved, false otherwise.
         */
        boolean isMedianResidualImproved() {
            return medianResidualImproved;
        }

        /**
         * Updates data contained in this instance when median residual has improved.
         *
         * @param newBestMedianResidual      best median of error found so far taking
         *                                   into account all provided samples.
         * @param newStandardDeviation       standard deviation of error among all
         *                                   provided samples respect to currently estimated result.
         * @param newLmedsInlierModelEnabled indicates whether the LMedS or MSAC
         *                                   inlier model is used.
         * @param residuals                  residuals obtained for each sample of data.
         * @param numInliers                 number of inliers found on current iteration.
         * @param newMedianResidual          median of error found on current iteration
         *                                   among all provided samples.
         * @param newEstimatedThreshold      estimated threshold to determine whether
         *                                   samples are inliers or not.
         */
        private void update(
                final double newBestMedianResidual, final double newStandardDeviation,
                final boolean newLmedsInlierModelEnabled, final double[] residuals, final int numInliers,
                final double newMedianResidual, final double newEstimatedThreshold) {
            this.bestMedianResidual = newBestMedianResidual;
            this.standardDeviation = newStandardDeviation;
            this.lmedsInlierModelEnabled = newLmedsInlierModelEnabled;
            this.residuals = residuals;
            this.numInliers = numInliers;
            this.medianResidual = newMedianResidual;
            this.estimatedThreshold = newEstimatedThreshold;
            this.medianResidualImproved = true;
        }
    }

    /**
     * Settings used to determine inliers on each iteration.
     */
    private static final class InlierSettings {
        /**
         * Subset sample size to be picked on each iteration.
         */
        private final int subsetSize;

        /**
         * Factor to adjust threshold to determine whether samples are inliers or not.
         */
        private final double inlierFactor;

        /**
         * True to use thresholds to determine inliers, false otherwise.
         */
        private final boolean useInlierThresholds;

        /**
         * Threshold to determine which samples are inliers.
         */
        private final double inlierThreshold;

        /**
         * Constructor.
         *
         * @param subsetSize          subset sample size to be picked on each iteration.
         * @param inlierFactor        factor to adjust threshold to determine whether samples are inliers or not.
         * @param useInlierThresholds true to use thresholds to determine inliers, false otherwise.
         * @param inlierThreshold     threshold to determine which samples are inliers.
         */
        private InlierSettings(final int subsetSize, final double inlierFactor, final boolean useInlierThresholds,
                               final double inlierThreshold) {
            this.subsetSize = subsetSize;
            this.inlierFactor = inlierFactor;
            this.useInlierThresholds = useInlierThresholds;
            this.inlierThreshold = inlierThreshold;
        }
    }

}
