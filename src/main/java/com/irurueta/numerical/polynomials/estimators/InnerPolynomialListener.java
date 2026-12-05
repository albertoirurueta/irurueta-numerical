/*
 * Copyright (C) 2016 Alberto Irurueta Carro (alberto@irurueta.com)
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
package com.irurueta.numerical.polynomials.estimators;

import com.irurueta.numerical.polynomials.Polynomial;
import com.irurueta.numerical.robust.MSACRobustEstimatorListener;
import com.irurueta.numerical.robust.PROMedSRobustEstimatorListener;
import com.irurueta.numerical.robust.RobustEstimator;
import java.util.ArrayList;
import java.util.List;

/**
 * Listener used by the polynomial robust estimators to drive the generic robust
 * estimators (RANSAC, LMedS, MSAC, PROSAC and PROMedS) they delegate to.
 * It picks subsets of evaluations, estimates preliminary polynomials from them,
 * computes residuals and forwards progress notifications to the listener of the
 * polynomial robust estimator.
 * Since the PROMedS and MSAC listeners extend the listeners of all the other
 * methods, this single implementation can be used with any of them; each method
 * only uses the parts of the listener it needs.
 */
final class InnerPolynomialListener
        implements PROMedSRobustEstimatorListener<Polynomial>, MSACRobustEstimatorListener<Polynomial> {

    /**
     * Polynomial robust estimator that owns this listener.
     */
    private final PolynomialRobustEstimator estimator;

    /**
     * Threshold to determine whether polynomial evaluations are inliers or not
     * (only used by methods requiring a threshold).
     */
    private final double threshold;

    /**
     * Quality scores of each evaluation (only used by progressive methods).
     */
    private final double[] qualityScores;

    /**
     * Subset of evaluations picked on each iteration.
     */
    private final List<PolynomialEvaluation> subsetEvaluations = new ArrayList<>();

    /**
     * Constructor.
     *
     * @param estimator     polynomial robust estimator that owns this listener.
     * @param threshold     threshold to determine whether polynomial evaluations
     *                      are inliers or not.
     * @param qualityScores quality scores of each evaluation, or null if not
     *                      used.
     */
    InnerPolynomialListener(
            final PolynomialRobustEstimator estimator, final double threshold, final double[] qualityScores) {
        this.estimator = estimator;
        this.threshold = threshold;
        this.qualityScores = qualityScores;
    }

    /**
     * Returns threshold to determine whether polynomial evaluations are inliers
     * or not.
     *
     * @return threshold to determine inliers.
     */
    @Override
    public double getThreshold() {
        return threshold;
    }

    /**
     * Returns quality scores of each evaluation.
     *
     * @return quality scores of each evaluation.
     */
    @Override
    public double[] getQualityScores() {
        return qualityScores;
    }

    /**
     * Returns total number of evaluations.
     *
     * @return total number of evaluations.
     */
    @Override
    public int getTotalSamples() {
        return estimator.evaluations.size();
    }

    /**
     * Returns number of evaluations on each subset.
     *
     * @return number of evaluations on each subset.
     */
    @Override
    public int getSubsetSize() {
        return estimator.polynomialEstimator.getMinNumberOfEvaluations();
    }

    /**
     * Estimates polynomials from a subset of evaluations.
     *
     * @param samplesIndices indices of evaluations of the subset.
     * @param solutions      list where estimated polynomials are stored.
     */
    @Override
    public void estimatePreliminarSolutions(final int[] samplesIndices, final List<Polynomial> solutions) {
        subsetEvaluations.clear();
        for (final var samplesIndex : samplesIndices) {
            subsetEvaluations.add(estimator.evaluations.get(samplesIndex));
        }

        try {
            estimator.polynomialEstimator.setLMSESolutionAllowed(false);
            estimator.polynomialEstimator.setEvaluations(subsetEvaluations);

            final var polynomial = estimator.polynomialEstimator.estimate();
            solutions.add(polynomial);
        } catch (final Exception ignored) {
            // if anything fails, no solution is added
        }
    }

    /**
     * Computes residual of an evaluation respect a polynomial.
     *
     * @param currentEstimation polynomial being tested.
     * @param i                 index of evaluation.
     * @return residual.
     */
    @Override
    public double computeResidual(final Polynomial currentEstimation, final int i) {
        final var eval = estimator.evaluations.get(i);
        return estimator.getDistance(eval, currentEstimation);
    }

    /**
     * Indicates whether the polynomial robust estimator is ready.
     *
     * @return true if ready, false otherwise.
     */
    @Override
    public boolean isReady() {
        return estimator.isReady();
    }

    /**
     * Notifies that estimation starts.
     *
     * @param robustEstimator generic robust estimator.
     */
    @Override
    public void onEstimateStart(final RobustEstimator<Polynomial> robustEstimator) {
        if (estimator.listener != null) {
            estimator.listener.onEstimateStart(estimator);
        }
    }

    /**
     * Notifies that estimation ends.
     *
     * @param robustEstimator generic robust estimator.
     */
    @Override
    public void onEstimateEnd(final RobustEstimator<Polynomial> robustEstimator) {
        if (estimator.listener != null) {
            estimator.listener.onEstimateEnd(estimator);
        }
    }

    /**
     * Notifies that estimation moves to its next iteration.
     *
     * @param robustEstimator generic robust estimator.
     * @param iteration       iteration number.
     */
    @Override
    public void onEstimateNextIteration(final RobustEstimator<Polynomial> robustEstimator, final int iteration) {
        if (estimator.listener != null) {
            estimator.listener.onEstimateNextIteration(estimator, iteration);
        }
    }

    /**
     * Notifies that estimation progress has changed.
     *
     * @param robustEstimator generic robust estimator.
     * @param progress        progress between 0.0 and 1.0.
     */
    @Override
    public void onEstimateProgressChange(final RobustEstimator<Polynomial> robustEstimator, final float progress) {
        if (estimator.listener != null) {
            estimator.listener.onEstimateProgressChange(estimator, progress);
        }
    }
}
