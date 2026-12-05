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

import com.irurueta.sorting.Sorter;
import com.irurueta.sorting.SortingException;
import java.util.Arrays;

/**
 * Package-private helpers shared by the robust estimators of this package
 * (RANSAC, LMedS, MSAC, PROSAC and PROMedS).
 */
final class RobustEstimatorUtils {

    /**
     * Chi-squared value used by progressive estimators (PROSAC and PROMedS) to
     * determine the minimum number of inliers for non-randomness.
     */
    static final double CHI_SQUARED = 2.706;

    /**
     * Constant used to convert the median of residuals into a standard
     * deviation estimate.
     */
    static final double STD_CONSTANT = 1.4826;

    /**
     * Offset used when computing the correction factor of the standard
     * deviation estimate.
     */
    private static final double STD_CORRECTION = 5.0;

    /**
     * Constructor.
     */
    private RobustEstimatorUtils() {
    }

    /**
     * Computes number of iterations needed to achieve the required confidence
     * for a given probability of picking an inlier.
     *
     * @param probInlier probability that a sample is an inlier.
     * @param subsetSize number of samples on each subset.
     * @param confidence required confidence (between 0.0 and 1.0).
     * @return number of iterations to be done.
     */
    static int computeIterations(final double probInlier, final int subsetSize, final double confidence) {
        // compute number of times the algorithm needs to be executed depending
        // on number of inliers respect total points to achieve with probability
        // confidence that we have all inliers and probability 1 - confidence
        // that we have some outliers
        final var probSubsetAllInliers = Math.pow(probInlier, subsetSize);
        if (Math.abs(probSubsetAllInliers) < Double.MIN_VALUE || Double.isNaN(probSubsetAllInliers)) {
            return Integer.MAX_VALUE;
        } else {
            final var logProbSomeOutliers = Math.log(1.0 - probSubsetAllInliers);
            if (Math.abs(logProbSomeOutliers) < Double.MIN_VALUE || Double.isNaN(logProbSomeOutliers)) {
                return Integer.MAX_VALUE;
            } else {
                return (int) Math.ceil(Math.abs(Math.log(1.0 - confidence) / logProbSomeOutliers));
            }
        }
    }

    /**
     * Transforms subset indices so that they refer to the real samples
     * positions after taking into account the sorted indices obtained from
     * quality scores.
     *
     * @param subsetIndices            subset indices obtained from a subset selector.
     * @param sortedIndices            indices of samples sorted by descending quality.
     * @param transformedSubsetIndices array where transformed indices are stored.
     */
    static void transformIndices(
            final int[] subsetIndices, final int[] sortedIndices, final int[] transformedSubsetIndices) {
        final var length = transformedSubsetIndices.length;
        for (var i = 0; i < length; i++) {
            transformedSubsetIndices[i] = sortedIndices[subsetIndices[i]];
        }
    }

    /**
     * Computes indices of samples sorted in descending order of quality.
     *
     * @param qualityScores quality scores of each sample.
     * @return indices of samples sorted in descending order of quality.
     * @throws SortingException if sorting fails.
     */
    static int[] computeSortedQualityIndices(final double[] qualityScores) throws SortingException {
        final var sorter = Sorter.<Double>create();
        final var qualityScoresCopy = Arrays.copyOf(qualityScores, qualityScores.length);
        // this method modifies quality scores copy array because it gets sorted
        // in ascending order. Indices contains indices of samples corresponding
        // to quality scores ordered in ascending order
        final var indices = sorter.sortWithIndices(qualityScoresCopy);

        // reverse indices so we have indices of samples ordered in descending
        // order of quality
        reverse(indices);
        return indices;
    }

    /**
     * Computes minimum number of inliers required for non-randomness.
     *
     * @param subsetSize number of samples on each subset.
     * @param sampleSize number of top samples being considered.
     * @param beta       probability that a match is a false positive.
     * @return minimum number of inliers.
     */
    static int imin(final int subsetSize, final int sampleSize, final double beta) {
        final var mu = sampleSize * beta;
        final var sigma = Math.sqrt(sampleSize * beta * (1.0 - beta));

        return (int) Math.ceil(subsetSize + mu + sigma * Math.sqrt(CHI_SQUARED));
    }

    /**
     * Computes the absolute residuals of provided solution for all samples.
     *
     * @param iterResult solution to compute residuals for.
     * @param listener   listener computing residuals.
     * @param residuals  array where absolute residuals are stored.
     * @param <T>        type of object being estimated.
     */
    static <T> void computeAbsoluteResiduals(
            final T iterResult, final LMedSRobustEstimatorListener<T> listener, final double[] residuals) {
        final var totalSamples = residuals.length;
        for (var i = 0; i < totalSamples; i++) {
            residuals[i] = Math.abs(listener.computeResidual(iterResult, i));
        }
    }

    /**
     * Computes the median of provided residuals without modifying them.
     *
     * @param residuals     residuals to compute the median of.
     * @param residualsTemp temporary array having the same length as residuals.
     * @param sorter        sorter used to compute the median.
     * @return median of residuals.
     */
    static double median(final double[] residuals, final double[] residualsTemp, final Sorter<Double> sorter) {
        System.arraycopy(residuals, 0, residualsTemp, 0, residuals.length);
        return sorter.median(residualsTemp);
    }

    /**
     * Estimates the standard deviation of residuals from their median.
     *
     * @param totalSamples   total number of samples.
     * @param subsetSize     number of samples on each subset.
     * @param medianResidual median of residuals.
     * @return estimated standard deviation.
     */
    static double standardDeviation(final int totalSamples, final int subsetSize, final double medianResidual) {
        return STD_CONSTANT * (1.0 + STD_CORRECTION / (totalSamples - subsetSize)) * Math.sqrt(medianResidual);
    }

    /**
     * Reverses provided array in place.
     *
     * @param array array to be reversed.
     */
    private static void reverse(final int[] array) {
        final var length = array.length;
        for (var i = 0; i < length / 2; i++) {
            final var temp = array[i];
            final var pos = length - 1 - i;
            array[i] = array[pos];
            array[pos] = temp;
        }
    }
}
