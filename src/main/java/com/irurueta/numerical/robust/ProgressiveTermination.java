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

import java.util.BitSet;

/**
 * Keeps the termination state (termination length, number of inliers within
 * the termination length and number of samples to draw to reach the
 * maximality constraint) of progressive robust estimators (PROSAC and
 * PROMedS).
 */
final class ProgressiveTermination {

    /**
     * Termination length.
     */
    private int sampleSizeStar;

    /**
     * Number of inliers found within the first sampleSizeStar data points.
     */
    private int inliersNStar;

    /**
     * Number of samples to draw to reach the maximality constraint.
     */
    private int kNStar;

    /**
     * Constructor.
     *
     * @param totalSamples total number of samples.
     * @param nIters       initial number of samples to draw to reach the
     *                     maximality constraint.
     */
    ProgressiveTermination(final int totalSamples, final int nIters) {
        sampleSizeStar = totalSamples;
        inliersNStar = 0;
        kNStar = nIters;
    }

    /**
     * Gets termination length.
     *
     * @return termination length.
     */
    int getSampleSizeStar() {
        return sampleSizeStar;
    }

    /**
     * Gets number of samples to draw to reach the maximality constraint.
     *
     * @return number of samples to draw.
     */
    int getKNStar() {
        return kNStar;
    }

    /**
     * Selects a new termination length if possible. This must only be called
     * when a new solution is better than the others found so far.
     *
     * @param totalSamples   total number of samples.
     * @param subsetSize     number of samples on each subset.
     * @param inliersCurrent number of inliers of the new best solution.
     * @param inliers        inliers found, referring to original samples position.
     * @param sortedIndices  indices of samples sorted by descending quality.
     * @param beta           probability that a match is declared inlier by mistake.
     * @param eta0           maximum probability that a solution with more
     *                       inliers exists and was not found.
     */
    void update(
            final int totalSamples, final int subsetSize, final int inliersCurrent, final BitSet inliers,
            final int[] sortedIndices, final double beta, final double eta0) {
        // best value found so far in terms of inliers ratio
        var sampleSizeBest = totalSamples;
        var inliersSampleSizeBest = inliersCurrent;

        // test value for the termination length
        int sampleSizeTest;
        // number of inliers for that test value
        int inliersSampleSizeTest;
        var epsilonSampleSizeBest = (double) inliersSampleSizeBest / (double) sampleSizeBest;

        for (sampleSizeTest = totalSamples, inliersSampleSizeTest = inliersCurrent;
             sampleSizeTest > subsetSize; sampleSizeTest--) {
            // Loop invariants:
            // - inliersSampleSizeTest is the number of inliers
            //   for the sampleSizeTest first correspondences
            // - sampleSizeBest is the value between
            //   sampleSizeTest+1 and totalSamples that maximizes
            //   the ratio inliersSampleSizeBest/sampleSizeBest

            // - Non-randomness: In >= imin(n*)
            // - Maximality: the number of samples that were drawn
            //   so far must be enough so that the probability of
            //   having missed a set of inliers is below eta=0.01.
            //   This is the classical RANSAC termination criterion,
            //   except that it takes into account only the
            //   sampleSize first samples (not the total number
            //   of samples)
            //   kNStar = log(eta0) / log(1 - (inliersNStar/
            //   sampleSizeStar)^subsetSize
            //   We have to minimize kNStar, e.g. maximize
            //   inliersNStar/sampleSizeStar, a straightforward
            //   implementation would use the following test:
            //   if(inliersSampleSizeTest > epsilonSampleSizeBest *
            //   sampleSizeTest){ ... blah blah blah
            //   However, since In is binomial, and in the case of
            //   evenly distributed inliers, a better test would be
            //   to reduce sampleSizeStar only if there's a
            //   significant improvement in epsilon. Thus, we use a
            //   Chi-squared test (P=0.10), together with the normal
            //   approximation to the binomial (mu =
            //   epsilonSampleSizeStart * sampleSizeTest, sigma =
            //   sqrt(sampleSizeTest * epsilonSampleSizeStar * (1 -
            //   epsilonSampleSizeStar))).
            //   There is a significant difference between the two
            //   tests (e.g. with the computeInliers function
            //   provided)
            //   We do the cheap test first, and the expensive test
            //   only if the cheap one passes
            if ((inliersSampleSizeTest * sampleSizeBest > inliersSampleSizeBest * sampleSizeTest)
                    && (inliersSampleSizeTest > epsilonSampleSizeBest * sampleSizeTest
                    + Math.sqrt(sampleSizeTest * epsilonSampleSizeBest * (1.0 - epsilonSampleSizeBest)
                    * RobustEstimatorUtils.CHI_SQUARED))) {

                if (inliersSampleSizeTest < RobustEstimatorUtils.imin(subsetSize, sampleSizeTest, beta)) {
                    // equation not satisfied, no need to test for
                    // smaller sampleSizeTest values anyway

                    // jump out of the for sampleSizeTest loop
                    break;
                }
                sampleSizeBest = sampleSizeTest;
                inliersSampleSizeBest = inliersSampleSizeTest;
                epsilonSampleSizeBest = (double) inliersSampleSizeBest / (double) sampleSizeBest;
            }

            // prepare for next loop iteration
            inliersSampleSizeTest -= inliers.get(sortedIndices[sampleSizeTest - 1]) ? 1 : 0;
        }

        // is the best one we found even better than sampleSizeStar?
        if (inliersSampleSizeBest * sampleSizeStar > inliersNStar * sampleSizeBest) {

            // update all values
            sampleSizeStar = sampleSizeBest;
            inliersNStar = inliersSampleSizeBest;
            kNStar = RobustEstimatorUtils.computeIterations((double) inliersNStar / (double) sampleSizeStar,
                    subsetSize, 1.0 - eta0);
        }
    }
}
