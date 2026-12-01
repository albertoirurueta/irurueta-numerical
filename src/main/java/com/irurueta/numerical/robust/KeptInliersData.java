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
 * Base class of inliers data that optionally keeps which samples are inliers
 * and their residuals (used by RANSAC and PROSAC).
 * This class is not meant to be used directly.
 */
abstract class KeptInliersData extends InliersData {

    /**
     * Efficiently stores which samples are considered inliers and which
     * ones aren't.
     */
    private BitSet inliers;

    /**
     * Constructor.
     *
     * @param totalSamples  total number of samples.
     * @param keepInliers   true to keep inliers, false otherwise.
     * @param keepResiduals true to keep residuals, false otherwise.
     */
    KeptInliersData(final int totalSamples, final boolean keepInliers, final boolean keepResiduals) {
        if (keepInliers) {
            inliers = new BitSet(totalSamples);
        }
        if (keepResiduals) {
            residuals = new double[totalSamples];
        }
        numInliers = 0;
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
        return inliers;
    }

    /**
     * Updates data contained in this instance.
     *
     * @param newInliers    efficiently stores which samples are considered
     *                      inliers and which ones aren't.
     * @param newResiduals  residuals obtained for each sample of data.
     * @param newNumInliers number of inliers found on current iteration.
     */
    protected void update(final BitSet newInliers, final double[] newResiduals, final int newNumInliers) {
        var totalSamples = 0;
        if (newInliers != null) {
            totalSamples = newInliers.length();
        }
        if (newResiduals != null) {
            totalSamples = newResiduals.length;
        }

        if (this.inliers != null && newInliers != null && this.residuals != null && newResiduals != null) {
            // update inliers and residuals
            for (var i = 0; i < totalSamples; i++) {
                this.inliers.set(i, newInliers.get(i));
                this.residuals[i] = newResiduals[i];
            }
        } else if (this.inliers != null && newInliers != null) {
            // update inliers but not the residuals
            for (var i = 0; i < totalSamples; i++) {
                this.inliers.set(i, newInliers.get(i));
            }
        } else if (this.residuals != null && newResiduals != null) {
            // update residuals but not inliers
            System.arraycopy(newResiduals, 0, this.residuals, 0, totalSamples);
        }
        this.numInliers = newNumInliers;
    }
}
