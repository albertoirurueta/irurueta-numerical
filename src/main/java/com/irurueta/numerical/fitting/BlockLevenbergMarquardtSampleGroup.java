/*
 * Copyright (C) 2026 Alberto Irurueta Carro (alberto@irurueta.com)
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
package com.irurueta.numerical.fitting;

import com.irurueta.algebra.Matrix;

/**
 * Samples of one group of consecutive blocks, as provided by a {@link BlockLevenbergMarquardtGroupReader} to a
 * {@link BlockLevenbergMarquardtGroupFitter}. Each sample has an input point, a measured value and its standard
 * deviation, belongs to a single block and uses some of the common parameters.
 * <p>
 * To save memory, the arrays and the matrix given to the constructor are not copied. They must not be modified while
 * the group is being used by a fitter, which is until the fitter asks its reader for another group or the fit ends.
 */
public final class BlockLevenbergMarquardtSampleGroup {

    /**
     * Position of the block of each sample among all blocks.
     */
    private final int[] sampleBlocks;

    /**
     * Positions of the common parameters used by each sample, or null if every sample uses all of them.
     */
    private final int[][] commonParameters;

    /**
     * Input points, one per row.
     */
    private final Matrix x;

    /**
     * Measured values.
     */
    private final double[] y;

    /**
     * Standard deviations of the samples.
     */
    private final double[] sig;

    /**
     * Constructor. Neither the arrays nor the matrix are copied.
     *
     * @param sampleBlocks     position of the block of each sample among all blocks, not within the group.
     * @param commonParameters positions of the common parameters used by each sample, in any order and without
     *                         repetitions, or null if every sample uses all of them. Samples can share the same array.
     * @param x                input points where the function is evaluated, one per row.
     * @param y                measured values of the function, one per sample.
     * @param sig              standard deviations of each sample.
     * @throws IllegalArgumentException if an argument other than commonParameters is null, if the common parameters of
     *                                  a sample are null, or if the sizes of the arguments differ.
     */
    public BlockLevenbergMarquardtSampleGroup(final int[] sampleBlocks, final int[][] commonParameters, final Matrix x,
                                              final double[] y, final double[] sig) {
        if (sampleBlocks == null || x == null || y == null || sig == null) {
            throw new IllegalArgumentException("sample blocks, points, values and deviations are required");
        }
        final var numSamples = sampleBlocks.length;
        if (x.getRows() != numSamples || y.length != numSamples || sig.length != numSamples) {
            throw new IllegalArgumentException("all sample data must have the same number of samples");
        }
        if (commonParameters != null) {
            if (commonParameters.length != numSamples) {
                throw new IllegalArgumentException("common parameters are required for each sample");
            }
            for (final var parameters : commonParameters) {
                if (parameters == null) {
                    throw new IllegalArgumentException("common parameters of a sample cannot be null");
                }
            }
        }

        this.sampleBlocks = sampleBlocks;
        this.commonParameters = commonParameters;
        this.x = x;
        this.y = y;
        this.sig = sig;
    }

    /**
     * Gets number of samples of the group.
     *
     * @return number of samples.
     */
    public int getNumberOfSamples() {
        return sampleBlocks.length;
    }

    /**
     * Gets position of the block of each sample among all blocks.
     *
     * @return block of each sample.
     */
    int[] getSampleBlocks() {
        return sampleBlocks;
    }

    /**
     * Gets positions of the common parameters used by each sample.
     *
     * @return common parameters of each sample, or null if every sample uses all of them.
     */
    int[][] getCommonParameters() {
        return commonParameters;
    }

    /**
     * Gets input points.
     *
     * @return input points, one per row.
     */
    Matrix getX() {
        return x;
    }

    /**
     * Gets measured values.
     *
     * @return measured values.
     */
    double[] getY() {
        return y;
    }

    /**
     * Gets standard deviations of the samples.
     *
     * @return standard deviations.
     */
    double[] getSig() {
        return sig;
    }
}
