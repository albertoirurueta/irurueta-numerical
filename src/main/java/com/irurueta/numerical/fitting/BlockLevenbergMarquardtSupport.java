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
 * State and operations shared by the block Levenberg-Marquardt fitters, which use it by delegation: the solver, the
 * block structure and the covariance blocks of the last fit.
 */
final class BlockLevenbergMarquardtSupport {

    /**
     * Levenberg-Marquardt iteration exploiting the block structure.
     */
    private final BlockLevenbergMarquardtSolver solver = new BlockLevenbergMarquardtSolver();

    /**
     * Block structure of the parameters and samples.
     */
    private BlockLevenbergMarquardtSolver.BlockStructure structure;

    /**
     * Covariance blocks of the last successful fit.
     */
    private BlockLevenbergMarquardtSolver.Covariance covariance;

    /**
     * Gets the solver, which holds the configuration of the algorithm and the statistics of the last fit.
     *
     * @return solver.
     */
    BlockLevenbergMarquardtSolver getSolver() {
        return solver;
    }

    /**
     * Indicates whether the block structure has been set.
     *
     * @return true if the block structure has been set, false otherwise.
     */
    boolean hasStructure() {
        return structure != null;
    }

    /**
     * Sets the block structure of the problem, and discards the covariance of the last fit. The arrays are copied.
     *
     * @param numCommon    number of common parameters.
     * @param blockSizes   number of parameters of each block.
     * @param sampleBlocks block of each sample.
     * @throws IllegalArgumentException if the number of common parameters is less than 1, there are no blocks, a block
     *                                  size is less than 1, a sample block is out of range or an array is null.
     */
    void setBlocks(final int numCommon, final int[] blockSizes, final int[] sampleBlocks) {
        structure = new BlockLevenbergMarquardtSolver.BlockStructure(numCommon, blockSizes, sampleBlocks);
        covariance = null;
    }

    /**
     * Discards the covariance of the last fit.
     */
    void discardCovariance() {
        covariance = null;
    }

    /**
     * Gets number of common parameters.
     *
     * @return number of common parameters, or zero if the block structure has not been set.
     */
    int getNumberOfCommonParameters() {
        return structure != null ? structure.getNumberOfCommonParameters() : 0;
    }

    /**
     * Gets number of blocks.
     *
     * @return number of blocks, or zero if the block structure has not been set.
     */
    int getNumberOfBlocks() {
        return structure != null ? structure.getNumberOfBlocks() : 0;
    }

    /**
     * Gets number of parameters of a block.
     *
     * @param block position of the block.
     * @return number of parameters of the block.
     * @throws IllegalArgumentException if the block is out of range.
     */
    int getBlockSize(final int block) {
        return requireStructure(block).getBlockSize(block);
    }

    /**
     * Gets position of the first parameter of a block in the parameters array.
     *
     * @param block position of the block.
     * @return position of its first parameter.
     * @throws IllegalArgumentException if the block is out of range.
     */
    int getBlockOffset(final int block) {
        return requireStructure(block).getBlockOffset(block);
    }

    /**
     * Gets covariance of the common parameters.
     *
     * @param resultAvailable true if the result of the last fit is still valid for the data of the fitter.
     * @return covariance of the common parameters, or null if no result is available.
     */
    Matrix getCommonCovar(final boolean resultAvailable) {
        return resultAvailable && covariance != null ? covariance.common() : null;
    }

    /**
     * Gets covariance of the parameters of a block.
     *
     * @param block           position of the block.
     * @param resultAvailable true if the result of the last fit is still valid for the data of the fitter.
     * @return covariance of the parameters of the block, or null if no result is available.
     * @throws IllegalArgumentException if the block is out of range.
     */
    Matrix getBlockCovar(final int block, final boolean resultAvailable) {
        requireStructure(block).checkBlock(block);
        return resultAvailable && covariance != null ? covariance.blocks().get(block) : null;
    }

    /**
     * Gets covariance between the parameters of a block and the common parameters.
     *
     * @param block           position of the block.
     * @param resultAvailable true if the result of the last fit is still valid for the data of the fitter.
     * @return covariance between the block and common parameters, or null if no result is available.
     * @throws IllegalArgumentException if the block is out of range.
     */
    Matrix getBlockCommonCovar(final int block, final boolean resultAvailable) {
        requireStructure(block).checkBlock(block);
        return resultAvailable && covariance != null ? covariance.blockCommons().get(block) : null;
    }

    /**
     * Checks sizes, runs the solver and keeps the covariance blocks. Discards the previous ones first.
     * The block structure must have been set.
     *
     * @param model data and function being fitted.
     * @param sig   standard deviations of each sample.
     * @param a     initial parameters. On success they contain the estimated parameters.
     * @throws FittingException         if fitting fails: there are not enough samples for the degrees of freedom to be
     *                                  positive, a block or the reduced system is singular, the maximum number of
     *                                  iterations is reached or the function evaluation fails.
     * @throws IllegalArgumentException if the number of sample blocks differs from the number of samples, or the number
     *                                  of parameters differs from the one of the block structure.
     */
    void fit(final BlockLevenbergMarquardtSolver.Model model, final double[] sig, final double[] a)
            throws FittingException {
        covariance = null;

        final var numSamples = sig.length;
        if (structure.getNumberOfSamples() != numSamples) {
            throw new IllegalArgumentException("a block is required for each sample");
        }
        if (structure.getNumberOfParameters() != a.length) {
            throw new IllegalArgumentException("number of parameters does not match the block structure");
        }
        if (numSamples <= a.length) {
            throw new FittingException("too few samples: " + numSamples + " samples for " + a.length
                    + " parameters leave no degrees of freedom");
        }

        covariance = solver.fit(model, sig, structure, a);
    }

    /**
     * Gets the block structure, which must contain the requested block.
     *
     * @param block position of the block.
     * @return block structure.
     * @throws IllegalArgumentException if the block structure has not been set, so that any block is out of range.
     */
    private BlockLevenbergMarquardtSolver.BlockStructure requireStructure(final int block) {
        if (structure == null) {
            throw new IllegalArgumentException("block out of range: " + block);
        }
        return structure;
    }
}
