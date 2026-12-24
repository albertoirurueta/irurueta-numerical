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

import com.irurueta.algebra.AlgebraException;
import com.irurueta.numerical.EvaluationException;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;

/**
 * Base class of the models of the block Levenberg-Marquardt solver. It splits the array of all parameters into the
 * common ones and the ones of the block of each sample, and keeps the buffers passed to the function.
 * <p>
 * There is one array of block parameters and one buffer of block derivatives for each distinct block size, which are
 * shared by all the blocks of that size. All of them are allocated by
 * {@link #initialize(BlockLevenbergMarquardtSolver.BlockStructure)}.
 *
 * @param <T> type of the buffer where derivatives respect to the parameters of a block are stored.
 */
abstract class BaseBlockLevenbergMarquardtModel<T> implements BlockLevenbergMarquardtSolver.Model {

    /**
     * Block structure of the problem.
     */
    private BlockLevenbergMarquardtSolver.BlockStructure structure;

    /**
     * Common parameters provided to the function.
     */
    private double[] commonParams;

    /**
     * Block parameters provided to the function, for each block. Blocks of equal size share the same array.
     */
    private double[][] blockParams;

    /**
     * Buffer of derivatives respect to the block parameters, for each block. Blocks of equal size share the same one.
     */
    private List<T> blockDerivatives;

    /**
     * Buffer of derivatives respect to the parameters of the block of the last evaluated sample.
     */
    private T lastBlockDerivatives;

    /**
     * Allocates the buffers for a block structure. Overrides must call this method.
     *
     * @param newStructure block structure of the problem.
     * @throws AlgebraException if matrices cannot be created.
     */
    @Override
    public void initialize(final BlockLevenbergMarquardtSolver.BlockStructure newStructure) throws AlgebraException {
        structure = newStructure;
        commonParams = new double[newStructure.getNumberOfCommonParameters()];

        final var numBlocks = newStructure.getNumberOfBlocks();
        blockParams = new double[numBlocks][];
        blockDerivatives = new ArrayList<>(numBlocks);
        final var firstBlockOfSize = new HashMap<Integer, Integer>();
        for (var b = 0; b < numBlocks; b++) {
            final var size = newStructure.getBlockSize(b);
            final var first = firstBlockOfSize.putIfAbsent(size, b);
            if (first == null) {
                blockParams[b] = new double[size];
                blockDerivatives.add(createBlockDerivatives(size));
            } else {
                blockParams[b] = blockParams[first];
                blockDerivatives.add(blockDerivatives.get(first));
            }
        }
    }

    /**
     * Evaluates sample i, taking its common and block parameters from the array of all parameters.
     *
     * @param i      sample position.
     * @param block  position of the block of the sample.
     * @param params all parameters of the function.
     * @throws AlgebraException    if there are numerical instabilities.
     * @throws EvaluationException if function evaluation fails.
     */
    @Override
    public final void evaluate(final int i, final int block, final double[] params)
            throws AlgebraException, EvaluationException {
        final var currentBlockParams = blockParams[block];
        System.arraycopy(params, 0, commonParams, 0, commonParams.length);
        System.arraycopy(params, structure.getBlockOffset(block), currentBlockParams, 0, currentBlockParams.length);
        lastBlockDerivatives = blockDerivatives.get(block);

        evaluateSample(i, block, commonParams, currentBlockParams, lastBlockDerivatives);
    }

    /**
     * Gets the buffer of derivatives respect to the parameters of the block of the last evaluated sample.
     *
     * @return buffer of block derivatives.
     */
    final T getLastBlockDerivatives() {
        return lastBlockDerivatives;
    }

    /**
     * Creates the buffer where derivatives respect to the parameters of a block are stored.
     *
     * @param size number of parameters of the block.
     * @return buffer of block derivatives.
     * @throws AlgebraException if matrices cannot be created.
     */
    abstract T createBlockDerivatives(int size) throws AlgebraException;

    /**
     * Evaluates the function being fitted at sample i, and keeps the result and its derivatives.
     *
     * @param i           sample position.
     * @param block       position of the block of the sample.
     * @param common      common parameters.
     * @param params      parameters of the block of the sample.
     * @param derivatives buffer where derivatives respect to the block parameters are stored.
     * @throws AlgebraException    if there are numerical instabilities.
     * @throws EvaluationException if function evaluation fails.
     */
    abstract void evaluateSample(int i, int block, double[] common, double[] params, T derivatives)
            throws AlgebraException, EvaluationException;
}
