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
import com.irurueta.algebra.WrongSizeException;
import com.irurueta.statistics.UniformRandomizer;

import java.util.Arrays;
import java.util.Random;

/**
 * Seeded synthetic problem of a single output with common and block parameters, nonlinear in both, and Gaussian
 * noise. It can be provided to the block and dense fitters of single and multi dimension functions.
 * <p>
 * Each sample has a point p of d dimensions, and depends on the common parameters c and on the parameters b of its
 * block:
 * <pre>
 *     y = c0 sin(c1 p1 + ... + cd pd) + exp(c(d+1) p1) + b0 + 0.1 b0^2 + b1 p1 + b2 pd^2
 * </pre>
 * where a block has from 1 to 3 parameters.
 */
final class BlockScalarFittingProblem {

    /**
     * Number of common parameters that do not depend on the number of dimensions.
     */
    private static final int BASE_COMMON = 2;

    /**
     * Minimum number of samples of a block.
     */
    private static final int MIN_SAMPLES = 12;

    /**
     * Number of different amounts of samples of a block.
     */
    private static final int SAMPLES_RANGE = 5;

    /**
     * Maximum absolute value of each coordinate.
     */
    private static final double POINT_RANGE = 2.0;

    /**
     * Weight of the quadratic term of the first block parameter.
     */
    private static final double QUADRATIC_WEIGHT = 0.1;

    /**
     * Standard deviation of the noise.
     */
    private static final double NOISE_SIGMA = 1e-3;

    /**
     * Maximum difference between the initial and the true value of a parameter.
     */
    private static final double INITIAL_ERROR = 0.05;

    /**
     * Amplitude of the sine.
     */
    private static final double AMPLITUDE = 1.5;

    /**
     * Frequencies of the sine for each dimension.
     */
    private static final double[] FREQUENCIES = {2.5, -1.7, 1.2};

    /**
     * Rate of the exponential.
     */
    private static final double RATE = 0.6;

    /**
     * Number of dimensions.
     */
    private final int dimensions;

    /**
     * Number of parameters of each block.
     */
    private final int[] blockSizes;

    /**
     * Block of each sample.
     */
    private final int[] sampleBlocks;

    /**
     * Position of the first parameter of each block.
     */
    private final int[] offsets;

    /**
     * True parameters.
     */
    private final double[] trueParams;

    /**
     * Initial parameters.
     */
    private final double[] initialParams;

    /**
     * Points, one per sample.
     */
    private final double[][] points;

    /**
     * Measured values.
     */
    private final double[] y;

    /**
     * Standard deviations of the samples.
     */
    private final double[] sig;

    /**
     * Creates a problem. Blocks have different numbers of samples, and samples of different blocks are interleaved.
     *
     * @param seed       seed of the random generators.
     * @param dimensions number of dimensions of the points, from 1 to 3.
     * @param blockSizes number of parameters of each block, from 1 to 3.
     */
    BlockScalarFittingProblem(final long seed, final int dimensions, final int[] blockSizes) {
        final var uniform = new UniformRandomizer(new Random(seed));
        final var gaussian = new Random(seed + 1);
        this.dimensions = dimensions;
        this.blockSizes = blockSizes.clone();
        offsets = new int[blockSizes.length];
        final var numCommon = dimensions + BASE_COMMON;
        var numParams = numCommon;
        var numSamples = 0;
        for (var b = 0; b < blockSizes.length; b++) {
            offsets[b] = numParams;
            numParams += blockSizes[b];
            numSamples += samplesOfBlock(b);
        }

        trueParams = new double[numParams];
        initialParams = new double[numParams];
        trueParams[0] = AMPLITUDE;
        System.arraycopy(FREQUENCIES, 0, trueParams, 1, dimensions);
        trueParams[numCommon - 1] = RATE;
        for (var j = numCommon; j < numParams; j++) {
            trueParams[j] = uniform.nextDouble(-1.0, 1.0);
        }
        for (var j = 0; j < numParams; j++) {
            initialParams[j] = trueParams[j] + uniform.nextDouble(-INITIAL_ERROR, INITIAL_ERROR);
        }

        sampleBlocks = new int[numSamples];
        points = new double[numSamples][dimensions];
        y = new double[numSamples];
        sig = new double[numSamples];
        final var remaining = new int[blockSizes.length];
        for (var b = 0; b < blockSizes.length; b++) {
            remaining[b] = samplesOfBlock(b);
        }
        var block = 0;
        for (var i = 0; i < numSamples; i++) {
            while (remaining[block] == 0) {
                block = (block + 1) % blockSizes.length;
            }
            remaining[block]--;
            sampleBlocks[i] = block;
            for (var d = 0; d < dimensions; d++) {
                points[i][d] = uniform.nextDouble(-POINT_RANGE, POINT_RANGE);
            }
            final var value = evaluate(points[i], Arrays.copyOf(trueParams, numCommon),
                    Arrays.copyOfRange(trueParams, offsets[block], offsets[block] + blockSizes[block]),
                    new double[numCommon], new double[blockSizes[block]]);
            final var noiseSigma = NOISE_SIGMA * uniform.nextDouble(1.0, 2.0);
            y[i] = value + noiseSigma * gaussian.nextGaussian();
            // chi square is normalized by the degrees of freedom, so this gives it a value close to them, where the
            // probabilities P and Q are far from 0 and 1
            sig[i] = noiseSigma / Math.sqrt((double) numSamples - numParams);
            block = (block + 1) % blockSizes.length;
        }
    }

    /**
     * Gets number of common parameters.
     *
     * @return number of common parameters.
     */
    int numCommon() {
        return dimensions + BASE_COMMON;
    }

    /**
     * Gets number of parameters of each block.
     *
     * @return block sizes.
     */
    int[] blockSizes() {
        return blockSizes.clone();
    }

    /**
     * Gets block of each sample.
     *
     * @return sample blocks.
     */
    int[] sampleBlocks() {
        return sampleBlocks.clone();
    }

    /**
     * Gets position of the first parameter of a block.
     *
     * @param block position of the block.
     * @return offset of the block.
     */
    int offset(final int block) {
        return offsets[block];
    }

    /**
     * Gets true parameters.
     *
     * @return true parameters.
     */
    double[] trueParams() {
        return trueParams.clone();
    }

    /**
     * Gets initial parameters.
     *
     * @return initial parameters.
     */
    double[] initialParams() {
        return initialParams.clone();
    }

    /**
     * Gets points of a problem of a single dimension.
     *
     * @return first coordinate of each point.
     */
    double[] pointValues() {
        return Arrays.stream(points).mapToDouble(point -> point[0]).toArray();
    }

    /**
     * Gets points.
     *
     * @return points, one per row.
     * @throws WrongSizeException if the matrix cannot be created.
     */
    Matrix pointMatrix() throws WrongSizeException {
        final var result = new Matrix(points.length, dimensions);
        for (var i = 0; i < points.length; i++) {
            for (var d = 0; d < dimensions; d++) {
                result.setElementAt(i, d, points[i][d]);
            }
        }
        return result;
    }

    /**
     * Gets measured values.
     *
     * @return measured values.
     */
    double[] y() {
        return y.clone();
    }

    /**
     * Gets standard deviations.
     *
     * @return standard deviations of the samples.
     */
    double[] sig() {
        return sig.clone();
    }

    /**
     * Creates the evaluator used by the block fitter of single dimension functions.
     *
     * @return block evaluator.
     */
    BlockLevenbergMarquardtSingleDimensionFunctionEvaluator singleBlockEvaluator() {
        return new SingleBlockEvaluator();
    }

    /**
     * Creates the evaluator used by the block fitter of multi dimension functions.
     *
     * @return block evaluator.
     */
    BlockLevenbergMarquardtMultiDimensionFunctionEvaluator multiBlockEvaluator() {
        return new MultiBlockEvaluator();
    }

    /**
     * Creates a block fitter of single dimension functions for this problem.
     *
     * @return block fitter.
     */
    BlockLevenbergMarquardtSingleDimensionFitter singleBlockFitter() {
        return new BlockLevenbergMarquardtSingleDimensionFitter(singleBlockEvaluator(), pointValues(), y(), sig(),
                numCommon(), blockSizes(), sampleBlocks());
    }

    /**
     * Creates a block fitter of multi dimension functions for this problem.
     *
     * @return block fitter.
     * @throws WrongSizeException if the points cannot be created.
     */
    BlockLevenbergMarquardtMultiDimensionFitter multiBlockFitter() throws WrongSizeException {
        return new BlockLevenbergMarquardtMultiDimensionFitter(multiBlockEvaluator(), pointMatrix(), y(), sig(),
                numCommon(), blockSizes(), sampleBlocks());
    }

    /**
     * Creates a dense fitter of single dimension functions for this problem.
     *
     * @return dense fitter.
     * @throws FittingException if the evaluator cannot be set.
     */
    LevenbergMarquardtSingleDimensionFitter singleDenseFitter() throws FittingException {
        return new LevenbergMarquardtSingleDimensionFitter(new SingleDenseEvaluator(), pointValues(), y(), sig());
    }

    /**
     * Creates a dense fitter of multi dimension functions for this problem.
     *
     * @return dense fitter.
     * @throws FittingException   if the evaluator cannot be set.
     * @throws WrongSizeException if the points cannot be created.
     */
    LevenbergMarquardtMultiDimensionFitter multiDenseFitter() throws FittingException, WrongSizeException {
        return new LevenbergMarquardtMultiDimensionFitter(new MultiDenseEvaluator(), pointMatrix(), y(), sig());
    }

    /**
     * Gets number of samples of a block.
     *
     * @param block position of the block.
     * @return number of samples.
     */
    private static int samplesOfBlock(final int block) {
        return MIN_SAMPLES + block % SAMPLES_RANGE;
    }

    /**
     * Evaluates the function and its derivatives.
     *
     * @param point             point.
     * @param common            common parameters.
     * @param blockParams       block parameters.
     * @param commonDerivatives derivatives respect to the common parameters.
     * @param blockDerivatives  derivatives respect to the block parameters.
     * @return function value.
     */
    private static double evaluate(final double[] point, final double[] common, final double[] blockParams,
                                   final double[] commonDerivatives, final double[] blockDerivatives) {
        final var dims = point.length;
        var angle = 0.0;
        for (var d = 0; d < dims; d++) {
            angle += common[1 + d] * point[d];
        }
        final var exp = Math.exp(common[dims + 1] * point[0]);
        final var last = point[dims - 1];
        final var basis = new double[]{1.0, point[0], last * last};
        var q = QUADRATIC_WEIGHT * blockParams[0] * blockParams[0];
        for (var k = 0; k < blockParams.length; k++) {
            q += blockParams[k] * basis[k];
            blockDerivatives[k] = basis[k];
        }
        blockDerivatives[0] += 2.0 * QUADRATIC_WEIGHT * blockParams[0];

        commonDerivatives[0] = Math.sin(angle);
        for (var d = 0; d < dims; d++) {
            commonDerivatives[1 + d] = common[0] * point[d] * Math.cos(angle);
        }
        commonDerivatives[dims + 1] = point[0] * exp;

        return common[0] * Math.sin(angle) + exp + q;
    }

    /**
     * Evaluates the function placing the derivatives of both kinds of parameters in the full array.
     *
     * @param i           sample.
     * @param point       point.
     * @param params      all parameters.
     * @param derivatives derivatives respect to all parameters.
     * @return function value.
     */
    private double evaluateDense(final int i, final double[] point, final double[] params,
                                 final double[] derivatives) {
        final var block = sampleBlocks[i];
        final var commonDerivatives = new double[numCommon()];
        final var blockDerivatives = new double[blockSizes[block]];
        final var value = evaluate(point, Arrays.copyOf(params, numCommon()),
                Arrays.copyOfRange(params, offsets[block], offsets[block] + blockSizes[block]), commonDerivatives,
                blockDerivatives);

        Arrays.fill(derivatives, 0.0);
        System.arraycopy(commonDerivatives, 0, derivatives, 0, commonDerivatives.length);
        System.arraycopy(blockDerivatives, 0, derivatives, offsets[block], blockDerivatives.length);
        return value;
    }

    /**
     * Block evaluator of single dimension functions.
     */
    private final class SingleBlockEvaluator implements BlockLevenbergMarquardtSingleDimensionFunctionEvaluator {

        /**
         * Creates initial parameters.
         *
         * @return initial parameters.
         */
        @Override
        public double[] createInitialParametersArray() {
            return initialParams.clone();
        }

        /**
         * Evaluates the function.
         *
         * @param i                 sample.
         * @param block             block of the sample.
         * @param point             point.
         * @param commonParams      common parameters.
         * @param blockParams       block parameters.
         * @param commonDerivatives derivatives respect to the common parameters.
         * @param blockDerivatives  derivatives respect to the block parameters.
         * @return function value.
         */
        @Override
        public double evaluate(final int i, final int block, final double point, final double[] commonParams,
                               final double[] blockParams, final double[] commonDerivatives,
                               final double[] blockDerivatives) {
            return BlockScalarFittingProblem.evaluate(new double[]{point}, commonParams, blockParams,
                    commonDerivatives, blockDerivatives);
        }
    }

    /**
     * Block evaluator of multi dimension functions.
     */
    private final class MultiBlockEvaluator implements BlockLevenbergMarquardtMultiDimensionFunctionEvaluator {

        /**
         * Gets number of dimensions.
         *
         * @return number of dimensions.
         */
        @Override
        public int getNumberOfDimensions() {
            return dimensions;
        }

        /**
         * Creates initial parameters.
         *
         * @return initial parameters.
         */
        @Override
        public double[] createInitialParametersArray() {
            return initialParams.clone();
        }

        /**
         * Evaluates the function.
         *
         * @param i                 sample.
         * @param block             block of the sample.
         * @param point             point.
         * @param commonParams      common parameters.
         * @param blockParams       block parameters.
         * @param commonDerivatives derivatives respect to the common parameters.
         * @param blockDerivatives  derivatives respect to the block parameters.
         * @return function value.
         */
        @Override
        public double evaluate(final int i, final int block, final double[] point, final double[] commonParams,
                               final double[] blockParams, final double[] commonDerivatives,
                               final double[] blockDerivatives) {
            return BlockScalarFittingProblem.evaluate(point, commonParams, blockParams, commonDerivatives,
                    blockDerivatives);
        }
    }

    /**
     * Dense evaluator of single dimension functions.
     */
    private final class SingleDenseEvaluator implements LevenbergMarquardtSingleDimensionFunctionEvaluator {

        /**
         * Creates initial parameters.
         *
         * @return initial parameters.
         */
        @Override
        public double[] createInitialParametersArray() {
            return initialParams.clone();
        }

        /**
         * Evaluates the function.
         *
         * @param i           sample.
         * @param point       point.
         * @param params      all parameters.
         * @param derivatives derivatives respect to all parameters.
         * @return function value.
         */
        @Override
        public double evaluate(final int i, final double point, final double[] params, final double[] derivatives) {
            return evaluateDense(i, new double[]{point}, params, derivatives);
        }
    }

    /**
     * Dense evaluator of multi dimension functions.
     */
    private final class MultiDenseEvaluator implements LevenbergMarquardtMultiDimensionFunctionEvaluator {

        /**
         * Gets number of dimensions.
         *
         * @return number of dimensions.
         */
        @Override
        public int getNumberOfDimensions() {
            return dimensions;
        }

        /**
         * Creates initial parameters.
         *
         * @return initial parameters.
         */
        @Override
        public double[] createInitialParametersArray() {
            return initialParams.clone();
        }

        /**
         * Evaluates the function.
         *
         * @param i           sample.
         * @param point       point.
         * @param params      all parameters.
         * @param derivatives derivatives respect to all parameters.
         * @return function value.
         */
        @Override
        public double evaluate(final int i, final double[] point, final double[] params, final double[] derivatives) {
            return evaluateDense(i, point, params, derivatives);
        }
    }
}
