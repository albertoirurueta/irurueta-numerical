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
import com.irurueta.numerical.EvaluationException;
import com.irurueta.statistics.UniformRandomizer;
import java.util.Arrays;
import java.util.Random;

/**
 * Seeded synthetic problem with common and block parameters, nonlinear in both, having two outputs per sample and
 * Gaussian noise. It can be provided to the block fitter and to the dense one.
 * <p>
 * Each sample has a point (u, v), and depends on the common parameters c and on the parameters p of its block through
 * {@code q = sum(p[k] phi_k(u, v))}:
 * <pre>
 *     y0 = exp(c0 u) + c1 v + q + 0.1 p0^2
 *     y1 = sin(c2 u + c3 v) + (1 + c4 v) q
 * </pre>
 */
final class BlockFittingProblem {

    /**
     * Number of common parameters.
     */
    static final int NUM_COMMON = 5;

    /**
     * Number of outputs of each sample.
     */
    private static final int NUM_OUTPUTS = 2;

    /**
     * Number of dimensions of each point.
     */
    private static final int NUM_DIMENSIONS = 2;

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
    private static final double INITIAL_ERROR = 0.1;

    /**
     * True values of the common parameters.
     */
    private static final double[] TRUE_COMMON = {0.7, 1.5, 0.9, -0.6, 0.4};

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
     * Points, one per row.
     */
    private final Matrix x;

    /**
     * Measured values, one sample per row.
     */
    private final Matrix y;

    /**
     * Standard deviations of the samples.
     */
    private final double[] sig;

    /**
     * Creates a problem. Samples of different blocks are interleaved.
     *
     * @param seed            seed of the random generators.
     * @param blockSizes      number of parameters of each block, at most 6.
     * @param samplesPerBlock number of samples of each block.
     * @throws WrongSizeException  if matrices cannot be created.
     * @throws EvaluationException if the function cannot be evaluated.
     */
    BlockFittingProblem(final long seed, final int[] blockSizes, final int samplesPerBlock)
            throws WrongSizeException, EvaluationException {
        final var uniform = new UniformRandomizer(new Random(seed));
        final var gaussian = new Random(seed + 1);
        this.blockSizes = blockSizes.clone();
        offsets = new int[blockSizes.length];
        var numParams = NUM_COMMON;
        for (var b = 0; b < blockSizes.length; b++) {
            offsets[b] = numParams;
            numParams += blockSizes[b];
        }

        trueParams = new double[numParams];
        initialParams = new double[numParams];
        System.arraycopy(TRUE_COMMON, 0, trueParams, 0, NUM_COMMON);
        for (var j = NUM_COMMON; j < numParams; j++) {
            trueParams[j] = uniform.nextDouble(-1.0, 1.0);
        }
        for (var j = 0; j < numParams; j++) {
            initialParams[j] = trueParams[j] + uniform.nextDouble(-INITIAL_ERROR, INITIAL_ERROR);
        }

        final var numSamples = blockSizes.length * samplesPerBlock;
        sampleBlocks = new int[numSamples];
        x = new Matrix(numSamples, NUM_DIMENSIONS);
        y = new Matrix(numSamples, NUM_OUTPUTS);
        sig = new double[numSamples];
        final var point = new double[NUM_DIMENSIONS];
        final var result = new double[NUM_OUTPUTS];
        final var common = Arrays.copyOf(trueParams, NUM_COMMON);
        for (var i = 0; i < numSamples; i++) {
            final var block = i % blockSizes.length;
            sampleBlocks[i] = block;
            final var blockParams = Arrays.copyOfRange(trueParams, offsets[block], offsets[block] + blockSizes[block]);
            for (var d = 0; d < NUM_DIMENSIONS; d++) {
                point[d] = uniform.nextDouble(-1.0, 1.0);
                x.setElementAt(i, d, point[d]);
            }
            evaluate(point, result, common, blockParams, new Matrix(NUM_OUTPUTS, NUM_COMMON),
                    new Matrix(NUM_OUTPUTS, blockSizes[block]));
            sig[i] = NOISE_SIGMA * uniform.nextDouble(1.0, 2.0);
            for (var n = 0; n < NUM_OUTPUTS; n++) {
                y.setElementAt(i, n, result[n] + sig[i] * gaussian.nextGaussian());
            }
        }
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
     * Gets points.
     *
     * @return points, one per row.
     */
    Matrix x() {
        return x;
    }

    /**
     * Gets measured values.
     *
     * @return measured values, one sample per row.
     */
    Matrix y() {
        return y;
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
     * Creates the evaluator used by the block fitter.
     *
     * @return block evaluator.
     */
    BlockLevenbergMarquardtMultiVariateFunctionEvaluator blockEvaluator() {
        return new BlockEvaluator();
    }

    /**
     * Creates a block fitter for this problem.
     *
     * @return block fitter.
     */
    BlockLevenbergMarquardtMultiVariateFitter blockFitter() {
        return new BlockLevenbergMarquardtMultiVariateFitter(blockEvaluator(), x, y, sig(), NUM_COMMON, blockSizes,
                sampleBlocks);
    }

    /**
     * Creates a dense fitter for this problem.
     *
     * @return dense fitter.
     * @throws FittingException if the evaluator cannot be set.
     */
    LevenbergMarquardtMultiVariateFitter denseFitter() throws FittingException {
        return new LevenbergMarquardtMultiVariateFitter(new DenseEvaluator(), x, y, sig());
    }

    /**
     * Evaluates the function and its Jacobians.
     *
     * @param point          point (u, v).
     * @param result         function values.
     * @param common         common parameters.
     * @param blockParams    block parameters.
     * @param commonJacobian Jacobian respect to the common parameters.
     * @param blockJacobian  Jacobian respect to the block parameters.
     */
    private static void evaluate(final double[] point, final double[] result, final double[] common,
                                 final double[] blockParams, final Matrix commonJacobian,
                                 final Matrix blockJacobian) {
        final var u = point[0];
        final var v = point[1];
        final var basis = new double[]{1.0, u * v, u * u, v * v, u * u * v, u * v * v};
        var q = 0.0;
        for (var k = 0; k < blockParams.length; k++) {
            q += blockParams[k] * basis[k];
        }
        final var exp = Math.exp(common[0] * u);
        final var angle = common[2] * u + common[3] * v;
        final var factor = 1.0 + common[4] * v;

        result[0] = exp + common[1] * v + q + QUADRATIC_WEIGHT * blockParams[0] * blockParams[0];
        result[1] = Math.sin(angle) + factor * q;

        commonJacobian.initialize(0.0);
        commonJacobian.setElementAt(0, 0, u * exp);
        commonJacobian.setElementAt(0, 1, v);
        commonJacobian.setElementAt(1, 2, u * Math.cos(angle));
        commonJacobian.setElementAt(1, 3, v * Math.cos(angle));
        commonJacobian.setElementAt(1, 4, v * q);
        for (var k = 0; k < blockParams.length; k++) {
            blockJacobian.setElementAt(0, k, basis[k]);
            blockJacobian.setElementAt(1, k, factor * basis[k]);
        }
        blockJacobian.setElementAt(0, 0, basis[0] + 2.0 * QUADRATIC_WEIGHT * blockParams[0]);
    }

    /**
     * Evaluator used by the block fitter.
     */
    private final class BlockEvaluator implements BlockLevenbergMarquardtMultiVariateFunctionEvaluator {

        /**
         * Gets number of dimensions.
         *
         * @return number of dimensions.
         */
        @Override
        public int getNumberOfDimensions() {
            return NUM_DIMENSIONS;
        }

        /**
         * Gets number of variables.
         *
         * @return number of variables.
         */
        @Override
        public int getNumberOfVariables() {
            return NUM_OUTPUTS;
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
         * @param i              sample.
         * @param block          block of the sample.
         * @param point          point.
         * @param result         function values.
         * @param commonParams   common parameters.
         * @param blockParams    block parameters.
         * @param commonJacobian Jacobian respect to the common parameters.
         * @param blockJacobian  Jacobian respect to the block parameters.
         */
        @Override
        public void evaluate(final int i, final int block, final double[] point, final double[] result,
                             final double[] commonParams, final double[] blockParams, final Matrix commonJacobian,
                             final Matrix blockJacobian) {
            BlockFittingProblem.evaluate(point, result, commonParams, blockParams, commonJacobian, blockJacobian);
        }
    }

    /**
     * Evaluator used by the dense fitter, which places the two small Jacobians in the full one.
     */
    private final class DenseEvaluator implements LevenbergMarquardtMultiVariateFunctionEvaluator {

        /**
         * Gets number of dimensions.
         *
         * @return number of dimensions.
         */
        @Override
        public int getNumberOfDimensions() {
            return NUM_DIMENSIONS;
        }

        /**
         * Gets number of variables.
         *
         * @return number of variables.
         */
        @Override
        public int getNumberOfVariables() {
            return NUM_OUTPUTS;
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
         * @param i        sample.
         * @param point    point.
         * @param result   function values.
         * @param params   all parameters.
         * @param jacobian full Jacobian.
         * @throws EvaluationException if matrices cannot be created.
         */
        @Override
        public void evaluate(final int i, final double[] point, final double[] result, final double[] params,
                             final Matrix jacobian) throws EvaluationException {
            final var block = sampleBlocks[i];
            final var size = blockSizes[block];
            try {
                final var commonJacobian = new Matrix(NUM_OUTPUTS, NUM_COMMON);
                final var blockJacobian = new Matrix(NUM_OUTPUTS, size);
                BlockFittingProblem.evaluate(point, result, Arrays.copyOf(params, NUM_COMMON),
                        Arrays.copyOfRange(params, offsets[block], offsets[block] + size), commonJacobian,
                        blockJacobian);
                jacobian.initialize(0.0);
                jacobian.setSubmatrix(0, 0, NUM_OUTPUTS - 1, NUM_COMMON - 1, commonJacobian);
                jacobian.setSubmatrix(0, offsets[block], NUM_OUTPUTS - 1, offsets[block] + size - 1, blockJacobian);
            } catch (final WrongSizeException e) {
                throw new EvaluationException(e);
            }
        }
    }
}
