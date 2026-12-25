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
import com.irurueta.numerical.NotReadyException;
import com.irurueta.statistics.UniformRandomizer;

import java.util.Arrays;
import java.util.Random;

/**
 * Large synthetic problem used by {@link BlockLevenbergMarquardtGroupFitterMemoryTest}, run in its own virtual machine
 * through {@link #main(String[])}. It has 120 common parameters, those of 20 cameras, and 100 000 blocks of 3
 * parameters with 10 samples each. The samples of a group are generated every time the group is read, from a seed
 * derived from its position, and they are not kept.
 * <p>
 * Each sample has a point p, and depends on the parameters c of one camera and on the block parameters b:
 * <pre>
 *     y = sum(c[j] p[j] + 0.1 c[j]^2 p[j]) + 0.1 c[0] b0 p[0] + b0 p[6] + 0.1 b0^2 + b1 p[7] + b2 p[8]
 * </pre>
 * The process ends normally only if the fit converges to the true common parameters.
 */
final class BlockLevenbergMarquardtGroupFitterMemoryProblem
        implements BlockLevenbergMarquardtGroupReader, BlockLevenbergMarquardtGroupFunctionEvaluator {

    /**
     * Seed of the random generators.
     */
    private static final long SEED = 78L;

    /**
     * Number of cameras.
     */
    private static final int NUM_CAMERAS = 20;

    /**
     * Number of parameters of a camera.
     */
    private static final int CAMERA_SIZE = 6;

    /**
     * Number of common parameters.
     */
    private static final int NUM_COMMON = NUM_CAMERAS * CAMERA_SIZE;

    /**
     * Number of blocks.
     */
    private static final int NUM_BLOCKS = 100_000;

    /**
     * Number of parameters of a block.
     */
    private static final int BLOCK_SIZE = 3;

    /**
     * Number of samples of each block.
     */
    private static final int SAMPLES_PER_BLOCK = 10;

    /**
     * Number of blocks of each group.
     */
    private static final int BLOCKS_PER_GROUP = 1000;

    /**
     * Number of dimensions of the points.
     */
    private static final int DIMENSIONS = CAMERA_SIZE + BLOCK_SIZE;

    /**
     * Weight of the quadratic and cross terms.
     */
    private static final double WEIGHT = 0.1;

    /**
     * Maximum absolute value of each coordinate.
     */
    private static final double POINT_RANGE = 2.0;

    /**
     * Standard deviation of the noise.
     */
    private static final double NOISE_SIGMA = 1e-3;

    /**
     * Maximum error of the initial parameters.
     */
    private static final double INITIAL_ERROR = 0.1;

    /**
     * Maximum error of the estimated common parameters.
     */
    private static final double ABSOLUTE_ERROR = 1e-3;

    /**
     * True parameters.
     */
    private final double[] trueParams = new double[NUM_COMMON + NUM_BLOCKS * BLOCK_SIZE];

    /**
     * Common parameters of each camera.
     */
    private final int[][] cameraParameters = new int[NUM_CAMERAS][CAMERA_SIZE];

    /**
     * Creates the true parameters.
     */
    private BlockLevenbergMarquardtGroupFitterMemoryProblem() {
        final var uniform = new UniformRandomizer(new Random(SEED));
        for (var j = 0; j < trueParams.length; j++) {
            trueParams[j] = uniform.nextDouble(-1.0, 1.0);
        }
        for (var camera = 0; camera < NUM_CAMERAS; camera++) {
            final var first = camera * CAMERA_SIZE;
            Arrays.setAll(cameraParameters[camera], j -> first + j);
        }
    }

    /**
     * Fits the problem.
     *
     * @param args not used.
     * @throws FittingException  if fitting fails.
     * @throws NotReadyException if the fitter is not ready.
     */
    public static void main(final String[] args) throws FittingException, NotReadyException {
        final var problem = new BlockLevenbergMarquardtGroupFitterMemoryProblem();
        final var blockSizes = new int[NUM_BLOCKS];
        Arrays.fill(blockSizes, BLOCK_SIZE);
        final var fitter = new BlockLevenbergMarquardtGroupFitter(problem, problem, NUM_COMMON, blockSizes);
        fitter.fit();

        final var a = fitter.getA();
        for (var j = 0; j < NUM_COMMON; j++) {
            if (Math.abs(a[j] - problem.trueParams[j]) > ABSOLUTE_ERROR) {
                throw new IllegalStateException("common parameter " + j + " is " + a[j] + " instead of "
                        + problem.trueParams[j]);
            }
        }
        if (fitter.getCommonCovar() == null) {
            throw new IllegalStateException("covariance of the common parameters is missing");
        }
    }

    @Override
    public int getNumberOfGroups() {
        return NUM_BLOCKS / BLOCKS_PER_GROUP;
    }

    @Override
    public int getNumberOfBlocks(final int group) {
        return BLOCKS_PER_GROUP;
    }

    @Override
    public int getNumberOfSamples(final int group) {
        return BLOCKS_PER_GROUP * SAMPLES_PER_BLOCK;
    }

    @Override
    public BlockLevenbergMarquardtSampleGroup read(final int group) throws EvaluationException {
        final var seed = SEED + 1 + group;
        final var uniform = new UniformRandomizer(new Random(seed));
        final var gaussian = new Random(-seed);

        final var numSamples = getNumberOfSamples(group);
        final var sampleBlocks = new int[numSamples];
        final var commons = new int[numSamples][];
        final var y = new double[numSamples];
        final var sig = new double[numSamples];
        final var point = new double[DIMENSIONS];
        final var common = new double[CAMERA_SIZE];
        final var block = new double[BLOCK_SIZE];
        final var commonDerivatives = new double[CAMERA_SIZE];
        final var blockDerivatives = new double[BLOCK_SIZE];
        try {
            final var x = new Matrix(numSamples, DIMENSIONS);
            for (var i = 0; i < numSamples; i++) {
                sampleBlocks[i] = group * BLOCKS_PER_GROUP + i / SAMPLES_PER_BLOCK;
                final var camera = (sampleBlocks[i] + i % SAMPLES_PER_BLOCK) % NUM_CAMERAS;
                commons[i] = cameraParameters[camera];
                for (var d = 0; d < DIMENSIONS; d++) {
                    point[d] = uniform.nextDouble(-POINT_RANGE, POINT_RANGE);
                    x.setElementAt(i, d, point[d]);
                }
                System.arraycopy(trueParams, camera * CAMERA_SIZE, common, 0, CAMERA_SIZE);
                System.arraycopy(trueParams, NUM_COMMON + sampleBlocks[i] * BLOCK_SIZE, block, 0, BLOCK_SIZE);
                sig[i] = NOISE_SIGMA;
                y[i] = evaluate(group, i, sampleBlocks[i], point, common, block, commonDerivatives, blockDerivatives)
                        + NOISE_SIGMA * gaussian.nextGaussian();
            }
            return new BlockLevenbergMarquardtSampleGroup(sampleBlocks, commons, x, y, sig);
        } catch (final WrongSizeException e) {
            throw new EvaluationException(e);
        }
    }

    @Override
    public int getNumberOfDimensions() {
        return DIMENSIONS;
    }

    @Override
    public double[] createInitialParametersArray() {
        final var uniform = new UniformRandomizer(new Random(SEED - 1));
        final var initialParams = new double[trueParams.length];
        for (var j = 0; j < initialParams.length; j++) {
            initialParams[j] = trueParams[j] + uniform.nextDouble(-INITIAL_ERROR, INITIAL_ERROR);
        }
        return initialParams;
    }

    @Override
    public double evaluate(final int group, final int i, final int block, final double[] point,
                           final double[] commonParams, final double[] blockParams, final double[] commonDerivatives,
                           final double[] blockDerivatives) {
        var value = blockParams[0] * point[CAMERA_SIZE] + WEIGHT * blockParams[0] * blockParams[0]
                + blockParams[1] * point[CAMERA_SIZE + 1] + blockParams[2] * point[CAMERA_SIZE + 2]
                + WEIGHT * commonParams[0] * blockParams[0] * point[0];
        blockDerivatives[0] = point[CAMERA_SIZE] + 2.0 * WEIGHT * blockParams[0]
                + WEIGHT * commonParams[0] * point[0];
        blockDerivatives[1] = point[CAMERA_SIZE + 1];
        blockDerivatives[2] = point[CAMERA_SIZE + 2];
        for (var c = 0; c < CAMERA_SIZE; c++) {
            value += commonParams[c] * point[c] + WEIGHT * commonParams[c] * commonParams[c] * point[c];
            commonDerivatives[c] = point[c] + 2.0 * WEIGHT * commonParams[c] * point[c];
        }
        commonDerivatives[0] += WEIGHT * blockParams[0] * point[0];
        return value;
    }
}
