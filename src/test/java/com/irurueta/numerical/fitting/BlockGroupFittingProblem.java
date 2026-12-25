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

import java.util.ArrayList;
import java.util.List;
import java.util.Random;
import java.util.concurrent.atomic.AtomicInteger;
import java.util.stream.IntStream;

import static org.mockito.ArgumentMatchers.anyInt;
import static org.mockito.Mockito.mock;
import static org.mockito.Mockito.when;

/**
 * Seeded synthetic problem with noise, nonlinear and well conditioned, where the common parameters are those of a number
 * of cameras, each sample uses the parameters of one camera and belongs to one block of 3 parameters. It can be provided
 * to {@link BlockLevenbergMarquardtMultiDimensionFitter} and to {@link BlockLevenbergMarquardtGroupFitter}.
 * <p>
 * Each sample has a point p, and depends on the camera parameters c it uses and on the block parameters b:
 * <pre>
 *     y = sum(c[j] p[j] + 0.1 c[j]^2 p[j]) + 0.1 c[0] b0 p[0] + b0 p[6] + 0.1 b0^2 + b1 p[7] + b2 p[8]
 * </pre>
 */
final class BlockGroupFittingProblem {

    /**
     * Number of parameters of a camera.
     */
    static final int CAMERA_SIZE = 6;

    /**
     * Number of parameters of a block.
     */
    static final int BLOCK_SIZE = 3;

    /**
     * Number of dimensions of the points.
     */
    static final int DIMENSIONS = CAMERA_SIZE + BLOCK_SIZE;

    /**
     * Number of parameters used by a sample that does not use all those of its camera.
     */
    private static final int REDUCED_CAMERA_SIZE = 4;

    /**
     * One of every this number of samples does not use all the parameters of its camera, in the varied problem.
     */
    private static final int REDUCED_PERIOD = 3;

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
     * Number of cameras.
     */
    private final int numCameras;

    /**
     * Number of blocks.
     */
    private final int numBlocks;

    /**
     * Number of samples of each block.
     */
    private final int samplesPerBlock;

    /**
     * Common parameters used by each sample, in the order they are given to the evaluator.
     */
    private final int[][] used;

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
     * True parameters.
     */
    private final double[] trueParams;

    /**
     * Initial parameters.
     */
    private final double[] initialParams;

    /**
     * Number of evaluations made by all the evaluators of this problem.
     */
    private final AtomicInteger evaluations = new AtomicInteger();

    /**
     * Creates a problem. Samples are sorted by block.
     *
     * @param seed            seed of the random generators.
     * @param numCameras      number of cameras.
     * @param numBlocks       number of blocks.
     * @param samplesPerBlock number of samples of each block.
     * @param varied          true if the common parameters of each sample are shuffled and some samples only use part
     *                        of those of their camera.
     * @param initialError    maximum difference between the initial and the true value of a parameter.
     */
    BlockGroupFittingProblem(final long seed, final int numCameras, final int numBlocks, final int samplesPerBlock,
                             final boolean varied, final double initialError) {
        final var uniform = new UniformRandomizer(new Random(seed));
        final var gaussian = new Random(seed + 1);
        this.numCameras = numCameras;
        this.numBlocks = numBlocks;
        this.samplesPerBlock = samplesPerBlock;

        final var numParams = numCommon() + numBlocks * BLOCK_SIZE;
        trueParams = new double[numParams];
        initialParams = new double[numParams];
        for (var j = 0; j < numParams; j++) {
            trueParams[j] = uniform.nextDouble(-1.0, 1.0);
            initialParams[j] = trueParams[j] + uniform.nextDouble(-initialError, initialError);
        }

        final var numSamples = numBlocks * samplesPerBlock;
        used = new int[numSamples][];
        points = new double[numSamples][DIMENSIONS];
        y = new double[numSamples];
        sig = new double[numSamples];
        for (var i = 0; i < numSamples; i++) {
            final var block = blockOf(i);
            final var camera = (block + i % samplesPerBlock) % numCameras;
            used[i] = cameraParameters(uniform, camera, varied, i);
            for (var d = 0; d < DIMENSIONS; d++) {
                points[i][d] = uniform.nextDouble(-POINT_RANGE, POINT_RANGE);
            }
            final var values = new double[used[i].length];
            for (var c = 0; c < values.length; c++) {
                values[c] = trueParams[used[i][c]];
            }
            final var offset = offset(block);
            final var value = evaluate(i, values,
                    new double[]{trueParams[offset], trueParams[offset + 1], trueParams[offset + 2]},
                    new double[values.length], new double[BLOCK_SIZE]);
            sig[i] = NOISE_SIGMA * uniform.nextDouble(1.0, 2.0);
            y[i] = value + sig[i] * gaussian.nextGaussian();
        }
    }

    /**
     * Gets number of common parameters.
     *
     * @return number of common parameters.
     */
    int numCommon() {
        return numCameras * CAMERA_SIZE;
    }

    /**
     * Gets number of parameters of each block.
     *
     * @return block sizes.
     */
    int[] blockSizes() {
        return IntStream.range(0, numBlocks).map(b -> BLOCK_SIZE).toArray();
    }

    /**
     * Gets number of samples.
     *
     * @return number of samples.
     */
    int numSamples() {
        return y.length;
    }

    /**
     * Gets position of the first parameter of a block.
     *
     * @param block position of the block.
     * @return offset of the block.
     */
    int offset(final int block) {
        return numCommon() + block * BLOCK_SIZE;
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
     * Gets number of evaluations made by all the evaluators of this problem since it was last reset.
     *
     * @return counter of evaluations, which can be reset.
     */
    AtomicInteger evaluations() {
        return evaluations;
    }

    /**
     * Creates the block fitter of multi dimension functions for this problem.
     *
     * @return block fitter.
     * @throws WrongSizeException if the points cannot be created.
     */
    BlockLevenbergMarquardtMultiDimensionFitter denseFitter() throws WrongSizeException {
        final var x = new Matrix(numSamples(), DIMENSIONS);
        final var sampleBlocks = new int[numSamples()];
        for (var i = 0; i < numSamples(); i++) {
            sampleBlocks[i] = blockOf(i);
            for (var d = 0; d < DIMENSIONS; d++) {
                x.setElementAt(i, d, points[i][d]);
            }
        }
        return new BlockLevenbergMarquardtMultiDimensionFitter(new DenseEvaluator(), x, y.clone(), sig.clone(),
                numCommon(), blockSizes(), sampleBlocks);
    }

    /**
     * Creates the fitter that reads this problem by groups.
     *
     * @param blocksPerGroup number of blocks of each group. The last one may have fewer.
     * @param withList       true if the groups list the common parameters of each sample.
     * @return fitter reading this problem.
     * @throws WrongSizeException  if a group cannot be created.
     * @throws EvaluationException never, since the reader is a mock.
     */
    BlockLevenbergMarquardtGroupFitter groupFitter(final int blocksPerGroup, final boolean withList)
            throws WrongSizeException, EvaluationException {
        return new BlockLevenbergMarquardtGroupFitter(evaluator(blocksPerGroup, withList),
                reader(blocksPerGroup, withList), numCommon(), blockSizes());
    }

    /**
     * Creates a reader of the groups of this problem, which is a mock so that readings can be verified.
     *
     * @param blocksPerGroup number of blocks of each group.
     * @param withList       true if the groups list the common parameters of each sample.
     * @return reader of the problem.
     * @throws WrongSizeException  if a group cannot be created.
     * @throws EvaluationException never, since the reader is a mock.
     */
    BlockLevenbergMarquardtGroupReader reader(final int blocksPerGroup, final boolean withList)
            throws WrongSizeException, EvaluationException {
        final var groups = new ArrayList<BlockLevenbergMarquardtSampleGroup>();
        for (var g = 0; g < numGroups(blocksPerGroup); g++) {
            groups.add(group(g, blocksPerGroup, withList));
        }
        final var reader = mock(BlockLevenbergMarquardtGroupReader.class);
        when(reader.getNumberOfGroups()).thenReturn(groups.size());
        when(reader.getNumberOfBlocks(anyInt())).thenAnswer(invocation -> {
            final int group = invocation.getArgument(0);
            return Math.min(blocksPerGroup, numBlocks - group * blocksPerGroup);
        });
        when(reader.getNumberOfSamples(anyInt())).thenAnswer(invocation ->
                groups.get(invocation.getArgument(0)).getNumberOfSamples());
        when(reader.read(anyInt())).thenAnswer(invocation -> groups.get(invocation.getArgument(0)));
        return reader;
    }

    /**
     * Gets number of groups.
     *
     * @param blocksPerGroup number of blocks of each group.
     * @return number of groups.
     */
    int numGroups(final int blocksPerGroup) {
        return (numBlocks + blocksPerGroup - 1) / blocksPerGroup;
    }

    /**
     * Creates the samples of a group. Samples of different blocks are interleaved.
     *
     * @param group          position of the group.
     * @param blocksPerGroup number of blocks of each group.
     * @param withList       true if the group lists the common parameters of each sample.
     * @return samples of the group.
     * @throws WrongSizeException if the points cannot be created.
     */
    BlockLevenbergMarquardtSampleGroup group(final int group, final int blocksPerGroup, final boolean withList)
            throws WrongSizeException {
        final var samples = samplesOfGroup(group, blocksPerGroup);
        final var sampleBlocks = new int[samples.length];
        final var lists = new int[samples.length][];
        final var x = new Matrix(samples.length, DIMENSIONS);
        final var values = new double[samples.length];
        final var deviations = new double[samples.length];
        for (var i = 0; i < samples.length; i++) {
            final var sample = samples[i];
            sampleBlocks[i] = blockOf(sample);
            lists[i] = used[sample];
            for (var d = 0; d < DIMENSIONS; d++) {
                x.setElementAt(i, d, points[sample][d]);
            }
            values[i] = y[sample];
            deviations[i] = sig[sample];
        }
        return new BlockLevenbergMarquardtSampleGroup(sampleBlocks, withList ? lists : null, x, values, deviations);
    }

    /**
     * Creates the evaluator of the group fitter.
     *
     * @param blocksPerGroup number of blocks of each group.
     * @param withList       true if the groups list the common parameters of each sample.
     * @return evaluator of the problem.
     */
    BlockLevenbergMarquardtGroupFunctionEvaluator evaluator(final int blocksPerGroup, final boolean withList) {
        final var samples = new ArrayList<int[]>();
        for (var g = 0; g < numGroups(blocksPerGroup); g++) {
            samples.add(samplesOfGroup(g, blocksPerGroup));
        }
        return new GroupEvaluator(samples, withList);
    }

    /**
     * Gets the samples of a group, taking one sample of each block at a time.
     *
     * @param group          position of the group.
     * @param blocksPerGroup number of blocks of each group.
     * @return positions of the samples.
     */
    private int[] samplesOfGroup(final int group, final int blocksPerGroup) {
        final var first = group * blocksPerGroup;
        final var end = Math.min(first + blocksPerGroup, numBlocks);
        return IntStream.range(0, samplesPerBlock)
                .flatMap(s -> IntStream.range(first, end).map(b -> b * samplesPerBlock + s))
                .toArray();
    }

    /**
     * Gets block of a sample.
     *
     * @param sample position of the sample.
     * @return position of its block.
     */
    private int blockOf(final int sample) {
        return sample / samplesPerBlock;
    }

    /**
     * Selects the common parameters used by a sample.
     *
     * @param uniform random generator.
     * @param camera  camera of the sample.
     * @param varied  true if parameters are shuffled and some are not used.
     * @param sample  position of the sample.
     * @return positions of the common parameters.
     */
    private static int[] cameraParameters(final UniformRandomizer uniform, final int camera, final boolean varied,
                                          final int sample) {
        final var parameters = new ArrayList<Integer>(
                IntStream.range(camera * CAMERA_SIZE, (camera + 1) * CAMERA_SIZE).boxed().toList());
        if (!varied) {
            return toArray(parameters);
        }

        final var shuffled = new ArrayList<Integer>();
        while (!parameters.isEmpty()) {
            shuffled.add(parameters.remove(uniform.nextInt(0, parameters.size())));
        }
        return toArray(sample % REDUCED_PERIOD == 0 ? shuffled.subList(0, REDUCED_CAMERA_SIZE) : shuffled);
    }

    /**
     * Converts a list into an array.
     *
     * @param values values.
     * @return array of values.
     */
    private static int[] toArray(final List<Integer> values) {
        return values.stream().mapToInt(Integer::intValue).toArray();
    }

    /**
     * Evaluates the function at a sample.
     *
     * @param sample            position of the sample.
     * @param common            values of the common parameters used by the sample.
     * @param block             values of the block parameters.
     * @param commonDerivatives derivatives respect to the common parameters used by the sample.
     * @param blockDerivatives  derivatives respect to the block parameters.
     * @return function value.
     */
    private double evaluate(final int sample, final double[] common, final double[] block,
                            final double[] commonDerivatives, final double[] blockDerivatives) {
        final var p = points[sample];
        var value = block[0] * p[CAMERA_SIZE] + WEIGHT * block[0] * block[0] + block[1] * p[CAMERA_SIZE + 1]
                + block[2] * p[CAMERA_SIZE + 2];
        blockDerivatives[0] = p[CAMERA_SIZE] + 2.0 * WEIGHT * block[0];
        blockDerivatives[1] = p[CAMERA_SIZE + 1];
        blockDerivatives[2] = p[CAMERA_SIZE + 2];
        for (var c = 0; c < common.length; c++) {
            final var j = used[sample][c] % CAMERA_SIZE;
            value += common[c] * p[j] + WEIGHT * common[c] * common[c] * p[j];
            commonDerivatives[c] = p[j] + 2.0 * WEIGHT * common[c] * p[j];
            if (j == 0) {
                value += WEIGHT * common[c] * block[0] * p[0];
                commonDerivatives[c] += WEIGHT * block[0] * p[0];
                blockDerivatives[0] += WEIGHT * common[c] * p[0];
            }
        }
        return value;
    }

    /**
     * Evaluates a sample given all common parameters, placing the derivatives at the positions of the parameters.
     *
     * @param sample            position of the sample.
     * @param commonParams      all common parameters.
     * @param blockParams       block parameters.
     * @param commonDerivatives derivatives respect to all common parameters.
     * @param blockDerivatives  derivatives respect to the block parameters.
     * @return function value.
     */
    private double evaluateDense(final int sample, final double[] commonParams, final double[] blockParams,
                                 final double[] commonDerivatives, final double[] blockDerivatives) {
        final var positions = used[sample];
        final var values = new double[positions.length];
        final var derivatives = new double[positions.length];
        for (var c = 0; c < positions.length; c++) {
            values[c] = commonParams[positions[c]];
        }
        final var value = evaluate(sample, values, blockParams, derivatives, blockDerivatives);
        for (var j = 0; j < commonDerivatives.length; j++) {
            commonDerivatives[j] = 0.0;
        }
        for (var c = 0; c < positions.length; c++) {
            commonDerivatives[positions[c]] = derivatives[c];
        }
        return value;
    }

    /**
     * Evaluator of the block fitter of multi dimension functions.
     */
    private final class DenseEvaluator implements BlockLevenbergMarquardtMultiDimensionFunctionEvaluator {

        @Override
        public int getNumberOfDimensions() {
            return DIMENSIONS;
        }

        @Override
        public double[] createInitialParametersArray() {
            return initialParams.clone();
        }

        @Override
        public double evaluate(final int i, final int block, final double[] point, final double[] commonParams,
                               final double[] blockParams, final double[] commonDerivatives,
                               final double[] blockDerivatives) {
            evaluations.incrementAndGet();
            return evaluateDense(i, commonParams, blockParams, commonDerivatives, blockDerivatives);
        }
    }

    /**
     * Evaluator of the group fitter.
     */
    private final class GroupEvaluator implements BlockLevenbergMarquardtGroupFunctionEvaluator {

        /**
         * Samples of each group.
         */
        private final List<int[]> samples;

        /**
         * True if the groups list the common parameters of each sample.
         */
        private final boolean withList;

        /**
         * Constructor.
         *
         * @param samples  samples of each group.
         * @param withList true if the groups list the common parameters of each sample.
         */
        private GroupEvaluator(final List<int[]> samples, final boolean withList) {
            this.samples = samples;
            this.withList = withList;
        }

        @Override
        public int getNumberOfDimensions() {
            return DIMENSIONS;
        }

        @Override
        public double[] createInitialParametersArray() {
            return initialParams.clone();
        }

        @Override
        public double evaluate(final int group, final int i, final int block, final double[] point,
                               final double[] commonParams, final double[] blockParams,
                               final double[] commonDerivatives, final double[] blockDerivatives) {
            evaluations.incrementAndGet();
            final var sample = samples.get(group)[i];
            return withList
                    ? BlockGroupFittingProblem.this.evaluate(sample, commonParams, blockParams, commonDerivatives,
                            blockDerivatives)
                    : evaluateDense(sample, commonParams, blockParams, commonDerivatives, blockDerivatives);
        }
    }
}
