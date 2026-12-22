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
import java.util.Locale;
import java.util.Random;
import java.util.logging.Level;
import java.util.logging.Logger;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.condition.EnabledIfSystemProperty;

import static org.junit.jupiter.api.Assertions.assertArrayEquals;
import static org.junit.jupiter.api.Assertions.assertTrue;

/**
 * Opt-in benchmark of {@link BlockLevenbergMarquardtMultiVariateFitter}, which measures the time per pass of
 * {@code fit()} for an increasing number of blocks. It only runs when the system property {@code irurueta.benchmark}
 * is {@code true}:
 * <pre>
 *     mvn test -Dtest=BlockLevenbergMarquardtMultiVariateFitterBenchmarkTest -Dirurueta.benchmark=true
 * </pre>
 */
@EnabledIfSystemProperty(named = "irurueta.benchmark", matches = "true")
class BlockLevenbergMarquardtMultiVariateFitterBenchmarkTest {

    /**
     * Logger used to report the measured times.
     */
    private static final Logger LOGGER = Logger.getLogger(
            BlockLevenbergMarquardtMultiVariateFitterBenchmarkTest.class.getName());

    /**
     * Seed of the random generators.
     */
    private static final long SEED = 68L;

    /**
     * Number of common parameters.
     */
    private static final int NUM_COMMON = 7;

    /**
     * Number of parameters of each block.
     */
    private static final int BLOCK_SIZE = 6;

    /**
     * Number of samples of each block.
     */
    private static final int SAMPLES_PER_BLOCK = 44;

    /**
     * Smallest number of blocks.
     */
    private static final int SMALL_NUM_BLOCKS = 20;

    /**
     * Number of blocks used as reference of the scaling.
     */
    private static final int MEDIUM_NUM_BLOCKS = 100;

    /**
     * Largest number of blocks.
     */
    private static final int LARGE_NUM_BLOCKS = 500;

    /**
     * Maximum ratio between the times per pass of the largest and the reference number of blocks.
     */
    private static final double MAX_TIME_RATIO = 10.0;

    /**
     * Number of fits of each size run before measuring.
     */
    private static final int WARM_UP_RUNS = 20;

    /**
     * Number of measured fits of each size. It is odd, so that the median is one of the measures.
     */
    private static final int MEASURED_RUNS = 11;

    /**
     * Number of dimensions of each point.
     */
    private static final int NUM_DIMENSIONS = 2;

    /**
     * Maximum error of the initial parameters.
     */
    private static final double INITIAL_ERROR = 0.1;

    /**
     * Standard deviation of the noise.
     */
    private static final double NOISE_SIGMA = 1e-3;

    /**
     * Maximum error of the estimated common parameters, which checks that the problem converges.
     */
    private static final double ABSOLUTE_ERROR = 1e-2;

    /**
     * Number of nanoseconds in a millisecond.
     */
    private static final double NANOS_PER_MILLI = 1e6;

    /**
     * True common parameters.
     */
    private static final double[] TRUE_COMMON = {0.5, -0.7, 0.8, -0.4, 0.9, 1.2, 0.3};

    /**
     * Fits problems of 20, 100 and 500 blocks and expects the time per pass for 500 blocks to be at most 10 times the
     * one for 100 blocks.
     *
     * @throws FittingException    if fitting fails.
     * @throws NotReadyException   if the fitter is not ready.
     * @throws WrongSizeException  if matrices cannot be created.
     * @throws EvaluationException if the function cannot be evaluated.
     */
    @Test
    void fit_whenNumberOfBlocksGrows_timePerPassGrowsAtMostLinearly()
            throws FittingException, NotReadyException, WrongSizeException, EvaluationException {
        final var small = new Problem(SMALL_NUM_BLOCKS);
        final var medium = new Problem(MEDIUM_NUM_BLOCKS);
        final var large = new Problem(LARGE_NUM_BLOCKS);
        for (var run = 0; run < WARM_UP_RUNS; run++) {
            small.timePerPass();
            medium.timePerPass();
            large.timePerPass();
        }

        final var smallTime = medianTimePerPass(small);
        final var mediumTime = medianTimePerPass(medium);
        final var largeTime = medianTimePerPass(large);

        LOGGER.log(Level.INFO, () -> String.format(Locale.ROOT,
                "median time per pass: %d blocks %.3f ms, %d blocks %.3f ms, %d blocks %.3f ms",
                SMALL_NUM_BLOCKS, smallTime / NANOS_PER_MILLI, MEDIUM_NUM_BLOCKS, mediumTime / NANOS_PER_MILLI,
                LARGE_NUM_BLOCKS, largeTime / NANOS_PER_MILLI));
        assertTrue(largeTime <= MAX_TIME_RATIO * mediumTime,
                () -> "time ratio is " + largeTime / mediumTime);
    }

    /**
     * Computes the median time per pass of several fits of a problem.
     *
     * @param problem problem to be fitted.
     * @return median time per pass, expressed in nanoseconds.
     * @throws FittingException  if fitting fails.
     * @throws NotReadyException if the fitter is not ready.
     */
    private static double medianTimePerPass(final Problem problem) throws FittingException, NotReadyException {
        final var times = new double[MEASURED_RUNS];
        for (var run = 0; run < MEASURED_RUNS; run++) {
            times[run] = problem.timePerPass();
        }
        Arrays.sort(times);
        return times[MEASURED_RUNS / 2];
    }

    /**
     * Seeded synthetic problem with a single output per sample, which is also its own evaluator. For a point (u, v),
     * common parameters c and block parameters p:
     * <pre>
     *     q = p0 + p1 u + p2 u v + p3 u^3 + p4 v^3 + p5 u^2 v
     *     y = exp(c0 u) + c1 v + c2 u^2 + c3 v^2 + c4 sin(c5 u + v) + (1 + c6 v) q
     * </pre>
     * Evaluation does not allocate memory, so that the measured time is dominated by the solver.
     */
    private static final class Problem implements BlockLevenbergMarquardtMultiVariateFunctionEvaluator {

        /**
         * Number of samples.
         */
        private final int numSamples;

        /**
         * Initial parameters.
         */
        private final double[] initialParams;

        /**
         * Basis functions of the block parameters at the point being evaluated.
         */
        private final double[] basis = new double[BLOCK_SIZE];

        /**
         * Fitter of this problem.
         */
        private final BlockLevenbergMarquardtMultiVariateFitter fitter;

        /**
         * Number of calls to the evaluator.
         */
        private long calls;

        /**
         * Creates a problem. Samples of different blocks are interleaved.
         *
         * @param numBlocks number of blocks.
         * @throws WrongSizeException  if matrices cannot be created.
         * @throws EvaluationException if the function cannot be evaluated.
         */
        private Problem(final int numBlocks) throws WrongSizeException, EvaluationException {
            final var uniform = new UniformRandomizer(new Random(SEED));
            final var gaussian = new Random(SEED + 1);
            numSamples = numBlocks * SAMPLES_PER_BLOCK;

            final var numParams = NUM_COMMON + numBlocks * BLOCK_SIZE;
            final var trueParams = Arrays.copyOf(TRUE_COMMON, numParams);
            for (var j = NUM_COMMON; j < numParams; j++) {
                trueParams[j] = uniform.nextDouble(-1.0, 1.0);
            }
            initialParams = new double[numParams];
            for (var j = 0; j < numParams; j++) {
                initialParams[j] = trueParams[j] + uniform.nextDouble(-INITIAL_ERROR, INITIAL_ERROR);
            }

            final var x = new Matrix(numSamples, NUM_DIMENSIONS);
            final var y = new Matrix(numSamples, 1);
            final var sampleBlocks = new int[numSamples];
            final var point = new double[NUM_DIMENSIONS];
            final var result = new double[1];
            final var commonJacobian = new Matrix(1, NUM_COMMON);
            final var blockJacobian = new Matrix(1, BLOCK_SIZE);
            for (var i = 0; i < numSamples; i++) {
                final var block = i % numBlocks;
                sampleBlocks[i] = block;
                for (var d = 0; d < NUM_DIMENSIONS; d++) {
                    point[d] = uniform.nextDouble(-1.0, 1.0);
                    x.setElementAt(i, d, point[d]);
                }
                final var offset = NUM_COMMON + block * BLOCK_SIZE;
                evaluate(i, block, point, result, TRUE_COMMON,
                        Arrays.copyOfRange(trueParams, offset, offset + BLOCK_SIZE), commonJacobian, blockJacobian);
                y.setElementAt(i, 0, result[0] + NOISE_SIGMA * gaussian.nextGaussian());
            }

            final var blockSizes = new int[numBlocks];
            Arrays.fill(blockSizes, BLOCK_SIZE);
            fitter = new BlockLevenbergMarquardtMultiVariateFitter(this, x, y, NOISE_SIGMA, NUM_COMMON, blockSizes,
                    sampleBlocks);
        }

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
            return 1;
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
         * Evaluates the function and its Jacobians.
         *
         * @param i              sample.
         * @param block          block of the sample.
         * @param point          point (u, v).
         * @param result         function value.
         * @param commonParams   common parameters.
         * @param blockParams    block parameters.
         * @param commonJacobian Jacobian respect to the common parameters.
         * @param blockJacobian  Jacobian respect to the block parameters.
         */
        @Override
        public void evaluate(final int i, final int block, final double[] point, final double[] result,
                             final double[] commonParams, final double[] blockParams, final Matrix commonJacobian,
                             final Matrix blockJacobian) {
            calls++;
            final var u = point[0];
            final var v = point[1];
            basis[0] = 1.0;
            basis[1] = u;
            basis[2] = u * v;
            basis[3] = u * u * u;
            basis[4] = v * v * v;
            basis[5] = u * u * v;
            var q = 0.0;
            for (var k = 0; k < BLOCK_SIZE; k++) {
                q += blockParams[k] * basis[k];
            }
            final var exp = Math.exp(commonParams[0] * u);
            final var angle = commonParams[5] * u + v;
            final var sin = Math.sin(angle);
            final var factor = 1.0 + commonParams[6] * v;

            result[0] = exp + commonParams[1] * v + commonParams[2] * u * u + commonParams[3] * v * v
                    + commonParams[4] * sin + factor * q;

            commonJacobian.setElementAt(0, 0, u * exp);
            commonJacobian.setElementAt(0, 1, v);
            commonJacobian.setElementAt(0, 2, u * u);
            commonJacobian.setElementAt(0, 3, v * v);
            commonJacobian.setElementAt(0, 4, sin);
            commonJacobian.setElementAt(0, 5, commonParams[4] * u * Math.cos(angle));
            commonJacobian.setElementAt(0, 6, v * q);
            for (var k = 0; k < BLOCK_SIZE; k++) {
                blockJacobian.setElementAt(0, k, factor * basis[k]);
            }
        }

        /**
         * Fits the problem from its initial parameters and measures the time of {@code fit()} divided by the number
         * of passes over the samples. It also checks that the fit converges to the true common parameters.
         *
         * @return time per pass, expressed in nanoseconds.
         * @throws FittingException  if fitting fails.
         * @throws NotReadyException if the fitter is not ready.
         */
        private double timePerPass() throws FittingException, NotReadyException {
            // restores the initial parameters
            fitter.setFunctionEvaluator(this);
            calls = 0;

            final var start = System.nanoTime();
            fitter.fit();
            final var elapsed = System.nanoTime() - start;

            final var passes = (double) calls / numSamples;
            assertArrayEquals(TRUE_COMMON, Arrays.copyOf(fitter.getA(), NUM_COMMON), ABSOLUTE_ERROR);
            return elapsed / passes;
        }
    }
}
