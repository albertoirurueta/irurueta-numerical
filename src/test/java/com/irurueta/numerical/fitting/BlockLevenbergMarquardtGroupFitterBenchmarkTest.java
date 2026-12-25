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

import com.irurueta.algebra.WrongSizeException;
import com.irurueta.numerical.EvaluationException;
import com.irurueta.numerical.NotReadyException;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.condition.EnabledIfSystemProperty;

import java.util.Arrays;
import java.util.Locale;
import java.util.logging.Level;
import java.util.logging.Logger;

import static org.junit.jupiter.api.Assertions.assertArrayEquals;
import static org.junit.jupiter.api.Assertions.assertTrue;

/**
 * Opt-in benchmark comparing the time per pass of {@link BlockLevenbergMarquardtGroupFitter} with the one of
 * {@link BlockLevenbergMarquardtMultiDimensionFitter}, on a problem where each sample uses few of the common parameters.
 * It is run with {@code -Dirurueta.benchmark=true}.
 * <p>
 * Covariances are turned off in both fitters, so that the measured time is the one of the passes over the samples.
 */
@EnabledIfSystemProperty(named = "irurueta.benchmark", matches = "true")
class BlockLevenbergMarquardtGroupFitterBenchmarkTest {

    /**
     * Logger used to report the measured times.
     */
    private static final Logger LOGGER = Logger.getLogger(
            BlockLevenbergMarquardtGroupFitterBenchmarkTest.class.getName());

    /**
     * Seed of the random generators.
     */
    private static final long SEED = 78L;

    /**
     * Number of cameras, which gives 600 common parameters.
     */
    private static final int NUM_CAMERAS = 100;

    /**
     * Number of blocks.
     */
    private static final int NUM_BLOCKS = 2000;

    /**
     * Number of samples of each block.
     */
    private static final int SAMPLES_PER_BLOCK = 10;

    /**
     * Maximum error of the initial parameters.
     */
    private static final double INITIAL_ERROR = 0.1;

    /**
     * Maximum error of the estimated common parameters, which checks that the problem converges.
     */
    private static final double ABSOLUTE_ERROR = 1e-2;

    /**
     * Number of measured fits of each fitter. It is odd, so that the median is one of the measures.
     */
    private static final int MEASURED_RUNS = 3;

    /**
     * Maximum ratio between the times per pass of the group fitter and of the block fitter.
     */
    private static final double MAX_TIME_RATIO = 0.2;

    /**
     * Number of nanoseconds in a millisecond.
     */
    private static final double NANOS_PER_MILLI = 1e6;

    /**
     * Fits a problem with 600 common parameters, of which each sample uses 6, and 2000 blocks of 3 parameters with 10
     * samples each, and expects the time per pass of the group fitter to be at most a fifth of the one of the block
     * fitter.
     *
     * @throws FittingException    if fitting fails.
     * @throws NotReadyException   if a fitter is not ready.
     * @throws WrongSizeException  if matrices cannot be created.
     * @throws EvaluationException if the function cannot be evaluated.
     */
    @Test
    void fit_whenSamplesUseFewCommonParameters_takesAtMostAFifthOfTheTimePerPass()
            throws FittingException, NotReadyException, WrongSizeException, EvaluationException {
        final var problem = new BlockGroupFittingProblem(SEED, NUM_CAMERAS, NUM_BLOCKS, SAMPLES_PER_BLOCK, false,
                INITIAL_ERROR);
        final var group = problem.group(0, NUM_BLOCKS, true);
        final var reader = BlockLevenbergMarquardtGroupReader.of(group, NUM_BLOCKS);
        final var evaluator = problem.evaluator(NUM_BLOCKS, true);

        // warm up
        timeBlockFitter(problem);
        timeGroupFitter(problem, evaluator, reader);

        final var blockTimes = new double[MEASURED_RUNS];
        final var groupTimes = new double[MEASURED_RUNS];
        for (var run = 0; run < MEASURED_RUNS; run++) {
            blockTimes[run] = timeBlockFitter(problem);
            groupTimes[run] = timeGroupFitter(problem, evaluator, reader);
        }
        Arrays.sort(blockTimes);
        Arrays.sort(groupTimes);
        final var blockTime = blockTimes[MEASURED_RUNS / 2];
        final var groupTime = groupTimes[MEASURED_RUNS / 2];

        LOGGER.log(Level.INFO, () -> String.format(Locale.ROOT,
                "median time per pass of %d runs: block fitter %.1f ms, group fitter %.1f ms, ratio %.4f",
                MEASURED_RUNS, blockTime / NANOS_PER_MILLI, groupTime / NANOS_PER_MILLI, groupTime / blockTime));
        assertTrue(groupTime <= MAX_TIME_RATIO * blockTime, () -> "time ratio is " + groupTime / blockTime);
    }

    /**
     * Fits the problem with the block fitter and measures its time per pass.
     *
     * @param problem problem to be fitted.
     * @return time per pass, expressed in nanoseconds.
     * @throws FittingException   if fitting fails.
     * @throws NotReadyException  if the fitter is not ready.
     * @throws WrongSizeException if matrices cannot be created.
     */
    private static double timeBlockFitter(final BlockGroupFittingProblem problem)
            throws FittingException, NotReadyException, WrongSizeException {
        final var fitter = problem.denseFitter();
        fitter.setCovarianceEnabled(false);
        problem.evaluations().set(0);

        final var start = System.nanoTime();
        fitter.fit();
        final var elapsed = System.nanoTime() - start;

        return timePerPass("block fitter", problem, fitter.getA(), elapsed);
    }

    /**
     * Fits the problem with the group fitter, reading a single group, and measures its time per pass.
     *
     * @param problem   problem to be fitted.
     * @param evaluator evaluator of the problem.
     * @param reader    reader of the single group.
     * @return time per pass, expressed in nanoseconds.
     * @throws FittingException  if fitting fails.
     * @throws NotReadyException if the fitter is not ready.
     */
    private static double timeGroupFitter(final BlockGroupFittingProblem problem,
                                          final BlockLevenbergMarquardtGroupFunctionEvaluator evaluator,
                                          final BlockLevenbergMarquardtGroupReader reader)
            throws FittingException, NotReadyException {
        final var fitter = new BlockLevenbergMarquardtGroupFitter(evaluator, reader, problem.numCommon(),
                problem.blockSizes());
        fitter.setCovarianceEnabled(false);
        problem.evaluations().set(0);

        final var start = System.nanoTime();
        fitter.fit();
        final var elapsed = System.nanoTime() - start;

        return timePerPass("group fitter", problem, fitter.getA(), elapsed);
    }

    /**
     * Checks that a fit converged and divides its time by the number of passes over the samples.
     *
     * @param name    name of the fitter.
     * @param problem fitted problem.
     * @param a       estimated parameters.
     * @param elapsed time of the fit, expressed in nanoseconds.
     * @return time per pass, expressed in nanoseconds.
     */
    private static double timePerPass(final String name, final BlockGroupFittingProblem problem, final double[] a,
                                      final long elapsed) {
        assertArrayEquals(Arrays.copyOf(problem.trueParams(), problem.numCommon()),
                Arrays.copyOf(a, problem.numCommon()), ABSOLUTE_ERROR);
        final var passes = (double) problem.evaluations().get() / problem.numSamples();
        LOGGER.log(Level.INFO, () -> String.format(Locale.ROOT, "%s: %.1f ms, %.0f passes", name,
                elapsed / NANOS_PER_MILLI, passes));
        return elapsed / passes;
    }
}
