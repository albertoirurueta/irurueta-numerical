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
import com.irurueta.algebra.Matrix;
import com.irurueta.numerical.EvaluationException;
import com.irurueta.numerical.NotReadyException;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.EnumSource;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Objects;
import java.util.function.Consumer;
import java.util.function.IntFunction;
import java.util.function.Supplier;
import java.util.stream.IntStream;

import static org.junit.jupiter.api.Assertions.*;

/**
 * Unit tests for the option of the three block fitters, such as
 * {@link BlockLevenbergMarquardtMultiDimensionFitter}, that turns the covariances off.
 */
class BlockLevenbergMarquardtCovarianceTest {

    /**
     * Seed of the random generators.
     */
    private static final long SEED = 78L;

    /**
     * Number of dimensions of the points of the single output problems.
     */
    private static final int DIMENSIONS = 1;

    /**
     * Number of parameters of each block of the single output problems.
     */
    private static final int[] SCALAR_BLOCK_SIZES = {3, 3, 3, 3};

    /**
     * Number of parameters of each block of the problem of several outputs. The last one has more parameters than the
     * outputs of a single sample.
     */
    private static final int[] VARIATE_BLOCK_SIZES = {3, 3, 3, 6};

    /**
     * Number of samples of each block of the problem of several outputs.
     */
    private static final int VARIATE_SAMPLES_PER_BLOCK = 12;

    /**
     * Block that loses most of its samples.
     */
    private static final int DEFICIENT_BLOCK = 3;

    /**
     * Number of samples of the deficient block of the single output problems, lower than its number of parameters.
     */
    private static final int SCALAR_DEFICIENT_SAMPLES = 2;

    /**
     * Number of samples of the deficient block of the problem of several outputs.
     */
    private static final int VARIATE_DEFICIENT_SAMPLES = 1;

    /**
     * Maximum difference between an estimated and a true parameter.
     */
    private static final double SOLUTION_ERROR = 5e-2;

    /**
     * Verifies that a new fitter computes the covariances.
     *
     * @param kind fitter being tested.
     * @throws AlgebraException    if matrices cannot be created.
     * @throws EvaluationException if the function cannot be evaluated.
     */
    @ParameterizedTest
    @EnumSource(Kind.class)
    void isCovarianceEnabled_whenNewFitter_returnsTrue(final Kind kind)
            throws AlgebraException, EvaluationException {
        final var subject = createSubject(kind, false);

        assertTrue(subject.enabled().get());
    }

    /**
     * Verifies that a block having fewer samples than parameters makes the fit fail when covariances are computed.
     *
     * @param kind fitter being tested.
     * @throws AlgebraException    if matrices cannot be created.
     * @throws EvaluationException if the function cannot be evaluated.
     */
    @ParameterizedTest
    @EnumSource(Kind.class)
    void fit_whenDeficientBlockAndCovarianceEnabled_throwsFittingException(final Kind kind)
            throws AlgebraException, EvaluationException {
        final var subject = createSubject(kind, true);

        final var exception = assertThrows(FittingException.class, subject.fitter()::fit);

        assertEquals("singular system for block " + DEFICIENT_BLOCK, exception.getMessage());
    }

    /**
     * Verifies that a block having fewer samples than parameters does not prevent the fit when covariances are
     * disabled, and that the parameters determined by the samples are estimated.
     *
     * @param kind fitter being tested.
     * @throws AlgebraException    if matrices cannot be created.
     * @throws EvaluationException if the function cannot be evaluated.
     * @throws FittingException    if fitting fails.
     * @throws NotReadyException   if the fitter is not ready.
     */
    @ParameterizedTest
    @EnumSource(Kind.class)
    void fit_whenDeficientBlockAndCovarianceDisabled_estimatesDeterminedParameters(final Kind kind)
            throws AlgebraException, EvaluationException, FittingException, NotReadyException {
        final var subject = createSubject(kind, true);
        subject.setEnabled().accept(false);

        subject.fitter().fit();

        final var a = subject.parameters().get();
        final var determined = subject.deficientOffset();
        assertFalse(subject.enabled().get());
        assertArrayEquals(Arrays.copyOf(subject.trueParams(), determined), Arrays.copyOf(a, determined),
                SOLUTION_ERROR);
    }

    /**
     * Verifies that disabling the covariances of a regular problem gives exactly the same parameters, chi square and
     * mean square error, and no covariances.
     *
     * @param kind fitter being tested.
     * @throws AlgebraException    if matrices cannot be created.
     * @throws EvaluationException if the function cannot be evaluated.
     * @throws FittingException    if fitting fails.
     * @throws NotReadyException   if the fitter is not ready.
     */
    @ParameterizedTest
    @EnumSource(Kind.class)
    void fit_whenRegularProblemAndCovarianceDisabled_givesSameSolutionWithoutCovariances(final Kind kind)
            throws AlgebraException, EvaluationException, FittingException, NotReadyException {
        final var expected = createSubject(kind, false);
        expected.fitter().fit();
        final var subject = createSubject(kind, false);
        subject.setEnabled().accept(false);

        subject.fitter().fit();

        assertArrayEquals(expected.parameters().get(), subject.parameters().get());
        assertEquals(expected.chisq().get(), subject.chisq().get());
        assertEquals(expected.mse().get(), subject.mse().get());
        assertTrue(expected.covariances().get().stream().allMatch(Matrix.class::isInstance));
        assertTrue(subject.covariances().get().stream().allMatch(Objects::isNull));
    }

    /**
     * Creates a fitter along with the access to the members being tested.
     *
     * @param kind      fitter being created.
     * @param deficient true if the last block must have fewer samples than parameters.
     * @return fitter under test.
     * @throws AlgebraException    if matrices cannot be created.
     * @throws EvaluationException if the function cannot be evaluated.
     */
    private static Subject createSubject(final Kind kind, final boolean deficient)
            throws AlgebraException, EvaluationException {
        return switch (kind) {
            case SINGLE_DIMENSION -> createSingleDimensionSubject(deficient);
            case MULTI_DIMENSION -> createMultiDimensionSubject(deficient);
            case MULTI_VARIATE -> createMultiVariateSubject(deficient);
        };
    }

    /**
     * Creates the block fitter of single dimension functions.
     *
     * @param deficient true if the last block must have fewer samples than parameters.
     * @return fitter under test.
     */
    private static Subject createSingleDimensionSubject(final boolean deficient) {
        final var problem = new BlockScalarFittingProblem(SEED, DIMENSIONS, SCALAR_BLOCK_SIZES);
        final var sampleBlocks = problem.sampleBlocks();
        final var rows = selectSamples(sampleBlocks, deficient ? SCALAR_DEFICIENT_SAMPLES : sampleBlocks.length);

        final var fitter = new BlockLevenbergMarquardtSingleDimensionFitter(problem.singleBlockEvaluator(),
                select(problem.pointValues(), rows), select(problem.y(), rows), select(problem.sig(), rows),
                problem.numCommon(), problem.blockSizes(), select(sampleBlocks, rows));

        return new Subject(fitter::fit, fitter::isCovarianceEnabled, fitter::setCovarianceEnabled, fitter::getA,
                fitter::getChisq, fitter::getMse,
                () -> covariances(fitter.getCommonCovar(), fitter::getBlockCovar, fitter::getBlockCommonCovar),
                problem.trueParams(), problem.offset(DEFICIENT_BLOCK));
    }

    /**
     * Creates the block fitter of multi dimension functions.
     *
     * @param deficient true if the last block must have fewer samples than parameters.
     * @return fitter under test.
     * @throws AlgebraException if matrices cannot be created.
     */
    private static Subject createMultiDimensionSubject(final boolean deficient) throws AlgebraException {
        final var problem = new BlockScalarFittingProblem(SEED, DIMENSIONS, SCALAR_BLOCK_SIZES);
        final var sampleBlocks = problem.sampleBlocks();
        final var rows = selectSamples(sampleBlocks, deficient ? SCALAR_DEFICIENT_SAMPLES : sampleBlocks.length);

        final var fitter = new BlockLevenbergMarquardtMultiDimensionFitter(problem.multiBlockEvaluator(),
                select(problem.pointMatrix(), rows), select(problem.y(), rows), select(problem.sig(), rows),
                problem.numCommon(), problem.blockSizes(), select(sampleBlocks, rows));

        return new Subject(fitter::fit, fitter::isCovarianceEnabled, fitter::setCovarianceEnabled, fitter::getA,
                fitter::getChisq, fitter::getMse,
                () -> covariances(fitter.getCommonCovar(), fitter::getBlockCovar, fitter::getBlockCommonCovar),
                problem.trueParams(), problem.offset(DEFICIENT_BLOCK));
    }

    /**
     * Creates the block fitter of multi variate functions.
     *
     * @param deficient true if the last block must have fewer samples than parameters.
     * @return fitter under test.
     * @throws AlgebraException    if matrices cannot be created.
     * @throws EvaluationException if the function cannot be evaluated.
     */
    private static Subject createMultiVariateSubject(final boolean deficient)
            throws AlgebraException, EvaluationException {
        final var problem = new BlockFittingProblem(SEED, VARIATE_BLOCK_SIZES, VARIATE_SAMPLES_PER_BLOCK);
        final var sampleBlocks = problem.sampleBlocks();
        final var rows = selectSamples(sampleBlocks, deficient ? VARIATE_DEFICIENT_SAMPLES : sampleBlocks.length);

        final var fitter = new BlockLevenbergMarquardtMultiVariateFitter(problem.blockEvaluator(),
                select(problem.x(), rows), select(problem.y(), rows), select(problem.sig(), rows),
                BlockFittingProblem.NUM_COMMON, problem.blockSizes(), select(sampleBlocks, rows));

        return new Subject(fitter::fit, fitter::isCovarianceEnabled, fitter::setCovarianceEnabled, fitter::getA,
                fitter::getChisq, fitter::getMse,
                () -> covariances(fitter.getCommonCovar(), fitter::getBlockCovar, fitter::getBlockCommonCovar),
                problem.trueParams(), problem.offset(DEFICIENT_BLOCK));
    }

    /**
     * Gets all covariance blocks of a fitter.
     *
     * @param common       covariance of the common parameters.
     * @param blocks       covariance of each block.
     * @param blockCommons covariance between each block and the common parameters.
     * @return all covariance blocks, which can be null.
     */
    private static List<Matrix> covariances(final Matrix common, final IntFunction<Matrix> blocks,
                                            final IntFunction<Matrix> blockCommons) {
        final var result = new ArrayList<Matrix>();
        result.add(common);
        for (var b = 0; b <= DEFICIENT_BLOCK; b++) {
            result.add(blocks.apply(b));
            result.add(blockCommons.apply(b));
        }
        return result;
    }

    /**
     * Gets the positions of the samples that are kept.
     *
     * @param sampleBlocks block of each sample.
     * @param maxSamples   maximum number of samples kept of the deficient block.
     * @return positions of the kept samples.
     */
    private static int[] selectSamples(final int[] sampleBlocks, final int maxSamples) {
        final var kept = new int[1];
        return IntStream.range(0, sampleBlocks.length)
                .filter(i -> sampleBlocks[i] != DEFICIENT_BLOCK || kept[0]++ < maxSamples)
                .toArray();
    }

    /**
     * Selects elements of an array.
     *
     * @param values values.
     * @param rows   positions of the selected elements.
     * @return selected elements.
     */
    private static double[] select(final double[] values, final int[] rows) {
        return Arrays.stream(rows).mapToDouble(i -> values[i]).toArray();
    }

    /**
     * Selects elements of an array.
     *
     * @param values values.
     * @param rows   positions of the selected elements.
     * @return selected elements.
     */
    private static int[] select(final int[] values, final int[] rows) {
        return Arrays.stream(rows).map(i -> values[i]).toArray();
    }

    /**
     * Selects rows of a matrix.
     *
     * @param matrix matrix.
     * @param rows   positions of the selected rows.
     * @return selected rows.
     * @throws AlgebraException if the matrix cannot be created.
     */
    private static Matrix select(final Matrix matrix, final int[] rows) throws AlgebraException {
        final var result = new Matrix(rows.length, matrix.getColumns());
        for (var i = 0; i < rows.length; i++) {
            for (var j = 0; j < matrix.getColumns(); j++) {
                result.setElementAt(i, j, matrix.getElementAt(rows[i], j));
            }
        }
        return result;
    }

    /**
     * Fitters being tested.
     */
    private enum Kind {
        /**
         * Block fitter of single dimension functions.
         */
        SINGLE_DIMENSION,
        /**
         * Block fitter of multi dimension functions.
         */
        MULTI_DIMENSION,
        /**
         * Block fitter of multi variate functions.
         */
        MULTI_VARIATE
    }

    /**
     * Operation running a fit.
     */
    @FunctionalInterface
    private interface Fit {

        /**
         * Fits the function.
         *
         * @throws FittingException  if fitting fails.
         * @throws NotReadyException if the fitter is not ready.
         */
        void fit() throws FittingException, NotReadyException;
    }

    /**
     * Access to the members of a block fitter, which have no common interface.
     *
     * @param fitter          runs the fit.
     * @param enabled         indicates whether covariances are enabled.
     * @param setEnabled      enables or disables covariances.
     * @param parameters      estimated parameters.
     * @param chisq           chi square value.
     * @param mse             mean square error.
     * @param covariances     all covariance blocks.
     * @param trueParams      true parameters.
     * @param deficientOffset position of the first parameter of the deficient block.
     */
    private record Subject(Fit fitter, Supplier<Boolean> enabled, Consumer<Boolean> setEnabled,
                           Supplier<double[]> parameters, Supplier<Double> chisq, Supplier<Double> mse,
                           Supplier<List<Matrix>> covariances, double[] trueParams, int deficientOffset) {
    }
}
