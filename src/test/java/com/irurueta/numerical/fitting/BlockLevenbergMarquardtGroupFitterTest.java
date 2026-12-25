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
import com.irurueta.statistics.MaxIterationsExceededException;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.Arguments;
import org.junit.jupiter.params.provider.CsvSource;
import org.junit.jupiter.params.provider.MethodSource;
import org.junit.jupiter.params.provider.ValueSource;
import org.mockito.invocation.InvocationOnMock;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.stream.IntStream;
import java.util.stream.LongStream;
import java.util.stream.Stream;

import static org.junit.jupiter.api.Assertions.*;
import static org.mockito.AdditionalAnswers.delegatesTo;
import static org.mockito.ArgumentMatchers.any;
import static org.mockito.ArgumentMatchers.anyInt;
import static org.mockito.Mockito.*;

/**
 * Unit tests for {@link BlockLevenbergMarquardtGroupFitter}.
 */
class BlockLevenbergMarquardtGroupFitterTest {

    /**
     * Seed of the random generators.
     */
    private static final long SEED = 78L;

    /**
     * Number of cameras, giving 60 common parameters.
     */
    private static final int CAMERAS = 10;

    /**
     * Number of blocks of the problems compared with the current fitter.
     */
    private static final int BLOCKS = 200;

    /**
     * Number of samples of each block.
     */
    private static final int SAMPLES_PER_BLOCK = 8;

    /**
     * Number of cameras of the small problems.
     */
    private static final int SMALL_CAMERAS = 2;

    /**
     * Number of blocks of the small problems.
     */
    private static final int SMALL_BLOCKS = 10;

    /**
     * Number of blocks of each group of the small problems, giving two groups.
     */
    private static final int SMALL_GROUP = 5;

    /**
     * Maximum difference between the initial and the true value of a parameter.
     */
    private static final double INITIAL_ERROR = 0.05;

    /**
     * Initial error large enough for some trial solutions to be rejected.
     */
    private static final double FAR_INITIAL_ERROR = 3.0;

    /**
     * Relative tolerance of the comparisons with the current fitter.
     */
    private static final double TOLERANCE = 1e-6;

    /**
     * Maximum difference between an estimated and a true parameter.
     */
    private static final double SOLUTION_ERROR = 1e-2;

    /**
     * Common parameter being held.
     */
    private static final int HELD_COMMON = 1;

    /**
     * Block having a held parameter.
     */
    private static final int HELD_BLOCK = 5;

    /**
     * Block that loses most of its samples.
     */
    private static final int DEFICIENT_BLOCK = 5;

    /**
     * Difference between a held value and the true one.
     */
    private static final double HELD_ERROR = 0.02;

    /**
     * Position of the position of the sample among the arguments of the evaluator.
     */
    private static final int SAMPLE_ARGUMENT = 1;

    /**
     * Position of the block among the arguments of the evaluator.
     */
    private static final int BLOCK_ARGUMENT = 2;

    /**
     * Position of the point among the arguments of the evaluator.
     */
    private static final int POINT_ARGUMENT = 3;

    /**
     * Position of the common parameters among the arguments of the evaluator.
     */
    private static final int COMMON_ARGUMENT = 4;

    /**
     * Position of the block parameters among the arguments of the evaluator.
     */
    private static final int BLOCK_PARAMS_ARGUMENT = 5;

    /**
     * Position of the common derivatives among the arguments of the evaluator.
     */
    private static final int COMMON_DERIVATIVES_ARGUMENT = 6;

    /**
     * Position of the block derivatives among the arguments of the evaluator.
     */
    private static final int BLOCK_DERIVATIVES_ARGUMENT = 7;

    /**
     * Number of blocks of each group of the medium sized groups.
     */
    private static final int MEDIUM_GROUP = 7;

    /**
     * Number of parameters of the line having an unused common parameter.
     */
    private static final int LINE_PARAMS = 3;

    /**
     * Number of seeds of the comparisons.
     */
    private static final int SEEDS = 3;

    /**
     * Value used to verify invalid arguments.
     */
    private static final int INVALID = -1;

    /**
     * Verifies that the solution and its quality match those of the current block fitter, for several group sizes and
     * with and without the list of common parameters.
     *
     * @param seed           seed of the problem.
     * @param blocksPerGroup number of blocks of each group.
     * @param withList       true if the groups list the common parameters.
     * @throws WrongSizeException             if matrices cannot be created.
     * @throws EvaluationException            if the function cannot be evaluated.
     * @throws FittingException               if fitting fails.
     * @throws NotReadyException              if a fitter is not ready.
     * @throws MaxIterationsExceededException if the probability cannot be computed.
     */
    @ParameterizedTest
    @MethodSource("comparisons")
    void fit_whenNoisyProblem_matchesCurrentBlockFitter(final long seed, final int blocksPerGroup,
                                                        final boolean withList)
            throws WrongSizeException, EvaluationException, FittingException, NotReadyException,
            MaxIterationsExceededException {
        final var problem = problem(seed, false);
        final var expected = problem.denseFitter();
        expected.fit();
        final var fitter = problem.groupFitter(blocksPerGroup, withList);

        fitter.fit();

        assertTrue(fitter.isResultAvailable());
        assertSameFit(expected, fitter);
        assertArrayEquals(problem.trueParams(), fitter.getA(), SOLUTION_ERROR);
    }

    /**
     * Verifies that samples using unsorted common parameters and different amounts of them give the same solution as the
     * current block fitter.
     *
     * @param blocksPerGroup number of blocks of each group.
     * @throws WrongSizeException             if matrices cannot be created.
     * @throws EvaluationException            if the function cannot be evaluated.
     * @throws FittingException               if fitting fails.
     * @throws NotReadyException              if a fitter is not ready.
     * @throws MaxIterationsExceededException if the probability cannot be computed.
     */
    @ParameterizedTest
    @ValueSource(ints = {1, MEDIUM_GROUP, BLOCKS})
    void fit_whenUnsortedCommonParametersOfDifferentLengths_matchesCurrentBlockFitter(final int blocksPerGroup)
            throws WrongSizeException, EvaluationException, FittingException, NotReadyException,
            MaxIterationsExceededException {
        final var problem = problem(SEED, true);
        final var expected = problem.denseFitter();
        expected.fit();
        final var fitter = problem.groupFitter(blocksPerGroup, true);
        final var listener = mock(BlockLevenbergMarquardtBlockCovarianceListener.class);
        fitter.setBlockCovarianceListener(listener);
        final var blockCovars = new ArrayList<Matrix>();
        final var blockCommonCovars = new ArrayList<Matrix>();
        capture(listener, blockCovars, blockCommonCovars);

        fitter.fit();

        assertSameFit(expected, fitter);
        assertSameCovariances(expected, fitter, blockCovars, blockCommonCovars);
    }

    /**
     * Verifies that with held parameters the solution, the held values and all covariances match those of the current
     * block fitter, with and without covariance adjustment.
     *
     * @param blocksPerGroup number of blocks of each group.
     * @param withList       true if the groups list the common parameters.
     * @param held           true if parameters are held.
     * @param adjusted       true if the covariance is adjusted.
     * @throws WrongSizeException             if matrices cannot be created.
     * @throws EvaluationException            if the function cannot be evaluated.
     * @throws FittingException               if fitting fails.
     * @throws NotReadyException              if a fitter is not ready.
     * @throws MaxIterationsExceededException if the probability cannot be computed.
     */
    @ParameterizedTest
    @MethodSource("heldComparisons")
    void fit_whenParametersHeld_matchesSolutionAndCovariances(final int blocksPerGroup, final boolean withList,
                                                              final boolean held, final boolean adjusted)
            throws WrongSizeException, EvaluationException, FittingException, NotReadyException,
            MaxIterationsExceededException {
        final var problem = problem(SEED, false);
        final var expected = problem.denseFitter();
        expected.setCovarianceAdjusted(adjusted);
        final var fitter = problem.groupFitter(blocksPerGroup, withList);
        fitter.setCovarianceAdjusted(adjusted);
        final var blockParameter = problem.offset(HELD_BLOCK) + 1;
        final var commonValue = problem.trueParams()[HELD_COMMON] + HELD_ERROR;
        final var blockValue = problem.trueParams()[blockParameter] + HELD_ERROR;
        if (held) {
            expected.hold(HELD_COMMON, commonValue);
            expected.hold(blockParameter, blockValue);
            fitter.hold(HELD_COMMON, commonValue);
            fitter.hold(blockParameter, blockValue);
        }
        expected.fit();
        final var listener = mock(BlockLevenbergMarquardtBlockCovarianceListener.class);
        final var blockCovars = new ArrayList<Matrix>();
        final var blockCommonCovars = new ArrayList<Matrix>();
        capture(listener, blockCovars, blockCommonCovars);
        fitter.setBlockCovarianceListener(listener);

        fitter.fit();

        if (held) {
            assertEquals(commonValue, fitter.getA()[HELD_COMMON]);
            assertEquals(blockValue, fitter.getA()[blockParameter]);
        }
        assertSameFit(expected, fitter);
        assertSameCovariances(expected, fitter, blockCovars, blockCommonCovars);
    }

    /**
     * Verifies that released parameters are estimated again.
     *
     * @throws WrongSizeException             if matrices cannot be created.
     * @throws EvaluationException            if the function cannot be evaluated.
     * @throws FittingException               if fitting fails.
     * @throws NotReadyException              if a fitter is not ready.
     * @throws MaxIterationsExceededException if the probability cannot be computed.
     */
    @Test
    void free_whenParameterWasHeld_estimatesItAgain()
            throws WrongSizeException, EvaluationException, FittingException, NotReadyException,
            MaxIterationsExceededException {
        final var problem = problem(SEED, false);
        final var expected = problem.denseFitter();
        expected.fit();
        final var fitter = problem.groupFitter(SMALL_GROUP, true);
        fitter.hold(HELD_COMMON, problem.trueParams()[HELD_COMMON] + HELD_ERROR);

        fitter.free(HELD_COMMON);
        fitter.fit();

        assertEquals(problem.trueParams()[HELD_COMMON], fitter.getA()[HELD_COMMON], SOLUTION_ERROR);
        assertEquals(expected.getChisqDegreesOfFreedom(), fitter.getChisqDegreesOfFreedom());
    }

    /**
     * Verifies that each block is notified once and in order, with new matrices of the proper size.
     *
     * @throws WrongSizeException  if matrices cannot be created.
     * @throws EvaluationException if the function cannot be evaluated.
     * @throws FittingException    if fitting fails.
     * @throws NotReadyException   if the fitter is not ready.
     */
    @Test
    void fit_whenListener_notifiesEveryBlockOnceInOrder()
            throws WrongSizeException, EvaluationException, FittingException, NotReadyException {
        final var problem = smallProblem();
        final var fitter = problem.groupFitter(SMALL_GROUP, true);
        final var listener = mock(BlockLevenbergMarquardtBlockCovarianceListener.class);
        fitter.setBlockCovarianceListener(listener);
        final var blocks = new ArrayList<Integer>();
        final var matrices = new ArrayList<Matrix>();
        doAnswer(invocation -> {
            blocks.add(invocation.getArgument(0));
            matrices.add(invocation.getArgument(SAMPLE_ARGUMENT));
            matrices.add(invocation.getArgument(BLOCK_ARGUMENT));
            return null;
        }).when(listener).onBlockCovariance(anyInt(), any(), any());

        fitter.fit();

        assertSame(listener, fitter.getBlockCovarianceListener());
        assertEquals(IntStream.range(0, SMALL_BLOCKS).boxed().toList(), blocks);
        assertEquals(2 * SMALL_BLOCKS, matrices.stream().map(System::identityHashCode).distinct().count());
        assertEquals(BlockGroupFittingProblem.BLOCK_SIZE, matrices.getLast().getRows());
        assertEquals(problem.numCommon(), matrices.getLast().getColumns());
    }

    /**
     * Verifies that a block having fewer samples than parameters makes the fit fail when covariances are computed.
     *
     * @param blocksPerGroup number of blocks of each group.
     * @throws WrongSizeException  if matrices cannot be created.
     * @throws EvaluationException if the function cannot be evaluated.
     */
    @ParameterizedTest
    @ValueSource(ints = {SMALL_BLOCKS, SMALL_GROUP})
    void fit_whenDeficientBlockAndCovarianceEnabled_throwsFittingException(final int blocksPerGroup)
            throws WrongSizeException, EvaluationException {
        final var fitter = deficientFitter(blocksPerGroup);

        final var exception = assertThrows(FittingException.class, fitter::fit);

        assertEquals("singular system for block " + DEFICIENT_BLOCK, exception.getMessage());
        assertFalse(fitter.isResultAvailable());
        assertNull(fitter.getCommonCovar());
    }

    /**
     * Verifies that a block having fewer samples than parameters does not prevent the fit when covariances are
     * disabled, and that the listener is not called.
     *
     * @param blocksPerGroup number of blocks of each group.
     * @throws WrongSizeException  if matrices cannot be created.
     * @throws EvaluationException if the function cannot be evaluated.
     * @throws FittingException    if fitting fails.
     * @throws NotReadyException   if the fitter is not ready.
     */
    @ParameterizedTest
    @ValueSource(ints = {SMALL_BLOCKS, SMALL_GROUP})
    void fit_whenDeficientBlockAndCovarianceDisabled_succeedsWithoutCovariances(final int blocksPerGroup)
            throws WrongSizeException, EvaluationException, FittingException, NotReadyException {
        final var fitter = deficientFitter(blocksPerGroup);
        final var listener = mock(BlockLevenbergMarquardtBlockCovarianceListener.class);
        fitter.setBlockCovarianceListener(listener);
        fitter.setCovarianceEnabled(false);

        fitter.fit();

        assertFalse(fitter.isCovarianceEnabled());
        assertTrue(fitter.isResultAvailable());
        assertNull(fitter.getCommonCovar());
        verifyNoInteractions(listener);
    }

    /**
     * Verifies that a common parameter that no sample depends on makes the reduced system singular.
     *
     * @throws WrongSizeException if matrices cannot be created.
     */
    @Test
    void fit_whenSingularReducedSystem_throwsFittingException() throws WrongSizeException {
        final var fitter = lineFitter(new double[]{0.0, 1.0, 2.0, 3.0}, 2);

        final var exception = assertThrows(FittingException.class, fitter::fit);

        assertEquals("singular reduced system of common parameters", exception.getMessage());
    }

    /**
     * Verifies that reaching the maximum number of iterations fails.
     *
     * @throws WrongSizeException  if matrices cannot be created.
     * @throws EvaluationException if the function cannot be evaluated.
     */
    @Test
    void fit_whenMaximumIterationsReached_throwsFittingException() throws WrongSizeException, EvaluationException {
        final var fitter = smallProblem().groupFitter(SMALL_GROUP, true);
        fitter.setItmax(1);

        final var exception = assertThrows(FittingException.class, fitter::fit);

        assertEquals("too many iterations", exception.getMessage());
        assertEquals(1, fitter.getItmax());
    }

    /**
     * Verifies that there must be more samples than parameters.
     *
     * @param numSamples number of samples, equal to or lower than the number of parameters.
     * @throws WrongSizeException if matrices cannot be created.
     */
    @ParameterizedTest
    @ValueSource(ints = {2, 1})
    void fit_whenNotMoreSamplesThanParameters_throwsFittingException(final int numSamples)
            throws WrongSizeException {
        final var fitter = lineFitter(new double[numSamples], 1);

        final var exception = assertThrows(FittingException.class, fitter::fit);

        assertEquals("too few samples: " + numSamples + " samples for 2 parameters", exception.getMessage());
    }

    /**
     * Verifies that common parameters out of range or repeated are rejected.
     *
     * @param first  first common parameter of a sample.
     * @param second second common parameter of the same sample.
     * @throws WrongSizeException  if matrices cannot be created.
     * @throws EvaluationException if the function cannot be evaluated.
     */
    @ParameterizedTest
    @CsvSource({"-1,0", "0,12", "3,3"})
    void fit_whenCommonParameterOutOfRangeOrRepeated_throwsFittingException(final int first, final int second)
            throws WrongSizeException, EvaluationException {
        final var problem = smallProblem();
        final var group = problem.group(0, SMALL_BLOCKS, true);
        group.getCommonParameters()[1] = new int[]{first, second};
        final var fitter = problem.groupFitter(SMALL_BLOCKS, true);
        fitter.setGroupReader(BlockLevenbergMarquardtGroupReader.of(group, SMALL_BLOCKS));

        final var exception = assertThrows(FittingException.class, fitter::fit);

        assertTrue(exception.getMessage().startsWith("group 0, sample 1: common parameter "),
                exception.getMessage());
    }

    /**
     * Verifies that common parameters replaced by null after creating the group are rejected.
     *
     * @throws WrongSizeException  if matrices cannot be created.
     * @throws EvaluationException if the function cannot be evaluated.
     */
    @Test
    void fit_whenCommonParametersOfSampleBecomeNull_throwsFittingException()
            throws WrongSizeException, EvaluationException {
        final var problem = smallProblem();
        final var group = problem.group(0, SMALL_BLOCKS, true);
        group.getCommonParameters()[1] = null;
        final var fitter = problem.groupFitter(SMALL_BLOCKS, true);
        fitter.setGroupReader(BlockLevenbergMarquardtGroupReader.of(group, SMALL_BLOCKS));

        final var exception = assertThrows(FittingException.class, fitter::fit);

        assertEquals("group 0, sample 1: common parameters are null", exception.getMessage());
    }

    /**
     * Verifies that a failure while reading, either the first time or later, makes the fit fail.
     *
     * @param successfulReadings number of readings of the first group that succeed.
     * @throws WrongSizeException  if matrices cannot be created.
     * @throws EvaluationException if the function cannot be evaluated.
     */
    @ParameterizedTest
    @ValueSource(ints = {0, 1})
    void fit_whenReaderThrows_throwsFittingException(final int successfulReadings)
            throws WrongSizeException, EvaluationException {
        final var problem = smallProblem();
        final var reader = problem.reader(SMALL_GROUP, true);
        final var failure = new EvaluationException("cannot read");
        final var group = problem.group(0, SMALL_GROUP, true);
        if (successfulReadings == 0) {
            when(reader.read(0)).thenThrow(failure);
        } else {
            when(reader.read(0)).thenReturn(group).thenThrow(failure);
        }
        final var fitter = problem.groupFitter(SMALL_GROUP, true);
        fitter.setGroupReader(reader);

        final var exception = assertThrows(FittingException.class, fitter::fit);

        assertSame(failure, exception.getCause());
        verify(reader, times(successfulReadings + 1)).read(0);
    }

    /**
     * Verifies that a failure of the evaluator makes the fit fail.
     *
     * @throws WrongSizeException  if matrices cannot be created.
     * @throws EvaluationException if the function cannot be evaluated.
     */
    @Test
    void fit_whenEvaluatorThrows_throwsFittingException() throws WrongSizeException, EvaluationException {
        final var problem = smallProblem();
        final var failure = new EvaluationException("cannot evaluate");
        final var evaluator = mock(BlockLevenbergMarquardtGroupFunctionEvaluator.class,
                delegatesTo(problem.evaluator(SMALL_GROUP, true)));
        doThrow(failure).when(evaluator).evaluate(anyInt(), anyInt(), anyInt(), any(), any(), any(), any(), any());
        final var fitter = problem.groupFitter(SMALL_GROUP, true);
        fitter.setFunctionEvaluator(evaluator);

        final var exception = assertThrows(FittingException.class, fitter::fit);

        assertSame(failure, exception.getCause());
    }

    /**
     * Verifies that a failure of the listener of the covariances makes the fit fail.
     *
     * @throws WrongSizeException  if matrices cannot be created.
     * @throws EvaluationException if the function cannot be evaluated.
     */
    @Test
    void fit_whenListenerThrows_throwsFittingException() throws WrongSizeException, EvaluationException {
        final var fitter = smallProblem().groupFitter(SMALL_GROUP, true);
        final var failure = new EvaluationException("cannot store");
        final var listener = mock(BlockLevenbergMarquardtBlockCovarianceListener.class);
        doThrow(failure).when(listener).onBlockCovariance(anyInt(), any(), any());
        fitter.setBlockCovarianceListener(listener);

        final var exception = assertThrows(FittingException.class, fitter::fit);

        assertSame(failure, exception.getCause());
        assertFalse(fitter.isResultAvailable());
        assertNull(fitter.getCommonCovar());
    }

    /**
     * Verifies that a block without samples makes the system of the block singular.
     *
     * @throws WrongSizeException if matrices cannot be created.
     */
    @Test
    void fit_whenBlockWithoutSamples_throwsFittingException() throws WrongSizeException {
        final var fitter = lineFitter(new double[]{0.0, 1.0, 2.0, 3.0}, 1);
        fitter.setBlocks(1, new int[]{1, 1});
        fitter.setGroupReader(BlockLevenbergMarquardtGroupReader.of(
                lineGroup(new double[]{0.0, 1.0, 2.0, 3.0}), 2));
        fitter.setFunctionEvaluator(lineEvaluator(LINE_PARAMS));

        final var exception = assertThrows(FittingException.class, fitter::fit);

        assertEquals("singular system for block 1", exception.getMessage());
    }

    /**
     * Verifies that samples of a block of another group are rejected.
     *
     * @param block block of the sample, out of its group.
     * @throws WrongSizeException  if matrices cannot be created.
     * @throws EvaluationException if the function cannot be evaluated.
     */
    @ParameterizedTest
    @ValueSource(ints = {INVALID, SMALL_GROUP})
    void fit_whenBlockOfAnotherGroup_throwsFittingException(final int block)
            throws WrongSizeException, EvaluationException {
        final var problem = smallProblem();
        final var reader = problem.reader(SMALL_GROUP, true);
        final var group = problem.group(0, SMALL_GROUP, true);
        group.getSampleBlocks()[0] = block;
        when(reader.read(0)).thenReturn(group);
        final var fitter = problem.groupFitter(SMALL_GROUP, true);
        fitter.setGroupReader(reader);

        final var exception = assertThrows(FittingException.class, fitter::fit);

        assertEquals("group 0, sample 0: block " + block + " is not in the group", exception.getMessage());
    }

    /**
     * Verifies that a group must have the announced number of samples.
     *
     * @throws WrongSizeException  if matrices cannot be created.
     * @throws EvaluationException if the function cannot be evaluated.
     */
    @Test
    void fit_whenUnexpectedNumberOfSamples_throwsFittingException()
            throws WrongSizeException, EvaluationException {
        final var problem = smallProblem();
        final var reader = problem.reader(SMALL_GROUP, true);
        final var samples = SMALL_GROUP * SAMPLES_PER_BLOCK;
        when(reader.getNumberOfSamples(0)).thenReturn(samples + 1);
        final var fitter = problem.groupFitter(SMALL_GROUP, true);
        fitter.setGroupReader(reader);

        final var exception = assertThrows(FittingException.class, fitter::fit);

        assertEquals("group 0 has " + samples + " samples instead of " + (samples + 1), exception.getMessage());
    }

    /**
     * Verifies that a null group is rejected.
     *
     * @throws WrongSizeException  if matrices cannot be created.
     * @throws EvaluationException if the function cannot be evaluated.
     */
    @Test
    void fit_whenNullGroup_throwsFittingException() throws WrongSizeException, EvaluationException {
        final var problem = smallProblem();
        final var reader = problem.reader(SMALL_GROUP, true);
        when(reader.read(1)).thenReturn(null);
        final var fitter = problem.groupFitter(SMALL_GROUP, true);
        fitter.setGroupReader(reader);

        final var exception = assertThrows(FittingException.class, fitter::fit);

        assertEquals("group 1 is null", exception.getMessage());
    }

    /**
     * Verifies that points must have the dimensions of the evaluator.
     *
     * @throws WrongSizeException if matrices cannot be created.
     */
    @Test
    void fit_whenWrongNumberOfDimensions_throwsFittingException() throws WrongSizeException {
        final var fitter = lineFitter(new double[]{0.0, 1.0, 2.0, 3.0}, 1);
        final var group = new BlockLevenbergMarquardtSampleGroup(new int[4], null, new Matrix(4, 2), new double[4],
                new double[4]);
        fitter.setGroupReader(BlockLevenbergMarquardtGroupReader.of(group, 1));

        final var exception = assertThrows(FittingException.class, fitter::fit);

        assertEquals("points of group 0 must have 1 dimensions", exception.getMessage());
    }

    /**
     * Verifies that the blocks of the groups must add up to the number of blocks.
     *
     * @param numGroups      number of groups announced by the reader.
     * @param blocksPerGroup number of blocks announced for each group.
     * @throws WrongSizeException  if matrices cannot be created.
     * @throws EvaluationException if the function cannot be evaluated.
     */
    @ParameterizedTest
    @CsvSource({"0,5", "11,1", "2,0", "2,4", "2,6"})
    void fit_whenBlocksOfGroupsDoNotAddUp_throwsIllegalArgumentException(final int numGroups,
                                                                         final int blocksPerGroup)
            throws WrongSizeException, EvaluationException {
        final var problem = smallProblem();
        final var reader = problem.reader(SMALL_GROUP, true);
        when(reader.getNumberOfGroups()).thenReturn(numGroups);
        when(reader.getNumberOfBlocks(anyInt())).thenReturn(blocksPerGroup);
        final var fitter = problem.groupFitter(SMALL_GROUP, true);
        fitter.setGroupReader(reader);

        assertThrows(IllegalArgumentException.class, fitter::fit);

        verify(reader, never()).read(anyInt());
    }

    /**
     * Verifies that the number of parameters of the evaluator must match the block structure.
     *
     * @throws WrongSizeException  if matrices cannot be created.
     * @throws EvaluationException if the function cannot be evaluated.
     */
    @Test
    void fit_whenNumberOfParametersDoesNotMatch_throwsIllegalArgumentException()
            throws WrongSizeException, EvaluationException {
        final var problem = smallProblem();
        final var fitter = problem.groupFitter(SMALL_GROUP, true);
        fitter.setBlocks(problem.numCommon() + 1, problem.blockSizes());

        assertThrows(IllegalArgumentException.class, fitter::fit);
    }

    /**
     * Verifies that all the data is required.
     *
     * @param missing position of the missing data.
     * @throws WrongSizeException  if matrices cannot be created.
     * @throws EvaluationException if the function cannot be evaluated.
     */
    @ParameterizedTest
    @ValueSource(ints = {0, 1, 2})
    void fit_whenMissingData_throwsNotReadyException(final int missing)
            throws WrongSizeException, EvaluationException {
        final var problem = smallProblem();
        final var fitter = new BlockLevenbergMarquardtGroupFitter();
        if (missing != 0) {
            fitter.setFunctionEvaluator(problem.evaluator(SMALL_GROUP, true));
        }
        if (missing != 1) {
            fitter.setGroupReader(problem.reader(SMALL_GROUP, true));
        }
        if (missing != 2) {
            fitter.setBlocks(problem.numCommon(), problem.blockSizes());
        }

        assertFalse(fitter.isReady());
        assertThrows(NotReadyException.class, fitter::fit);
    }

    /**
     * Verifies that a single group is read once and evaluated as many times as by the current block fitter.
     *
     * @param initialError maximum initial error, which may cause rejected trials.
     * @throws WrongSizeException  if matrices cannot be created.
     * @throws EvaluationException if the function cannot be evaluated.
     * @throws FittingException    if fitting fails.
     * @throws NotReadyException   if a fitter is not ready.
     */
    @ParameterizedTest
    @ValueSource(doubles = {INITIAL_ERROR, FAR_INITIAL_ERROR})
    void fit_whenSingleGroup_readsOnceAndEvaluatesOncePerPass(final double initialError)
            throws WrongSizeException, EvaluationException, FittingException, NotReadyException {
        final var problem = smallProblem(initialError);
        problem.denseFitter().fit();
        final var expected = problem.evaluations().getAndSet(0);
        final var reader = problem.reader(SMALL_BLOCKS, true);
        final var fitter = problem.groupFitter(SMALL_BLOCKS, true);
        fitter.setGroupReader(reader);
        fitter.setBlockCovarianceListener(mock(BlockLevenbergMarquardtBlockCovarianceListener.class));

        fitter.fit();

        verify(reader, times(1)).read(0);
        assertEquals(expected, problem.evaluations().get());
    }

    /**
     * Verifies that, without rejected trials, several groups are read once per iteration, plus the initial reading and
     * those for the covariances.
     *
     * @param listening  true if there is a listener of the covariances of the blocks.
     * @param covariance true if covariances are enabled.
     * @throws WrongSizeException  if matrices cannot be created.
     * @throws EvaluationException if the function cannot be evaluated.
     * @throws FittingException    if fitting fails.
     * @throws NotReadyException   if a fitter is not ready.
     */
    @ParameterizedTest
    @CsvSource({"true,true", "false,true", "true,false"})
    void fit_whenSeveralGroupsAndNoRejectedTrials_readsEachGroupOncePerPass(final boolean listening,
                                                                          final boolean covariance)
            throws WrongSizeException, EvaluationException, FittingException, NotReadyException {
        final var problem = smallProblem();
        final var expected = problem.denseFitter();
        expected.setNdone(1);
        expected.fit();
        final var passes = problem.evaluations().get() / problem.numSamples();
        final var reader = problem.reader(SMALL_GROUP, true);
        final var fitter = problem.groupFitter(SMALL_GROUP, true);
        fitter.setGroupReader(reader);
        fitter.setNdone(1);
        fitter.setCovarianceEnabled(covariance);
        if (listening) {
            fitter.setBlockCovarianceListener(mock(BlockLevenbergMarquardtBlockCovarianceListener.class));
        }

        fitter.fit();

        final var covarianceReadings = covariance ? (listening ? 2 : 1) : 0;
        verify(reader, times(passes + covarianceReadings)).read(0);
        verify(reader, times(passes + covarianceReadings)).read(1);
    }

    /**
     * Verifies that a problem having rejected trials, which require reading all groups again, gives the same solution as
     * the current block fitter.
     *
     * @throws WrongSizeException             if matrices cannot be created.
     * @throws EvaluationException            if the function cannot be evaluated.
     * @throws FittingException               if fitting fails.
     * @throws NotReadyException              if a fitter is not ready.
     * @throws MaxIterationsExceededException if the probability cannot be computed.
     */
    @Test
    void fit_whenRejectedTrials_readsAgainAndMatchesCurrentBlockFitter()
            throws WrongSizeException, EvaluationException, FittingException, NotReadyException,
            MaxIterationsExceededException {
        final var problem = smallProblem(FAR_INITIAL_ERROR);
        final var expected = problem.denseFitter();
        expected.fit();
        final var passes = problem.evaluations().get() / problem.numSamples();
        final var reader = problem.reader(SMALL_GROUP, true);
        final var fitter = problem.groupFitter(SMALL_GROUP, true);
        fitter.setGroupReader(reader);

        fitter.fit();

        // one reading per pass, one for the last solve and one more per rejected trial
        verify(reader, atLeast(passes + 2)).read(0);
        assertSameFit(expected, fitter);
    }

    /**
     * Verifies the values of a new instance.
     *
     * @throws MaxIterationsExceededException if the probability cannot be computed.
     */
    @Test
    void constructor_whenNoArguments_setsDefaultValues() throws MaxIterationsExceededException {
        final var fitter = new BlockLevenbergMarquardtGroupFitter();

        assertNull(fitter.getFunctionEvaluator());
        assertNull(fitter.getGroupReader());
        assertNull(fitter.getBlockCovarianceListener());
        assertNull(fitter.getA());
        assertNull(fitter.getCommonCovar());
        assertFalse(fitter.isReady());
        assertFalse(fitter.isResultAvailable());
        assertTrue(fitter.isCovarianceEnabled());
        assertEquals(0, fitter.getNumberOfCommonParameters());
        assertEquals(0, fitter.getNumberOfBlocks());
        assertEquals(BlockLevenbergMarquardtGroupFitter.DEFAULT_NDONE, fitter.getNdone());
        assertEquals(BlockLevenbergMarquardtGroupFitter.DEFAULT_ITMAX, fitter.getItmax());
        assertEquals(BlockLevenbergMarquardtGroupFitter.DEFAULT_TOL, fitter.getTol());
        assertEquals(BlockLevenbergMarquardtGroupFitter.DEFAULT_ADJUST_COVARIANCE, fitter.isCovarianceAdjusted());
        assertEquals(0.0, fitter.getChisq());
        assertEquals(0.0, fitter.getMse());
        assertEquals(0, fitter.getChisqDegreesOfFreedom());
        assertEquals(1.0, fitter.getP());
        assertEquals(0.0, fitter.getQ());
    }

    /**
     * Verifies that the constructor with arguments sets them.
     *
     * @throws WrongSizeException  if matrices cannot be created.
     * @throws EvaluationException if the function cannot be evaluated.
     */
    @Test
    void constructor_whenArguments_setsThem() throws WrongSizeException, EvaluationException {
        final var problem = smallProblem();
        final var evaluator = problem.evaluator(SMALL_GROUP, true);
        final var reader = problem.reader(SMALL_GROUP, true);

        final var fitter = new BlockLevenbergMarquardtGroupFitter(evaluator, reader, problem.numCommon(),
                problem.blockSizes());

        assertSame(evaluator, fitter.getFunctionEvaluator());
        assertSame(reader, fitter.getGroupReader());
        assertTrue(fitter.isReady());
        assertEquals(problem.numCommon(), fitter.getNumberOfCommonParameters());
        assertEquals(SMALL_BLOCKS, fitter.getNumberOfBlocks());
        assertEquals(BlockGroupFittingProblem.BLOCK_SIZE, fitter.getBlockSize(1));
        assertEquals(problem.offset(1), fitter.getBlockOffset(1));
    }

    /**
     * Verifies that invalid configuration values and block structures are rejected.
     */
    @Test
    void setters_whenInvalidValues_throwIllegalArgumentException() {
        final var fitter = new BlockLevenbergMarquardtGroupFitter();

        assertThrows(IllegalArgumentException.class, () -> fitter.setNdone(0));
        assertThrows(IllegalArgumentException.class, () -> fitter.setItmax(0));
        assertThrows(IllegalArgumentException.class, () -> fitter.setTol(0.0));
        assertThrows(IllegalArgumentException.class, () -> fitter.setBlocks(0, new int[]{1}));
        assertThrows(IllegalArgumentException.class, () -> fitter.setBlocks(1, null));
        assertThrows(IllegalArgumentException.class, () -> fitter.setBlocks(1, new int[0]));
        assertThrows(IllegalArgumentException.class, () -> fitter.setBlocks(1, new int[]{0}));
        assertThrows(IllegalArgumentException.class, () -> fitter.getBlockSize(0));
        assertThrows(IllegalArgumentException.class, () -> fitter.getBlockOffset(0));
    }

    /**
     * Verifies that a reader of a single group needs a group and blocks.
     *
     * @param numBlocks number of blocks, or zero.
     * @throws WrongSizeException if matrices cannot be created.
     */
    @ParameterizedTest
    @ValueSource(ints = {0, INVALID})
    void of_whenInvalidArguments_throwsIllegalArgumentException(final int numBlocks) throws WrongSizeException {
        final var group = lineGroup(new double[]{0.0});

        assertThrows(IllegalArgumentException.class, () -> BlockLevenbergMarquardtGroupReader.of(group, numBlocks));
        assertThrows(IllegalArgumentException.class, () -> BlockLevenbergMarquardtGroupReader.of(null, 1));
    }

    /**
     * Verifies that changing the problem discards the previous result.
     *
     * @param change position of the change.
     * @throws WrongSizeException  if matrices cannot be created.
     * @throws EvaluationException if the function cannot be evaluated.
     * @throws FittingException    if fitting fails.
     * @throws NotReadyException   if the fitter is not ready.
     */
    @ParameterizedTest
    @ValueSource(ints = {0, 1, 2})
    void setters_whenProblemChanges_discardResult(final int change)
            throws WrongSizeException, EvaluationException, FittingException, NotReadyException {
        final var problem = smallProblem();
        final var fitter = problem.groupFitter(SMALL_GROUP, true);
        fitter.fit();
        assertNotNull(fitter.getCommonCovar());

        switch (change) {
            case 0 -> fitter.setFunctionEvaluator(null);
            case 1 -> fitter.setGroupReader(null);
            default -> fitter.setBlocks(problem.numCommon(), problem.blockSizes());
        }

        assertFalse(fitter.isResultAvailable());
        assertNull(fitter.getCommonCovar());
    }

    /**
     * Verifies that a failed fit discards the previous result.
     *
     * @throws WrongSizeException  if matrices cannot be created.
     * @throws EvaluationException if the function cannot be evaluated.
     * @throws FittingException    if the first fit fails.
     * @throws NotReadyException   if the fitter is not ready.
     */
    @Test
    void fit_whenFails_discardsPreviousResult()
            throws WrongSizeException, EvaluationException, FittingException, NotReadyException {
        final var fitter = smallProblem().groupFitter(SMALL_GROUP, true);
        fitter.fit();
        fitter.setItmax(1);

        assertThrows(FittingException.class, fitter::fit);

        assertFalse(fitter.isResultAvailable());
        assertNull(fitter.getCommonCovar());
    }

    /**
     * Verifies the arguments received by the evaluator.
     *
     * @throws WrongSizeException  if matrices cannot be created.
     * @throws EvaluationException if the function cannot be evaluated.
     * @throws FittingException    if fitting fails.
     * @throws NotReadyException   if the fitter is not ready.
     */
    @Test
    void fit_whenEvaluating_passesTheSampleData()
            throws WrongSizeException, EvaluationException, FittingException, NotReadyException {
        final var problem = smallProblem();
        final var real = problem.evaluator(SMALL_GROUP, true);
        final var evaluator = mock(BlockLevenbergMarquardtGroupFunctionEvaluator.class, delegatesTo(real));
        final var fitter = problem.groupFitter(SMALL_GROUP, true);
        fitter.setFunctionEvaluator(evaluator);
        final var initial = fitter.getA().clone();
        final var expected = problem.group(1, SMALL_GROUP, true);
        final var checked = new ArrayList<Boolean>();
        doAnswer(invocation -> {
            if (checked.isEmpty()) {
                final int i = invocation.getArgument(SAMPLE_ARGUMENT);
                final int block = invocation.getArgument(BLOCK_ARGUMENT);
                final double[] point = invocation.getArgument(POINT_ARGUMENT);
                final double[] common = invocation.getArgument(COMMON_ARGUMENT);
                final double[] blockParams = invocation.getArgument(BLOCK_PARAMS_ARGUMENT);
                assertEquals(expected.getSampleBlocks()[i], block);
                assertEquals(expected.getX().getElementAt(i, 0), point[0]);
                assertEquals(initial[expected.getCommonParameters()[i][0]], common[0]);
                assertEquals(BlockGroupFittingProblem.CAMERA_SIZE, common.length);
                assertEquals(initial[problem.offset(block)], blockParams[0]);
                assertEquals(BlockGroupFittingProblem.BLOCK_SIZE, blockParams.length);
                checked.add(true);
            }
            return evaluate(real, invocation.getArgument(0), invocation.getArgument(SAMPLE_ARGUMENT), invocation);
        }).when(evaluator).evaluate(eq(1), anyInt(), anyInt(), any(), any(), any(), any(), any());

        fitter.fit();

        assertFalse(checked.isEmpty());
    }

    /**
     * Verifies that the same instance can fit another problem.
     *
     * @throws WrongSizeException             if matrices cannot be created.
     * @throws EvaluationException            if the function cannot be evaluated.
     * @throws FittingException               if fitting fails.
     * @throws NotReadyException              if a fitter is not ready.
     * @throws MaxIterationsExceededException if the probability cannot be computed.
     */
    @Test
    void fit_whenCalledWithAnotherProblem_givesItsSolution()
            throws WrongSizeException, EvaluationException, FittingException, NotReadyException,
            MaxIterationsExceededException {
        final var fitter = smallProblem().groupFitter(SMALL_GROUP, true);
        fitter.fit();
        final var problem = problem(SEED + 1, false);
        final var expected = problem.denseFitter();
        expected.fit();
        fitter.setFunctionEvaluator(problem.evaluator(SMALL_GROUP, true));
        fitter.setGroupReader(problem.reader(SMALL_GROUP, true));
        fitter.setBlocks(problem.numCommon(), problem.blockSizes());

        fitter.fit();

        assertSameFit(expected, fitter);
    }

    /**
     * Provides the combinations of seeds, group sizes and lists of common parameters.
     *
     * @return arguments of the comparisons.
     */
    private static Stream<Arguments> comparisons() {
        return LongStream.range(SEED, SEED + SEEDS).boxed()
                .flatMap(seed -> Stream.of(1, MEDIUM_GROUP, BLOCKS)
                        .flatMap(size -> Stream.of(Arguments.of(seed, size, true),
                                Arguments.of(seed, size, false))));
    }

    /**
     * Provides the combinations of group sizes, lists, held parameters and covariance adjustment.
     *
     * @return arguments of the comparisons.
     */
    private static Stream<Arguments> heldComparisons() {
        return Stream.of(1, MEDIUM_GROUP, BLOCKS)
                .flatMap(size -> Stream.of(true, false)
                        .flatMap(withList -> Stream.of(Arguments.of(size, withList, true, true),
                                Arguments.of(size, withList, true, false),
                                Arguments.of(size, withList, false, true))));
    }

    /**
     * Creates a problem of 60 common parameters and 200 blocks.
     *
     * @param seed   seed of the problem.
     * @param varied true if samples use different and unsorted common parameters.
     * @return problem.
     */
    private static BlockGroupFittingProblem problem(final long seed, final boolean varied) {
        return new BlockGroupFittingProblem(seed, CAMERAS, BLOCKS, SAMPLES_PER_BLOCK, varied, INITIAL_ERROR);
    }

    /**
     * Creates a small problem starting close to the solution.
     *
     * @return problem.
     */
    private static BlockGroupFittingProblem smallProblem() {
        return smallProblem(INITIAL_ERROR);
    }

    /**
     * Creates a small problem.
     *
     * @param initialError maximum initial error.
     * @return problem.
     */
    private static BlockGroupFittingProblem smallProblem(final double initialError) {
        return new BlockGroupFittingProblem(SEED, SMALL_CAMERAS, SMALL_BLOCKS, SAMPLES_PER_BLOCK, false, initialError);
    }

    /**
     * Creates a fitter of the small problem where a block only has two samples.
     *
     * @param blocksPerGroup number of blocks of each group.
     * @return fitter.
     * @throws WrongSizeException  if matrices cannot be created.
     * @throws EvaluationException if the function cannot be evaluated.
     */
    private static BlockLevenbergMarquardtGroupFitter deficientFitter(final int blocksPerGroup)
            throws WrongSizeException, EvaluationException {
        final var problem = smallProblem();
        final var fitter = problem.groupFitter(blocksPerGroup, true);
        final var reader = problem.reader(blocksPerGroup, true);
        final var deficientGroup = DEFICIENT_BLOCK / blocksPerGroup;
        final var group = problem.group(deficientGroup, blocksPerGroup, true);

        // samples of the deficient block beyond the second one are replaced by copies of those of the next block
        var seen = 0;
        final var blocks = group.getSampleBlocks();
        final var real = problem.evaluator(blocksPerGroup, true);
        final var copied = IntStream.range(0, blocks.length).toArray();
        for (var i = 0; i < blocks.length; i++) {
            if (blocks[i] == DEFICIENT_BLOCK && ++seen > 2) {
                blocks[i] = DEFICIENT_BLOCK + 1;
                copied[i] = i + 1;
                group.getY()[i] = group.getY()[i + 1];
                group.getCommonParameters()[i] = group.getCommonParameters()[i + 1];
                for (var d = 0; d < BlockGroupFittingProblem.DIMENSIONS; d++) {
                    group.getX().setElementAt(i, d, group.getX().getElementAt(i + 1, d));
                }
            }
        }
        when(reader.read(deficientGroup)).thenReturn(group);
        fitter.setGroupReader(reader);

        final var evaluator = mock(BlockLevenbergMarquardtGroupFunctionEvaluator.class, delegatesTo(real));
        doAnswer(invocation -> {
            final int i = invocation.getArgument(SAMPLE_ARGUMENT);
            return evaluate(real, deficientGroup, copied[i], invocation);
        }).when(evaluator).evaluate(eq(deficientGroup), anyInt(), anyInt(), any(), any(), any(), any(), any());
        fitter.setFunctionEvaluator(evaluator);
        return fitter;
    }

    /**
     * Evaluates a sample with the arrays received by a mock of the evaluator.
     *
     * @param evaluator  evaluator being delegated to.
     * @param group      group of the sample.
     * @param i          position of the sample within its group.
     * @param invocation invocation of the mock.
     * @return value of the function.
     * @throws EvaluationException if the function cannot be evaluated.
     */
    private static double evaluate(final BlockLevenbergMarquardtGroupFunctionEvaluator evaluator, final int group,
                                   final int i, final InvocationOnMock invocation) throws EvaluationException {
        return evaluator.evaluate(group, i, invocation.getArgument(BLOCK_ARGUMENT),
                invocation.getArgument(POINT_ARGUMENT), invocation.getArgument(COMMON_ARGUMENT),
                invocation.getArgument(BLOCK_PARAMS_ARGUMENT), invocation.getArgument(COMMON_DERIVATIVES_ARGUMENT),
                invocation.getArgument(BLOCK_DERIVATIVES_ARGUMENT));
    }

    /**
     * Creates the evaluator of the line {@code y = c x + b}, having extra common parameters that are not used.
     *
     * @param numParams total number of parameters.
     * @return evaluator.
     */
    private static BlockLevenbergMarquardtGroupFunctionEvaluator lineEvaluator(final int numParams) {
        final var evaluator = mock(BlockLevenbergMarquardtGroupFunctionEvaluator.class);
        when(evaluator.getNumberOfDimensions()).thenReturn(1);
        when(evaluator.createInitialParametersArray()).thenReturn(new double[numParams]);
        try {
            when(evaluator.evaluate(anyInt(), anyInt(), anyInt(), any(), any(), any(), any(), any()))
                    .thenAnswer(invocation -> {
                        final double[] point = invocation.getArgument(POINT_ARGUMENT);
                        final double[] common = invocation.getArgument(COMMON_ARGUMENT);
                        final double[] block = invocation.getArgument(BLOCK_PARAMS_ARGUMENT);
                        final double[] commonDerivatives = invocation.getArgument(COMMON_DERIVATIVES_ARGUMENT);
                        final double[] blockDerivatives = invocation.getArgument(BLOCK_DERIVATIVES_ARGUMENT);
                        Arrays.fill(commonDerivatives, 0.0);
                        commonDerivatives[0] = point[0];
                        blockDerivatives[0] = 1.0;
                        return common[0] * point[0] + block[0];
                    });
        } catch (final EvaluationException e) {
            throw new IllegalStateException(e);
        }
        return evaluator;
    }

    /**
     * Creates a group of samples of a line belonging to the first block.
     *
     * @param values values of the samples, placed at consecutive integer points.
     * @return group.
     * @throws WrongSizeException if the points cannot be created.
     */
    private static BlockLevenbergMarquardtSampleGroup lineGroup(final double[] values) throws WrongSizeException {
        final var x = new Matrix(values.length, 1);
        final var sig = new double[values.length];
        for (var i = 0; i < values.length; i++) {
            x.setElementAt(i, 0, i);
            sig[i] = 1.0;
        }
        return new BlockLevenbergMarquardtSampleGroup(new int[values.length], null, x, values, sig);
    }

    /**
     * Creates a fitter of a line having a single block with the intercept.
     *
     * @param values    values of the samples.
     * @param numCommon number of common parameters, of which only the first one is used.
     * @return fitter.
     * @throws WrongSizeException if the points cannot be created.
     */
    private static BlockLevenbergMarquardtGroupFitter lineFitter(final double[] values, final int numCommon)
            throws WrongSizeException {
        return new BlockLevenbergMarquardtGroupFitter(lineEvaluator(numCommon + 1),
                BlockLevenbergMarquardtGroupReader.of(lineGroup(values), 1), numCommon, new int[]{1});
    }

    /**
     * Stores the covariances received by a listener.
     *
     * @param listener          mock of the listener.
     * @param blockCovars       where the covariances of the blocks are stored.
     * @param blockCommonCovars where the covariances between blocks and common parameters are stored.
     * @throws EvaluationException never, since the listener is a mock.
     */
    private static void capture(final BlockLevenbergMarquardtBlockCovarianceListener listener,
                                final ArrayList<Matrix> blockCovars, final ArrayList<Matrix> blockCommonCovars)
            throws EvaluationException {
        doAnswer(invocation -> {
            blockCovars.add(invocation.getArgument(SAMPLE_ARGUMENT));
            blockCommonCovars.add(invocation.getArgument(BLOCK_ARGUMENT));
            return null;
        }).when(listener).onBlockCovariance(anyInt(), any(), any());
    }

    /**
     * Compares the parameters and quality of a fit with those of the current block fitter.
     *
     * @param expected current block fitter.
     * @param actual   group fitter.
     * @throws MaxIterationsExceededException if the probability cannot be computed.
     */
    private static void assertSameFit(final BlockLevenbergMarquardtMultiDimensionFitter expected,
                                      final BlockLevenbergMarquardtGroupFitter actual)
            throws MaxIterationsExceededException {
        final var a = expected.getA();
        for (var j = 0; j < a.length; j++) {
            assertRelative(a[j], actual.getA()[j]);
        }
        assertRelative(expected.getChisq(), actual.getChisq());
        assertRelative(expected.getReducedChisq(), actual.getReducedChisq());
        assertRelative(expected.getMse(), actual.getMse());
        assertRelative(expected.getP(), actual.getP());
        assertRelative(expected.getQ(), actual.getQ());
        assertEquals(expected.getChisqDegreesOfFreedom(), actual.getChisqDegreesOfFreedom());
    }

    /**
     * Compares all covariances with those of the current block fitter.
     *
     * @param expected          current block fitter.
     * @param actual            group fitter.
     * @param blockCovars       covariances of the blocks received by the listener.
     * @param blockCommonCovars covariances between blocks and common parameters received by the listener.
     */
    private static void assertSameCovariances(final BlockLevenbergMarquardtMultiDimensionFitter expected,
                                              final BlockLevenbergMarquardtGroupFitter actual,
                                              final ArrayList<Matrix> blockCovars,
                                              final ArrayList<Matrix> blockCommonCovars) {
        assertRelative(expected.getCommonCovar(), actual.getCommonCovar());
        assertEquals(expected.getNumberOfBlocks(), blockCovars.size());
        for (var b = 0; b < blockCovars.size(); b++) {
            assertRelative(expected.getBlockCovar(b), blockCovars.get(b));
            assertRelative(expected.getBlockCommonCovar(b), blockCommonCovars.get(b));
        }
    }

    /**
     * Compares all elements of two matrices with a relative tolerance.
     *
     * @param expected expected matrix.
     * @param actual   actual matrix.
     */
    private static void assertRelative(final Matrix expected, final Matrix actual) {
        assertEquals(expected.getRows(), actual.getRows());
        assertEquals(expected.getColumns(), actual.getColumns());
        for (var j = 0; j < expected.getRows(); j++) {
            for (var k = 0; k < expected.getColumns(); k++) {
                assertRelative(expected.getElementAt(j, k), actual.getElementAt(j, k));
            }
        }
    }

    /**
     * Compares two values with a tolerance relative to the expected one.
     *
     * @param expected expected value.
     * @param actual   actual value.
     */
    private static void assertRelative(final double expected, final double actual) {
        assertEquals(expected, actual, TOLERANCE * Math.abs(expected));
    }
}
