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
import com.irurueta.statistics.UniformRandomizer;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

import java.util.Arrays;
import java.util.Random;

import static org.junit.jupiter.api.Assertions.*;
import static org.mockito.ArgumentMatchers.any;
import static org.mockito.ArgumentMatchers.anyInt;
import static org.mockito.Mockito.doAnswer;
import static org.mockito.Mockito.doThrow;
import static org.mockito.Mockito.mock;
import static org.mockito.Mockito.when;

/**
 * Unit tests for {@link BlockLevenbergMarquardtMultiVariateFitter}.
 */
class BlockLevenbergMarquardtMultiVariateFitterTest {

    /**
     * Seed of the random generators.
     */
    private static final long SEED = 68L;

    /**
     * Number of parameters of each block of the problems used to check the chi square statistics.
     */
    private static final int[] STATISTICS_BLOCK_SIZES = {3, 4, 3};

    /**
     * Number of samples of each block of the problems used to check the chi square statistics.
     */
    private static final int STATISTICS_SAMPLES_PER_BLOCK = 12;

    /**
     * Number of outputs of the problems used to check the chi square statistics.
     */
    private static final int STATISTICS_OUTPUTS = 2;

    /**
     * Relative tolerance of the comparisons with the dense fitter.
     */
    private static final double RELATIVE_ERROR = 1e-6;

    /**
     * Absolute tolerance added for values that are zero up to rounding.
     */
    private static final double ROUNDING_ERROR = 1e-15;

    /**
     * Maximum difference between an estimated and a true parameter.
     */
    private static final double SOLUTION_ERROR = 5e-2;

    /**
     * Number of blocks of the comparison problem.
     */
    private static final int NUM_BLOCKS = 20;

    /**
     * Minimum block size.
     */
    private static final int MIN_BLOCK_SIZE = 3;

    /**
     * Number of different block sizes.
     */
    private static final int BLOCK_SIZE_RANGE = 4;

    /**
     * Number of samples of each block of the comparison problem.
     */
    private static final int SAMPLES_PER_BLOCK = 12;

    /**
     * Held common parameter.
     */
    private static final int HELD_COMMON = 1;

    /**
     * Block having a held parameter.
     */
    private static final int HELD_BLOCK = 3;

    /**
     * Difference between a held value and the true one.
     */
    private static final double HELD_ERROR = 5e-2;

    /**
     * Number of blocks of the large problem.
     */
    private static final int LARGE_BLOCKS = 20_000;

    /**
     * Number of parameters of each block of the large problem and of the linear problems.
     */
    private static final int LARGE_BLOCK_SIZE = 3;

    /**
     * Number of samples of each block of the large problem.
     */
    private static final int LARGE_SAMPLES_PER_BLOCK = 4;

    /**
     * Number of common parameters of the large problem.
     */
    private static final int LARGE_COMMON = 2;

    /**
     * Maximum error of the large problem, having no noise.
     */
    private static final double EXACT_ERROR = 1e-6;

    /**
     * Number of blocks of the singular problems.
     */
    private static final int SINGULAR_BLOCKS = 3;

    /**
     * Number of samples of each block of the singular problems.
     */
    private static final int SINGULAR_SAMPLES = 5;

    /**
     * Number of common parameters used to make the structure inconsistent.
     */
    private static final int WRONG_NUM_COMMON = 4;

    /**
     * Samples per block giving zero degrees of freedom, for 2 blocks of 2 and 3 parameters.
     */
    private static final int ZERO_FREEDOM_SAMPLES = 5;

    /**
     * Value larger than the default one for the convergence parameter.
     */
    private static final int OTHER_NDONE = 7;

    /**
     * Other maximum number of iterations.
     */
    private static final int OTHER_ITMAX = 100;

    /**
     * Other tolerance.
     */
    private static final double OTHER_TOL = 1e-4;

    /**
     * Verifies the values of a new instance.
     *
     * @throws MaxIterationsExceededException if the probability cannot be computed.
     */
    @Test
    void constructor_whenNoArguments_setsDefaultValues() throws MaxIterationsExceededException {
        final var fitter = new BlockLevenbergMarquardtMultiVariateFitter();

        assertEquals(BlockLevenbergMarquardtMultiVariateFitter.DEFAULT_NDONE, fitter.getNdone());
        assertEquals(BlockLevenbergMarquardtMultiVariateFitter.DEFAULT_ITMAX, fitter.getItmax());
        assertEquals(BlockLevenbergMarquardtMultiVariateFitter.DEFAULT_TOL, fitter.getTol());
        assertEquals(BlockLevenbergMarquardtMultiVariateFitter.DEFAULT_ADJUST_COVARIANCE,
                fitter.isCovarianceAdjusted());
        assertNull(fitter.getFunctionEvaluator());
        assertNull(fitter.getA());
        assertNull(fitter.getX());
        assertNull(fitter.getY());
        assertNull(fitter.getSig());
        assertNull(fitter.getCovar());
        assertNull(fitter.getCommonCovar());
        assertEquals(0, fitter.getNumberOfCommonParameters());
        assertEquals(0, fitter.getNumberOfBlocks());
        assertEquals(0, fitter.getChisqDegreesOfFreedom());
        assertEquals(0.0, fitter.getChisq());
        assertEquals(0.0, fitter.getMse());
        assertEquals(1.0, fitter.getP());
        assertEquals(0.0, fitter.getQ());
        assertFalse(fitter.isReady());
        assertFalse(fitter.isResultAvailable());
    }

    /**
     * Verifies that an instance with all data is ready and exposes its block structure.
     *
     * @throws WrongSizeException  if the problem cannot be created.
     * @throws EvaluationException if the problem cannot be created.
     */
    @Test
    void constructor_whenAllDataIsProvided_setsBlockStructure() throws WrongSizeException, EvaluationException {
        final var problem = createProblem();
        final var fitter = problem.blockFitter();

        assertTrue(fitter.isReady());
        assertFalse(fitter.isResultAvailable());
        assertSame(problem.x(), fitter.getX());
        assertSame(problem.y(), fitter.getY());
        assertArrayEquals(problem.sig(), fitter.getSig());
        assertArrayEquals(problem.blockEvaluator().createInitialParametersArray(), fitter.getA());
        assertEquals(BlockFittingProblem.NUM_COMMON, fitter.getNumberOfCommonParameters());
        assertEquals(NUM_BLOCKS, fitter.getNumberOfBlocks());
        final var sizes = problem.blockSizes();
        for (var b = 0; b < NUM_BLOCKS; b++) {
            assertEquals(sizes[b], fitter.getBlockSize(b));
            assertEquals(problem.offset(b), fitter.getBlockOffset(b));
            assertNull(fitter.getBlockCovar(b));
            assertNull(fitter.getBlockCommonCovar(b));
        }
    }

    /**
     * Verifies that a constant standard deviation is expanded to all samples.
     *
     * @throws WrongSizeException  if the problem cannot be created.
     * @throws EvaluationException if the problem cannot be created.
     */
    @Test
    void constructor_whenSigIsConstant_fillsSig() throws WrongSizeException, EvaluationException {
        final var problem = createProblem();

        final var fitter = new BlockLevenbergMarquardtMultiVariateFitter(problem.blockEvaluator(), problem.x(),
                problem.y(), 1.0, BlockFittingProblem.NUM_COMMON, problem.blockSizes(), problem.sampleBlocks());

        assertEquals(problem.x().getRows(), fitter.getSig().length);
        assertTrue(Arrays.stream(fitter.getSig()).allMatch(value -> value == 1.0));
        assertTrue(fitter.isReady());
    }

    /**
     * Verifies that data of inconsistent sizes is rejected.
     *
     * @throws WrongSizeException  if the problem cannot be created.
     * @throws EvaluationException if the problem cannot be created.
     */
    @Test
    void constructor_whenSigHasWrongLength_throwsIllegalArgumentException()
            throws WrongSizeException, EvaluationException {
        final var problem = createProblem();
        final var evaluator = problem.blockEvaluator();
        final var x = problem.x();
        final var y = problem.y();
        final var sizes = problem.blockSizes();
        final var blocks = problem.sampleBlocks();

        assertThrows(IllegalArgumentException.class, () -> new BlockLevenbergMarquardtMultiVariateFitter(evaluator,
                x, y, new double[1], BlockFittingProblem.NUM_COMMON, sizes, blocks));
    }

    /**
     * Verifies that the configuration can be changed.
     */
    @Test
    void setNdone_whenValid_updatesConfiguration() {
        final var fitter = new BlockLevenbergMarquardtMultiVariateFitter();

        fitter.setNdone(OTHER_NDONE);
        fitter.setItmax(OTHER_ITMAX);
        fitter.setTol(OTHER_TOL);
        fitter.setCovarianceAdjusted(false);

        assertEquals(OTHER_NDONE, fitter.getNdone());
        assertEquals(OTHER_ITMAX, fitter.getItmax());
        assertEquals(OTHER_TOL, fitter.getTol());
        assertFalse(fitter.isCovarianceAdjusted());
    }

    /**
     * Verifies that invalid configuration values are rejected.
     */
    @Test
    void setNdone_whenNotPositive_throwsIllegalArgumentException() {
        final var fitter = new BlockLevenbergMarquardtMultiVariateFitter();

        assertThrows(IllegalArgumentException.class, () -> fitter.setNdone(0));
        assertThrows(IllegalArgumentException.class, () -> fitter.setItmax(0));
        assertThrows(IllegalArgumentException.class, () -> fitter.setTol(0.0));
    }

    /**
     * Verifies that a null evaluator keeps the instance not ready.
     */
    @Test
    void setFunctionEvaluator_whenNull_isNotReady() {
        final var fitter = new BlockLevenbergMarquardtMultiVariateFitter();

        fitter.setFunctionEvaluator(null);

        assertNull(fitter.getFunctionEvaluator());
        assertNull(fitter.getA());
        assertFalse(fitter.isReady());
    }

    /**
     * Verifies that invalid block structures are rejected.
     */
    @Test
    void setBlocks_whenStructureIsInvalid_throwsIllegalArgumentException() {
        final var fitter = new BlockLevenbergMarquardtMultiVariateFitter();
        final var sizes = new int[]{1, 2};
        final var blocks = new int[]{0, 1};

        assertThrows(IllegalArgumentException.class, () -> fitter.setBlocks(0, sizes, blocks));
        assertThrows(IllegalArgumentException.class, () -> fitter.setBlocks(1, new int[0], blocks));
        assertThrows(IllegalArgumentException.class, () -> fitter.setBlocks(1, null, blocks));
        assertThrows(IllegalArgumentException.class, () -> fitter.setBlocks(1, sizes, null));
        assertThrows(IllegalArgumentException.class, () -> fitter.setBlocks(1, new int[]{1, 0}, blocks));
        assertThrows(IllegalArgumentException.class, () -> fitter.setBlocks(1, sizes, new int[]{0, -1}));
        assertThrows(IllegalArgumentException.class, () -> fitter.setBlocks(1, sizes, new int[]{0, 2}));
        assertEquals(0, fitter.getNumberOfBlocks());
    }

    /**
     * Verifies that block arrays are copied.
     */
    @Test
    void setBlocks_whenArraysAreModifiedAfterwards_keepsOriginalValues() {
        final var fitter = new BlockLevenbergMarquardtMultiVariateFitter();
        final var sizes = new int[]{1, 2};
        final var blocks = new int[]{0, 1};
        fitter.setBlocks(1, sizes, blocks);

        sizes[0] = LARGE_BLOCK_SIZE;

        assertEquals(1, fitter.getBlockSize(0));
        assertEquals(2, fitter.getBlockOffset(1));
    }

    /**
     * Verifies that block getters reject blocks out of range, before and after a fit.
     *
     * @param block block out of range.
     * @throws WrongSizeException  if the problem cannot be created.
     * @throws EvaluationException if the problem cannot be created.
     * @throws FittingException    if fitting fails.
     * @throws NotReadyException   never.
     */
    @ParameterizedTest
    @ValueSource(ints = {-1, NUM_BLOCKS})
    void getBlockCovar_whenBlockIsOutOfRange_throwsIllegalArgumentException(final int block)
            throws WrongSizeException, EvaluationException, FittingException, NotReadyException {
        final var fitter = createProblem().blockFitter();
        fitter.fit();

        assertThrows(IllegalArgumentException.class, () -> fitter.getBlockCovar(block));
        assertThrows(IllegalArgumentException.class, () -> fitter.getBlockCommonCovar(block));
        assertThrows(IllegalArgumentException.class, () -> fitter.getBlockSize(block));
        assertThrows(IllegalArgumentException.class, () -> fitter.getBlockOffset(block));
    }

    /**
     * Verifies that any block is out of range before the structure is set.
     */
    @Test
    void getBlockSize_whenStructureIsNotSet_throwsIllegalArgumentException() {
        final var fitter = new BlockLevenbergMarquardtMultiVariateFitter();

        assertThrows(IllegalArgumentException.class, () -> fitter.getBlockSize(0));
        assertThrows(IllegalArgumentException.class, () -> fitter.getBlockCovar(0));
    }

    /**
     * AC1: parameters and statistics match those of the dense fitter.
     *
     * @throws WrongSizeException             if the problem cannot be created.
     * @throws EvaluationException            if the problem cannot be created.
     * @throws FittingException               if fitting fails.
     * @throws NotReadyException              never.
     * @throws MaxIterationsExceededException if the probability cannot be computed.
     */
    @Test
    void fit_whenNoParameterIsHeld_matchesDenseFitter() throws WrongSizeException, EvaluationException,
            FittingException, NotReadyException, MaxIterationsExceededException {
        final var problem = createProblem();
        final var fitter = problem.blockFitter();
        final var dense = problem.denseFitter();

        fitter.fit();
        dense.fit();

        assertTrue(fitter.isResultAvailable());
        assertNull(fitter.getCovar());
        assertMatchesDense(dense, fitter);
        assertArrayEquals(problem.trueParams(), fitter.getA(), SOLUTION_ERROR);
    }

    /**
     * AC3: covariance blocks match the regions of the dense covariance.
     *
     * @param adjusted whether covariance is adjusted.
     * @throws WrongSizeException  if the problem cannot be created.
     * @throws EvaluationException if the problem cannot be created.
     * @throws FittingException    if fitting fails.
     * @throws NotReadyException   never.
     */
    @ParameterizedTest
    @ValueSource(booleans = {true, false})
    void fit_whenCovarianceAdjustmentIsSet_matchesDenseCovariance(final boolean adjusted)
            throws WrongSizeException, EvaluationException, FittingException, NotReadyException {
        final var problem = createProblem();
        final var fitter = problem.blockFitter();
        final var dense = problem.denseFitter();
        fitter.setCovarianceAdjusted(adjusted);
        dense.setCovarianceAdjusted(adjusted);

        fitter.fit();
        dense.fit();

        assertCovarianceMatchesDense(dense.getCovar(), fitter);
    }

    /**
     * AC2: the comparison holds when parameters are held, and held values do not change and have no covariance.
     *
     * @param adjusted whether covariance is adjusted.
     * @throws WrongSizeException             if the problem cannot be created.
     * @throws EvaluationException            if the problem cannot be created.
     * @throws FittingException               if fitting fails.
     * @throws NotReadyException              never.
     * @throws MaxIterationsExceededException if the probability cannot be computed.
     */
    @ParameterizedTest
    @ValueSource(booleans = {true, false})
    void fit_whenParametersAreHeld_matchesDenseFitter(final boolean adjusted) throws WrongSizeException,
            EvaluationException, FittingException, NotReadyException, MaxIterationsExceededException {
        final var problem = createProblem();
        final var fitter = problem.blockFitter();
        final var dense = problem.denseFitter();
        fitter.setCovarianceAdjusted(adjusted);
        dense.setCovarianceAdjusted(adjusted);
        final var heldInBlock = problem.offset(HELD_BLOCK) + 1;
        final var commonValue = problem.trueParams()[HELD_COMMON] + HELD_ERROR;
        final var blockValue = problem.trueParams()[heldInBlock] + HELD_ERROR;
        fitter.hold(HELD_COMMON, commonValue);
        fitter.hold(heldInBlock, blockValue);
        dense.hold(HELD_COMMON, commonValue);
        dense.hold(heldInBlock, blockValue);

        fitter.fit();
        dense.fit();

        assertEquals(commonValue, fitter.getA()[HELD_COMMON]);
        assertEquals(blockValue, fitter.getA()[heldInBlock]);
        assertMatchesDense(dense, fitter);
        final var common = fitter.getCommonCovar();
        for (var k = 0; k < BlockFittingProblem.NUM_COMMON; k++) {
            assertEquals(0.0, common.getElementAt(HELD_COMMON, k));
            assertEquals(0.0, common.getElementAt(k, HELD_COMMON));
        }
        for (var b = 0; b < NUM_BLOCKS; b++) {
            final var blockCommon = fitter.getBlockCommonCovar(b);
            for (var j = 0; j < blockCommon.getRows(); j++) {
                assertEquals(0.0, blockCommon.getElementAt(j, HELD_COMMON));
            }
        }
        final var block = fitter.getBlockCovar(HELD_BLOCK);
        for (var k = 0; k < block.getRows(); k++) {
            assertEquals(0.0, block.getElementAt(1, k));
            assertEquals(0.0, block.getElementAt(k, 1));
        }
        for (var k = 0; k < BlockFittingProblem.NUM_COMMON; k++) {
            assertEquals(0.0, fitter.getBlockCommonCovar(HELD_BLOCK).getElementAt(1, k));
        }
        if (!adjusted) {
            assertCovarianceMatchesDense(dense.getCovar(), fitter);
        }
    }

    /**
     * Verifies that released parameters are estimated again.
     *
     * @throws WrongSizeException             if the problem cannot be created.
     * @throws EvaluationException            if the problem cannot be created.
     * @throws FittingException               if fitting fails.
     * @throws NotReadyException              never.
     * @throws MaxIterationsExceededException if the probability cannot be computed.
     */
    @Test
    void free_whenParameterWasHeld_estimatesItAgain() throws WrongSizeException, EvaluationException,
            FittingException, NotReadyException, MaxIterationsExceededException {
        final var problem = createProblem();
        final var fitter = problem.blockFitter();
        final var dense = problem.denseFitter();
        final var initial = fitter.getA()[HELD_COMMON];
        fitter.hold(HELD_COMMON, initial);

        fitter.free(HELD_COMMON);
        fitter.fit();
        dense.fit();

        assertNotEquals(initial, fitter.getA()[HELD_COMMON]);
        assertMatchesDense(dense, fitter);
        assertCovarianceMatchesDense(dense.getCovar(), fitter);
    }

    /**
     * Verifies a block having all its parameters held.
     *
     * @throws WrongSizeException             if the problem cannot be created.
     * @throws EvaluationException            if the problem cannot be created.
     * @throws FittingException               if fitting fails.
     * @throws NotReadyException              never.
     * @throws MaxIterationsExceededException if the probability cannot be computed.
     */
    @Test
    void fit_whenWholeBlockIsHeld_matchesDenseFitter() throws WrongSizeException, EvaluationException,
            FittingException, NotReadyException, MaxIterationsExceededException {
        final var problem = createProblem();
        final var fitter = problem.blockFitter();
        final var dense = problem.denseFitter();
        fitter.setCovarianceAdjusted(false);
        dense.setCovarianceAdjusted(false);
        final var offset = problem.offset(HELD_BLOCK);
        final var size = problem.blockSizes()[HELD_BLOCK];
        for (var j = 0; j < size; j++) {
            fitter.hold(offset + j, problem.trueParams()[offset + j]);
            dense.hold(offset + j, problem.trueParams()[offset + j]);
        }

        fitter.fit();
        dense.fit();

        assertMatchesDense(dense, fitter);
        assertCovarianceMatchesDense(dense.getCovar(), fitter);
        assertTrue(fitter.getBlockCovar(HELD_BLOCK).equals(new Matrix(size, size)));
    }

    /**
     * AC5: a problem with a large number of blocks is fitted with the default heap.
     *
     * @throws WrongSizeException if matrices cannot be created.
     * @throws FittingException   if fitting fails.
     * @throws NotReadyException  never.
     */
    @Test
    void fit_whenThereAreManyBlocks_estimatesParameters()
            throws WrongSizeException, FittingException, NotReadyException {
        final var uniform = new UniformRandomizer(new Random(SEED));
        final var numSamples = LARGE_BLOCKS * LARGE_SAMPLES_PER_BLOCK;
        final var trueParams = new double[LARGE_COMMON + LARGE_BLOCKS * LARGE_BLOCK_SIZE];
        for (var j = 0; j < trueParams.length; j++) {
            trueParams[j] = uniform.nextDouble(-1.0, 1.0);
        }
        final var x = new Matrix(numSamples, LARGE_BLOCK_SIZE);
        final var y = new Matrix(numSamples, 1);
        final var sampleBlocks = new int[numSamples];
        for (var i = 0; i < numSamples; i++) {
            final var block = i / LARGE_SAMPLES_PER_BLOCK;
            final var row = i % LARGE_SAMPLES_PER_BLOCK;
            sampleBlocks[i] = block;
            final var u = uniform.nextDouble(-1.0, 1.0);
            final var v = row % 2 == 0 ? -1.0 : 1.0;
            final var w = row < 2 ? -1.0 : 1.0;
            x.setElementAt(i, 0, u);
            x.setElementAt(i, 1, v);
            x.setElementAt(i, 2, w);
            final var offset = LARGE_COMMON + block * LARGE_BLOCK_SIZE;
            y.setElementAt(i, 0, trueParams[0] * u + trueParams[1] * u * u + trueParams[offset]
                    + trueParams[offset + 1] * v + trueParams[offset + 2] * w);
        }
        final var sizes = new int[LARGE_BLOCKS];
        Arrays.fill(sizes, LARGE_BLOCK_SIZE);
        final var evaluator = new LinearEvaluator(trueParams.length, (point, commonRow, blockRow) -> {
            commonRow[0] = point[0];
            commonRow[1] = point[0] * point[0];
            blockRow[0] = 1.0;
            blockRow[1] = point[1];
            blockRow[2] = point[2];
        });
        final var fitter = new BlockLevenbergMarquardtMultiVariateFitter(evaluator, x, y, 1.0, LARGE_COMMON, sizes,
                sampleBlocks);

        fitter.fit();

        assertArrayEquals(trueParams, fitter.getA(), EXACT_ERROR);
        assertEquals(LARGE_COMMON, fitter.getCommonCovar().getRows());
        assertEquals(LARGE_BLOCK_SIZE, fitter.getBlockCovar(LARGE_BLOCKS - 1).getRows());
    }

    /**
     * Checks that setting the evaluator after a fit discards the result.
     *
     * @throws WrongSizeException  if matrices cannot be created.
     * @throws EvaluationException if evaluation fails.
     * @throws FittingException    if fitting fails.
     * @throws NotReadyException   if data is missing.
     */
    @Test
    void setFunctionEvaluator_whenResultIsAvailable_discardsResult()
            throws WrongSizeException, EvaluationException, FittingException, NotReadyException {
        final var problem = createProblem();
        final var fitter = problem.blockFitter();
        fitter.fit();
        assertTrue(fitter.isResultAvailable());

        fitter.setFunctionEvaluator(problem.blockEvaluator());

        assertFalse(fitter.isResultAvailable());
        assertNull(fitter.getCommonCovar());
    }

    /**
     * Checks that setting input data after a fit discards the result and its covariance blocks.
     *
     * @throws WrongSizeException  if matrices cannot be created.
     * @throws EvaluationException if evaluation fails.
     * @throws FittingException    if fitting fails.
     * @throws NotReadyException   if data is missing.
     */
    @Test
    void setInputData_whenResultIsAvailable_discardsResult()
            throws WrongSizeException, EvaluationException, FittingException, NotReadyException {
        final var problem = createProblem();
        final var fitter = problem.blockFitter();
        fitter.fit();
        assertNotNull(fitter.getCommonCovar());

        fitter.setInputData(problem.x(), problem.y(), problem.sig());

        assertFalse(fitter.isResultAvailable());
        assertNull(fitter.getCommonCovar());
        assertNull(fitter.getBlockCovar(0));
        assertNull(fitter.getBlockCommonCovar(0));
    }

    /**
     * Checks that setting the block structure after a fit discards the result.
     *
     * @throws WrongSizeException  if matrices cannot be created.
     * @throws EvaluationException if evaluation fails.
     * @throws FittingException    if fitting fails.
     * @throws NotReadyException   if data is missing.
     */
    @Test
    void setBlocks_whenResultIsAvailable_discardsResult()
            throws WrongSizeException, EvaluationException, FittingException, NotReadyException {
        final var problem = createProblem();
        final var fitter = problem.blockFitter();
        fitter.fit();
        assertTrue(fitter.isResultAvailable());

        fitter.setBlocks(BlockFittingProblem.NUM_COMMON, problem.blockSizes(), problem.sampleBlocks());

        assertFalse(fitter.isResultAvailable());
        assertNull(fitter.getCommonCovar());
    }

    /**
     * Verifies a second fit on the same instance with different data.
     *
     * @throws WrongSizeException  if the problem cannot be created.
     * @throws EvaluationException if the problem cannot be created.
     * @throws FittingException    if fitting fails.
     * @throws NotReadyException   never.
     */
    @Test
    void fit_whenCalledAgainWithOtherData_matchesNewInstance()
            throws WrongSizeException, EvaluationException, FittingException, NotReadyException {
        final var fitter = createProblem().blockFitter();
        fitter.fit();
        final var other = new BlockFittingProblem(SEED + 2, new int[]{2, 4, 2}, SAMPLES_PER_BLOCK);
        final var expected = other.blockFitter();
        expected.fit();

        fitter.setFunctionEvaluator(other.blockEvaluator());
        assertNull(fitter.getCommonCovar());
        fitter.setInputData(other.x(), other.y(), other.sig());
        fitter.setBlocks(BlockFittingProblem.NUM_COMMON, other.blockSizes(), other.sampleBlocks());
        fitter.fit();

        assertArrayEquals(expected.getA(), fitter.getA());
        assertEquals(expected.getChisq(), fitter.getChisq());
        assertTrue(expected.getCommonCovar().equals(fitter.getCommonCovar()));
        assertTrue(expected.getBlockCovar(1).equals(fitter.getBlockCovar(1)));
    }

    /**
     * Verifies that a failed fit discards previous covariances.
     *
     * @throws WrongSizeException  if the problem cannot be created.
     * @throws EvaluationException if the problem cannot be created.
     * @throws FittingException    if the first fit fails.
     * @throws NotReadyException   never.
     */
    @Test
    void fit_whenMaximumIterationsAreReached_throwsFittingExceptionAndDiscardsCovariances()
            throws WrongSizeException, EvaluationException, FittingException, NotReadyException {
        final var fitter = createProblem().blockFitter();
        fitter.fit();
        fitter.setItmax(1);

        final var exception = assertThrows(FittingException.class, fitter::fit);

        assertEquals("too many iterations", exception.getMessage());
        assertFalse(fitter.isResultAvailable());
        assertNull(fitter.getCommonCovar());
        assertNull(fitter.getBlockCovar(0));
        assertNull(fitter.getBlockCommonCovar(0));
    }

    /**
     * AC6: a block without samples is reported.
     *
     * @throws WrongSizeException  if the problem cannot be created.
     * @throws EvaluationException if the problem cannot be created.
     */
    @Test
    void fit_whenBlockHasNoSamples_throwsFittingException() throws WrongSizeException, EvaluationException {
        final var problem = createProblem();
        final var fitter = problem.blockFitter();
        final var sampleBlocks = problem.sampleBlocks();
        for (var i = 0; i < sampleBlocks.length; i++) {
            if (sampleBlocks[i] == HELD_BLOCK) {
                sampleBlocks[i] = 0;
            }
        }
        fitter.setBlocks(BlockFittingProblem.NUM_COMMON, problem.blockSizes(), sampleBlocks);

        final var exception = assertThrows(FittingException.class, fitter::fit);

        assertEquals("singular system for block " + HELD_BLOCK, exception.getMessage());
    }

    /**
     * AC6: a common offset that every block can absorb makes the reduced system singular, although rounding errors
     * leave it slightly different from zero. With the data of this seed and size the remaining pivot is positive, so
     * that only the relative pivot check detects the singularity.
     *
     * @throws WrongSizeException if matrices cannot be created.
     */
    @Test
    void fit_whenBlocksAbsorbCommonParameter_throwsFittingException() throws WrongSizeException {
        final var fitter = createLinearFitter(1, (point, commonRow, blockRow) -> {
            commonRow[0] = 1.0;
            blockRow[0] = 1.0;
            blockRow[1] = point[1];
            blockRow[2] = point[2];
        });

        final var exception = assertThrows(FittingException.class, fitter::fit);

        assertEquals("singular reduced system of common parameters", exception.getMessage());
    }

    /**
     * AC6: two dependent common parameters make the reduced system singular.
     *
     * @throws WrongSizeException if matrices cannot be created.
     */
    @Test
    void fit_whenCommonParametersAreDependent_throwsFittingException() throws WrongSizeException {
        final var fitter = createLinearFitter(2, (point, commonRow, blockRow) -> {
            commonRow[0] = point[0];
            commonRow[1] = point[0];
            blockRow[0] = 1.0;
            blockRow[1] = point[1];
            blockRow[2] = point[2];
        });

        final var exception = assertThrows(FittingException.class, fitter::fit);

        assertEquals("singular reduced system of common parameters", exception.getMessage());
    }

    /**
     * Verifies that undefined derivatives are reported as a singular system.
     *
     * @throws WrongSizeException if matrices cannot be created.
     */
    @Test
    void fit_whenDerivativesAreNaN_throwsFittingException() throws WrongSizeException {
        final var fitter = createLinearFitter(1, (point, commonRow, blockRow) -> {
            commonRow[0] = point[0];
            blockRow[0] = Double.NaN;
            blockRow[1] = point[1];
            blockRow[2] = point[2];
        });

        assertThrows(FittingException.class, fitter::fit);
    }

    /**
     * AC6: too few samples leave no degrees of freedom.
     *
     * @param samplesPerBlock samples of each block, giving zero or negative degrees of freedom.
     * @throws WrongSizeException  if the problem cannot be created.
     * @throws EvaluationException if the problem cannot be created.
     */
    @ParameterizedTest
    @ValueSource(ints = {ZERO_FREEDOM_SAMPLES - 1, ZERO_FREEDOM_SAMPLES})
    void fit_whenDegreesOfFreedomAreNotPositive_throwsFittingException(final int samplesPerBlock)
            throws WrongSizeException, EvaluationException {
        // 5 common and 5 block parameters give 10 parameters, for 2 blocks of 4 or 5 samples
        final var problem = new BlockFittingProblem(SEED, new int[]{2, 3}, samplesPerBlock);
        final var fitter = problem.blockFitter();

        final var exception = assertThrows(FittingException.class, fitter::fit);

        assertTrue(exception.getMessage().startsWith("too few samples"));
        assertFalse(fitter.isResultAvailable());
    }

    /**
     * AC6: the number of sample blocks must match the number of samples.
     *
     * @throws WrongSizeException  if the problem cannot be created.
     * @throws EvaluationException if the problem cannot be created.
     */
    @Test
    void fit_whenSampleBlocksHaveWrongLength_throwsIllegalArgumentException()
            throws WrongSizeException, EvaluationException {
        final var problem = createProblem();
        final var fitter = problem.blockFitter();
        fitter.setBlocks(BlockFittingProblem.NUM_COMMON, problem.blockSizes(), new int[1]);

        assertThrows(IllegalArgumentException.class, fitter::fit);
    }

    /**
     * AC6: the number of parameters must match the block structure.
     *
     * @throws WrongSizeException  if the problem cannot be created.
     * @throws EvaluationException if the problem cannot be created.
     */
    @Test
    void fit_whenParametersDoNotMatchBlocks_throwsIllegalArgumentException()
            throws WrongSizeException, EvaluationException {
        final var problem = createProblem();
        final var fitter = problem.blockFitter();
        fitter.setBlocks(WRONG_NUM_COMMON, problem.blockSizes(), problem.sampleBlocks());

        assertThrows(IllegalArgumentException.class, fitter::fit);
    }

    /**
     * AC6: missing evaluator, data or block structure are reported.
     *
     * @throws WrongSizeException  if the problem cannot be created.
     * @throws EvaluationException if the problem cannot be created.
     */
    @Test
    void fit_whenDataIsMissing_throwsNotReadyException() throws WrongSizeException, EvaluationException {
        final var problem = createProblem();

        final var withoutEvaluator = new BlockLevenbergMarquardtMultiVariateFitter();
        withoutEvaluator.setInputData(problem.x(), problem.y(), problem.sig());
        withoutEvaluator.setBlocks(BlockFittingProblem.NUM_COMMON, problem.blockSizes(), problem.sampleBlocks());
        assertFalse(withoutEvaluator.isReady());
        assertThrows(NotReadyException.class, withoutEvaluator::fit);

        final var withoutData = new BlockLevenbergMarquardtMultiVariateFitter();
        withoutData.setFunctionEvaluator(problem.blockEvaluator());
        withoutData.setBlocks(BlockFittingProblem.NUM_COMMON, problem.blockSizes(), problem.sampleBlocks());
        assertThrows(NotReadyException.class, withoutData::fit);

        final var withoutBlocks = new BlockLevenbergMarquardtMultiVariateFitter();
        withoutBlocks.setFunctionEvaluator(problem.blockEvaluator());
        withoutBlocks.setInputData(problem.x(), problem.y(), problem.sig());
        assertThrows(NotReadyException.class, withoutBlocks::fit);
    }

    /**
     * AC6: data whose dimensions do not match the evaluator is reported.
     *
     * @throws WrongSizeException  if the problem cannot be created.
     * @throws EvaluationException if the problem cannot be created.
     */
    @Test
    void fit_whenDimensionsDoNotMatchEvaluator_throwsNotReadyException()
            throws WrongSizeException, EvaluationException {
        final var problem = createProblem();
        final var rows = problem.x().getRows();
        final var fitter = problem.blockFitter();

        fitter.setInputData(new Matrix(rows, 1), problem.y(), problem.sig());
        assertThrows(NotReadyException.class, fitter::fit);

        fitter.setInputData(problem.x(), new Matrix(rows, 1), problem.sig());
        assertThrows(NotReadyException.class, fitter::fit);
    }

    /**
     * Verifies that evaluation failures are wrapped.
     *
     * @throws WrongSizeException  if the problem cannot be created.
     * @throws EvaluationException if the problem cannot be created.
     */
    @Test
    void fit_whenEvaluatorFails_throwsFittingException() throws WrongSizeException, EvaluationException {
        final var problem = createProblem();
        final var evaluator = mock(BlockLevenbergMarquardtMultiVariateFunctionEvaluator.class);
        final var real = problem.blockEvaluator();
        when(evaluator.getNumberOfDimensions()).thenReturn(real.getNumberOfDimensions());
        when(evaluator.getNumberOfVariables()).thenReturn(real.getNumberOfVariables());
        when(evaluator.createInitialParametersArray()).thenReturn(real.createInitialParametersArray());
        doThrow(EvaluationException.class).when(evaluator).evaluate(anyInt(), anyInt(), any(), any(), any(), any(),
                any(), any());
        final var fitter = problem.blockFitter();
        fitter.setFunctionEvaluator(evaluator);

        final var exception = assertThrows(FittingException.class, fitter::fit);

        assertInstanceOf(EvaluationException.class, exception.getCause());
    }

    /**
     * Verifies that the evaluator receives the sample and its block, with Jacobians of the proper sizes.
     *
     * @throws WrongSizeException  if the problem cannot be created.
     * @throws EvaluationException if the problem cannot be created.
     * @throws FittingException    if fitting fails.
     * @throws NotReadyException   never.
     */
    @Test
    void fit_whenEvaluating_providesBlockOfEachSample()
            throws WrongSizeException, EvaluationException, FittingException, NotReadyException {
        final var problem = createProblem();
        final var real = problem.blockEvaluator();
        final var sampleBlocks = problem.sampleBlocks();
        final var sizes = problem.blockSizes();
        final var evaluator = mock(BlockLevenbergMarquardtMultiVariateFunctionEvaluator.class);
        when(evaluator.getNumberOfDimensions()).thenReturn(real.getNumberOfDimensions());
        when(evaluator.getNumberOfVariables()).thenReturn(real.getNumberOfVariables());
        when(evaluator.createInitialParametersArray()).thenReturn(real.createInitialParametersArray());
        doAnswer(invocation -> {
            final int i = invocation.getArgument(0);
            final int block = invocation.getArgument(1);
            final double[] point = invocation.getArgument(2);
            final double[] result = invocation.getArgument(3);
            final double[] commonParams = invocation.getArgument(4);
            final double[] blockParams = invocation.getArgument(5);
            final Matrix commonJacobian = invocation.getArgument(6);
            final Matrix blockJacobian = invocation.getArgument(7);
            assertEquals(sampleBlocks[i], block);
            assertEquals(sizes[block], blockParams.length);
            assertEquals(BlockFittingProblem.NUM_COMMON, commonJacobian.getColumns());
            assertEquals(sizes[block], blockJacobian.getColumns());
            real.evaluate(i, block, point, result, commonParams, blockParams, commonJacobian, blockJacobian);
            return null;
        }).when(evaluator).evaluate(anyInt(), anyInt(), any(), any(), any(), any(), any(), any());
        final var fitter = problem.blockFitter();
        fitter.setFunctionEvaluator(evaluator);

        fitter.fit();

        assertTrue(fitter.isResultAvailable());
        assertSame(evaluator, fitter.getFunctionEvaluator());
    }

    /**
     * Checks that chi square and the probability Q have their expected distribution when the model is correct.
     *
     * @throws Exception if a problem cannot be fitted.
     */
    @Test
    void fit_whenModelIsCorrect_hasExpectedChisqStatistics() throws Exception {
        final var statistics = new ChisqStatistics();
        for (var t = 0; t < ChisqStatistics.TRIALS; t++) {
            // each problem uses the given seed and the next one
            final var problem = new BlockFittingProblem(SEED + 2L * t, STATISTICS_BLOCK_SIZES,
                    STATISTICS_SAMPLES_PER_BLOCK);
            final var fitter = problem.blockFitter();

            fitter.fit();

            statistics.add(fitter.getChisq(), fitter.getChisqDegreesOfFreedom(), fitter.getQ());
        }

        statistics.assertCorrectModel();
    }

    /**
     * Checks that held parameters are not subtracted from the degrees of freedom, so that chi square and the probability
     * Q have their expected distribution when all block parameters are held at their true values.
     *
     * @throws Exception if a problem cannot be fitted.
     */
    @Test
    void fit_whenParametersAreHeld_hasExpectedChisqStatistics() throws Exception {
        final var statistics = new ChisqStatistics();
        for (var t = 0; t < ChisqStatistics.TRIALS; t++) {
            // each problem uses the given seed and the next one
            final var problem = new BlockFittingProblem(SEED + 2L * t, STATISTICS_BLOCK_SIZES,
                    STATISTICS_SAMPLES_PER_BLOCK);
            final var fitter = problem.blockFitter();
            final var trueParams = problem.trueParams();
            for (var j = problem.offset(0); j < trueParams.length; j++) {
                fitter.hold(j, trueParams[j]);
            }

            fitter.fit();

            assertEquals(problem.y().getRows() * STATISTICS_OUTPUTS - problem.offset(0),
                    fitter.getChisqDegreesOfFreedom());
            statistics.add(fitter.getChisq(), fitter.getChisqDegreesOfFreedom(), fitter.getQ());
        }

        statistics.assertCorrectModel();
    }

    /**
     * Checks that the probability Q is close to zero when the data has a term that the model cannot represent.
     *
     * @throws Exception if the problem cannot be fitted.
     */
    @Test
    void fit_whenModelIsWrong_hasZeroQ() throws Exception {
        final var problem = new BlockFittingProblem(SEED, STATISTICS_BLOCK_SIZES, STATISTICS_SAMPLES_PER_BLOCK);
        final var x = problem.x();
        final var y = new Matrix(problem.y());
        final var sig = problem.sig();
        for (var i = 0; i < y.getRows(); i++) {
            final var term = ChisqStatistics.WRONG_TERM_RATIO * sig[i]
                    * Math.sin(ChisqStatistics.WRONG_TERM_FREQUENCY * x.getElementAt(i, 0));
            for (var n = 0; n < STATISTICS_OUTPUTS; n++) {
                y.setElementAt(i, n, y.getElementAt(i, n) + term);
            }
        }
        final var fitter = problem.blockFitter();
        fitter.setInputData(x, y, sig);

        fitter.fit();

        ChisqStatistics.assertWrongModel(fitter.getChisq(), fitter.getChisqDegreesOfFreedom(), fitter.getQ());
    }

    /**
     * Checks that the degrees of freedom of chi square count every output of every sample.
     *
     * @throws Exception if the problem cannot be fitted.
     */
    @Test
    void getChisqDegreesOfFreedom_whenFunctionHasTwoOutputs_countsEveryOutput() throws Exception {
        final var problem = new BlockFittingProblem(SEED, STATISTICS_BLOCK_SIZES, STATISTICS_SAMPLES_PER_BLOCK);
        final var fitter = problem.blockFitter();

        fitter.fit();

        final var numSamples = STATISTICS_BLOCK_SIZES.length * STATISTICS_SAMPLES_PER_BLOCK;
        assertEquals(numSamples * STATISTICS_OUTPUTS - problem.trueParams().length,
                fitter.getChisqDegreesOfFreedom());
    }

    /**
     * Creates the problem used to compare with the dense fitter: 20 blocks of 3 to 6 parameters.
     *
     * @return problem.
     * @throws WrongSizeException  if the problem cannot be created.
     * @throws EvaluationException if the problem cannot be created.
     */
    private static BlockFittingProblem createProblem() throws WrongSizeException, EvaluationException {
        final var sizes = new int[NUM_BLOCKS];
        for (var b = 0; b < NUM_BLOCKS; b++) {
            sizes[b] = MIN_BLOCK_SIZE + b % BLOCK_SIZE_RANGE;
        }
        return new BlockFittingProblem(SEED, sizes, SAMPLES_PER_BLOCK);
    }

    /**
     * Creates a fitter of a linear model having blocks of 3 parameters and random data.
     *
     * @param numCommon number of common parameters.
     * @param basis     basis functions of the model.
     * @return fitter.
     * @throws WrongSizeException if matrices cannot be created.
     */
    private static BlockLevenbergMarquardtMultiVariateFitter createLinearFitter(final int numCommon,
                                                                                final Basis basis)
            throws WrongSizeException {
        final var uniform = new UniformRandomizer(new Random(SEED));
        final var numSamples = SINGULAR_BLOCKS * SINGULAR_SAMPLES;
        final var x = new Matrix(numSamples, LARGE_BLOCK_SIZE);
        final var y = new Matrix(numSamples, 1);
        final var sig = new double[numSamples];
        final var sampleBlocks = new int[numSamples];
        for (var i = 0; i < numSamples; i++) {
            sampleBlocks[i] = i % SINGULAR_BLOCKS;
            for (var d = 0; d < LARGE_BLOCK_SIZE; d++) {
                x.setElementAt(i, d, uniform.nextDouble(-1.0, 1.0));
            }
            y.setElementAt(i, 0, uniform.nextDouble(-1.0, 1.0));
            sig[i] = uniform.nextDouble(1.0, 2.0);
        }
        final var sizes = new int[SINGULAR_BLOCKS];
        Arrays.fill(sizes, LARGE_BLOCK_SIZE);
        final var evaluator = new LinearEvaluator(numCommon + SINGULAR_BLOCKS * LARGE_BLOCK_SIZE, basis);
        return new BlockLevenbergMarquardtMultiVariateFitter(evaluator, x, y, sig, numCommon, sizes, sampleBlocks);
    }

    /**
     * Asserts that two values are equal within the relative tolerance.
     *
     * @param expected expected value.
     * @param actual   actual value.
     */
    private static void assertRelative(final double expected, final double actual) {
        assertEquals(expected, actual, RELATIVE_ERROR * Math.abs(expected) + ROUNDING_ERROR);
    }

    /**
     * Asserts that parameters and statistics match those of the dense fitter.
     *
     * @param dense  dense fitter.
     * @param fitter block fitter.
     * @throws MaxIterationsExceededException if the probability cannot be computed.
     */
    private static void assertMatchesDense(final LevenbergMarquardtMultiVariateFitter dense,
                                           final BlockLevenbergMarquardtMultiVariateFitter fitter)
            throws MaxIterationsExceededException {
        final var expected = dense.getA();
        final var actual = fitter.getA();
        assertEquals(expected.length, actual.length);
        for (var j = 0; j < expected.length; j++) {
            assertRelative(expected[j], actual[j]);
        }
        assertEquals(dense.getChisqDegreesOfFreedom(), fitter.getChisqDegreesOfFreedom());
        assertRelative(dense.getChisq(), fitter.getChisq());
        assertRelative(dense.getReducedChisq(), fitter.getReducedChisq());
        assertRelative(dense.getMse(), fitter.getMse());
        assertRelative(dense.getP(), fitter.getP());
        assertRelative(dense.getQ(), fitter.getQ());
    }

    /**
     * Asserts that every covariance block matches the same region of the dense covariance.
     *
     * @param dense  dense covariance.
     * @param fitter block fitter.
     */
    private static void assertCovarianceMatchesDense(final Matrix dense,
                                                     final BlockLevenbergMarquardtMultiVariateFitter fitter) {
        assertRegion(dense, 0, 0, fitter.getCommonCovar());
        for (var b = 0; b < fitter.getNumberOfBlocks(); b++) {
            final var offset = fitter.getBlockOffset(b);
            assertRegion(dense, offset, offset, fitter.getBlockCovar(b));
            assertRegion(dense, offset, 0, fitter.getBlockCommonCovar(b));
        }
    }

    /**
     * Asserts that a matrix matches a region of another one.
     *
     * @param dense  matrix containing the expected region.
     * @param row    first row of the region.
     * @param column first column of the region.
     * @param actual matrix being compared.
     */
    private static void assertRegion(final Matrix dense, final int row, final int column, final Matrix actual) {
        for (var j = 0; j < actual.getRows(); j++) {
            for (var k = 0; k < actual.getColumns(); k++) {
                assertRelative(dense.getElementAt(row + j, column + k), actual.getElementAt(j, k));
            }
        }
    }

    /**
     * Basis functions of a linear model.
     */
    private interface Basis {

        /**
         * Evaluates the basis functions.
         *
         * @param point     point.
         * @param commonRow values of the basis of the common parameters.
         * @param blockRow  values of the basis of the block parameters.
         */
        void evaluate(double[] point, double[] commonRow, double[] blockRow);
    }

    /**
     * Linear model of one output, on points of three dimensions, starting at zero.
     */
    private static final class LinearEvaluator implements BlockLevenbergMarquardtMultiVariateFunctionEvaluator {

        /**
         * Total number of parameters.
         */
        private final int numParams;

        /**
         * Basis functions.
         */
        private final Basis basis;

        /**
         * Constructor.
         *
         * @param numParams total number of parameters.
         * @param basis     basis functions.
         */
        private LinearEvaluator(final int numParams, final Basis basis) {
            this.numParams = numParams;
            this.basis = basis;
        }

        /**
         * Gets number of dimensions.
         *
         * @return number of dimensions.
         */
        @Override
        public int getNumberOfDimensions() {
            return LARGE_BLOCK_SIZE;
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
         * @return zeros.
         */
        @Override
        public double[] createInitialParametersArray() {
            return new double[numParams];
        }

        /**
         * Evaluates the model.
         *
         * @param i              sample.
         * @param block          block of the sample.
         * @param point          point.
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
            final var commonRow = new double[commonParams.length];
            final var blockRow = new double[blockParams.length];
            basis.evaluate(point, commonRow, blockRow);
            result[0] = 0.0;
            for (var j = 0; j < commonRow.length; j++) {
                result[0] += commonRow[j] * commonParams[j];
                commonJacobian.setElementAt(0, j, commonRow[j]);
            }
            for (var j = 0; j < blockRow.length; j++) {
                result[0] += blockRow[j] * blockParams[j];
                blockJacobian.setElementAt(0, j, blockRow[j]);
            }
        }
    }
}
