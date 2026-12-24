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
 * Unit tests for {@link BlockLevenbergMarquardtMultiDimensionFitter}.
 */
class BlockLevenbergMarquardtMultiDimensionFitterTest {

    /**
     * Seed of the random generators.
     */
    private static final long SEED = 70L;

    /**
     * Number of dimensions of the problems used to check the chi square statistics.
     */
    private static final int STATISTICS_DIMENSIONS = 2;

    /**
     * Number of parameters of each block of the problems used to check the chi square statistics.
     */
    private static final int[] STATISTICS_BLOCK_SIZES = {1, 2, 3, 1, 2};

    /**
     * Number of dimensions of the points.
     */
    private static final int DIMENSIONS = 2;

    /**
     * Number of dimensions of the points of the second data set.
     */
    private static final int OTHER_DIMENSIONS = 3;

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
     * Number of different block sizes.
     */
    private static final int BLOCK_SIZE_RANGE = 3;

    /**
     * Held common parameter.
     */
    private static final int HELD_COMMON = 1;

    /**
     * Block having a held parameter.
     */
    private static final int HELD_BLOCK = 5;

    /**
     * Position within its block of the held block parameter.
     */
    private static final int HELD_IN_BLOCK = 1;

    /**
     * Difference between a held value and the true one.
     */
    private static final double HELD_ERROR = 5e-2;

    /**
     * Number of blocks of the large problem.
     */
    private static final int LARGE_BLOCKS = 20_000;

    /**
     * Number of parameters of each block of the large and singular problems.
     */
    private static final int LARGE_BLOCK_SIZE = 3;

    /**
     * Number of samples of each block of the large problem.
     */
    private static final int LARGE_SAMPLES_PER_BLOCK = 4;

    /**
     * Number of common parameters of the large and singular problems.
     */
    private static final int LARGE_COMMON = 2;

    /**
     * Maximum error of the large problem, having no noise.
     */
    private static final double EXACT_ERROR = 1e-6;

    /**
     * Maximum random displacement of a point of the large problem.
     */
    private static final double JITTER = 0.2;

    /**
     * Points of the samples of a block of the large problem, before adding the random displacement.
     */
    private static final double[] LARGE_POINTS = {-1.5, -0.5, 0.5, 1.5};

    /**
     * Frequency of the basis of the common parameters of the large and singular problems.
     */
    private static final double FREQUENCY = 3.0;

    /**
     * Number of blocks of the singular problems.
     */
    private static final int SINGULAR_BLOCKS = 3;

    /**
     * Number of samples of each block of the singular problems.
     */
    private static final int SINGULAR_SAMPLES = 5;

    /**
     * Number of samples giving zero degrees of freedom for the small problem.
     */
    private static final int ZERO_FREEDOM_SAMPLES = 9;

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
        final var fitter = new BlockLevenbergMarquardtMultiDimensionFitter();

        assertEquals(BlockLevenbergMarquardtMultiDimensionFitter.DEFAULT_NDONE, fitter.getNdone());
        assertEquals(BlockLevenbergMarquardtMultiDimensionFitter.DEFAULT_ITMAX, fitter.getItmax());
        assertEquals(BlockLevenbergMarquardtMultiDimensionFitter.DEFAULT_TOL, fitter.getTol());
        assertEquals(BlockLevenbergMarquardtMultiDimensionFitter.DEFAULT_ADJUST_COVARIANCE,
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
     * Verifies that an instance with all data is ready, exposes its block structure and has no covariances yet.
     *
     * @throws WrongSizeException if matrices cannot be created.
     */
    @Test
    void constructor_whenAllDataIsProvided_setsBlockStructure() throws WrongSizeException {
        final var problem = createProblem(SEED);
        final var fitter = createFitter(problem);

        assertTrue(fitter.isReady());
        assertFalse(fitter.isResultAvailable());
        assertArrayEquals(problem.y(), fitter.getY());
        assertArrayEquals(problem.sig(), fitter.getSig());
        assertArrayEquals(problem.initialParams(), fitter.getA());
        assertEquals(problem.numCommon(), fitter.getNumberOfCommonParameters());
        assertEquals(NUM_BLOCKS, fitter.getNumberOfBlocks());
        assertNull(fitter.getCommonCovar());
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
     * @throws WrongSizeException if matrices cannot be created.
     */
    @Test
    void constructor_whenSigIsConstant_fillsSig() throws WrongSizeException {
        final var problem = createProblem(SEED);

        final var fitter = new BlockLevenbergMarquardtMultiDimensionFitter(problem.multiBlockEvaluator(),
                problem.pointMatrix(), problem.y(), 1.0, problem.numCommon(), problem.blockSizes(),
                problem.sampleBlocks());

        assertEquals(problem.y().length, fitter.getSig().length);
        assertTrue(Arrays.stream(fitter.getSig()).allMatch(value -> value == 1.0));
        assertTrue(fitter.isReady());
    }

    /**
     * Verifies that data of inconsistent sizes is rejected.
     *
     * @throws WrongSizeException if matrices cannot be created.
     */
    @Test
    void constructor_whenSizesAreInconsistent_throwsIllegalArgumentException() throws WrongSizeException {
        final var problem = createProblem(SEED);
        final var evaluator = problem.multiBlockEvaluator();
        final var x = problem.pointMatrix();
        final var y = problem.y();
        final var sig = problem.sig();
        final var shortArray = new double[1];
        final var numCommon = problem.numCommon();
        final var sizes = problem.blockSizes();
        final var blocks = problem.sampleBlocks();

        assertThrows(IllegalArgumentException.class,
                () -> new BlockLevenbergMarquardtMultiDimensionFitter(evaluator, x, y, shortArray, numCommon, sizes,
                        blocks));
        assertThrows(IllegalArgumentException.class,
                () -> new BlockLevenbergMarquardtMultiDimensionFitter(evaluator, x, shortArray, sig, numCommon, sizes,
                        blocks));
        assertThrows(IllegalArgumentException.class,
                () -> new BlockLevenbergMarquardtMultiDimensionFitter(evaluator, x, shortArray, 1.0, numCommon, sizes,
                        blocks));
        final var shortMatrix = new Matrix(1, DIMENSIONS);
        assertThrows(IllegalArgumentException.class,
                () -> new BlockLevenbergMarquardtMultiDimensionFitter(evaluator, shortMatrix, y, sig, numCommon,
                        sizes, blocks));
    }

    /**
     * Verifies that the convergence parameter can be changed.
     */
    @Test
    void setNdone_whenPositive_updatesValue() {
        final var fitter = new BlockLevenbergMarquardtMultiDimensionFitter();

        fitter.setNdone(OTHER_NDONE);

        assertEquals(OTHER_NDONE, fitter.getNdone());
    }

    /**
     * Verifies that the maximum number of iterations can be changed.
     */
    @Test
    void setItmax_whenPositive_updatesValue() {
        final var fitter = new BlockLevenbergMarquardtMultiDimensionFitter();

        fitter.setItmax(OTHER_ITMAX);

        assertEquals(OTHER_ITMAX, fitter.getItmax());
    }

    /**
     * Verifies that the tolerance can be changed.
     */
    @Test
    void setTol_whenPositive_updatesValue() {
        final var fitter = new BlockLevenbergMarquardtMultiDimensionFitter();

        fitter.setTol(OTHER_TOL);

        assertEquals(OTHER_TOL, fitter.getTol());
    }

    /**
     * Verifies that covariance adjustment can be disabled.
     */
    @Test
    void setCovarianceAdjusted_whenFalse_disablesAdjustment() {
        final var fitter = new BlockLevenbergMarquardtMultiDimensionFitter();

        fitter.setCovarianceAdjusted(false);

        assertFalse(fitter.isCovarianceAdjusted());
    }

    /**
     * Verifies that a convergence parameter that is not positive is rejected.
     */
    @Test
    void setNdone_whenNotPositive_throwsIllegalArgumentException() {
        final var fitter = new BlockLevenbergMarquardtMultiDimensionFitter();

        assertThrows(IllegalArgumentException.class, () -> fitter.setNdone(0));
    }

    /**
     * Verifies that a maximum number of iterations that is not positive is rejected.
     */
    @Test
    void setItmax_whenNotPositive_throwsIllegalArgumentException() {
        final var fitter = new BlockLevenbergMarquardtMultiDimensionFitter();

        assertThrows(IllegalArgumentException.class, () -> fitter.setItmax(0));
    }

    /**
     * Verifies that a tolerance that is not positive is rejected.
     */
    @Test
    void setTol_whenNotPositive_throwsIllegalArgumentException() {
        final var fitter = new BlockLevenbergMarquardtMultiDimensionFitter();

        assertThrows(IllegalArgumentException.class, () -> fitter.setTol(0.0));
    }

    /**
     * Verifies that a null evaluator keeps the instance not ready.
     */
    @Test
    void setFunctionEvaluator_whenNull_isNotReady() {
        final var fitter = new BlockLevenbergMarquardtMultiDimensionFitter();

        fitter.setFunctionEvaluator(null);

        assertNull(fitter.getFunctionEvaluator());
        assertNull(fitter.getA());
        assertFalse(fitter.isReady());
    }

    /**
     * Verifies that setting the evaluator after a fit discards the result.
     *
     * @throws WrongSizeException if matrices cannot be created.
     * @throws FittingException   if fitting fails.
     * @throws NotReadyException  never.
     */
    @Test
    void setFunctionEvaluator_whenResultIsAvailable_discardsResult()
            throws WrongSizeException, FittingException, NotReadyException {
        final var problem = createProblem(SEED);
        final var fitter = createFitter(problem);
        fitter.fit();
        assertTrue(fitter.isResultAvailable());

        fitter.setFunctionEvaluator(problem.multiBlockEvaluator());

        assertFalse(fitter.isResultAvailable());
        assertNull(fitter.getCommonCovar());
    }

    /**
     * Verifies that setting input data after a fit discards the result and its covariance blocks.
     *
     * @throws WrongSizeException if matrices cannot be created.
     * @throws FittingException   if fitting fails.
     * @throws NotReadyException  never.
     */
    @Test
    void setInputData_whenResultIsAvailable_discardsResult()
            throws WrongSizeException, FittingException, NotReadyException {
        final var problem = createProblem(SEED);
        final var fitter = createFitter(problem);
        fitter.fit();
        assertNotNull(fitter.getCommonCovar());

        fitter.setInputData(problem.pointMatrix(), problem.y(), problem.sig());

        assertFalse(fitter.isResultAvailable());
        assertNull(fitter.getCommonCovar());
        assertNull(fitter.getBlockCovar(0));
        assertNull(fitter.getBlockCommonCovar(0));
    }

    /**
     * AC5: invalid block structures, including sample blocks out of range, are rejected.
     */
    @Test
    void setBlocks_whenStructureIsInvalid_throwsIllegalArgumentException() {
        final var fitter = new BlockLevenbergMarquardtMultiDimensionFitter();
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
     * Verifies that the array of block sizes is copied.
     */
    @Test
    void setBlocks_whenBlockSizesAreModifiedAfterwards_keepsOriginalValues() {
        final var fitter = new BlockLevenbergMarquardtMultiDimensionFitter();
        final var sizes = new int[]{1, 2};
        final var blocks = new int[]{0, 1};
        fitter.setBlocks(1, sizes, blocks);

        sizes[0] = LARGE_BLOCK_SIZE;

        assertEquals(1, fitter.getBlockSize(0));
        assertEquals(2, fitter.getBlockOffset(1));
    }

    /**
     * Verifies that the array of sample blocks is copied, so that modifying it does not change the fit.
     *
     * @throws WrongSizeException if matrices cannot be created.
     * @throws FittingException   if fitting fails.
     * @throws NotReadyException  never.
     */
    @Test
    void setBlocks_whenSampleBlocksAreModifiedAfterwards_fitsWithOriginalValues()
            throws WrongSizeException, FittingException, NotReadyException {
        final var problem = createProblem(SEED);
        final var expected = createFitter(problem);
        expected.fit();
        final var fitter = createFitter(problem);
        final var blocks = problem.sampleBlocks().clone();
        fitter.setBlocks(problem.numCommon(), problem.blockSizes(), blocks);

        Arrays.fill(blocks, 0);
        fitter.fit();

        assertArrayEquals(expected.getA(), fitter.getA());
        assertEquals(expected.getChisq(), fitter.getChisq());
    }

    /**
     * Verifies that setting the block structure after a fit discards the result.
     *
     * @throws WrongSizeException if matrices cannot be created.
     * @throws FittingException   if fitting fails.
     * @throws NotReadyException  never.
     */
    @Test
    void setBlocks_whenResultIsAvailable_discardsResult()
            throws WrongSizeException, FittingException, NotReadyException {
        final var problem = createProblem(SEED);
        final var fitter = createFitter(problem);
        fitter.fit();
        assertTrue(fitter.isResultAvailable());

        fitter.setBlocks(problem.numCommon(), problem.blockSizes(), problem.sampleBlocks());

        assertFalse(fitter.isResultAvailable());
        assertNull(fitter.getCommonCovar());
    }

    /**
     * AC5: block getters reject blocks out of range.
     *
     * @param block block out of range.
     * @throws WrongSizeException if matrices cannot be created.
     * @throws FittingException   if fitting fails.
     * @throws NotReadyException  never.
     */
    @ParameterizedTest
    @ValueSource(ints = {-1, NUM_BLOCKS})
    void getBlockCovar_whenBlockIsOutOfRange_throwsIllegalArgumentException(final int block)
            throws WrongSizeException, FittingException, NotReadyException {
        final var fitter = createFitter(createProblem(SEED));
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
        final var fitter = new BlockLevenbergMarquardtMultiDimensionFitter();

        assertThrows(IllegalArgumentException.class, () -> fitter.getBlockSize(0));
        assertThrows(IllegalArgumentException.class, () -> fitter.getBlockCovar(0));
    }

    /**
     * AC1: parameters and statistics match those of the dense fitter.
     *
     * @param seed seed of the problem.
     * @throws WrongSizeException             if matrices cannot be created.
     * @throws FittingException               if fitting fails.
     * @throws NotReadyException              never.
     * @throws MaxIterationsExceededException if the probability cannot be computed.
     */
    @ParameterizedTest
    @ValueSource(longs = {SEED, SEED + 10, SEED + 20, SEED + 30})
    void fit_whenNoParameterIsHeld_matchesDenseFitter(final long seed) throws WrongSizeException,
            FittingException, NotReadyException, MaxIterationsExceededException {
        final var problem = createProblem(seed);
        final var fitter = createFitter(problem);
        final var dense = createDenseFitter(problem);

        fitter.fit();
        dense.fit();

        assertTrue(fitter.isResultAvailable());
        assertNull(fitter.getCovar());
        assertMatchesDense(dense, fitter);
        assertArrayEquals(problem.trueParams(), fitter.getA(), SOLUTION_ERROR);
        assertFalse(Arrays.equals(problem.initialParams(), fitter.getA()));
    }

    /**
     * AC2: the comparison holds when parameters are held, and held values do not change.
     *
     * @param adjusted whether covariance is adjusted.
     * @throws WrongSizeException             if matrices cannot be created.
     * @throws FittingException               if fitting fails.
     * @throws NotReadyException              never.
     * @throws MaxIterationsExceededException if the probability cannot be computed.
     */
    @ParameterizedTest
    @ValueSource(booleans = {true, false})
    void fit_whenParametersAreHeld_matchesDenseFitter(final boolean adjusted) throws WrongSizeException,
            FittingException, NotReadyException, MaxIterationsExceededException {
        final var problem = createProblem(SEED);
        final var fitter = createFitter(problem);
        final var dense = createDenseFitter(problem);
        fitter.setCovarianceAdjusted(adjusted);
        dense.setCovarianceAdjusted(adjusted);
        final var heldInBlock = problem.offset(HELD_BLOCK) + HELD_IN_BLOCK;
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
    }

    /**
     * AC2: released parameters are estimated again.
     *
     * @throws WrongSizeException             if matrices cannot be created.
     * @throws FittingException               if fitting fails.
     * @throws NotReadyException              never.
     * @throws MaxIterationsExceededException if the probability cannot be computed.
     */
    @Test
    void free_whenParameterWasHeld_estimatesItAgain() throws WrongSizeException, FittingException,
            NotReadyException, MaxIterationsExceededException {
        final var problem = createProblem(SEED);
        final var fitter = createFitter(problem);
        final var dense = createDenseFitter(problem);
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
     * AC3: covariance blocks match the regions of the dense covariance.
     *
     * @param adjusted whether covariance is adjusted.
     * @throws WrongSizeException if matrices cannot be created.
     * @throws FittingException   if fitting fails.
     * @throws NotReadyException  never.
     */
    @ParameterizedTest
    @ValueSource(booleans = {true, false})
    void fit_whenCovarianceAdjustmentIsSet_matchesDenseCovariance(final boolean adjusted)
            throws WrongSizeException, FittingException, NotReadyException {
        final var problem = createProblem(SEED);
        final var fitter = createFitter(problem);
        final var dense = createDenseFitter(problem);
        fitter.setCovarianceAdjusted(adjusted);
        dense.setCovarianceAdjusted(adjusted);

        fitter.fit();
        dense.fit();

        assertCovarianceMatchesDense(dense.getCovar(), fitter);
    }

    /**
     * AC4: with held parameters, unadjusted covariance blocks match the dense ones, and held parameters have zero
     * covariance.
     *
     * @throws WrongSizeException if matrices cannot be created.
     * @throws FittingException   if fitting fails.
     * @throws NotReadyException  never.
     */
    @Test
    void fit_whenParametersAreHeldWithoutAdjustment_matchesDenseCovariance()
            throws WrongSizeException, FittingException, NotReadyException {
        final var problem = createProblem(SEED);
        final var fitter = createFitter(problem);
        final var dense = createDenseFitter(problem);
        fitter.setCovarianceAdjusted(false);
        dense.setCovarianceAdjusted(false);
        final var heldInBlock = problem.offset(HELD_BLOCK) + HELD_IN_BLOCK;
        fitter.hold(HELD_COMMON, problem.trueParams()[HELD_COMMON] + HELD_ERROR);
        fitter.hold(heldInBlock, problem.trueParams()[heldInBlock] + HELD_ERROR);
        dense.hold(HELD_COMMON, problem.trueParams()[HELD_COMMON] + HELD_ERROR);
        dense.hold(heldInBlock, problem.trueParams()[heldInBlock] + HELD_ERROR);

        fitter.fit();
        dense.fit();

        assertCovarianceMatchesDense(dense.getCovar(), fitter);
        assertHeldCovarianceIsZero(fitter);
    }

    /**
     * AC4: with held parameters, adjusted covariance blocks are the unadjusted ones multiplied by the degrees of
     * freedom plus one, and held parameters have zero covariance.
     *
     * @throws WrongSizeException if matrices cannot be created.
     * @throws FittingException   if fitting fails.
     * @throws NotReadyException  never.
     */
    @Test
    void fit_whenParametersAreHeldWithAdjustment_scalesUnadjustedCovariance()
            throws WrongSizeException, FittingException, NotReadyException {
        final var problem = createProblem(SEED);
        final var fitter = createFitter(problem);
        final var unadjusted = createFitter(problem);
        unadjusted.setCovarianceAdjusted(false);
        final var heldInBlock = problem.offset(HELD_BLOCK) + HELD_IN_BLOCK;
        for (final var current : Arrays.asList(fitter, unadjusted)) {
            current.hold(HELD_COMMON, problem.trueParams()[HELD_COMMON] + HELD_ERROR);
            current.hold(heldInBlock, problem.trueParams()[heldInBlock] + HELD_ERROR);
        }

        fitter.fit();
        unadjusted.fit();

        final var factor = problem.y().length - fitter.getA().length + 1.0;
        assertScaled(unadjusted.getCommonCovar(), factor, fitter.getCommonCovar());
        for (var b = 0; b < NUM_BLOCKS; b++) {
            assertScaled(unadjusted.getBlockCovar(b), factor, fitter.getBlockCovar(b));
            assertScaled(unadjusted.getBlockCommonCovar(b), factor, fitter.getBlockCommonCovar(b));
        }
        assertHeldCovarianceIsZero(fitter);
    }

    /**
     * AC5: a block without samples is reported.
     *
     * @throws WrongSizeException if matrices cannot be created.
     */
    @Test
    void fit_whenBlockHasNoSamples_throwsFittingException() throws WrongSizeException {
        final var problem = createProblem(SEED);
        final var fitter = createFitter(problem);
        final var sampleBlocks = problem.sampleBlocks();
        for (var i = 0; i < sampleBlocks.length; i++) {
            if (sampleBlocks[i] == HELD_BLOCK) {
                sampleBlocks[i] = 0;
            }
        }
        fitter.setBlocks(problem.numCommon(), problem.blockSizes(), sampleBlocks);

        final var exception = assertThrows(FittingException.class, fitter::fit);

        assertEquals("singular system for block " + HELD_BLOCK, exception.getMessage());
    }

    /**
     * AC5: two dependent common parameters make the reduced system singular.
     *
     * @throws WrongSizeException if matrices cannot be created.
     */
    @Test
    void fit_whenCommonParametersAreDependent_throwsFittingException() throws WrongSizeException {
        final var numSamples = SINGULAR_BLOCKS * SINGULAR_SAMPLES;
        final var uniform = new UniformRandomizer(new Random(SEED));
        final var points = new double[numSamples];
        final var y = new double[numSamples];
        final var sampleBlocks = new int[numSamples];
        for (var i = 0; i < numSamples; i++) {
            sampleBlocks[i] = i % SINGULAR_BLOCKS;
            points[i] = uniform.nextDouble(-1.0, 1.0);
            y[i] = uniform.nextDouble(-1.0, 1.0);
        }
        final var sizes = new int[SINGULAR_BLOCKS];
        Arrays.fill(sizes, LARGE_BLOCK_SIZE);
        final var evaluator = new LinearEvaluator(LARGE_COMMON + SINGULAR_BLOCKS * LARGE_BLOCK_SIZE, true);
        final var fitter = new BlockLevenbergMarquardtMultiDimensionFitter(evaluator,
                Matrix.newFromArray(points, true), y, 1.0, LARGE_COMMON, sizes, sampleBlocks);

        final var exception = assertThrows(FittingException.class, fitter::fit);

        assertEquals("singular reduced system of common parameters", exception.getMessage());
    }

    /**
     * AC5: the maximum number of iterations is reported, and previous covariances are discarded.
     *
     * @throws WrongSizeException if matrices cannot be created.
     * @throws FittingException   if the first fit fails.
     * @throws NotReadyException  never.
     */
    @Test
    void fit_whenMaximumIterationsAreReached_throwsFittingExceptionAndDiscardsCovariances()
            throws WrongSizeException, FittingException, NotReadyException {
        final var fitter = createFitter(createProblem(SEED));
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
     * AC5: not more samples than parameters leave no degrees of freedom.
     *
     * @param numSamples number of samples, giving zero or negative degrees of freedom.
     * @throws WrongSizeException if matrices cannot be created.
     */
    @ParameterizedTest
    @ValueSource(ints = {ZERO_FREEDOM_SAMPLES - 1, ZERO_FREEDOM_SAMPLES})
    void fit_whenDegreesOfFreedomAreNotPositive_throwsFittingException(final int numSamples)
            throws WrongSizeException {
        final var problem = new BlockScalarFittingProblem(SEED, DIMENSIONS, new int[]{2, 3});
        final var fitter = createFitter(problem);
        final var sampleBlocks = new int[numSamples];
        for (var i = 0; i < numSamples; i++) {
            sampleBlocks[i] = i % 2;
        }
        fitter.setInputData(problem.pointMatrix().getSubmatrix(0, 0, numSamples - 1, DIMENSIONS - 1),
                Arrays.copyOf(problem.y(), numSamples), 1.0);
        fitter.setBlocks(problem.numCommon(), problem.blockSizes(), sampleBlocks);

        final var exception = assertThrows(FittingException.class, fitter::fit);

        assertTrue(exception.getMessage().startsWith("too few samples"));
        assertFalse(fitter.isResultAvailable());
    }

    /**
     * AC5: an evaluator failure is wrapped.
     *
     * @throws WrongSizeException  if matrices cannot be created.
     * @throws EvaluationException if the mock cannot be configured.
     */
    @Test
    void fit_whenEvaluatorFails_throwsFittingException() throws WrongSizeException, EvaluationException {
        final var problem = createProblem(SEED);
        final var evaluator = mock(BlockLevenbergMarquardtMultiDimensionFunctionEvaluator.class);
        when(evaluator.getNumberOfDimensions()).thenReturn(DIMENSIONS);
        when(evaluator.createInitialParametersArray()).thenReturn(problem.initialParams());
        doThrow(EvaluationException.class).when(evaluator).evaluate(anyInt(), anyInt(), any(), any(), any(),
                any(), any());
        final var fitter = createFitter(problem);
        fitter.setFunctionEvaluator(evaluator);

        final var exception = assertThrows(FittingException.class, fitter::fit);

        assertInstanceOf(EvaluationException.class, exception.getCause());
    }

    /**
     * AC5: the number of sample blocks must match the number of samples.
     *
     * @throws WrongSizeException if matrices cannot be created.
     */
    @Test
    void fit_whenSampleBlocksHaveWrongLength_throwsIllegalArgumentException() throws WrongSizeException {
        final var problem = createProblem(SEED);
        final var fitter = createFitter(problem);
        fitter.setBlocks(problem.numCommon(), problem.blockSizes(), new int[1]);

        assertThrows(IllegalArgumentException.class, fitter::fit);
    }

    /**
     * AC5: the number of initial parameters must match the block structure.
     *
     * @throws WrongSizeException if matrices cannot be created.
     */
    @Test
    void fit_whenParametersDoNotMatchBlocks_throwsIllegalArgumentException() throws WrongSizeException {
        final var problem = createProblem(SEED);
        final var fitter = createFitter(problem);
        fitter.setBlocks(problem.numCommon() + 1, problem.blockSizes(), problem.sampleBlocks());

        assertThrows(IllegalArgumentException.class, fitter::fit);
    }

    /**
     * AC5: missing evaluator, data or block structure are reported.
     *
     * @throws WrongSizeException if matrices cannot be created.
     */
    @Test
    void fit_whenDataIsMissing_throwsNotReadyException() throws WrongSizeException {
        final var problem = createProblem(SEED);

        final var withoutEvaluator = new BlockLevenbergMarquardtMultiDimensionFitter();
        withoutEvaluator.setInputData(problem.pointMatrix(), problem.y(), problem.sig());
        withoutEvaluator.setBlocks(problem.numCommon(), problem.blockSizes(), problem.sampleBlocks());
        assertFalse(withoutEvaluator.isReady());
        assertThrows(NotReadyException.class, withoutEvaluator::fit);

        final var withoutData = new BlockLevenbergMarquardtMultiDimensionFitter();
        withoutData.setFunctionEvaluator(problem.multiBlockEvaluator());
        withoutData.setBlocks(problem.numCommon(), problem.blockSizes(), problem.sampleBlocks());
        assertFalse(withoutData.isReady());
        assertThrows(NotReadyException.class, withoutData::fit);

        final var withoutBlocks = new BlockLevenbergMarquardtMultiDimensionFitter();
        withoutBlocks.setFunctionEvaluator(problem.multiBlockEvaluator());
        withoutBlocks.setInputData(problem.pointMatrix(), problem.y(), problem.sig());
        assertFalse(withoutBlocks.isReady());
        assertThrows(NotReadyException.class, withoutBlocks::fit);
    }

    /**
     * AC5: points whose dimensions do not match the evaluator are reported.
     *
     * @throws WrongSizeException if matrices cannot be created.
     */
    @Test
    void fit_whenDimensionsDoNotMatchEvaluator_throwsNotReadyException() throws WrongSizeException {
        final var problem = createProblem(SEED);
        final var fitter = createFitter(problem);

        fitter.setInputData(new Matrix(problem.y().length, 1), problem.y(), problem.sig());

        assertFalse(fitter.isReady());
        assertThrows(NotReadyException.class, fitter::fit);
    }

    /**
     * AC6: a problem with a large number of blocks is fitted with the default heap.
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
        final var points = new double[numSamples];
        final var y = new double[numSamples];
        final var sampleBlocks = new int[numSamples];
        for (var i = 0; i < numSamples; i++) {
            final var block = i / LARGE_SAMPLES_PER_BLOCK;
            sampleBlocks[i] = block;
            final var t = LARGE_POINTS[i % LARGE_SAMPLES_PER_BLOCK] + uniform.nextDouble(-JITTER, JITTER);
            points[i] = t;
            final var offset = LARGE_COMMON + block * LARGE_BLOCK_SIZE;
            y[i] = trueParams[0] * Math.sin(FREQUENCY * t) + trueParams[1] * Math.cos(FREQUENCY * t)
                    + trueParams[offset] + trueParams[offset + 1] * t + trueParams[offset + 2] * t * t;
        }
        final var sizes = new int[LARGE_BLOCKS];
        Arrays.fill(sizes, LARGE_BLOCK_SIZE);
        final var evaluator = new LinearEvaluator(trueParams.length, false);
        final var fitter = new BlockLevenbergMarquardtMultiDimensionFitter(evaluator,
                Matrix.newFromArray(points, true), y, 1.0, LARGE_COMMON, sizes, sampleBlocks);

        fitter.fit();

        assertArrayEquals(trueParams, fitter.getA(), EXACT_ERROR);
        assertEquals(LARGE_COMMON, fitter.getCommonCovar().getRows());
        assertEquals(LARGE_BLOCK_SIZE, fitter.getBlockCovar(LARGE_BLOCKS - 1).getRows());
    }

    /**
     * Verifies that the evaluator receives each sample with its point and block, and arrays of the proper sizes.
     *
     * @throws WrongSizeException  if matrices cannot be created.
     * @throws EvaluationException if the mock cannot be configured.
     * @throws FittingException    if fitting fails.
     * @throws NotReadyException   never.
     */
    @Test
    void fit_whenEvaluating_providesPointAndBlockOfEachSample()
            throws WrongSizeException, EvaluationException, FittingException, NotReadyException {
        final var problem = createProblem(SEED);
        final var real = problem.multiBlockEvaluator();
        final var x = problem.pointMatrix();
        final var sampleBlocks = problem.sampleBlocks();
        final var sizes = problem.blockSizes();
        final var evaluator = mock(BlockLevenbergMarquardtMultiDimensionFunctionEvaluator.class);
        when(evaluator.getNumberOfDimensions()).thenReturn(DIMENSIONS);
        when(evaluator.createInitialParametersArray()).thenReturn(problem.initialParams());
        doAnswer(invocation -> {
            final int i = invocation.getArgument(0);
            final int block = invocation.getArgument(1);
            final double[] point = invocation.getArgument(2);
            final double[] commonParams = invocation.getArgument(3);
            final double[] blockParams = invocation.getArgument(4);
            final double[] commonDerivatives = invocation.getArgument(5);
            final double[] blockDerivatives = invocation.getArgument(6);
            assertEquals(sampleBlocks[i], block);
            assertArrayEquals(x.getSubmatrix(i, 0, i, DIMENSIONS - 1).getBuffer(), point);
            assertEquals(problem.numCommon(), commonParams.length);
            assertEquals(problem.numCommon(), commonDerivatives.length);
            assertEquals(sizes[block], blockParams.length);
            assertEquals(sizes[block], blockDerivatives.length);
            return real.evaluate(i, block, point, commonParams, blockParams, commonDerivatives, blockDerivatives);
        }).when(evaluator).evaluate(anyInt(), anyInt(), any(), any(), any(), any(), any());
        final var fitter = createFitter(problem);
        fitter.setFunctionEvaluator(evaluator);

        fitter.fit();

        assertTrue(fitter.isResultAvailable());
        assertSame(evaluator, fitter.getFunctionEvaluator());
    }

    /**
     * Verifies a second fit on the same instance with different data.
     *
     * @throws WrongSizeException if matrices cannot be created.
     * @throws FittingException   if fitting fails.
     * @throws NotReadyException  never.
     */
    @Test
    void fit_whenCalledAgainWithOtherData_matchesNewInstance()
            throws WrongSizeException, FittingException, NotReadyException {
        final var fitter = createFitter(createProblem(SEED));
        fitter.fit();
        final var other = new BlockScalarFittingProblem(SEED + 2, OTHER_DIMENSIONS, new int[]{2, 3, 1});
        final var expected = createFitter(other);
        expected.fit();

        fitter.setFunctionEvaluator(other.multiBlockEvaluator());
        assertNull(fitter.getCommonCovar());
        fitter.setInputData(other.pointMatrix(), other.y(), other.sig());
        fitter.setBlocks(other.numCommon(), other.blockSizes(), other.sampleBlocks());
        fitter.fit();

        assertArrayEquals(expected.getA(), fitter.getA());
        assertEquals(expected.getChisq(), fitter.getChisq());
        assertTrue(expected.getCommonCovar().equals(fitter.getCommonCovar()));
        assertTrue(expected.getBlockCovar(1).equals(fitter.getBlockCovar(1)));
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
            final var problem = new BlockScalarFittingProblem(SEED + 2L * t, STATISTICS_DIMENSIONS,
                    STATISTICS_BLOCK_SIZES);
            final var fitter = problem.multiBlockFitter();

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
            final var problem = new BlockScalarFittingProblem(SEED + 2L * t, STATISTICS_DIMENSIONS,
                    STATISTICS_BLOCK_SIZES);
            final var fitter = problem.multiBlockFitter();
            final var trueParams = problem.trueParams();
            for (var j = problem.offset(0); j < trueParams.length; j++) {
                fitter.hold(j, trueParams[j]);
            }

            fitter.fit();

            assertEquals(problem.y().length - problem.offset(0), fitter.getChisqDegreesOfFreedom());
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
        final var problem = new BlockScalarFittingProblem(SEED, STATISTICS_DIMENSIONS, STATISTICS_BLOCK_SIZES);
        final var x = problem.pointMatrix();
        final var y = problem.y();
        final var sig = problem.sig();
        for (var i = 0; i < y.length; i++) {
            y[i] += ChisqStatistics.WRONG_TERM_RATIO * sig[i]
                    * Math.sin(ChisqStatistics.WRONG_TERM_FREQUENCY * x.getElementAt(i, 0));
        }
        final var fitter = problem.multiBlockFitter();
        fitter.setInputData(x, y, sig);

        fitter.fit();

        ChisqStatistics.assertWrongModel(fitter.getChisq(), fitter.getChisqDegreesOfFreedom(), fitter.getQ());
    }

    /**
     * Creates the problem used to compare with the dense fitter: 20 blocks of 1 to 3 parameters.
     *
     * @param seed seed of the problem.
     * @return problem.
     */
    private static BlockScalarFittingProblem createProblem(final long seed) {
        final var sizes = new int[NUM_BLOCKS];
        for (var b = 0; b < NUM_BLOCKS; b++) {
            // the block having a held parameter has 3 parameters
            sizes[b] = 1 + b % BLOCK_SIZE_RANGE;
        }
        return new BlockScalarFittingProblem(seed, DIMENSIONS, sizes);
    }

    /**
     * Creates the block fitter of a problem.
     *
     * @param problem problem.
     * @return block fitter.
     * @throws WrongSizeException if matrices cannot be created.
     */
    private static BlockLevenbergMarquardtMultiDimensionFitter createFitter(final BlockScalarFittingProblem problem)
            throws WrongSizeException {
        return problem.multiBlockFitter();
    }

    /**
     * Creates the dense fitter of a problem.
     *
     * @param problem problem.
     * @return dense fitter.
     * @throws FittingException   if the evaluator cannot be set.
     * @throws WrongSizeException if matrices cannot be created.
     */
    private static LevenbergMarquardtMultiDimensionFitter createDenseFitter(final BlockScalarFittingProblem problem)
            throws FittingException, WrongSizeException {
        return problem.multiDenseFitter();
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
    private static void assertMatchesDense(final LevenbergMarquardtMultiDimensionFitter dense,
                                           final BlockLevenbergMarquardtMultiDimensionFitter fitter)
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
                                                     final BlockLevenbergMarquardtMultiDimensionFitter fitter) {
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
     * Asserts that a matrix is another one multiplied by a factor.
     *
     * @param matrix matrix before scaling.
     * @param factor scale factor.
     * @param actual matrix being compared.
     */
    private static void assertScaled(final Matrix matrix, final double factor, final Matrix actual) {
        assertEquals(matrix.getRows(), actual.getRows());
        assertEquals(matrix.getColumns(), actual.getColumns());
        for (var j = 0; j < actual.getRows(); j++) {
            for (var k = 0; k < actual.getColumns(); k++) {
                assertRelative(factor * matrix.getElementAt(j, k), actual.getElementAt(j, k));
            }
        }
    }

    /**
     * Asserts that the rows and columns of the held parameters are exactly zero.
     *
     * @param fitter block fitter.
     */
    private static void assertHeldCovarianceIsZero(final BlockLevenbergMarquardtMultiDimensionFitter fitter) {
        final var common = fitter.getCommonCovar();
        for (var k = 0; k < common.getRows(); k++) {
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
            assertEquals(0.0, block.getElementAt(HELD_IN_BLOCK, k));
            assertEquals(0.0, block.getElementAt(k, HELD_IN_BLOCK));
        }
        final var blockCommon = fitter.getBlockCommonCovar(HELD_BLOCK);
        for (var k = 0; k < blockCommon.getColumns(); k++) {
            assertEquals(0.0, blockCommon.getElementAt(HELD_IN_BLOCK, k));
        }
    }

    /**
     * Linear model starting at zero, with common basis sin(3t) and cos(3t), and block basis 1, t and t^2, where t is
     * the first coordinate of the point.
     */
    private static final class LinearEvaluator implements BlockLevenbergMarquardtMultiDimensionFunctionEvaluator {

        /**
         * Total number of parameters.
         */
        private final int numParams;

        /**
         * Whether both common parameters have the same basis, which makes them dependent.
         */
        private final boolean dependent;

        /**
         * Constructor.
         *
         * @param numParams total number of parameters.
         * @param dependent whether both common parameters have the same basis.
         */
        private LinearEvaluator(final int numParams, final boolean dependent) {
            this.numParams = numParams;
            this.dependent = dependent;
        }

        /**
         * Gets number of dimensions.
         *
         * @return number of dimensions.
         */
        @Override
        public int getNumberOfDimensions() {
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
            final var t = point[0];
            commonDerivatives[0] = Math.sin(FREQUENCY * t);
            commonDerivatives[1] = dependent ? commonDerivatives[0] : Math.cos(FREQUENCY * t);
            var value = 0.0;
            for (var j = 0; j < commonParams.length; j++) {
                value += commonDerivatives[j] * commonParams[j];
            }
            var power = 1.0;
            for (var j = 0; j < blockParams.length; j++) {
                blockDerivatives[j] = power;
                value += power * blockParams[j];
                power *= t;
            }
            return value;
        }
    }
}
