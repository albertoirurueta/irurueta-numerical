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
import com.irurueta.algebra.CholeskyDecomposer;
import com.irurueta.algebra.Matrix;
import com.irurueta.numerical.EvaluationException;
import java.util.Arrays;
import java.util.HashMap;
import java.util.Map;

/**
 * Block-sparse Levenberg-Marquardt solver that reads the samples by groups of blocks, and where each sample uses some of
 * the common parameters. It solves the same equations as {@link BlockLevenbergMarquardtSolver}, but only the equations
 * of the blocks of one group at a time are kept in memory.
 * <p>
 * A reduced system {@code S = U - sum(W[b] V[b]^-1 W[b]')} is built eliminating the blocks group by group. The
 * increments of the blocks are obtained by back substitution when the trial parameters are evaluated, while each group
 * is loaded: the equations of the group at the current parameters give the trial parameters of its blocks, the group is
 * then evaluated at them, and its blocks are eliminated with the damping that will be used if the trial is accepted.
 * <p>
 * Two sets of equations of one group are kept, each with the group and the parameters it belongs to, so that equations
 * that are still in memory are not computed again. With a single group, it is read once and evaluated once per pass.
 */
final class BlockLevenbergMarquardtGroupSolver extends BaseLevenbergMarquardtSolver {

    /**
     * Number of bits used by each of the two values of the key of a block system.
     */
    private static final int KEY_SHIFT = 32;

    /**
     * Evaluator of the function being fitted.
     */
    private BlockLevenbergMarquardtGroupFunctionEvaluator evaluator;

    /**
     * Reader of the samples.
     */
    private BlockLevenbergMarquardtGroupReader reader;

    /**
     * Block structure of the parameters.
     */
    private BlockLevenbergMarquardtSolver.BlockStructure structure;

    /**
     * First block of each group, followed by the total number of blocks.
     */
    private int[] firstBlocks;

    /**
     * Total number of samples.
     */
    private int numSamples;

    /**
     * Group whose samples are loaded.
     */
    private LoadedGroup loaded;

    /**
     * Equations of one group at the current parameters.
     */
    private Equations current;

    /**
     * Equations of one group at the last evaluated parameters.
     */
    private Equations trial;

    /**
     * Current parameters, the best ones found so far.
     */
    private double[] currentParams;

    /**
     * Last evaluated parameters.
     */
    private double[] trialParams;

    /**
     * Identifier of the current parameters.
     */
    private long currentPass;

    /**
     * Identifier of the last evaluated parameters.
     */
    private long trialPass;

    /**
     * Lower triangle of the reduced system of the common parameters, stored row by row. Until it is finished, its
     * diagonal only has the terms subtracted by the eliminated blocks.
     */
    private double[] reducedValues;

    /**
     * Right-hand side of the reduced system.
     */
    private double[] reducedRhsValues;

    /**
     * Diagonal of the common equations, without damping.
     */
    private double[] commonDiagonal;

    /**
     * Indicates whether the reduced system has been completely built.
     */
    private boolean reducedAvailable;

    /**
     * Identifier of the parameters the reduced system belongs to.
     */
    private long reducedPass;

    /**
     * Damping factor of the reduced system.
     */
    private double reducedLamda;

    /**
     * Matrix of the reduced system.
     */
    private Matrix reduced;

    /**
     * Factorisation of the reduced system.
     */
    private CholeskyDecomposer reducedDecomposer;

    /**
     * Matrix of the right-hand side of the reduced system.
     */
    private Matrix reducedRhs;

    /**
     * Solution of the reduced system.
     */
    private Matrix reducedSolution;

    /**
     * Damped diagonal of the common equations, which the pivots of the reduced system are compared to.
     */
    private double[] reducedReference;

    /**
     * Increments of the common parameters of the last solve.
     */
    private double[] commonStep;

    /**
     * Damping factor of the last solve.
     */
    private double solveLamda;

    /**
     * Indicates whether the last solve has not yet been applied to the parameters of the blocks.
     */
    private boolean solvePending;

    /**
     * Systems of a block, one for each size of block and number of columns.
     */
    private Map<Long, BlockSystem> blockSystems;

    /**
     * Input point of the sample being evaluated.
     */
    private double[] point;

    /**
     * Arrays of common parameters given to the evaluator, one for each length.
     */
    private double[][] commonParamBuffers;

    /**
     * Arrays of derivatives respect to the common parameters, one for each length.
     */
    private double[][] commonDerivativeBuffers;

    /**
     * Arrays of block parameters given to the evaluator, one for each size.
     */
    private Map<Integer, double[]> blockParamBuffers;

    /**
     * Arrays of derivatives respect to the block parameters, one for each size.
     */
    private Map<Integer, double[]> blockDerivativeBuffers;

    /**
     * Fits the function to the data.
     *
     * @param newEvaluator   evaluator of the function being fitted.
     * @param newReader      reader of the samples.
     * @param newStructure   block structure, matching the number of parameters.
     * @param newFirstBlocks first block of each group, followed by the total number of blocks.
     * @param newNumSamples  total number of samples.
     * @param a              initial parameters. On success they contain the estimated parameters.
     * @param listener       listener of the covariances of the blocks, or null if they are not needed.
     * @return covariance of the common parameters, or null if covariances are disabled.
     * @throws FittingException if fitting fails, a group is not valid, or reading, evaluating or notifying fails.
     */
    Matrix fit(final BlockLevenbergMarquardtGroupFunctionEvaluator newEvaluator,
               final BlockLevenbergMarquardtGroupReader newReader,
               final BlockLevenbergMarquardtSolver.BlockStructure newStructure, final int[] newFirstBlocks,
               final int newNumSamples, final double[] a,
               final BlockLevenbergMarquardtBlockCovarianceListener listener) throws FittingException {
        try {
            evaluator = newEvaluator;
            reader = newReader;
            structure = newStructure;
            firstBlocks = newFirstBlocks;
            numSamples = newNumSamples;
            prepare();
            iterate(a);
            if (!isCovarianceEnabled()) {
                return null;
            }

            // the last solve used lamda = 0, so its factorisation is the one of the current equations
            return covariance(listener);
        } catch (final AlgebraException | EvaluationException e) {
            throw new FittingException(e);
        } finally {
            release();
        }
    }

    /**
     * Accumulates chi square and the reduced system at provided parameters. If the last solve is pending, the
     * parameters of the blocks are first completed with their increments.
     *
     * @param params parameters of the model function.
     * @throws AlgebraException    if there are numerical instabilities.
     * @throws EvaluationException if reading a group or evaluating the function fails.
     * @throws FittingException    if a group is not valid.
     */
    @Override
    void accumulate(final double[] params) throws AlgebraException, EvaluationException, FittingException {
        final var lamda = solvePending
                ? solveLamda * FittingConstants.LAMDA_DECREASE_FACTOR : FittingConstants.INITIAL_LAMDA;
        trialPass++;
        resetStatistics();
        startReducedSystem();

        var eliminated = true;
        for (var group = 0; group < firstBlocks.length - 1; group++) {
            loadGroup(group);
            if (solvePending) {
                ensureCurrentEquations();
                backSubstitute(params);
            }
            buildEquations(trial, params, true);
            trial.pass = trialPass;
            eliminated = eliminated && eliminateGroup(trial, lamda) < 0;
        }
        if (eliminated) {
            finishReducedSystem(trialPass, lamda);
        }

        solvePending = false;
        System.arraycopy(params, 0, trialParams, 0, params.length);
    }

    /**
     * Makes the trial normal equations the current ones.
     */
    @Override
    void accept() {
        final var previous = current;
        current = trial;
        trial = previous;
        currentPass = trialPass;
        System.arraycopy(trialParams, 0, currentParams, 0, currentParams.length);
    }

    /**
     * Solves the reduced system of the current equations. It is only built again, reading all groups, if the one in
     * memory belongs to other parameters or to another damping factor. The increments of the parameters of the blocks
     * are left at zero, and they are applied by the next call to {@link #accumulate(double[])}.
     *
     * @param lamda damping factor.
     * @param step  array where the increments of parameters are stored.
     * @throws AlgebraException if there are numerical instabilities.
     * @throws FittingException if a block or the reduced system is singular, or a group cannot be read or evaluated.
     */
    @Override
    void solve(final double lamda, final double[] step) throws AlgebraException, FittingException {
        if (!reducedAvailable || reducedPass != currentPass || Double.compare(reducedLamda, lamda) != 0) {
            rebuildReducedSystem(lamda);
        }

        BlockCholeskyHelper.mirrorLowerTriangle(reduced);
        if (BlockCholeskyHelper.isSingular(reducedDecomposer, reducedReference)) {
            throw new FittingException("singular reduced system of common parameters");
        }
        reducedDecomposer.solve(reducedRhs, reducedSolution);

        Arrays.fill(step, 0.0);
        for (var j = 0; j < commonStep.length; j++) {
            commonStep[j] = reducedSolution.getElementAt(j, 0);
            step[j] = commonStep[j];
        }
        solveLamda = lamda;
        solvePending = true;
    }

    /**
     * Allocates the buffers that do not depend on the groups.
     *
     * @throws AlgebraException if matrices cannot be created.
     */
    private void prepare() throws AlgebraException {
        final var numCommon = structure.getNumberOfCommonParameters();

        loaded = new LoadedGroup(numCommon);
        current = new Equations(numCommon);
        trial = new Equations(numCommon);
        currentParams = new double[getMa()];
        trialParams = new double[getMa()];
        currentPass = 0;
        trialPass = 0;
        solvePending = false;
        reducedAvailable = false;

        reducedValues = new double[numCommon * numCommon];
        reducedRhsValues = new double[numCommon];
        commonDiagonal = new double[numCommon];
        reduced = new Matrix(numCommon, numCommon);
        reducedDecomposer = new CholeskyDecomposer(reduced);
        reducedRhs = new Matrix(numCommon, 1);
        reducedSolution = new Matrix(numCommon, 1);
        reducedReference = new double[numCommon];
        commonStep = new double[numCommon];

        blockSystems = new HashMap<>();
        point = new double[evaluator.getNumberOfDimensions()];
        commonParamBuffers = new double[numCommon + 1][];
        commonDerivativeBuffers = new double[numCommon + 1][];
        blockParamBuffers = new HashMap<>();
        blockDerivativeBuffers = new HashMap<>();
    }

    /**
     * Releases the data and buffers of the last fit.
     */
    private void release() {
        evaluator = null;
        reader = null;
        structure = null;
        firstBlocks = null;
        loaded = null;
        current = null;
        trial = null;
        currentParams = null;
        trialParams = null;
        reducedValues = null;
        reducedRhsValues = null;
        commonDiagonal = null;
        reduced = null;
        reducedDecomposer = null;
        reducedRhs = null;
        reducedSolution = null;
        reducedReference = null;
        commonStep = null;
        blockSystems = null;
        point = null;
        commonParamBuffers = null;
        commonDerivativeBuffers = null;
        blockParamBuffers = null;
        blockDerivativeBuffers = null;
    }

    /**
     * Loads the samples of a group, unless it is the one already loaded.
     *
     * @param group position of the group.
     * @throws EvaluationException if the group cannot be read.
     * @throws FittingException    if the group is not valid.
     */
    private void loadGroup(final int group) throws EvaluationException, FittingException {
        if (loaded.group == group) {
            return;
        }

        // the previous group is released before reading, so that both do not need to be in memory
        loaded.discard();
        loaded.load(group, reader.read(group));
    }

    /**
     * Computes the equations of the loaded group at the current parameters, unless they are already in memory.
     *
     * @throws EvaluationException if function evaluation fails.
     */
    private void ensureCurrentEquations() throws EvaluationException {
        if (current.group != loaded.group || current.pass != currentPass) {
            buildEquations(current, currentParams, false);
            current.pass = currentPass;
        }
    }

    /**
     * Evaluates the loaded group and computes its normal equations.
     *
     * @param equations  where the equations are stored.
     * @param params     parameters of the function.
     * @param statistics true if the residuals must be added to chi square and mean square error.
     * @throws EvaluationException if function evaluation fails.
     */
    private void buildEquations(final Equations equations, final double[] params, final boolean statistics)
            throws EvaluationException {
        equations.clear(loaded);

        final var data = loaded.data;
        final var x = data.getX();
        final var y = data.getY();
        final var sig = data.getSig();
        final var lists = data.getCommonParameters();
        final var degreesOfFreedom = numSamples - getMa();
        for (var i = 0; i < y.length; i++) {
            final var block = data.getSampleBlocks()[i];
            final var commons = lists != null ? lists[i] : loaded.allCommons;
            final var size = structure.getBlockSize(block);
            final var offset = structure.getBlockOffset(block);

            for (var d = 0; d < point.length; d++) {
                point[d] = x.getElementAt(i, d);
            }
            final var commonParams = commonBuffer(commonParamBuffers, commons.length);
            for (var c = 0; c < commons.length; c++) {
                commonParams[c] = params[commons[c]];
            }
            final var blockParams = blockParamBuffers.computeIfAbsent(size, double[]::new);
            System.arraycopy(params, offset, blockParams, 0, size);
            final var commonDerivatives = commonBuffer(commonDerivativeBuffers, commons.length);
            final var blockDerivatives = blockDerivativeBuffers.computeIfAbsent(size, double[]::new);

            final var dy = y[i] - evaluator.evaluate(loaded.group, i, block, point, commonParams, blockParams,
                    commonDerivatives, blockDerivatives);
            final var sig2i = 1.0 / (sig[i] * sig[i]);

            accumulateCommon(equations, commons, commonDerivatives, dy, sig2i);
            accumulateBlock(equations, i, commonDerivatives, blockDerivatives, dy * sig2i, sig2i);
            if (statistics) {
                addResidual(dy, sig2i, degreesOfFreedom);
            }
        }
        equations.group = loaded.group;
    }

    /**
     * Names a group in the messages of failures.
     *
     * @param group position of the group.
     * @return name of the group.
     */
    private static String groupName(final int group) {
        return "group " + group;
    }

    /**
     * Names a sample in the messages of failures.
     *
     * @param group position of the group of the sample.
     * @param i     position of the sample within its group.
     * @return name of the sample.
     */
    private static String sampleName(final int group, final int i) {
        return groupName(group) + ", sample " + i;
    }

    /**
     * Gets the array of a given length, creating it the first time.
     *
     * @param buffers arrays by length.
     * @param length  length of the requested array.
     * @return array of the requested length.
     */
    private static double[] commonBuffer(final double[][] buffers, final int length) {
        if (buffers[length] == null) {
            buffers[length] = new double[length];
        }
        return buffers[length];
    }

    /**
     * Adds the contribution of a sample to the common equations. Only the lower triangle is computed, and the common
     * parameters of a sample may not be sorted.
     *
     * @param equations   equations being computed.
     * @param commons     common parameters used by the sample.
     * @param derivatives derivatives respect to those parameters.
     * @param dy          residual of the sample.
     * @param sig2i       reciprocal of the variance of the sample.
     */
    private void accumulateCommon(final Equations equations, final int[] commons, final double[] derivatives,
                                  final double dy, final double sig2i) {
        final var numCommon = structure.getNumberOfCommonParameters();
        for (var a = 0; a < commons.length; a++) {
            final var j = commons[a];
            if (isFree(j)) {
                final var wt = derivatives[a] * sig2i;
                for (var b = 0; b <= a; b++) {
                    final var k = commons[b];
                    if (isFree(k)) {
                        equations.u[Math.max(j, k) * numCommon + Math.min(j, k)] += wt * derivatives[b];
                    }
                }
                equations.bc[j] += dy * wt;
            }
        }
    }

    /**
     * Adds the contribution of a sample to the equations of its block.
     *
     * @param equations         equations being computed.
     * @param i                 position of the sample within the loaded group.
     * @param commonDerivatives derivatives respect to the common parameters used by the sample.
     * @param blockDerivatives  derivatives respect to the parameters of the block.
     * @param weightedResidual  residual of the sample divided by its variance.
     * @param sig2i             reciprocal of the variance of the sample.
     */
    private void accumulateBlock(final Equations equations, final int i, final double[] commonDerivatives,
                                 final double[] blockDerivatives, final double weightedResidual, final double sig2i) {
        final var data = loaded.data;
        final var block = data.getSampleBlocks()[i];
        final var local = block - loaded.firstBlock;
        final var size = structure.getBlockSize(block);
        final var offset = structure.getBlockOffset(block);
        final var lists = data.getCommonParameters();
        final var commons = lists != null ? lists[i] : loaded.allCommons;
        final var positionStart = loaded.positionStarts[i];
        final var vStart = loaded.vStarts[local];
        final var wStart = loaded.wStarts[local];
        final var bbStart = loaded.bbStarts[local];

        for (var j = 0; j < size; j++) {
            if (isFree(offset + j)) {
                final var wt = blockDerivatives[j] * sig2i;
                for (var k = 0; k <= j; k++) {
                    if (isFree(offset + k)) {
                        equations.v[vStart + j * size + k] += wt * blockDerivatives[k];
                    }
                }
                for (var a = 0; a < commons.length; a++) {
                    if (isFree(commons[a])) {
                        equations.w[wStart + loaded.positions[positionStart + a] * size + j] +=
                                wt * commonDerivatives[a];
                    }
                }
                equations.bb[bbStart + j] += blockDerivatives[j] * weightedResidual;
            }
        }
    }

    /**
     * Sets the reduced system to zero.
     */
    private void startReducedSystem() {
        reducedAvailable = false;
        Arrays.fill(reducedValues, 0.0);
        Arrays.fill(reducedRhsValues, 0.0);
        Arrays.fill(commonDiagonal, 0.0);
    }

    /**
     * Adds the common equations of a group to the reduced system, and subtracts the terms of its eliminated blocks.
     *
     * @param equations equations of the loaded group.
     * @param lamda     damping factor.
     * @return position of the first singular block, or -1 if all blocks have been eliminated.
     * @throws AlgebraException if there are numerical instabilities.
     */
    private int eliminateGroup(final Equations equations, final double lamda) throws AlgebraException {
        final var numCommon = structure.getNumberOfCommonParameters();
        for (var j = 0; j < numCommon; j++) {
            final var row = j * numCommon;
            for (var k = 0; k < j; k++) {
                reducedValues[row + k] += equations.u[row + k];
            }
            commonDiagonal[j] += equations.u[row + j];
            reducedRhsValues[j] += equations.bc[j];
        }

        for (var local = 0; local < loaded.numBlocks; local++) {
            if (!eliminateBlock(equations, local, lamda)) {
                return loaded.firstBlock + local;
            }
        }
        return -1;
    }

    /**
     * Factorises the damped system of a block, computes {@code Y = V^-1 W'} and {@code t = V^-1 bb}, and subtracts
     * {@code W Y} and {@code W t} from the reduced system, only at the common parameters used by the block.
     *
     * @param equations equations of the loaded group.
     * @param local     position of the block within the group.
     * @param lamda     damping factor.
     * @return false if the system of the block is singular.
     * @throws AlgebraException if there are numerical instabilities.
     */
    private boolean eliminateBlock(final Equations equations, final int local, final double lamda)
            throws AlgebraException {
        final var count = loaded.commonCounts[local];
        final var system = solveBlock(equations, local, lamda, count);
        if (system == null) {
            return false;
        }

        final var numCommon = structure.getNumberOfCommonParameters();
        final var size = structure.getBlockSize(loaded.firstBlock + local);
        final var wStart = loaded.wStarts[local];
        final var commonStart = loaded.commonStarts[local];
        final var w = equations.w;
        // matrices are stored column by column
        final var solution = system.solution.getBuffer();
        for (var a = 0; a < count; a++) {
            final var j = loaded.blockCommons[commonStart + a];
            final var row = wStart + a * size;
            for (var b = 0; b <= a; b++) {
                final var k = loaded.blockCommons[commonStart + b];
                var value = 0.0;
                for (var m = 0; m < size; m++) {
                    value += w[row + m] * solution[b * size + m];
                }
                reducedValues[Math.max(j, k) * numCommon + Math.min(j, k)] -= value;
            }

            var value = 0.0;
            for (var m = 0; m < size; m++) {
                value += w[row + m] * solution[count * size + m];
            }
            reducedRhsValues[j] -= value;
        }
        return true;
    }

    /**
     * Solves the damped system of a block, whose right-hand sides are the transposed curvature with the first common
     * parameters of the block, followed by the right-hand side of the block.
     *
     * @param equations equations of the loaded group.
     * @param local     position of the block within the group.
     * @param lamda     damping factor.
     * @param count     number of common parameters included in the right-hand sides.
     * @return the solved system, or null if it is singular.
     * @throws AlgebraException if there are numerical instabilities.
     */
    private BlockSystem solveBlock(final Equations equations, final int local, final double lamda, final int count)
            throws AlgebraException {
        final var block = loaded.firstBlock + local;
        final var size = structure.getBlockSize(block);
        final var system = blockSystem(size, count);
        setDampedBlock(system, equations, local, lamda);

        final var wStart = loaded.wStarts[local];
        final var bbStart = loaded.bbStarts[local];
        for (var j = 0; j < size; j++) {
            for (var k = 0; k < count; k++) {
                system.rhs.setElementAt(j, k, equations.w[wStart + k * size + j]);
            }
            system.rhs.setElementAt(j, count, equations.bb[bbStart + j]);
        }

        if (BlockCholeskyHelper.isSingular(system.decomposer, system.reference)) {
            return null;
        }
        system.decomposer.solve(system.rhs, system.solution);
        return system;
    }

    /**
     * Copies the damped curvature of a block into a system. Held parameters have a unit diagonal.
     *
     * @param system    system of the size of the block.
     * @param equations equations of the loaded group.
     * @param local     position of the block within the group.
     * @param lamda     damping factor.
     */
    private void setDampedBlock(final BlockSystem system, final Equations equations, final int local,
                                final double lamda) {
        final var block = loaded.firstBlock + local;
        final var size = structure.getBlockSize(block);
        final var offset = structure.getBlockOffset(block);
        final var vStart = loaded.vStarts[local];
        for (var j = 0; j < size; j++) {
            final var row = vStart + j * size;
            for (var k = 0; k < j; k++) {
                system.damped.setElementAt(j, k, equations.v[row + k]);
                system.damped.setElementAt(k, j, equations.v[row + k]);
            }
            final var diagonal = isFree(offset + j) ? equations.v[row + j] * (1.0 + lamda) : 1.0;
            system.damped.setElementAt(j, j, diagonal);
            system.reference[j] = diagonal;
        }
    }

    /**
     * Gets the system used to solve blocks of a size with a number of common parameters, creating it the first time.
     *
     * @param size  number of parameters of the block.
     * @param count number of common parameters included in the right-hand sides.
     * @return system of the block.
     * @throws AlgebraException if matrices cannot be created.
     */
    private BlockSystem blockSystem(final int size, final int count) throws AlgebraException {
        final var key = ((long) size << KEY_SHIFT) | count;
        var system = blockSystems.get(key);
        if (system == null) {
            system = new BlockSystem(size, count);
            blockSystems.put(key, system);
        }
        return system;
    }

    /**
     * Adds the damped diagonal to the reduced system, and copies it into the matrices being factorised.
     *
     * @param pass  identifier of the parameters of the system.
     * @param lamda damping factor.
     */
    private void finishReducedSystem(final long pass, final double lamda) {
        final var numCommon = structure.getNumberOfCommonParameters();
        for (var j = 0; j < numCommon; j++) {
            final var row = j * numCommon;
            for (var k = 0; k < j; k++) {
                reduced.setElementAt(j, k, reducedValues[row + k]);
            }
            final var diagonal = isFree(j) ? commonDiagonal[j] * (1.0 + lamda) : 1.0;
            reduced.setElementAt(j, j, diagonal + reducedValues[row + j]);
            reducedReference[j] = diagonal;
            reducedRhs.setElementAt(j, 0, reducedRhsValues[j]);
        }
        reducedPass = pass;
        reducedLamda = lamda;
        reducedAvailable = true;
    }

    /**
     * Builds the reduced system of the current equations, reading the groups that are not in memory.
     *
     * @param lamda damping factor.
     * @throws AlgebraException if there are numerical instabilities.
     * @throws FittingException if a block is singular, or a group cannot be read or evaluated.
     */
    private void rebuildReducedSystem(final double lamda) throws AlgebraException, FittingException {
        startReducedSystem();
        try {
            for (var group = 0; group < firstBlocks.length - 1; group++) {
                loadGroup(group);
                ensureCurrentEquations();
                final var singular = eliminateGroup(current, lamda);
                if (singular >= 0) {
                    throw new FittingException("singular system for block " + singular);
                }
            }
        } catch (final EvaluationException e) {
            throw new FittingException(e);
        }
        finishReducedSystem(currentPass, lamda);
    }

    /**
     * Completes the parameters of the blocks of the loaded group with their increments, which are
     * {@code db = V'^-1 (bb - W' dc)}.
     *
     * @param params trial parameters, whose common values have already been updated.
     * @throws AlgebraException if there are numerical instabilities.
     */
    private void backSubstitute(final double[] params) throws AlgebraException {
        for (var local = 0; local < loaded.numBlocks; local++) {
            final var block = loaded.firstBlock + local;
            final var size = structure.getBlockSize(block);
            final var offset = structure.getBlockOffset(block);
            final var count = loaded.commonCounts[local];
            final var commonStart = loaded.commonStarts[local];
            final var wStart = loaded.wStarts[local];
            final var bbStart = loaded.bbStarts[local];

            final var system = blockSystem(size, 0);
            setDampedBlock(system, current, local, solveLamda);
            for (var j = 0; j < size; j++) {
                var value = current.bb[bbStart + j];
                for (var a = 0; a < count; a++) {
                    value -= current.w[wStart + a * size + j] * commonStep[loaded.blockCommons[commonStart + a]];
                }
                system.rhs.setElementAt(j, 0, value);
            }

            // the system was already found to be regular when the reduced system was solved
            system.decomposer.decompose();
            system.decomposer.solve(system.rhs, system.solution);
            for (var j = 0; j < size; j++) {
                if (isFree(offset + j)) {
                    params[offset + j] = currentParams[offset + j] + system.solution.getElementAt(j, 0);
                }
            }
        }
    }

    /**
     * Computes the covariance of the common parameters from the factorisation of the last solve, and notifies the
     * covariances of each block, reading the groups once more.
     *
     * @param listener listener of the covariances of the blocks, or null if they are not needed.
     * @return covariance of the common parameters.
     * @throws AlgebraException    if there are numerical instabilities.
     * @throws EvaluationException if reading a group, evaluating the function or the listener fails.
     * @throws FittingException    if a group is not valid.
     */
    private Matrix covariance(final BlockLevenbergMarquardtBlockCovarianceListener listener)
            throws AlgebraException, EvaluationException, FittingException {
        final var numCommon = structure.getNumberOfCommonParameters();
        final var scale = isCovarianceAdjusted() ? numSamples - getMa() + 1 : 1;

        // inverse of the reduced system
        final var common = new Matrix(numCommon, numCommon);
        reducedDecomposer.solve(Matrix.identity(numCommon, numCommon), common);
        BlockCholeskyHelper.mirrorLowerTriangle(common);

        if (listener != null) {
            for (var group = 0; group < firstBlocks.length - 1; group++) {
                loadGroup(group);
                ensureCurrentEquations();
                for (var local = 0; local < loaded.numBlocks; local++) {
                    notifyBlockCovariance(listener, local, common, scale);
                }
            }
        }

        // the common covariance is scaled last because the blocks are computed from the unscaled one
        scaleAndClearHeld(common, scale, 0, 0);
        return common;
    }

    /**
     * Computes and notifies the covariances of a block of the loaded group.
     *
     * @param listener listener of the covariances.
     * @param local    position of the block within the group.
     * @param common   covariance of the common parameters, without scale.
     * @param scale    factor applied to the inverse of the curvature matrix.
     * @throws AlgebraException    if there are numerical instabilities.
     * @throws EvaluationException if the listener fails.
     */
    private void notifyBlockCovariance(final BlockLevenbergMarquardtBlockCovarianceListener listener,
                                       final int local, final Matrix common, final double scale)
            throws AlgebraException, EvaluationException {
        final var numCommon = structure.getNumberOfCommonParameters();
        final var block = loaded.firstBlock + local;
        final var size = structure.getBlockSize(block);
        final var offset = structure.getBlockOffset(block);
        final var count = loaded.commonCounts[local];
        final var commonStart = loaded.commonStarts[local];
        // the last solve found every block to be regular
        final var system = solveBlock(current, local, 0.0, count);
        final var solution = system.solution;

        // Cbc = -Y * Ccc[Cb, :]
        final var blockCommon = new Matrix(size, numCommon);
        for (var k = 0; k < numCommon; k++) {
            for (var j = 0; j < size; j++) {
                var value = 0.0;
                for (var a = 0; a < count; a++) {
                    value -= solution.getElementAt(j, a) * common.getElementAt(loaded.blockCommons[commonStart + a], k);
                }
                blockCommon.setElementAt(j, k, value);
            }
        }

        // Cbb = V^-1 - Cbc[:, Cb] * Y'
        final var blockCovar = new Matrix(size, size);
        system.decomposer.solve(Matrix.identity(size, size), blockCovar);
        for (var j = 0; j < size; j++) {
            for (var k = 0; k <= j; k++) {
                var value = blockCovar.getElementAt(j, k);
                for (var a = 0; a < count; a++) {
                    value -= blockCommon.getElementAt(j, loaded.blockCommons[commonStart + a])
                            * solution.getElementAt(k, a);
                }
                blockCovar.setElementAt(j, k, value);
            }
        }
        BlockCholeskyHelper.mirrorLowerTriangle(blockCovar);

        scaleAndClearHeld(blockCovar, scale, offset, offset);
        scaleAndClearHeld(blockCommon, scale, offset, 0);
        listener.onBlockCovariance(block, blockCovar, blockCommon);
    }

    /**
     * Samples of the loaded group, along with the layout of its equations. Its buffers are reused between groups.
     * <p>
     * The common parameters used by the samples of each block are listed in {@code blockCommons}, and the position of
     * every common parameter of each sample within the list of its block is kept in {@code positions}. When every sample
     * uses all common parameters, both arrays are the identity and they are shared by all blocks and samples.
     */
    private final class LoadedGroup {

        /**
         * All common parameters, in order.
         */
        private final int[] allCommons;

        /**
         * Scratch array having an element for each common parameter. All its elements are zero between uses.
         */
        private final int[] scratch;

        /**
         * Position of the loaded group, or -1 if there is none.
         */
        private int group = -1;

        /**
         * Samples of the loaded group.
         */
        private BlockLevenbergMarquardtSampleGroup data;

        /**
         * First block of the group.
         */
        private int firstBlock;

        /**
         * Number of blocks of the group.
         */
        private int numBlocks;

        /**
         * First element of each block in {@code sampleOrder}, followed by the number of samples.
         */
        private int[] sampleStarts = new int[0];

        /**
         * Samples of the group sorted by block.
         */
        private int[] sampleOrder = new int[0];

        /**
         * Common parameters used by each block.
         */
        private int[] blockCommons;

        /**
         * First element of each block in {@code blockCommons}.
         */
        private int[] commonStarts = new int[0];

        /**
         * Number of common parameters used by each block.
         */
        private int[] commonCounts = new int[0];

        /**
         * Position of the common parameters of each sample within those of its block.
         */
        private int[] positions;

        /**
         * First element of each sample in {@code positions}.
         */
        private int[] positionStarts = new int[0];

        /**
         * First element of the curvature of each block, followed by the total size.
         */
        private int[] vStarts = new int[0];

        /**
         * First element of the curvature of each block with the common parameters, followed by the total size.
         */
        private int[] wStarts = new int[0];

        /**
         * First element of the right-hand side of each block, followed by the total size.
         */
        private int[] bbStarts = new int[0];

        /**
         * Buffer used by {@code blockCommons} when samples use different common parameters.
         */
        private int[] blockCommonsBuffer = new int[0];

        /**
         * Buffer used by {@code positions} when samples use different common parameters.
         */
        private int[] positionsBuffer = new int[0];

        /**
         * Constructor.
         *
         * @param numCommon number of common parameters.
         */
        private LoadedGroup(final int numCommon) {
            allCommons = new int[numCommon];
            Arrays.setAll(allCommons, i -> i);
            scratch = new int[numCommon];
        }

        /**
         * Discards the loaded group.
         */
        private void discard() {
            group = -1;
            data = null;
        }

        /**
         * Checks the samples of a group and computes the layout of its equations.
         *
         * @param newGroup position of the group.
         * @param newData  samples of the group.
         * @throws FittingException if the samples are not valid.
         */
        private void load(final int newGroup, final BlockLevenbergMarquardtSampleGroup newData)
                throws FittingException {
            firstBlock = firstBlocks[newGroup];
            numBlocks = firstBlocks[newGroup + 1] - firstBlock;
            validate(newGroup, newData);
            data = newData;

            sortSamples();
            if (data.getCommonParameters() == null) {
                shareCommons();
            } else {
                listCommons();
            }
            computeStarts();
            group = newGroup;
        }

        /**
         * Checks that the samples of a group are consistent with the problem.
         *
         * @param newGroup position of the group.
         * @param newData  samples of the group.
         * @throws FittingException if the group is missing, its number of samples or dimensions are wrong, a sample
         *                          belongs to a block of another group, or a common parameter is out of range or
         *                          repeated.
         */
        private void validate(final int newGroup, final BlockLevenbergMarquardtSampleGroup newData)
                throws FittingException {
            if (newData == null) {
                throw new FittingException(groupName(newGroup) + " is null");
            }
            final var expected = reader.getNumberOfSamples(newGroup);
            if (newData.getNumberOfSamples() != expected) {
                throw new FittingException(groupName(newGroup) + " has " + newData.getNumberOfSamples()
                        + " samples instead of " + expected);
            }
            if (newData.getX().getColumns() != point.length) {
                throw new FittingException("points of " + groupName(newGroup) + " must have " + point.length
                        + " dimensions");
            }

            final var sampleBlocks = newData.getSampleBlocks();
            final var lists = newData.getCommonParameters();
            for (var i = 0; i < expected; i++) {
                final var block = sampleBlocks[i];
                if (block < firstBlock || block >= firstBlock + numBlocks) {
                    throw new FittingException(sampleName(newGroup, i) + ": block " + block
                            + " is not in the group");
                }
                if (lists != null) {
                    validateCommons(newGroup, i, lists[i]);
                }
            }
        }

        /**
         * Checks the common parameters of a sample.
         *
         * @param newGroup position of the group.
         * @param i        position of the sample within the group.
         * @param commons  common parameters of the sample.
         * @throws FittingException if a parameter is out of range or repeated.
         */
        private void validateCommons(final int newGroup, final int i, final int[] commons) throws FittingException {
            if (commons == null) {
                throw new FittingException(sampleName(newGroup, i) + ": common parameters are null");
            }
            for (final var common : commons) {
                if (common < 0 || common >= scratch.length || scratch[common] != 0) {
                    Arrays.fill(scratch, 0);
                    throw new FittingException(sampleName(newGroup, i) + ": common parameter " + common
                            + " is out of range or repeated");
                }
                scratch[common] = 1;
            }
            for (final var common : commons) {
                scratch[common] = 0;
            }
        }

        /**
         * Sorts the samples by block.
         */
        private void sortSamples() {
            final var sampleBlocks = data.getSampleBlocks();
            sampleStarts = ensureCapacity(sampleStarts, numBlocks + 1);
            sampleOrder = ensureCapacity(sampleOrder, sampleBlocks.length);
            Arrays.fill(sampleStarts, 0, numBlocks + 1, 0);
            for (final var block : sampleBlocks) {
                sampleStarts[block - firstBlock + 1]++;
            }
            for (var local = 0; local < numBlocks; local++) {
                sampleStarts[local + 1] += sampleStarts[local];
            }

            // each start is used as insertion point, and then they are moved back
            for (var i = 0; i < sampleBlocks.length; i++) {
                sampleOrder[sampleStarts[sampleBlocks[i] - firstBlock]++] = i;
            }
            System.arraycopy(sampleStarts, 0, sampleStarts, 1, numBlocks);
            sampleStarts[0] = 0;
        }

        /**
         * Sets the layout when every sample uses all common parameters.
         */
        private void shareCommons() {
            commonStarts = ensureCapacity(commonStarts, numBlocks);
            commonCounts = ensureCapacity(commonCounts, numBlocks);
            positionStarts = ensureCapacity(positionStarts, data.getNumberOfSamples());
            Arrays.fill(commonStarts, 0, numBlocks, 0);
            Arrays.fill(positionStarts, 0, data.getNumberOfSamples(), 0);
            for (var local = 0; local < numBlocks; local++) {
                commonCounts[local] = sampleStarts[local + 1] > sampleStarts[local] ? allCommons.length : 0;
            }
            blockCommons = allCommons;
            positions = allCommons;
        }

        /**
         * Lists the common parameters used by each block, and the position of those of each sample within them.
         */
        private void listCommons() {
            final var lists = data.getCommonParameters();
            var total = 0;
            for (final var list : lists) {
                total = Math.addExact(total, list.length);
            }
            commonStarts = ensureCapacity(commonStarts, numBlocks);
            commonCounts = ensureCapacity(commonCounts, numBlocks);
            positionStarts = ensureCapacity(positionStarts, lists.length);
            positionsBuffer = ensureCapacity(positionsBuffer, total);
            blockCommonsBuffer = ensureCapacity(blockCommonsBuffer, total);
            positions = positionsBuffer;
            blockCommons = blockCommonsBuffer;

            var position = 0;
            var end = 0;
            for (var local = 0; local < numBlocks; local++) {
                final var start = end;
                for (var s = sampleStarts[local]; s < sampleStarts[local + 1]; s++) {
                    final var i = sampleOrder[s];
                    positionStarts[i] = position;
                    for (final var common : lists[i]) {
                        // the scratch array has the position within the block plus one
                        if (scratch[common] == 0) {
                            blockCommons[end++] = common;
                            scratch[common] = end - start;
                        }
                        positions[position++] = scratch[common] - 1;
                    }
                }
                commonStarts[local] = start;
                commonCounts[local] = end - start;
                for (var c = start; c < end; c++) {
                    scratch[blockCommons[c]] = 0;
                }
            }
        }

        /**
         * Computes where the equations of each block start.
         */
        private void computeStarts() {
            vStarts = ensureCapacity(vStarts, numBlocks + 1);
            wStarts = ensureCapacity(wStarts, numBlocks + 1);
            bbStarts = ensureCapacity(bbStarts, numBlocks + 1);
            vStarts[0] = 0;
            wStarts[0] = 0;
            bbStarts[0] = 0;
            for (var local = 0; local < numBlocks; local++) {
                final var size = structure.getBlockSize(firstBlock + local);
                vStarts[local + 1] = Math.addExact(vStarts[local], Math.multiplyExact(size, size));
                wStarts[local + 1] = Math.addExact(wStarts[local], Math.multiplyExact(size, commonCounts[local]));
                bbStarts[local + 1] = bbStarts[local] + size;
            }
        }

        /**
         * Returns the provided array if it is long enough, or a new one otherwise.
         *
         * @param array  array to be reused.
         * @param length required length.
         * @return an array of at least the required length.
         */
        private int[] ensureCapacity(final int[] array, final int length) {
            return array.length >= length ? array : new int[length];
        }
    }

    /**
     * Normal equations of one group. Matrices are stored row by row, and only the lower triangles of the diagonal blocks
     * are accumulated. Buffers are reused between groups.
     */
    private static final class Equations {

        /**
         * Curvature of the common parameters due to the samples of the group (common x common).
         */
        private final double[] u;

        /**
         * Right-hand side of the common parameters due to the samples of the group.
         */
        private final double[] bc;

        /**
         * Curvature of each block (size x size).
         */
        private double[] v = new double[0];

        /**
         * Curvature between the common parameters used by each block and the block (used x size).
         */
        private double[] w = new double[0];

        /**
         * Right-hand side of each block.
         */
        private double[] bb = new double[0];

        /**
         * Group these equations belong to, or -1 if they have not been computed.
         */
        private int group = -1;

        /**
         * Identifier of the parameters these equations have been computed at.
         */
        private long pass;

        /**
         * Constructor.
         *
         * @param numCommon number of common parameters.
         */
        private Equations(final int numCommon) {
            u = new double[numCommon * numCommon];
            bc = new double[numCommon];
        }

        /**
         * Sets all elements needed by a group to zero, growing the buffers if needed.
         *
         * @param layout group being computed.
         */
        private void clear(final LoadedGroup layout) {
            group = -1;
            Arrays.fill(u, 0.0);
            Arrays.fill(bc, 0.0);
            v = clear(v, layout.vStarts[layout.numBlocks]);
            w = clear(w, layout.wStarts[layout.numBlocks]);
            bb = clear(bb, layout.bbStarts[layout.numBlocks]);
        }

        /**
         * Returns an array of at least the required length having zeros in its first elements.
         *
         * @param array  array to be reused.
         * @param length required length.
         * @return the provided array if it is long enough, or a new one otherwise.
         */
        private static double[] clear(final double[] array, final int length) {
            if (array.length < length) {
                return new double[length];
            }
            Arrays.fill(array, 0, length, 0.0);
            return array;
        }
    }

    /**
     * Damped system of a block.
     */
    private static final class BlockSystem {

        /**
         * Damped curvature of the block.
         */
        private final Matrix damped;

        /**
         * Factorisation of the damped curvature.
         */
        private final CholeskyDecomposer decomposer;

        /**
         * Diagonal of the damped curvature.
         */
        private final double[] reference;

        /**
         * Right-hand sides.
         */
        private final Matrix rhs;

        /**
         * Solutions.
         */
        private final Matrix solution;

        /**
         * Constructor.
         *
         * @param size  number of parameters of the block.
         * @param count number of common parameters included in the right-hand sides.
         * @throws AlgebraException if matrices cannot be created.
         */
        private BlockSystem(final int size, final int count) throws AlgebraException {
            damped = new Matrix(size, size);
            decomposer = new CholeskyDecomposer(damped);
            reference = new double[size];
            rhs = new Matrix(size, count + 1);
            solution = new Matrix(size, count + 1);
        }
    }
}
