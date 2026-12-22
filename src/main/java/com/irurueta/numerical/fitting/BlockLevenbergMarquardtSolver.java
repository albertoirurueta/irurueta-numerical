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
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.List;

/**
 * Block-sparse Levenberg-Marquardt solver for problems whose parameters are split into common parameters and
 * independent blocks.
 * <p>
 * The normal equations have an arrow structure:
 * <pre>
 *     | U    W[0] W[1] ... | | dc    |   | bc    |
 *     | W[0]' V[0]         | | db[0] | = | bb[0] |
 *     | W[1]'      V[1]    | | db[1] |   | bb[1] |
 *     | ...             .. | | ...   |   | ...   |
 * </pre>
 * The blocks are eliminated with the Schur complement, so that only the reduced system
 * {@code S = U - sum(W[b] V[b]^-1 W[b]')} of the size of the common parameters and one system per block need to be
 * factorised. No matrix of the size of all parameters is ever allocated.
 * <p>
 * Held parameters are kept in place as zero rows and columns with a unit diagonal and a zero right-hand side.
 * The iteration loop is inherited from {@link BaseLevenbergMarquardtSolver}.
 */
final class BlockLevenbergMarquardtSolver extends BaseLevenbergMarquardtSolver {

    /**
     * Smallest accepted ratio between a squared Cholesky pivot and the diagonal element it comes from. A smaller ratio
     * means that the diagonal element has been cancelled up to rounding errors (a few hundred machine epsilons), so the
     * system is numerically singular. {@link CholeskyDecomposer} only requires strictly positive pivots, which is not
     * enough to detect it.
     */
    private static final double PIVOT_TOLERANCE = 1e-13;

    /**
     * Evaluator of the function being fitted.
     */
    private BlockLevenbergMarquardtMultiVariateFunctionEvaluator evaluator;

    /**
     * Input points, one per row.
     */
    private Matrix x;

    /**
     * Measured values, one sample per row.
     */
    private Matrix y;

    /**
     * Standard deviations of each sample.
     */
    private double[] sig;

    /**
     * Block structure of the problem.
     */
    private BlockStructure structure;

    /**
     * Current normal equations.
     */
    private NormalEquations current;

    /**
     * Trial normal equations.
     */
    private NormalEquations trial;

    /**
     * Point of the sample being evaluated.
     */
    private double[] point;

    /**
     * Function evaluation of the sample being evaluated.
     */
    private double[] result;

    /**
     * Common parameters provided to the evaluator.
     */
    private double[] commonParams;

    /**
     * Jacobian respect to the common parameters.
     */
    private Matrix commonJacobian;

    /**
     * Block parameters provided to the evaluator, for each block. Blocks of equal size share the same array.
     */
    private double[][] blockParams;

    /**
     * Jacobian respect to the block parameters, for each block. Blocks of equal size share the same matrix.
     */
    private Matrix[] blockJacobians;

    /**
     * Damped system of each block, along with its factorisation and solution.
     */
    private BlockSystem[] blockSystems;

    /**
     * Reduced system of the common parameters.
     */
    private Matrix reduced;

    /**
     * Factorisation of the reduced system.
     */
    private CholeskyDecomposer reducedDecomposer;

    /**
     * Right-hand side of the reduced system.
     */
    private Matrix reducedRhs;

    /**
     * Solution of the reduced system.
     */
    private Matrix reducedSolution;

    /**
     * Diagonal of the damped common equations, before the blocks are eliminated.
     */
    private double[] reducedReference;

    /**
     * Fits the function to the data.
     *
     * @param newEvaluator evaluator of the function.
     * @param newX         input points, one per row.
     * @param newY         measured values, one sample per row.
     * @param newSig       standard deviations of each sample.
     * @param newStructure block structure, matching the number of samples and parameters.
     * @param a            initial parameters. On success they contain the estimated parameters.
     * @return covariance blocks of the estimated parameters.
     * @throws FittingException if fitting fails or function evaluation fails.
     */
    Covariance fit(final BlockLevenbergMarquardtMultiVariateFunctionEvaluator newEvaluator, final Matrix newX,
                   final Matrix newY, final double[] newSig, final BlockStructure newStructure, final double[] a)
            throws FittingException {
        try {
            evaluator = newEvaluator;
            x = newX;
            y = newY;
            sig = newSig;
            structure = newStructure;
            prepare();
            iterate(a);

            // the last solve used lamda = 0, so its factorisations are those of the current equations
            return covariance(isCovarianceAdjusted() ? sig.length - getMa() + 1 : 1);
        } catch (final AlgebraException | EvaluationException e) {
            throw new FittingException(e);
        } finally {
            release();
        }
    }

    /**
     * Accumulates the trial normal equations at provided parameters.
     *
     * @param params parameters of the model function.
     * @throws AlgebraException    if there are numerical instabilities.
     * @throws EvaluationException if function evaluation fails.
     */
    @Override
    void accumulate(final double[] params) throws AlgebraException, EvaluationException {
        trial.clear();
        resetStatistics();

        final var degreesOfFreedom = sig.length - getMa();
        for (var i = 0; i < sig.length; i++) {
            final var block = structure.sampleBlocks[i];
            final var currentBlockParams = blockParams[block];
            final var blockJacobian = blockJacobians[block];

            x.getSubmatrixAsArray(i, 0, i, x.getColumns() - 1, point);
            System.arraycopy(params, 0, commonParams, 0, commonParams.length);
            System.arraycopy(params, structure.offsets[block], currentBlockParams, 0, currentBlockParams.length);
            evaluator.evaluate(i, block, point, result, commonParams, currentBlockParams, commonJacobian,
                    blockJacobian);

            final var sig2i = 1.0 / (sig[i] * sig[i]);
            for (var n = 0; n < result.length; n++) {
                final var dy = y.getElementAt(i, n) - result[n];
                accumulateCommon(n, dy, sig2i);
                accumulateBlock(block, n, dy, sig2i);
                addResidual(dy, sig2i, degreesOfFreedom);
            }
        }
    }

    /**
     * Makes the trial normal equations the current ones.
     */
    @Override
    void accept() {
        final var previous = current;
        current = trial;
        trial = previous;
    }

    /**
     * Solves the current normal equations eliminating the blocks with the Schur complement.
     *
     * @param lamda damping factor.
     * @param step  array where the increments of parameters are stored.
     * @throws AlgebraException if there are numerical instabilities.
     * @throws FittingException if a block or the reduced system is singular.
     */
    @Override
    void solve(final double lamda, final double[] step) throws AlgebraException, FittingException {
        final var numCommon = structure.numCommon;

        initializeReducedSystem(lamda);
        for (var b = 0; b < blockSystems.length; b++) {
            eliminateBlock(b, lamda);
        }

        // only the lower triangle has been computed, and the decomposer requires exact symmetry
        mirrorLowerTriangle(reduced);
        if (isSingular(reducedDecomposer, reducedReference)) {
            throw new FittingException("singular reduced system of common parameters");
        }
        reducedDecomposer.solve(reducedRhs, reducedSolution);

        for (var j = 0; j < numCommon; j++) {
            step[j] = reducedSolution.getElementAt(j, 0);
        }

        // back substitution: db = t - Y * dc
        for (var b = 0; b < blockSystems.length; b++) {
            final var solution = blockSystems[b].solution;
            final var offset = structure.offsets[b];
            for (var j = 0; j < solution.getRows(); j++) {
                var value = solution.getElementAt(j, numCommon);
                for (var k = 0; k < numCommon; k++) {
                    value -= solution.getElementAt(j, k) * step[k];
                }
                step[offset + j] = value;
            }
        }
    }

    /**
     * Allocates the buffers needed to run the iterations. They are allocated once per fit.
     *
     * @throws AlgebraException if matrices cannot be created.
     */
    private void prepare() throws AlgebraException {
        final var numCommon = structure.numCommon;
        final var numBlocks = structure.sizes.length;
        final var numVariables = evaluator.getNumberOfVariables();

        current = new NormalEquations(numCommon, structure.sizes);
        trial = new NormalEquations(numCommon, structure.sizes);

        point = new double[x.getColumns()];
        result = new double[numVariables];
        commonParams = new double[numCommon];
        commonJacobian = new Matrix(numVariables, numCommon);

        blockParams = new double[numBlocks][];
        blockJacobians = new Matrix[numBlocks];
        blockSystems = new BlockSystem[numBlocks];
        final var firstBlockOfSize = new HashMap<Integer, Integer>();
        for (var b = 0; b < numBlocks; b++) {
            final var size = structure.sizes[b];
            final var first = firstBlockOfSize.putIfAbsent(size, b);
            if (first == null) {
                blockParams[b] = new double[size];
                blockJacobians[b] = new Matrix(numVariables, size);
            } else {
                blockParams[b] = blockParams[first];
                blockJacobians[b] = blockJacobians[first];
            }
            blockSystems[b] = new BlockSystem(size, numCommon);
        }

        reduced = new Matrix(numCommon, numCommon);
        reducedDecomposer = new CholeskyDecomposer(reduced);
        reducedRhs = new Matrix(numCommon, 1);
        reducedSolution = new Matrix(numCommon, 1);
        reducedReference = new double[numCommon];
    }

    /**
     * Releases the data and buffers of the last fit.
     */
    private void release() {
        evaluator = null;
        x = null;
        y = null;
        sig = null;
        structure = null;
        current = null;
        trial = null;
        point = null;
        result = null;
        commonParams = null;
        commonJacobian = null;
        blockParams = null;
        blockJacobians = null;
        blockSystems = null;
        reduced = null;
        reducedDecomposer = null;
        reducedRhs = null;
        reducedSolution = null;
        reducedReference = null;
    }

    /**
     * Adds the contribution of an output of the last evaluated sample to the common equations of the trial.
     *
     * @param n     output position.
     * @param dy    residual of the output.
     * @param sig2i reciprocal of the variance of the sample.
     */
    private void accumulateCommon(final int n, final double dy, final double sig2i) {
        final var numCommon = structure.numCommon;
        for (var j = 0; j < numCommon; j++) {
            if (isFree(j)) {
                final var wt = commonJacobian.getElementAt(n, j) * sig2i;
                for (var k = 0; k <= j; k++) {
                    if (isFree(k)) {
                        trial.u[j * numCommon + k] += wt * commonJacobian.getElementAt(n, k);
                    }
                }
                trial.bc[j] += dy * wt;
            }
        }
    }

    /**
     * Adds the contribution of an output of the last evaluated sample to the equations of its block in the trial.
     *
     * @param block position of the block of the sample.
     * @param n     output position.
     * @param dy    residual of the output.
     * @param sig2i reciprocal of the variance of the sample.
     */
    private void accumulateBlock(final int block, final int n, final double dy, final double sig2i) {
        final var numCommon = structure.numCommon;
        final var size = structure.sizes[block];
        final var offset = structure.offsets[block];
        final var jacobian = blockJacobians[block];
        final var v = trial.v[block];
        final var w = trial.w[block];
        for (var j = 0; j < size; j++) {
            if (isFree(offset + j)) {
                final var wt = jacobian.getElementAt(n, j) * sig2i;
                for (var k = 0; k <= j; k++) {
                    if (isFree(offset + k)) {
                        v[j * size + k] += wt * jacobian.getElementAt(n, k);
                    }
                }
                for (var k = 0; k < numCommon; k++) {
                    if (isFree(k)) {
                        w[k * size + j] += wt * commonJacobian.getElementAt(n, k);
                    }
                }
                trial.bb[block][j] += dy * wt;
            }
        }
    }

    /**
     * Sets the reduced system to the damped common equations, before any block is eliminated.
     *
     * @param lamda damping factor.
     */
    private void initializeReducedSystem(final double lamda) {
        final var numCommon = structure.numCommon;
        for (var j = 0; j < numCommon; j++) {
            for (var k = 0; k < j; k++) {
                reduced.setElementAt(j, k, current.u[j * numCommon + k]);
            }
            final var diagonal = isFree(j) ? current.u[j * numCommon + j] * (1.0 + lamda) : 1.0;
            reduced.setElementAt(j, j, diagonal);
            reducedReference[j] = diagonal;
            reducedRhs.setElementAt(j, 0, current.bc[j]);
        }
    }

    /**
     * Factorises the damped system of a block, computes {@code Y = V^-1 W'} and {@code t = V^-1 bb}, and subtracts
     * {@code W Y} and {@code W t} from the reduced system.
     *
     * @param b     position of the block.
     * @param lamda damping factor.
     * @throws AlgebraException if there are numerical instabilities.
     * @throws FittingException if the system of the block is singular.
     */
    private void eliminateBlock(final int b, final double lamda) throws AlgebraException, FittingException {
        final var numCommon = structure.numCommon;
        final var size = structure.sizes[b];
        final var offset = structure.offsets[b];
        final var system = blockSystems[b];
        final var v = current.v[b];
        final var w = current.w[b];

        for (var j = 0; j < size; j++) {
            for (var k = 0; k < j; k++) {
                system.damped.setElementAt(j, k, v[j * size + k]);
                system.damped.setElementAt(k, j, v[j * size + k]);
            }
            final var diagonal = isFree(offset + j) ? v[j * size + j] * (1.0 + lamda) : 1.0;
            system.damped.setElementAt(j, j, diagonal);
            system.reference[j] = diagonal;

            for (var k = 0; k < numCommon; k++) {
                system.rhs.setElementAt(j, k, w[k * size + j]);
            }
            system.rhs.setElementAt(j, numCommon, current.bb[b][j]);
        }

        if (isSingular(system.decomposer, system.reference)) {
            throw new FittingException("singular system for block " + b);
        }
        system.decomposer.solve(system.rhs, system.solution);

        for (var j = 0; j < numCommon; j++) {
            for (var k = 0; k <= j; k++) {
                var value = reduced.getElementAt(j, k);
                for (var m = 0; m < size; m++) {
                    value -= w[j * size + m] * system.solution.getElementAt(m, k);
                }
                reduced.setElementAt(j, k, value);
            }

            var value = reducedRhs.getElementAt(j, 0);
            for (var m = 0; m < size; m++) {
                value -= w[j * size + m] * system.solution.getElementAt(m, numCommon);
            }
            reducedRhs.setElementAt(j, 0, value);
        }
    }

    /**
     * Computes the covariance blocks from the factorisations of the last solve.
     *
     * @param scale factor applied to the inverse of the curvature matrix.
     * @return covariance blocks.
     * @throws AlgebraException if there are numerical instabilities.
     */
    private Covariance covariance(final double scale) throws AlgebraException {
        final var numCommon = structure.numCommon;

        // inverse of the reduced system
        final var common = new Matrix(numCommon, numCommon);
        reducedDecomposer.solve(Matrix.identity(numCommon, numCommon), common);
        mirrorLowerTriangle(common);

        final var blocks = new ArrayList<Matrix>(blockSystems.length);
        final var blockCommons = new ArrayList<Matrix>(blockSystems.length);
        for (var b = 0; b < blockSystems.length; b++) {
            final var system = blockSystems[b];
            final var size = structure.sizes[b];

            // Cbc = -Y * Ccc
            final var blockCommon = new Matrix(size, numCommon);
            for (var j = 0; j < size; j++) {
                for (var k = 0; k < numCommon; k++) {
                    var value = 0.0;
                    for (var m = 0; m < numCommon; m++) {
                        value -= system.solution.getElementAt(j, m) * common.getElementAt(m, k);
                    }
                    blockCommon.setElementAt(j, k, value);
                }
            }

            // Cbb = V^-1 + Y * Ccc * Y' = V^-1 - Cbc * Y'
            final var block = new Matrix(size, size);
            system.decomposer.solve(Matrix.identity(size, size), block);
            for (var j = 0; j < size; j++) {
                for (var k = 0; k <= j; k++) {
                    var value = block.getElementAt(j, k);
                    for (var m = 0; m < numCommon; m++) {
                        value -= blockCommon.getElementAt(j, m) * system.solution.getElementAt(k, m);
                    }
                    block.setElementAt(j, k, value);
                }
            }
            mirrorLowerTriangle(block);

            scaleAndClearHeld(block, scale, structure.offsets[b], structure.offsets[b]);
            scaleAndClearHeld(blockCommon, scale, structure.offsets[b], 0);
            blocks.add(block);
            blockCommons.add(blockCommon);
        }
        // the common covariance is scaled last because the blocks are computed from the unscaled one
        scaleAndClearHeld(common, scale, 0, 0);

        return new Covariance(common, blocks, blockCommons);
    }

    /**
     * Scales a covariance block and sets to zero the rows and columns of held parameters.
     *
     * @param matrix       covariance block, modified in place.
     * @param scale        scale factor.
     * @param rowOffset    position of the parameter of the first row.
     * @param columnOffset position of the parameter of the first column.
     */
    private void scaleAndClearHeld(final Matrix matrix, final double scale, final int rowOffset,
                                   final int columnOffset) {
        for (var j = 0; j < matrix.getRows(); j++) {
            for (var k = 0; k < matrix.getColumns(); k++) {
                final var free = isFree(rowOffset + j) && isFree(columnOffset + k);
                matrix.setElementAt(j, k, free ? scale * matrix.getElementAt(j, k) : 0.0);
            }
        }
    }

    /**
     * Copies the lower triangle of a square matrix into its upper triangle.
     *
     * @param matrix matrix to be made symmetric.
     */
    private static void mirrorLowerTriangle(final Matrix matrix) {
        for (var j = 1; j < matrix.getRows(); j++) {
            for (var k = 0; k < j; k++) {
                matrix.setElementAt(k, j, matrix.getElementAt(j, k));
            }
        }
    }

    /**
     * Factorises the input matrix of a decomposer and indicates whether it is numerically singular.
     *
     * @param decomposer decomposer having the matrix to be factorised as its input.
     * @param reference  diagonal elements each squared pivot is compared to.
     * @return true if the matrix is not positive definite or is numerically singular.
     * @throws AlgebraException if the matrix cannot be decomposed.
     */
    private static boolean isSingular(final CholeskyDecomposer decomposer, final double[] reference)
            throws AlgebraException {
        decomposer.decompose();
        if (!decomposer.isSPD()) {
            return true;
        }

        final var r = decomposer.getR();
        for (var j = 0; j < reference.length; j++) {
            final var pivot = r.getElementAt(j, j);
            // negated comparison so that NaN values are also considered singular
            if (!(pivot * pivot > PIVOT_TOLERANCE * reference[j])) {
                return true;
            }
        }
        return false;
    }

    /**
     * Covariance blocks of the estimated parameters.
     *
     * @param common       covariance of the common parameters.
     * @param blocks       covariance of the parameters of each block.
     * @param blockCommons covariance between the parameters of each block and the common parameters.
     */
    record Covariance(Matrix common, List<Matrix> blocks, List<Matrix> blockCommons) {

        /**
         * Copies the lists of blocks.
         */
        Covariance {
            blocks = List.copyOf(blocks);
            blockCommons = List.copyOf(blockCommons);
        }
    }

    /**
     * Block structure of the parameters and samples of a problem.
     */
    static final class BlockStructure {

        /**
         * Number of common parameters.
         */
        private final int numCommon;

        /**
         * Number of parameters of each block.
         */
        private final int[] sizes;

        /**
         * Position of the first parameter of each block in the parameters array.
         */
        private final int[] offsets;

        /**
         * Block of each sample.
         */
        private final int[] sampleBlocks;

        /**
         * Total number of parameters.
         */
        private final int numParameters;

        /**
         * Constructor. The arrays are copied.
         *
         * @param numCommon    number of common parameters.
         * @param blockSizes   number of parameters of each block.
         * @param sampleBlocks block of each sample.
         * @throws IllegalArgumentException if the number of common parameters is less than 1, there are no blocks, a
         *                                  block size is less than 1, a sample block is out of range or an array is
         *                                  null.
         */
        BlockStructure(final int numCommon, final int[] blockSizes, final int[] sampleBlocks) {
            if (numCommon < 1 || blockSizes == null || blockSizes.length == 0 || sampleBlocks == null) {
                throw new IllegalArgumentException("common parameters, block sizes and sample blocks are required");
            }
            this.numCommon = numCommon;
            sizes = blockSizes.clone();
            offsets = new int[sizes.length];
            var offset = numCommon;
            for (var b = 0; b < sizes.length; b++) {
                if (sizes[b] < 1) {
                    throw new IllegalArgumentException("size of block " + b + " must be at least 1");
                }
                offsets[b] = offset;
                offset = Math.addExact(offset, sizes[b]);
            }
            numParameters = offset;

            this.sampleBlocks = sampleBlocks.clone();
            if (Arrays.stream(this.sampleBlocks).anyMatch(block -> block < 0 || block >= sizes.length)) {
                throw new IllegalArgumentException("sample block out of range");
            }
        }

        /**
         * Gets number of common parameters.
         *
         * @return number of common parameters.
         */
        int getNumberOfCommonParameters() {
            return numCommon;
        }

        /**
         * Gets number of blocks.
         *
         * @return number of blocks.
         */
        int getNumberOfBlocks() {
            return sizes.length;
        }

        /**
         * Gets number of samples.
         *
         * @return number of samples.
         */
        int getNumberOfSamples() {
            return sampleBlocks.length;
        }

        /**
         * Gets total number of parameters.
         *
         * @return total number of parameters.
         */
        int getNumberOfParameters() {
            return numParameters;
        }

        /**
         * Gets number of parameters of a block.
         *
         * @param block position of the block.
         * @return number of parameters of the block.
         * @throws IllegalArgumentException if the block is out of range.
         */
        int getBlockSize(final int block) {
            checkBlock(block);
            return sizes[block];
        }

        /**
         * Gets position of the first parameter of a block in the parameters array.
         *
         * @param block position of the block.
         * @return position of its first parameter.
         * @throws IllegalArgumentException if the block is out of range.
         */
        int getBlockOffset(final int block) {
            checkBlock(block);
            return offsets[block];
        }

        /**
         * Checks that a block position is valid.
         *
         * @param block position of the block.
         * @throws IllegalArgumentException if the block is out of range.
         */
        void checkBlock(final int block) {
            if (block < 0 || block >= sizes.length) {
                throw new IllegalArgumentException("block out of range: " + block);
            }
        }
    }

    /**
     * Normal equations having an arrow structure. Matrices are stored row by row. Only the lower triangles of the
     * diagonal blocks are accumulated.
     */
    private static final class NormalEquations {

        /**
         * Curvature of the common parameters (common x common).
         */
        private final double[] u;

        /**
         * Right-hand side of the common parameters.
         */
        private final double[] bc;

        /**
         * Curvature of each block (size x size).
         */
        private final double[][] v;

        /**
         * Curvature between the common parameters and each block (common x size).
         */
        private final double[][] w;

        /**
         * Right-hand side of each block.
         */
        private final double[][] bb;

        /**
         * Constructor.
         *
         * @param numCommon number of common parameters.
         * @param sizes     number of parameters of each block.
         */
        private NormalEquations(final int numCommon, final int[] sizes) {
            u = new double[numCommon * numCommon];
            bc = new double[numCommon];
            v = new double[sizes.length][];
            w = new double[sizes.length][];
            bb = new double[sizes.length][];
            for (var b = 0; b < sizes.length; b++) {
                v[b] = new double[sizes[b] * sizes[b]];
                w[b] = new double[numCommon * sizes[b]];
                bb[b] = new double[sizes[b]];
            }
        }

        /**
         * Sets all elements to zero.
         */
        private void clear() {
            Arrays.fill(u, 0.0);
            Arrays.fill(bc, 0.0);
            for (var b = 0; b < v.length; b++) {
                Arrays.fill(v[b], 0.0);
                Arrays.fill(w[b], 0.0);
                Arrays.fill(bb[b], 0.0);
            }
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
         * Right-hand sides: the transposed curvature with the common parameters followed by the right-hand side of the
         * block.
         */
        private final Matrix rhs;

        /**
         * Solutions: {@code Y = V^-1 W'} followed by {@code t = V^-1 bb}.
         */
        private final Matrix solution;

        /**
         * Constructor.
         *
         * @param size      number of parameters of the block.
         * @param numCommon number of common parameters.
         * @throws AlgebraException if matrices cannot be created.
         */
        private BlockSystem(final int size, final int numCommon) throws AlgebraException {
            damped = new Matrix(size, size);
            decomposer = new CholeskyDecomposer(damped);
            reference = new double[size];
            rhs = new Matrix(size, numCommon + 1);
            solution = new Matrix(size, numCommon + 1);
        }
    }
}
