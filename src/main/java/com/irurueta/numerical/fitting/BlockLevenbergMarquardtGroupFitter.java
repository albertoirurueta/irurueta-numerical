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
import com.irurueta.numerical.NotReadyException;
import com.irurueta.statistics.MaxIterationsExceededException;

/**
 * Fits a non-linear function y = f(x) to data using the Levenberg-Marquardt iterative algorithm, for problems whose
 * parameters are split into a set of common parameters and a number of independent blocks, where each sample depends on
 * some of the common parameters and on the parameters of a single block (for instance bundle adjustment, where the
 * common parameters are those of all cameras and each block is a point).
 * <p>
 * Unlike {@link BlockLevenbergMarquardtMultiDimensionFitter}, which finds the same solution:
 * <ul>
 * <li>Each sample says which common parameters it uses, so that the time needed for a block only depends on the common
 * parameters used by its samples.</li>
 * <li>The samples are provided by a {@link BlockLevenbergMarquardtGroupReader} by groups of blocks, and only the data
 * and equations of one group are kept in memory.</li>
 * <li>The covariances of the blocks are not kept. They are notified to a
 * {@link BlockLevenbergMarquardtBlockCovarianceListener}.</li>
 * </ul>
 * <p>
 * Parameters are stored in {@link #getA()} with the common parameters first, followed by the parameters of each block in
 * order. The reduced system of the common parameters is dense, and covariances between two different blocks are not
 * computed. Held parameters have zero covariance, also when the covariance is adjusted.
 * <p>
 * With a single group, it is read once and evaluated once per pass. With several groups, each group is read once per
 * accepted iteration, plus once for the initial parameters and once more after each rejected trial. When covariances
 * are enabled, each group is read once more for the last solve, and once more if there is a listener of the covariances
 * of the blocks.
 * <p>
 * There must be more samples than parameters, held ones included.
 */
public class BlockLevenbergMarquardtGroupFitter extends Fitter {

    /**
     * Default convergence parameter. Number of times that tolerance is assumed
     * to be reached to consider that algorithm has finished iterating.
     */
    public static final int DEFAULT_NDONE = BaseLevenbergMarquardtSolver.DEFAULT_NDONE;

    /**
     * Default maximum number of iterations.
     */
    public static final int DEFAULT_ITMAX = BaseLevenbergMarquardtSolver.DEFAULT_ITMAX;

    /**
     * Default tolerance to reach convergence.
     */
    public static final double DEFAULT_TOL = BaseLevenbergMarquardtSolver.DEFAULT_TOL;

    /**
     * Indicates whether covariance must be adjusted or not after fitting is finished.
     */
    public static final boolean DEFAULT_ADJUST_COVARIANCE = BaseLevenbergMarquardtSolver.DEFAULT_ADJUST_COVARIANCE;

    /**
     * Message of the failure due to groups whose blocks do not add up to the number of blocks.
     */
    private static final String BLOCKS_DO_NOT_ADD_UP = "blocks of the groups do not add up to the number of blocks";

    /**
     * Levenberg-Marquardt iteration reading the samples by groups.
     */
    private final BlockLevenbergMarquardtGroupSolver solver = new BlockLevenbergMarquardtGroupSolver();

    /**
     * Evaluator of functions.
     */
    private BlockLevenbergMarquardtGroupFunctionEvaluator evaluator;

    /**
     * Reader of the samples.
     */
    private BlockLevenbergMarquardtGroupReader reader;

    /**
     * Listener of the covariances of the blocks.
     */
    private BlockLevenbergMarquardtBlockCovarianceListener listener;

    /**
     * Block structure of the parameters.
     */
    private BlockLevenbergMarquardtSolver.BlockStructure structure;

    /**
     * Estimated parameters.
     */
    private double[] a;

    /**
     * Covariance of the common parameters of the last successful fit.
     */
    private Matrix commonCovar;

    /**
     * Number of samples of the last fit.
     */
    private int numberOfSamples;

    /**
     * Constructor.
     */
    public BlockLevenbergMarquardtGroupFitter() {
        super();
    }

    /**
     * Constructor.
     *
     * @param evaluator  evaluator of the function being fitted.
     * @param reader     reader of the samples.
     * @param numCommon  number of common parameters.
     * @param blockSizes number of parameters of each block.
     * @throws IllegalArgumentException if the block structure is not valid.
     */
    public BlockLevenbergMarquardtGroupFitter(final BlockLevenbergMarquardtGroupFunctionEvaluator evaluator,
                                              final BlockLevenbergMarquardtGroupReader reader, final int numCommon,
                                              final int[] blockSizes) {
        super();
        setFunctionEvaluator(evaluator);
        setGroupReader(reader);
        setBlocks(numCommon, blockSizes);
    }

    /**
     * Returns degrees of freedom of computed chi square value.
     * Degrees of freedom is equal to the number of sampled data minus the
     * number of parameters estimated by the last fit. Parameters that were being held are not counted as estimated.
     * The number of samples is the one announced by the reader to the last fit. Until a fit is run, it is zero and all
     * parameters are counted.
     *
     * @return degrees of freedom of computed chi square value.
     */
    public int getChisqDegreesOfFreedom() {
        return numberOfSamples - solver.getFittedParameters();
    }

    /**
     * Gets chi square value computed during last fit: sum of the squared residuals weighted by the reciprocal of
     * their variances.
     *
     * @return chi square value.
     */
    public double getChisq() {
        return solver.getChisq();
    }

    /**
     * Gets reduced chi square value. This is equal to estimated chi square value divided by its degrees of
     * freedom. Ideally this value should be close to 1.0, indicating that fit is optimal.
     * A value larger than 1.0 indicates that fit is not good or noise has been underestimated, and a value smaller than
     * 1.0 indicates that there is overfitting or noise has been overestimated.
     *
     * @return reduced chi square value.
     */
    public double getReducedChisq() {
        return getChisq() / getChisqDegreesOfFreedom();
    }

    /**
     * Gets mean square error produced by estimated parameters respect to
     * provided sample data.
     *
     * @return mean square error.
     */
    public double getMse() {
        return solver.getMse();
    }

    /**
     * Gets a measure of quality of estimated fit as a value between 0.0 and 1.0.
     * The larger the quality value is, the better the fit that has been estimated.
     *
     * @return measure of quality of estimated fit.
     * @throws MaxIterationsExceededException if convergence of incomplete
     *                                        gamma function cannot be reached. This is rarely thrown and happens
     *                                        usually for numerically unstable input values.
     */
    public double getQ() throws MaxIterationsExceededException {
        return 1.0 - getP();
    }

    /**
     * Gets the probability of finding a smaller chi square value.
     * The smaller the found chi square value is, the better the fit of the estimated
     * parameters to the actual parameter.
     * Thus, the smaller the chance of finding a smaller chi square value, then the
     * better the estimated fit is.
     *
     * @return probability of finding a smaller chi square value (better fit), expressed
     * as a value between 0.0 and 1.0.
     * @throws MaxIterationsExceededException if convergence of incomplete
     *                                        gamma function cannot be reached. This is rarely thrown and happens
     *                                        usually for numerically unstable input values.
     */
    public double getP() throws MaxIterationsExceededException {
        return chisqProbability(getChisq(), getChisqDegreesOfFreedom());
    }
    /**
     * Returns tolerance to reach convergence.
     *
     * @return tolerance to reach convergence.
     */
    public double getTol() {
        return solver.getTol();
    }

    /**
     * Sets tolerance to reach convergence.
     *
     * @param tol tolerance to reach convergence.
     * @throws IllegalArgumentException if provided value is zero or negative.
     */
    public void setTol(final double tol) {
        solver.setTol(tol);
    }

    /**
     * Returns maximum number of iterations.
     *
     * @return maximum number of iterations.
     */
    public int getItmax() {
        return solver.getItmax();
    }

    /**
     * Sets maximum number of iterations.
     *
     * @param itmax maximum number of iterations.
     * @throws IllegalArgumentException if provided value is zero or negative.
     */
    public void setItmax(final int itmax) {
        solver.setItmax(itmax);
    }

    /**
     * Returns convergence parameter.
     *
     * @return convergence parameter.
     */
    public int getNdone() {
        return solver.getNdone();
    }

    /**
     * Sets convergence parameter.
     *
     * @param ndone convergence parameter.
     * @throws IllegalArgumentException if provided value is less than 1.
     */
    public void setNdone(final int ndone) {
        solver.setNdone(ndone);
    }

    /**
     * Gets the estimated parameters: the common ones first, followed by those of each block.
     *
     * @return parameters, or null if no function evaluator has been set.
     */
    public double[] getA() {
        return a;
    }

    /**
     * Gets covariance of the common parameters.
     *
     * @return covariance of the common parameters, or null if no result is available or the last fit was run with
     *     covariances disabled.
     */
    public Matrix getCommonCovar() {
        return resultAvailable ? commonCovar : null;
    }

    /**
     * Indicates whether the covariances are computed by {@link #fit()}. By default they are.
     *
     * @return true if covariances are computed, false otherwise.
     * @see #setCovarianceEnabled(boolean)
     */
    public boolean isCovarianceEnabled() {
        return solver.isCovarianceEnabled();
    }

    /**
     * Specifies whether the covariances are computed by {@link #fit()}. When they are disabled,
     * {@link #getCommonCovar()} returns null, the listener of the covariances of the blocks is not called, and
     * {@link #fit()} can finish successfully although some parameters are not determined by the samples (for instance,
     * those of a block having fewer samples than parameters), because the last solve without damping is not done.
     * The change applies to the next fit, so it does not modify the result of the previous one.
     *
     * @param newCovarianceEnabled true if covariances must be computed, false otherwise.
     */
    public void setCovarianceEnabled(final boolean newCovarianceEnabled) {
        solver.setCovarianceEnabled(newCovarianceEnabled);
    }

    /**
     * Indicates whether covariance must be adjusted or not.
     * When covariance adjustment is enabled, the covariances are scaled by the number of samples minus the
     * number of parameters plus one, which gives the same covariance as the adjustment of
     * {@link LevenbergMarquardtMultiDimensionFitter} when no parameter is held. By default, covariance is adjusted after
     * fitting finishes.
     *
     * @return true if covariance must be adjusted, false otherwise.
     */
    public boolean isCovarianceAdjusted() {
        return solver.isCovarianceAdjusted();
    }

    /**
     * Specifies whether covariance must be adjusted or not.
     *
     * @param newAdjustCovariance true if covariance must be adjusted, false otherwise.
     * @see #isCovarianceAdjusted()
     */
    public void setCovarianceAdjusted(final boolean newAdjustCovariance) {
        solver.setCovarianceAdjusted(newAdjustCovariance);
    }

    /**
     * Gets listener of the covariances of the blocks.
     *
     * @return listener of the covariances of the blocks, or null if there is none.
     */
    public BlockLevenbergMarquardtBlockCovarianceListener getBlockCovarianceListener() {
        return listener;
    }

    /**
     * Sets listener of the covariances of the blocks. Without a listener they are not computed.
     *
     * @param newListener listener of the covariances of the blocks, or null.
     */
    public void setBlockCovarianceListener(final BlockLevenbergMarquardtBlockCovarianceListener newListener) {
        listener = newListener;
    }

    /**
     * Returns evaluator of the function being fitted.
     *
     * @return function evaluator.
     */
    public BlockLevenbergMarquardtGroupFunctionEvaluator getFunctionEvaluator() {
        return evaluator;
    }

    /**
     * Sets evaluator of the function being fitted. The parameters are initialized with the ones created by the
     * evaluator, all of them are released, and any previous result is discarded.
     *
     * @param newEvaluator function evaluator.
     */
    public final void setFunctionEvaluator(final BlockLevenbergMarquardtGroupFunctionEvaluator newEvaluator) {
        evaluator = newEvaluator;
        discardResult();

        if (newEvaluator != null) {
            a = newEvaluator.createInitialParametersArray();
            solver.initializeParameters(a.length);
        }
    }

    /**
     * Gets reader of the samples.
     *
     * @return reader of the samples.
     */
    public BlockLevenbergMarquardtGroupReader getGroupReader() {
        return reader;
    }

    /**
     * Sets reader of the samples, and discards any previous result.
     *
     * @param newReader reader of the samples.
     */
    public final void setGroupReader(final BlockLevenbergMarquardtGroupReader newReader) {
        reader = newReader;
        numberOfSamples = 0;
        discardResult();
    }

    /**
     * Sets the block structure of the parameters, and discards any previous result. The array is copied.
     * The consistency with the groups and the number of parameters is checked by {@link #fit()}.
     *
     * @param numCommon  number of common parameters.
     * @param blockSizes number of parameters of each block.
     * @throws IllegalArgumentException if the number of common parameters is less than 1, there are no blocks, a block
     *                                  size is less than 1 or the array is null.
     */
    public final void setBlocks(final int numCommon, final int[] blockSizes) {
        structure = new BlockLevenbergMarquardtSolver.BlockStructure(numCommon, blockSizes, new int[0]);
        discardResult();
    }

    /**
     * Prevents parameter at position i to be modified during function fitting.
     *
     * @param i   position of parameter in {@link #getA()}.
     * @param val value to be set for parameter at position i.
     */
    public void hold(final int i, final double val) {
        solver.hold(i, a, val);
    }

    /**
     * Releases parameter at position i, so it can be modified again if needed.
     *
     * @param i position of parameter to be released.
     */
    public void free(final int i) {
        solver.free(i);
    }

    /**
     * Gets number of common parameters.
     *
     * @return number of common parameters, or zero if the block structure has not been set.
     */
    public int getNumberOfCommonParameters() {
        return structure != null ? structure.getNumberOfCommonParameters() : 0;
    }

    /**
     * Gets number of blocks.
     *
     * @return number of blocks, or zero if the block structure has not been set.
     */
    public int getNumberOfBlocks() {
        return structure != null ? structure.getNumberOfBlocks() : 0;
    }

    /**
     * Gets number of parameters of a block.
     *
     * @param block position of the block.
     * @return number of parameters of the block.
     * @throws IllegalArgumentException if the block is out of range.
     */
    public int getBlockSize(final int block) {
        return requireStructure(block).getBlockSize(block);
    }

    /**
     * Gets position in {@link #getA()} of the first parameter of a block.
     *
     * @param block position of the block.
     * @return position of its first parameter.
     * @throws IllegalArgumentException if the block is out of range.
     */
    public int getBlockOffset(final int block) {
        return requireStructure(block).getBlockOffset(block);
    }

    /**
     * Indicates whether provided instance has enough data to start the function fitting.
     *
     * @return true if the evaluator, the reader and the block structure have been provided.
     */
    @Override
    public boolean isReady() {
        return evaluator != null && reader != null && structure != null;
    }

    /**
     * Fits a function to the samples provided by the reader, so that its parameters can be estimated along with the
     * covariance of the common parameters and chi square value. If there is a listener of the covariances of the
     * blocks, it is called after the fit converges.
     *
     * @throws FittingException         if fitting fails: there are not more samples than parameters (held ones
     *                                  included), a group is not valid, a block or the reduced system is singular, the
     *                                  maximum number of iterations is reached, or the reader, the evaluator or the
     *                                  listener fail.
     * @throws NotReadyException        if enough input data has not yet been provided.
     * @throws IllegalArgumentException if the blocks of all groups do not add up to the number of blocks, or the number
     *                                  of parameters of the evaluator differs from the one of the block structure.
     * @throws ArithmeticException      if the number of samples of all groups overflows an integer.
     */
    @Override
    public void fit() throws FittingException, NotReadyException {
        prepareFit();
        commonCovar = null;

        final var firstBlocks = firstBlocks();
        if (structure.getNumberOfParameters() != a.length) {
            throw new IllegalArgumentException("number of parameters does not match the block structure");
        }

        var samples = 0;
        for (var group = 0; group < firstBlocks.length - 1; group++) {
            samples = Math.addExact(samples, reader.getNumberOfSamples(group));
        }
        numberOfSamples = samples;
        if (samples <= a.length) {
            throw new FittingException("too few samples: " + samples + " samples for " + a.length + " parameters");
        }

        commonCovar = solver.fit(evaluator, reader, structure, firstBlocks, samples, a, listener);
        resultAvailable = true;
    }

    /**
     * Discards the result of the last fit.
     */
    private void discardResult() {
        commonCovar = null;
        resultAvailable = false;
    }

    /**
     * Computes the first block of each group.
     *
     * @return first block of each group, followed by the number of blocks.
     * @throws IllegalArgumentException if the blocks of all groups do not add up to the number of blocks.
     */
    private int[] firstBlocks() {
        final var numGroups = reader.getNumberOfGroups();
        final var numBlocks = structure.getNumberOfBlocks();
        if (numGroups < 1 || numGroups > numBlocks) {
            throw new IllegalArgumentException("number of groups must be between 1 and the number of blocks");
        }

        final var firstBlocks = new int[numGroups + 1];
        for (var group = 0; group < numGroups; group++) {
            final var blocks = reader.getNumberOfBlocks(group);
            if (blocks < 1 || blocks > numBlocks - firstBlocks[group]) {
                throw new IllegalArgumentException(BLOCKS_DO_NOT_ADD_UP);
            }
            firstBlocks[group + 1] = firstBlocks[group] + blocks;
        }
        if (firstBlocks[numGroups] != numBlocks) {
            throw new IllegalArgumentException(BLOCKS_DO_NOT_ADD_UP);
        }
        return firstBlocks;
    }

    /**
     * Gets the block structure, which must contain the requested block.
     *
     * @param block position of the block.
     * @return block structure.
     * @throws IllegalArgumentException if the block structure has not been set, so that any block is out of range.
     */
    private BlockLevenbergMarquardtSolver.BlockStructure requireStructure(final int block) {
        if (structure == null) {
            throw new IllegalArgumentException("block out of range: " + block);
        }
        return structure;
    }
}
