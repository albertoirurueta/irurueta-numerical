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
 * Fits provided data (x, y) to a non-linear function y = f(x) of several variables using the
 * Levenberg-Marquardt iterative algorithm, for problems whose parameters are split into a set of common parameters,
 * shared by all samples, and a number of independent blocks, where each sample depends on the common parameters and
 * on the parameters of a single block (for instance several surfaces sharing some of their parameters).
 * <p>
 * The blocks are eliminated with the Schur complement, so that the time per iteration and the memory grow linearly
 * with the number of blocks and samples. The solution is the same as the one of
 * {@link LevenbergMarquardtMultiDimensionFitter}. Parameters are stored in {@link #getA()} with the common parameters
 * first, followed by the parameters of each block in order.
 * <p>
 * The reduced system of the common parameters is dense, and covariances between two different blocks are not computed.
 * Held parameters have zero covariance, also when the covariance is adjusted.
 * <p>
 * There must be more samples (rows of x, which is the length of y) than parameters, held ones included.
 */
public class BlockLevenbergMarquardtMultiDimensionFitter extends MultiDimensionFitter {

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
     * State and operations shared with the other block fitters.
     */
    private final BlockLevenbergMarquardtSupport support = new BlockLevenbergMarquardtSupport();

    /**
     * Levenberg-Marquardt iteration exploiting the block structure.
     */
    private final BlockLevenbergMarquardtSolver solver = support.getSolver();

    /**
     * Evaluator of functions.
     */
    private BlockLevenbergMarquardtMultiDimensionFunctionEvaluator evaluator;

    /**
     * Constructor.
     */
    public BlockLevenbergMarquardtMultiDimensionFitter() {
        super();
    }

    /**
     * Constructor.
     *
     * @param evaluator    evaluator of the function being fitted.
     * @param x            input points where the function is evaluated, one per row.
     * @param y            measured values of the function, one per sample.
     * @param sig          standard deviations of each sample.
     * @param numCommon    number of common parameters.
     * @param blockSizes   number of parameters of each block.
     * @param sampleBlocks block of each sample.
     * @throws IllegalArgumentException if the sizes of x, y and sig are not consistent, or if the block structure is
     *                                  not valid.
     */
    public BlockLevenbergMarquardtMultiDimensionFitter(
            final BlockLevenbergMarquardtMultiDimensionFunctionEvaluator evaluator, final Matrix x, final double[] y,
            final double[] sig, final int numCommon, final int[] blockSizes, final int[] sampleBlocks) {
        super(x, y, sig);
        setFunctionEvaluator(evaluator);
        setBlocks(numCommon, blockSizes, sampleBlocks);
    }

    /**
     * Constructor.
     *
     * @param evaluator    evaluator of the function being fitted.
     * @param x            input points where the function is evaluated, one per row.
     * @param y            measured values of the function, one per sample.
     * @param sig          standard deviation of all samples, assuming that it is constant.
     * @param numCommon    number of common parameters.
     * @param blockSizes   number of parameters of each block.
     * @param sampleBlocks block of each sample.
     * @throws IllegalArgumentException if the sizes of x, y and sig are not consistent, or if the block structure is
     *                                  not valid.
     */
    public BlockLevenbergMarquardtMultiDimensionFitter(
            final BlockLevenbergMarquardtMultiDimensionFunctionEvaluator evaluator, final Matrix x, final double[] y,
            final double sig, final int numCommon, final int[] blockSizes, final int[] sampleBlocks) {
        super(x, y, sig);
        setFunctionEvaluator(evaluator);
        setBlocks(numCommon, blockSizes, sampleBlocks);
    }

    /**
     * Returns function evaluator to evaluate function at a given point and
     * obtain function derivatives respect to the common and block parameters.
     *
     * @return function evaluator.
     */
    public BlockLevenbergMarquardtMultiDimensionFunctionEvaluator getFunctionEvaluator() {
        return evaluator;
    }

    /**
     * Sets function evaluator to evaluate function at a given point and obtain
     * function derivatives. The parameters are initialized with the ones created
     * by the evaluator, all of them are released, and any previous result
     * is discarded.
     *
     * @param newEvaluator function evaluator.
     */
    public final void setFunctionEvaluator(final BlockLevenbergMarquardtMultiDimensionFunctionEvaluator newEvaluator) {
        evaluator = newEvaluator;
        support.discardCovariance();
        resultAvailable = false;

        if (newEvaluator != null) {
            a = newEvaluator.createInitialParametersArray();
            solver.initializeParameters(a.length);
        }
    }

    /**
     * Gets covariance of the common parameters.
     *
     * @return covariance of the common parameters, or null if no result is available or the last fit was run with
     *     covariances disabled.
     */
    public Matrix getCommonCovar() {
        return support.getCommonCovar(resultAvailable);
    }

    /**
     * Gets covariance of the parameters of a block.
     *
     * @param block position of the block.
     * @return covariance of the parameters of the block (size x size), or null if no result is available or the last
     *     fit was run with covariances disabled.
     * @throws IllegalArgumentException if the block is out of range.
     */
    public Matrix getBlockCovar(final int block) {
        return support.getBlockCovar(block, resultAvailable);
    }

    /**
     * Gets covariance between the parameters of a block and the common parameters.
     *
     * @param block position of the block.
     * @return covariance having a row for each parameter of the block and a column for each common parameter, or null
     *     if no result is available or the last fit was run with covariances disabled.
     * @throws IllegalArgumentException if the block is out of range.
     */
    public Matrix getBlockCommonCovar(final int block) {
        return support.getBlockCommonCovar(block, resultAvailable);
    }

    /**
     * Always returns null. The covariance of all parameters is never computed, because its size grows with the square
     * of the number of blocks. Use {@link #getCommonCovar()}, {@link #getBlockCovar(int)} and
     * {@link #getBlockCommonCovar(int)} instead.
     *
     * @return null.
     */
    @Override
    public Matrix getCovar() {
        return null;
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
     * {@link #getCommonCovar()}, {@link #getBlockCovar(int)} and {@link #getBlockCommonCovar(int)} return null, and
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
     * Sets the block structure of the problem, and discards any previous result. The arrays are copied.
     * The consistency with the number of samples and parameters is checked by {@link #fit()}.
     *
     * @param numCommon    number of common parameters.
     * @param blockSizes   number of parameters of each block.
     * @param sampleBlocks block of each sample, one element per sample.
     * @throws IllegalArgumentException if the number of common parameters is less than 1, there are no blocks, a block
     *                                  size is less than 1, a sample block is out of range or an array is null.
     */
    public final void setBlocks(final int numCommon, final int[] blockSizes, final int[] sampleBlocks) {
        support.setBlocks(numCommon, blockSizes, sampleBlocks);
        resultAvailable = false;
    }

    /**
     * Gets number of common parameters.
     *
     * @return number of common parameters, or zero if the block structure has not been set.
     */
    public int getNumberOfCommonParameters() {
        return support.getNumberOfCommonParameters();
    }

    /**
     * Gets number of blocks.
     *
     * @return number of blocks, or zero if the block structure has not been set.
     */
    public int getNumberOfBlocks() {
        return support.getNumberOfBlocks();
    }

    /**
     * Gets number of parameters of a block.
     *
     * @param block position of the block.
     * @return number of parameters of the block.
     * @throws IllegalArgumentException if the block is out of range.
     */
    public int getBlockSize(final int block) {
        return support.getBlockSize(block);
    }

    /**
     * Gets position in {@link #getA()} of the first parameter of a block.
     *
     * @param block position of the block.
     * @return position of its first parameter.
     * @throws IllegalArgumentException if the block is out of range.
     */
    public int getBlockOffset(final int block) {
        return support.getBlockOffset(block);
    }

    /**
     * Indicates whether provided instance has enough data to start the function
     * fitting.
     *
     * @return true if the evaluator, the input data and the block structure have been provided and
     * dimensions are consistent with the evaluator.
     */
    @Override
    public boolean isReady() {
        return evaluator != null && support.hasStructure() && x != null && y != null
                && x.getColumns() == evaluator.getNumberOfDimensions();
    }

    /**
     * Fits a function to provided data so that parameters associated to that
     * function can be estimated along with their covariance blocks and chi
     * square value.
     *
     * @throws FittingException         if fitting fails: there are not more samples than parameters (held ones
     *                                  included), a block or the reduced system is singular, the maximum number of
     *                                  iterations is reached or the evaluator fails.
     * @throws NotReadyException        if enough input data has not yet been provided.
     * @throws IllegalArgumentException if the number of sample blocks differs from the number of samples, or the number
     *                                  of parameters of the evaluator differs from the one of the block structure.
     */
    @Override
    public void fit() throws FittingException, NotReadyException {
        prepareFit();
        final var point = new double[x.getColumns()];
        final var model = new BlockLevenbergMarquardtScalarModel(y,
                (i, block, commonParams, blockParams, commonDerivatives, blockDerivatives) -> {
                    x.getSubmatrixAsArray(i, 0, i, point.length - 1, point);
                    return evaluator.evaluate(i, block, point, commonParams, blockParams, commonDerivatives,
                            blockDerivatives);
                });

        // the statistics of the solver only change when it runs, so they are also valid if the checks fail
        try {
            support.fit(model, sig, a);
            resultAvailable = true;
        } finally {
            chisq = solver.getChisq();
        }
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
     * Indicates whether covariance must be adjusted or not.
     * When covariance adjustment is enabled, the covariance blocks are scaled by the number of samples minus the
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
     * Prevents parameter at position i to be modified during function fitting.
     *
     * @param i   position of parameter in {@link #getA()}.
     * @param val value to be set for parameter at position i.
     */
    public void hold(final int i, final double val) {
        solver.hold(i, a, val);
    }

    /**
     * Releases parameter at position i of linear combination of basis functions,
     * so it can be modified again if needed.
     *
     * @param i position of parameter to be released.
     */
    public void free(final int i) {
        solver.free(i);
    }

    /**
     * Returns degrees of freedom of computed chi square value.
     * Degrees of freedom is equal to the number of sampled data minus the
     * number of parameters estimated by the last fit. Parameters that were being held are not counted as estimated.
     * Until a fit is run, all parameters are counted.
     *
     * @return degrees of freedom of computed chi square value.
     */
    public int getChisqDegreesOfFreedom() {
        return ndat - solver.getFittedParameters();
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
}
