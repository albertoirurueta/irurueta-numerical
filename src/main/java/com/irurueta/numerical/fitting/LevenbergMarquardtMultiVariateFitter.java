/*
 * Copyright (C) 2015 Alberto Irurueta Carro (alberto@irurueta.com)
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
import com.irurueta.statistics.ChiSqDist;
import com.irurueta.statistics.MaxIterationsExceededException;

/**
 * Fits provided data (x, y) to a generic non-linear function using
 * Levenberg-Marquardt iterative algorithm.
 * This class is based on the implementation available at Numerical Recipes 3rd
 * Ed, page 801.
 */
public class LevenbergMarquardtMultiVariateFitter extends MultiVariateFitter {

    /**
     * Default convergence parameter. Number of times that tolerance is assumed
     * to be reached to consider that algorithm has finished iterating.
     */
    public static final int DEFAULT_NDONE = LevenbergMarquardtSolver.DEFAULT_NDONE;

    /**
     * Default maximum number of iterations.
     */
    public static final int DEFAULT_ITMAX = LevenbergMarquardtSolver.DEFAULT_ITMAX;

    /**
     * Default tolerance to reach convergence.
     */
    public static final double DEFAULT_TOL = LevenbergMarquardtSolver.DEFAULT_TOL;

    /**
     * Indicates whether covariance must be adjusted or not after fitting is finished.
     */
    public static final boolean DEFAULT_ADJUST_COVARIANCE = LevenbergMarquardtSolver.DEFAULT_ADJUST_COVARIANCE;

    /**
     * Jacobian of function at a given point.
     */
    private Matrix jacobian;

    /**
     * Levenberg-Marquardt iteration shared with other fitters.
     */
    private final LevenbergMarquardtSolver solver = new LevenbergMarquardtSolver();

    /**
     * Evaluator of functions.
     */
    private LevenbergMarquardtMultiVariateFunctionEvaluator evaluator;

    /**
     * An input point to be evaluated.
     */
    private double[] xRow;

    /**
     * Results of function evaluations.
     */
    private double[] ymod;

    /**
     * Constructor.
     */
    public LevenbergMarquardtMultiVariateFitter() {
        super();
    }

    /**
     * Constructor.
     *
     * @param x   input points x where multivariate function f(x1, x2, ...) is
     *            evaluated.
     * @param y   result of evaluation of linear single dimensional function f(x)
     *            at provided multidimensional x points.
     * @param sig standard deviations of each pair of points (x, y).
     * @throws IllegalArgumentException if provided number of rows and arrays
     *                                  don't have the same length.
     */
    public LevenbergMarquardtMultiVariateFitter(final Matrix x, final Matrix y, final double[] sig) {
        super(x, y, sig);
    }

    /**
     * Constructor.
     *
     * @param x   input points x where multivariate function f(x1, x2, ...) is
     *            evaluated.
     * @param y   result of evaluation of linear single dimensional function f(x)
     *            at provided multidimensional x points.
     * @param sig standard deviation of all pair of points assuming that
     *            standard deviations are constant.
     * @throws IllegalArgumentException if provided number of rows and arrays
     *                                  don't have the same length.
     */
    public LevenbergMarquardtMultiVariateFitter(final Matrix x, final Matrix y, final double sig) {
        super(x, y, sig);
    }

    /**
     * Constructor.
     *
     * @param evaluator evaluator to evaluate function at provided point and
     *                  obtain the evaluation of function basis at such point.
     * @throws FittingException if evaluation fails.
     */
    public LevenbergMarquardtMultiVariateFitter(
            final LevenbergMarquardtMultiVariateFunctionEvaluator evaluator) throws FittingException {
        this();
        setFunctionEvaluator(evaluator);
    }

    /**
     * Constructor.
     *
     * @param evaluator evaluator to evaluate multivariate function at provided
     *                  point and obtain the evaluation of function basis at such point.
     * @param x         input points x where multivariate function f(x1, x2, ...) is
     *                  evaluated.
     * @param y         result of evaluation of linear single dimensional function f(x)
     *                  at provided multidimensional x points.
     * @param sig       standard deviations of each pair of points (x, y).
     * @throws IllegalArgumentException if provided number of rows and arrays
     *                                  don't have the same length.
     * @throws FittingException         if evaluation fails.
     */
    public LevenbergMarquardtMultiVariateFitter(
            final LevenbergMarquardtMultiVariateFunctionEvaluator evaluator, final Matrix x, final Matrix y,
            final double[] sig) throws FittingException {
        this(x, y, sig);
        setFunctionEvaluator(evaluator);
    }

    /**
     * Constructor.
     *
     * @param evaluator evaluator to evaluate multivariate function at provided
     *                  point and obtain the evaluation of function basis at such point.
     * @param x         input points x where multivariate function f(x1, x2, ...) is
     *                  evaluated.
     * @param y         result of evaluation of linear single dimensional function f(x)
     *                  at provided multidimensional x points.
     * @param sig       standard deviation of all pair of points assuming that
     *                  standard deviations are constant.
     * @throws IllegalArgumentException if provided number of rows and arrays
     *                                  don't have the same length.
     * @throws FittingException         if evaluation fails.
     */
    public LevenbergMarquardtMultiVariateFitter(
            final LevenbergMarquardtMultiVariateFunctionEvaluator evaluator, final Matrix x, final Matrix y,
            final double sig) throws FittingException {
        this(x, y, sig);
        setFunctionEvaluator(evaluator);
    }

    /**
     * Returns function evaluator to evaluate function at a given point and
     * obtain function jacobian respect to each provided parameter.
     *
     * @return function evaluator.
     */
    public LevenbergMarquardtMultiVariateFunctionEvaluator getFunctionEvaluator() {
        return evaluator;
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
     * Sets function evaluator to evaluate function at a given point and obtain
     * function jacobian respect to each provided parameter.
     *
     * @param newEvaluator function evaluator.
     * @throws FittingException if evaluation fails.
     */
    public final void setFunctionEvaluator(
            final LevenbergMarquardtMultiVariateFunctionEvaluator newEvaluator) throws FittingException {
        internalSetFunctionEvaluator(newEvaluator);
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
     * Returns curvature matrix.
     *
     * @return curvature matrix.
     */
    public Matrix getAlpha() {
        return solver.getAlpha();
    }

    /**
     * Indicates whether provided instance has enough data to start the function
     * fitting.
     *
     * @return true if this instance is ready to start the function fitting,
     * false otherwise.
     */
    @Override
    public boolean isReady() {
        return evaluator != null && x != null && y != null && x.getRows() == y.getRows()
                && x.getColumns() == evaluator.getNumberOfDimensions()
                && y.getColumns() == evaluator.getNumberOfVariables();
    }

    /**
     * Returns degrees of freedom of computed chi square value.
     * Degrees of freedom is equal to the number of sampled data minus the
     * number of estimated parameters.
     *
     * @return degrees of freedom of computed chi square value.
     */
    public int getChisqDegreesOfFreedom() {
        return ndat - solver.getMa();
    }

    /**
     * Gets reduced chi square value. This is equal to estimated chi square value divided by its degrees of
     * freedom. Ideally this value should be close to 1.0, indicating that fit is optimal.
     * A value larger than 1.0 indicates that fit is not good or noise has been underestimated, and a value smaller than
     * 1.0 indicates that there is overfitting or noise has been overestimated.
     *
     * @return chi square value.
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
        final var chisqDegreesOfFreedom = getChisqDegreesOfFreedom();
        if (chisqDegreesOfFreedom <= 0) {
            return 1.0;
        }
        return ChiSqDist.cdf(getChisq(), chisqDegreesOfFreedom);
    }

    // CPD-OFF: accessors intentionally mirror the sibling fitters (Numerical Recipes port)
    /**
     * Indicates whether covariance must be adjusted or not.
     * When covariance adjustment is enabled, then covariance is recomputed taking
     * into account input samples, input standard deviations of the samples and
     * jacobians of the model function overestimated parameters using the following
     * expression: Cov = (J'*W*J)^-1 where:
     * Cov is the covariance of estimated parameters
     * J is a matrix containing the Jacobians of the function overestimated parameters
     * for each input parameter x. Each row of J matrix contains an evaluation of
     * the model function Jacobian for i-th input parameter x. Each column of J matrix
     * contains the partial derivative of model function over j-th estimated parameter.
     * W is the inverse of input variances. It's a diagonal matrix containing the
     * reciprocal of the input variances (squared input standard deviations). That is:
     * W = diag(w) where k element of w is wk = 1 / sigmak^2, which corresponds to
     * the k-th standard deviation of input sample k.
     * By default, covariance is adjusted after fitting finishes.
     * <a href="http://people.duke.edu/~hpgavin/ce281/lm.pdf">http://people.duke.edu/~hpgavin/ce281/lm.pdf</a>
     * <a href="https://www8.cs.umu.se/kurser/5DA001/HT07/lectures/lsq-handouts.pdf">https://www8.cs.umu.se/kurser/5DA001/HT07/lectures/lsq-handouts.pdf</a>
     * Numerical Recipes 3rd Ed, page 812
     *
     * @return true if covariance must be adjusted, false otherwise.
     */
    public boolean isCovarianceAdjusted() {
        return solver.isCovarianceAdjusted();
    }

    /**
     * Specifies whether covariance must be adjusted or not.
     * When covariance adjustment is enabled, then covariance is recomputed taking
     * into account input samples, input standard deviations of the samples and
     * jacobians of the model function overestimated parameters using the following
     * expression: Cov = (J'*W*J)^-1 where:
     * Cov is the covariance of estimated parameters
     * J is a matrix containing the Jacobians of the function overestimated parameters
     * for each input parameter x. Each row of J matrix contains an evaluation of
     * the model function Jacobian for i-th input parameter x. Each column of J matrix
     * contains the partial derivative of model function over j-th estimated parameter.
     * W is the inverse of input variances. It's a diagonal matrix containing the
     * reciprocal of the input variances (squared input standard deviations). That is:
     * W = diag(w) where k element of w is wk = 1 / sigmak^2, which corresponds to
     * the k-th standard deviation of input sample k.
     * By default, covariance is adjusted after fitting finishes.
     *
     * @param newAdjustCovariance true if covariance must be adjusted, false otherwise.
     */
    public void setCovarianceAdjusted(final boolean newAdjustCovariance) {
        solver.setCovarianceAdjusted(newAdjustCovariance);
    }

    /**
     * Prevents parameter at position i of linear combination of basis functions
     * to be modified during function fitting.
     *
     * @param i   position of parameter to be retained.
     * @param val value to be set for parameter at position i.
     */
    public void hold(final int i, final double val) {
        solver.hold(i);
        a[i] = val;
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
     * Fits a function to provided data so that parameters associated to that
     * function can be estimated along with their covariance matrix and chi
     * square value.
     * If chi square value is close to 1, the fit is usually good.
     * If it is much larger, then error cannot be properly fitted.
     * If it is close to zero, then the model over-fits the error.
     * Methods {@link #getP()} and {@link #getQ()} can also be used to determine
     * the quality of the fit.
     *
     * @throws FittingException  if fitting fails.
     * @throws NotReadyException if enough input data has not yet been provided.
     */
    @Override
    public void fit() throws FittingException, NotReadyException {
        if (!isReady()) {
            throw new NotReadyException();
        }

        resultAvailable = false;
        try {
            covar = solver.fit(new FunctionModel(), a, covar, sig, ndat);
            resultAvailable = true;
        } finally {
            chisq = solver.getChisq();
        }
    }
    // CPD-ON

    /**
     * Internal method to set function evaluator to evaluate function at a given
     * point and obtain function jacobian respect to each provided parameter.
     *
     * @param newEvaluator function evaluator.
     * @throws FittingException if evaluation fails.
     */
    private void internalSetFunctionEvaluator(final LevenbergMarquardtMultiVariateFunctionEvaluator newEvaluator)
            throws FittingException {

        evaluator = newEvaluator;

        if (newEvaluator != null) {
            a = newEvaluator.createInitialParametersArray();
            covar = solver.setNumberOfParameters(a.length);
        }
    }

    /**
     * Evaluates the function being fitted at each sample.
     */
    private final class FunctionModel implements LevenbergMarquardtSolver.Model {

        /**
         * Number of variables of the function.
         */
        private final int nVars = evaluator.getNumberOfVariables();

        /**
         * Transposed jacobian used to compute the information matrix.
         */
        private Matrix jacobianTrans;

        /**
         * Gets number of output values of the function.
         *
         * @return number of outputs.
         */
        @Override
        public int getNumberOfOutputs() {
            return nVars;
        }

        /**
         * Evaluates the function at i-th sample.
         *
         * @param i      sample position.
         * @param params parameters of the function.
         * @throws AlgebraException    if there are numerical instabilities.
         * @throws EvaluationException if function evaluation fails.
         */
        @Override
        public void evaluate(final int i, final double[] params) throws AlgebraException, EvaluationException {
            if (jacobian == null) {
                jacobian = new Matrix(nVars, solver.getMa());
            }
            if (xRow == null) {
                xRow = new double[x.getColumns()];
            }
            if (ymod == null) {
                ymod = new double[nVars];
            }

            x.getSubmatrixAsArray(i, 0, i, x.getColumns() - 1, xRow);
            evaluator.evaluate(i, xRow, ymod, params, jacobian);
        }

        /**
         * Gets residual of last evaluated sample.
         *
         * @param i      sample position.
         * @param output output position.
         * @return residual.
         */
        @Override
        public double getResidual(final int i, final int output) {
            return y.getElementAt(i, output) - ymod[output];
        }

        /**
         * Gets derivative of last evaluated sample respect to a parameter.
         *
         * @param output    output position.
         * @param parameter parameter position.
         * @return derivative.
         */
        @Override
        public double getDerivative(final int output, final int parameter) {
            return jacobian.getElementAt(output, parameter);
        }

        /**
         * Computes the information matrix contribution of a sample.
         *
         * @param i      sample position.
         * @param params parameters of the function.
         * @param result matrix where result is stored.
         * @throws AlgebraException    if there are numerical instabilities.
         * @throws EvaluationException if function evaluation fails.
         */
        @Override
        public void computeInformation(final int i, final double[] params, final Matrix result)
                throws AlgebraException, EvaluationException {
            evaluate(i, params);

            if (jacobianTrans == null) {
                jacobianTrans = new Matrix(solver.getMa(), nVars);
            }
            jacobian.transpose(jacobianTrans);
            jacobianTrans.multiply(jacobian, result);
        }
    }
}
