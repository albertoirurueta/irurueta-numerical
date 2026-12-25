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
import java.util.Arrays;

/**
 * Levenberg-Marquardt iteration loop shared by the solvers of this package.
 * This class holds the configuration of the algorithm, the parameters being held, the chi square and mean square error
 * statistics and the loop itself (damping, convergence and acceptance of trial solutions). Subclasses provide the
 * linear algebra: they accumulate and solve the normal equations using whatever storage suits their problem.
 * <p>
 * Subclasses keep two sets of normal equations: the current ones, belonging to the best parameters found so far, and
 * the trial ones, belonging to the last evaluated parameters.
 * This class is based on the implementation available at Numerical Recipes 3rd Ed, page 801.
 */
abstract class BaseLevenbergMarquardtSolver {

    /**
     * Default convergence parameter. Number of times that tolerance is assumed
     * to be reached to consider that algorithm has finished iterating.
     */
    static final int DEFAULT_NDONE = 4;

    /**
     * Default maximum number of iterations.
     */
    static final int DEFAULT_ITMAX = 5000;

    /**
     * Default tolerance to reach convergence.
     */
    static final double DEFAULT_TOL = 1e-3;

    /**
     * Indicates whether covariance must be adjusted or not after fitting is finished.
     */
    static final boolean DEFAULT_ADJUST_COVARIANCE = true;

    /**
     * Indicates whether the covariances are computed after fitting is finished.
     */
    static final boolean DEFAULT_COVARIANCE_ENABLED = true;

    /**
     * Convergence parameter.
     */
    private int ndone = DEFAULT_NDONE;

    /**
     * Maximum number of iterations.
     */
    private int itmax = DEFAULT_ITMAX;

    /**
     * Tolerance to reach convergence.
     */
    private double tol = DEFAULT_TOL;

    /**
     * Number of function parameters to be estimated.
     */
    private int ma;

    /**
     * Determines which parameters can be modified during estimation (if true)
     * and which ones are locked (if false).
     */
    private boolean[] ia;

    /**
     * Number of parameters estimated by the last fit, which are the ones that were not being held. Until a fit is
     * run, it is the number of all parameters.
     */
    private int fittedParameters;

    /**
     * Mean square error.
     */
    private double mse;

    /**
     * Chi square value: sum of the squared residuals weighted by the reciprocal of their variances.
     */
    private double chisq;

    /**
     * Chi square value where each term is divided by the degrees of freedom. This is the value compared by the
     * iteration loop to accept trial solutions and to detect convergence.
     */
    private double normalizedChisq;

    /**
     * Indicates whether covariance must be adjusted or not after fitting finishes.
     */
    private boolean adjustCovariance = DEFAULT_ADJUST_COVARIANCE;

    /**
     * Indicates whether the covariances are computed after fitting finishes, which requires a last solve without
     * damping.
     */
    private boolean covarianceEnabled = DEFAULT_COVARIANCE_ENABLED;

    /**
     * Gets convergence parameter.
     *
     * @return convergence parameter.
     */
    int getNdone() {
        return ndone;
    }

    /**
     * Sets convergence parameter.
     *
     * @param ndone convergence parameter.
     * @throws IllegalArgumentException if provided value is less than 1.
     */
    void setNdone(final int ndone) {
        if (ndone < 1) {
            throw new IllegalArgumentException();
        }
        this.ndone = ndone;
    }

    /**
     * Gets maximum number of iterations.
     *
     * @return maximum number of iterations.
     */
    int getItmax() {
        return itmax;
    }

    /**
     * Sets maximum number of iterations.
     *
     * @param itmax maximum number of iterations.
     * @throws IllegalArgumentException if provided value is zero or negative.
     */
    void setItmax(final int itmax) {
        if (itmax <= 0) {
            throw new IllegalArgumentException();
        }
        this.itmax = itmax;
    }

    /**
     * Gets tolerance to reach convergence.
     *
     * @return tolerance to reach convergence.
     */
    double getTol() {
        return tol;
    }

    /**
     * Sets tolerance to reach convergence.
     *
     * @param tol tolerance to reach convergence.
     * @throws IllegalArgumentException if provided value is zero or negative.
     */
    void setTol(final double tol) {
        if (tol <= 0.0) {
            throw new IllegalArgumentException();
        }
        this.tol = tol;
    }

    /**
     * Gets number of function parameters to be estimated.
     *
     * @return number of function parameters.
     */
    int getMa() {
        return ma;
    }

    /**
     * Gets number of parameters estimated by the last fit. Held parameters are not counted, and holding or releasing
     * parameters has no effect until another fit is run, so this always matches the current chi square value.
     *
     * @return number of parameters that were not being held during the last fit, or number of all parameters if no fit
     *     has been run since they were initialized.
     */
    int getFittedParameters() {
        return fittedParameters;
    }

    /**
     * Gets mean square error.
     *
     * @return mean square error.
     */
    double getMse() {
        return mse;
    }

    /**
     * Gets chi square value computed during last fit, without dividing it by its degrees of freedom.
     *
     * @return chi square value.
     */
    double getChisq() {
        return chisq;
    }

    /**
     * Indicates whether covariance must be adjusted or not after fitting finishes.
     *
     * @return true if covariance must be adjusted, false otherwise.
     */
    boolean isCovarianceAdjusted() {
        return adjustCovariance;
    }

    /**
     * Specifies whether covariance must be adjusted or not after fitting finishes.
     *
     * @param newAdjustCovariance true if covariance must be adjusted, false otherwise.
     */
    void setCovarianceAdjusted(final boolean newAdjustCovariance) {
        adjustCovariance = newAdjustCovariance;
    }

    /**
     * Indicates whether the covariances are computed after fitting finishes.
     *
     * @return true if covariances are computed, false otherwise.
     */
    boolean isCovarianceEnabled() {
        return covarianceEnabled;
    }

    /**
     * Specifies whether the covariances are computed after fitting finishes.
     *
     * @param newCovarianceEnabled true if covariances must be computed, false otherwise.
     */
    void setCovarianceEnabled(final boolean newCovarianceEnabled) {
        covarianceEnabled = newCovarianceEnabled;
    }

    /**
     * Sets the number of parameters to be estimated. All parameters are free.
     *
     * @param numParams number of parameters to be estimated.
     */
    final void initializeParameters(final int numParams) {
        ma = numParams;
        fittedParameters = numParams;
        ia = new boolean[numParams];
        Arrays.fill(ia, true);
    }

    /**
     * Prevents parameter at position i to be modified during fitting.
     *
     * @param i position of parameter to be retained.
     */
    void hold(final int i) {
        ia[i] = false;
    }

    /**
     * Prevents parameter at position i to be modified during fitting and sets
     * its value.
     *
     * @param i      position of parameter to be retained.
     * @param params array of parameters where the value is set.
     * @param val    value to be set for parameter at position i.
     */
    void hold(final int i, final double[] params, final double val) {
        hold(i);
        params[i] = val;
    }

    /**
     * Releases parameter at position i, so it can be modified again if needed.
     *
     * @param i position of parameter to be released.
     */
    void free(final int i) {
        ia[i] = true;
    }

    /**
     * Indicates whether parameter at position i can be modified during fitting.
     *
     * @param i position of parameter.
     * @return true if parameter is free, false if it is being held.
     */
    final boolean isFree(final int i) {
        return ia[i];
    }

    /**
     * Runs the Levenberg-Marquardt iterations. When covariances are enabled and this method returns successfully, the
     * last call to {@link #solve(double, double[])} used a damping factor equal to zero, on the current normal
     * equations. When they are disabled, that last solve without damping is not done, and the method returns as soon as
     * convergence is detected.
     *
     * @param a initial parameters. On success they contain the estimated parameters.
     * @throws AlgebraException    if there are numerical instabilities.
     * @throws EvaluationException if function evaluation fails.
     * @throws FittingException    if fitting fails.
     */
    final void iterate(final double[] a) throws AlgebraException, EvaluationException, FittingException {
        var done = 0;
        var alamda = FittingConstants.INITIAL_LAMDA;
        final var atry = new double[ma];
        final var step = new double[ma];

        fittedParameters = 0;
        for (final var free : ia) {
            if (free) {
                fittedParameters++;
            }
        }

        // initialization
        accumulate(a);
        accept();
        System.arraycopy(a, 0, atry, 0, ma);

        var ochisq = chisq;
        var oNormalizedChisq = normalizedChisq;
        var omse = mse;
        for (var iter = 0; iter < itmax; iter++) {

            if (done == ndone) {
                if (!covarianceEnabled) {
                    // converged, and the last solve is only needed for the covariances
                    return;
                }
                // last pass. Use zero alamda
                alamda = 0.0;
            }

            solve(alamda, step);

            if (done == ndone) {
                // converged
                return;
            }

            // did the trial succeed?
            for (var l = 0; l < ma; l++) {
                if (ia[l]) {
                    atry[l] = a[l] + step[l];
                }
            }

            accumulate(atry);
            if (Math.abs(normalizedChisq - oNormalizedChisq) < Math.max(tol, tol * normalizedChisq)) {
                done++;
            }

            if (normalizedChisq < oNormalizedChisq) {
                // success, accept the new solution
                alamda *= FittingConstants.LAMDA_DECREASE_FACTOR;
                ochisq = chisq;
                oNormalizedChisq = normalizedChisq;
                omse = mse;
                accept();
                System.arraycopy(atry, 0, a, 0, ma);
            } else {
                // failure, increase alamda
                alamda *= FittingConstants.LAMDA_INCREASE_FACTOR;
                chisq = ochisq;
                normalizedChisq = oNormalizedChisq;
                mse = omse;
            }
        }

        // too many iterations
        throw new FittingException("too many iterations");
    }

    /**
     * Scales a covariance block and sets to zero the rows and columns of held parameters.
     *
     * @param matrix       covariance block, modified in place.
     * @param scale        scale factor.
     * @param rowOffset    position of the parameter of the first row.
     * @param columnOffset position of the parameter of the first column.
     */
    final void scaleAndClearHeld(final Matrix matrix, final double scale, final int rowOffset,
                                 final int columnOffset) {
        for (var j = 0; j < matrix.getRows(); j++) {
            for (var k = 0; k < matrix.getColumns(); k++) {
                final var free = isFree(rowOffset + j) && isFree(columnOffset + k);
                matrix.setElementAt(j, k, free ? scale * matrix.getElementAt(j, k) : 0.0);
            }
        }
    }

    /**
     * Resets chi square and mean square error before accumulating the residuals of all samples.
     */
    final void resetStatistics() {
        chisq = 0.0;
        normalizedChisq = 0.0;
        mse = 0.0;
    }

    /**
     * Adds the contribution of a residual to chi square and mean square error.
     *
     * @param dy               residual (measured value minus modelled value).
     * @param sig2i            reciprocal of the variance of the sample.
     * @param degreesOfFreedom number of samples minus number of parameters.
     */
    final void addResidual(final double dy, final double sig2i, final int degreesOfFreedom) {
        // add to mse
        mse += dy * dy / Math.abs(degreesOfFreedom);

        // and find chi square. The loop compares the normalized value, so its operations must not change
        normalizedChisq += dy * dy * sig2i / degreesOfFreedom;
        chisq += dy * dy * sig2i;
    }

    /**
     * Accumulates the trial normal equations at provided parameters, and sets chi square and mean square error using
     * {@link #resetStatistics()} and {@link #addResidual(double, double, int)}.
     * <p>
     * Implementations may complete the parameters whose increments {@link #solve(double, double[])} left at zero, by
     * writing their new values in the provided array before evaluating the function.
     *
     * @param params parameters of the model function. Implementations must not keep a reference to this array.
     * @throws AlgebraException    if there are numerical instabilities.
     * @throws EvaluationException if function evaluation fails.
     * @throws FittingException    if the data being fitted is not valid.
     */
    abstract void accumulate(double[] params) throws AlgebraException, EvaluationException, FittingException;

    /**
     * Makes the trial normal equations the current ones.
     */
    abstract void accept();

    /**
     * Solves the current normal equations, with their diagonal multiplied by one plus the damping factor. The current
     * equations must not be modified.
     *
     * @param lamda damping factor.
     * @param step  array of length {@link #getMa()} where the increments of free parameters are stored at their
     *              positions. Values at positions of held parameters are ignored.
     * @throws AlgebraException if there are numerical instabilities.
     * @throws FittingException if the equations cannot be solved.
     */
    abstract void solve(double lamda, double[] step) throws AlgebraException, FittingException;
}
