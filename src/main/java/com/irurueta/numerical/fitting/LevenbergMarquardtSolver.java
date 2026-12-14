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
import com.irurueta.algebra.GaussJordanElimination;
import com.irurueta.algebra.Matrix;
import com.irurueta.algebra.Utils;
import com.irurueta.numerical.EvaluationException;
import java.util.Arrays;

/**
 * Levenberg-Marquardt iteration shared by the Levenberg-Marquardt fitters of this package.
 * This class contains the dimension independent part of the algorithm (Gauss-Jordan solution of the linearized
 * system, covariance sorting, chi square, mean square error and covariance bookkeeping), whereas the evaluation
 * of the model function is provided by a {@link Model}.
 * This class is based on the implementation available at Numerical Recipes 3rd Ed, page 801.
 */
final class LevenbergMarquardtSolver {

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
     * Curvature matrix.
     */
    private Matrix alpha;

    /**
     * Number of parameters to be fitted.
     */
    private int mfit;

    /**
     * Mean square error.
     */
    private double mse;

    /**
     * Chi square value.
     */
    private double chisq;

    /**
     * Indicates whether covariance must be adjusted or not after fitting finishes.
     */
    private boolean adjustCovariance = DEFAULT_ADJUST_COVARIANCE;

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
     * Gets curvature matrix.
     *
     * @return curvature matrix.
     */
    Matrix getAlpha() {
        return alpha;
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
     * Gets mean square error.
     *
     * @return mean square error.
     */
    double getMse() {
        return mse;
    }

    /**
     * Gets chi square value computed during last fit.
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
     * Prepares internal buffers for the provided number of parameters. All parameters are free.
     *
     * @param numParams number of parameters to be estimated.
     * @return a new covariance matrix of the proper size.
     * @throws FittingException if matrices cannot be created.
     */
    Matrix setNumberOfParameters(final int numParams) throws FittingException {
        try {
            ma = numParams;
            alpha = new Matrix(numParams, numParams);
            ia = new boolean[numParams];
            Arrays.fill(ia, true);
            return new Matrix(numParams, numParams);
        } catch (final AlgebraException e) {
            throw new FittingException(e);
        }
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
     * Fits the model function to the data.
     *
     * @param model model function evaluator.
     * @param a     initial parameters. On success they contain the estimated parameters.
     * @param covar covariance matrix (ma x ma) used as working buffer.
     * @param sig   standard deviations of each sample.
     * @param ndat  number of samples.
     * @return covariance matrix of estimated parameters. It can be either the provided matrix or a new one if
     * covariance has been adjusted.
     * @throws FittingException if fitting fails or function evaluation fails.
     */
    Matrix fit(final Model model, final double[] a, final Matrix covar, final double[] sig, final int ndat)
            throws FittingException {
        try {
            return iterate(model, a, covar, sig, ndat);
        } catch (final AlgebraException | EvaluationException e) {
            throw new FittingException(e);
        }
    }

    /**
     * Runs the Levenberg-Marquardt iterations.
     *
     * @param model model function evaluator.
     * @param a     initial parameters. On success they contain the estimated parameters.
     * @param covar covariance matrix (ma x ma) used as working buffer.
     * @param sig   standard deviations of each sample.
     * @param ndat  number of samples.
     * @return covariance matrix of estimated parameters.
     * @throws AlgebraException    if there are numerical instabilities.
     * @throws EvaluationException if function evaluation fails.
     * @throws FittingException    if fitting fails.
     */
    private Matrix iterate(
            final Model model, final double[] a, final Matrix covar, final double[] sig, final int ndat)
            throws AlgebraException, EvaluationException, FittingException {
        int j;
        int k;
        int l;
        int iter;
        var done = 0;
        var alamda = FittingConstants.INITIAL_LAMDA;
        double ochisq;
        final var atry = new double[ma];
        final var beta = new double[ma];
        final var da = new double[ma];

        // number of parameters to be fitted
        mfit = 0;
        for (j = 0; j < ma; j++) {
            if (ia[j]) {
                mfit++;
            }
        }

        final var oneda = new Matrix(mfit, 1);
        final var temp = new Matrix(mfit, mfit);

        // initialization
        mrqcof(model, a, alpha, beta, sig, ndat);
        System.arraycopy(a, 0, atry, 0, ma);

        ochisq = chisq;
        for (iter = 0; iter < itmax; iter++) {

            if (done == ndone) {
                // last pass. Use zero alamda
                alamda = 0.0;
            }

            for (j = 0; j < mfit; j++) {
                // alter linearized fitting matrix, by augmenting diagonal
                // elements
                for (k = 0; k < mfit; k++) {
                    covar.setElementAt(j, k, alpha.getElementAt(j, k));
                }
                covar.setElementAt(j, j, alpha.getElementAt(j, j) * (1.0 + alamda));
                for (k = 0; k < mfit; k++) {
                    temp.setElementAt(j, k, covar.getElementAt(j, k));
                }
                oneda.setElementAt(j, 0, beta[j]);
            }

            // matrix solution
            GaussJordanElimination.process(temp, oneda);

            for (j = 0; j < mfit; j++) {
                for (k = 0; k < mfit; k++) {
                    covar.setElementAt(j, k, temp.getElementAt(j, k));
                }
                da[j] = oneda.getElementAt(j, 0);
            }

            if (done == ndone) {
                // Converged. Clean up and return
                covsrt(covar);
                covsrt(alpha);

                if (adjustCovariance) {
                    return adjustCovariance(model, a, sig, ndat);
                }
                return covar;
            }

            // did the trial succeed?
            for (j = 0, l = 0; l < ma; l++) {
                if (ia[l]) {
                    atry[l] = a[l] + da[j++];
                }
            }

            mrqcof(model, atry, covar, da, sig, ndat);
            if (Math.abs(chisq - ochisq) < Math.max(tol, tol * chisq)) {
                done++;
            }

            if (chisq < ochisq) {
                // success, accept the new solution
                alamda *= FittingConstants.LAMDA_DECREASE_FACTOR;
                ochisq = chisq;
                for (j = 0; j < mfit; j++) {
                    for (k = 0; k < mfit; k++) {
                        alpha.setElementAt(j, k, covar.getElementAt(j, k));
                    }
                    beta[j] = da[j];
                }
                System.arraycopy(atry, 0, a, 0, ma);
            } else {
                // failure, increase alamda
                alamda *= FittingConstants.LAMDA_INCREASE_FACTOR;
                chisq = ochisq;
            }
        }

        // too many iterations
        throw new FittingException("too many iterations");
    }

    /**
     * Adjusts covariance.
     * Covariance must be adjusted to produce more real results close to the scale
     * of problem, otherwise estimated covariance will just be a measure of
     * goodness similar to chi square value because it will be the inverse of
     * the curvature matrix, which is just a solution of the covariance up to scale.
     * <p>
     * Covariance is adjusted taking into account input samples, input standard
     * deviations of the samples and jacobians of the model function overestimated
     * parameters using the following expression: Cov = (J'*W*J)^-1 where:
     * Cov is the covariance of estimated parameters
     * J is a matrix containing the Jacobians of the function overestimated parameters.
     * W is the inverse of input variances. It's a diagonal matrix containing the
     * reciprocal of the input variances (squared input standard deviations).
     *
     * @param model model function evaluator.
     * @param a     estimated parameters.
     * @param sig   standard deviations of each sample.
     * @param ndat  number of samples.
     * @return adjusted covariance.
     * @throws AlgebraException    if there are numerical instabilities.
     * @throws EvaluationException if function evaluation fails.
     */
    private Matrix adjustCovariance(final Model model, final double[] a, final double[] sig, final int ndat)
            throws AlgebraException, EvaluationException {

        final var invCov = new Matrix(a.length, a.length);
        final var tmpInvCov = new Matrix(a.length, a.length);
        final var chiSqrDegreesOfFreedom = ndat - ma;
        for (var i = 0; i < ndat; i++) {
            model.computeInformation(i, a, tmpInvCov);

            final var w = 1.0 / ((chiSqrDegreesOfFreedom + 1) * sig[i] * sig[i]);
            tmpInvCov.multiplyByScalar(w);
            invCov.add(tmpInvCov);
        }

        return Utils.inverse(invCov);
    }

    /**
     * Used by {@link #fit} to evaluate the linearized fitting matrix alpha, and
     * vector beta to calculate chi square.
     *
     * @param model    model function evaluator.
     * @param a        estimated parameters so far.
     * @param newAlpha curvature (i.e. fitting) matrix.
     * @param beta     array where derivative increments for each parameter are
     *                 stored.
     * @param sig      standard deviations of each sample.
     * @param ndat     number of samples.
     * @throws AlgebraException    if there are numerical instabilities.
     * @throws EvaluationException if function evaluation fails.
     */
    private void mrqcof(
            final Model model, final double[] a, final Matrix newAlpha, final double[] beta, final double[] sig,
            final int ndat) throws AlgebraException, EvaluationException {

        int j;
        int k;
        int l;
        int m;
        double wt;
        double sig2i;
        double dy;
        final var nOutputs = model.getNumberOfOutputs();

        // initialize (symmetric) newAlpha, beta
        for (j = 0; j < mfit; j++) {
            for (k = 0; k <= j; k++) {
                newAlpha.setElementAt(j, k, 0.0);
            }
            beta[j] = 0.0;
        }

        chisq = 0.0;
        mse = 0.0;
        final var degreesOfFreedom = ndat - ma;
        for (var i = 0; i < ndat; i++) {
            // summation loop over all data
            model.evaluate(i, a);

            sig2i = 1.0 / (sig[i] * sig[i]);
            for (var n = 0; n < nOutputs; n++) {
                dy = model.getResidual(i, n);
                for (j = 0, l = 0; l < ma; l++) {
                    if (ia[l]) {
                        wt = model.getDerivative(n, l) * sig2i;
                        final var alphaBuffer = newAlpha.getBuffer();
                        for (k = 0, m = 0; m < l + 1; m++) {
                            if (ia[m]) {
                                final var index = newAlpha.getIndex(j, k++);
                                alphaBuffer[index] += wt * model.getDerivative(n, m);
                            }
                        }
                        beta[j++] += dy * wt;
                    }
                }

                // add to mse
                mse += dy * dy / Math.abs(degreesOfFreedom);

                // and find chi square
                chisq += dy * dy * sig2i / degreesOfFreedom;
            }
        }

        // fill in the symmetric side
        for (j = 1; j < mfit; j++) {
            for (k = 0; k < j; k++) {
                newAlpha.setElementAt(k, j, newAlpha.getElementAt(j, k));
            }
        }
    }

    /**
     * Expand in storage the covariance matrix covar, to take into account
     * parameters that are being held fixed. (For the latter, return zero
     * covariances).
     *
     * @param covar covariance matrix.
     */
    private void covsrt(final Matrix covar) {
        int i;
        int j;
        int k;
        for (i = mfit; i < ma; i++) {
            for (j = 0; j < i + 1; j++) {
                covar.setElementAt(i, j, 0.0);
                covar.setElementAt(j, i, 0.0);
            }
        }

        k = mfit - 1;
        for (j = ma - 1; j >= 0; j--) {
            if (ia[j]) {
                final var buffer = covar.getBuffer();
                for (i = 0; i < ma; i++) {
                    final var pos1 = covar.getIndex(i, k);
                    final var pos2 = covar.getIndex(i, j);
                    swap(buffer, pos1, pos2);
                }

                for (i = 0; i < ma; i++) {
                    final var pos1 = covar.getIndex(k, i);
                    final var pos2 = covar.getIndex(j, i);
                    swap(buffer, pos1, pos2);
                }

                k--;
            }
        }
    }

    /**
     * Swaps values of an array at provided positions.
     *
     * @param array array.
     * @param pos1  1st position.
     * @param pos2  2nd position.
     */
    private static void swap(final double[] array, final int pos1, final int pos2) {
        final var value1 = array[pos1];
        final var value2 = array[pos2];
        array[pos1] = value2;
        array[pos2] = value1;
    }

    /**
     * Evaluates the model function being fitted on each sample.
     */
    interface Model {

        /**
         * Gets number of output values of the model function for each sample.
         *
         * @return number of outputs.
         */
        int getNumberOfOutputs();

        /**
         * Evaluates the model function at i-th sample using provided parameters.
         * After this call, residuals and derivatives of the sample can be retrieved.
         *
         * @param i      sample position.
         * @param params parameters of the model function.
         * @throws AlgebraException    if there are numerical instabilities.
         * @throws EvaluationException if function evaluation fails.
         */
        void evaluate(int i, double[] params) throws AlgebraException, EvaluationException;

        /**
         * Gets residual (measured value minus modelled value) of last evaluated sample.
         *
         * @param i      sample position.
         * @param output output position.
         * @return residual.
         */
        double getResidual(int i, int output);

        /**
         * Gets derivative of an output of the last evaluated sample respect to a parameter.
         *
         * @param output    output position.
         * @param parameter parameter position.
         * @return derivative.
         */
        double getDerivative(int output, int parameter);

        /**
         * Computes the information matrix contribution (J'*J) of a sample.
         *
         * @param i      sample position.
         * @param params parameters of the model function.
         * @param result matrix where result is stored. Must be ma x ma.
         * @throws AlgebraException    if there are numerical instabilities.
         * @throws EvaluationException if function evaluation fails.
         */
        void computeInformation(int i, double[] params, Matrix result)
                throws AlgebraException, EvaluationException;
    }
}
