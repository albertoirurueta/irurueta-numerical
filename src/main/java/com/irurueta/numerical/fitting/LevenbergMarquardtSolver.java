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

/**
 * Dense Levenberg-Marquardt solver used by the Levenberg-Marquardt fitters of this package.
 * This class contains the dense linear algebra of the algorithm (accumulation and Gauss-Jordan solution of the
 * linearized system, covariance sorting and covariance adjustment), the iteration loop is inherited from
 * {@link BaseLevenbergMarquardtSolver}, and the evaluation of the model function is provided by a {@link Model}.
 * This class is based on the implementation available at Numerical Recipes 3rd Ed, page 801.
 */
final class LevenbergMarquardtSolver extends BaseLevenbergMarquardtSolver {

    /**
     * Curvature matrix.
     */
    private Matrix alpha;

    /**
     * Number of parameters to be fitted.
     */
    private int mfit;

    /**
     * Model function being fitted.
     */
    private Model fitModel;

    /**
     * Standard deviations of each sample.
     */
    private double[] sampleSigmas;

    /**
     * Number of samples.
     */
    private int sampleCount;

    /**
     * Covariance matrix provided to the fit, used as working buffer for the damped and trial equations.
     */
    private Matrix workCovar;

    /**
     * Damped matrix being inverted.
     */
    private Matrix temp;

    /**
     * Damped right-hand side being solved.
     */
    private Matrix oneda;

    /**
     * Right-hand side of the current equations.
     */
    private double[] beta;

    /**
     * Solution of the damped equations, also used as right-hand side of the trial equations.
     */
    private double[] da;

    /**
     * Matrix where the trial equations are accumulated.
     */
    private Matrix trialAlpha;

    /**
     * Array where the right-hand side of the trial equations is accumulated.
     */
    private double[] trialBeta;

    /**
     * Gets curvature matrix.
     *
     * @return curvature matrix.
     */
    Matrix getAlpha() {
        return alpha;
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
            initializeParameters(numParams);
            alpha = new Matrix(numParams, numParams);
            return new Matrix(numParams, numParams);
        } catch (final AlgebraException e) {
            throw new FittingException(e);
        }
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
            prepare(model, covar, sig, ndat);
            iterate(a);

            // converged. Clean up and return
            covsrt(covar);
            covsrt(alpha);

            if (isCovarianceAdjusted()) {
                return adjustCovariance(model, a, sig, ndat);
            }
            return covar;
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
        mrqcof(params, trialAlpha, trialBeta);
    }

    /**
     * Makes the trial normal equations the current ones.
     */
    @Override
    void accept() {
        for (var j = 0; j < mfit; j++) {
            for (var k = 0; k < mfit; k++) {
                alpha.setElementAt(j, k, trialAlpha.getElementAt(j, k));
            }
            beta[j] = trialBeta[j];
        }

        // following trials must not overwrite the current equations
        trialAlpha = workCovar;
        trialBeta = da;
    }

    /**
     * Solves the current normal equations using Gauss-Jordan elimination. The inverse of the damped matrix is left in
     * the covariance buffer.
     *
     * @param lamda damping factor.
     * @param step  array where the increments of free parameters are stored.
     * @throws AlgebraException if there are numerical instabilities.
     */
    @Override
    void solve(final double lamda, final double[] step) throws AlgebraException {
        for (var j = 0; j < mfit; j++) {
            // alter linearized fitting matrix, by augmenting diagonal
            // elements
            for (var k = 0; k < mfit; k++) {
                workCovar.setElementAt(j, k, alpha.getElementAt(j, k));
            }
            workCovar.setElementAt(j, j, alpha.getElementAt(j, j) * (1.0 + lamda));
            for (var k = 0; k < mfit; k++) {
                temp.setElementAt(j, k, workCovar.getElementAt(j, k));
            }
            oneda.setElementAt(j, 0, beta[j]);
        }

        // matrix solution
        GaussJordanElimination.process(temp, oneda);

        for (var j = 0; j < mfit; j++) {
            for (var k = 0; k < mfit; k++) {
                workCovar.setElementAt(j, k, temp.getElementAt(j, k));
            }
            da[j] = oneda.getElementAt(j, 0);
        }

        for (int j = 0, l = 0; l < getMa(); l++) {
            if (isFree(l)) {
                step[l] = da[j++];
            }
        }
    }

    /**
     * Allocates the buffers needed to run the iterations.
     *
     * @param newModel model function evaluator.
     * @param newCovar covariance matrix used as working buffer.
     * @param newSig   standard deviations of each sample.
     * @param newNdat  number of samples.
     * @throws AlgebraException if matrices cannot be created, for instance because all parameters are held.
     */
    private void prepare(final Model newModel, final Matrix newCovar, final double[] newSig, final int newNdat)
            throws AlgebraException {
        fitModel = newModel;
        workCovar = newCovar;
        sampleSigmas = newSig;
        sampleCount = newNdat;

        // number of parameters to be fitted
        mfit = 0;
        for (var j = 0; j < getMa(); j++) {
            if (isFree(j)) {
                mfit++;
            }
        }

        oneda = new Matrix(mfit, 1);
        temp = new Matrix(mfit, mfit);
        beta = new double[getMa()];
        da = new double[getMa()];

        // there are no current equations yet, so the first evaluation is accumulated straight into them
        trialAlpha = alpha;
        trialBeta = beta;
    }

    /**
     * Discards the data and the buffers of the last fit, so that they are not kept in memory along with its results.
     */
    private void release() {
        fitModel = null;
        sampleSigmas = null;
        workCovar = null;
        temp = null;
        oneda = null;
        beta = null;
        da = null;
        trialAlpha = null;
        trialBeta = null;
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
        final var chiSqrDegreesOfFreedom = ndat - getMa();
        for (var i = 0; i < ndat; i++) {
            model.computeInformation(i, a, tmpInvCov);

            final var w = 1.0 / ((chiSqrDegreesOfFreedom + 1) * sig[i] * sig[i]);
            tmpInvCov.multiplyByScalar(w);
            invCov.add(tmpInvCov);
        }

        return Utils.inverse(invCov);
    }

    /**
     * Evaluates the linearized fitting matrix alpha, and vector beta to calculate chi square.
     *
     * @param a        estimated parameters so far.
     * @param newAlpha curvature (i.e. fitting) matrix.
     * @param newBeta  array where derivative increments for each parameter are
     *                 stored.
     * @throws AlgebraException    if there are numerical instabilities.
     * @throws EvaluationException if function evaluation fails.
     */
    private void mrqcof(final double[] a, final Matrix newAlpha, final double[] newBeta)
            throws AlgebraException, EvaluationException {

        int j;
        int k;
        int l;
        int m;
        double wt;
        double sig2i;
        double dy;
        final var nOutputs = fitModel.getNumberOfOutputs();

        // initialize (symmetric) newAlpha, beta
        for (j = 0; j < mfit; j++) {
            for (k = 0; k <= j; k++) {
                newAlpha.setElementAt(j, k, 0.0);
            }
            newBeta[j] = 0.0;
        }

        resetStatistics();
        final var degreesOfFreedom = sampleCount - getMa();
        for (var i = 0; i < sampleCount; i++) {
            // summation loop over all data
            fitModel.evaluate(i, a);

            sig2i = 1.0 / (sampleSigmas[i] * sampleSigmas[i]);
            for (var n = 0; n < nOutputs; n++) {
                dy = fitModel.getResidual(i, n);
                for (j = 0, l = 0; l < getMa(); l++) {
                    if (isFree(l)) {
                        wt = fitModel.getDerivative(n, l) * sig2i;
                        final var alphaBuffer = newAlpha.getBuffer();
                        for (k = 0, m = 0; m < l + 1; m++) {
                            if (isFree(m)) {
                                final var index = newAlpha.getIndex(j, k++);
                                alphaBuffer[index] += wt * fitModel.getDerivative(n, m);
                            }
                        }
                        newBeta[j++] += dy * wt;
                    }
                }

                addResidual(dy, sig2i, degreesOfFreedom);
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
        for (i = mfit; i < getMa(); i++) {
            for (j = 0; j < i + 1; j++) {
                covar.setElementAt(i, j, 0.0);
                covar.setElementAt(j, i, 0.0);
            }
        }

        k = mfit - 1;
        for (j = getMa() - 1; j >= 0; j--) {
            if (isFree(j)) {
                final var buffer = covar.getBuffer();
                for (i = 0; i < getMa(); i++) {
                    final var pos1 = covar.getIndex(i, k);
                    final var pos2 = covar.getIndex(i, j);
                    swap(buffer, pos1, pos2);
                }

                for (i = 0; i < getMa(); i++) {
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
