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
package com.irurueta.numerical.signal.processing;

import com.irurueta.algebra.AlgebraException;
import com.irurueta.algebra.InPlaceLU;
import com.irurueta.algebra.Matrix;
import com.irurueta.algebra.Utils;
import com.irurueta.algebra.WrongSizeException;
import java.io.Serializable;

/**
 * Implementation of a Kalman filter.
 * This class contains the state of a Kalman kilter.
 * The state of a Kalman filter is updated by
 * <code>predict</code> and <code>correct</code> functions.
 * <p>
 * The source code, notation and formulae below are borrowed from the JKalman
 * tutorial <a href="http://www.cs.unc.edu/~welch/kalman/">[Welch95]</a>:
 * <pre>
 * {@code
 * x<sub>k</sub>=A*x<sub>k-1</sub>+B*u<sub>k</sub>+w<sub>k</sub>
 * z<sub>k</sub>=Hx<sub>k</sub>+v<sub>k</sub>,
 * }
 * </pre>
 * <p>where:
 * <pre>
 * {@code x<sub>k</sub> (x<sub>k-1</sub>)} - state of the system at the moment k (k-1)
 * {@code z<sub>k</sub>} - measurement of the system state at the moment k
 * {@code u<sub>k</sub>} - external control applied at the moment k
 * {@code w<sub>k</sub>} and {@code v<sub>k</sub>} are normally-distributed process and
 * measurement noise, respectively:
 * p(w) ~ N(0,Q)
 * p(v) ~ N(0,R),
 * that is,
 * Q - process noise covariance matrix, constant or variable,
 * R - measurement noise covariance matrix, constant or variable
 * </pre>
 * <p>
 * In case of standard Kalman filter, all the matrices: A, B, H, Q and R
 * are initialized once after Kalman structure is allocated via constructor.
 * However, the same structure and the same functions may be used to simulate
 * extended Kalman filter by linearizing extended Kalman filter equation in the
 * current system state neighborhood, in this case A, B, H (and, probably,
 * Q and R) should be updated on every step.
 * In that case, read the last corrected state ({@link #getStatePost()}) before
 * calling <code>predict</code>, because <code>predict</code> replaces it with
 * the predicted state.
 * <p>
 * Each correction also exposes the innovation (the difference between the measurement and its prediction), its
 * covariance and the Gaussian log-likelihood of the measurement, whose sum over a series can be maximized to estimate
 * the parameters of the model.
 * <p>
 * Rounding errors can make an error covariance matrix lose its symmetry and even become indefinite in long runs. Both
 * <code>predict</code> and <code>correct</code> symmetrize the covariances they compute, and the Joseph form of the
 * covariance update can be enabled with {@link #setJosephFormEnabled(boolean)} for ill-conditioned problems.
 */
public class KalmanFilter implements Serializable {

    /**
     * Independent process noise variance assumed when no process noise
     * covariance matrix is provided.
     * The lower the process variance the smoother the estimated state will
     * typically be.
     */
    public static final double DEFAULT_PROCESS_NOISE_VARIANCE = 1e-6;

    /**
     * Independent measurement noise variance assumed when no measurement noise
     * covariance matrix is provided.
     */
    public static final double DEFAULT_MEASUREMENT_NOISE_VARIANCE = 1e-1;

    /**
     * Natural logarithm of 2 pi, used by the Gaussian log-likelihood.
     */
    private static final double LOG_2_PI = Math.log(2.0 * Math.PI);

    /**
     * One half, used by the Gaussian log-likelihood.
     */
    private static final double ONE_HALF = 0.5;

    /**
     * Number of measurement vector dimensions (measure parameters).
     */
    private int mp;

    /**
     * Number of state vector dimensions (dynamic parameters).
     */
    private final int dp;

    /**
     * Number of control vector dimensions (control parameters).
     */
    private final int cp;

    /**
     * Predicted state (x'(k)): x(k)=A*x(k-1)+B*u(k).
     */
    private Matrix statePre;

    /**
     * Corrected state (x(k)): x(k)=x'(k)+K(k)*(z(k)-H*x'(k)).
     */
    private Matrix statePost;

    /**
     * State transition matrix (A).
     */
    private Matrix transitionMatrix;

    /**
     * Control matrix (B) (it is not used if there is no control).
     */
    private Matrix controlMatrix;

    /**
     * Measurement matrix (H).
     */
    private Matrix measurementMatrix;

    /**
     * Process noise covariance matrix (Q).
     */
    private Matrix processNoiseCov;

    /**
     * Measurement noise covariance matrix (R).
     */
    private Matrix measurementNoiseCov;

    /**
     * Priori error estimate covariance matrix (P'(k)): P'(k)=A*P(k-1)*At + Q).
     */
    private Matrix errorCovPre;

    /**
     * Kalman gain matrix (K(k)): K(k)=P'(k)*Ht*inv(H*P'(k)*Ht+R).
     */
    private Matrix gain;

    /**
     * Posteriori error estimate covariance matrix (P(k)): P(k)=(I-K(k)*H)*P'(k).
     */
    private Matrix errorCovPost;

    /**
     * Innovation of the last correction (y(k)): y(k)=z(k)-H*x'(k).
     */
    private Matrix innovation;

    /**
     * Innovation covariance matrix of the last correction (S(k)): S(k)=H*P'(k)*Ht+R.
     */
    private Matrix innovationCov;

    /**
     * Gaussian log-likelihood of the measurement of the last correction.
     */
    private double logLikelihood;

    /**
     * Sum of the log-likelihoods of the corrections done since creation or since the last reset.
     */
    private double accumulatedLogLikelihood;

    /**
     * Indicates whether the error covariance is updated using the Joseph form.
     */
    private boolean josephFormEnabled;

    /**
     * Work array of mp * mp elements to factorize the innovation covariance.
     */
    private double[] luBuffer;

    /**
     * Work array of mp elements holding the row permutation of the factorization of the innovation covariance.
     */
    private int[] pivot;

    /**
     * Work array of mp elements holding the solution of S*x=y.
     */
    private double[] solution;

    // temporary matrices to be reused to avoid unnecessary re-allocations

    /**
     * Temporary matrix 1.
     */
    private final Matrix temp1;

    /**
     * Temporary matrix 2.
     */
    private Matrix temp2;

    /**
     * Temporary matrix 4.
     */
    private Matrix temp4;

    /**
     * Temporary matrix 6.
     */
    private Matrix temp6;

    /**
     * Temporary matrix 7.
     */
    private final Matrix temp7;

    /**
     * Temporary matrix 8.
     */
    private Matrix temp8;

    /**
     * Allocates a Kalman filter and all its matrices and initializes them.
     *
     * @param dynamParams   number of dynamic parameters (state vector dimensions).
     * @param measureParams number of measurement parameters (measurement vector
     *                      dimensions).
     * @param controlParams number of control parameters (control vector.
     *                      dimensions). If zero, no control parameters are used. If less than zero,
     *                      it is assumed that this is equal to the number of dynamic parameters.
     * @throws IllegalArgumentException  if either the number of dynamic or
     *                                   measurement parameters is zero or negative.
     * @throws SignalProcessingException if something else fails.
     */
    public KalmanFilter(final int dynamParams, final int measureParams, final int controlParams)
            throws SignalProcessingException {

        if (dynamParams <= 0 || measureParams <= 0) {
            throw new IllegalArgumentException("Kalman filter: Illegal dimensions");
        }

        // init
        dp = dynamParams;
        mp = measureParams;
        cp = controlParams < 0 ? dynamParams : controlParams;

        try {
            statePre = new Matrix(dp, 1);

            // following variables must be initialized properly in advance
            statePost = new Matrix(dp, 1);
            transitionMatrix = Matrix.identity(dp, dp);

            processNoiseCov = Matrix.identity(dp, dp);
            processNoiseCov.multiplyByScalar(DEFAULT_PROCESS_NOISE_VARIANCE);

            measurementMatrix = Matrix.identity(mp, dp);
            measurementNoiseCov = Matrix.identity(mp, mp);
            measurementNoiseCov.multiplyByScalar(DEFAULT_MEASUREMENT_NOISE_VARIANCE);

            errorCovPre = new Matrix(dp, dp);
            errorCovPost = Matrix.identity(dp, dp);

            gain = new Matrix(dp, mp);

            if (cp > 0) {
                controlMatrix = new Matrix(dp, cp);
            } else {
                // no control parameters
                controlMatrix = null;
            }

            temp1 = new Matrix(dp, dp);
            temp2 = new Matrix(mp, dp);
            innovationCov = new Matrix(mp, mp);
            temp4 = new Matrix(mp, dp);
            innovation = new Matrix(mp, 1);

            luBuffer = new double[mp * mp];
            pivot = new int[mp];
            solution = new double[mp];

            if (cp > 0) {
                temp6 = new Matrix(dp, 1);
            }

            temp7 = new Matrix(dp, dp);
            temp8 = new Matrix(dp, mp);
        } catch (final AlgebraException ex) {
            throw new SignalProcessingException(ex);
        }
    }

    /**
     * Constructor in case of no control parameters.
     *
     * @param dynamParams   number of dynamic parameters (state vector dimensions).
     * @param measureParams number of measurement parameters (measurement vector
     *                      dimensions).
     * @throws IllegalArgumentException  if either the number of dynamic or
     *                                   measurement parameters is zero or negative.
     * @throws SignalProcessingException if something else fails.
     */
    public KalmanFilter(final int dynamParams, final int measureParams) throws SignalProcessingException {
        this(dynamParams, measureParams, 0);
    }

    /**
     * Estimates subsequent model state without control parameters.
     * The prediction is also stored at <code>statePost</code> and <code>errorCovPost</code>, so calling this method
     * several times in a row predicts several steps ahead, with the error covariance projected at each step.
     *
     * @return estimated state.
     * @throws SignalProcessingException if something fails.
     * @see #predict(Matrix)
     */
    public Matrix predict() throws SignalProcessingException {
        return predict(null);
    }

    /**
     * Estimates subsequent model state.
     * The function estimates the subsequent stochastic model state by its
     * current state and stores it at <code>statePre</code>:
     * <pre>
     * {@code
     * x'<sub>k</sub>=A*x<sub>k</sub>+B*u<sub>k</sub>
     * P'<sub>k</sub>=A*P<sub>k-1</sub>*A<sup>T</sup> + Q,
     * where
     * x'<sub>k</sub> is predicted state (statePre),
     * x<sub>k-1</sub> is corrected state on the previous step (statePost)
     *     (should be initialized somehow in the beginning, zero vector by
     * default),
     * u<sub>k</sub> is external control (<code>control</code> parameter),
     * P'<sub>k</sub> is prior error covariance matrix (error_cov_pre)
     * P<sub>k-1</sub> is posteriori error covariance matrix on the previous
     * step (error_cov_post)
     *     (should be initialized somehow in the beginning, identity matrix by
     * default),
     * }
     * </pre>
     * <p>
     * The predicted state and error covariance are also stored at <code>statePost</code> and
     * <code>errorCovPost</code>, so calling this method several times in a row predicts several steps ahead, with the
     * error covariance projected at each step. A later call to {@link #correct(Matrix)} replaces them with the
     * corrected values.
     * <p>
     * The error covariance is symmetrized, so <code>errorCovPre</code> and <code>errorCovPost</code> are exactly
     * symmetric after this method. The innovation, its covariance and the log-likelihoods are not changed.
     *
     * @param control control vector (u<sub>k</sub>), should be null if there is
     *                no external control (<code>controlParams</code>=0). If provided and
     *                filter uses control parameters, it must be a 1 column matrix having
     *                cp rows (where cp = number of control parameters), otherwise a
     *                SignalProcessingException will be raised.
     * @return estimated state as a 1 column matrix having dp rows (where dp =
     * number of dynamic parameters).
     * @throws SignalProcessingException if something fails.
     */
    public Matrix predict(final Matrix control) throws SignalProcessingException {
        try {
            // (1) Project the state ahead
            // update the state: x'(k) = A*x(k)
            transitionMatrix.multiply(statePost, statePre);
            if (control != null && cp > 0) {
                // x'(k) = x'(k) + B*u(k)
                controlMatrix.multiply(control, temp6);
                statePre.add(temp6);
            }

            // (2) Project the error covariance ahead
            // update error covariance matrices: temp1 = A * P(k)
            transitionMatrix.multiply(errorCovPost, temp1);
            // P'(k) = temp1 * At + Q
            transitionMatrix.transpose(temp7);
            temp1.multiply(temp7);
            temp1.add(processNoiseCov);
            errorCovPre.copyFrom(temp1);
            // remove the asymmetry introduced by rounding errors
            errorCovPre.symmetrize();

            // (3) Use the prediction as the starting point of the next one, in case there is no measurement to
            // correct it. A call to correct() overwrites both values.
            statePost.copyFrom(statePre);
            errorCovPost.copyFrom(errorCovPre);

            return statePre;
        } catch (final AlgebraException e) {
            throw new SignalProcessingException(e);
        }
    }

    /**
     * Adjusts model state.
     * This method adjusts stochastic model state on the basis of the given
     * measurement of the model state:
     * <pre>
     * {@code
     * K<sub>k</sub>=P'<sub>k</sub>*H<sup>T</sup>*(H*P'<sub>k</sub>*H<sup>T</sup>+R)<sup>-1</sup>
     * x<sub>k</sub>=x'<sub>k</sub>+K<sub>k</sub>*(z<sub>k</sub>-H*x'<sub>k</sub>)
     * P<sub>k</sub>=(I-K<sub>k</sub>*H)*P'<sub>k</sub>
     * where
     * z<sub>k</sub> - given measurement (<code>measurement</code> parameter)
     * K<sub>k</sub> - Kalman "gain" matrix.
     * }
     * </pre>
     * <p>
     * When {@link #isJosephFormEnabled()} is true, the error covariance is updated with the Joseph form instead:
     * <pre>
     * {@code
     * P<sub>k</sub>=(I-K<sub>k</sub>*H)*P'<sub>k</sub>*(I-K<sub>k</sub>*H)<sup>T</sup>
     *     +K<sub>k</sub>*R*K<sub>k</sub><sup>T</sup>
     * }
     * </pre>
     * <p>
     * Both formulas give the same result in exact arithmetic. The Joseph form is a sum of two positive semi-definite
     * terms, so it resists rounding errors better, and it is preferable in ill-conditioned problems (for instance,
     * measurements much more precise than the prior), at the cost of some more matrix products. In both cases the
     * resulting covariance is symmetrized, so it is exactly symmetric.
     * <p>
     * The innovation y<sub>k</sub>=z<sub>k</sub>-H*x'<sub>k</sub>, its covariance
     * S<sub>k</sub>=H*P'<sub>k</sub>*H<sup>T</sup>+R and the log-likelihood of the measurement are stored too, and the
     * latter is added to the accumulated log-likelihood. If this method fails, the accumulated log-likelihood is not
     * changed, and the innovation, its covariance and the gain may hold partial results.
     * <p>
     * The function stores adjusted state at <code>statePost</code> and returns
     * it on output.
     * <p>
     * Correction is optional at each step: when there is no measurement, do not call this method and the next
     * prediction starts from the previous one.
     * <p>
     * The returned matrix is the internal one, and later calls to <code>predict</code> or <code>correct</code>
     * overwrite it. Copy it if its values need to be kept.
     *
     * @param measurement matrix containing the measurement vector. Matrix must
     *                    have 1 column and mp rows (mp = measurement parameters).
     * @return adjusted model state.
     * @throws SignalProcessingException if something fails.
     */
    public Matrix correct(final Matrix measurement) throws SignalProcessingException {
        try {
            // (1) compute the Kalman gain
            // temp2 = H*P'(k)
            measurementMatrix.multiply(errorCovPre, temp2);

            // S(k) = temp2*Ht + R
            measurementMatrix.transpose(temp8);
            temp2.multiply(temp8, innovationCov);
            innovationCov.add(measurementNoiseCov);
            innovationCov.symmetrize();

            // temp4 = inv(S(k))*temp2 = Kt(k)
            // which is also equivalent to:
            // temp4 = S(k).svd().getU().times(temp2)
            Utils.solve(innovationCov, temp2, temp4);

            // K(k), keeping Kt(k) at temp4
            temp4.transpose(gain);

            // (2) Update estimate with measurement z(k)
            // y(k) = z(k) - H*x'(k)
            measurementMatrix.multiply(statePre, innovation);
            innovation.multiplyByScalar(-1.0);
            innovation.add(measurement);

            // x(k) = x'(k) + K(k)*y(k)
            gain.multiply(innovation, statePost);
            statePost.add(statePre);

            // (3) Update the error covariance
            if (josephFormEnabled) {
                updateErrorCovPostWithJosephForm();
            } else {
                // P(x) = P'(k) - K(k)*temp2
                gain.multiply(temp2, errorCovPost);
                errorCovPost.multiplyByScalar(-1.0);
                errorCovPost.add(errorCovPre);
            }
            // remove the asymmetry introduced by rounding errors
            errorCovPost.symmetrize();

            // (4) Last step, so that a failed correction does not change the accumulated value
            logLikelihood = computeLogLikelihood();
            accumulatedLogLikelihood += logLikelihood;

            return statePost;
        } catch (final AlgebraException e) {
            throw new SignalProcessingException(e);
        }
    }

    /**
     * Obtains the innovation of the last correction: y<sub>k</sub>=z<sub>k</sub>-H*x'<sub>k</sub>, that is, the
     * error of the one step ahead prediction of the measurement.
     * It is a column matrix having mp rows, where mp is the number of measure parameters. It is zero before the first
     * correction and after {@link #setMeasureParameters(int)}.
     * <p>
     * The returned matrix is the internal one, and the next call to <code>correct</code> overwrites it. Calls to
     * <code>predict</code> do not change it. Copy it if its values need to be kept.
     *
     * @return innovation of the last correction.
     */
    public Matrix getInnovation() {
        return innovation;
    }

    /**
     * Obtains the innovation covariance matrix of the last correction: S<sub>k</sub>=H*P'<sub>k</sub>*H<sup>T</sup>+R.
     * It is a square symmetric matrix having mp rows and columns, where mp is the number of measure parameters. It is
     * zero before the first correction and after {@link #setMeasureParameters(int)}.
     * <p>
     * The returned matrix is the internal one, and the next call to <code>correct</code> overwrites it. Calls to
     * <code>predict</code> do not change it. Copy it if its values need to be kept.
     *
     * @return innovation covariance matrix of the last correction.
     */
    public Matrix getInnovationCov() {
        return innovationCov;
    }

    /**
     * Obtains the Gaussian log-likelihood of the measurement of the last correction:
     * -(mp*ln(2*pi)+ln|S<sub>k</sub>|+y<sub>k</sub><sup>T</sup>*S<sub>k</sub><sup>-1</sup>*y<sub>k</sub>)/2, where
     * y<sub>k</sub> is the innovation, S<sub>k</sub> its covariance and mp the number of measure parameters.
     * <p>
     * It is 0 before the first correction and after {@link #setMeasureParameters(int)}. It is {@code NaN} if the
     * innovation covariance is not positive definite. This happens when the covariances provided to the filter are not
     * valid, and also because of rounding errors in very ill-conditioned problems, even if the Joseph form is used.
     *
     * @return log-likelihood of the last corrected measurement.
     */
    public double getLogLikelihood() {
        return logLikelihood;
    }

    /**
     * Obtains the accumulated log-likelihood, which is the sum of the log-likelihoods of all corrections done since
     * this instance was created or since the last call to {@link #resetAccumulatedLogLikelihood()}. Steps that are
     * only predicted (for instance, missing measurements) do not contribute to it.
     * <p>
     * This is the prediction error decomposition of the log-likelihood of a series of measurements, which can be
     * maximized to estimate the parameters of the model. Once the log-likelihood of any correction is {@code NaN}, the
     * accumulated value is {@code NaN} until it is reset.
     *
     * @return accumulated log-likelihood.
     */
    public double getAccumulatedLogLikelihood() {
        return accumulatedLogLikelihood;
    }

    /**
     * Sets the accumulated log-likelihood to 0. The values of the last correction are not changed.
     */
    public void resetAccumulatedLogLikelihood() {
        accumulatedLogLikelihood = 0.0;
    }

    /**
     * Indicates whether the error covariance is updated using the Joseph form.
     *
     * @return true if the Joseph form is used, false if the standard update is used (default).
     */
    public boolean isJosephFormEnabled() {
        return josephFormEnabled;
    }

    /**
     * Specifies whether the error covariance is updated using the Joseph form
     * P<sub>k</sub>=(I-K<sub>k</sub>*H)*P'<sub>k</sub>*(I-K<sub>k</sub>*H)<sup>T</sup>
     *     +K<sub>k</sub>*R*K<sub>k</sub><sup>T</sup>
     * instead of the standard update P<sub>k</sub>=(I-K<sub>k</sub>*H)*P'<sub>k</sub>.
     * <p>
     * The Joseph form is more robust against rounding errors and is preferable in ill-conditioned problems, but it
     * needs some more matrix products. It is disabled by default.
     *
     * @param josephFormEnabled true to use the Joseph form, false to use the standard update.
     */
    public void setJosephFormEnabled(final boolean josephFormEnabled) {
        this.josephFormEnabled = josephFormEnabled;
    }

    /**
     * Obtains the number of measurement vector dimensions (measure parameters).
     *
     * @return number of measurement vector dimensions (measure parameters)
     */
    public int getMeasureParameters() {
        return mp;
    }

    /**
     * Sets the number of measurement vector dimensions (measure parameters).
     *
     * @param measureParameters number of measurement vector dimensions (measure
     *                          parameters).
     *                          NOTE: when resetting number of measure parameters, the measurement noise
     *                          covariance matrix and the measurement matrix get reset to their default
     *                          values having the required new size. Please, make sure those matrices
     *                          are reset to their proper values after calling this method.
     *                          The innovation, its covariance and the last log-likelihood are reset to zero, while the
     *                          accumulated log-likelihood is kept, so that a series can change its number of
     *                          measurements without losing the sum.
     * @throws IllegalArgumentException  if provided value is zero or negative.
     * @throws SignalProcessingException if something else fails
     */
    public void setMeasureParameters(final int measureParameters) throws SignalProcessingException {
        if (measureParameters <= 0) {
            throw new IllegalArgumentException("");
        }
        mp = measureParameters;

        try {
            measurementMatrix = Matrix.identity(mp, dp);
            measurementNoiseCov = Matrix.identity(mp, mp);
            measurementNoiseCov.multiplyByScalar(DEFAULT_MEASUREMENT_NOISE_VARIANCE);

            gain = new Matrix(dp, mp);

            temp2 = new Matrix(mp, dp);
            innovationCov = new Matrix(mp, mp);
            temp4 = new Matrix(mp, dp);
            innovation = new Matrix(mp, 1);

            temp8 = new Matrix(dp, mp);

            luBuffer = new double[mp * mp];
            pivot = new int[mp];
            solution = new double[mp];

            // the last correction no longer applies, but the accumulated log-likelihood is kept
            logLikelihood = 0.0;
        } catch (final WrongSizeException e) {
            throw new SignalProcessingException(e);
        }
    }

    /**
     * Obtains the number of state vector dimensions (dynamic parameters).
     *
     * @return number of state vector dimensions (dynamic parameters)
     */
    public int getDynamicParameters() {
        return dp;
    }

    /**
     * Obtains the number of control vector dimensions (control parameters).
     *
     * @return number of control vector dimensions (control parameters)
     */
    public int getControlParameters() {
        return cp;
    }

    /**
     * Obtains predicted state (x'(k)): x(k)=A*x(k-1)+B*u(k).
     * It is a column matrix having 1 column and dp rows, where dp is the
     * number of dynamic parameters
     *
     * @return predicted state
     */
    public Matrix getStatePre() {
        return statePre;
    }

    /**
     * Sets predicted state (x'(k)): x(k)=A*x(k-1)+B*u(k).
     * Provided matrix must have 1 column and dp rows, where dp is the number
     * of dynamic parameters set for this Kalman filter instance.
     * This setter method can be used for initial setup purposes.
     *
     * @param statePre new predicted state.
     * @throws IllegalArgumentException if provided matrix does not have 1
     *                                  column and dp rows
     */
    public void setStatePre(final Matrix statePre) {
        if (statePre.getColumns() != 1 || statePre.getRows() != dp) {
            throw new IllegalArgumentException();
        }
        this.statePre = statePre;
    }

    /**
     * Obtains corrected state (x(k)): x(k)=x'(k)+K(k)*(z(k)-H*x'(k)).
     * It is a column matrix having 1 column and dp rows, where dp is the
     * number of dynamic parameters
     * <p>
     * The returned matrix is the internal one, and later calls to <code>predict</code> or <code>correct</code>
     * overwrite it. Between <code>predict</code> and <code>correct</code> it holds the predicted state.
     *
     * @return corrected state
     */
    public Matrix getStatePost() {
        return statePost;
    }

    /**
     * Sets corrected state (x(k)): x(k)=x'(k)+K(k)*(z(k)-H*x'(k)).
     * Provided matrix must have 1 column and dp rows, where dp is the number
     * of dynamic parameters set for this Kalman filter instance.
     * This setter method can be used for initial setup purposes.
     *
     * @param statePost new corrected state
     * @throws IllegalArgumentException if provided matrix does not have 1
     *                                  column and dp rows
     */
    public void setStatePost(final Matrix statePost) {
        if (statePost.getColumns() != 1 || statePost.getRows() != dp) {
            throw new IllegalArgumentException();
        }
        this.statePost = statePost;
    }

    /**
     * Obtains the state transition matrix (A).
     * It is a square matrix having dp rows and columns, where dp is equal to
     * the number of dynamic parameters.
     * This matrix defines how the system transitions to a new state for a given
     * previous state. It is used for prediction purposes
     *
     * @return state transition matrix
     */
    public Matrix getTransitionMatrix() {
        return transitionMatrix;
    }

    /**
     * Sets the state transition matrix (A).
     * It must be a square matrix having dp rows and columns, where dp is equal
     * to the number of dynamic parameters set for this instance.
     * This matrix defines how the system transitions to a new state for a given
     * previous state. It is used for prediction purposes.
     * This setter method can be used for initial setup purposes.
     *
     * @param transitionMatrix new state transition matrix
     * @throws IllegalArgumentException if provided matrix does not have dp rows
     *                                  and columns
     */
    public void setTransitionMatrix(final Matrix transitionMatrix) {
        if (transitionMatrix.getRows() != dp || transitionMatrix.getColumns() != dp) {
            throw new IllegalArgumentException();
        }
        this.transitionMatrix = transitionMatrix;
    }

    /**
     * Obtains the control matrix (B) (it is not used if there is no control).
     * It's a matrix having dp rows and cp columns, where dp is the number of
     * dynamic parameters and cp is the number of control parameters.
     *
     * @return control matrix
     */
    public Matrix getControlMatrix() {
        return controlMatrix;
    }

    /**
     * Sets the control matrix (B) (it is not used if there is no control).
     * Provided matrix must have dp rows and cp columns, where dp is the number
     * of dynamic parameters and cp is the number of control parameters set for
     * this Kalman filter instance.
     * This setter method can be used for initial setup purposes.
     *
     * @param controlMatrix new control matrix to be set, or null if no control
     *                      parameters are set
     * @throws IllegalArgumentException if provided matrix does not have dp
     *                                  rows and cp columns
     */
    public void setControlMatrix(final Matrix controlMatrix) {
        if (cp > 0) {
            if (controlMatrix == null || controlMatrix.getRows() != dp || controlMatrix.getColumns() != cp) {
                throw new IllegalArgumentException();
            }
        } else {
            // control matrix cannot be set
            throw new IllegalArgumentException();
        }
        this.controlMatrix = controlMatrix;
    }

    /**
     * Obtains measurement matrix (H).
     * It's a matrix having mp rows and dp columns, where mp is the number
     * of measurement parameters and dp is the number of dynamic parameters of
     * the system state.
     * This matrix relates obtained measures to the actual system state when a
     * given model is known in advance. If no model is known and measures
     * directly indicate the system state, then this matrix must be the
     * identity.
     *
     * @return measurement matrix
     */
    public Matrix getMeasurementMatrix() {
        return measurementMatrix;
    }

    /**
     * Sets measurement matrix (H).
     * Provided matrix must have mp rows and dp columns, where mp is the number
     * of measurement parameters and dp is the number of dynamic parameters of
     * the system state.
     * This matrix relates obtained measures to the actual system state when a
     * given model is known in advance. If no model is known and measures
     * directly indicate the system state, then this matrix must be the
     * identity.
     * This setter method can be used for initial setup purposes.
     *
     * @param measurementMatrix measurement matrix
     * @throws IllegalArgumentException if provided matrix does not have mp rows
     *                                  and dp columns.
     */
    public void setMeasurementMatrix(final Matrix measurementMatrix) {
        if (measurementMatrix.getRows() != mp || measurementMatrix.getColumns() != dp) {
            throw new IllegalArgumentException();
        }
        this.measurementMatrix = measurementMatrix;
    }

    /**
     * Obtains the process noise covariance matrix (Q).
     * This is a covariance matrix indicating the correlations of the amount of
     * error in the system state.
     * It is a square symmetric matrix having dp rows and columns, where dp is
     * the number of dynamic parameters containing the system state.
     *
     * @return the process noise covariance matrix
     */
    public Matrix getProcessNoiseCov() {
        return processNoiseCov;
    }

    /**
     * Sets the process noise covariance matrix (Q).
     * This is a covariance matrix indicating the correlations of the amount of
     * error in the system state.
     * It must be provided a square symmetric matrix having dp rows and columns,
     * where dp is the number of dynamic parameters containing the system state
     * for this instance of a Kalman filter.
     * This setter method can be used for initial setup purposes, however
     * typically the process noise is difficult to determine. This matrix is
     * generally constructed intuitively so that un-modelled dynamics and
     * parameter uncertainties are modeled as process noise generally. If
     * the process noise is unknown, just leave the default value or provide
     * a diagonal matrix with the desired level of variance Q, where a low Q
     * variance indicates confidence that any unknown noise terms and/or
     * modelling errors are small to negligible, and higher Q allows the tracker
     * to follow the state despite unknown noise and/or model errors.
     *
     * @param processNoiseCov process noise covariance matrix
     * @throws IllegalArgumentException if provided matrix does not have dp
     *                                  rows and columns, or it is not symmetric
     */
    public void setProcessNoiseCov(final Matrix processNoiseCov) {
        if (processNoiseCov.getRows() != dp || processNoiseCov.getColumns() != dp
                || !Utils.isSymmetric(processNoiseCov)) {
            throw new IllegalArgumentException();
        }

        this.processNoiseCov = copyIfInnovationCov(processNoiseCov);
    }

    /**
     * Obtains the measurement noise covariance matrix (R).
     * This is a covariance matrix indicating the correlations of the amount of
     * error in the measures taken from the system.
     * It is a square symmetric matrix having mp rows and columns, where mp is
     * the number of measurement parameters.
     * Typically, this matrix can be easily obtained by processing the
     * measurements while the output of the system is held constant. In this
     * case, only noise remains in the data after its mean is removed.
     * The covariance can be calculated easily from the remaining portion of the
     * data.
     *
     * @return the measurement noise covariance matrix
     */
    public Matrix getMeasurementNoiseCov() {
        return measurementNoiseCov;
    }

    /**
     * Sets the measurement noise covariance matrix (R).
     * This is a covariance matrix indicating the correlations of the amount of
     * error in the measures taken from the system.
     * Provided matrix must be a square symmetric matrix having mp rows and
     * columns, where mp is the number of measurement parameters.
     * Typically, this matrix can be easily obtained by processing the
     * measurements while the output of the system is held constant. In this
     * case, only noise remains in the data after its mean is removed.
     * The covariance can be calculated easily from the remaining portion of the
     * data.
     * This setter method can be used for initial setup purposes.
     *
     * @param measurementNoiseCov new measurement noise covariance matrix
     * @throws IllegalArgumentException if provided matrix does not have mp
     *                                  rows and columns, or it is not symmetric
     */
    public void setMeasurementNoiseCov(final Matrix measurementNoiseCov) {
        if (measurementNoiseCov.getRows() != mp || measurementNoiseCov.getColumns() != mp
                || !Utils.isSymmetric(measurementNoiseCov)) {
            throw new IllegalArgumentException();
        }

        this.measurementNoiseCov = copyIfInnovationCov(measurementNoiseCov);
    }

    /**
     * Obtains the priori error estimate covariance matrix
     * (P'(k)): P'(k)=A*P(k-1)*At + Q).
     * It is a square symmetric matrix having dp rows and columns, where dp
     * is the number of dynamic parameters of the system state
     *
     * @return the priori error estimate covariance matrix
     */
    public Matrix getErrorCovPre() {
        return errorCovPre;
    }

    /**
     * Sets the priori error estimate covariance matrix
     * (P'(k)): P'(k)=A*P(k-1)*At + Q).
     * Provided matrix must be square and symmetric having dp rows and columns,
     * where dp is the number of the dynamic parameters of the system state set
     * for this Kalman filter instance.
     * This setter method can be used for initial setup purposes, however this
     * value will rarely need to be set, and instead the getter method will be
     * used to obtain the error of the predicted system state once the filter
     * converges
     *
     * @param errorCovPre new priori error estimate covariance matrix
     * @throws IllegalArgumentException if provided matrix does not have dp rows
     *                                  and columns, or it is not symmetric
     */
    public void setErrorCovPre(final Matrix errorCovPre) {
        if (errorCovPre.getRows() != dp || errorCovPre.getColumns() != dp || !Utils.isSymmetric(errorCovPre)) {
            throw new IllegalArgumentException();
        }
        this.errorCovPre = copyIfInnovationCov(errorCovPre);
    }

    /**
     * Obtains the Kalman gain matrix (K(k)): K(k)=P'(k)*Ht*inv(H*P'(k)*Ht+R).
     * This matrix is used to correct the predicted state, if the gain values
     * are small then the filter is accurately tracking the system state and the
     * prediction error remains small too.
     * The gain matrix has dp rows and mp columns, where dp is the number of
     * dynamic parameters and mp is the number of measure parameters.
     *
     * @return the Kalman gain matrix
     */
    public Matrix getGain() {
        return gain;
    }

    /**
     * Sets the Kalman gain matrix (K(k)): K(k)=P'(k)*Ht*inv(H*P'(k)*Ht+R).
     * This matrix is used to correct the predicted state, if the gain values
     * are small then the filter is accurately tracking the system state and the
     * prediction error remains small too.
     * The gain matrix must have dp rows and mp columns, where dp is the number
     * of dynamic parameters and mp is the number of measure parameters set for
     * this Kalman filter instance.
     * This setter method can be used for initial setup purposes, however this
     * matrix rarely needs to be set, and instead it is better to let the filter
     * converge to the actual system state.
     *
     * @param gain new gain matrix
     * @throws IllegalArgumentException if provided matrix does not have dp rows
     *                                  and mp columns
     */
    public void setGain(final Matrix gain) {
        if (gain.getRows() != dp || gain.getColumns() != mp) {
            throw new IllegalArgumentException("Wrong matrix size");
        }
        this.gain = gain;
    }

    /**
     * Obtains the posteriori error estimate covariance matrix
     * (P(k)): P(k)=(I-K(k)*H)*P'(k).
     * It is a square symmetric matrix having dp rows and columns, where dp
     * is the number of dynamic parameters of the system state
     * <p>
     * The returned matrix is the internal one, and later calls to <code>predict</code> or <code>correct</code>
     * overwrite it. Between <code>predict</code> and <code>correct</code> it holds the predicted error covariance.
     * The values computed by those methods are exactly symmetric.
     *
     * @return the posteriori error estimate covariance matrix
     */
    public Matrix getErrorCovPost() {
        return errorCovPost;
    }

    /**
     * Sets the posteriori error estimate covariance matrix
     * (P(k)): P(k)=(I-K(k)*H)*P'(k).
     * Provided matrix must be square and symmetric having dp rows and columns,
     * where dp is the number of the dynamic parameters of the system state set
     * for this Kalman filter instance.
     * This setter method can be used for initial setup purposes, however this
     * value will rarely need to be set, and instead the getter method will be
     * used to obtain the error of the posteriori system state once the filter
     * converges
     *
     * @param errorCovPost new posteriori error estimate covariance matrix
     * @throws IllegalArgumentException if provided matrix does not have dp rows
     *                                  and columns, or it is not symmetric
     */
    public void setErrorCovPost(final Matrix errorCovPost) {
        if (errorCovPost.getRows() != dp || errorCovPost.getColumns() != dp || !Utils.isSymmetric(errorCovPost)) {
            throw new IllegalArgumentException();
        }
        this.errorCovPost = copyIfInnovationCov(errorCovPost);
    }

    /**
     * Copies provided matrix if it is the internal innovation covariance. Otherwise, each correction would overwrite
     * the covariance that is being set.
     *
     * @param covariance covariance matrix to be set.
     * @return a copy of the matrix if it is the innovation covariance of this filter, the same matrix otherwise.
     */
    private Matrix copyIfInnovationCov(final Matrix covariance) {
        return covariance == innovationCov ? new Matrix(covariance) : covariance;
    }

    /**
     * Updates the a posteriori error covariance with the Joseph form
     * P=(I-K*H)*P'*(I-K*H)t+K*R*Kt. Temporary matrix 4 must contain Kt. Temporary matrices are reused, so that no
     * matrix is allocated.
     *
     * @throws WrongSizeException if a matrix has an invalid size.
     */
    private void updateErrorCovPostWithJosephForm() throws WrongSizeException {
        // temp1 = I - K*H
        gain.multiply(measurementMatrix, temp1);
        temp1.multiplyByScalar(-1.0);
        for (var i = 0; i < dp; i++) {
            temp1.setElementAt(i, i, temp1.getElementAt(i, i) + 1.0);
        }

        // temp1 = (I - K*H)*P'*(I - K*H)t
        temp1.multiply(errorCovPre, temp7);
        temp1.transpose(errorCovPost);
        temp7.multiply(errorCovPost, temp1);

        // P = K*R*Kt + temp1
        gain.multiply(measurementNoiseCov, temp8);
        temp8.multiply(temp4, errorCovPost);
        errorCovPost.add(temp1);
    }

    /**
     * Computes the Gaussian log-likelihood of the last innovation given its covariance.
     *
     * @return log-likelihood, or {@code NaN} if the innovation covariance is not positive definite.
     * @throws AlgebraException if the linear system cannot be solved.
     */
    private double computeLogLikelihood() throws AlgebraException {
        // the sign of the determinant is not enough: a matrix with two negative eigenvalues has a positive one
        if (!Utils.isSymmetricPositiveDefinite(innovationCov, mp, 0.0, luBuffer)) {
            return Double.NaN;
        }

        System.arraycopy(innovationCov.getBuffer(), 0, luBuffer, 0, mp * mp);
        System.arraycopy(innovation.getBuffer(), 0, solution, 0, mp);
        InPlaceLU.decompose(luBuffer, mp, pivot);

        // ln|S| = sum(ln|u_ii|): adding logarithms cannot overflow, unlike the determinant
        var logDeterminant = 0.0;
        for (var i = 0; i < mp; i++) {
            logDeterminant += Math.log(Math.abs(luBuffer[i + i * mp]));
        }

        // solution = inv(S)*y
        InPlaceLU.luSolveInPlace(luBuffer, mp, pivot, solution);

        var squaredDistance = 0.0;
        final var buffer = innovation.getBuffer();
        for (var i = 0; i < mp; i++) {
            squaredDistance += buffer[i] * solution[i];
        }

        return -ONE_HALF * (mp * LOG_2_PI + logDeterminant + squaredDistance);
    }
}
