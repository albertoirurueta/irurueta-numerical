/*
 * Copyright (C) 2012 Alberto Irurueta Carro (alberto@irurueta.com)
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
package com.irurueta.numerical.optimization;

import com.irurueta.numerical.GradientFunctionEvaluatorListener;
import com.irurueta.numerical.LockedException;
import com.irurueta.numerical.MultiDimensionFunctionEvaluatorListener;
import com.irurueta.numerical.NotAvailableException;
import com.irurueta.numerical.NotReadyException;

/**
 * This class searches for a multi dimension function local minimum.
 * The local minimum is searched by starting the algorithm at a start point
 * and a given direction which should be close and point to the local minimum to
 * be found to achieve the best accuracy with the lowest number of iterations.
 * NOTE: this algorithm might not have proper convergence in some situations,
 * but it is ensured to provide faster convergence than other algorithms such
 * as Brent because gradient information is also provided.
 * The implementation of this class is based on Numerical Recipes 3rd ed.
 * Section 10.8 page 515.
 */
public class ConjugateGradientMultiOptimizer extends LineMultiOptimizer {
    /**
     * Constant defining default tolerance or accuracy to be achieved on the
     * minimum being estimated by this class.
     */
    public static final double DEFAULT_TOLERANCE = 3e-8;

    /**
     * Minimum allowed tolerance value.
     */
    public static final double MIN_TOLERANCE = ConjugateGradientHelper.MIN_TOLERANCE;

    /**
     * Maximum allowed iterations.
     */
    public static final int ITMAX = ConjugateGradientHelper.ITMAX;

    /**
     * Constant defining a value to be considered as machine precision.
     */
    public static final double EPS = ConjugateGradientHelper.EPS;

    /**
     * Convergence criterion for the zero gradient test.
     */
    public static final double GTOL = ConjugateGradientHelper.GTOL;

    /**
     * Defines whether Polak-Ribiere is used if true, otherwise Fletcher-Reeves
     * will be used.
     */
    public static final boolean DEFAULT_USE_POLAK_RIBIERE = true;

    /**
     * Helper holding the settings and the iteration of the conjugate gradient
     * algorithm.
     */
    private final ConjugateGradientHelper helper;

    /**
     * Listener to obtain gradient values for the multi dimension function being
     * evaluated.
     * If the gradient is unknown (e.g. doesn't have a closed expression), the
     * provided listener could use a GradientEstimator to obtain one.
     */
    private GradientFunctionEvaluatorListener gradientListener;

    /**
     * Empty constructor.
     */
    public ConjugateGradientMultiOptimizer() {
        super();
        helper = new ConjugateGradientHelper(DEFAULT_TOLERANCE, DEFAULT_USE_POLAK_RIBIERE);
        gradientListener = null;
    }

    /**
     * Constructor.
     *
     * @param listener         Listener to evaluate a multi-dimension function.
     * @param gradientListener Listener to obtain gradient value for the
     *                         multi-dimension function being evaluated.
     * @param point            Start point where algorithm will be started. Start point
     *                         should be close to the local minimum to be found. Provided array must
     *                         have a length equal to the number of dimensions of the function being
     *                         evaluated, otherwise and exception will be raised when searching for the
     *                         minimum.
     * @param direction        Direction to start looking for a minimum. Provided array
     *                         must have the same length as the number of dimensions of the function
     *                         being evaluated. Provided direction is considered as a vector pointing
     *                         to the minimum to be found.
     * @param tolerance        Tolerance or accuracy to be expected on estimated local
     *                         minimum.
     * @param usePolakRibiere  True if Polak-Ribiere method is used, otherwise
     *                         Fletcher-Reeves will be used.
     * @throws IllegalArgumentException Raised if provided point and direction
     *                                  don't have the same length or if provided tolerance is negative.
     */
    public ConjugateGradientMultiOptimizer(
            final MultiDimensionFunctionEvaluatorListener listener,
            final GradientFunctionEvaluatorListener gradientListener, final double[] point, final double[] direction,
            final double tolerance, final boolean usePolakRibiere) {
        super(listener, point, direction);
        helper = new ConjugateGradientHelper(tolerance, usePolakRibiere);
        this.gradientListener = gradientListener;
    }

    /**
     * Constructor.
     *
     * @param listener         Listener to evaluate a multidimensional function.
     * @param gradientListener Listener to obtain gradient value for the
     *                         multidimensional function being evaluated.
     * @param point            Start point where algorithm will be started. Start point
     *                         should be close to the local minimum to be found. Provided array must
     *                         have a length equal to the number of dimensions of the function being
     *                         evaluated, otherwise and exception will be raised when searching for the
     *                         minimum.
     * @param tolerance        Tolerance or accuracy to be expected on estimated local
     *                         minimum.
     * @param usePolakRibiere  True if Polak-Ribiere method is used, otherwise
     *                         Fletcher-Reeves will be used.
     * @throws IllegalArgumentException Raised if tolerance is negative.
     */
    public ConjugateGradientMultiOptimizer(
            final MultiDimensionFunctionEvaluatorListener listener,
            final GradientFunctionEvaluatorListener gradientListener, final double[] point, final double tolerance,
            final boolean usePolakRibiere) {
        super(listener);
        internalSetStartPoint(point);
        helper = new ConjugateGradientHelper(tolerance, usePolakRibiere);
        this.gradientListener = gradientListener;
    }

    /**
     * This function estimates a function minimum.
     * Implementations of this class will usually search a local minimum close
     * to a start point and will start looking into provided start direction.
     * Minimization of a function f. Input consists of an initial starting point
     * p. The initial matrix xi, whose columns contain the initial set of
     * directions, is set to the identity. Returned is the best point found, at
     * which point fret is the minimum function value and iter is the number of
     * iterations taken.
     *
     * @throws LockedException       Raised if this instance is locked, because
     *                               estimation is being computed.
     * @throws NotReadyException     Raised if this instance is not ready, because
     *                               a listener, a gradient listener and a start point haven't been provided.
     * @throws OptimizationException Raised if the algorithm failed because of
     *                               lack of convergence or because function couldn't be evaluated.
     */
    @Override
    public void minimize() throws LockedException, NotReadyException, OptimizationException {
        xi = ConjugateGradientHelper.start(this, p, xi, isDirectionAvailable());
        helper.minimize(this, gradientListener, p, xi, this::linmin, false);
    }

    /**
     * Returns boolean indicating whether this instance is ready to start the
     * estimation of a local minimum.
     * An instance is ready once a listener, a gradient listener and a start
     * point are provided.
     *
     * @return True if this instance is ready, false otherwise.
     */
    @Override
    public boolean isReady() {
        return isListenerAvailable() && isGradientListenerAvailable() && isStartPointAvailable();
    }

    /**
     * Returns tolerance or accuracy to be expected on estimated local minimum.
     *
     * @return Tolerance or accuracy to be expected on estimated local minimum.
     */
    public double getTolerance() {
        return helper.getTolerance();
    }

    /**
     * Sets tolerance or accuracy to be expected on estimated local minimum.
     *
     * @param tolerance Tolerance or accuracy to be expected on estimated local
     *                  minimum.
     * @throws LockedException          Raised if this instance is locked.
     * @throws IllegalArgumentException Raised if provided tolerance is
     *                                  negative.
     */
    public void setTolerance(final double tolerance) throws LockedException {
        ConjugateGradientHelper.checkNotLocked(this);
        helper.setTolerance(tolerance);
    }

    /**
     * Returns gradient listener in charge of obtaining gradient values for the
     * function to be evaluated.
     *
     * @return Gradient listener.
     * @throws NotAvailableException Raised if gradient listener has not yet
     *                               been provided.
     */
    public GradientFunctionEvaluatorListener getGradientListener() throws NotAvailableException {
        if (!isGradientListenerAvailable()) {
            throw new NotAvailableException();
        }
        return gradientListener;
    }

    /**
     * Sets gradient listener in charge of obtaining gradient values for the
     * function to be evaluated.
     *
     * @param gradientListener Gradient listener.
     * @throws LockedException Raised if this instance is locked.
     */
    public void setGradientListener(final GradientFunctionEvaluatorListener gradientListener) throws LockedException {
        ConjugateGradientHelper.checkNotLocked(this);

        this.gradientListener = gradientListener;
    }

    /**
     * Returns boolean indicating whether a gradient listener has already been
     * provided and is available for retrieval.
     *
     * @return True if available, false otherwise.
     */
    public boolean isGradientListenerAvailable() {
        return gradientListener != null;
    }

    /**
     * Returns boolean indicating whether Polak-Ribiere method is used or
     * Fletcher-Reeves is used instead.
     *
     * @return If true, Polak-Ribiere method is used, otherwise Fletcher-Reeves
     * is used.
     */
    public boolean isPolakRibiereEnabled() {
        return helper.isPolakRibiereEnabled();
    }

    /**
     * Sets boolean indicating whether Polak-Ribiere method or Fletcher-Reeves
     * method is used.
     * If provided value is true, Polak-Ribiere method will be used, otherwise
     * Flecther-Reeves method will be used.
     *
     * @param useIt Boolean to determine method.
     * @throws LockedException Raised if this instance is locked.
     */
    public void setUsePolakRibiere(final boolean useIt) throws LockedException {
        ConjugateGradientHelper.checkNotLocked(this);
        helper.setUsePolakRibiere(useIt);
    }

    /**
     * Sets start point where local minimum is searched nearby.
     *
     * @param point Start point to search for a local minimum.
     * @throws LockedException Raised if this instance is locked.
     */
    public void setStartPoint(final double[] point) throws LockedException {
        ConjugateGradientHelper.checkNotLocked(this);
        internalSetStartPoint(point);
    }

    /**
     * Return number of iterations that were needed to estimate a minimum.
     *
     * @return number of iterations that were needed.
     */
    public int getIterations() {
        return helper.getIterations();
    }

    /**
     * Internal method to set start point where local minimum is searched
     * nearby.
     * This method does not check whether this instance is locked.
     *
     * @param point Start point to search for a local minimum.
     */
    private void internalSetStartPoint(final double[] point) {
        p = point;
    }
}
