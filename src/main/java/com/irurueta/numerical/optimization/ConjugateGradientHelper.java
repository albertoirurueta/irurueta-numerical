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

import com.irurueta.numerical.EvaluationException;
import com.irurueta.numerical.GradientFunctionEvaluatorListener;
import com.irurueta.numerical.LockedException;
import com.irurueta.numerical.MultiDimensionFunctionEvaluatorListener;
import com.irurueta.numerical.NotReadyException;

/**
 * Package-private helper holding the settings and the iteration shared by the
 * conjugate gradient multi dimension optimizers (with and without derivative
 * line minimization).
 * The implementation is based on Numerical Recipes 3rd ed. Section 10.8
 * page 515.
 */
final class ConjugateGradientHelper {

    /**
     * Minimum allowed tolerance value.
     */
    static final double MIN_TOLERANCE = 0.0;

    /**
     * Maximum allowed iterations.
     */
    static final int ITMAX = 200;

    /**
     * Constant defining a value to be considered as machine precision.
     */
    static final double EPS = 1e-18;

    /**
     * Convergence criterion for the zero gradient test.
     */
    static final double GTOL = 1e-8;

    /**
     * The fractional tolerance in the function value such that failure to
     * decrease by more than this amount on one iteration signals done-ness.
     */
    private double tolerance;

    /**
     * Boolean indicating whether Polak-Ribiere method is used if true,
     * otherwise Fletcher-Reeves will be used.
     */
    private boolean usePolakRibiere;

    /**
     * Number of iterations that were needed to estimate a minimum.
     */
    private int iter;

    /**
     * Value of the function at the minimum.
     */
    private double fret;

    /**
     * Constructor.
     *
     * @param tolerance       tolerance or accuracy to be expected on estimated local minimum.
     * @param usePolakRibiere true if Polak-Ribiere method is used, otherwise
     *                        Fletcher-Reeves will be used.
     * @throws IllegalArgumentException if provided tolerance is negative.
     */
    ConjugateGradientHelper(final double tolerance, final boolean usePolakRibiere) {
        setTolerance(tolerance);
        this.usePolakRibiere = usePolakRibiere;
        iter = 0;
    }

    /**
     * Returns tolerance or accuracy to be expected on estimated local minimum.
     *
     * @return tolerance.
     */
    double getTolerance() {
        return tolerance;
    }

    /**
     * Sets tolerance or accuracy to be expected on estimated local minimum.
     *
     * @param newTolerance tolerance to be set.
     * @throws IllegalArgumentException if provided tolerance is negative.
     */
    void setTolerance(final double newTolerance) {
        if (newTolerance < MIN_TOLERANCE) {
            throw new IllegalArgumentException();
        }
        tolerance = newTolerance;
    }

    /**
     * Indicates whether Polak-Ribiere method is used or Fletcher-Reeves is
     * used instead.
     *
     * @return true if Polak-Ribiere is used, false if Fletcher-Reeves is used.
     */
    boolean isPolakRibiereEnabled() {
        return usePolakRibiere;
    }

    /**
     * Sets whether Polak-Ribiere method or Fletcher-Reeves method is used.
     *
     * @param useIt true to use Polak-Ribiere, false to use Fletcher-Reeves.
     */
    void setUsePolakRibiere(final boolean useIt) {
        usePolakRibiere = useIt;
    }

    /**
     * Sets tolerance of provided optimizer, checking first that it is not locked.
     *
     * @param optimizer    optimizer owning this helper.
     * @param newTolerance tolerance to be set.
     * @throws LockedException          if optimizer is locked.
     * @throws IllegalArgumentException if provided tolerance is negative.
     */
    void setTolerance(final Optimizer optimizer, final double newTolerance) throws LockedException {
        checkNotLocked(optimizer);
        setTolerance(newTolerance);
    }

    /**
     * Sets whether provided optimizer uses Polak-Ribiere or Fletcher-Reeves,
     * checking first that it is not locked.
     *
     * @param optimizer optimizer owning this helper.
     * @param useIt     true to use Polak-Ribiere, false to use Fletcher-Reeves.
     * @throws LockedException if optimizer is locked.
     */
    void setUsePolakRibiere(final Optimizer optimizer, final boolean useIt) throws LockedException {
        checkNotLocked(optimizer);
        setUsePolakRibiere(useIt);
    }

    /**
     * Returns number of iterations that were needed to estimate a minimum.
     *
     * @return number of iterations.
     */
    int getIterations() {
        return iter;
    }

    /**
     * Returns value of the function at the minimum.
     *
     * @return value of the function at the minimum.
     */
    double getFret() {
        return fret;
    }

    /**
     * Checks that provided optimizer is not locked.
     *
     * @param optimizer optimizer to be checked.
     * @throws LockedException if optimizer is locked.
     */
    static void checkNotLocked(final Optimizer optimizer) throws LockedException {
        if (optimizer.isLocked()) {
            throw new LockedException();
        }
    }

    /**
     * Checks that provided optimizer can start a minimization, locks it and
     * prepares the direction array.
     *
     * @param optimizer          optimizer to be locked.
     * @param p                  start point.
     * @param xi                 current direction array (only used if available).
     * @param directionAvailable true if a direction was provided by the user.
     * @return direction array to be used, having the same length as the start point.
     * @throws LockedException   if optimizer is already locked.
     * @throws NotReadyException if optimizer is not ready.
     */
    static double[] start(
            final MultiOptimizer optimizer, final double[] p, final double[] xi, final boolean directionAvailable)
            throws LockedException, NotReadyException {
        if (optimizer.isLocked()) {
            throw new LockedException();
        }
        if (!optimizer.isReady()) {
            throw new NotReadyException();
        }

        optimizer.locked = true;

        final var n = p.length;
        if (!directionAvailable || xi.length != n) {
            return new double[n];
        }
        return xi;
    }

    /**
     * Runs conjugate gradient minimization on an optimizer previously locked
     * by {@link #start(MultiOptimizer, double[], double[], boolean)}, unlocks it
     * and stores the result in it.
     * Provided start point and direction arrays are updated in place.
     *
     * @param optimizer            optimizer being minimized.
     * @param gradientListener     listener to evaluate the gradient of the function.
     * @param p                    start point, updated with the minimum found.
     * @param xi                   direction, updated during the minimization.
     * @param lineMinimizer        line minimization along the current point and direction.
     * @throws OptimizationException if the function or its gradient cannot be evaluated, or if too many iterations
     *                               were needed.
     */
    void minimize(
            final MultiOptimizer optimizer, final GradientFunctionEvaluatorListener gradientListener,
            final double[] p, final double[] xi, final LineMinimizer lineMinimizer)
            throws OptimizationException {
        try {
            final boolean validResult;
            try {
                validResult = iterate(optimizer, gradientListener, p, xi, lineMinimizer);
            } catch (final EvaluationException e) {
                throw new OptimizationException(e);
            }

            if (!validResult) {
                // too many iterations
                throw new OptimizationException();
            }
        } finally {
            optimizer.locked = false;
        }

        // set result
        optimizer.xmin = p;
        optimizer.resultAvailable = true;
        optimizer.fmin = fret;
    }

    /**
     * Performs the conjugate gradient iterations.
     *
     * @param optimizer            optimizer being minimized, notified each time an iteration completes.
     * @param gradientListener     listener to evaluate the gradient of the function.
     * @param p                    start point, updated with the minimum found.
     * @param xi                   direction, updated during the minimization.
     * @param lineMinimizer        line minimization along the current point and direction.
     * @return true if a minimum was found, false if too many iterations were done.
     * @throws EvaluationException if the function or its gradient cannot be evaluated.
     */
    private boolean iterate(
            final MultiOptimizer optimizer, final GradientFunctionEvaluatorListener gradientListener,
            final double[] p, final double[] xi, final LineMinimizer lineMinimizer)
            throws EvaluationException {
        final MultiDimensionFunctionEvaluatorListener listener = optimizer.listener;
        final var n = p.length;
        var validResult = false;

        double gg;
        double dgg;

        final var g = new double[n];
        final var h = new double[n];

        var fp = listener.evaluate(p);
        gradientListener.evaluateGradient(p, xi);

        for (var j = 0; j < n; j++) {
            g[j] = -xi[j];
            h[j] = g[j];
            xi[j] = h[j];
        }
        for (var its = 0; its < ITMAX; its++) {
            iter = its;
            fret = lineMinimizer.linmin();
            if (2.0 * Math.abs(fret - fp) <= tolerance * (Math.abs(fret) + Math.abs(fp) + EPS)) {
                // minimum found
                validResult = true;
                notifyIterationCompleted(optimizer, its);
                break;
            }

            fp = fret;

            gradientListener.evaluateGradient(p, xi);

            var test = 0.0;
            final var den = Math.max(Math.abs(fp), 1.0);
            for (var j = 0; j < n; j++) {
                final var temp = Math.abs(xi[j]) * Math.max(Math.abs(p[j]), 1.0) / den;

                if (temp > test) {
                    test = temp;
                }
            }
            if (test < GTOL) {
                // minimum found
                validResult = true;
                notifyIterationCompleted(optimizer, its);
                break;
            }

            dgg = gg = 0.0;
            for (var j = 0; j < n; j++) {
                gg += g[j] * g[j];

                if (usePolakRibiere) {
                    // This statement for Polak-Ribiere: (gradNew - gradOld) . gradNew,
                    // since xi holds the new gradient and g the negated old one
                    dgg += (xi[j] + g[j]) * xi[j];
                } else {
                    // This statement for Fletcher-Reeves
                    dgg += xi[j] * xi[j];
                }
            }

            if (gg == 0.0) {
                // minimum found
                validResult = true;
                notifyIterationCompleted(optimizer, its);
                break;
            }

            final var gam = dgg / gg;
            for (var j = 0; j < n; j++) {
                g[j] = -xi[j];
                h[j] = g[j] + gam * h[j];
                xi[j] = h[j];
            }

            notifyIterationCompleted(optimizer, its);
        }

        return validResult;
    }

    /**
     * Notifies the iteration completed listener of provided optimizer, if any.
     *
     * @param optimizer optimizer being minimized.
     * @param iteration iteration that has just completed.
     */
    private static void notifyIterationCompleted(final MultiOptimizer optimizer, final int iteration) {
        if (optimizer.iterationCompletedListener != null) {
            optimizer.iterationCompletedListener.onIterationCompleted(optimizer, iteration, ITMAX);
        }
    }

    /**
     * Performs a line minimization of the function being optimized along the
     * current point and direction of the optimizer owning this helper.
     */
    interface LineMinimizer {

        /**
         * Minimizes the function along the current point and direction.
         *
         * @return value of the function at the minimum found along the line.
         */
        double linmin();
    }
}
