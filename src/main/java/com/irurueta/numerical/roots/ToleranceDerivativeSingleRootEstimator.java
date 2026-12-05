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
package com.irurueta.numerical.roots;

import com.irurueta.numerical.InvalidBracketRangeException;
import com.irurueta.numerical.LockedException;
import com.irurueta.numerical.SingleDimensionFunctionEvaluatorListener;

/**
 * Base class of single root estimators using derivatives that iterate until a given tolerance is achieved.
 * This class is not meant to be used directly.
 */
abstract class ToleranceDerivativeSingleRootEstimator extends DerivativeSingleRootEstimator {

    /**
     * Constant defining default tolerance or accuracy to be achieved on the
     * root being estimated by subclasses.
     */
    static final double DEFAULT_TOLERANCE = RootTolerance.DEFAULT_TOLERANCE;

    /**
     * Minimum allowed tolerance value.
     */
    static final double MIN_TOLERANCE = RootTolerance.MIN_TOLERANCE;

    /**
     * Tolerance value. The algorithm will iterate until the result converges
     * below this value of accuracy or until the maximum number of iterations is
     * achieved (and in such case, convergence will be assumed to have failed).
     */
    private final RootTolerance tolerance;

    /**
     * Empty constructor.
     */
    ToleranceDerivativeSingleRootEstimator() {
        super();
        tolerance = new RootTolerance(DEFAULT_TOLERANCE);
    }

    /**
     * Constructor.
     *
     * @param listener     Listener to evaluate a single dimension function.
     * @param minEvalPoint Minimum value of the bracket.
     * @param maxEvalPoint Maximum value of the bracket.
     * @param tolerance    Tolerance or accuracy to be obtained in estimated root.
     * @throws InvalidBracketRangeException Raised if minEvalPoint is larger or equal than maxEvalPoint.
     * @throws IllegalArgumentException     Raised if tolerance is negative.
     */
    ToleranceDerivativeSingleRootEstimator(
            final SingleDimensionFunctionEvaluatorListener listener, final double minEvalPoint,
            final double maxEvalPoint, final double tolerance) throws InvalidBracketRangeException {
        super(listener, minEvalPoint, maxEvalPoint);
        this.tolerance = new RootTolerance(tolerance);
    }

    /**
     * Constructor.
     *
     * @param listener           Listener to evaluate a single dimension function.
     * @param derivativeListener Listener to evaluate the derivative of the function.
     * @param minEvalPoint       Minimum value of the bracket.
     * @param maxEvalPoint       Maximum value of the bracket.
     * @param tolerance          Tolerance or accuracy to be obtained in estimated root.
     * @throws InvalidBracketRangeException Raised if minEvalPoint is larger or equal than maxEvalPoint.
     * @throws IllegalArgumentException     Raised if tolerance is negative.
     */
    ToleranceDerivativeSingleRootEstimator(
            final SingleDimensionFunctionEvaluatorListener listener,
            final SingleDimensionFunctionEvaluatorListener derivativeListener, final double minEvalPoint,
            final double maxEvalPoint, final double tolerance) throws InvalidBracketRangeException {
        super(listener, derivativeListener, minEvalPoint, maxEvalPoint);
        this.tolerance = new RootTolerance(tolerance);
    }

    /**
     * Returns tolerance value, which is the accuracy to be obtained when a
     * root is estimated.
     * The algorithm will iterate until the result converges below this value of
     * accuracy or until the maximum number of iterations is achieved (and in
     * such case, convergence will be assumed to have failed).
     *
     * @return Tolerance value.
     */
    public double getTolerance() {
        return tolerance.get();
    }

    /**
     * Sets algorithm's tolerance.
     * The algorithm will iterate until the result converges below this value of
     * accuracy or until the maximum number of iterations is achieved (and in
     * such case, convergence will be assumed to have failed).
     *
     * @param tolerance Tolerance or accuracy to be obtained in estimated root.
     * @throws LockedException          Raised if this instance is locked. This instance
     *                                  will be locked while doing some operations. Attempting to change any
     *                                  parameter while being locked will raise this exception.
     * @throws IllegalArgumentException Raised if tolerance is negative.
     */
    public void setTolerance(final double tolerance) throws LockedException {
        if (isLocked()) {
            throw new LockedException();
        }
        this.tolerance.set(tolerance);
    }
}
