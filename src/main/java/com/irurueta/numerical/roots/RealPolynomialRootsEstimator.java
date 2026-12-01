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
package com.irurueta.numerical.roots;

import com.irurueta.algebra.Complex;
import com.irurueta.numerical.LockedException;
import com.irurueta.numerical.NotAvailableException;

/**
 * Base class of closed-form polynomial roots estimators that only support
 * real polynomial parameters (first, second and third degree polynomials).
 * This class is not meant to be used directly.
 */
abstract class RealPolynomialRootsEstimator extends PolynomialRootsEstimator {

    /**
     * Array containing real parameters of the polynomial.
     */
    private double[] realPolyParams;

    /**
     * Empty constructor.
     */
    RealPolynomialRootsEstimator() {
        super();
        realPolyParams = null;
    }

    /**
     * Set array of polynomial parameters.
     * Note: This class only supports real polynomial parameters
     *
     * @param polyParams Array containing polynomial parameters.
     * @throws LockedException          Raised if this instance is locked.
     * @throws IllegalArgumentException Raised if the length of the provided
     *                                  array is not valid.
     */
    public void setPolynomialParameters(final double[] polyParams) throws LockedException {
        if (isLocked()) {
            throw new LockedException();
        }
        internalSetPolynomialParameters(polyParams);
    }

    /**
     * Returns array of polynomial parameters.
     * Note: This class only supports real polynomial parameters
     *
     * @return Array of polynomial parameters
     * @throws NotAvailableException Raised if polynomial parameter have not yet
     *                               been provided
     */
    public double[] getRealPolynomialParameters() throws NotAvailableException {
        if (!arePolynomialParametersAvailable()) {
            throw new NotAvailableException();
        }
        return realPolyParams;
    }

    /**
     * Returns boolean indicating whether REAL polynomial parameters have been
     * provided and is available for retrieval.
     * Note: This class only supports real polynomial parameters
     *
     * @return True if available, false otherwise
     */
    @Override
    public boolean arePolynomialParametersAvailable() {
        return realPolyParams != null;
    }

    /**
     * This method will always raise a NotAvailableException because this class
     * only supports REAL polynomial parameters.
     *
     * @return always throws NotAvailableException
     * @throws NotAvailableException always thrown
     */
    @Override
    public Complex[] getPolynomialParameters() throws NotAvailableException {
        throw new NotAvailableException();
    }

    /**
     * This method will always raise an IllegalArgumentException because this
     * class only supports REAL polynomial parameters.
     */
    @Override
    protected void internalSetPolynomialParameters(final Complex[] polyParams) {
        // complex values are not supported
        throw new IllegalArgumentException();
    }

    /**
     * Indicates whether provided array contains the parameters of a polynomial
     * of the degree supported by this estimator.
     *
     * @param polyParams Array containing polynomial parameters.
     * @return True if parameters are valid, false otherwise.
     */
    abstract boolean isValidPolynomial(double[] polyParams);

    /**
     * Returns real polynomial parameters without checking whether they are
     * available.
     *
     * @return Array of polynomial parameters, or null if not available.
     */
    final double[] getRealPolyParams() {
        return realPolyParams;
    }

    /**
     * Internal method to set array of polynomial parameters.
     * Note: This class only supports real polynomial parameters
     * This method does not check if this instance is locked.
     *
     * @param polyParams Array containing polynomial parameters.
     * @throws IllegalArgumentException Raised if the length of the provided
     *                                  array is not valid.
     */
    final void internalSetPolynomialParameters(final double[] polyParams) {
        if (!isValidPolynomial(polyParams)) {
            throw new IllegalArgumentException();
        }

        this.realPolyParams = polyParams;
    }
}
