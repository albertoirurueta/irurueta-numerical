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

/**
 * Base model for Levenberg-Marquardt fitters whose function returns a single scalar value for each sample.
 */
final class LevenbergMarquardtScalarModel implements LevenbergMarquardtSolver.Model {

    /**
     * Measured values.
     */
    private final double[] y;

    /**
     * Derivatives of the function respect to each parameter at last evaluated sample.
     */
    private final double[] dyda;

    /**
     * Function value at last evaluated sample.
     */
    private double ymod;

    /**
     * Evaluator of the function being fitted.
     */
    private final Function function;

    /**
     * Temporary column matrix used to compute the information matrix.
     */
    private Matrix tmp1;

    /**
     * Temporary row matrix used to compute the information matrix.
     */
    private Matrix tmp2;

    /**
     * Constructor.
     *
     * @param y                  measured values.
     * @param numberOfParameters number of parameters of the function.
     * @param function           evaluator of the function being fitted.
     */
    LevenbergMarquardtScalarModel(final double[] y, final int numberOfParameters, final Function function) {
        this.y = y;
        this.dyda = new double[numberOfParameters];
        this.function = function;
    }

    /**
     * Gets number of output values of the function.
     *
     * @return number of outputs.
     */
    @Override
    public int getNumberOfOutputs() {
        return 1;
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
        ymod = function.evaluate(i, params, dyda);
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
        return y[i] - ymod;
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
        return dyda[parameter];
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
        if (tmp1 == null) {
            tmp1 = new Matrix(params.length, 1);
            tmp2 = new Matrix(1, params.length);
        }

        evaluate(i, params);

        tmp1.fromArray(dyda);
        tmp2.fromArray(dyda);

        tmp1.multiply(tmp2, result);
    }

    /**
     * Evaluates the function being fitted at a sample.
     */
    @FunctionalInterface
    interface Function {

        /**
         * Evaluates the function at i-th sample.
         *
         * @param i           sample position.
         * @param params      parameters of the function.
         * @param derivatives array where derivatives respect to each parameter are stored.
         * @return function value.
         * @throws AlgebraException    if there are numerical instabilities.
         * @throws EvaluationException if function evaluation fails.
         */
        double evaluate(int i, double[] params, double[] derivatives) throws AlgebraException, EvaluationException;
    }
}
