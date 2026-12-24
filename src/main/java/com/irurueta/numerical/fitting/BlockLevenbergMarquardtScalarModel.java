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
import com.irurueta.numerical.EvaluationException;

/**
 * Model of the block Levenberg-Marquardt solver for functions returning a single scalar value for each sample. The
 * function receives the position of the sample, so that it can obtain its input data.
 */
final class BlockLevenbergMarquardtScalarModel extends BaseBlockLevenbergMarquardtModel<double[]> {

    /**
     * Measured values.
     */
    private final double[] y;

    /**
     * Evaluator of the function being fitted.
     */
    private final Function function;

    /**
     * Derivatives of the function respect to the common parameters at last evaluated sample.
     */
    private double[] commonDerivatives;

    /**
     * Function value at last evaluated sample.
     */
    private double ymod;

    /**
     * Constructor. The array is not copied.
     *
     * @param y        measured values.
     * @param function evaluator of the function being fitted.
     */
    BlockLevenbergMarquardtScalarModel(final double[] y, final Function function) {
        this.y = y;
        this.function = function;
    }

    /**
     * Allocates the buffers for a block structure.
     *
     * @param structure block structure of the problem.
     * @throws AlgebraException if matrices cannot be created.
     */
    @Override
    public void initialize(final BlockLevenbergMarquardtSolver.BlockStructure structure) throws AlgebraException {
        commonDerivatives = new double[structure.getNumberOfCommonParameters()];
        super.initialize(structure);
    }

    /**
     * Gets number of output values of the function.
     *
     * @return number of outputs, which is always 1.
     */
    @Override
    public int getNumberOfOutputs() {
        return 1;
    }

    /**
     * Gets residual of the last evaluated sample.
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
     * Gets derivative of the last evaluated sample respect to a common parameter.
     *
     * @param output    output position.
     * @param parameter position of the parameter among the common ones.
     * @return derivative.
     */
    @Override
    public double getCommonDerivative(final int output, final int parameter) {
        return commonDerivatives[parameter];
    }

    /**
     * Gets derivative respect to a parameter of the block of the last evaluated sample.
     *
     * @param output    output position.
     * @param parameter position of the parameter within its block.
     * @return derivative.
     */
    @Override
    public double getBlockDerivative(final int output, final int parameter) {
        return getLastBlockDerivatives()[parameter];
    }

    /**
     * Creates the array of derivatives respect to the parameters of a block.
     *
     * @param size number of parameters of the block.
     * @return array of block derivatives.
     */
    @Override
    double[] createBlockDerivatives(final int size) {
        return new double[size];
    }

    /**
     * Evaluates the function being fitted at sample i.
     *
     * @param i           sample position.
     * @param block       position of the block of the sample.
     * @param common      common parameters.
     * @param params      parameters of the block of the sample.
     * @param derivatives array where derivatives respect to the block parameters are stored.
     * @throws AlgebraException    if there are numerical instabilities.
     * @throws EvaluationException if function evaluation fails.
     */
    @Override
    void evaluateSample(final int i, final int block, final double[] common, final double[] params,
                        final double[] derivatives) throws AlgebraException, EvaluationException {
        ymod = function.evaluate(i, block, common, params, commonDerivatives, derivatives);
    }

    /**
     * Evaluates the function being fitted at a sample.
     */
    @FunctionalInterface
    interface Function {

        /**
         * Evaluates the function at i-th sample.
         *
         * @param i                 sample position.
         * @param block             position of the block of the sample.
         * @param commonParams      common parameters.
         * @param blockParams       parameters of the block of the sample.
         * @param commonDerivatives array where derivatives respect to each common parameter are stored.
         * @param blockDerivatives  array where derivatives respect to each block parameter are stored.
         * @return function value.
         * @throws AlgebraException    if there are numerical instabilities.
         * @throws EvaluationException if function evaluation fails.
         */
        double evaluate(int i, int block, double[] commonParams, double[] blockParams, double[] commonDerivatives,
                        double[] blockDerivatives) throws AlgebraException, EvaluationException;
    }
}
