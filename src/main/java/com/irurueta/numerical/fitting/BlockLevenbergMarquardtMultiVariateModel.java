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

/**
 * Model of the block Levenberg-Marquardt solver for multi variate functions, having one point per row of a matrix, one
 * sample of outputs per row of another matrix and Jacobians stored as matrices.
 */
final class BlockLevenbergMarquardtMultiVariateModel extends BaseBlockLevenbergMarquardtModel<Matrix> {

    /**
     * Evaluator of the function being fitted.
     */
    private final BlockLevenbergMarquardtMultiVariateFunctionEvaluator evaluator;

    /**
     * Input points, one per row.
     */
    private final Matrix x;

    /**
     * Measured values, one sample per row.
     */
    private final Matrix y;

    /**
     * Point of the sample being evaluated.
     */
    private double[] point;

    /**
     * Function evaluation of the sample being evaluated.
     */
    private double[] result;

    /**
     * Jacobian respect to the common parameters.
     */
    private Matrix commonJacobian;

    /**
     * Constructor. The matrices are not copied.
     *
     * @param evaluator evaluator of the function being fitted.
     * @param x         input points, one per row.
     * @param y         measured values, one sample per row.
     */
    BlockLevenbergMarquardtMultiVariateModel(final BlockLevenbergMarquardtMultiVariateFunctionEvaluator evaluator,
                                             final Matrix x, final Matrix y) {
        this.evaluator = evaluator;
        this.x = x;
        this.y = y;
    }

    /**
     * Allocates the buffers for a block structure.
     *
     * @param structure block structure of the problem.
     * @throws AlgebraException if matrices cannot be created.
     */
    @Override
    public void initialize(final BlockLevenbergMarquardtSolver.BlockStructure structure) throws AlgebraException {
        point = new double[x.getColumns()];
        result = new double[evaluator.getNumberOfVariables()];
        commonJacobian = new Matrix(result.length, structure.getNumberOfCommonParameters());
        super.initialize(structure);
    }

    /**
     * Gets number of output values of the function.
     *
     * @return number of outputs.
     */
    @Override
    public int getNumberOfOutputs() {
        return result.length;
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
        return y.getElementAt(i, output) - result[output];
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
        return commonJacobian.getElementAt(output, parameter);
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
        return getLastBlockDerivatives().getElementAt(output, parameter);
    }

    /**
     * Creates the Jacobian respect to the parameters of a block.
     *
     * @param size number of parameters of the block.
     * @return Jacobian having a row for each output and a column for each block parameter.
     * @throws AlgebraException if the matrix cannot be created.
     */
    @Override
    Matrix createBlockDerivatives(final int size) throws AlgebraException {
        return new Matrix(result.length, size);
    }

    /**
     * Evaluates the function being fitted at sample i.
     *
     * @param i           sample position.
     * @param block       position of the block of the sample.
     * @param common      common parameters.
     * @param params      parameters of the block of the sample.
     * @param derivatives Jacobian respect to the block parameters.
     * @throws AlgebraException    if there are numerical instabilities.
     * @throws EvaluationException if function evaluation fails.
     */
    @Override
    void evaluateSample(final int i, final int block, final double[] common, final double[] params,
                        final Matrix derivatives) throws AlgebraException, EvaluationException {
        x.getSubmatrixAsArray(i, 0, i, x.getColumns() - 1, point);
        evaluator.evaluate(i, block, point, result, common, params, commonJacobian, derivatives);
    }
}
