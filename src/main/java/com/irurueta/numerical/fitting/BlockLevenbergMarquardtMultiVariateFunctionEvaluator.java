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

import com.irurueta.algebra.Matrix;
import com.irurueta.numerical.EvaluationException;

/**
 * Interface to evaluate non-linear multi variate and multidimensional functions whose parameters are split into a set
 * of common parameters, shared by all samples, and a number of independent blocks, where each sample depends on the
 * common parameters and on the parameters of a single block.
 * <p>
 * Parameters are stored in a single array, with the common parameters first, followed by the parameters of each block
 * in order.
 * <p>
 * The arrays and matrices provided to {@link #evaluate} are reused between calls. Implementations must write every
 * element of the result and of both Jacobians on each call, and must not keep a reference to any of them.
 */
public interface BlockLevenbergMarquardtMultiVariateFunctionEvaluator {

    /**
     * Number of dimensions of points (i.e. length of input points arrays) evaluated by this function evaluator.
     *
     * @return number of dimensions of points.
     */
    int getNumberOfDimensions();

    /**
     * Number of variables of function f. This is equal to the length of the array obtained as function evaluations.
     *
     * @return number of variables of function f.
     */
    int getNumberOfVariables();

    /**
     * Creates array where estimated parameters will be stored.
     * This array MUST contain the initial guessed solution for the Levenberg-Marquardt algorithm: common parameters
     * first, then the parameters of each block in order.
     *
     * @return array where estimated parameters will be stored.
     */
    double[] createInitialParametersArray();

    /**
     * Evaluates the function at the provided point using the provided parameters, along with its Jacobians respect to
     * the common parameters and respect to the parameters of the block of the sample.
     *
     * @param i              number of sample being evaluated.
     * @param block          position of the block the sample belongs to.
     * @param point          point where function will be evaluated.
     * @param result         result of function evaluation. Its length is equal to the number of function variables.
     * @param commonParams   current estimation of the common parameters.
     * @param blockParams    current estimation of the parameters of the block.
     * @param commonJacobian partial derivatives of each function variable respect to each common parameter. Its size
     *                       is number of variables x number of common parameters.
     * @param blockJacobian  partial derivatives of each function variable respect to each parameter of the block. Its
     *                       size is number of variables x size of the block.
     * @throws EvaluationException raised if something failed during the evaluation.
     */
    void evaluate(int i, int block, double[] point, double[] result, double[] commonParams, double[] blockParams,
                  Matrix commonJacobian, Matrix blockJacobian) throws EvaluationException;
}
