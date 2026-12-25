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

import com.irurueta.numerical.EvaluationException;

/**
 * Evaluator of the function fitted by a {@link BlockLevenbergMarquardtGroupFitter}. The function has a single output,
 * and each sample depends on some of the common parameters and on the parameters of its block.
 */
public interface BlockLevenbergMarquardtGroupFunctionEvaluator {

    /**
     * Gets number of dimensions of the input points.
     *
     * @return number of dimensions.
     */
    int getNumberOfDimensions();

    /**
     * Creates the initial values of all parameters: the common ones first, followed by those of each block in order.
     *
     * @return initial parameters.
     */
    double[] createInitialParametersArray();

    /**
     * Evaluates the function at a sample, along with its derivatives.
     * <p>
     * Arrays are reused between calls, so every derivative must be written, including those that are zero.
     *
     * @param group             position of the group of the sample.
     * @param i                 position of the sample within its group.
     * @param block             position of the block of the sample among all blocks.
     * @param point             input point of the sample.
     * @param commonParams      values of the common parameters used by the sample, in the order given by the group.
     * @param blockParams       values of the parameters of the block of the sample.
     * @param commonDerivatives array where the derivatives respect to the common parameters used by the sample must be
     *                          stored, in the order given by the group.
     * @param blockDerivatives  array where the derivatives respect to the parameters of the block must be stored.
     * @return value of the function.
     * @throws EvaluationException if the function cannot be evaluated.
     */
    double evaluate(int group, int i, int block, double[] point, double[] commonParams, double[] blockParams,
                    double[] commonDerivatives, double[] blockDerivatives) throws EvaluationException;
}
