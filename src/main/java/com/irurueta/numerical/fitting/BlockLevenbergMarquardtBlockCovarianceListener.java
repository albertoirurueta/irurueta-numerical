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
 * Receives the covariances of each block computed by a {@link BlockLevenbergMarquardtGroupFitter}, so that they do not
 * need to be all kept in memory.
 */
public interface BlockLevenbergMarquardtBlockCovarianceListener {

    /**
     * Called once per block, in order, after the fit converges. The matrices are new on each call, so they can be kept.
     *
     * @param block            position of the block.
     * @param blockCovar       covariance of the parameters of the block (size x size).
     * @param blockCommonCovar covariance between the parameters of the block and the common parameters, having a row
     *                         for each parameter of the block and a column for every common parameter.
     * @throws EvaluationException if the covariances cannot be processed. In this case the fit fails.
     */
    void onBlockCovariance(int block, Matrix blockCovar, Matrix blockCommonCovar) throws EvaluationException;
}
