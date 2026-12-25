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
import com.irurueta.algebra.CholeskyDecomposer;
import com.irurueta.algebra.Matrix;

/**
 * Operations on the symmetric systems shared by the block Levenberg-Marquardt solvers.
 */
final class BlockCholeskyHelper {

    /**
     * Smallest accepted ratio between a squared Cholesky pivot and the diagonal element it comes from. A smaller ratio
     * means that the diagonal element has been cancelled up to rounding errors (a few hundred machine epsilons), so the
     * system is numerically singular. {@link CholeskyDecomposer} only requires strictly positive pivots, which is not
     * enough to detect it.
     */
    private static final double PIVOT_TOLERANCE = 1e-13;

    /**
     * Constructor.
     */
    private BlockCholeskyHelper() {
    }

    /**
     * Copies the lower triangle of a square matrix into its upper triangle.
     *
     * @param matrix matrix to be made symmetric.
     */
    static void mirrorLowerTriangle(final Matrix matrix) {
        for (var j = 1; j < matrix.getRows(); j++) {
            for (var k = 0; k < j; k++) {
                matrix.setElementAt(k, j, matrix.getElementAt(j, k));
            }
        }
    }

    /**
     * Factorises the input matrix of a decomposer and indicates whether it is numerically singular.
     *
     * @param decomposer decomposer having the matrix to be factorised as its input.
     * @param reference  diagonal elements each squared pivot is compared to.
     * @return true if the matrix is not positive definite or is numerically singular.
     * @throws AlgebraException if the matrix cannot be decomposed.
     */
    static boolean isSingular(final CholeskyDecomposer decomposer, final double[] reference)
            throws AlgebraException {
        decomposer.decompose();
        if (!decomposer.isSPD()) {
            return true;
        }

        final var r = decomposer.getR();
        for (var j = 0; j < reference.length; j++) {
            final var pivot = r.getElementAt(j, j);
            // negated comparison so that NaN values are also considered singular
            if (!(pivot * pivot > PIVOT_TOLERANCE * reference[j])) {
                return true;
            }
        }
        return false;
    }
}
