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
import com.irurueta.algebra.SingularValueDecomposer;

/**
 * Singular value decomposition based linear least squares solution shared by SVD linear fitters.
 */
final class SvdLinearSolver {

    /**
     * Constructor.
     */
    private SvdLinearSolver() {
    }

    /**
     * Solves the weighted linear least squares problem aa * a = b using SVD and computes covariance of the
     * solution.
     *
     * @param aa    design matrix, already weighted by the inverse of standard deviations.
     * @param b     expected values, already weighted by the inverse of standard deviations.
     * @param tol   tolerance to define convergence threshold for SVD.
     * @param a     array where estimated parameters are stored.
     * @param covar matrix where covariance of estimated parameters is stored.
     * @return chi square value.
     * @throws AlgebraException if there are numerical instabilities.
     */
    static double solve(
            final Matrix aa, final double[] b, final double tol, final double[] a, final Matrix covar)
            throws AlgebraException {
        final var ndat = aa.getRows();
        final var ma = aa.getColumns();

        int i;
        int j;
        int k;
        double sum;
        final double thresh;
        final var svd = new SingularValueDecomposer(aa);
        svd.decompose();
        thresh = (tol > 0.0 ? tol * svd.getSingularValues()[0] : -1.0);
        svd.solve(b, thresh, a);
        var chisq = 0.0;
        for (i = 0; i < ndat; i++) {
            sum = 0.0;
            for (j = 0; j < ma; j++) {
                sum += aa.getElementAt(i, j) * a[j];
            }
            chisq += Math.pow(sum - b[i], 2.0);
        }
        for (i = 0; i < ma; i++) {
            for (j = 0; j < i + 1; j++) {
                sum = 0.0;
                final var w = svd.getSingularValues();
                final var tsh = svd.getNegligibleSingularValueThreshold();
                final var v = svd.getV();
                for (k = 0; k < ma; k++) {
                    if (w[k] > tsh) {
                        sum += v.getElementAt(i, k) * v.getElementAt(j, k) / Math.pow(w[k], 2.0);
                    }
                }
                covar.setElementAt(j, i, sum);
                covar.setElementAt(i, j, sum);
            }
        }
        return chisq;
    }
}
