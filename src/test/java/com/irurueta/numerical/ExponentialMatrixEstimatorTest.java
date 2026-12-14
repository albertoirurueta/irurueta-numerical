/*
 * Copyright (C) 2023 Alberto Irurueta Carro (alberto@irurueta.com)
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
package com.irurueta.numerical;

import com.irurueta.algebra.ArrayUtils;
import com.irurueta.algebra.Matrix;
import com.irurueta.algebra.Utils;
import com.irurueta.algebra.WrongSizeException;
import com.irurueta.sorting.Sorter;
import com.irurueta.statistics.UniformRandomizer;
import org.junit.jupiter.api.Test;

import java.util.Random;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;

/**
 * Unit tests for {@link ExponentialMatrixEstimator}.
 */
class ExponentialMatrixEstimatorTest {

    /**
     * Maximum size of random matrices.
     */
    private static final int SIZE = 4;

    /**
     * Minimum random diagonal value.
     */
    private static final double MIN_VALUE = 0.1;

    /**
     * Maximum random diagonal value.
     */
    private static final double MAX_VALUE = 1.0;

    /**
     * Absolute error for the default tolerance.
     */
    private static final double ABSOLUTE_ERROR = 1e-12;

    /**
     * Absolute error for the large tolerance.
     */
    private static final double LARGE_ABSOLUTE_ERROR = 1e-5;

    /**
     * Absolute error for the large tolerance of the rotation matrix example.
     */
    private static final double ROTATION_ABSOLUTE_ERROR = 2.0 * LARGE_ABSOLUTE_ERROR;

    /**
     * Dimension of the matrices used in tests.
     */
    private static final int DIM = 2;

    /**
     * Number of columns of a non-square matrix.
     */
    private static final int INVALID_COLUMNS = 1;

    /**
     * Size of a result matrix that does not match the input.
     */
    private static final int INVALID_SIZE = 3;

    /**
     * Negative tolerance.
     */
    private static final double INVALID_TOLERANCE = -1.0;

    /**
     * Minimum size of random matrices.
     */
    private static final int MIN_SIZE = 1;

    /**
     * Minimum random time scale.
     */
    private static final double MIN_TIME = -1.0;

    /**
     * Maximum random time scale.
     */
    private static final double MAX_TIME = 1.0;

    /**
     * Seed of the random generators used by these tests, so that they are reproducible.
     */
    private static final long SEED = 1_811_549_378L;

    /**
     * Checks that a non-square matrix is rejected.
     *
     * @throws Exception if an error occurs.
     */
    @Test
    void exponential_whenNonSquareMatrix_throwsIllegalArgumentException() throws Exception {
        final var a = new Matrix(DIM, INVALID_COLUMNS);
        final var estimator = new ExponentialMatrixEstimator();
        assertThrows(IllegalArgumentException.class, () -> estimator.exponential(a));
    }

    /**
     * Checks that a result matrix with invalid rows is rejected.
     *
     * @throws Exception if an error occurs.
     */
    @Test
    void exponential_whenResultHasInvalidRows_throwsIllegalArgumentException() throws Exception {
        final var a = new Matrix(DIM, DIM);
        final var result = new Matrix(INVALID_SIZE, INVALID_SIZE);
        final var estimator = new ExponentialMatrixEstimator();
        assertThrows(IllegalArgumentException.class, () -> estimator.exponential(a, result));
    }

    /**
     * Checks that a result matrix with invalid columns is rejected.
     *
     * @throws Exception if an error occurs.
     */
    @Test
    void exponential_whenResultHasInvalidColumns_throwsIllegalArgumentException() throws Exception {
        final var a = new Matrix(DIM, DIM);
        final var result = new Matrix(DIM, INVALID_SIZE);
        final var estimator = new ExponentialMatrixEstimator();
        assertThrows(IllegalArgumentException.class, () -> estimator.exponential(a, result));
    }

    /**
     * Checks that a negative tolerance is rejected.
     *
     * @throws Exception if an error occurs.
     */
    @Test
    void exponential_whenInvalidTolerance_throwsIllegalArgumentException() throws Exception {
        final var a = new Matrix(DIM, DIM);
        final var estimator = new ExponentialMatrixEstimator();
        assertThrows(IllegalArgumentException.class, () -> estimator.exponential(a, INVALID_TOLERANCE));
    }

    /**
     * Checks the exponential of a diagonal matrix, using all estimation variants.
     * <p>
     * This example is based on:
     * https://math.libretexts.org/Bookshelves/Linear_Algebra/Matrix_Analysis_(Cox)/10%3A_The_Matrix_Exponential/10.05%3A_The_Matrix_Exponential_via_Eigenvalues_and_Eigenvectors
     *
     * @throws Exception if an error occurs.
     */
    @Test
    void exponential_whenExample1_returnsExpectedValue() throws Exception {
        final var a = new Matrix(DIM, DIM);
        a.setElementAtIndex(0, 1.0);
        a.setElementAtIndex(1, 0.0);
        a.setElementAtIndex(2, 0.0);
        a.setElementAtIndex(3, 2.0);

        final var expected = new Matrix(DIM, DIM);
        expected.setElementAtIndex(0, Math.exp(1.0));
        expected.setElementAtIndex(1, 0.0);
        expected.setElementAtIndex(2, 0.0);
        expected.setElementAtIndex(3, Math.exp(2.0));

        final var estimator = new ExponentialMatrixEstimator();
        final var result1 = estimator.exponential(a);
        final var result2 = new Matrix(DIM, DIM);
        estimator.exponential(a, result2);
        final var result3 = estimator.exponential(a, LARGE_ABSOLUTE_ERROR);

        assertEquals(result1, result2);
        assertTrue(expected.equals(result1, ABSOLUTE_ERROR));
        assertTrue(expected.equals(result3, LARGE_ABSOLUTE_ERROR));
    }

    /**
     * Checks the exponential of a rotation matrix, using all estimation variants.
     * <p>
     * This example is based on:
     * https://math.libretexts.org/Bookshelves/Linear_Algebra/Matrix_Analysis_(Cox)/10%3A_The_Matrix_Exponential/10.05%3A_The_Matrix_Exponential_via_Eigenvalues_and_Eigenvectors
     *
     * @throws Exception if an error occurs.
     */
    @Test
    void exponential_whenExample2_returnsExpectedValue() throws Exception {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var t = randomizer.nextDouble(-Math.PI, Math.PI);

        final var a = new Matrix(DIM, DIM);
        a.setElementAtIndex(0, 0.0);
        a.setElementAtIndex(1, -1.0);
        a.setElementAtIndex(2, 1.0);
        a.setElementAtIndex(3, 0.0);
        a.multiplyByScalar(t);

        final var expected = new Matrix(DIM, DIM);
        expected.setElementAtIndex(0, Math.cos(t));
        expected.setElementAtIndex(1, -Math.sin(t));
        expected.setElementAtIndex(2, Math.sin(t));
        expected.setElementAtIndex(3, Math.cos(t));

        final var estimator = new ExponentialMatrixEstimator();
        final var result1 = estimator.exponential(a);
        final var result2 = new Matrix(DIM, DIM);
        estimator.exponential(a, result2);
        final var result3 = estimator.exponential(a, LARGE_ABSOLUTE_ERROR);

        assertEquals(result1, result2);
        assertTrue(expected.equals(result1, ABSOLUTE_ERROR));
        assertTrue(expected.equals(result3, ROTATION_ABSOLUTE_ERROR));
    }

    /**
     * Checks the exponential of a Jordan block matrix, using all estimation variants.
     * <p>
     * This example is based on:
     * https://sites.millersville.edu/bikenaga/linear-algebra/matrix-exponential/matrix-exponential.html
     *
     * @throws Exception if an error occurs.
     */
    @Test
    void exponential_whenExample3_returnsExpectedValue() throws Exception {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var t = randomizer.nextDouble(MIN_TIME, MAX_TIME);

        final var a = new Matrix(DIM, DIM);
        a.setElementAtIndex(0, 1.0);
        a.setElementAtIndex(1, 0.0);
        a.setElementAtIndex(2, 2.0);
        a.setElementAtIndex(3, 1.0);
        a.multiplyByScalar(t);

        final var expected = new Matrix(DIM, DIM);
        expected.setElementAtIndex(0, Math.exp(t));
        expected.setElementAtIndex(1, 0.0);
        expected.setElementAtIndex(2, 2.0 * t * Math.exp(t));
        expected.setElementAtIndex(3, Math.exp(t));

        final var estimator = new ExponentialMatrixEstimator();
        final var result1 = estimator.exponential(a);
        final var result2 = new Matrix(DIM, DIM);
        estimator.exponential(a, result2);
        final var result3 = estimator.exponential(a, LARGE_ABSOLUTE_ERROR);

        assertEquals(result1, result2);
        assertTrue(expected.equals(result1, ABSOLUTE_ERROR));
        assertTrue(expected.equals(result3, LARGE_ABSOLUTE_ERROR));
    }

    /**
     * Checks the exponential of a defective matrix, using all estimation variants.
     * <p>
     * This example is based on:
     * https://sites.millersville.edu/bikenaga/linear-algebra/matrix-exponential/matrix-exponential.html
     *
     * @throws Exception if an error occurs.
     */
    @Test
    void exponential_whenExample4_returnsExpectedValue() throws Exception {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var t = randomizer.nextDouble(MIN_TIME, MAX_TIME);

        final var a = new Matrix(DIM, DIM);
        a.setElementAtIndex(0, 3.0);
        a.setElementAtIndex(1, 1.0);
        a.setElementAtIndex(2, -10.0);
        a.setElementAtIndex(3, -4.0);
        a.multiplyByScalar(t);

        final var expected = new Matrix(DIM, DIM);
        expected.setElementAtIndex(0, 5.0 / 3.0 * Math.exp(t) - 2.0 / 3.0 * Math.exp(-2.0 * t));
        expected.setElementAtIndex(1, 1.0 / 3.0 * Math.exp(t) - 1.0 / 3.0 * Math.exp(-2.0 * t));
        expected.setElementAtIndex(2, -10.0 / 3.0 * Math.exp(t) + 10.0 / 3.0 * Math.exp(-2.0 * t));
        expected.setElementAtIndex(3, -2.0 / 3.0 * Math.exp(t) + 5.0 / 3.0 * Math.exp(-2.0 * t));

        final var estimator = new ExponentialMatrixEstimator();
        final var result1 = estimator.exponential(a);
        final var result2 = new Matrix(DIM, DIM);
        estimator.exponential(a, result2);
        final var result3 = estimator.exponential(a, LARGE_ABSOLUTE_ERROR);

        assertEquals(result1, result2);
        assertTrue(expected.equals(result1, ABSOLUTE_ERROR));
        assertTrue(expected.equals(result3, LARGE_ABSOLUTE_ERROR));
    }

    /**
     * Checks the exponential of a random diagonalizable matrix, using all estimation variants.
     * <p>
     * This example is based on:
     * https://sites.millersville.edu/bikenaga/linear-algebra/matrix-exponential/matrix-exponential.html
     *
     * @throws Exception if an error occurs.
     */
    @Test
    void exponential_whenExample5_returnsExpectedValue() throws Exception {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var t = randomizer.nextDouble(MIN_TIME, MAX_TIME);
        final var size = randomizer.nextInt(MIN_SIZE, SIZE + 1);

        final var v = getOrthonormalMatrix(randomizer, size);
        final var invV = Utils.inverse(v);

        // create diagonal of singular values in descending order
        final var diag = new double[size];
        randomizer.fill(diag, MIN_VALUE, MAX_VALUE);
        Sorter.create().sort(diag);
        ArrayUtils.reverse(diag);

        // compute matrix as A = V * diag * V^-1
        final var a = v.multiplyAndReturnNew(Matrix.diagonal(diag)).multiplyAndReturnNew(invV)
                .multiplyByScalarAndReturnNew(t);

        // expected exponential matrix should be:
        // exp(A) = V * diag(exp(lambda0) ... exp(lambdaN)) * V^T
        final var expDiag = new double[size];
        for (var i = 0; i < size; i++) {
            expDiag[i] = Math.exp(diag[i] * t);
        }

        final var expected = v.multiplyAndReturnNew(Matrix.diagonal(expDiag)).multiplyAndReturnNew(invV);

        final var estimator = new ExponentialMatrixEstimator();
        final var result1 = estimator.exponential(a);
        final var result2 = new Matrix(size, size);
        estimator.exponential(a, result2);
        final var result3 = estimator.exponential(a, LARGE_ABSOLUTE_ERROR);

        assertEquals(result1, result2);
        assertTrue(expected.equals(result1, ABSOLUTE_ERROR));
        assertTrue(expected.equals(result3, size * LARGE_ABSOLUTE_ERROR));
    }

    /**
     * Builds an orthonormal matrix by scrambling the columns of a scaled identity.
     *
     * @param randomizer randomizer used to generate random values
     * @param rows number of rows and columns of the matrix.
     * @return orthonormal matrix.
     * @throws WrongSizeException if the matrix cannot be built.
     */
    private static Matrix getOrthonormalMatrix(final UniformRandomizer randomizer,
            final int rows) throws WrongSizeException {

        final var m = Matrix.identity(rows, rows);
        final var value = 1.0 / Math.sqrt(rows);
        m.multiplyByScalar(value);

        // now scramble an amount of columns
        int originColumn;
        int destinationColumn;
        final var column1 = new double[rows];
        final var column2 = new double[rows];

        for (var i = 0; i < rows; i++) {
            originColumn = randomizer.nextInt(0, rows);
            destinationColumn = randomizer.nextInt(0, rows);
            m.getSubmatrixAsArray(0, originColumn, rows - 1, originColumn, column1);
            m.getSubmatrixAsArray(0, destinationColumn, rows - 1, destinationColumn, column2);

            // now swap columns
            m.setSubmatrix(0, originColumn, rows - 1, originColumn, column2);
            m.setSubmatrix(0, destinationColumn, rows - 1, destinationColumn, column1);
        }

        return m;
    }
}
