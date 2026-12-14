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
package com.irurueta.numerical.integration;

import static org.junit.jupiter.api.Assertions.assertEquals;

import com.irurueta.algebra.Matrix;
import com.irurueta.algebra.WrongSizeException;
import com.irurueta.numerical.EvaluationException;
import com.irurueta.numerical.SingleDimensionFunctionEvaluatorListener;
import com.irurueta.numerical.polynomials.Polynomial;

import org.junit.jupiter.api.Test;

/**
 * Unit tests for {@link LowerSquareRootMidPointMatrixQuadrature}.
 */
class LowerSquareRootMidPointMatrixQuadratureTest {

    /**
     * Number of rows of the evaluated matrix.
     */
    private static final int ROWS = 2;

    /**
     * Number of columns of the evaluated matrix.
     */
    private static final int COLUMNS = 2;

    /**
     * Lower bound of the integration interval.
     */
    private static final double A = 1.0;

    /**
     * Upper bound of the integration interval.
     */
    private static final double B = 2.0;

    /**
     * Number of quadrature stages to compare.
     */
    private static final int STAGES = 4;

    /**
     * Absolute tolerance used when comparing results.
     */
    private static final double ABSOLUTE_ERROR = 1e-9;

    /**
     * Polynomials evaluated at each matrix element, in row-major order.
     */
    private static final Polynomial[] POLYNOMIALS = {
            new Polynomial(1.0, 2.0),
            new Polynomial(-1.0, 0.5, 1.0),
            new Polynomial(0.5, -1.0, 0.0, 0.25),
            new Polynomial(2.0, 1.0, -0.5)
    };

    /**
     * Checks that next converges to the result of the scalar quadrature of each polynomial and that getType and
     * getN return expected values.
     *
     * @throws WrongSizeException if a matrix cannot be built.
     * @throws EvaluationException if evaluation fails.
     */
    @Test
    void next_whenMatrixOfPolynomials_matchesScalarQuadrature() throws WrongSizeException, EvaluationException {
        final var listener = buildListener();
        final var matrixQuadrature = new LowerSquareRootMidPointMatrixQuadrature(A, B, listener);
        final var scalarQuadratures = new LowerSquareRootMidPointQuadrature[POLYNOMIALS.length];
        for (var i = 0; i < POLYNOMIALS.length; i++) {
            final var polynomial = POLYNOMIALS[i];
            final var scalar = (SingleDimensionFunctionEvaluatorListener) polynomial::evaluate;
            scalarQuadratures[i] = new LowerSquareRootMidPointQuadrature(A, B, scalar);
        }

        final var result = new Matrix(ROWS, COLUMNS);
        for (var stage = 1; stage <= STAGES; stage++) {
            matrixQuadrature.next(result);
            assertEquals(stage, matrixQuadrature.getN());

            for (var i = 0; i < POLYNOMIALS.length; i++) {
                final var expected = scalarQuadratures[i].next();
                assertEquals(expected, result.getElementAt(i / COLUMNS, i % COLUMNS), ABSOLUTE_ERROR);
            }
        }
    }

    /**
     * Checks that getType returns the expected quadrature type.
     *
     * @throws WrongSizeException if a matrix cannot be built.
     */
    @Test
    void getType_whenDefault_returnsExpectedValue() throws WrongSizeException {
        final var listener = buildListener();
        final var quadrature = new LowerSquareRootMidPointMatrixQuadrature(A, B, listener);

        assertEquals(QuadratureType.LOWER_SQUARE_ROOT_MID_POINT, quadrature.getType());
    }

    /**
     * Builds a listener evaluating a polynomial at each matrix element.
     *
     * @return the listener.
     */
    private static MatrixSingleDimensionFunctionEvaluatorListener buildListener() {
        return new MatrixSingleDimensionFunctionEvaluatorListener() {
            @Override
            public void evaluate(final double point, final Matrix result) {
                for (var i = 0; i < POLYNOMIALS.length; i++) {
                    result.setElementAt(i / COLUMNS, i % COLUMNS, POLYNOMIALS[i].evaluate(point));
                }
            }

            @Override
            public int getRows() {
                return ROWS;
            }

            @Override
            public int getColumns() {
                return COLUMNS;
            }
        };
    }
}
