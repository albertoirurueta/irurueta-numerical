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

import com.irurueta.algebra.AlgebraException;
import com.irurueta.algebra.LUDecomposer;
import com.irurueta.algebra.Matrix;

/**
 * Estimates the Padé approximant rational function by using a number of coefficients
 * of a Taylor series.
 * Padé approximants can yield more accurate solutions than Taylor series in certain situations.
 */
public class PadeApproximantEstimator {

    /**
     * Number of times to iteratively improve LU decomposition solution by default.
     */
    private static final int DEFAULT_IMPROVEMENT_TIMES = 4;

    /**
     * Minimum number of Taylor series coefficients.
     */
    private static final int MIN_TAYLOR_COEFFICIENTS = 3;

    /**
     * Number of times to iteratively improve LU decomposition.
     */
    private final int improveTimes;

    /**
     * Computes LU decomposition to find denominator coefficients.
     */
    private final LUDecomposer luDecomposer = new LUDecomposer();

    /**
     * Number of coefficients being processed based on provided Taylor power series ones.
     */
    private int n;

    /**
     * Contains matrix to solve Padé coefficients.
     */
    private Matrix q;

    /**
     * Contains intermediate solution for denominator coefficients.
     */
    private Matrix x;

    /**
     * Contains intermediate solution for numerator coefficients.
     */
    private Matrix y;

    /**
     * Contains product of "a" and "x" matrices to iteratively improve LU solution.
     */
    private Matrix ax;

    /**
     * Contains residual to iteratively improve LU solution.
     */
    private Matrix residual;

    /**
     * Improved LU solution in one iteration.
     */
    private Matrix improvedX;

    /**
     * Default constructor.
     * Uses default number of times to iteratively improve solution.
     */
    public PadeApproximantEstimator() {
        this(DEFAULT_IMPROVEMENT_TIMES);
    }

    /**
     * Constructor.
     * @param improveTimes number of times to iteratively improve solution.
     * @throws IllegalArgumentException if provided number of times is negative.
     */
    public PadeApproximantEstimator(final int improveTimes) {
        if (improveTimes < 0) {
            throw new IllegalArgumentException("Times must be zero or greater");
        }

        this.improveTimes = improveTimes;
    }

    /**
     * Estimates Padé coefficients for provided Taylor power series ones.
     *
     * @param taylorCoefficients Taylor series coefficients.
     * @return Result containing Padé approximant numerator and denominator coefficients.
     * @throws NumericalException if a numerical error occurs.
     * @throws IllegalArgumentException if provided number of Taylor series coefficients is less
     * than 3.
     */
    public Result estimatePadeCoefficients(final double[] taylorCoefficients) throws NumericalException {
        final var coefN = (taylorCoefficients.length - 1) / 2;
        final var num = new double[coefN + 1];
        final var denom = new double[coefN + 1];
        estimatePadeCoefficients(taylorCoefficients, coefN, num, denom);
        return new Result(num, denom);
    }

    /**
     * Estimates Padé coefficients for provided Taylor power series ones.
     *
     * @param taylorCoefficients Taylor series coefficients.
     * @param numeratorResult numerator coefficients of Padé approximant
     *                        (must be (taylorCoefficients.length - 1) / 2).
     * @param denominatorResult denominator coefficients of Padé approximant
     *                          (must be (taylorCoefficients.length - 1) / 2)..
     * @throws NumericalException if a numerical error occurs.
     * @throws IllegalArgumentException if provided number of Taylor series coefficients is less
     * than 3 or if provided numerator or denominator result coefficients have an invalid size.
     */
    public void estimatePadeCoefficients(
            final double[] taylorCoefficients, final double[] numeratorResult, final double[] denominatorResult)
            throws NumericalException {
        final var coefN = (taylorCoefficients.length - 1) / 2;
        estimatePadeCoefficients(taylorCoefficients, coefN, numeratorResult, denominatorResult);
    }

    /**
     * Estimates Padé coefficients for provided Taylor power series ones.
     *
     * @param taylorCoefficients Taylor series coefficients.
     * @param newN Number of padé coefficients to generate.
     * @param numeratorResult numerator coefficients of Padé approximant
     *                        (must be (taylorCoefficients.length - 1) / 2).
     * @param denominatorResult denominator coefficients of Padé approximant
     *                          (must be (taylorCoefficients.length - 1) / 2)..
     * @throws NumericalException if a numerical error occurs.
     * @throws IllegalArgumentException if provided number of Taylor series coefficients is less
     * than 3 or if provided numerator or denominator result coefficients have an invalid size.
     */
    private void estimatePadeCoefficients(
            final double[] taylorCoefficients, final int newN, final double[] numeratorResult,
            final double[] denominatorResult) throws NumericalException {
        if (taylorCoefficients.length < MIN_TAYLOR_COEFFICIENTS) {
            throw new IllegalArgumentException("Length of Taylor series coefficients must be at least 3");
        }

        try {
            // Based on Numerical Recipes section 5.12 Padé Approximants page 245.
            final var nPlusOne = newN + 1;
            if (numeratorResult.length != nPlusOne || denominatorResult.length != nPlusOne) {
                throw new IllegalArgumentException("Wrong numerator or denominator array length");
            }

            if (n != newN) {
                initialize(newN);
            }
            int j;
            int k;
            double sum;

            for (j = 0; j < newN; j++) {
                // set up matrix for solving
                y.setElementAtIndex(j, taylorCoefficients[newN + j + 1]);
                for (k = 0; k < newN; k++) {
                    q.setElementAt(j, k, taylorCoefficients[j - k + newN]);
                }
            }

            luDecomposer.setInputMatrix(q);
            luDecomposer.decompose();
            luDecomposer.solve(y, x);

            for (j = 0; j < improveTimes; j++) {
                improveLuSolve(q, y, x, improvedX);
                x.copyFrom(improvedX);
            }

            for (k = 0; k < newN; k++) {
                for (sum = taylorCoefficients[k + 1], j = 0; j <= k; j++) {
                    sum -= x.getElementAtIndex(j) * taylorCoefficients[k - j];
                }
                y.setElementAtIndex(k, sum);
            }
            numeratorResult[0] = taylorCoefficients[0];
            denominatorResult[0] = 1.0;
            for (j = 0; j < newN; j++) {
                numeratorResult[j + 1] = y.getElementAtIndex(j);
                denominatorResult[j + 1] = -x.getElementAtIndex(j);
            }

        } catch (final AlgebraException ex) {
            throw new NumericalException(ex);
        }
    }

    /**
     * One step to iteratively improve LU solve solution.
     *
     * @param a a matrix of a linear system of equations to be solved.
     * @param b b matrix of a linear system of equations to be solved.
     * @param estimatedX x matrix containing initial solution of linear system of equations to be improved.
     * @param result     matrix where result will be stored.
     * @throws AlgebraException if a numerical error occurs.
     */
    private void improveLuSolve(final Matrix a, final Matrix b, final Matrix estimatedX, final Matrix result)
            throws AlgebraException {
        // Based on Numerical Recipes page 62
        // We need to solve iteratively: A * deltaX  = A * (x + deltaX) - b
        // deltaX is the residual error between the initially estimated x (estimatedX) and the true x
        // Hence:
        // result = x - deltaX
        // Where result will be closer to the true x

        a.multiply(estimatedX, ax);
        ax.subtract(b, residual);

        luDecomposer.solve(residual, result);

        result.multiplyByScalar(-1.0);
        result.add(estimatedX);
    }

    /**
     * Initializes required matrices.
     *
     * @param newN length of required number of Padé coefficients for provided Taylor series ones.
     * @throws AlgebraException if a numerical error occurs.
     */
    private void initialize(final int newN) throws AlgebraException {
        q = new Matrix(newN, newN);
        x = new Matrix(newN, 1);
        y = new Matrix(newN, 1);

        if (improveTimes > 0) {
            ax = new Matrix(newN, 1);
            residual = new Matrix(newN, 1);
            improvedX = new Matrix(newN, 1);
        }

        n = newN;
    }

    /**
     * Contains result of Padé approximant.
     */
    public static class Result {

        /**
         * Numerator coefficients.
         */
        private final double[] numerators;

        /**
         * Denominator coefficients.
         */
        private final double[] denominators;

        /**
         * Constructor.
         *
         * @param numerators numerator coefficients.
         * @param denominators denominator coefficients.
         */
        public Result(final double[] numerators, final double[] denominators) {
            this.numerators = numerators;
            this.denominators = denominators;
        }

        /**
         * Gets numerator coefficients.
         *
         * @return numerator coefficients.
         */
        public double[] getNumerators() {
            return numerators;
        }

        /**
         * Gets denominator coefficients.
         *
         * @return denominator coefficients.
         */
        public double[] getDenominators() {
            return denominators;
        }
    }
}
