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
package com.irurueta.numerical.integration;

import com.irurueta.algebra.AlgebraException;
import com.irurueta.algebra.Matrix;
import com.irurueta.algebra.WrongSizeException;
import com.irurueta.numerical.EvaluationException;

/**
 * Base integrator for implementations based on Simpson's method.
 * Simpson's method is an optimization of Trapezoidal quadrature integrator.
 * Implementations of this class will in general be more efficient than
 * Trapezoidal quadrature matrix integrators (i.e., require fewer function evaluations) when the
 * matrix function to be integrated has a finite fourth derivative (i.e., a continuous third
 * derivative).
 *
 * <p>
 * The extrapolation step combines the current quadrature estimate {@code st} and the previous one {@code ost} as
 * {@code s = (ratio * st - ost) / (ratio - 1)}. The ratio is the factor by which the quadrature error is reduced
 * on each refinement: {@code 2^2 = 4} for quadratures halving their step (e.g., trapezoidal), which yields
 * {@code (4 * st - ost) / 3}, and {@code 3^2 = 9} for quadratures tripling their step (e.g., mid-point), which
 * yields {@code (9 * st - ost) / 8}.
 * See Numerical Recipes, 3rd ed., section 4.2 (p. 165) and section 4.4 (p. 169).
 *
 * @param <T> a quadrature.
 */
public abstract class SimpsonMatrixIntegrator<T extends MatrixQuadrature> extends MatrixIntegrator {

    /**
     * Default accuracy.
     */
    public static final double EPS = 1e-10;

    /**
     * Extrapolation ratio for quadratures that halve their step on each refinement (2^2).
     * Leads to extrapolation {@code (4 * st - ost) / 3}.
     */
    protected static final double TRAPEZOIDAL_RATIO = SimpsonIntegrator.TRAPEZOIDAL_RATIO;

    /**
     * Extrapolation ratio for quadratures that triple their step on each refinement (3^2).
     * Leads to extrapolation {@code (9 * st - ost) / 8}.
     */
    protected static final double TRIPLING_RATIO = SimpsonIntegrator.TRIPLING_RATIO;

    /**
     * Default maximum number of allowed steps.
     */
    protected static final int DEFAULT_JMAX = SimpsonIntegrator.DEFAULT_JMAX;

    /**
     * Maximum number of allowed steps for quadratures tripling their step on each refinement.
     */
    protected static final int TRIPLING_JMAX = SimpsonIntegrator.TRIPLING_JMAX;

    /**
     * Minimum required number of steps.
     */
    private static final int JMIN = 5;

    /**
     * Quadrature used for integration.
     */
    private final T q;

    /**
     * Required accuracy.
     */
    private final double eps;

    /**
     * Extrapolation ratio.
     */
    private final double ratio;

    /**
     * Maximum number of allowed steps.
     */
    private final int jmax;

    /**
     * Constructor using halving step extrapolation ratio and default maximum number of steps.
     *
     * @param q   Quadrature used for integration.
     * @param eps Required accuracy.
     */
    protected SimpsonMatrixIntegrator(final T q, final double eps) {
        this(q, eps, TRAPEZOIDAL_RATIO, DEFAULT_JMAX);
    }

    /**
     * Constructor.
     *
     * @param q     Quadrature used for integration.
     * @param eps   Required accuracy.
     * @param ratio Extrapolation ratio (4.0 for quadratures halving their step, 9.0 for tripling their step).
     *              Must be greater than 1; otherwise the extrapolation divides by zero (or flips sign) and
     *              integration never converges.
     * @param jmax  Maximum number of allowed steps. Must be greater than 6, since convergence is only checked
     *              after the minimum number of steps; otherwise integration always fails.
     */
    protected SimpsonMatrixIntegrator(final T q, final double eps, final double ratio, final int jmax) {
        this.q = q;
        this.eps = eps;
        this.ratio = ratio;
        this.jmax = jmax;
    }

    /**
     * Integrates function between provided lower and upper limits.
     *
     * @param result instance where result of integration will be stored.
     * @throws IntegrationException if integration fails for numerical reasons.
     */
    @SuppressWarnings("Duplicates")
    @Override
    public void integrate(final Matrix result) throws IntegrationException {
        try {
            final var rows = q.getRows();
            final var columns = q.getColumns();
            final var st = new Matrix(rows, columns);
            final var s = new Matrix(rows, columns);
            final var ost = new Matrix(rows, columns);
            final var os = new Matrix(rows, columns);
            final var tmp = new Matrix(rows, columns);
            for (var j = 0; j < jmax; j++) {
                q.next(st);

                // s = (ratio * st - ost) / (ratio - 1.0)
                tmp.copyFrom(st);
                tmp.multiplyByScalar(ratio);
                tmp.subtract(ost);
                tmp.multiplyByScalar(1.0 / (ratio - 1.0));
                s.copyFrom(tmp);

                if (j > JMIN && (Math.abs(normMin(s) - normMin(os)) < eps * normMin(os)
                        || (normMin(s) == 0.0 && normMin(os) == 0.0))) {
                    result.copyFrom(s);
                    return;
                }
                os.copyFrom(s);
                ost.copyFrom(st);
            }
        } catch (final EvaluationException | AlgebraException e) {
            throw new IntegrationException(e);
        }

        // Too many steps
        throw new IntegrationException();
    }

    /**
     * Gets type of integrator.
     *
     * @return type of integrator.
     */
    @Override
    public IntegratorType getIntegratorType() {
        return IntegratorType.SIMPSON;
    }

    /**
     * Creates an integrator using Simpson's method.
     *
     * @param a              Lower limit of integration.
     * @param b              Upper limit of integration.
     * @param listener       listener to evaluate a single dimension function at required points.
     * @param eps            required accuracy.
     * @param quadratureType quadrature type.
     * @return created integrator.
     * @throws IllegalArgumentException if provided quadrature type is not supported.
     * @throws WrongSizeException       if size notified by provided listener is invalid.
     */
    public static SimpsonMatrixIntegrator<MatrixQuadrature> create(
            final double a, final double b, final MatrixSingleDimensionFunctionEvaluatorListener listener,
            final double eps, final QuadratureType quadratureType) throws WrongSizeException {
        return switch (quadratureType) {
            case TRAPEZOIDAL -> cast(new SimpsonTrapezoidalQuadratureMatrixIntegrator(a, b, listener, eps));
            case MID_POINT -> cast(new SimpsonMidPointQuadratureMatrixIntegrator(a, b, listener, eps));
            case INFINITY_MID_POINT -> cast(new SimpsonInfinityMidPointQuadratureMatrixIntegrator(a, b, listener, eps));
            case LOWER_SQUARE_ROOT_MID_POINT ->
                    cast(new SimpsonLowerSquareRootMidPointQuadratureMatrixIntegrator(a, b, listener, eps));
            case UPPER_SQUARE_ROOT_MID_POINT ->
                    cast(new SimpsonUpperSquareRootMidPointQuadratureMatrixIntegrator(a, b, listener, eps));
            case DOUBLE_EXPONENTIAL_RULE ->
                    cast(new SimpsonDoubleExponentialRuleQuadratureMatrixIntegrator(a, b, listener, eps));
            default -> throw new IllegalArgumentException();
        };
    }

    /**
     * Creates an integrator using Simpson's method and having default accuracy.
     *
     * @param a              Lower limit of integration.
     * @param b              Upper limit of integration.
     * @param listener       listener to evaluate a single dimension function at required points.
     * @param quadratureType quadrature type.
     * @return created integrator.
     * @throws IllegalArgumentException if provided quadrature type is not supported.
     * @throws WrongSizeException       if size notified by provided listener is invalid.
     */
    public static SimpsonMatrixIntegrator<MatrixQuadrature> create(
            final double a, final double b, final MatrixSingleDimensionFunctionEvaluatorListener listener,
            final QuadratureType quadratureType) throws WrongSizeException {
        return switch (quadratureType) {
            case TRAPEZOIDAL -> cast(new SimpsonTrapezoidalQuadratureMatrixIntegrator(a, b, listener));
            case MID_POINT -> cast(new SimpsonMidPointQuadratureMatrixIntegrator(a, b, listener));
            case INFINITY_MID_POINT -> cast(new SimpsonInfinityMidPointQuadratureMatrixIntegrator(a, b, listener));
            case LOWER_SQUARE_ROOT_MID_POINT ->
                    cast(new SimpsonLowerSquareRootMidPointQuadratureMatrixIntegrator(a, b, listener));
            case UPPER_SQUARE_ROOT_MID_POINT ->
                    cast(new SimpsonUpperSquareRootMidPointQuadratureMatrixIntegrator(a, b, listener));
            case DOUBLE_EXPONENTIAL_RULE ->
                    cast(new SimpsonDoubleExponentialRuleQuadratureMatrixIntegrator(a, b, listener));
            default -> throw new IllegalArgumentException();
        };
    }

    /**
     * Creates an integrator using Simpson's method and default quadrature type.
     *
     * @param a        Lower limit of integration.
     * @param b        Upper limit of integration.
     * @param listener listener to evaluate a single dimension function at required points.
     * @param eps      required accuracy.
     * @return created integrator.
     * @throws WrongSizeException if size notified by provided listener is invalid.
     */
    public static SimpsonMatrixIntegrator<MatrixQuadrature> create(
            final double a, final double b, final MatrixSingleDimensionFunctionEvaluatorListener listener,
            final double eps) throws WrongSizeException {
        return create(a, b, listener, eps, DEFAULT_QUADRATURE_TYPE);
    }

    /**
     * Creates an integrator using Simpson's method and having default accuracy and quadrature type.
     *
     * @param a        Lower limit of integration.
     * @param b        Upper limit of integration.
     * @param listener listener to evaluate a single dimension function at required points.
     * @return created integrator.
     * @throws WrongSizeException if size notified by provided listener is invalid.
     */
    public static SimpsonMatrixIntegrator<MatrixQuadrature> create(
            final double a, final double b, final MatrixSingleDimensionFunctionEvaluatorListener listener)
            throws WrongSizeException {
        return create(a, b, listener, DEFAULT_QUADRATURE_TYPE);
    }

    /**
     * Estimates smallest norm of provided matrix.
     * Smallest norm is used to ensure convergence of all elements in matrix.
     *
     * @param a matrix to compute min norm for.
     * @return estimated min norm.
     */
    private static double normMin(final Matrix a) {
        var min = Double.MAX_VALUE;
        final var buffer = a.getBuffer();
        for (var v : buffer) {
            final var value = Math.abs(v);
            if (Double.isNaN(value)) {
                return value;
            }

            if (value < min) {
                min = value;
            }
        }
        return min;
    }

    /**
     * Casts integrator to a quadrature integrator without wildcard parameter.
     *
     * @param integrator integrator to be cast.
     * @return cast integrator.
     */
    private static SimpsonMatrixIntegrator<MatrixQuadrature> cast(final SimpsonMatrixIntegrator<?> integrator) {
        //noinspection unchecked
        return (SimpsonMatrixIntegrator<MatrixQuadrature>) integrator;
    }
}
