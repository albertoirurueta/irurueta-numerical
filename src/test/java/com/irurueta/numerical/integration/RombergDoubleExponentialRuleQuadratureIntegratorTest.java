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

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertNotEquals;
import static org.junit.jupiter.api.Assertions.assertNotNull;

import com.irurueta.numerical.SingleDimensionFunctionEvaluatorListener;
import com.irurueta.numerical.polynomials.Polynomial;
import com.irurueta.statistics.Gamma;
import com.irurueta.statistics.NormalDist;
import com.irurueta.statistics.UniformRandomizer;
import java.util.Random;

import org.junit.jupiter.api.Test;

/**
 * Unit tests for {@link RombergDoubleExponentialRuleQuadratureIntegrator}.
 */
class RombergDoubleExponentialRuleQuadratureIntegratorTest {

    /**
     * Seed of the random generators used by these tests, so that they are reproducible.
     */
    private static final long SEED = 4_073_444_056L;

    /**
     * Min value.
     */
    private static final double MIN_VALUE = -10.0;

    /**
     * Max value.
     */
    private static final double MAX_VALUE = 10.0;

    /**
     * Min lambda.
     */
    private static final double MIN_LAMBDA = -1.0;

    /**
     * Max lambda.
     */
    private static final double MAX_LAMBDA = 1.0;

    /**
     * Absolute error 1.
     */
    private static final double ABSOLUTE_ERROR_1 = 1e-6;

    /**
     * Absolute error 2.
     */
    private static final double ABSOLUTE_ERROR_2 = 1e-4;

    /**
     * Absolute error 3.
     */
    private static final double ABSOLUTE_ERROR_3 = 1e-3;

    /**
     * Absolute error 4.
     */
    private static final double ABSOLUTE_ERROR_4 = 1e-2;

    /**
     * Absolute error 5.
     */
    private static final double ABSOLUTE_ERROR_5 = 1e-1;

    /**
     * Absolute error gaussian.
     */
    private static final double ABSOLUTE_ERROR_GAUSSIAN = 1e-6;

    /**
     * Absolute error exponential.
     */
    private static final double ABSOLUTE_ERROR_EXPONENTIAL = 1e-1;

    /**
     * Absolute error improper 1.
     */
    private static final double ABSOLUTE_ERROR_IMPROPER_1 = 1e-8;

    /**
     * Absolute error improper 3.
     */
    private static final double ABSOLUTE_ERROR_IMPROPER_3 = 1e-5;

    /**
     * Almost infinity.
     */
    private static final double ALMOST_INFINITY = 1e99;

    /**
     * Hmax.
     */
    private static final double HMAX = 3.7;

    /**
     * Eps.
     */
    private static final double EPS = 3.0e-9;

    /**
     * Polynomial degree of 3.
     */
    private static final int DEGREE_3 = 3;

    /**
     * Polynomial degree of 4.
     */
    private static final int DEGREE_4 = 4;

    /**
     * Polynomial degree of 5.
     */
    private static final int DEGREE_5 = 5;

    /**
     * Polynomial degree of 6.
     */
    private static final int DEGREE_6 = 6;

    /**
     * Expected value of the improper integral.
     */
    private static final double EXPECTED_IMPROPER_INTEGRAL = 1.24663;

    /**
     * Checks that constructor makes new instance when default.
     */
    @Test
    void constructor_whenDefault_makesNewInstance() {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var a = randomizer.nextDouble(MIN_VALUE, MAX_VALUE);
        final var b = randomizer.nextDouble(a, MAX_VALUE);

        final var interpolator1 = new RombergDoubleExponentialRuleQuadratureIntegrator(a, b, HMAX, point -> 0, EPS);

        assertNotNull(interpolator1);

        final var interpolator2 = new RombergDoubleExponentialRuleQuadratureIntegrator(a, b, point -> 0, EPS);

        assertNotNull(interpolator2);

        final var interpolator3 = new RombergDoubleExponentialRuleQuadratureIntegrator(a, b, HMAX, point -> 0);

        assertNotNull(interpolator3);

        final var interpolator4 = new RombergDoubleExponentialRuleQuadratureIntegrator(a, b, point -> 0);

        assertNotNull(interpolator4);

        final var interpolator5 = new RombergDoubleExponentialRuleQuadratureIntegrator(a, b, HMAX,
                (point, delta) -> 0, EPS);

        assertNotNull(interpolator5);

        final var interpolator6 = new RombergDoubleExponentialRuleQuadratureIntegrator(a, b, (point, delta) -> 0, EPS);

        assertNotNull(interpolator6);

        final var interpolator7 = new RombergDoubleExponentialRuleQuadratureIntegrator(a, b, HMAX, (point, delta) -> 0);

        assertNotNull(interpolator7);

        final var interpolator8 = new RombergDoubleExponentialRuleQuadratureIntegrator(a, b, (point, delta) -> 0);

        assertNotNull(interpolator8);
    }

    /**
     * Checks that integrate returns expected result when first degree polynomial.
     */
    @Test
    void integrate_whenFirstDegreePolynomial_returnsExpectedResult() throws IntegrationException {
        assertPolynomialIntegration(1, ABSOLUTE_ERROR_1);
    }

    /**
     * Checks that integrate returns expected result when second degree polynomial.
     */
    @Test
    void integrate_whenSecondDegreePolynomial_returnsExpectedResult() throws IntegrationException {
        assertPolynomialIntegration(2, ABSOLUTE_ERROR_2);
    }

    /**
     * Checks that integrate returns expected result when third degree polynomial.
     */
    @Test
    void integrate_whenThirdDegreePolynomial_returnsExpectedResult() throws IntegrationException {
        assertPolynomialIntegration(DEGREE_3, ABSOLUTE_ERROR_3);
    }

    /**
     * Checks that integrate returns expected result when fourth degree polynomial.
     */
    @Test
    void integrate_whenFourthDegreePolynomial_returnsExpectedResult() throws IntegrationException {
        assertPolynomialIntegration(DEGREE_4, ABSOLUTE_ERROR_4);
    }

    /**
     * Checks that integrate returns expected result when fifth degree polynomial.
     */
    @Test
    void integrate_whenFifthDegreePolynomial_returnsExpectedResult() throws IntegrationException {
        assertPolynomialIntegration(DEGREE_5, ABSOLUTE_ERROR_5);
    }

    /**
     * Checks that integrate returns expected result when sixth degree polynomial.
     */
    @Test
    void integrate_whenSixthDegreePolynomial_returnsExpectedResult() throws IntegrationException {
        assertPolynomialIntegration(DEGREE_6, ABSOLUTE_ERROR_5);
    }

    /**
     * Checks that integrate returns expected result when gaussian.
     */
    @Test
    void integrate_whenGaussian_returnsExpectedResult() throws IntegrationException {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var a = randomizer.nextDouble(MIN_VALUE, MAX_VALUE);
        final var b = randomizer.nextDouble(a, MAX_VALUE);
        final var mu = randomizer.nextDouble(MIN_VALUE, MAX_VALUE);
        final var sigma = ABSOLUTE_ERROR_GAUSSIAN + Math.abs(randomizer.nextDouble(MIN_VALUE, MAX_VALUE));

        final var expected = NormalDist.cdf(b, mu, sigma) - NormalDist.cdf(a, mu, sigma);

        final var integrator = new RombergDoubleExponentialRuleQuadratureIntegrator(a, b,
                point -> NormalDist.p(point, mu, sigma));
        final var result = integrator.integrate();

        assertEquals(expected, result, ABSOLUTE_ERROR_GAUSSIAN);
    }

    /**
     * Checks that integrate returns expected result when exponential.
     */
    @Test
    void integrate_whenExponential_returnsExpectedResult() throws IntegrationException {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var a = randomizer.nextDouble(MIN_VALUE, MAX_VALUE);
        final var b = randomizer.nextDouble(a, MAX_VALUE);
        final var lambda = randomizer.nextDouble(MIN_LAMBDA, MAX_LAMBDA);

        final var expected = 1.0 / lambda * (Math.exp(lambda * b) - Math.exp(lambda * a));

        final var integrator = new RombergDoubleExponentialRuleQuadratureIntegrator(a, b,
                point -> Math.exp(lambda * point));
        final var result = integrator.integrate();

        assertEquals(expected, result, ABSOLUTE_ERROR_EXPONENTIAL);
    }

    /**
     * Checks that integrate returns expected result when improper integrand with singularities.
     */
    @Test
    void integrate_whenImproperIntegrandWithSingularities_returnsExpectedResult() throws IntegrationException {
        final var expected = 2.0 - Math.PI * Math.PI / 6.0;

        final var integrator = new RombergDoubleExponentialRuleQuadratureIntegrator(0.0, 1.0,
                point -> Math.log(point) * Math.log(1 - point));
        final var result = integrator.integrate();

        assertEquals(expected, result, ABSOLUTE_ERROR_IMPROPER_1);
    }

    /**
     * Checks that integrate returns expected result when improper integral from zero to infinity3.
     */
    @Test
    void integrate_whenImproperIntegralFromZeroToInfinity3_returnsExpectedResult() throws IntegrationException {
        final var expected = 0.5 * Math.exp(Gamma.gammln(5.0 / 14.0));
        assertEquals(EXPECTED_IMPROPER_INTEGRAL, expected, ABSOLUTE_ERROR_IMPROPER_3);

        final var integrator = new RombergDoubleExponentialRuleQuadratureIntegrator(0.0, ALMOST_INFINITY,
                point -> Math.pow(point, -2.0 / 7.0) * Math.exp(-point * point));
        final var result = integrator.integrate();

        assertNotEquals(expected, result, ABSOLUTE_ERROR_IMPROPER_3);
    }

    /**
     * Checks that get integrator type returns expected value when default.
     */
    @Test
    void getIntegratorType_whenDefault_returnsExpectedValue() {
        final var integrator = new RombergDoubleExponentialRuleQuadratureIntegrator(0.0, 1.0,
                (SingleDimensionFunctionEvaluatorListener) null);
        assertEquals(IntegratorType.ROMBERG, integrator.getIntegratorType());
    }

    /**
     * Checks that get quadrature type returns expected value when default.
     */
    @Test
    void getQuadratureType_whenDefault_returnsExpectedValue() {
        final var integrator = new RombergDoubleExponentialRuleQuadratureIntegrator(0.0, 1.0,
                (SingleDimensionFunctionEvaluatorListener) null);
        assertEquals(QuadratureType.DOUBLE_EXPONENTIAL_RULE, integrator.getQuadratureType());
    }

    /**
     * Assert polynomial integration.
     *
     * @param degree the degree.
     * @param error the error.
     * @throws IntegrationException if an error occurs.
     */
    private static void assertPolynomialIntegration(final int degree, final double error) throws IntegrationException {
        final var polynomial = buildPolynomial(degree);
        final var integrationPolynomial = polynomial.integrationAndReturnNew();

        // set integration interval
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var a = randomizer.nextDouble(MIN_VALUE, MAX_VALUE);
        final var b = randomizer.nextDouble(a, MAX_VALUE);

        final var expected = integrationPolynomial.evaluate(b) - integrationPolynomial.evaluate(a);

        final var integrator = new RombergDoubleExponentialRuleQuadratureIntegrator(a, b, polynomial::evaluate);
        final var result = integrator.integrate();

        assertEquals(expected, result, error);
    }

    /**
     * Build polynomial.
     *
     * @param degree the degree.
     * @return the polynomial.
     */
    private static Polynomial buildPolynomial(final int degree) {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var result = new Polynomial(1.0);
        for (var i = 0; i < degree; i++) {
            final var root = randomizer.nextDouble(MIN_VALUE, MAX_VALUE);
            final var poly = new Polynomial(-root, 1.0);
            result.multiply(poly);
        }

        return result;
    }
}
