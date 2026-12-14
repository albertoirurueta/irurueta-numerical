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
import static org.junit.jupiter.api.Assertions.assertThrows;

import com.irurueta.numerical.polynomials.Polynomial;
import com.irurueta.statistics.NormalDist;
import com.irurueta.statistics.UniformRandomizer;
import java.util.Random;

import org.junit.jupiter.api.Test;

/**
 * Unit tests for {@link RombergTrapezoidalQuadratureIntegrator}.
 */
class RombergTrapezoidalQuadratureIntegratorTest {

    /**
     * Seed of the random generators used by these tests, so that they are reproducible.
     */
    private static final long SEED = 4_709_300_430L;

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
    private static final double ABSOLUTE_ERROR_1 = 1e-9;

    /**
     * Absolute error 6.
     */
    private static final double ABSOLUTE_ERROR_6 = 1e-6;

    /**
     * Absolute error gaussian.
     */
    private static final double ABSOLUTE_ERROR_GAUSSIAN = 1e-8;

    /**
     * Absolute error exponential.
     */
    private static final double ABSOLUTE_ERROR_EXPONENTIAL = 1e-7;

    /**
     * Almost infinity.
     */
    private static final double ALMOST_INFINITY = 1e99;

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
        assertPolynomialIntegration(2, ABSOLUTE_ERROR_1);
    }

    /**
     * Checks that integrate returns expected result when third degree polynomial.
     */
    @Test
    void integrate_whenThirdDegreePolynomial_returnsExpectedResult() throws IntegrationException {
        assertPolynomialIntegration(DEGREE_3, ABSOLUTE_ERROR_1);
    }

    /**
     * Checks that integrate returns expected result when fourth degree polynomial.
     */
    @Test
    void integrate_whenFourthDegreePolynomial_returnsExpectedResult() throws IntegrationException {
        assertPolynomialIntegration(DEGREE_4, ABSOLUTE_ERROR_1);
    }

    /**
     * Checks that integrate returns expected result when fifth degree polynomial.
     */
    @Test
    void integrate_whenFifthDegreePolynomial_returnsExpectedResult() throws IntegrationException {
        assertPolynomialIntegration(DEGREE_5, ABSOLUTE_ERROR_1);
    }

    /**
     * Checks that integrate returns expected result when sixth degree polynomial.
     */
    @Test
    void integrate_whenSixthDegreePolynomial_returnsExpectedResult() throws IntegrationException {
        assertPolynomialIntegration(DEGREE_6, ABSOLUTE_ERROR_6);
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
        final var sigma = ABSOLUTE_ERROR_GAUSSIAN + Math.abs(randomizer.nextDouble(a, MAX_VALUE));

        final var expected = NormalDist.cdf(b, mu, sigma) - NormalDist.cdf(a, mu, sigma);

        final var integrator = new RombergTrapezoidalQuadratureIntegrator(a, b,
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

        final var integrator = new RombergTrapezoidalQuadratureIntegrator(a, b,
                point -> Math.exp(lambda * point));
        final var result = integrator.integrate();

        assertEquals(expected, result, ABSOLUTE_ERROR_EXPONENTIAL);
    }

    /**
     * Checks that integrate throws integration exception when improper integrand with singularities.
     */
    @Test
    void integrate_whenImproperIntegrandWithSingularities_throwsIntegrationException() {

        final var integrator = new RombergTrapezoidalQuadratureIntegrator(0.0, 1.0,
                point -> Math.log(point) * Math.log(1 - point));
        assertThrows(IntegrationException.class, integrator::integrate);
    }

    /**
     * Checks that integrate throws integration exception when improper integral from zero to infinity3.
     */
    @Test
    void integrate_whenImproperIntegralFromZeroToInfinity3_throwsIntegrationException() {

        final var integrator = new RombergTrapezoidalQuadratureIntegrator(0.0, ALMOST_INFINITY,
                point -> Math.pow(point, -2.0 / 7.0) * Math.exp(-point * point));
        assertThrows(IntegrationException.class, integrator::integrate);
    }

    /**
     * Checks that get integrator type returns expected value when default.
     */
    @Test
    void getIntegratorType_whenDefault_returnsExpectedValue() {
        final var integrator = new RombergTrapezoidalQuadratureIntegrator(0.0, 1.0, null);
        assertEquals(IntegratorType.ROMBERG, integrator.getIntegratorType());
    }

    /**
     * Checks that get quadrature type returns expected value when default.
     */
    @Test
    void getQuadratureType_whenDefault_returnsExpectedValue() {
        final var integrator = new RombergTrapezoidalQuadratureIntegrator(0.0, 1.0, null);
        assertEquals(QuadratureType.TRAPEZOIDAL, integrator.getQuadratureType());
    }

    /**
     * Assert polynomial integration.
     *
     * @param degree the degree.
     * @param error the error.
     * @throws IntegrationException if an error occurs.
     */
    private void assertPolynomialIntegration(final int degree, final double error) throws IntegrationException {
        final var polynomial = buildPolynomial(degree);
        final var integrationPolynomial = polynomial.integrationAndReturnNew();

        // set integration interval
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var a = randomizer.nextDouble(MIN_VALUE, MAX_VALUE);
        final var b = randomizer.nextDouble(a, MAX_VALUE);

        final var expected = integrationPolynomial.evaluate(b) - integrationPolynomial.evaluate(a);

        final var integrator = new RombergTrapezoidalQuadratureIntegrator(a, b, polynomial::evaluate);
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
