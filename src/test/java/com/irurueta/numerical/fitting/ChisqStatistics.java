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

import static org.junit.jupiter.api.Assertions.*;

/**
 * Accumulates the chi square statistics of the fits of many seeded problems, and checks them against their
 * distribution when the model is correct or wrong.
 * <p>
 * When the model is correct, chi square follows a chi square distribution, so the mean of chi square divided by its
 * degrees of freedom is 1 and the probability Q is uniformly distributed between 0 and 1. Tolerances are about five
 * standard deviations of the sample means: the standard deviation of the mean of Q is sqrt(1 / 12 / {@link #TRIALS}),
 * which is 0.02, and the one of the mean of the reduced chi square is sqrt(2 / dof / {@link #TRIALS}), which is
 * smaller than that for the degrees of freedom of the problems of these tests.
 */
final class ChisqStatistics {

    /**
     * Number of problems fitted to check the statistics of a correct model.
     */
    static final int TRIALS = 200;

    /**
     * Amplitude of the term that the model cannot represent, relative to the standard deviation of each sample.
     */
    static final double WRONG_TERM_RATIO = 10.0;

    /**
     * Frequency of the term that the model cannot represent.
     */
    static final double WRONG_TERM_FREQUENCY = 20.0;

    /**
     * Maximum difference between 1 and the mean of the reduced chi square.
     */
    private static final double REDUCED_CHISQ_TOLERANCE = 0.1;

    /**
     * Expected mean of the probability Q.
     */
    private static final double EXPECTED_Q = 0.5;

    /**
     * Maximum difference between the expected and the actual mean of Q.
     */
    private static final double Q_TOLERANCE = 0.1;

    /**
     * Minimum reduced chi square of a wrong model.
     */
    private static final double WRONG_REDUCED_CHISQ = 5.0;

    /**
     * Maximum probability Q of a wrong model.
     */
    private static final double WRONG_Q = 1e-10;

    /**
     * Sum of the reduced chi square values.
     */
    private double reducedChisqSum;

    /**
     * Sum of the probabilities Q.
     */
    private double qSum;

    /**
     * Smallest probability Q.
     */
    private double minQ = 1.0;

    /**
     * Largest probability Q.
     */
    private double maxQ;

    /**
     * Number of accumulated fits.
     */
    private int count;

    /**
     * Accumulates the statistics of a fit.
     *
     * @param chisq            chi square value.
     * @param degreesOfFreedom degrees of freedom of chi square.
     * @param q                probability Q.
     */
    void add(final double chisq, final int degreesOfFreedom, final double q) {
        reducedChisqSum += chisq / degreesOfFreedom;
        qSum += q;
        minQ = Math.min(minQ, q);
        maxQ = Math.max(maxQ, q);
        count++;
    }

    /**
     * Checks that the accumulated statistics are the ones of a correct model.
     */
    void assertCorrectModel() {
        assertEquals(TRIALS, count);
        assertEquals(1.0, reducedChisqSum / count, REDUCED_CHISQ_TOLERANCE);
        assertEquals(EXPECTED_Q, qSum / count, Q_TOLERANCE);
        assertTrue(minQ < EXPECTED_Q);
        assertTrue(maxQ > EXPECTED_Q);
    }

    /**
     * Checks that the statistics of a fit are the ones of a wrong model.
     *
     * @param chisq            chi square value.
     * @param degreesOfFreedom degrees of freedom of chi square.
     * @param q                probability Q.
     */
    static void assertWrongModel(final double chisq, final int degreesOfFreedom, final double q) {
        assertTrue(chisq / degreesOfFreedom > WRONG_REDUCED_CHISQ);
        assertEquals(0.0, q, WRONG_Q);
    }
}
