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
import com.irurueta.numerical.EvaluationException;
import org.junit.jupiter.api.Test;

import static org.junit.jupiter.api.Assertions.*;

/**
 * Tests the iteration loop of {@link BaseLevenbergMarquardtSolver} with scripted residuals.
 */
class BaseLevenbergMarquardtSolverTest {

    /**
     * Degrees of freedom large enough for the divided chi square to be much smaller than the undivided one.
     */
    private static final int LARGE_DEGREES_OF_FREEDOM = 1000;

    /**
     * Degrees of freedom of the small cases.
     */
    private static final int DEGREES_OF_FREEDOM = 4;

    /**
     * Reciprocal of the variance of the samples.
     */
    private static final double SIG2I = 0.25;

    /**
     * Chi square of the residuals 2 and 4 with {@link #SIG2I}.
     */
    private static final double TWO_RESIDUALS_CHISQ = 5.0;

    /**
     * Chi square of the accepted trial, whose change divided by {@link #LARGE_DEGREES_OF_FREEDOM} is below the
     * tolerance.
     */
    private static final double CONVERGED_CHISQ = 99.5;

    /**
     * Chi square of the accepted solution of the cases with rejected trials.
     */
    private static final double ACCEPTED_CHISQ = 4.0;

    /**
     * Number of evaluations needed to converge after two rejected trials.
     */
    private static final int ACCUMULATIONS_WITH_REJECTIONS = 4;

    /**
     * Maximum error of computed values.
     */
    private static final double ERROR = 1e-12;

    /**
     * Checks that chi square is the sum of the weighted squared residuals, without dividing it by the degrees of
     * freedom, while the mean square error is divided by them.
     *
     * @throws Exception if the loop fails.
     */
    @Test
    void iterate_whenResidualsAreAccumulated_returnsUndividedChisq() throws Exception {
        final var solver = new ScriptedSolver(DEGREES_OF_FREEDOM, SIG2I, new double[][]{{2.0, 4.0}});

        solver.iterate(new double[1]);

        assertEquals(TWO_RESIDUALS_CHISQ, solver.getChisq(), ERROR);
        assertEquals(20.0 / DEGREES_OF_FREEDOM, solver.getMse(), ERROR);
    }

    /**
     * Checks that convergence is decided with the chi square divided by the degrees of freedom: its change is below
     * the tolerance, while the change of the undivided one is not.
     *
     * @throws Exception if the loop fails.
     */
    @Test
    void iterate_whenDividedChisqChangeIsBelowTolerance_converges() throws Exception {
        // undivided values are 100 and 99.5, divided ones are 0.1 and 0.0995
        final var solver = new ScriptedSolver(LARGE_DEGREES_OF_FREEDOM, 1.0,
                new double[][]{{10.0}, {Math.sqrt(CONVERGED_CHISQ)}});

        solver.iterate(new double[1]);

        assertEquals(2, solver.accumulations);
        assertEquals(CONVERGED_CHISQ, solver.getChisq(), ERROR);
    }

    /**
     * Checks that the chi square of the accepted solution is restored when a trial is rejected.
     *
     * @throws Exception if the loop fails.
     */
    @Test
    void iterate_whenTrialIsRejected_restoresChisqOfAcceptedSolution() throws Exception {
        // the trial is slightly worse, so it is rejected and also counts as converged
        final var solver = new ScriptedSolver(DEGREES_OF_FREEDOM, 1.0, new double[][]{{2.0}, {2.0001}});

        solver.iterate(new double[1]);

        assertEquals(1, solver.accepted);
        assertEquals(ACCEPTED_CHISQ, solver.getChisq());
    }

    /**
     * Checks that the mean square error of the accepted solution is restored when a trial is rejected.
     *
     * @throws Exception if the loop fails.
     */
    @Test
    void iterate_whenTrialIsRejected_restoresMseOfAcceptedSolution() throws Exception {
        final var solver = new ScriptedSolver(DEGREES_OF_FREEDOM, 1.0, new double[][]{{2.0}, {2.0001}});

        solver.iterate(new double[1]);

        assertEquals(1, solver.accepted);
        assertEquals(ACCEPTED_CHISQ / DEGREES_OF_FREEDOM, solver.getMse());
    }

    /**
     * Checks that the number of fitted parameters does not count held ones, and that it belongs to the last fit.
     *
     * @throws Exception if the loop fails.
     */
    @Test
    void getFittedParameters_whenParameterIsHeld_isUpdatedByNextFit() throws Exception {
        final var solver = new ScriptedSolver(DEGREES_OF_FREEDOM, 1.0, new double[][]{{2.0}});
        solver.initializeParameters(2);
        assertEquals(2, solver.getFittedParameters());

        solver.hold(0);
        assertEquals(2, solver.getFittedParameters());

        solver.iterate(new double[2]);
        assertEquals(1, solver.getFittedParameters());

        solver.free(0);
        assertEquals(1, solver.getFittedParameters());

        solver.iterate(new double[2]);
        assertEquals(2, solver.getFittedParameters());
    }

    /**
     * Checks that trials following a rejected one are compared with the accepted solution.
     *
     * @throws Exception if the loop fails.
     */
    @Test
    void iterate_whenTrialFollowsRejectedOne_comparesWithAcceptedSolution() throws Exception {
        // the third set of residuals is better than the second one, but worse than the accepted one
        final var solver = new ScriptedSolver(DEGREES_OF_FREEDOM, 1.0,
                new double[][]{{2.0}, {3.0}, {2.5}, {2.0}});

        solver.iterate(new double[1]);

        assertEquals(1, solver.accepted);
        assertEquals(ACCUMULATIONS_WITH_REJECTIONS, solver.accumulations);
        assertEquals(ACCEPTED_CHISQ, solver.getChisq());
    }

    /**
     * Solver of one parameter whose residuals at each evaluation are given, and which finishes after the first time
     * that the tolerance is reached.
     */
    private static final class ScriptedSolver extends BaseLevenbergMarquardtSolver {

        /**
         * Degrees of freedom.
         */
        private final int degreesOfFreedom;

        /**
         * Reciprocal of the variance of the samples.
         */
        private final double sig2i;

        /**
         * Residuals of each evaluation. The last ones are repeated.
         */
        private final double[][] residuals;

        /**
         * Number of evaluations.
         */
        private int accumulations;

        /**
         * Number of accepted solutions, including the initial one.
         */
        private int accepted;

        /**
         * Constructor.
         *
         * @param degreesOfFreedom degrees of freedom.
         * @param sig2i            reciprocal of the variance of the samples.
         * @param residuals        residuals of each evaluation.
         */
        private ScriptedSolver(final int degreesOfFreedom, final double sig2i, final double[][] residuals) {
            this.degreesOfFreedom = degreesOfFreedom;
            this.sig2i = sig2i;
            this.residuals = residuals;
            initializeParameters(1);
            setNdone(1);
        }

        /**
         * Accumulates the residuals of the current evaluation.
         *
         * @param params ignored.
         */
        @Override
        void accumulate(final double[] params) throws AlgebraException, EvaluationException {
            resetStatistics();
            for (final var dy : residuals[Math.min(accumulations, residuals.length - 1)]) {
                addResidual(dy, sig2i, degreesOfFreedom);
            }
            accumulations++;
        }

        /**
         * Counts the accepted solutions.
         */
        @Override
        void accept() {
            accepted++;
        }

        /**
         * Leaves parameters unchanged.
         *
         * @param lamda ignored.
         * @param step  increments, which are kept at zero.
         */
        @Override
        void solve(final double lamda, final double[] step) throws AlgebraException, FittingException {
            step[0] = 0.0;
        }
    }
}
