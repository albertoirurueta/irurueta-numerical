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
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;

import static org.junit.jupiter.api.Assertions.assertArrayEquals;
import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertNotSame;
import static org.junit.jupiter.api.Assertions.assertSame;

/**
 * Tests of {@link BlockLevenbergMarquardtScalarModel}.
 */
class BlockLevenbergMarquardtScalarModelTest {

    /**
     * Number of common parameters.
     */
    private static final int NUM_COMMON = 2;

    /**
     * Function value returned by the stubbed functions.
     */
    private static final double VALUE = 3.0;

    /**
     * Derivatives returned by the stubbed functions: two common ones followed by the block one.
     */
    private static final double[] DERIVATIVES = {1.5, 2.5, 3.5};

    /**
     * Measured value of the sample used to check residuals.
     */
    private static final double MEASURED = 5.0;

    /**
     * Number of samples used to check that arrays are reused.
     */
    private static final int NUM_SAMPLES = 3;

    /**
     * Number of parameters of the fitted lines: the slope and two intercepts.
     */
    private static final int NUM_LINE_PARAMETERS = 3;

    /**
     * Total number of parameters of blocks of sizes 2, 1 and 2 along with the common ones.
     */
    private static final int NUM_PARAMETERS = 7;

    /**
     * Maximum absolute error of exact computations.
     */
    private static final double ABSOLUTE_ERROR = 1e-12;

    /**
     * Maximum absolute error of the estimated parameters.
     */
    private static final double FIT_ERROR = 1e-6;

    /**
     * A model always has a single output.
     */
    @Test
    void getNumberOfOutputs_whenCalled_returnsOne() {
        final var model = new BlockLevenbergMarquardtScalarModel(new double[1],
                (i, block, commonParams, blockParams, commonDerivatives, blockDerivatives) -> VALUE);

        assertEquals(1, model.getNumberOfOutputs());
    }

    /**
     * The function receives the sample, its block and the common and block parameters taken from all parameters.
     *
     * @throws AlgebraException    if there are numerical instabilities.
     * @throws EvaluationException if function evaluation fails.
     */
    @Test
    void evaluate_whenCalled_passesSampleBlockAndItsParameters() throws AlgebraException, EvaluationException {
        final var samples = new ArrayList<List<Integer>>();
        final var parameters = new ArrayList<double[]>();
        final var model = new BlockLevenbergMarquardtScalarModel(new double[2],
                (i, block, commonParams, blockParams, commonDerivatives, blockDerivatives) -> {
                    samples.add(List.of(i, block));
                    parameters.add(commonParams.clone());
                    parameters.add(blockParams.clone());
                    return VALUE;
                });
        model.initialize(new BlockLevenbergMarquardtSolver.BlockStructure(NUM_COMMON, new int[]{2, 1},
                new int[]{0, 1}));

        model.evaluate(1, 1, new double[]{10.0, 11.0, 20.0, 21.0, 30.0});

        assertEquals(List.of(List.of(1, 1)), samples);
        assertArrayEquals(new double[]{10.0, 11.0}, parameters.get(0));
        assertArrayEquals(new double[]{30.0}, parameters.get(1));
    }

    /**
     * Residual and derivatives are the ones of the last evaluated sample.
     *
     * @throws AlgebraException    if there are numerical instabilities.
     * @throws EvaluationException if function evaluation fails.
     */
    @Test
    void evaluate_whenCalled_providesResidualAndDerivatives() throws AlgebraException, EvaluationException {
        final var model = new BlockLevenbergMarquardtScalarModel(new double[]{MEASURED},
                (i, block, commonParams, blockParams, commonDerivatives, blockDerivatives) -> {
                    commonDerivatives[0] = DERIVATIVES[0];
                    commonDerivatives[1] = DERIVATIVES[1];
                    blockDerivatives[0] = DERIVATIVES[2];
                    return VALUE;
                });
        model.initialize(new BlockLevenbergMarquardtSolver.BlockStructure(NUM_COMMON, new int[]{1}, new int[]{0}));

        model.evaluate(0, 0, new double[NUM_COMMON + 1]);

        assertEquals(MEASURED - VALUE, model.getResidual(0, 0), ABSOLUTE_ERROR);
        assertEquals(DERIVATIVES[0], model.getCommonDerivative(0, 0), ABSOLUTE_ERROR);
        assertEquals(DERIVATIVES[1], model.getCommonDerivative(0, 1), ABSOLUTE_ERROR);
        assertEquals(DERIVATIVES[2], model.getBlockDerivative(0, 0), ABSOLUTE_ERROR);
    }

    /**
     * Blocks of equal size share the arrays passed to the function, and blocks of other sizes do not.
     *
     * @throws AlgebraException    if there are numerical instabilities.
     * @throws EvaluationException if function evaluation fails.
     */
    @Test
    void evaluate_whenBlocksHaveEqualSize_reusesTheirArrays() throws AlgebraException, EvaluationException {
        final var blockParameters = new ArrayList<double[]>();
        final var derivatives = new ArrayList<double[]>();
        final var model = new BlockLevenbergMarquardtScalarModel(new double[NUM_SAMPLES],
                (i, block, commonParams, blockParams, commonDerivatives, blockDerivatives) -> {
                    blockParameters.add(blockParams);
                    derivatives.add(blockDerivatives);
                    return VALUE;
                });
        model.initialize(new BlockLevenbergMarquardtSolver.BlockStructure(NUM_COMMON, new int[]{2, 1, 2},
                new int[]{0, 1, 2}));
        final var params = new double[NUM_PARAMETERS];

        model.evaluate(0, 0, params);
        model.evaluate(1, 1, params);
        model.evaluate(2, 2, params);

        assertSame(blockParameters.get(0), blockParameters.get(2));
        assertSame(derivatives.get(0), derivatives.get(2));
        assertNotSame(blockParameters.get(0), blockParameters.get(1));
        assertNotSame(derivatives.get(0), derivatives.get(1));
    }

    /**
     * Fitting lines sharing their slope, each with its own intercept, estimates the true parameters.
     *
     * @throws FittingException if fitting fails.
     */
    @Test
    void fit_whenLinesShareTheirSlope_estimatesParameters() throws FittingException {
        final var t = new double[]{0.0, 1.0, 2.0, 3.0, 0.0, 1.0, 2.0, 3.0};
        final var sampleBlocks = new int[]{0, 0, 0, 0, 1, 1, 1, 1};
        final var y = new double[]{1.0, 3.0, 5.0, 7.0, -4.0, -2.0, 0.0, 2.0};
        final var sig = new double[]{1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0};
        final var a = new double[NUM_LINE_PARAMETERS];
        final var support = new BlockLevenbergMarquardtSupport();
        support.setBlocks(1, new int[]{1, 1}, sampleBlocks);
        support.getSolver().initializeParameters(a.length);

        support.fit(new BlockLevenbergMarquardtScalarModel(y,
                (i, block, commonParams, blockParams, commonDerivatives, blockDerivatives) -> {
                    commonDerivatives[0] = t[i];
                    blockDerivatives[0] = 1.0;
                    return commonParams[0] * t[i] + blockParams[0];
                }), sig, a);

        assertArrayEquals(new double[]{2.0, 1.0, -4.0}, a, FIT_ERROR);
    }
}
