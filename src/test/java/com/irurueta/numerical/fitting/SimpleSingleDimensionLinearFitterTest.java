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

import com.irurueta.numerical.NotReadyException;
import com.irurueta.statistics.GaussianRandomizer;
import com.irurueta.statistics.UniformRandomizer;
import org.junit.jupiter.api.Test;

import java.util.Random;

import static org.junit.jupiter.api.Assertions.*;

/**
 * Unit tests for {@link SimpleSingleDimensionLinearFitter}.
 */
class SimpleSingleDimensionLinearFitterTest {

    /**
     * Minimum number of polynomial parameters.
     */
    private static final int MIN_POLY_PARAMS = 1;

    /**
     * Maximum number of polynomial parameters.
     */
    private static final int MAX_POLY_PARAMS = 5;

    /**
     * Minimum number of randomly generated points.
     */
    private static final int MIN_POINTS = 500;

    /**
     * Maximum number of randomly generated points.
     */
    private static final int MAX_POINTS = 1000;

    /**
     * Minimum value for randomly generated values.
     */
    private static final double MIN_RANDOM_VALUE = -100.0;

    /**
     * Maximum value for randomly generated values.
     */
    private static final double MAX_RANDOM_VALUE = 100.0;

    /**
     * Minimum value for the randomly generated standard deviation.
     */
    private static final double MIN_SIGMA_VALUE = 1e-4;

    /**
     * Maximum value for the randomly generated standard deviation.
     */
    private static final double MAX_SIGMA_VALUE = 1.0;

    /**
     * Absolute error tolerance (absolute error).
     */
    private static final double ABSOLUTE_ERROR = 1e-1;

    /**
     * Number of parameters of the trigonometric function.
     */
    private static final int TRIGO_PARAMS = 2;

    /**
     * Number of times a test is repeated to avoid random failures.
     */
    private static final int TIMES = 10;

    /**
     * Length of the arrays used to check input data.
     */
    private static final int DATA_LENGTH = 2;

    /**
     * Length of arrays that are shorter than the expected input data.
     */
    private static final int SHORT_DATA_LENGTH = 1;

    /**
     * Constant standard deviation used for input data.
     */
    private static final double CONSTANT_SIGMA = 1.0;

    /**
     * Factor applied to the absolute error when a parameter is freed after being held.
     */
    private static final double FREE_ERROR_FACTOR = 2.0;
    /**
     * Seed of the random generators used by these tests, so that they are reproducible.
     */
    private static final long SEED = 5_331_601_974L;

    /**
     * Checks that the constructor without arguments leaves the fitter with default values.
     */
    @Test
    void constructor_whenNoArguments_setsDefaultValues() {
        final var fitter = new SimpleSingleDimensionLinearFitter();

        assertNull(fitter.getFunctionEvaluator());
        assertNull(fitter.getX());
        assertNull(fitter.getY());
        assertNull(fitter.getSig());
        assertFalse(fitter.isReady());
    }

    /**
     * Checks that the constructor with input data keeps the provided arrays.
     *
     * @throws FittingException if fitting fails.
     */
    @Test
    void constructor_whenInputData_setsInputData() throws FittingException {
        final var x = new double[DATA_LENGTH];
        final var y = new double[DATA_LENGTH];
        final var sig = new double[DATA_LENGTH];

        final var fitter = new SimpleSingleDimensionLinearFitter(x, y, sig);

        assertNull(fitter.getFunctionEvaluator());
        assertSame(fitter.getX(), x);
        assertSame(fitter.getY(), y);
        assertSame(fitter.getSig(), sig);
        assertFalse(fitter.isReady());
    }

    /**
     * Checks that the constructor with input data throws when array lengths differ.
     */
    @Test
    void constructor_whenInputDataWithDifferentLengths_throwsIllegalArgumentException() {
        final var x = new double[DATA_LENGTH];
        final var y = new double[DATA_LENGTH];
        final var sig = new double[DATA_LENGTH];
        final var shortX = new double[SHORT_DATA_LENGTH];
        final var shortY = new double[SHORT_DATA_LENGTH];
        final var shortSig = new double[SHORT_DATA_LENGTH];

        assertThrows(IllegalArgumentException.class, () -> new SimpleSingleDimensionLinearFitter(shortX, y, sig));
        assertThrows(IllegalArgumentException.class, () -> new SimpleSingleDimensionLinearFitter(x, shortY, sig));
        assertThrows(IllegalArgumentException.class, () -> new SimpleSingleDimensionLinearFitter(x, y, shortSig));
    }

    /**
     * Checks that the constructor with input data and constant sigma fills sigmas with the constant value.
     */
    @Test
    void constructor_whenConstantSigma_setsInputDataAndConstantSigmas() {
        final var x = new double[DATA_LENGTH];
        final var y = new double[DATA_LENGTH];

        final var fitter = new SimpleSingleDimensionLinearFitter(x, y, CONSTANT_SIGMA);

        assertNull(fitter.getFunctionEvaluator());
        assertSame(x, fitter.getX());
        assertSame(y, fitter.getY());
        assertNotNull(fitter.getSig());
        for (var i = 0; i < fitter.getSig().length; i++) {
            assertEquals(CONSTANT_SIGMA, fitter.getSig()[i], 0.0);
        }
        assertFalse(fitter.isReady());
    }

    /**
     * Checks that the constructor with input data and constant sigma throws when array lengths differ.
     */
    @Test
    void constructor_whenConstantSigmaAndDifferentLengths_throwsIllegalArgumentException() {
        final var x = new double[DATA_LENGTH];
        final var y = new double[DATA_LENGTH];
        final var shortX = new double[SHORT_DATA_LENGTH];
        final var shortY = new double[SHORT_DATA_LENGTH];

        assertThrows(IllegalArgumentException.class,
                () -> new SimpleSingleDimensionLinearFitter(shortX, y, CONSTANT_SIGMA));
        assertThrows(IllegalArgumentException.class,
                () -> new SimpleSingleDimensionLinearFitter(x, shortY, CONSTANT_SIGMA));
    }

    /**
     * Checks that the constructor with an evaluator keeps the evaluator and has no input data.
     *
     * @throws FittingException if fitting fails.
     */
    @Test
    void constructor_whenEvaluator_setsEvaluator() throws FittingException {
        final var evaluator = createEvaluator();

        final var fitter = new SimpleSingleDimensionLinearFitter(evaluator);

        assertSame(fitter.getFunctionEvaluator(), evaluator);
        assertNull(fitter.getX());
        assertNull(fitter.getY());
        assertNull(fitter.getSig());
        assertFalse(fitter.isReady());
    }

    /**
     * Checks that the constructor with an evaluator and input data leaves the fitter ready.
     *
     * @throws FittingException if fitting fails.
     */
    @Test
    void constructor_whenEvaluatorAndInputData_setsValuesAndIsReady() throws FittingException {
        final var evaluator = createEvaluator();
        final var x = new double[DATA_LENGTH];
        final var y = new double[DATA_LENGTH];
        final var sig = new double[DATA_LENGTH];

        final var fitter = new SimpleSingleDimensionLinearFitter(evaluator, x, y, sig);

        assertSame(fitter.getFunctionEvaluator(), evaluator);
        assertSame(fitter.getX(), x);
        assertSame(fitter.getY(), y);
        assertSame(fitter.getSig(), sig);
        assertTrue(fitter.isReady());
    }

    /**
     * Checks that the constructor with an evaluator and input data throws when array lengths differ.
     */
    @Test
    void constructor_whenEvaluatorAndInputDataWithDifferentLengths_throwsIllegalArgumentException() {
        final var evaluator = createEvaluator();
        final var x = new double[DATA_LENGTH];
        final var y = new double[DATA_LENGTH];
        final var sig = new double[DATA_LENGTH];
        final var shortX = new double[SHORT_DATA_LENGTH];
        final var shortY = new double[SHORT_DATA_LENGTH];
        final var shortSig = new double[SHORT_DATA_LENGTH];

        assertThrows(IllegalArgumentException.class,
                () -> new SimpleSingleDimensionLinearFitter(evaluator, shortX, y, sig));
        assertThrows(IllegalArgumentException.class,
                () -> new SimpleSingleDimensionLinearFitter(evaluator, x, shortY, sig));
        assertThrows(IllegalArgumentException.class,
                () -> new SimpleSingleDimensionLinearFitter(evaluator, x, y, shortSig));
    }

    /**
     * Checks that the constructor with an evaluator, input data and constant sigma fills sigmas with the constant.
     *
     * @throws FittingException if fitting fails.
     */
    @Test
    void constructor_whenEvaluatorAndConstantSigma_setsValuesAndConstantSigmas() throws FittingException {
        final var evaluator = createEvaluator();
        final var x = new double[DATA_LENGTH];
        final var y = new double[DATA_LENGTH];

        final var fitter = new SimpleSingleDimensionLinearFitter(evaluator, x, y, CONSTANT_SIGMA);

        assertSame(evaluator, fitter.getFunctionEvaluator());
        assertSame(x, fitter.getX());
        assertSame(y, fitter.getY());
        assertNotNull(fitter.getSig());
        for (var i = 0; i < fitter.getSig().length; i++) {
            assertEquals(CONSTANT_SIGMA, fitter.getSig()[i], 0.0);
        }
        assertTrue(fitter.isReady());
    }

    /**
     * Checks that the constructor with an evaluator, input data and constant sigma throws when lengths differ.
     */
    @Test
    void constructor_whenEvaluatorAndConstantSigmaWithDifferentLengths_throwsIllegalArgumentException() {
        final var evaluator = createEvaluator();
        final var x = new double[DATA_LENGTH];
        final var y = new double[DATA_LENGTH];
        final var shortX = new double[SHORT_DATA_LENGTH];
        final var shortY = new double[SHORT_DATA_LENGTH];

        assertThrows(IllegalArgumentException.class,
                () -> new SimpleSingleDimensionLinearFitter(evaluator, shortX, y, CONSTANT_SIGMA));
        assertThrows(IllegalArgumentException.class,
                () -> new SimpleSingleDimensionLinearFitter(evaluator, x, shortY, CONSTANT_SIGMA));
    }

    /**
     * Checks that a new fitter has no function evaluator.
     */
    @Test
    void getFunctionEvaluator_whenDefault_returnsNull() {
        final var fitter = new SimpleSingleDimensionLinearFitter();

        assertNull(fitter.getFunctionEvaluator());
    }

    /**
     * Checks that a function evaluator can be set.
     *
     * @throws FittingException if fitting fails.
     */
    @Test
    void setFunctionEvaluator_whenValidEvaluator_updatesEvaluator() throws FittingException {
        final var fitter = new SimpleSingleDimensionLinearFitter();
        final var evaluator = createEvaluator();

        fitter.setFunctionEvaluator(evaluator);

        assertSame(fitter.getFunctionEvaluator(), evaluator);
    }

    /**
     * Checks that a new fitter has no input data.
     */
    @Test
    void getX_whenDefault_returnsNull() {
        final var fitter = new SimpleSingleDimensionLinearFitter();

        assertNull(fitter.getX());
        assertNull(fitter.getY());
        assertNull(fitter.getSig());
    }

    /**
     * Checks that input data can be set.
     */
    @Test
    void setInputData_whenValidData_updatesInputData() {
        final var fitter = new SimpleSingleDimensionLinearFitter();

        final var x = new double[DATA_LENGTH];
        final var y = new double[DATA_LENGTH];
        final var sig = new double[DATA_LENGTH];

        fitter.setInputData(x, y, sig);

        assertSame(x, fitter.getX());
        assertSame(y, fitter.getY());
        assertSame(sig, fitter.getSig());
    }

    /**
     * Checks that setting input data with arrays of different lengths throws.
     */
    @Test
    void setInputData_whenDifferentLengths_throwsIllegalArgumentException() {
        final var fitter = new SimpleSingleDimensionLinearFitter();

        final var x = new double[DATA_LENGTH];
        final var y = new double[DATA_LENGTH];
        final var sig = new double[DATA_LENGTH];
        final var wrong = new double[SHORT_DATA_LENGTH];

        assertThrows(IllegalArgumentException.class, () -> fitter.setInputData(wrong, y, sig));
        assertThrows(IllegalArgumentException.class, () -> fitter.setInputData(x, wrong, sig));
        assertThrows(IllegalArgumentException.class, () -> fitter.setInputData(x, y, wrong));
    }

    /**
     * Checks that a new fitter has no input data when a constant sigma is used.
     */
    @Test
    void getSig_whenDefault_returnsNull() {
        final var fitter = new SimpleSingleDimensionLinearFitter();

        assertNull(fitter.getX());
        assertNull(fitter.getY());
        assertNull(fitter.getSig());
    }

    /**
     * Checks that input data with a constant sigma can be set.
     */
    @Test
    void setInputData_whenConstantSigma_updatesInputDataAndConstantSigmas() {
        final var fitter = new SimpleSingleDimensionLinearFitter();

        final var x = new double[DATA_LENGTH];
        final var y = new double[DATA_LENGTH];

        fitter.setInputData(x, y, CONSTANT_SIGMA);

        assertSame(x, fitter.getX());
        assertSame(y, fitter.getY());
        assertNotNull(fitter.getSig());
        for (var i = 0; i < fitter.getSig().length; i++) {
            assertEquals(CONSTANT_SIGMA, fitter.getSig()[i], 0.0);
        }
    }

    /**
     * Checks that setting input data with a constant sigma and arrays of different lengths throws.
     */
    @Test
    void setInputData_whenConstantSigmaAndDifferentLengths_throwsIllegalArgumentException() {
        final var fitter = new SimpleSingleDimensionLinearFitter();

        final var x = new double[DATA_LENGTH];
        final var y = new double[DATA_LENGTH];
        final var wrong = new double[SHORT_DATA_LENGTH];

        assertThrows(IllegalArgumentException.class, () -> fitter.setInputData(wrong, y, CONSTANT_SIGMA));
        assertThrows(IllegalArgumentException.class, () -> fitter.setInputData(x, wrong, CONSTANT_SIGMA));
    }

    /**
     * Checks that a new fitter is not ready.
     */
    @Test
    void isReady_whenDefault_returnsFalse() {
        final var fitter = new SimpleSingleDimensionLinearFitter();

        assertFalse(fitter.isReady());
    }

    /**
     * Checks that a fitter with input data and without function evaluator is not ready.
     */
    @Test
    void isReady_whenOnlyInputData_returnsFalse() {
        final var fitter = new SimpleSingleDimensionLinearFitter();

        fitter.setInputData(new double[DATA_LENGTH], new double[DATA_LENGTH], new double[DATA_LENGTH]);

        assertFalse(fitter.isReady());
    }

    /**
     * Checks that a fitter with input data and function evaluator is ready.
     *
     * @throws FittingException if fitting fails.
     */
    @Test
    void isReady_whenInputDataAndEvaluator_returnsTrue() throws FittingException {
        final var fitter = new SimpleSingleDimensionLinearFitter();

        fitter.setInputData(new double[DATA_LENGTH], new double[DATA_LENGTH], new double[DATA_LENGTH]);
        fitter.setFunctionEvaluator(createEvaluator());

        assertTrue(fitter.isReady());
    }

    /**
     * Checks that polynomial parameters are estimated.
     *
     * @throws FittingException if it occurs.
     * @throws NotReadyException if it occurs.
     */
    @Test
    void fit_whenPolynomial_estimatesParameters() throws FittingException, NotReadyException {
        var numValid = 0;
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var errorRandom = new Random(SEED + 1);
        for (var t = 0; t < TIMES; t++) {
            final var nparams = randomizer.nextInt(MIN_POLY_PARAMS, MAX_POLY_PARAMS);
            final var npoints = randomizer.nextInt(MIN_POINTS, MAX_POINTS);

            final var sigma = randomizer.nextDouble(MIN_SIGMA_VALUE, MAX_SIGMA_VALUE);

            final var params = new double[nparams];
            for (var i = 0; i < nparams; i++) {
                params[i] = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
            }

            final var y = new double[npoints];
            final var x = new double[npoints];
            final var errorRandomizer = new GaussianRandomizer(errorRandom, 0.0, sigma);
            for (var i = 0; i < npoints; i++) {
                x[i] = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
                y[i] = 0.0;
                for (var j = 0; j < nparams; j++) {
                    y[i] += params[j] * Math.pow(x[i], j);
                }
                final var error = errorRandomizer.nextDouble();
                y[i] += error;
            }

            final var evaluator = new LinearFitterSingleDimensionFunctionEvaluator() {
                @Override
                public double[] createResultArray() {
                    return new double[nparams];
                }

                @Override
                public void evaluate(final double point, final double[] result) {
                    for (var i = 0; i < result.length; i++) {
                        result[i] = Math.pow(point, i);
                    }
                }
            };

            final var fitter = new SimpleSingleDimensionLinearFitter(evaluator, x, y, CONSTANT_SIGMA);

            // check default values
            assertNotNull(fitter.getA());
            assertNotNull(fitter.getCovar());
            assertEquals(0.0, fitter.getChisq(), 0.0);
            assertFalse(fitter.isResultAvailable());
            assertTrue(fitter.isReady());

            // fit
            fitter.fit();

            // check correctness
            assertTrue(fitter.isResultAvailable());
            assertNotNull(fitter.getA());
            assertEquals(nparams, fitter.getA().length);
            var failed = false;
            for (var i = 0; i < nparams; i++) {
                if (Math.abs(fitter.getA()[i] - params[i]) > ABSOLUTE_ERROR) {
                    failed = true;
                    break;
                }
                assertEquals(fitter.getA()[i], params[i], ABSOLUTE_ERROR);
            }
            if (failed) {
                continue;
            }
            assertNotNull(fitter.getCovar());
            assertTrue(fitter.getChisq() > 0);

            numValid++;
            break;
        }

        assertTrue(numValid > 0);
    }

    /**
     * Checks that parameters of a trigonometric function are estimated.
     *
     * @throws FittingException if it occurs.
     * @throws NotReadyException if it occurs.
     */
    @Test
    void fit_whenTrigonometricFunction_estimatesParameters() throws FittingException, NotReadyException {
        var numValid = 0;
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var errorRandom = new Random(SEED + 1);
        for (var t = 0; t < TIMES; t++) {
            final var npoints = randomizer.nextInt(MIN_POINTS, MAX_POINTS);

            final var sigma = randomizer.nextDouble(MIN_SIGMA_VALUE, MAX_SIGMA_VALUE);

            final var params = new double[TRIGO_PARAMS];
            for (var i = 0; i < TRIGO_PARAMS; i++) {
                params[i] = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
            }

            final var y = new double[npoints];
            final var x = new double[npoints];
            final var errorRandomizer = new GaussianRandomizer(errorRandom, 0.0, sigma);
            // function: y(x) = a * cos(x) + b * sin(x)
            for (var i = 0; i < npoints; i++) {
                x[i] = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
                final var error = errorRandomizer.nextDouble();
                y[i] = params[0] * Math.sin(x[i]) + params[1] * Math.cos(x[i]) + error;
            }

            final var evaluator = new LinearFitterSingleDimensionFunctionEvaluator() {

                @Override
                public double[] createResultArray() {
                    return new double[TRIGO_PARAMS];
                }

                @Override
                public void evaluate(final double point, final double[] result) {
                    result[0] = Math.sin(point);
                    result[1] = Math.cos(point);
                }
            };

            final var fitter = new SimpleSingleDimensionLinearFitter(evaluator, x, y, CONSTANT_SIGMA);

            // check default values
            assertNotNull(fitter.getA());
            assertNotNull(fitter.getCovar());
            assertEquals(0.0, fitter.getChisq(), 0.0);
            assertFalse(fitter.isResultAvailable());
            assertTrue(fitter.isReady());

            // fit
            fitter.fit();

            // check correctness
            assertTrue(fitter.isResultAvailable());
            assertNotNull(fitter.getA());
            assertEquals(TRIGO_PARAMS, fitter.getA().length);
            var failed = false;
            for (var i = 0; i < TRIGO_PARAMS; i++) {
                if (Math.abs(fitter.getA()[i] - params[i]) > ABSOLUTE_ERROR) {
                    failed = true;
                    break;
                }
                assertEquals(fitter.getA()[i], params[i], ABSOLUTE_ERROR);
            }

            if (failed) {
                continue;
            }

            assertNotNull(fitter.getCovar());
            assertTrue(fitter.getChisq() > 0);

            numValid++;
            break;
        }

        assertTrue(numValid > 0);
    }

    /**
     * Checks that fitting works while holding and freeing parameters, and that holding all of them fails.
     *
     * @throws FittingException if it occurs.
     * @throws NotReadyException if it occurs.
     */
    @Test
    void fit_whenHoldAndFreeParameters_estimatesFreeParameters() throws FittingException, NotReadyException {
        var numValid = 0;
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var errorRandom = new Random(SEED + 1);
        for (var t = 0; t < TIMES; t++) {
            final var npoints = randomizer.nextInt(MIN_POINTS, MAX_POINTS);

            final var sigma = randomizer.nextDouble(MIN_SIGMA_VALUE, MAX_SIGMA_VALUE);

            final var params = new double[TRIGO_PARAMS];
            for (var i = 0; i < TRIGO_PARAMS; i++) {
                params[i] = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
            }

            final var y = new double[npoints];
            final var x = new double[npoints];
            final var errorRandomizer = new GaussianRandomizer(errorRandom, 0.0, sigma);
            // function: y(x) = a * cos(x) + b * sin(x)
            for (var i = 0; i < npoints; i++) {
                x[i] = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
                final var error = errorRandomizer.nextDouble();
                y[i] = params[0] * Math.sin(x[i]) + params[1] * Math.cos(x[i]) + error;
            }

            final var evaluator = new LinearFitterSingleDimensionFunctionEvaluator() {

                @Override
                public double[] createResultArray() {
                    return new double[TRIGO_PARAMS];
                }

                @Override
                public void evaluate(final double point, final double[] result) {
                    result[0] = Math.sin(point);
                    result[1] = Math.cos(point);
                }
            };

            final var fitter = new SimpleSingleDimensionLinearFitter(evaluator, x, y, CONSTANT_SIGMA);

            // check default values
            assertNotNull(fitter.getA());
            assertNotNull(fitter.getCovar());
            assertEquals(0.0, fitter.getChisq(), 0.0);
            assertFalse(fitter.isResultAvailable());
            assertTrue(fitter.isReady());

            // hold first parameter
            fitter.hold(0, params[0]);

            // fit
            fitter.fit();

            // check correctness
            assertTrue(fitter.isResultAvailable());
            // first parameter is hold and matches exactly
            assertEquals(params[0], fitter.getA()[0], 0.0);
            if (Math.abs(fitter.getA()[1] - params[1]) > ABSOLUTE_ERROR) {
                continue;
            }
            assertEquals(params[1], fitter.getA()[1], ABSOLUTE_ERROR);
            assertNotNull(fitter.getCovar());
            assertTrue(fitter.getChisq() > 0);

            // release first parameter
            fitter.free(0);

            // hold 2nd parameter
            fitter.hold(1, params[1]);

            // fit
            fitter.fit();

            // check correctness
            assertTrue(fitter.isResultAvailable());
            assertEquals(params[0], fitter.getA()[0], FREE_ERROR_FACTOR * ABSOLUTE_ERROR);
            // second parameter is hold and matches exactly
            assertEquals(params[1], fitter.getA()[1], 0.0);
            assertNotNull(fitter.getCovar());
            assertTrue(fitter.getChisq() > 0);

            // Force FittingException (by holding all parameters)
            fitter.hold(0, params[0]);
            fitter.hold(1, params[1]);

            assertThrows(FittingException.class, fitter::fit);

            numValid++;
            break;
        }

        assertTrue(numValid > 0);
    }

    /**
     * Creates a function evaluator that requires two parameters and does not evaluate anything.
     *
     * @return created evaluator.
     */
    private static LinearFitterSingleDimensionFunctionEvaluator createEvaluator() {
        return new LinearFitterSingleDimensionFunctionEvaluator() {

            @Override
            public double[] createResultArray() {
                return new double[DATA_LENGTH];
            }

            @Override
            public void evaluate(final double point, final double[] result) {
                // no action needed
            }
        };
    }
}
