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

import com.irurueta.algebra.Matrix;
import com.irurueta.algebra.Utils;
import com.irurueta.numerical.EvaluationException;
import com.irurueta.numerical.GradientEstimator;
import com.irurueta.numerical.MultiDimensionFunctionEvaluatorListener;
import com.irurueta.numerical.NotReadyException;
import com.irurueta.statistics.ChiSqDist;
import com.irurueta.statistics.GaussianRandomizer;
import com.irurueta.statistics.MaxIterationsExceededException;
import com.irurueta.statistics.MultivariateNormalDist;
import com.irurueta.statistics.NormalDist;
import com.irurueta.statistics.UniformRandomizer;
import org.junit.jupiter.api.Test;

import java.util.Arrays;
import java.util.Random;
import java.util.logging.Level;
import java.util.logging.Logger;

import static org.junit.jupiter.api.Assertions.*;

/**
 * Unit tests for {@link LevenbergMarquardtSingleDimensionFitter}.
 */
class LevenbergMarquardtSingleDimensionFitterTest {

    /**
     * Logger used to report test diagnostics.
     */
    private static final Logger LOGGER = Logger.getLogger(LevenbergMarquardtSingleDimensionFitterTest.class.getName());

    /**
     * Minimum value for points.
     */
    private static final int MIN_POINTS = 500;

    /**
     * Maximum value for points.
     */
    private static final int MAX_POINTS = 1000;

    /**
     * Minimum value for random value.
     */
    private static final double MIN_RANDOM_VALUE = -100.0;

    /**
     * Maximum value for random value.
     */
    private static final double MAX_RANDOM_VALUE = 100.0;

    /**
     * Minimum value for sigma value.
     */
    private static final double MIN_SIGMA_VALUE = 1e-4;

    /**
     * Maximum value for sigma value.
     */
    private static final double MAX_SIGMA_VALUE = 1e-3;

    /**
     * Absolute error tolerance (absolute error).
     */
    private static final double ABSOLUTE_ERROR = 1e-1;

    /**
     * Absolute error tolerance (small absolute error).
     */
    private static final double SMALL_ABSOLUTE_ERROR = 1e-5;

    /**
     * Number of parameters of the constant function.
     */
    private static final int CONSTANT_PARAMS = 1;

    /**
     * Minimum value for constant.
     */
    private static final double MIN_CONSTANT = -100.0;

    /**
     * Maximum value for constant.
     */
    private static final double MAX_CONSTANT = 100.0;

    /**
     * Number of parameters of the line1 function.
     */
    private static final int LINE1_PARAMS = 1;

    /**
     * Minimum value for line1 a.
     */
    private static final double MIN_LINE1_A = -3.0;

    /**
     * Maximum value for line1 a.
     */
    private static final double MAX_LINE1_A = 3.0;

    /**
     * Number of parameters of the line2 function.
     */
    private static final int LINE2_PARAMS = 2;

    /**
     * Minimum value for line2 a.
     */
    private static final double MIN_LINE2_A = -3.0;

    /**
     * Maximum value for line2 a.
     */
    private static final double MAX_LINE2_A = 3.0;

    /**
     * Minimum value for line2 b.
     */
    private static final double MIN_LINE2_B = -10.0;

    /**
     * Maximum value for line2 b.
     */
    private static final double MAX_LINE2_B = 10.0;

    /**
     * Number of parameters of the sine function.
     */
    private static final int SINE_PARAMS = 3;

    /**
     * Minimum value for sine amplitude.
     */
    private static final double MIN_SINE_AMPLITUDE = 0.5;

    /**
     * Maximum value for sine amplitude.
     */
    private static final double MAX_SINE_AMPLITUDE = 10.0;

    /**
     * Minimum value for sine freq.
     */
    private static final double MIN_SINE_FREQ = 0.5;

    /**
     * Maximum value for sine freq.
     */
    private static final double MAX_SINE_FREQ = 100.0;

    /**
     * Minimum value for sine phase.
     */
    private static final double MIN_SINE_PHASE = -Math.PI;

    /**
     * Maximum value for sine phase.
     */
    private static final double MAX_SINE_PHASE = Math.PI;

    /**
     * Number of parameters of the gauss function.
     */
    private static final int GAUSS_PARAMS = 3;

    /**
     * Minimum value for gaussians.
     */
    private static final int MIN_GAUSSIANS = 1;

    /**
     * Maximum value for gaussians.
     */
    private static final int MAX_GAUSSIANS = 3;

    /**
     * Number of times a test is repeated to avoid random failures.
     */
    private static final int TIMES = 50;

    /**
     * Number of samples used to estimate covariance.
     */
    private static final int N_SAMPLES = 1000000;

    /**
     * Length of the arrays used to check input data.
     */
    private static final int DATA_LENGTH = 2;

    /**
     * Constant standard deviation used for input data.
     */
    private static final double CONSTANT_SIGMA = 1.0;

    /**
     * New value for the number of consecutive iterations used to check the setter.
     */
    private static final int NEW_NDONE = 5;

    /**
     * New value for the maximum number of iterations used to check the setter.
     */
    private static final int NEW_ITMAX = 10;

    /**
     * New value for the tolerance used to check the setter.
     */
    private static final double NEW_TOL = 1e-1;

    /**
     * Invalid value (not strictly positive) used to check setters.
     */
    private static final int INVALID_VALUE = 0;

    /**
     * Number of parameters per Gaussian term.
     */
    private static final int PARAMS_PER_TERM = 3;
    /**
     * Seed of the random generators used by these tests, so that they are reproducible.
     */
    private static final long SEED = 3_804_121_213L;

    /**
     * Number of dimensions of the problems used to check the chi square statistics.
     */
    private static final int STATISTICS_DIMENSIONS = 1;

    /**
     * Number of parameters of each block of the problems used to check the chi square statistics.
     */
    private static final int[] STATISTICS_BLOCK_SIZES = {1, 2, 3, 1, 2};

    /**
     * Checks that the constructor without arguments leaves the fitter with default values.
     */
    @Test
    void constructor_whenNoArguments_setsDefaultValues() {
        final var fitter = new LevenbergMarquardtSingleDimensionFitter();

        assertFalse(fitter.isResultAvailable());
        assertFalse(fitter.isReady());
        assertNull(fitter.getX());
        assertNull(fitter.getY());
        assertNull(fitter.getSig());
        assertNull(fitter.getA());
        assertNull(fitter.getCovar());
        assertNull(fitter.getFunctionEvaluator());
        assertNull(fitter.getAlpha());
        assertDefaultConfiguration(fitter);
    }

    /**
     * Checks that the constructor with input data keeps the provided values.
     */
    @Test
    void constructor_whenInputData_setsInputData() {
        final var nPoints = DATA_LENGTH;
        final var x = new double[nPoints];
        final var y = new double[nPoints];
        final var sig = new double[nPoints];

        final var fitter = new LevenbergMarquardtSingleDimensionFitter(x, y, sig);

        assertFalse(fitter.isResultAvailable());
        assertFalse(fitter.isReady());
        assertSame(fitter.getX(), x);
        assertSame(fitter.getY(), y);
        assertSame(fitter.getSig(), sig);
        assertNull(fitter.getA());
        assertNull(fitter.getCovar());
        assertNull(fitter.getFunctionEvaluator());
        assertNull(fitter.getAlpha());
        assertDefaultConfiguration(fitter);
    }

    /**
     * Checks that the constructor with input data throws when sizes differ.
     */
    @Test
    void constructor_whenInputDataWithDifferentSizes_throwsIllegalArgumentException() {
        final var nPoints = DATA_LENGTH;
        final var x = new double[nPoints];
        final var y = new double[nPoints];
        final var sig = new double[nPoints];
        final var shortX = new double[nPoints - 1];
        final var shortY = new double[nPoints - 1];
        final var shortSig = new double[nPoints - 1];

        assertThrows(IllegalArgumentException.class, () -> new LevenbergMarquardtSingleDimensionFitter(shortX, y, sig));
        assertThrows(IllegalArgumentException.class, () -> new LevenbergMarquardtSingleDimensionFitter(x, shortY, sig));
        assertThrows(IllegalArgumentException.class, () -> new LevenbergMarquardtSingleDimensionFitter(x, y, shortSig));
    }

    /**
     * Checks that the constructor with input data and constant sigma fills sigmas with the constant value.
     */
    @Test
    void constructor_whenConstantSigma_setsInputDataAndConstantSigmas() {
        final var nPoints = DATA_LENGTH;
        final var x = new double[nPoints];
        final var y = new double[nPoints];

        final var fitter = new LevenbergMarquardtSingleDimensionFitter(x, y, CONSTANT_SIGMA);

        assertFalse(fitter.isResultAvailable());
        assertFalse(fitter.isReady());
        assertSame(fitter.getX(), x);
        assertSame(fitter.getY(), y);
        assertNotNull(fitter.getSig());
        for (var i = 0; i < fitter.getSig().length; i++) {
            assertEquals(CONSTANT_SIGMA, fitter.getSig()[i], 0.0);
        }
        assertNull(fitter.getA());
        assertNull(fitter.getCovar());
        assertNull(fitter.getFunctionEvaluator());
        assertNull(fitter.getAlpha());
        assertDefaultConfiguration(fitter);
    }

    /**
     * Checks that the constructor with input data and constant sigma throws when sizes differ.
     */
    @Test
    void constructor_whenConstantSigmaAndDifferentSizes_throwsIllegalArgumentException() {
        final var nPoints = DATA_LENGTH;
        final var x = new double[nPoints];
        final var y = new double[nPoints];
        final var shortX = new double[nPoints - 1];
        final var shortY = new double[nPoints - 1];

        assertThrows(IllegalArgumentException.class,
                () -> new LevenbergMarquardtSingleDimensionFitter(shortX, y, CONSTANT_SIGMA));
        assertThrows(IllegalArgumentException.class,
                () -> new LevenbergMarquardtSingleDimensionFitter(x, shortY, CONSTANT_SIGMA));
    }

    /**
     * Checks that the constructor with an evaluator keeps the evaluator and initializes parameters.
     *
     * @throws FittingException if fitting fails.
     */
    @Test
    void constructor_whenEvaluator_setsEvaluator() throws FittingException {
        final var nPoints = DATA_LENGTH;
        final var evaluator = createEvaluator(GAUSS_PARAMS);

        final var fitter = new LevenbergMarquardtSingleDimensionFitter(evaluator);

        assertFalse(fitter.isResultAvailable());
        assertFalse(fitter.isReady());
        assertNull(fitter.getX());
        assertNull(fitter.getY());
        assertNull(fitter.getSig());
        assertSame(fitter.getFunctionEvaluator(), evaluator);
        assertEvaluatorSizes(fitter, GAUSS_PARAMS);
        assertDefaultConfiguration(fitter);
    }

    /**
     * Checks that the constructor with an evaluator and input data leaves the fitter ready.
     *
     * @throws FittingException if fitting fails.
     */
    @Test
    void constructor_whenEvaluatorAndInputData_setsValuesAndIsReady() throws FittingException {
        final var nPoints = DATA_LENGTH;
        final var evaluator = createEvaluator(GAUSS_PARAMS);
        final var x = new double[nPoints];
        final var y = new double[nPoints];
        final var sig = new double[nPoints];

        final var fitter = new LevenbergMarquardtSingleDimensionFitter(evaluator, x, y, sig);

        assertFalse(fitter.isResultAvailable());
        assertTrue(fitter.isReady());
        assertSame(fitter.getX(), x);
        assertSame(fitter.getY(), y);
        assertSame(fitter.getSig(), sig);
        assertSame(fitter.getFunctionEvaluator(), evaluator);
        assertEvaluatorSizes(fitter, GAUSS_PARAMS);
        assertDefaultConfiguration(fitter);
    }

    /**
     * Checks that the constructor with an evaluator and input data throws when sizes differ.
     */
    @Test
    void constructor_whenEvaluatorAndInputDataWithDifferentSizes_throwsIllegalArgumentException() {
        final var nPoints = DATA_LENGTH;
        final var evaluator = createEvaluator(GAUSS_PARAMS);
        final var x = new double[nPoints];
        final var y = new double[nPoints];
        final var sig = new double[nPoints];
        final var shortX = new double[nPoints - 1];
        final var shortY = new double[nPoints - 1];
        final var shortSig = new double[nPoints - 1];

        assertThrows(IllegalArgumentException.class,
                () -> new LevenbergMarquardtSingleDimensionFitter(evaluator, shortX, y, sig));
        assertThrows(IllegalArgumentException.class,
                () -> new LevenbergMarquardtSingleDimensionFitter(evaluator, x, shortY, sig));
        assertThrows(IllegalArgumentException.class,
                () -> new LevenbergMarquardtSingleDimensionFitter(evaluator, x, y, shortSig));
    }

    /**
     * Checks that the constructor with an evaluator, input data and constant sigma fills sigmas with the constant.
     *
     * @throws FittingException if fitting fails.
     */
    @Test
    void constructor_whenEvaluatorAndConstantSigma_setsValuesAndConstantSigmas() throws FittingException {
        final var nPoints = DATA_LENGTH;
        final var evaluator = createEvaluator(GAUSS_PARAMS);
        final var x = new double[nPoints];
        final var y = new double[nPoints];

        final var fitter = new LevenbergMarquardtSingleDimensionFitter(evaluator, x, y, CONSTANT_SIGMA);

        assertFalse(fitter.isResultAvailable());
        assertTrue(fitter.isReady());
        assertSame(fitter.getX(), x);
        assertSame(fitter.getY(), y);
        assertNotNull(fitter.getSig());
        for (var i = 0; i < fitter.getSig().length; i++) {
            assertEquals(CONSTANT_SIGMA, fitter.getSig()[i], 0.0);
        }
        assertSame(fitter.getFunctionEvaluator(), evaluator);
        assertEvaluatorSizes(fitter, GAUSS_PARAMS);
        assertDefaultConfiguration(fitter);
    }

    /**
     * Checks that the constructor with an evaluator, input data and constant sigma throws when sizes differ.
     */
    @Test
    void constructor_whenEvaluatorAndConstantSigmaWithDifferentSizes_throwsIllegalArgumentException() {
        final var nPoints = DATA_LENGTH;
        final var evaluator = createEvaluator(GAUSS_PARAMS);
        final var x = new double[nPoints];
        final var y = new double[nPoints];
        final var shortX = new double[nPoints - 1];
        final var shortY = new double[nPoints - 1];

        assertThrows(IllegalArgumentException.class,
                () -> new LevenbergMarquardtSingleDimensionFitter(evaluator, shortX, y, CONSTANT_SIGMA));
        assertThrows(IllegalArgumentException.class,
                () -> new LevenbergMarquardtSingleDimensionFitter(evaluator, x, shortY, CONSTANT_SIGMA));
    }

    /**
     * Checks that a new fitter uses the default value for the number of consecutive iterations.
     */
    @Test
    void getNdone_whenDefault_returnsDefaultValue() {
        final var fitter = new LevenbergMarquardtSingleDimensionFitter();

        assertEquals(LevenbergMarquardtSingleDimensionFitter.DEFAULT_NDONE, fitter.getNdone());
    }

    /**
     * Checks that the number of consecutive iterations can be set.
     */
    @Test
    void setNdone_whenValidValue_updatesValue() {
        final var fitter = new LevenbergMarquardtSingleDimensionFitter();

        fitter.setNdone(NEW_NDONE);

        assertEquals(NEW_NDONE, fitter.getNdone());
    }

    /**
     * Checks that an invalid number of consecutive iterations is rejected.
     */
    @Test
    void setNdone_whenInvalidValue_throwsIllegalArgumentException() {
        final var fitter = new LevenbergMarquardtSingleDimensionFitter();

        assertThrows(IllegalArgumentException.class, () -> fitter.setNdone(INVALID_VALUE));
    }

    /**
     * Checks that a new fitter uses the default value for the maximum number of iterations.
     */
    @Test
    void getItmax_whenDefault_returnsDefaultValue() {
        final var fitter = new LevenbergMarquardtSingleDimensionFitter();

        assertEquals(LevenbergMarquardtSingleDimensionFitter.DEFAULT_ITMAX, fitter.getItmax());
    }

    /**
     * Checks that the maximum number of iterations can be set.
     */
    @Test
    void setItmax_whenValidValue_updatesValue() {
        final var fitter = new LevenbergMarquardtSingleDimensionFitter();

        fitter.setItmax(NEW_ITMAX);

        assertEquals(NEW_ITMAX, fitter.getItmax());
    }

    /**
     * Checks that an invalid maximum number of iterations is rejected.
     */
    @Test
    void setItmax_whenInvalidValue_throwsIllegalArgumentException() {
        final var fitter = new LevenbergMarquardtSingleDimensionFitter();

        assertThrows(IllegalArgumentException.class, () -> fitter.setItmax(INVALID_VALUE));
    }

    /**
     * Checks that a new fitter uses the default tolerance.
     */
    @Test
    void getTol_whenDefault_returnsDefaultValue() {
        final var fitter = new LevenbergMarquardtSingleDimensionFitter();

        assertEquals(LevenbergMarquardtSingleDimensionFitter.DEFAULT_TOL, fitter.getTol(), 0.0);
    }

    /**
     * Checks that the tolerance can be set.
     */
    @Test
    void setTol_whenValidValue_updatesValue() {
        final var fitter = new LevenbergMarquardtSingleDimensionFitter();

        fitter.setTol(NEW_TOL);

        assertEquals(NEW_TOL, fitter.getTol(), 0.0);
    }

    /**
     * Checks that an invalid tolerance is rejected.
     */
    @Test
    void setTol_whenInvalidValue_throwsIllegalArgumentException() {
        final var fitter = new LevenbergMarquardtSingleDimensionFitter();

        assertThrows(IllegalArgumentException.class, () -> fitter.setTol(INVALID_VALUE));
    }

    /**
     * Checks that a new fitter has no function evaluator nor parameters.
     */
    @Test
    void getFunctionEvaluator_whenDefault_returnsNull() {
        final var fitter = new LevenbergMarquardtSingleDimensionFitter();

        assertNull(fitter.getFunctionEvaluator());
        assertNull(fitter.getA());
        assertNull(fitter.getCovar());
        assertNull(fitter.getAlpha());
    }

    /**
     * Checks that setting a function evaluator initializes parameters, covariance and alpha matrices.
     *
     * @throws FittingException if fitting fails.
     */
    @Test
    void setFunctionEvaluator_whenValidEvaluator_updatesEvaluatorAndInitializesMatrices() throws FittingException {
        final var fitter = new LevenbergMarquardtSingleDimensionFitter();
        final var evaluator = createEvaluator(GAUSS_PARAMS);

        fitter.setFunctionEvaluator(evaluator);

        assertSame(fitter.getFunctionEvaluator(), evaluator);
        assertEvaluatorSizes(fitter, GAUSS_PARAMS);
    }

    /**
     * Checks that a new fitter has no input data.
     */
    @Test
    void getX_whenDefault_returnsNull() {
        final var fitter = new LevenbergMarquardtSingleDimensionFitter();

        assertNull(fitter.getX());
        assertNull(fitter.getY());
        assertNull(fitter.getSig());
    }

    /**
     * Checks that input data can be set.
     */
    @Test
    void setInputData_whenValidData_updatesInputData() {
        final var nPoints = DATA_LENGTH;
        final var fitter = new LevenbergMarquardtSingleDimensionFitter();

        final var x = new double[nPoints];
        final var y = new double[nPoints];
        final var sig = new double[nPoints];

        fitter.setInputData(x, y, sig);

        assertSame(fitter.getX(), x);
        assertSame(fitter.getY(), y);
        assertSame(fitter.getSig(), sig);
    }

    /**
     * Checks that setting input data with different sizes throws.
     */
    @Test
    void setInputData_whenDifferentSizes_throwsIllegalArgumentException() {
        final var nPoints = DATA_LENGTH;
        final var fitter = new LevenbergMarquardtSingleDimensionFitter();

        final var x = new double[nPoints];
        final var y = new double[nPoints];
        final var sig = new double[nPoints];
        final var shortX = new double[nPoints - 1];
        final var shortY = new double[nPoints - 1];
        final var shortSig = new double[nPoints - 1];

        assertThrows(IllegalArgumentException.class, () -> fitter.setInputData(shortX, y, sig));
        assertThrows(IllegalArgumentException.class, () -> fitter.setInputData(x, shortY, sig));
        assertThrows(IllegalArgumentException.class, () -> fitter.setInputData(x, y, shortSig));
    }

    /**
     * Checks that a new fitter has no sigmas.
     */
    @Test
    void getSig_whenDefault_returnsNull() {
        final var fitter = new LevenbergMarquardtSingleDimensionFitter();

        assertNull(fitter.getX());
        assertNull(fitter.getY());
        assertNull(fitter.getSig());
    }

    /**
     * Checks that input data with a constant sigma can be set.
     */
    @Test
    void setInputData_whenConstantSigma_updatesInputDataAndConstantSigmas() {
        final var nPoints = DATA_LENGTH;
        final var fitter = new LevenbergMarquardtSingleDimensionFitter();

        final var x = new double[nPoints];
        final var y = new double[nPoints];

        fitter.setInputData(x, y, CONSTANT_SIGMA);

        assertSame(fitter.getX(), x);
        assertSame(fitter.getY(), y);
        assertNotNull(fitter.getSig());
        for (var i = 0; i < fitter.getSig().length; i++) {
            assertEquals(CONSTANT_SIGMA, fitter.getSig()[i], 0.0);
        }
    }

    /**
     * Checks that setting input data with a constant sigma and different sizes throws.
     */
    @Test
    void setInputData_whenConstantSigmaAndDifferentSizes_throwsIllegalArgumentException() {
        final var nPoints = DATA_LENGTH;
        final var fitter = new LevenbergMarquardtSingleDimensionFitter();

        final var x = new double[nPoints];
        final var y = new double[nPoints];
        final var shortX = new double[nPoints - 1];
        final var shortY = new double[nPoints - 1];

        assertThrows(IllegalArgumentException.class, () -> fitter.setInputData(shortX, y, CONSTANT_SIGMA));
        assertThrows(IllegalArgumentException.class, () -> fitter.setInputData(x, shortY, CONSTANT_SIGMA));
    }

    /**
     * Checks that a new fitter is not ready.
     */
    @Test
    void isReady_whenDefault_returnsFalse() {
        final var fitter = new LevenbergMarquardtSingleDimensionFitter();

        assertFalse(fitter.isReady());
    }

    /**
     * Checks that a fitter with input data and without function evaluator is not ready.
     */
    @Test
    void isReady_whenOnlyInputData_returnsFalse() {
        final var nPoints = DATA_LENGTH;
        final var fitter = new LevenbergMarquardtSingleDimensionFitter();

        fitter.setInputData(new double[nPoints], new double[nPoints], new double[nPoints]);

        assertFalse(fitter.isReady());
    }

    /**
     * Checks that a fitter with input data and function evaluator is ready.
     *
     * @throws FittingException if fitting fails.
     */
    @Test
    void isReady_whenInputDataAndEvaluator_returnsTrue() throws FittingException {
        final var nPoints = DATA_LENGTH;
        final var fitter = new LevenbergMarquardtSingleDimensionFitter();

        fitter.setInputData(new double[nPoints], new double[nPoints], new double[nPoints]);
        fitter.setFunctionEvaluator(createEvaluator(GAUSS_PARAMS));

        assertTrue(fitter.isReady());
    }

    /**
     * Checks that covariance adjustment is enabled by default.
     */
    @Test
    void isCovarianceAdjusted_whenDefault_returnsTrue() {
        final var fitter = new LevenbergMarquardtSingleDimensionFitter();

        assertTrue(fitter.isCovarianceAdjusted());
    }

    /**
     * Checks that covariance adjustment can be disabled.
     */
    @Test
    void setCovarianceAdjusted_whenFalse_disablesCovarianceAdjustment() {
        final var fitter = new LevenbergMarquardtSingleDimensionFitter();

        fitter.setCovarianceAdjusted(false);

        assertFalse(fitter.isCovarianceAdjusted());
    }

    /**
     * Checks that parameters are estimated when fitting a constant function.
     *
     * @throws FittingException if it occurs.
     * @throws NotReadyException if it occurs.
     * @throws MaxIterationsExceededException if it occurs.
     */
    @Test
    void fit_whenConstant_estimatesParameters()
            throws FittingException, NotReadyException, MaxIterationsExceededException {
        final var randomizer = new UniformRandomizer(new Random(SEED));

        final var npoints = randomizer.nextInt(MIN_POINTS, MAX_POINTS);
        final var constant = randomizer.nextDouble(MIN_CONSTANT, MAX_CONSTANT);

        final var sigma = randomizer.nextDouble(MIN_SIGMA_VALUE, MAX_SIGMA_VALUE);

        final var params = new double[CONSTANT_PARAMS];
        params[0] = constant;

        final var y = new double[npoints];
        final var x = new double[npoints];
        final var errorRandomizer = new GaussianRandomizer(new Random(SEED + 1), 0.0, sigma);
        for (var i = 0; i < npoints; i++) {
            x[i] = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
            y[i] = constant;
            final var error = errorRandomizer.nextDouble();
            y[i] += error;
        }

        final var evaluator = new LevenbergMarquardtSingleDimensionFunctionEvaluator() {
            @Override
            public double[] createInitialParametersArray() {
                final var initParams = new double[CONSTANT_PARAMS];
                for (var i = 0; i < CONSTANT_PARAMS; i++) {
                    final var error = errorRandomizer.nextDouble();
                    initParams[i] = params[i] + error;
                }
                return initParams;
            }

            @Override
            public double evaluate(
                    final int i, final double point, final double[] params, final double[] derivatives) {
                final var constant = params[0];

                // derivative of evaluated function respect constant parameter
                derivatives[0] = 1.0;

                // evaluated function
                return constant;
            }
        };

        final var fitter = new LevenbergMarquardtSingleDimensionFitter(evaluator, x, y, CONSTANT_SIGMA);
        fitter.setCovarianceAdjusted(false);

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
        assertEquals(CONSTANT_PARAMS, fitter.getA().length);
        for (var i = 0; i < CONSTANT_PARAMS; i++) {
            assertEquals(fitter.getA()[i], params[i], ABSOLUTE_ERROR);
        }
        assertNotNull(fitter.getCovar());
        assertTrue(fitter.getChisq() > 0);

        final var chiSqrDegreesOfFreedom = npoints - CONSTANT_PARAMS;
        final var chiSqr = fitter.getChisq();

        // probability that chi square can be smaller
        // (the smaller is p the better)
        final var p = ChiSqDist.cdf(chiSqr, chiSqrDegreesOfFreedom);
        assertEquals(fitter.getP(), p, SMALL_ABSOLUTE_ERROR);

        // measure of quality (1.0 indicates maximum quality)
        final var q = 1.0 - p;
        assertEquals(fitter.getQ(), q, SMALL_ABSOLUTE_ERROR);

        LOGGER.log(Level.INFO, String.format("chi sqr: %f, probability smaller chi sqr: %f %%, quality: %f %%",
                chiSqr, p * 100.0, q * 100.0));
    }

    /**
     * Checks that parameters are estimated when fitting a line1 function.
     *
     * @throws FittingException if it occurs.
     * @throws NotReadyException if it occurs.
     * @throws MaxIterationsExceededException if it occurs.
     */
    @Test
    void fit_whenLine1_estimatesParameters()
            throws FittingException, NotReadyException, MaxIterationsExceededException {
        final var randomizer = new UniformRandomizer(new Random(SEED));

        final var npoints = randomizer.nextInt(MIN_POINTS, MAX_POINTS);
        final var a = randomizer.nextDouble(MIN_LINE1_A, MAX_LINE1_A);

        final var sigma = randomizer.nextDouble(MIN_SIGMA_VALUE, MAX_SIGMA_VALUE);

        final var params = new double[LINE1_PARAMS];
        params[0] = a;

        final var y = new double[npoints];
        final var x = new double[npoints];
        final var errorRandomizer = new GaussianRandomizer(new Random(SEED + 1), 0.0, sigma);
        for (var i = 0; i < npoints; i++) {
            x[i] = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
            y[i] = a * x[i];
            final var error = errorRandomizer.nextDouble();
            y[i] += error;
        }

        final var evaluator = new LevenbergMarquardtSingleDimensionFunctionEvaluator() {
            @Override
            public double[] createInitialParametersArray() {
                final var initParams = new double[LINE1_PARAMS];
                for (var i = 0; i < LINE1_PARAMS; i++) {
                    final var error = errorRandomizer.nextDouble();
                    initParams[i] = params[i] + error;
                }
                return initParams;
            }

            @Override
            public double evaluate(final int i, final double point, final double[] params, final double[] derivatives) {
                final var a = params[0];
                derivatives[0] = a;
                return a * point;
            }
        };

        final var fitter = new LevenbergMarquardtSingleDimensionFitter(evaluator, x, y, CONSTANT_SIGMA);
        fitter.setCovarianceAdjusted(false);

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
        assertEquals(LINE1_PARAMS, fitter.getA().length);
        for (var i = 0; i < LINE1_PARAMS; i++) {
            assertEquals(fitter.getA()[i], params[i], ABSOLUTE_ERROR);
        }
        assertNotNull(fitter.getCovar());
        assertTrue(fitter.getChisq() > 0);

        final var chiSqrDegreesOfFreedom = npoints - LINE1_PARAMS;
        final var chiSqr = fitter.getChisq();

        // probability that chi square can be smaller
        // (the smaller is p the better)
        final var p = ChiSqDist.cdf(chiSqr, chiSqrDegreesOfFreedom);
        assertEquals(fitter.getP(), p, SMALL_ABSOLUTE_ERROR);

        // measure of quality (1.0 indicates maximum quality)
        final var q = 1.0 - p;
        assertEquals(fitter.getQ(), q, SMALL_ABSOLUTE_ERROR);

        LOGGER.log(Level.INFO, String.format("chi sqr: %f, probability smaller chi sqr: %f %%, quality: %f %%",
                chiSqr, p * 100.0, q * 100.0));
    }

    /**
     * Checks that parameters are estimated when fitting a line2 function.
     *
     * @throws FittingException if it occurs.
     * @throws NotReadyException if it occurs.
     * @throws MaxIterationsExceededException if it occurs.
     */
    @Test
    void fit_whenLine2_estimatesParameters()
            throws FittingException, NotReadyException, MaxIterationsExceededException {
        final var randomizer = new UniformRandomizer(new Random(SEED));

        final var npoints = randomizer.nextInt(MIN_POINTS, MAX_POINTS);
        final var a = randomizer.nextDouble(MIN_LINE2_A, MAX_LINE2_A);
        final var b = randomizer.nextDouble(MIN_LINE2_B, MAX_LINE2_B);

        final var sigma = randomizer.nextDouble(MIN_SIGMA_VALUE, MAX_SIGMA_VALUE);

        final var params = new double[LINE2_PARAMS];
        params[0] = a;
        params[1] = b;

        final var y = new double[npoints];
        final var x = new double[npoints];
        final var errorRandomizer = new GaussianRandomizer(new Random(SEED + 1), 0.0, sigma);
        for (var i = 0; i < npoints; i++) {
            x[i] = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
            y[i] = a * x[i] + b;
            final var error = errorRandomizer.nextDouble();
            y[i] += error;
        }

        final var evaluator = new LevenbergMarquardtSingleDimensionFunctionEvaluator() {
            @Override
            public double[] createInitialParametersArray() {
                final var initParams = new double[LINE2_PARAMS];
                for (var i = 0; i < LINE2_PARAMS; i++) {
                    final var error = errorRandomizer.nextDouble();
                    initParams[i] = params[i] + error;
                }
                return initParams;
            }

            @Override
            public double evaluate(
                    final int i, final double point, final double[] params, final double[] derivatives) {
                var a = params[0];
                var b = params[1];

                // derivatives of function f(x) respect parameters a and b
                derivatives[0] = point;
                derivatives[1] = 1.0;

                // evaluated function f(x) = a * x + b
                return a * point + b;
            }
        };

        final var fitter = new LevenbergMarquardtSingleDimensionFitter(evaluator, x, y, CONSTANT_SIGMA);
        fitter.setCovarianceAdjusted(false);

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
        assertEquals(LINE2_PARAMS, fitter.getA().length);
        for (var i = 0; i < LINE2_PARAMS; i++) {
            assertEquals(fitter.getA()[i], params[i], ABSOLUTE_ERROR);
        }
        assertNotNull(fitter.getCovar());
        assertTrue(fitter.getChisq() > 0);

        final var chiSqrDegreesOfFreedom = npoints - LINE2_PARAMS;
        final var chiSqr = fitter.getChisq();

        // probability that chi square can be smaller
        // (the smaller is p the better)
        final var p = ChiSqDist.cdf(chiSqr, chiSqrDegreesOfFreedom);
        assertEquals(fitter.getP(), p, SMALL_ABSOLUTE_ERROR);

        // measure of quality (1.0 indicates maximum quality)
        final var q = 1.0 - p;
        assertEquals(fitter.getQ(), q, SMALL_ABSOLUTE_ERROR);

        LOGGER.log(Level.INFO, String.format("chi sqr: %f, probability smaller chi sqr: %f %%, quality: %f %%",
                chiSqr, p * 100.0, q * 100.0));
    }

    /**
     * Checks that parameters are estimated when fitting a sine function.
     *
     * @throws FittingException if it occurs.
     * @throws NotReadyException if it occurs.
     * @throws MaxIterationsExceededException if it occurs.
     */
    @Test
    void fit_whenSine_estimatesParameters() throws FittingException, NotReadyException, MaxIterationsExceededException {
        final var randomizer = new UniformRandomizer(new Random(SEED));

        final var npoints = randomizer.nextInt(MIN_POINTS, MAX_POINTS);
        final var amplitude = randomizer.nextDouble(MIN_SINE_AMPLITUDE, MAX_SINE_AMPLITUDE);
        final var freq = randomizer.nextDouble(MIN_SINE_FREQ, MAX_SINE_FREQ);
        final var phase = randomizer.nextDouble(MIN_SINE_PHASE, MAX_SINE_PHASE);

        final var sigma = randomizer.nextDouble(MIN_SIGMA_VALUE, MAX_SIGMA_VALUE);

        final var params = new double[SINE_PARAMS];
        params[0] = amplitude;
        params[1] = freq;
        params[2] = phase;

        final var y = new double[npoints];
        final var x = new double[npoints];
        final var errorRandomizer = new GaussianRandomizer(new Random(SEED + 1), 0.0, sigma);
        for (var i = 0; i < npoints; i++) {
            x[i] = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
            y[i] = amplitude * Math.sin(freq * x[i] + phase);
            final var error = errorRandomizer.nextDouble();
            y[i] += error;
        }

        final var evaluator = new LevenbergMarquardtSingleDimensionFunctionEvaluator() {

            @Override
            public double[] createInitialParametersArray() {
                final var initParams = new double[SINE_PARAMS];
                for (var i = 0; i < SINE_PARAMS; i++) {
                    final var error = errorRandomizer.nextDouble();
                    initParams[i] = params[i] + error;
                }
                return initParams;
            }

            @Override
            public double evaluate(final int i, final double point, final double[] params, final double[] derivatives) {
                final var amplitude = params[0];
                final var freq = params[1];
                final var phase = params[2];
                var tmp1 = Math.sin(freq * point + phase);
                final var y = amplitude * tmp1;

                // derivative respect amplitude
                derivatives[0] = tmp1;
                // derivative respect frequency
                var tmp2 = Math.cos(freq * point + phase);
                derivatives[1] = amplitude * tmp2 * point;
                // derivative respect phase
                derivatives[2] = amplitude * tmp2;

                return y;
            }
        };

        final var fitter = new LevenbergMarquardtSingleDimensionFitter(evaluator, x, y, CONSTANT_SIGMA);
        fitter.setCovarianceAdjusted(false);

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
        assertEquals(SINE_PARAMS, fitter.getA().length);
        for (var i = 0; i < SINE_PARAMS; i++) {
            assertEquals(fitter.getA()[i], params[i], ABSOLUTE_ERROR);
        }
        assertNotNull(fitter.getCovar());
        assertTrue(fitter.getChisq() > 0);

        final var chiSqrDegreesOfFreedom = npoints - SINE_PARAMS;
        final var chiSqr = fitter.getChisq();

        // probability that chi square can be smaller
        // (the smaller is p the better)
        final var p = ChiSqDist.cdf(chiSqr, chiSqrDegreesOfFreedom);
        assertEquals(fitter.getP(), p, SMALL_ABSOLUTE_ERROR);

        // measure of quality (1.0 indicates maximum quality)
        final var q = 1.0 - p;
        assertEquals(fitter.getQ(), q, SMALL_ABSOLUTE_ERROR);

        LOGGER.log(Level.INFO, String.format("chi sqr: %f, probability smaller chi sqr: %f %%, quality: %f %%",
                chiSqr, p * 100.0, q * 100.0));
    }

    /**
     * Checks that parameters are estimated when fitting a gaussian function.
     *
     * @throws FittingException if it occurs.
     * @throws NotReadyException if it occurs.
     * @throws MaxIterationsExceededException if it occurs.
     */
    @Test
    void fit_whenGaussian_estimatesParameters()
            throws FittingException, NotReadyException, MaxIterationsExceededException {
        var numValid = 0;
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var errorRandom = new Random(SEED + 1);
        for (var t = 0; t < TIMES; t++) {
            final var npoints = randomizer.nextInt(MIN_POINTS, MAX_POINTS);
            final var numgaussians = randomizer.nextInt(MIN_GAUSSIANS, MAX_GAUSSIANS);
            final var numParams = numgaussians * GAUSS_PARAMS;

            final var sigma = randomizer.nextDouble(MIN_SIGMA_VALUE, MAX_SIGMA_VALUE);

            final var params = new double[numParams];
            for (var i = 0; i < numParams; i++) {
                params[i] = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
            }

            final var y = new double[npoints];
            final var x = new double[npoints];
            final var errorRandomizer = new GaussianRandomizer(errorRandom, 0.0, sigma);
            for (var i = 0; i < npoints; i++) {
                x[i] = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
                y[i] = 0.0;
                for (var k = 0; k < numgaussians; k++) {
                    final var b = params[k * GAUSS_PARAMS];
                    final var e = params[k * GAUSS_PARAMS + 1];
                    final var g = params[k * GAUSS_PARAMS + 2];
                    y[i] += b * Math.exp(-Math.pow((x[i] - e) / g, 2.0));
                }
                final var error = errorRandomizer.nextDouble();
                y[i] += error;
            }

            final var evaluator = new LevenbergMarquardtSingleDimensionFunctionEvaluator() {

                @Override
                public double[] createInitialParametersArray() {
                    final var initParams = new double[numParams];
                    for (var i = 0; i < numParams; i++) {
                        final var error = errorRandomizer.nextDouble();
                        initParams[i] = params[i] + error;
                    }
                    return initParams;
                }

                @Override
                public double evaluate(
                        final int pos, final double point, final double[] params, final double[] derivatives) {
                    int i;
                    final var na = params.length;
                    double fac;
                    double ex;
                    double arg;
                    var y = 0.0;
                    for (i = 0; i < na - 1; i += PARAMS_PER_TERM) {
                        arg = (point - params[i + 1]) / params[i + 2];
                        ex = Math.exp(-Math.pow(arg, 2.0));
                        fac = params[i] * ex * 2. * arg;
                        y += params[i] * ex;
                        derivatives[i] = ex;
                        derivatives[i + 1] = fac / params[i + 2];
                        derivatives[i + 2] = fac * arg / params[i + 2];
                    }

                    return y;
                }
            };

            final var fitter = new LevenbergMarquardtSingleDimensionFitter(evaluator, x, y, CONSTANT_SIGMA);
            fitter.setCovarianceAdjusted(false);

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
            assertEquals(numParams, fitter.getA().length);
            var valid = true;
            for (var i = 0; i < numParams; i++) {
                if (Math.abs(fitter.getA()[i] - params[i]) > ABSOLUTE_ERROR) {
                    valid = false;
                    break;
                }
                assertEquals(fitter.getA()[i], params[i], ABSOLUTE_ERROR);
            }
            assertNotNull(fitter.getCovar());
            assertTrue(fitter.getChisq() > 0);

            final var chiSqrDegreesOfFreedom = npoints - numParams;
            final var chiSqr = fitter.getChisq();

            // probability that chi square can be smaller
            // (the smaller is p the better)
            final var p = ChiSqDist.cdf(chiSqr, chiSqrDegreesOfFreedom);
            assertEquals(fitter.getP(), p, SMALL_ABSOLUTE_ERROR);

            // measure of quality (1.0 indicates maximum quality)
            final var q = 1.0 - p;
            assertEquals(fitter.getQ(), q, SMALL_ABSOLUTE_ERROR);

            LOGGER.log(Level.INFO, String.format("chi sqr: %f, probability smaller chi sqr: %f %%, quality: %f %%",
                    chiSqr, p * 100.0, q * 100.0));

            if (valid) {
                numValid++;
                break;
            }
        }

        assertTrue(numValid > 0);
    }

    /**
     * Checks that parameters are estimated when fitting a sine with hold and free function.
     *
     * @throws FittingException if it occurs.
     * @throws NotReadyException if it occurs.
     * @throws MaxIterationsExceededException if it occurs.
     */
    @Test
    void fit_whenSineWithHoldAndFree_estimatesParameters()
            throws FittingException, NotReadyException, MaxIterationsExceededException {
        final var randomizer = new UniformRandomizer(new Random(SEED));

        final var npoints = randomizer.nextInt(MIN_POINTS, MAX_POINTS);
        final var amplitude = randomizer.nextDouble(MIN_SINE_AMPLITUDE, MAX_SINE_AMPLITUDE);
        final var freq = randomizer.nextDouble(MIN_SINE_FREQ, MAX_SINE_FREQ);
        final var phase = randomizer.nextDouble(MIN_SINE_PHASE, MAX_SINE_PHASE);

        final var sigma = randomizer.nextDouble(MIN_SIGMA_VALUE, MAX_SIGMA_VALUE);

        final var params = new double[SINE_PARAMS];
        params[0] = amplitude;
        params[1] = freq;
        params[2] = phase;

        final var y = new double[npoints];
        final var x = new double[npoints];
        final var errorRandomizer = new GaussianRandomizer(new Random(SEED + 1), 0.0, sigma);
        for (var i = 0; i < npoints; i++) {
            x[i] = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
            y[i] = amplitude * Math.sin(freq * x[i] + phase);
            final var error = errorRandomizer.nextDouble();
            y[i] += error;
        }

        final var evaluator = new LevenbergMarquardtSingleDimensionFunctionEvaluator() {

            @Override
            public double[] createInitialParametersArray() {
                final var initParams = new double[SINE_PARAMS];
                initParams[0] = params[0];
                for (var i = 1; i < SINE_PARAMS; i++) {
                    final var error = errorRandomizer.nextDouble();
                    initParams[i] = params[i] + error;
                }
                return initParams;
            }

            @Override
            public double evaluate(
                    final int i, final double point, final double[] params, final double[] derivatives) {
                final var amplitude = params[0];
                final var freq = params[1];
                final var phase = params[2];
                var tmp1 = Math.sin(freq * point + phase);
                final var y = amplitude * tmp1;

                // derivative respect amplitude
                derivatives[0] = tmp1;
                // derivative respect frequency
                var tmp2 = Math.cos(freq * point + phase);
                derivatives[1] = amplitude * tmp2 * point;
                // derivative respect phase
                derivatives[2] = amplitude * tmp2;

                return y;
            }
        };

        final var fitter = new LevenbergMarquardtSingleDimensionFitter(evaluator, x, y, CONSTANT_SIGMA);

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
        assertNotNull(fitter.getA());
        assertEquals(SINE_PARAMS, fitter.getA().length);
        // first parameter is hold and matches exactly
        assertEquals(fitter.getA()[0], params[0], 0.0);
        for (var i = 0; i < SINE_PARAMS; i++) {
            assertEquals(fitter.getA()[i], params[i], ABSOLUTE_ERROR);
        }
        assertNotNull(fitter.getCovar());
        assertTrue(fitter.getChisq() > 0);

        // release first parameter
        fitter.free(0);

        // fit and check correctness
        fitter.fit();

        assertTrue(fitter.isResultAvailable());
        assertNotNull(fitter.getA());
        assertEquals(SINE_PARAMS, fitter.getA().length);
        for (var i = 0; i < SINE_PARAMS; i++) {
            assertEquals(fitter.getA()[i], params[i], ABSOLUTE_ERROR);
        }
        assertNotNull(fitter.getCovar());
        assertTrue(fitter.getChisq() > 0);

        final var chiSqrDegreesOfFreedom = npoints - SINE_PARAMS;
        final var chiSqr = fitter.getChisq();

        // probability that chi square can be smaller
        // (the smaller is p the better)
        final var p = ChiSqDist.cdf(chiSqr, chiSqrDegreesOfFreedom);
        assertEquals(fitter.getP(), p, SMALL_ABSOLUTE_ERROR);

        // measure of quality (1.0 indicates maximum quality)
        final var q = 1.0 - p;
        assertEquals(fitter.getQ(), q, SMALL_ABSOLUTE_ERROR);

        LOGGER.log(Level.INFO, String.format("chi sqr: %f, probability smaller chi sqr: %f %%, quality: %f %%",
                chiSqr, p * 100.0, q * 100.0));
    }

    /**
     * Checks that parameters are estimated when fitting a gaussian with gradient estimator function.
     *
     * @throws FittingException if it occurs.
     * @throws NotReadyException if it occurs.
     * @throws MaxIterationsExceededException if it occurs.
     */
    @Test
    void fit_whenGaussianWithGradientEstimator_estimatesParameters()
            throws FittingException, NotReadyException, MaxIterationsExceededException {
        final var randomizer = new UniformRandomizer(new Random(SEED));

        final var npoints = randomizer.nextInt(MIN_POINTS, MAX_POINTS);
        final var numgaussians = randomizer.nextInt(MIN_GAUSSIANS, MAX_GAUSSIANS);
        final var numParams = numgaussians * GAUSS_PARAMS;

        final var sigma = randomizer.nextDouble(MIN_SIGMA_VALUE, MAX_SIGMA_VALUE);

        final var params = new double[numParams];
        for (var i = 0; i < numParams; i++) {
            params[i] = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
        }

        final var y = new double[npoints];
        final var x = new double[npoints];
        final var errorRandomizer = new GaussianRandomizer(new Random(SEED + 1), 0.0, sigma);
        for (var i = 0; i < npoints; i++) {
            x[i] = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
            y[i] = 0.0;
            for (var k = 0; k < numgaussians; k++) {
                final var b = params[k * GAUSS_PARAMS];
                final var e = params[k * GAUSS_PARAMS + 1];
                final var g = params[k * GAUSS_PARAMS + 2];
                y[i] += b * Math.exp(-Math.pow((x[i] - e) / g, 2.0));
            }
            final var error = errorRandomizer.nextDouble();
            y[i] += error;
        }

        final var evaluator = new LevenbergMarquardtSingleDimensionFunctionEvaluator() {

            private double point;

            private final GradientEstimator gradientEstimator =
                    new GradientEstimator((final double[] currentParams) -> evaluateParams(point, currentParams));

            @Override
            public double[] createInitialParametersArray() {
                final var initParams = new double[numParams];
                for (var i = 0; i < numParams; i++) {
                    final var error = errorRandomizer.nextDouble();
                    initParams[i] = params[i] + error;
                }
                return initParams;
            }

            @Override
            public double evaluate(
                    final int i, final double point, final double[] params, final double[] derivatives)
                    throws EvaluationException {
                this.point = point;
                final var y = evaluateParams(point, params);
                gradientEstimator.gradient(params, derivatives);

                return y;
            }

            double evaluateParams(final double point, final double[] params) {
                int i;
                final var na = params.length;
                double ex;
                double arg;
                var y = 0.0;
                for (i = 0; i < na - 1; i += PARAMS_PER_TERM) {
                    arg = (point - params[i + 1]) / params[i + 2];
                    ex = Math.exp(-Math.pow(arg, 2.0));
                    y += params[i] * ex;
                }

                return y;
            }
        };

        final var fitter = new LevenbergMarquardtSingleDimensionFitter(evaluator, x, y, CONSTANT_SIGMA);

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
        assertEquals(fitter.getA().length, numParams);
        for (var i = 0; i < numParams; i++) {
            assertEquals(fitter.getA()[i], params[i], ABSOLUTE_ERROR);
        }
        assertNotNull(fitter.getCovar());
        assertTrue(fitter.getChisq() > 0);

        final var chiSqrDegreesOfFreedom = npoints - numParams;
        final var chiSqr = fitter.getChisq();

        // probability that chi square can be smaller
        // (the smaller is p the better)
        final var p = ChiSqDist.cdf(chiSqr, chiSqrDegreesOfFreedom);
        assertEquals(fitter.getP(), p, SMALL_ABSOLUTE_ERROR);

        // measure of quality (1.0 indicates maximum quality)
        final var q = 1.0 - p;
        assertEquals(fitter.getQ(), q, SMALL_ABSOLUTE_ERROR);

        LOGGER.log(Level.INFO, String.format("chi sqr: %f, probability smaller chi sqr: %f %%, quality: %f %%",
                chiSqr, p * 100.0, q * 100.0));
    }

    /**
     * Checks that parameters are estimated when fitting a sine with gradient estimator function.
     *
     * @throws FittingException if it occurs.
     * @throws NotReadyException if it occurs.
     * @throws MaxIterationsExceededException if it occurs.
     */
    @Test
    void fit_whenSineWithGradientEstimator_estimatesParameters()
            throws FittingException, NotReadyException, MaxIterationsExceededException {
        final var randomizer = new UniformRandomizer(new Random(SEED));

        final var npoints = randomizer.nextInt(MIN_POINTS, MAX_POINTS);
        final var amplitude = randomizer.nextDouble(MIN_SINE_AMPLITUDE, MAX_SINE_AMPLITUDE);
        final var freq = randomizer.nextDouble(MIN_SINE_FREQ, MAX_SINE_FREQ);
        final var phase = randomizer.nextDouble(MIN_SINE_PHASE, MAX_SINE_PHASE);

        final var sigma = randomizer.nextDouble(MIN_SIGMA_VALUE, MAX_SIGMA_VALUE);

        final var params = new double[SINE_PARAMS];
        params[0] = amplitude;
        params[1] = freq;
        params[2] = phase;

        final var y = new double[npoints];
        final var x = new double[npoints];
        final var errorRandomizer = new GaussianRandomizer(new Random(SEED + 1), 0.0, sigma);
        for (var i = 0; i < npoints; i++) {
            x[i] = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
            y[i] = amplitude * Math.sin(freq * x[i] + phase);
            final var error = errorRandomizer.nextDouble();
            y[i] += error;
        }

        final var evaluator = new LevenbergMarquardtSingleDimensionFunctionEvaluator() {

            private double point;

            private final GradientEstimator gradientEstimator =
                    new GradientEstimator((final double[] currentParams) -> evaluateParams(point, currentParams));

            @Override
            public double[] createInitialParametersArray() {
                final var initParams = new double[SINE_PARAMS];
                for (var i = 0; i < SINE_PARAMS; i++) {
                    final var error = errorRandomizer.nextDouble();
                    initParams[i] = params[i] + error;
                }
                return initParams;
            }

            @Override
            public double evaluate(
                    final int i, final double point, final double[] params, final double[] derivatives)
                    throws EvaluationException {
                this.point = point;
                final var y = evaluateParams(point, params);
                gradientEstimator.gradient(params, derivatives);

                return y;
            }

            double evaluateParams(final double point, final double[] params) {
                final var amplitude = params[0];
                final var freq = params[1];
                final var phase = params[2];
                return amplitude * Math.sin(freq * point + phase);
            }
        };

        final var fitter = new LevenbergMarquardtSingleDimensionFitter(evaluator, x, y, CONSTANT_SIGMA);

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
        assertEquals(SINE_PARAMS, fitter.getA().length);
        for (var i = 0; i < SINE_PARAMS; i++) {
            assertEquals(fitter.getA()[i], params[i], ABSOLUTE_ERROR);
        }
        assertNotNull(fitter.getCovar());
        assertTrue(fitter.getChisq() > 0);

        final var chiSqrDegreesOfFreedom = npoints - SINE_PARAMS;
        final var chiSqr = fitter.getChisq();

        // probability that chi square can be smaller
        // (the smaller is p the better)
        final var p = ChiSqDist.cdf(chiSqr, chiSqrDegreesOfFreedom);
        assertEquals(fitter.getP(), p, SMALL_ABSOLUTE_ERROR);

        // measure of quality (1.0 indicates maximum quality)
        final var q = 1.0 - p;
        assertEquals(fitter.getQ(), q, SMALL_ABSOLUTE_ERROR);

        LOGGER.log(Level.INFO, String.format("chi sqr: %f, probability smaller chi sqr: %f %%, quality: %f %%",
                chiSqr, p * 100.0, q * 100.0));
    }

    /**
     * Checks that parameters and their covariance are estimated when fitting a constant function.
     *
     * @throws Throwable if any error occurs.
     */
    @Test
    void fit_whenConstant_estimatesParametersAndCovariance() throws Throwable {
        var numValid = 0;
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var errorRandom = new Random(SEED + 1);
        for (var t = 0; t < TIMES; t++) {
            final var npoints = N_SAMPLES;
            final var constant = randomizer.nextDouble(MIN_CONSTANT, MAX_CONSTANT);

            final var sigma = randomizer.nextDouble(MIN_SIGMA_VALUE, MAX_SIGMA_VALUE);

            final var params = new double[CONSTANT_PARAMS];
            params[0] = constant;

            final var y = new double[npoints];
            final var x = new double[npoints];
            final var sigmas = new double[npoints];
            final var errorRandomizer = new GaussianRandomizer(errorRandom, 0.0, sigma);
            final var dist = new NormalDist();
            for (var i = 0; i < npoints; i++) {
                x[i] = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);

                // propagate standard deviation of a (sigma) for x[i] value:
                NormalDist.propagate(new NormalDist.DerivativeEvaluator() {
                    @Override
                    public double evaluate(final double param) {
                        // y[i] = constant
                        return param;
                    }

                    @Override
                    public double evaluateDerivative(final double param) {
                        // derivative respect param
                        return 1.0;
                    }
                }, params[0], sigma, dist);

                // expression below is equal to y[i] = constant
                y[i] = dist.getMean();
                assertEquals(y[i], constant, SMALL_ABSOLUTE_ERROR);

                sigmas[i] = dist.getStandardDeviation();

                errorRandomizer.setStandardDeviation(Math.max(sigmas[i], Double.MIN_VALUE));

                final var error = errorRandomizer.nextDouble();
                y[i] += error;
            }

            final var evaluator = new LevenbergMarquardtSingleDimensionFunctionEvaluator() {
                @Override
                public double[] createInitialParametersArray() {
                    final var initParams = new double[CONSTANT_PARAMS];
                    for (var i = 0; i < CONSTANT_PARAMS; i++) {
                        final var error = errorRandomizer.nextDouble();
                        initParams[i] = params[i] + error;
                    }
                    return initParams;
                }

                @Override
                public double evaluate(
                        final int i, final double point, final double[] params, final double[] derivatives) {
                    final var constant = params[0];

                    // derivative respect parameter
                    derivatives[0] = 1.0;

                    return constant;
                }
            };

            final var fitter = new LevenbergMarquardtSingleDimensionFitter(evaluator, x, y, sigma);
            fitter.setCovarianceAdjusted(true);

            // check default values
            assertNotNull(fitter.getA());
            assertNotNull(fitter.getCovar());
            assertEquals(0.0, fitter.getChisq(), 0.0);
            assertFalse(fitter.isResultAvailable());
            assertTrue(fitter.isReady());

            // fit
            try {
                fitter.fit();
            } catch (final FittingException e) {
                continue;
            }

            // check correctness
            assertTrue(fitter.isResultAvailable());
            assertNotNull(fitter.getA());
            assertEquals(CONSTANT_PARAMS, fitter.getA().length);
            for (var i = 0; i < CONSTANT_PARAMS; i++) {
                assertEquals(fitter.getA()[i], params[i], SMALL_ABSOLUTE_ERROR);
            }
            assertNotNull(fitter.getCovar());
            assertEquals(CONSTANT_PARAMS, fitter.getCovar().getRows());
            assertEquals(CONSTANT_PARAMS, fitter.getCovar().getColumns());
            assertTrue(fitter.getChisq() > 0.0);

            final var chiSqrDegreesOfFreedom = npoints - CONSTANT_PARAMS;
            final var chiSqr = fitter.getChisq();

            // probability that chi square can be smaller
            // (the smaller is p the better)
            final var p = ChiSqDist.cdf(chiSqr, chiSqrDegreesOfFreedom);
            assertEquals(fitter.getP(), p, SMALL_ABSOLUTE_ERROR);

            // measure of quality (1.0 indicates maximum quality)
            final var q = 1.0 - p;
            assertEquals(fitter.getQ(), q, SMALL_ABSOLUTE_ERROR);

            LOGGER.log(Level.INFO, String.format("chi sqr: %f, probability smaller chi sqr: %f %%, quality: %f %%",
                    chiSqr, p * 100.0, q * 100.0));

            final var mse = fitter.getMse();

            // Covariance of parameters is
            // Vp = (J’ * W * J)^-1

            // where J is the jacobian of measures, each row contains derivatives
            // for one sample, each column is the derivative for one parameter
            // W is the inverse of the measurement error covariance. Assuming
            // independent samples, W is diagonal with diagonal terms 1/sigma^2
            // where sigma is the standard deviation of each sample
            // More info: http://people.duke.edu/~hpgavin/ce281/lm.pdf

            final var invCov = new Matrix(params.length, params.length);
            final var tmp1 = new Matrix(params.length, 1);
            final var tmp2 = new Matrix(1, params.length);
            final var tmpInvCov = new Matrix(params.length, params.length);
            final var estimatedParams = fitter.getA();
            final var derivatives = new double[params.length];
            var mse2 = 0.0;
            for (var i = 0; i < npoints; i++) {
                final var yi = evaluator.evaluate(i, x[i], estimatedParams, derivatives);

                tmp1.fromArray(derivatives);
                tmp2.fromArray(derivatives);

                tmp1.multiply(tmp2, tmpInvCov);

                final var w = 1.0 / ((chiSqrDegreesOfFreedom + 1) * sigmas[i] * sigmas[i]);
                tmpInvCov.multiplyByScalar(w);
                invCov.add(tmpInvCov);

                mse2 += Math.pow(y[i] - yi, 2.0) / (npoints - params.length);
            }

            assertEquals(mse, mse2, SMALL_ABSOLUTE_ERROR);

            final var cov = Utils.inverse(invCov);
            assertTrue(cov.equals(fitter.getCovar(), SMALL_ABSOLUTE_ERROR));

            final var standardDeviation3 = Math.sqrt(cov.getElementAt(0, 0));

            assertEquals(standardDeviation3, sigma, SMALL_ABSOLUTE_ERROR);

            LOGGER.log(Level.INFO, String.format("real parameter: %f, estimated parameter: %f",
                    params[0], fitter.getA()[0]));
            LOGGER.log(Level.INFO, String.format("real parameter sigma: %f, estimated parameter sigma: %f",
                    sigma, standardDeviation3));

            numValid++;

            break;
        }

        assertTrue(numValid > 0);
    }

    /**
     * Checks that parameters and their covariance are estimated when fitting a line1 function.
     *
     * @throws Throwable if any error occurs.
     */
    @Test
    void fit_whenLine1_estimatesParametersAndCovariance() throws Throwable {
        var numValid = 0;
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var errorRandom = new Random(SEED + 1);
        for (var t = 0; t < TIMES; t++) {
            final var npoints = N_SAMPLES;
            final var a = randomizer.nextDouble(MIN_LINE1_A, MAX_LINE1_A);

            // this is the standard deviation that we expect on estimated parameter a
            final var sigma = randomizer.nextDouble(MIN_SIGMA_VALUE, MAX_SIGMA_VALUE);

            final var params = new double[LINE1_PARAMS];
            params[0] = a;

            final var y = new double[npoints];
            final var x = new double[npoints];
            final var sigmas = new double[npoints];
            final var errorRandomizer = new GaussianRandomizer(errorRandom, 0.0, sigma);
            final var dist = new NormalDist();
            for (var i = 0; i < npoints; i++) {
                x[i] = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
                final var xi = x[i];

                // propagate standard deviation of a (sigma) for x[i] value:
                NormalDist.propagate(new NormalDist.DerivativeEvaluator() {
                    @Override
                    public double evaluate(final double param) {
                        // y[i] = a * x[i]
                        return param * xi;
                    }

                    @Override
                    public double evaluateDerivative(final double param) {
                        // derivative respect param
                        return xi;
                    }
                }, params[0], sigma, dist);

                // expression below is equal to y[i] = a * x[i]
                y[i] = dist.getMean();
                assertEquals(y[i], a * x[i], SMALL_ABSOLUTE_ERROR);

                sigmas[i] = dist.getStandardDeviation();

                errorRandomizer.setStandardDeviation(Math.max(sigmas[i], Double.MIN_VALUE));

                final var error = errorRandomizer.nextDouble();
                y[i] += error;
            }

            final var evaluator = new LevenbergMarquardtSingleDimensionFunctionEvaluator() {
                @Override
                public double[] createInitialParametersArray() {
                    final var initParams = new double[LINE1_PARAMS];
                    for (var i = 0; i < LINE1_PARAMS; i++) {
                        final var error = errorRandomizer.nextDouble();
                        initParams[i] = params[i] + error;
                    }
                    return initParams;
                }

                @Override
                public double evaluate(
                        final int i, final double point, final double[] params, final double[] derivatives) {
                    final var a = params[0];

                    // derivative of function f(x) respect parameter a
                    derivatives[0] = point;

                    return a * point;
                }
            };

            final var fitter = new LevenbergMarquardtSingleDimensionFitter(evaluator, x, y, sigmas);
            fitter.setCovarianceAdjusted(true);

            // check default values
            assertNotNull(fitter.getA());
            assertNotNull(fitter.getCovar());
            assertEquals(0.0, fitter.getChisq(), 0.0);
            assertFalse(fitter.isResultAvailable());
            assertTrue(fitter.isReady());

            // fit
            try {
                fitter.fit();
            } catch (FittingException e) {
                continue;
            }

            // check correctness
            assertTrue(fitter.isResultAvailable());
            assertNotNull(fitter.getA());
            assertEquals(LINE1_PARAMS, fitter.getA().length);
            for (var i = 0; i < LINE1_PARAMS; i++) {
                assertEquals(fitter.getA()[i], params[i], ABSOLUTE_ERROR);
            }
            assertNotNull(fitter.getCovar());
            assertEquals(LINE1_PARAMS, fitter.getCovar().getRows());
            assertEquals(LINE1_PARAMS, fitter.getCovar().getColumns());
            assertTrue(fitter.getChisq() > 0);

            final var chiSqrDegreesOfFreedom = npoints - LINE1_PARAMS;
            final var chiSqr = fitter.getChisq();

            // probability that chi square can be smaller
            // (the smaller is p the better)
            final var p = ChiSqDist.cdf(chiSqr, chiSqrDegreesOfFreedom);
            assertEquals(fitter.getP(), p, SMALL_ABSOLUTE_ERROR);

            // measure of quality (1.0 indicates maximum quality)
            final var q = 1.0 - p;
            assertEquals(fitter.getQ(), q, SMALL_ABSOLUTE_ERROR);

            LOGGER.log(Level.INFO, String.format("chi sqr: %f, probability smaller chi sqr: %f %%, quality: %f %%",
                    chiSqr, p * 100.0, q * 100.0));

            final var mse = fitter.getMse();

            // Covariance of parameters is
            // Vp = (J’ * W * J)^-1

            // where J is the jacobian of measures, each row contains derivatives
            // for one sample, each column is the derivative for one parameter
            // W is the inverse of the measurement error covariance. Assuming
            // independent samples, W is diagonal with diagonal terms 1/sigma^2
            // where sigma is the standard deviation of each sample
            // More info: http://people.duke.edu/~hpgavin/ce281/lm.pdf

            final var invCov = new Matrix(params.length, params.length);
            final var tmp1 = new Matrix(params.length, 1);
            final var tmp2 = new Matrix(1, params.length);
            final var tmpInvCov = new Matrix(params.length, params.length);
            final var estimatedParams = fitter.getA();
            final var derivatives = new double[params.length];
            var mse2 = 0.0;
            for (var i = 0; i < npoints; i++) {
                final var yi = evaluator.evaluate(i, x[i], estimatedParams, derivatives);

                tmp1.fromArray(derivatives);
                tmp2.fromArray(derivatives);


                tmp1.multiply(tmp2, tmpInvCov);

                final var w = 1.0 / ((chiSqrDegreesOfFreedom + 1) * sigmas[i] * sigmas[i]);
                tmpInvCov.multiplyByScalar(w);
                invCov.add(tmpInvCov);

                mse2 += Math.pow(y[i] - yi, 2.0) / (npoints - params.length);
            }

            assertEquals(mse, mse2, SMALL_ABSOLUTE_ERROR);

            final var cov = Utils.inverse(invCov);
            assertTrue(cov.equals(fitter.getCovar(), SMALL_ABSOLUTE_ERROR));

            final var standardDeviation3 = Math.sqrt(cov.getElementAt(0, 0));

            assertEquals(standardDeviation3, sigma, SMALL_ABSOLUTE_ERROR);

            LOGGER.log(Level.INFO, String.format("real parameter: %f, estimated parameter: %f",
                    params[0], fitter.getA()[0]));
            LOGGER.log(Level.INFO, String.format("real parameter sigma: %f, estimated parameter sigma: %f",
                    sigma, standardDeviation3));

            numValid++;

            break;
        }

        assertTrue(numValid > 0);
    }

    /**
     * Checks that parameters and their covariance are estimated when fitting a line2 function.
     *
     * @throws Throwable if any error occurs.
     */
    @Test
    void fit_whenLine2_estimatesParametersAndCovariance() throws Throwable {
        var numValid = 0;
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var errorRandom = new Random(SEED + 1);
        for (var t = 0; t < TIMES; t++) {
            final var npoints = N_SAMPLES;
            final var a = randomizer.nextDouble(MIN_LINE2_A, MAX_LINE2_A);
            final var b = randomizer.nextDouble(MIN_LINE2_B, MAX_LINE2_B);

            final var sigmaA = randomizer.nextDouble(MIN_SIGMA_VALUE, MAX_SIGMA_VALUE);
            final var sigmaB = randomizer.nextDouble(MIN_SIGMA_VALUE, MAX_SIGMA_VALUE);
            final var varianceA = sigmaA * sigmaA;
            final var varianceB = sigmaB * sigmaB;

            final var params = new double[LINE2_PARAMS];
            params[0] = a;
            params[1] = b;

            final var y = new double[npoints];
            final var x = new double[npoints];
            final var sigmas = new double[npoints];
            final var errorRandomizer = new GaussianRandomizer(errorRandom, 0.0, 1.0);
            final var dist = new MultivariateNormalDist();
            final var covariance = Matrix.diagonal(new double[]{varianceA, varianceB});
            for (var i = 0; i < npoints; i++) {
                x[i] = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
                final var xi = x[i];

                // propagate standard deviation of a (sigma) for x[i] value:
                MultivariateNormalDist.propagate(new MultivariateNormalDist.JacobianEvaluator() {
                    @Override
                    public void evaluate(final double[] params, final double[] y, final Matrix jacobian) {
                        // y[i] = a * x[i] + b
                        y[0] = params[0] * xi + params[1];

                        // derivatives respect parameters
                        jacobian.setElementAt(0, 0, xi);
                        jacobian.setElementAt(0, 1, 1.0);
                    }

                    @Override
                    public int getNumberOfVariables() {
                        return 1;
                    }
                }, params, covariance, dist);

                // expression below is equal to y[i] = a * x[i] + b
                y[i] = dist.getMean()[0];
                assertEquals(y[i], a * x[i] + b, SMALL_ABSOLUTE_ERROR);

                assertEquals(1, dist.getCovariance().getRows());
                assertEquals(1, dist.getCovariance().getColumns());

                sigmas[i] = Math.sqrt(dist.getCovariance().getElementAt(0, 0));

                errorRandomizer.setStandardDeviation(Math.max(sigmas[i], Double.MIN_VALUE));

                final var error = errorRandomizer.nextDouble();
                y[i] += error;
            }

            final var evaluator = new LevenbergMarquardtSingleDimensionFunctionEvaluator() {
                @Override
                public double[] createInitialParametersArray() {
                    final var initParams = new double[LINE2_PARAMS];
                    for (var i = 0; i < LINE2_PARAMS; i++) {
                        final var error = errorRandomizer.nextDouble();
                        initParams[i] = params[i] + error;
                    }
                    return initParams;
                }

                @Override
                public double evaluate(
                        final int i, final double point, final double[] params, final double[] derivatives) {
                    final var a = params[0];
                    final var b = params[1];

                    // derivatives of function f(x) respect parameters a and b
                    derivatives[0] = point;
                    derivatives[1] = 1.0;

                    // evaluated function f(x) = a * x + b
                    return a * point + b;
                }
            };

            final var fitter = new LevenbergMarquardtSingleDimensionFitter(evaluator, x, y, sigmas);
            fitter.setCovarianceAdjusted(true);

            // check default values
            assertNotNull(fitter.getA());
            assertNotNull(fitter.getCovar());
            assertEquals(0.0, fitter.getChisq(), 0.0);
            assertFalse(fitter.isResultAvailable());
            assertTrue(fitter.isReady());

            // fit
            try {
                fitter.fit();
            } catch (final FittingException e) {
                continue;
            }

            // check correctness
            assertTrue(fitter.isResultAvailable());
            assertNotNull(fitter.getA());
            assertEquals(LINE2_PARAMS, fitter.getA().length);
            for (var i = 0; i < LINE2_PARAMS; i++) {
                assertEquals(fitter.getA()[i], params[i], ABSOLUTE_ERROR);
            }
            assertNotNull(fitter.getCovar());
            assertEquals(LINE2_PARAMS, fitter.getCovar().getRows());
            assertEquals(LINE2_PARAMS, fitter.getCovar().getColumns());
            assertTrue(fitter.getChisq() > 0);

            final var chiSqrDegreesOfFreedom = npoints - LINE2_PARAMS;
            final var chiSqr = fitter.getChisq();

            // probability that chi square can be smaller
            // (the smaller is p the better)
            final var p = ChiSqDist.cdf(chiSqr, chiSqrDegreesOfFreedom);
            assertEquals(fitter.getP(), p, SMALL_ABSOLUTE_ERROR);

            // measure of quality (1.0 indicates maximum quality)
            final var q = 1.0 - p;
            assertEquals(fitter.getQ(), q, SMALL_ABSOLUTE_ERROR);

            LOGGER.log(Level.INFO, String.format("chi sqr: %f, probability smaller chi sqr: %f %%, quality: %f %%",
                    chiSqr, p * 100.0, q * 100.0));

            final var mse = fitter.getMse();

            // Covariance of parameters is
            // Vp = (J’ * W * J)^-1

            // where J is the jacobian of measures, each row contains derivatives
            // for one sample, each column is the derivative for one parameter
            // W is the inverse of the measurement error covariance. Assuming
            // independent samples, W is diagonal with diagonal terms 1/sigma^2
            // where sigma is the standard deviation of each sample
            // More info: http://people.duke.edu/~hpgavin/ce281/lm.pdf

            final var invCov = new Matrix(params.length, params.length);
            final var tmp1 = new Matrix(params.length, 1);
            final var tmp2 = new Matrix(1, params.length);
            final var tmpInvCov = new Matrix(params.length, params.length);
            final var estimatedParams = fitter.getA();
            final var derivatives = new double[params.length];
            var mse2 = 0.0;
            for (var i = 0; i < npoints; i++) {
                final var yi = evaluator.evaluate(i, x[i], estimatedParams, derivatives);

                tmp1.fromArray(derivatives);
                tmp2.fromArray(derivatives);


                tmp1.multiply(tmp2, tmpInvCov);

                final var w = 1.0 / ((chiSqrDegreesOfFreedom + 1) * sigmas[i] * sigmas[i]);
                tmpInvCov.multiplyByScalar(w);
                invCov.add(tmpInvCov);

                mse2 += Math.pow(y[i] - yi, 2.0) / (npoints - params.length);
            }

            assertEquals(mse, mse2, SMALL_ABSOLUTE_ERROR);

            final var cov = Utils.inverse(invCov);
            assertTrue(cov.equals(fitter.getCovar(), SMALL_ABSOLUTE_ERROR));

            final var standardDeviationA = Math.sqrt(cov.getElementAt(0, 0));
            final var standardDeviationB = Math.sqrt(cov.getElementAt(1, 1));

            LOGGER.log(Level.INFO, String.format("real parameter A: %f, estimated parameter A: %f",
                    params[0], fitter.getA()[0]));
            LOGGER.log(Level.INFO, String.format("real parameter sigma A: %f, estimated parameter sigma A: %f",
                    sigmaA, standardDeviationA));

            LOGGER.log(Level.INFO, String.format("real parameter B: %f, estimated parameter B: %f",
                    params[1], fitter.getA()[1]));
            LOGGER.log(Level.INFO, String.format("real parameter sigma B: %f, estimated parameter sigma B: %f",
                    sigmaB, standardDeviationB));

            assertEquals(standardDeviationA, sigmaA, SMALL_ABSOLUTE_ERROR);

            numValid++;

            break;
        }

        assertTrue(numValid > 0);
    }

    /**
     * Checks that parameters and their covariance are estimated when fitting a sine function.
     *
     * @throws Throwable if any error occurs.
     */
    @Test
    void fit_whenSine_estimatesParametersAndCovariance() throws Throwable {
        var numValid = 0;
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var errorRandom = new Random(SEED + 1);
        for (var t = 0; t < TIMES; t++) {
            final var npoints = N_SAMPLES;
            final var amplitude = randomizer.nextDouble(MIN_SINE_AMPLITUDE, MAX_SINE_AMPLITUDE);
            final var freq = randomizer.nextDouble(MIN_SINE_FREQ, MAX_SINE_FREQ);
            final var phase = randomizer.nextDouble(MIN_SINE_PHASE, MAX_SINE_PHASE);

            final var sigmaAmplitude = randomizer.nextDouble(MIN_SIGMA_VALUE, MAX_SIGMA_VALUE);
            final var sigmaFreq = randomizer.nextDouble(MIN_SIGMA_VALUE, MAX_SIGMA_VALUE);
            final var sigmaPhase = randomizer.nextDouble(MIN_SIGMA_VALUE, MAX_SIGMA_VALUE);

            final var varianceAmplitude = sigmaAmplitude * sigmaAmplitude;
            final var varianceFreq = sigmaFreq * sigmaFreq;
            final var variancePhase = sigmaPhase * sigmaPhase;

            final var params = new double[SINE_PARAMS];
            params[0] = amplitude;
            params[1] = freq;
            params[2] = phase;

            final var y = new double[npoints];
            final var x = new double[npoints];
            final var sigmas = new double[npoints];
            final var errorRandomizer = new GaussianRandomizer(errorRandom, 0.0, 1.0);
            final var dist = new MultivariateNormalDist();
            final var covariance = Matrix.diagonal(new double[]{varianceAmplitude, varianceFreq, variancePhase});
            for (var i = 0; i < npoints; i++) {
                x[i] = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
                final var xi = x[i];

                // propagate standard deviation of a (sigma) for x[i] value:
                MultivariateNormalDist.propagate(new MultivariateNormalDist.JacobianEvaluator() {
                    @Override
                    public void evaluate(final double[] params, final double[] y, final Matrix jacobian) {
                        // y[i] = amplitude * Math.sin(freq * xi + phase)
                        y[0] = params[0] * Math.sin(params[1] * xi + params[2]);

                        // derivatives respect parameters
                        jacobian.setElementAt(0, 0, Math.sin(params[1] * xi + params[2]));
                        jacobian.setElementAt(0, 1,
                                params[0] * Math.cos(params[1] * xi + params[2]) * xi);
                        jacobian.setElementAt(0, 2, params[0] * Math.cos(params[1] * xi + params[2]));
                    }

                    @Override
                    public int getNumberOfVariables() {
                        return 1;
                    }
                }, params, covariance, dist);

                // expression below is equal to y[i] = amplitude * Math.sin(freq * x[i] + phase)
                y[i] = dist.getMean()[0];
                assertEquals(y[i], amplitude * Math.sin(freq * x[i] + phase), SMALL_ABSOLUTE_ERROR);

                assertEquals(1, dist.getCovariance().getRows());
                assertEquals(1, dist.getCovariance().getColumns());

                sigmas[i] = Math.sqrt(dist.getCovariance().getElementAt(0, 0));

                errorRandomizer.setStandardDeviation(Math.max(sigmas[i], Double.MIN_VALUE));

                final var error = errorRandomizer.nextDouble();
                y[i] += error;
            }

            final var evaluator = new LevenbergMarquardtSingleDimensionFunctionEvaluator() {

                @Override
                public double[] createInitialParametersArray() {
                    final var initParams = new double[SINE_PARAMS];
                    for (var i = 0; i < SINE_PARAMS; i++) {
                        final var error = errorRandomizer.nextDouble();
                        initParams[i] = params[i] + error;
                    }
                    return initParams;
                }

                @Override
                public double evaluate(
                        final int i, final double point, final double[] params, final double[] derivatives) {
                    final var amplitude = params[0];
                    final var freq = params[1];
                    final var phase = params[2];
                    var tmp1 = Math.sin(freq * point + phase);
                    final var y = amplitude * tmp1;

                    // derivative respect amplitude
                    derivatives[0] = tmp1;
                    // derivative respect frequency
                    var tmp2 = Math.cos(freq * point + phase);
                    derivatives[1] = amplitude * tmp2 * point;
                    // derivative respect phase
                    derivatives[2] = amplitude * tmp2;

                    return y;
                }
            };

            final var fitter = new LevenbergMarquardtSingleDimensionFitter(evaluator, x, y, sigmas);
            fitter.setCovarianceAdjusted(true);

            // check default values
            assertNotNull(fitter.getA());
            assertNotNull(fitter.getCovar());
            assertEquals(0.0, fitter.getChisq(), 0.0);
            assertFalse(fitter.isResultAvailable());
            assertTrue(fitter.isReady());

            // fit
            try {
                fitter.fit();
            } catch (FittingException e) {
                continue;
            }


            // check correctness
            assertTrue(fitter.isResultAvailable());
            assertNotNull(fitter.getA());
            assertEquals(SINE_PARAMS, fitter.getA().length);
            var valid = true;
            for (var i = 0; i < SINE_PARAMS; i++) {
                if (Math.abs(fitter.getA()[i] - params[i]) > ABSOLUTE_ERROR) {
                    valid = false;
                    break;
                }
                assertEquals(fitter.getA()[i], params[i], ABSOLUTE_ERROR);
            }
            assertNotNull(fitter.getCovar());
            assertEquals(SINE_PARAMS, fitter.getCovar().getRows());
            assertEquals(SINE_PARAMS, fitter.getCovar().getColumns());
            assertTrue(fitter.getChisq() > 0);

            final var chiSqrDegreesOfFreedom = npoints - SINE_PARAMS;
            final var chiSqr = fitter.getChisq();

            // probability that chi square can be smaller
            // (the smaller is p the better)
            final var p = ChiSqDist.cdf(chiSqr, chiSqrDegreesOfFreedom);
            assertEquals(fitter.getP(), p, SMALL_ABSOLUTE_ERROR);

            // measure of quality (1.0 indicates maximum quality)
            final var q = 1.0 - p;
            assertEquals(fitter.getQ(), q, SMALL_ABSOLUTE_ERROR);
            LOGGER.log(Level.INFO, String.format("chi sqr: %f, probability smaller chi sqr: %f %%, quality: %f %%",
                    chiSqr, p * 100.0, q * 100.0));

            final var mse = fitter.getMse();

            // Covariance of parameters is
            // Vp = (J’ * W * J)^-1

            // where J is the jacobian of measures, each row contains derivatives
            // for one sample, each column is the derivative for one parameter
            // W is the inverse of the measurement error covariance. Assuming
            // independent samples, W is diagonal with diagonal terms 1/sigma^2
            // where sigma is the standard deviation of each sample
            // More info: http://people.duke.edu/~hpgavin/ce281/lm.pdf

            final var invCov = new Matrix(params.length, params.length);
            final var tmp1 = new Matrix(params.length, 1);
            final var tmp2 = new Matrix(1, params.length);
            final var tmpInvCov = new Matrix(params.length, params.length);
            final var estimatedParams = fitter.getA();
            final var derivatives = new double[params.length];
            var mse2 = 0.0;
            for (var i = 0; i < npoints; i++) {
                final var yi = evaluator.evaluate(i, x[i], estimatedParams, derivatives);

                tmp1.fromArray(derivatives);
                tmp2.fromArray(derivatives);

                tmp1.multiply(tmp2, tmpInvCov);

                final var w = 1.0 / ((chiSqrDegreesOfFreedom + 1) * sigmas[i] * sigmas[i]);
                tmpInvCov.multiplyByScalar(w);
                invCov.add(tmpInvCov);

                mse2 += Math.pow(y[i] - yi, 2.0) / (npoints - params.length);
            }

            assertEquals(mse, mse2, SMALL_ABSOLUTE_ERROR);

            final var cov = Utils.inverse(invCov);
            assertTrue(cov.equals(fitter.getCovar(), SMALL_ABSOLUTE_ERROR));

            final var standardDeviationAmplitude = Math.sqrt(cov.getElementAt(0, 0));
            final var standardDeviationFreq = Math.sqrt(cov.getElementAt(1, 1));
            final var standardDeviationPhase = Math.sqrt(cov.getElementAt(2, 2));

            LOGGER.log(Level.INFO, String.format("real parameter Amplitude: %f, estimated parameter Amplitude: %f",
                    params[0], fitter.getA()[0]));
            LOGGER.log(Level.INFO, String.format(
                    "real parameter sigma Amplitude: %f, estimated parameter sigma Amplitude: %f",
                    sigmaAmplitude, standardDeviationAmplitude));

            LOGGER.log(Level.INFO, String.format("real parameter Freq: %f, estimated parameter Freq: %f",
                    params[1], fitter.getA()[1]));
            LOGGER.log(Level.INFO, String.format("real parameter sigma Freq: %f, estimated parameter sigma Freq: %f",
                    sigmaFreq, standardDeviationFreq));

            LOGGER.log(Level.INFO, String.format("real parameter Phase: %f, estimated parameter Phase: %f",
                    params[2], fitter.getA()[2]));
            LOGGER.log(Level.INFO, String.format("real parameter sigma Phase: %f, estimated parameter sigma Phase: %f",
                    sigmaPhase, standardDeviationPhase));

            if (valid) {
                numValid++;
                break;
            }
        }

        assertTrue(numValid > 0);
    }

    /**
     * Checks that parameters and their covariance are estimated when fitting a gaussian function.
     *
     * @throws Throwable if any error occurs.
     */
    @Test
    void fit_whenGaussian_estimatesParametersAndCovariance() throws Throwable {
        var numValid = 0;
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var errorRandom = new Random(SEED + 1);
        for (var t = 0; t < TIMES; t++) {
            final var npoints = randomizer.nextInt(MIN_POINTS, MAX_POINTS);
            final var numgaussians = randomizer.nextInt(MIN_GAUSSIANS, MAX_GAUSSIANS);
            final var numParams = numgaussians * GAUSS_PARAMS;

            final var sigma = randomizer.nextDouble(MIN_SIGMA_VALUE, MAX_SIGMA_VALUE);

            final var params = new double[numParams];
            final var varianceParams = new double[numParams];
            for (var i = 0; i < numParams; i++) {
                params[i] = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
            }
            Arrays.fill(varianceParams, sigma * sigma);

            final var y = new double[npoints];
            final var x = new double[npoints];
            final var sigmas = new double[npoints];
            final var errorRandomizer = new GaussianRandomizer(errorRandom, 0.0, 1.0);
            final var dist = new MultivariateNormalDist();
            final var covariance = Matrix.diagonal(varianceParams);
            for (var i = 0; i < npoints; i++) {
                x[i] = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
                final var xi = x[i];

                // propagate standard deviation of a (sigma) for x[i] value:
                MultivariateNormalDist.propagate(new MultivariateNormalDist.JacobianEvaluator() {
                    @Override
                    public void evaluate(final double[] params, final double[] y, final Matrix jacobian) {
                        y[0] = 0.0;
                        for (var k = 0; k < numgaussians; k++) {
                            final var b = params[k * GAUSS_PARAMS];
                            final var e = params[k * GAUSS_PARAMS + 1];
                            final var g = params[k * GAUSS_PARAMS + 2];
                            y[0] += b * Math.exp(-Math.pow((xi - e) / g, 2.0));
                        }

                        int i;
                        final var na = params.length;
                        double fac;
                        double ex;
                        double arg;
                        for (i = 0; i < na - 1; i += PARAMS_PER_TERM) {
                            arg = (xi - params[i + 1]) / params[i + 2];
                            ex = Math.exp(-Math.pow(arg, 2.0));
                            fac = params[i] * ex * 2. * arg;

                            jacobian.setElementAt(0, i, ex);
                            jacobian.setElementAt(0, i + 1, fac / params[i + 2]);
                            jacobian.setElementAt(0, i + 2, fac * arg / params[i + 2]);
                        }
                    }

                    @Override
                    public int getNumberOfVariables() {
                        return 1;
                    }
                }, params, covariance, dist);

                var yi = 0.0;
                for (var k = 0; k < numgaussians; k++) {
                    final var b = params[k * GAUSS_PARAMS];
                    final var e = params[k * GAUSS_PARAMS + 1];
                    final var g = params[k * GAUSS_PARAMS + 2];
                    yi += b * Math.exp(-Math.pow((x[i] - e) / g, 2.0));
                }

                y[i] = dist.getMean()[0];
                assertEquals(y[i], yi, SMALL_ABSOLUTE_ERROR);

                assertEquals(1, dist.getCovariance().getRows());
                assertEquals(1, dist.getCovariance().getColumns());

                sigmas[i] = Math.sqrt(dist.getCovariance().getElementAt(0, 0));

                errorRandomizer.setStandardDeviation(Math.max(sigmas[i], Double.MIN_VALUE));

                final var error = errorRandomizer.nextDouble();
                y[i] += error;
            }

            final var evaluator = new LevenbergMarquardtSingleDimensionFunctionEvaluator() {

                @Override
                public double[] createInitialParametersArray() {
                    final var initParams = new double[numParams];
                    for (var i = 0; i < numParams; i++) {
                        final var error = errorRandomizer.nextDouble();
                        initParams[i] = params[i] + error;
                    }
                    return initParams;
                }

                @Override
                public double evaluate(
                        final int pos, final double point, final double[] params, final double[] derivatives) {
                    int i;
                    final var na = params.length;
                    double fac;
                    double ex;
                    double arg;
                    var y = 0.0;
                    for (i = 0; i < na - 1; i += PARAMS_PER_TERM) {
                        arg = (point - params[i + 1]) / params[i + 2];
                        ex = Math.exp(-Math.pow(arg, 2.0));
                        fac = params[i] * ex * 2. * arg;
                        y += params[i] * ex;
                        derivatives[i] = ex;
                        derivatives[i + 1] = fac / params[i + 2];
                        derivatives[i + 2] = fac * arg / params[i + 2];
                    }

                    return y;
                }
            };

            final var fitter = new LevenbergMarquardtSingleDimensionFitter(evaluator, x, y, sigmas);
            fitter.setCovarianceAdjusted(true);

            // check default values
            assertNotNull(fitter.getA());
            assertNotNull(fitter.getCovar());
            assertEquals(0.0, fitter.getChisq(), 0.0);
            assertFalse(fitter.isResultAvailable());
            assertTrue(fitter.isReady());

            // fit
            try {
                fitter.fit();
            } catch (final FittingException e) {
                continue;
            }

            // check correctness
            assertTrue(fitter.isResultAvailable());
            assertNotNull(fitter.getA());
            assertEquals(fitter.getA().length, numParams);
            var valid = true;
            for (var i = 0; i < numParams; i++) {
                if (Math.abs(fitter.getA()[i] - params[i]) > ABSOLUTE_ERROR) {
                    valid = false;
                    break;
                }
                assertEquals(fitter.getA()[i], params[i], ABSOLUTE_ERROR);
            }
            assertNotNull(fitter.getCovar());
            assertEquals(fitter.getCovar().getRows(), numParams);
            assertEquals(fitter.getCovar().getColumns(), numParams);
            assertTrue(fitter.getChisq() > 0);

            final var chiSqrDegreesOfFreedom = npoints - numParams;
            final var chiSqr = fitter.getChisq();

            // probability that chi square can be smaller
            // (the smaller is p the better)
            final var p = ChiSqDist.cdf(chiSqr, chiSqrDegreesOfFreedom);
            assertEquals(fitter.getP(), p, SMALL_ABSOLUTE_ERROR);

            // measure of quality (1.0 indicates maximum quality)
            final var q = 1.0 - p;
            assertEquals(fitter.getQ(), q, SMALL_ABSOLUTE_ERROR);
            LOGGER.log(Level.INFO, String.format("chi sqr: %f, probability smaller chi sqr: %f %%, quality: %f %%",
                    chiSqr, p * 100.0, q * 100.0));

            final var mse = fitter.getMse();

            // Covariance of parameters is
            // Vp = (J’ * W * J)^-1

            // where J is the jacobian of measures, each row contains derivatives
            // for one sample, each column is the derivative for one parameter
            // W is the inverse of the measurement error covariance. Assuming
            // independent samples, W is diagonal with diagonal terms 1/sigma^2
            // where sigma is the standard deviation of each sample
            // More info: http://people.duke.edu/~hpgavin/ce281/lm.pdf

            final var invCov = new Matrix(params.length, params.length);
            final var tmp1 = new Matrix(params.length, 1);
            final var tmp2 = new Matrix(1, params.length);
            final var tmpInvCov = new Matrix(params.length, params.length);
            final var estimatedParams = fitter.getA();
            final var derivatives = new double[params.length];
            var mse2 = 0.0;
            for (var i = 0; i < npoints; i++) {
                final var yi = evaluator.evaluate(i, x[i], estimatedParams, derivatives);

                tmp1.fromArray(derivatives);
                tmp2.fromArray(derivatives);

                tmp1.multiply(tmp2, tmpInvCov);

                final var w = 1.0 / ((chiSqrDegreesOfFreedom + 1) * sigmas[i] * sigmas[i]);
                tmpInvCov.multiplyByScalar(w);
                invCov.add(tmpInvCov);

                mse2 += Math.pow(y[i] - yi, 2.0) / (npoints - params.length);
            }

            assertEquals(mse, mse2, SMALL_ABSOLUTE_ERROR);

            final var cov = Utils.inverse(invCov);
            assertTrue(cov.equals(fitter.getCovar(), SMALL_ABSOLUTE_ERROR));

            for (var i = 0; i < numParams; i++) {
                final var standardDeviation = Math.sqrt(cov.getElementAt(i, i));

                LOGGER.log(Level.INFO, String.format("real parameter: %f, estimated parameter: %f",
                        params[i], fitter.getA()[i]));
                LOGGER.log(Level.INFO, String.format("real parameter sigma: %f, estimated parameter sigma: %f",
                        sigma, standardDeviation));
            }

            if (valid) {
                numValid++;
                break;
            }
        }

        assertTrue(numValid > 0);
    }

    /**
     * Checks that chi square and the probability Q have their expected distribution when the model is correct.
     *
     * @throws Exception if a problem cannot be fitted.
     */
    @Test
    void fit_whenModelIsCorrect_hasExpectedChisqStatistics() throws Exception {
        final var statistics = new ChisqStatistics();
        for (var t = 0; t < ChisqStatistics.TRIALS; t++) {
            // each problem uses the given seed and the next one
            final var problem = new BlockScalarFittingProblem(SEED + 2L * t, STATISTICS_DIMENSIONS,
                    STATISTICS_BLOCK_SIZES);
            final var fitter = problem.singleDenseFitter();

            fitter.fit();

            statistics.add(fitter.getChisq(), fitter.getChisqDegreesOfFreedom(), fitter.getQ());
        }

        statistics.assertCorrectModel();
    }

    /**
     * Checks that held parameters are not subtracted from the degrees of freedom, so that chi square and the probability
     * Q have their expected distribution when all block parameters are held at their true values.
     *
     * @throws Exception if a problem cannot be fitted.
     */
    @Test
    void fit_whenParametersAreHeld_hasExpectedChisqStatistics() throws Exception {
        final var statistics = new ChisqStatistics();
        for (var t = 0; t < ChisqStatistics.TRIALS; t++) {
            // each problem uses the given seed and the next one
            final var problem = new BlockScalarFittingProblem(SEED + 2L * t, STATISTICS_DIMENSIONS,
                    STATISTICS_BLOCK_SIZES);
            final var fitter = problem.singleDenseFitter();
            final var trueParams = problem.trueParams();
            for (var j = problem.offset(0); j < trueParams.length; j++) {
                fitter.hold(j, trueParams[j]);
            }

            fitter.fit();

            assertEquals(problem.y().length - problem.offset(0), fitter.getChisqDegreesOfFreedom());
            statistics.add(fitter.getChisq(), fitter.getChisqDegreesOfFreedom(), fitter.getQ());
        }

        statistics.assertCorrectModel();
    }

    /**
     * Checks that probabilities are available when there are no degrees of freedom.
     *
     * @throws Exception if probabilities cannot be computed.
     */
    @Test
    void getP_whenNoDegreesOfFreedom_returnsOne() throws Exception {
        final var fitter = new LevenbergMarquardtSingleDimensionFitter();

        assertEquals(0, fitter.getChisqDegreesOfFreedom());
        assertEquals(1.0, fitter.getP());
        assertEquals(0.0, fitter.getQ());
    }

    /**
     * Checks that the probability Q is close to zero when the data has a term that the model cannot represent.
     *
     * @throws Exception if the problem cannot be fitted.
     */
    @Test
    void fit_whenModelIsWrong_hasZeroQ() throws Exception {
        final var problem = new BlockScalarFittingProblem(SEED, STATISTICS_DIMENSIONS, STATISTICS_BLOCK_SIZES);
        final var x = problem.pointValues();
        final var y = problem.y();
        final var sig = problem.sig();
        for (var i = 0; i < y.length; i++) {
            y[i] += ChisqStatistics.WRONG_TERM_RATIO * sig[i]
                    * Math.sin(ChisqStatistics.WRONG_TERM_FREQUENCY * x[i]);
        }
        final var fitter = problem.singleDenseFitter();
        fitter.setInputData(x, y, sig);

        fitter.fit();

        ChisqStatistics.assertWrongModel(fitter.getChisq(), fitter.getChisqDegreesOfFreedom(), fitter.getQ());
    }

    /**
     * Asserts that a fitter has the default configuration.
     *
     * @param fitter fitter to be checked.
     */
    private static void assertDefaultConfiguration(final LevenbergMarquardtSingleDimensionFitter fitter) {
        assertEquals(0.0, fitter.getChisq(), 0.0);
        assertEquals(LevenbergMarquardtSingleDimensionFitter.DEFAULT_NDONE, fitter.getNdone());
        assertEquals(LevenbergMarquardtSingleDimensionFitter.DEFAULT_ITMAX, fitter.getItmax());
        assertEquals(LevenbergMarquardtSingleDimensionFitter.DEFAULT_TOL, fitter.getTol(), 0.0);
        assertTrue(fitter.isCovarianceAdjusted());
    }

    /**
     * Asserts that parameters, covariance and alpha matrices of a fitter have the expected size.
     *
     * @param fitter    fitter to be checked.
     * @param numParams expected number of parameters.
     */
    private static void assertEvaluatorSizes(
            final LevenbergMarquardtSingleDimensionFitter fitter, final int numParams) {
        assertNotNull(fitter.getA());
        assertEquals(fitter.getA().length, numParams);
        assertNotNull(fitter.getCovar());
        assertEquals(fitter.getCovar().getRows(), numParams);
        assertEquals(fitter.getCovar().getColumns(), numParams);
        assertNotNull(fitter.getAlpha());
        assertEquals(fitter.getAlpha().getRows(), numParams);
        assertEquals(fitter.getAlpha().getColumns(), numParams);
    }

    /**
     * Creates a function evaluator that does not evaluate anything.
     *
     * @param numParams number of parameters of the evaluator.
     * @return created evaluator.
     */
    private static LevenbergMarquardtSingleDimensionFunctionEvaluator createEvaluator(final int numParams) {
        return new LevenbergMarquardtSingleDimensionFunctionEvaluator() {
            @Override
            public double[] createInitialParametersArray() {
                return new double[numParams];
            }

            @Override
            public double evaluate(
                    final int i, final double point, final double[] params, final double[] derivatives) {
                return 0.0;
            }
        };
    }
}
