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
import com.irurueta.algebra.WrongSizeException;
import com.irurueta.numerical.EvaluationException;
import com.irurueta.numerical.GradientEstimator;
import com.irurueta.numerical.JacobianEstimator;
import com.irurueta.numerical.MultiVariateFunctionEvaluatorListener;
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
 * Unit tests for {@link LevenbergMarquardtMultiVariateFitter}.
 */
class LevenbergMarquardtMultiVariateFitterTest {

    /**
     * Logger used to report test diagnostics.
     */
    private static final Logger LOGGER = Logger.getLogger(LevenbergMarquardtMultiVariateFitterTest.class.getName());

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
     * Absolute error tolerance (large absolute error).
     */
    private static final double LARGE_ABSOLUTE_ERROR = 1.0;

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
     * Number of parameters of the sine uni function.
     */
    private static final int SINE_UNI_PARAMS = 3;
    // amplitude, freqx, freqy, phasex, phasey
    /**
     * Number of parameters of the sine multi function.
     */
    private static final int SINE_MULTI_PARAMS = 5;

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
     * Number of parameters of the gauss uni function.
     */
    private static final int GAUSS_UNI_PARAMS = 3;
    // B, Ex, Ey, Gx, Gy
    /**
     * Number of parameters of the gauss multi function.
     */
    private static final int GAUSS_MULTI_PARAMS = 5;

    /**
     * Minimum value for gaussians.
     */
    private static final int MIN_GAUSSIANS = 1;

    /**
     * Maximum value for gaussians.
     */
    private static final int MAX_GAUSSIANS = 3;

    /**
     * Constant for num dimensions.
     */
    private static final int NUM_DIMENSIONS = 2;

    /**
     * Constant for num variables.
     */
    private static final int NUM_VARIABLES = 2;

    /**
     * Number of times a test is repeated to avoid random failures.
     */
    private static final int TIMES = 10;

    /**
     * Number of samples used to estimate covariance.
     */
    private static final int N_SAMPLES = 1000000;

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
    private static final long SEED = 3_239_066_708L;

    /**
     * Number of parameters of each block of the problems used to check the chi square statistics.
     */
    private static final int[] STATISTICS_BLOCK_SIZES = {3, 4, 3};

    /**
     * Number of samples of each block of the problems used to check the chi square statistics.
     */
    private static final int STATISTICS_SAMPLES_PER_BLOCK = 12;

    /**
     * Number of outputs of the problems used to check the chi square statistics.
     */
    private static final int STATISTICS_OUTPUTS = 2;

    /**
     * Checks that the constructor without arguments leaves the fitter with default values.
     *
     * @throws MaxIterationsExceededException if probabilities cannot be computed.
     */
    @Test
    void constructor_whenNoArguments_setsDefaultValues() throws MaxIterationsExceededException {
        final var fitter = new LevenbergMarquardtMultiVariateFitter();

        assertFalse(fitter.isResultAvailable());
        assertFalse(fitter.isReady());
        assertNull(fitter.getX());
        assertNull(fitter.getY());
        assertNull(fitter.getSig());
        assertNull(fitter.getA());
        assertNull(fitter.getCovar());
        assertNull(fitter.getFunctionEvaluator());
        assertNull(fitter.getAlpha());
        assertStatistics(fitter, Double.NaN, 0, 1.0, 0.0);
        assertDefaultConfiguration(fitter);
    }

    /**
     * Checks that the constructor with input data keeps the provided values.
     *
     * @throws WrongSizeException if matrices cannot be created.
     * @throws MaxIterationsExceededException if probabilities cannot be computed.
     */
    @Test
    void constructor_whenInputData_setsInputData() throws WrongSizeException, MaxIterationsExceededException {
        final var nPoints = randomPoints();
        final var x = new Matrix(nPoints, 2);
        final var y = new Matrix(nPoints, NUM_VARIABLES);
        final var sig = new double[nPoints];

        final var fitter = new LevenbergMarquardtMultiVariateFitter(x, y, sig);

        assertFalse(fitter.isResultAvailable());
        assertFalse(fitter.isReady());
        assertSame(fitter.getX(), x);
        assertSame(fitter.getY(), y);
        assertSame(fitter.getSig(), sig);
        assertNull(fitter.getA());
        assertNull(fitter.getCovar());
        assertNull(fitter.getFunctionEvaluator());
        assertNull(fitter.getAlpha());
        assertStatistics(fitter, 0.0, nPoints * NUM_VARIABLES, 0.0, 1.0);
        assertDefaultConfiguration(fitter);
    }

    /**
     * Checks that the constructor with input data throws when sizes differ.
     *
     * @throws WrongSizeException if matrices cannot be created.
     */
    @Test
    void constructor_whenInputDataWithDifferentSizes_throwsIllegalArgumentException() throws WrongSizeException {
        final var nPoints = randomPoints();
        final var x = new Matrix(nPoints, 2);
        final var y = new Matrix(nPoints, NUM_VARIABLES);
        final var sig = new double[nPoints];
        final var shortX = new Matrix(nPoints - 1, 2);
        final var shortY = new Matrix(nPoints - 1, NUM_VARIABLES);
        final var shortSig = new double[nPoints - 1];

        assertThrows(IllegalArgumentException.class, () -> new LevenbergMarquardtMultiVariateFitter(shortX, y, sig));
        assertThrows(IllegalArgumentException.class, () -> new LevenbergMarquardtMultiVariateFitter(x, shortY, sig));
        assertThrows(IllegalArgumentException.class, () -> new LevenbergMarquardtMultiVariateFitter(x, y, shortSig));
    }

    /**
     * Checks that the constructor with input data and constant sigma fills sigmas with the constant value.
     *
     * @throws WrongSizeException if matrices cannot be created.
     * @throws MaxIterationsExceededException if probabilities cannot be computed.
     */
    @Test
    void constructor_whenConstantSigma_setsInputDataAndConstantSigmas()
            throws WrongSizeException, MaxIterationsExceededException {
        final var nPoints = randomPoints();
        final var x = new Matrix(nPoints, 2);
        final var y = new Matrix(nPoints, NUM_VARIABLES);

        final var fitter = new LevenbergMarquardtMultiVariateFitter(x, y, CONSTANT_SIGMA);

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
        assertStatistics(fitter, 0.0, nPoints * NUM_VARIABLES, 0.0, 1.0);
        assertDefaultConfiguration(fitter);
    }

    /**
     * Checks that the constructor with input data and constant sigma throws when sizes differ.
     *
     * @throws WrongSizeException if matrices cannot be created.
     */
    @Test
    void constructor_whenConstantSigmaAndDifferentSizes_throwsIllegalArgumentException() throws WrongSizeException {
        final var nPoints = randomPoints();
        final var x = new Matrix(nPoints, 2);
        final var y = new Matrix(nPoints, NUM_VARIABLES);
        final var shortX = new Matrix(nPoints - 1, 2);
        final var shortY = new Matrix(nPoints - 1, NUM_VARIABLES);

        assertThrows(IllegalArgumentException.class,
                () -> new LevenbergMarquardtMultiVariateFitter(shortX, y, CONSTANT_SIGMA));
        assertThrows(IllegalArgumentException.class,
                () -> new LevenbergMarquardtMultiVariateFitter(x, shortY, CONSTANT_SIGMA));
    }

    /**
     * Checks that the constructor with an evaluator keeps the evaluator and initializes parameters.
     *
     * @throws FittingException if fitting fails.
     * @throws MaxIterationsExceededException if probabilities cannot be computed.
     */
    @Test
    void constructor_whenEvaluator_setsEvaluator() throws FittingException, MaxIterationsExceededException {
        final var nPoints = randomPoints();
        final var evaluator = createEvaluator(nPoints);

        final var fitter = new LevenbergMarquardtMultiVariateFitter(evaluator);

        assertFalse(fitter.isResultAvailable());
        assertFalse(fitter.isReady());
        assertNull(fitter.getX());
        assertNull(fitter.getY());
        assertNull(fitter.getSig());
        assertSame(fitter.getFunctionEvaluator(), evaluator);
        assertEvaluatorSizes(fitter, nPoints);
        assertStatistics(fitter, 0.0, -nPoints, 1.0, 0.0);
        assertDefaultConfiguration(fitter);
    }

    /**
     * Checks that the constructor with an evaluator and input data leaves the fitter ready.
     *
     * @throws FittingException if fitting fails.
     * @throws WrongSizeException if matrices cannot be created.
     * @throws MaxIterationsExceededException if probabilities cannot be computed.
     */
    @Test
    void constructor_whenEvaluatorAndInputData_setsValuesAndIsReady()
            throws FittingException, WrongSizeException, MaxIterationsExceededException {
        final var nPoints = randomPoints();
        final var evaluator = createEvaluator(nPoints);
        final var x = new Matrix(nPoints, 2);
        final var y = new Matrix(nPoints, NUM_VARIABLES);
        final var sig = new double[nPoints];

        final var fitter = new LevenbergMarquardtMultiVariateFitter(evaluator, x, y, sig);

        assertFalse(fitter.isResultAvailable());
        assertTrue(fitter.isReady());
        assertSame(fitter.getX(), x);
        assertSame(fitter.getY(), y);
        assertSame(fitter.getSig(), sig);
        assertSame(fitter.getFunctionEvaluator(), evaluator);
        assertEvaluatorSizes(fitter, nPoints);
        assertStatistics(fitter, 0.0, nPoints, 0.0, 1.0);
        assertDefaultConfiguration(fitter);
    }

    /**
     * Checks that the constructor with an evaluator and input data throws when sizes differ.
     *
     * @throws WrongSizeException if matrices cannot be created.
     */
    @Test
    void constructor_whenEvaluatorAndInputDataWithDifferentSizes_throwsIllegalArgumentException()
            throws WrongSizeException {
        final var nPoints = randomPoints();
        final var evaluator = createEvaluator(nPoints);
        final var x = new Matrix(nPoints, 2);
        final var y = new Matrix(nPoints, NUM_VARIABLES);
        final var sig = new double[nPoints];
        final var shortX = new Matrix(nPoints - 1, 2);
        final var shortY = new Matrix(nPoints - 1, NUM_VARIABLES);
        final var shortSig = new double[nPoints - 1];

        assertThrows(IllegalArgumentException.class,
                () -> new LevenbergMarquardtMultiVariateFitter(evaluator, shortX, y, sig));
        assertThrows(IllegalArgumentException.class,
                () -> new LevenbergMarquardtMultiVariateFitter(evaluator, x, shortY, sig));
        assertThrows(IllegalArgumentException.class,
                () -> new LevenbergMarquardtMultiVariateFitter(evaluator, x, y, shortSig));
    }

    /**
     * Checks that the constructor with an evaluator, input data and constant sigma fills sigmas with the constant.
     *
     * @throws FittingException if fitting fails.
     * @throws WrongSizeException if matrices cannot be created.
     * @throws MaxIterationsExceededException if probabilities cannot be computed.
     */
    @Test
    void constructor_whenEvaluatorAndConstantSigma_setsValuesAndConstantSigmas()
            throws FittingException, WrongSizeException, MaxIterationsExceededException {
        final var nPoints = randomPoints();
        final var evaluator = createEvaluator(nPoints);
        final var x = new Matrix(nPoints, 2);
        final var y = new Matrix(nPoints, NUM_VARIABLES);

        final var fitter = new LevenbergMarquardtMultiVariateFitter(evaluator, x, y, CONSTANT_SIGMA);

        assertFalse(fitter.isResultAvailable());
        assertTrue(fitter.isReady());
        assertSame(fitter.getX(), x);
        assertSame(fitter.getY(), y);
        assertNotNull(fitter.getSig());
        for (var i = 0; i < fitter.getSig().length; i++) {
            assertEquals(CONSTANT_SIGMA, fitter.getSig()[i], 0.0);
        }
        assertSame(fitter.getFunctionEvaluator(), evaluator);
        assertEvaluatorSizes(fitter, nPoints);
        assertStatistics(fitter, 0.0, nPoints, 0.0, 1.0);
        assertDefaultConfiguration(fitter);
    }

    /**
     * Checks that the constructor with an evaluator, input data and constant sigma throws when sizes differ.
     *
     * @throws WrongSizeException if matrices cannot be created.
     */
    @Test
    void constructor_whenEvaluatorAndConstantSigmaWithDifferentSizes_throwsIllegalArgumentException()
            throws WrongSizeException {
        final var nPoints = randomPoints();
        final var evaluator = createEvaluator(nPoints);
        final var x = new Matrix(nPoints, 2);
        final var y = new Matrix(nPoints, NUM_VARIABLES);
        final var shortX = new Matrix(nPoints - 1, 2);
        final var shortY = new Matrix(nPoints - 1, NUM_VARIABLES);

        assertThrows(IllegalArgumentException.class,
                () -> new LevenbergMarquardtMultiVariateFitter(evaluator, shortX, y, CONSTANT_SIGMA));
        assertThrows(IllegalArgumentException.class,
                () -> new LevenbergMarquardtMultiVariateFitter(evaluator, x, shortY, CONSTANT_SIGMA));
    }

    /**
     * Checks that a new fitter uses the default value for the number of consecutive iterations.
     */
    @Test
    void getNdone_whenDefault_returnsDefaultValue() {
        final var fitter = new LevenbergMarquardtMultiVariateFitter();

        assertEquals(LevenbergMarquardtMultiVariateFitter.DEFAULT_NDONE, fitter.getNdone());
    }

    /**
     * Checks that the number of consecutive iterations can be set.
     */
    @Test
    void setNdone_whenValidValue_updatesValue() {
        final var fitter = new LevenbergMarquardtMultiVariateFitter();

        fitter.setNdone(NEW_NDONE);

        assertEquals(NEW_NDONE, fitter.getNdone());
    }

    /**
     * Checks that an invalid number of consecutive iterations is rejected.
     */
    @Test
    void setNdone_whenInvalidValue_throwsIllegalArgumentException() {
        final var fitter = new LevenbergMarquardtMultiVariateFitter();

        assertThrows(IllegalArgumentException.class, () -> fitter.setNdone(INVALID_VALUE));
    }

    /**
     * Checks that a new fitter uses the default value for the maximum number of iterations.
     */
    @Test
    void getItmax_whenDefault_returnsDefaultValue() {
        final var fitter = new LevenbergMarquardtMultiVariateFitter();

        assertEquals(LevenbergMarquardtMultiVariateFitter.DEFAULT_ITMAX, fitter.getItmax());
    }

    /**
     * Checks that the maximum number of iterations can be set.
     */
    @Test
    void setItmax_whenValidValue_updatesValue() {
        final var fitter = new LevenbergMarquardtMultiVariateFitter();

        fitter.setItmax(NEW_ITMAX);

        assertEquals(NEW_ITMAX, fitter.getItmax());
    }

    /**
     * Checks that an invalid maximum number of iterations is rejected.
     */
    @Test
    void setItmax_whenInvalidValue_throwsIllegalArgumentException() {
        final var fitter = new LevenbergMarquardtMultiVariateFitter();

        assertThrows(IllegalArgumentException.class, () -> fitter.setItmax(INVALID_VALUE));
    }

    /**
     * Checks that a new fitter uses the default tolerance.
     */
    @Test
    void getTol_whenDefault_returnsDefaultValue() {
        final var fitter = new LevenbergMarquardtMultiVariateFitter();

        assertEquals(LevenbergMarquardtMultiVariateFitter.DEFAULT_TOL, fitter.getTol(), 0.0);
    }

    /**
     * Checks that the tolerance can be set.
     */
    @Test
    void setTol_whenValidValue_updatesValue() {
        final var fitter = new LevenbergMarquardtMultiVariateFitter();

        fitter.setTol(NEW_TOL);

        assertEquals(NEW_TOL, fitter.getTol(), 0.0);
    }

    /**
     * Checks that an invalid tolerance is rejected.
     */
    @Test
    void setTol_whenInvalidValue_throwsIllegalArgumentException() {
        final var fitter = new LevenbergMarquardtMultiVariateFitter();

        assertThrows(IllegalArgumentException.class, () -> fitter.setTol(INVALID_VALUE));
    }

    /**
     * Checks that a new fitter has no function evaluator nor parameters.
     */
    @Test
    void getFunctionEvaluator_whenDefault_returnsNull() {
        final var fitter = new LevenbergMarquardtMultiVariateFitter();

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
        final var fitter = new LevenbergMarquardtMultiVariateFitter();
        final var evaluator = createEvaluator(GAUSS_UNI_PARAMS);

        fitter.setFunctionEvaluator(evaluator);

        assertSame(fitter.getFunctionEvaluator(), evaluator);
        assertEvaluatorSizes(fitter, GAUSS_UNI_PARAMS);
    }

    /**
     * Checks that a new fitter has no input data.
     */
    @Test
    void getX_whenDefault_returnsNull() {
        final var fitter = new LevenbergMarquardtMultiVariateFitter();

        assertNull(fitter.getX());
        assertNull(fitter.getY());
        assertNull(fitter.getSig());
    }

    /**
     * Checks that input data can be set.
     *
     * @throws WrongSizeException if matrices cannot be created.
     */
    @Test
    void setInputData_whenValidData_updatesInputData() throws WrongSizeException {
        final var nPoints = randomPoints();
        final var fitter = new LevenbergMarquardtMultiVariateFitter();

        final var x = new Matrix(nPoints, 2);
        final var y = new Matrix(nPoints, NUM_VARIABLES);
        final var sig = new double[nPoints];

        fitter.setInputData(x, y, sig);

        assertSame(fitter.getX(), x);
        assertSame(fitter.getY(), y);
        assertSame(fitter.getSig(), sig);
    }

    /**
     * Checks that setting input data with different sizes throws.
     *
     * @throws WrongSizeException if matrices cannot be created.
     */
    @Test
    void setInputData_whenDifferentSizes_throwsIllegalArgumentException() throws WrongSizeException {
        final var nPoints = randomPoints();
        final var fitter = new LevenbergMarquardtMultiVariateFitter();

        final var x = new Matrix(nPoints, 2);
        final var y = new Matrix(nPoints, NUM_VARIABLES);
        final var sig = new double[nPoints];
        final var shortX = new Matrix(nPoints - 1, 2);
        final var shortY = new Matrix(nPoints - 1, NUM_VARIABLES);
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
        final var fitter = new LevenbergMarquardtMultiVariateFitter();

        assertNull(fitter.getX());
        assertNull(fitter.getY());
        assertNull(fitter.getSig());
    }

    /**
     * Checks that input data with a constant sigma can be set.
     *
     * @throws WrongSizeException if matrices cannot be created.
     */
    @Test
    void setInputData_whenConstantSigma_updatesInputDataAndConstantSigmas() throws WrongSizeException {
        final var nPoints = randomPoints();
        final var fitter = new LevenbergMarquardtMultiVariateFitter();

        final var x = new Matrix(nPoints, 2);
        final var y = new Matrix(nPoints, NUM_VARIABLES);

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
     *
     * @throws WrongSizeException if matrices cannot be created.
     */
    @Test
    void setInputData_whenConstantSigmaAndDifferentSizes_throwsIllegalArgumentException() throws WrongSizeException {
        final var nPoints = randomPoints();
        final var fitter = new LevenbergMarquardtMultiVariateFitter();

        final var x = new Matrix(nPoints, 2);
        final var y = new Matrix(nPoints, NUM_VARIABLES);
        final var shortX = new Matrix(nPoints - 1, 2);
        final var shortY = new Matrix(nPoints - 1, NUM_VARIABLES);

        assertThrows(IllegalArgumentException.class, () -> fitter.setInputData(shortX, y, CONSTANT_SIGMA));
        assertThrows(IllegalArgumentException.class, () -> fitter.setInputData(x, shortY, CONSTANT_SIGMA));
    }

    /**
     * Checks that a new fitter is not ready.
     */
    @Test
    void isReady_whenDefault_returnsFalse() {
        final var fitter = new LevenbergMarquardtMultiVariateFitter();

        assertFalse(fitter.isReady());
    }

    /**
     * Checks that a fitter with input data and without function evaluator is not ready.
     *
     * @throws WrongSizeException if matrices cannot be created.
     */
    @Test
    void isReady_whenOnlyInputData_returnsFalse() throws WrongSizeException {
        final var nPoints = randomPoints();
        final var fitter = new LevenbergMarquardtMultiVariateFitter();

        fitter.setInputData(new Matrix(nPoints, 2), new Matrix(nPoints, NUM_VARIABLES), new double[nPoints]);

        assertFalse(fitter.isReady());
    }

    /**
     * Checks that a fitter with input data and function evaluator is ready.
     *
     * @throws WrongSizeException if matrices cannot be created.
     * @throws FittingException if fitting fails.
     */
    @Test
    void isReady_whenInputDataAndEvaluator_returnsTrue() throws WrongSizeException, FittingException {
        final var nPoints = randomPoints();
        final var fitter = new LevenbergMarquardtMultiVariateFitter();

        fitter.setInputData(new Matrix(nPoints, 2), new Matrix(nPoints, NUM_VARIABLES), new double[nPoints]);
        fitter.setFunctionEvaluator(createEvaluator(GAUSS_UNI_PARAMS));

        assertTrue(fitter.isReady());
    }

    /**
     * Checks that covariance adjustment is enabled by default.
     */
    @Test
    void isCovarianceAdjusted_whenDefault_returnsTrue() {
        final var fitter = new LevenbergMarquardtMultiVariateFitter();

        assertTrue(fitter.isCovarianceAdjusted());
    }

    /**
     * Checks that covariance adjustment can be disabled.
     */
    @Test
    void setCovarianceAdjusted_whenFalse_disablesCovarianceAdjustment() {
        final var fitter = new LevenbergMarquardtMultiVariateFitter();

        fitter.setCovarianceAdjusted(false);

        assertFalse(fitter.isCovarianceAdjusted());
    }

    /**
     * Checks that parameters are estimated when fitting a unidimensional constant function.
     *
     * @throws WrongSizeException if it occurs.
     * @throws FittingException if it occurs.
     * @throws NotReadyException if it occurs.
     * @throws MaxIterationsExceededException if it occurs.
     */
    @Test
    void fit_whenUnidimensionalConstant_estimatesParameters()
            throws WrongSizeException, FittingException, NotReadyException, MaxIterationsExceededException {
        final var randomizer = new UniformRandomizer(new Random(SEED));

        final var npoints = randomizer.nextInt(MIN_POINTS, MAX_POINTS);
        final var constant = randomizer.nextDouble(MIN_CONSTANT, MAX_CONSTANT);

        final var sigma = randomizer.nextDouble(MIN_SIGMA_VALUE, MAX_SIGMA_VALUE);

        final var params = new double[CONSTANT_PARAMS];
        params[0] = constant;

        final var y = new Matrix(npoints, 1);
        final var x = new Matrix(npoints, 1);
        final var errorRandomizer = new GaussianRandomizer(new Random(SEED + 1), 0.0, sigma);
        double error;
        for (var i = 0; i < npoints; i++) {
            x.setElementAt(i, 0, randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE));
            var value = constant;
            error = errorRandomizer.nextDouble();
            value += error;
            y.setElementAt(i, 0, value);
        }

        final var evaluator = new LevenbergMarquardtMultiVariateFunctionEvaluator() {

            @Override
            public int getNumberOfDimensions() {
                return 1;
            }

            @Override
            public int getNumberOfVariables() {
                return 1;
            }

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
            public void evaluate(
                    final int i, final double[] point, final double[] result, final double[] params,
                    final Matrix jacobian) {
                final var constant = params[0];

                // derivative of evaluated function respect constant parameter
                jacobian.setElementAt(0, 0, 1.0);

                // evaluated function
                result[0] = constant;
            }
        };

        final var fitter = new LevenbergMarquardtMultiVariateFitter(evaluator, x, y, CONSTANT_SIGMA);
        fitter.setCovarianceAdjusted(false);

        // check default values
        assertNotNull(fitter.getA());
        assertNotNull(fitter.getCovar());
        assertEquals(0.0, fitter.getChisq(), 0.0);
        assertEquals(0.0, fitter.getReducedChisq(), 0.0);
        assertEquals(npoints - CONSTANT_PARAMS, fitter.getChisqDegreesOfFreedom());
        assertEquals(0.0, fitter.getP(), 0.0);
        assertEquals(1.0, fitter.getQ(), 0.0);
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
     * Checks that parameters are estimated when fitting a unidimensional line1 function.
     *
     * @throws WrongSizeException if it occurs.
     * @throws FittingException if it occurs.
     * @throws NotReadyException if it occurs.
     * @throws MaxIterationsExceededException if it occurs.
     */
    @Test
    void fit_whenUnidimensionalLine1_estimatesParameters()
            throws WrongSizeException, FittingException, NotReadyException, MaxIterationsExceededException {
        final var randomizer = new UniformRandomizer(new Random(SEED));

        final var npoints = randomizer.nextInt(MIN_POINTS, MAX_POINTS);
        final var a = randomizer.nextDouble(MIN_LINE1_A, MAX_LINE1_A);

        final var sigma = randomizer.nextDouble(MIN_SIGMA_VALUE, MAX_SIGMA_VALUE);

        final var params = new double[LINE1_PARAMS];
        params[0] = a;

        final var y = new Matrix(npoints, 1);
        final var x = new Matrix(npoints, 1);
        final var errorRandomizer = new GaussianRandomizer(new Random(SEED + 1), 0.0, sigma);
        for (var i = 0; i < npoints; i++) {
            final var xi = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
            x.setElementAt(i, 0, xi);
            var value = a * xi;
            final var error = errorRandomizer.nextDouble();
            value += error;
            y.setElementAt(i, 0, value);
        }

        final var evaluator = new LevenbergMarquardtMultiVariateFunctionEvaluator() {

            @Override
            public int getNumberOfDimensions() {
                return 1;
            }

            @Override
            public int getNumberOfVariables() {
                return 1;
            }

            @Override
            public double[] createInitialParametersArray() {
                final var initParams = new double[LINE1_PARAMS];
                for (int i = 0; i < LINE1_PARAMS; i++) {
                    final var error = errorRandomizer.nextDouble();
                    initParams[i] = params[i] + error;
                }
                return initParams;
            }

            @Override
            public void evaluate(
                    final int i, final double[] point, final double[] result, final double[] params,
                    final Matrix jacobian) {
                final var a = params[0];

                // derivative of evaluated function respect constant parameter
                jacobian.setElementAt(0, 0, a);

                // evaluated function
                result[0] = a * point[0];
            }
        };

        final var fitter = new LevenbergMarquardtMultiVariateFitter(evaluator, x, y, CONSTANT_SIGMA);
        fitter.setCovarianceAdjusted(false);

        // check default values
        assertNotNull(fitter.getA());
        assertNotNull(fitter.getCovar());
        assertEquals(0.0, fitter.getChisq(), 0.0);
        assertEquals(0.0, fitter.getReducedChisq(), 0.0);
        assertEquals(npoints - LINE1_PARAMS, fitter.getChisqDegreesOfFreedom());
        assertEquals(0.0, fitter.getP(), 0.0);
        assertEquals(1.0, fitter.getQ(), 0.0);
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
     * Checks that parameters are estimated when fitting a unidimensional line2 function.
     *
     * @throws WrongSizeException if it occurs.
     * @throws FittingException if it occurs.
     * @throws NotReadyException if it occurs.
     * @throws MaxIterationsExceededException if it occurs.
     */
    @Test
    void fit_whenUnidimensionalLine2_estimatesParameters()
            throws WrongSizeException, FittingException, NotReadyException, MaxIterationsExceededException {
        final var randomizer = new UniformRandomizer(new Random(SEED));

        final var npoints = randomizer.nextInt(MIN_POINTS, MAX_POINTS);
        final var a = randomizer.nextDouble(MIN_LINE2_A, MAX_LINE2_A);
        final var b = randomizer.nextDouble(MIN_LINE2_B, MAX_LINE2_B);

        final var sigma = randomizer.nextDouble(MIN_SIGMA_VALUE, MAX_SIGMA_VALUE);

        final var params = new double[LINE2_PARAMS];
        params[0] = a;
        params[1] = b;

        final var y = new Matrix(npoints, 1);
        final var x = new Matrix(npoints, 1);
        final var errorRandomizer = new GaussianRandomizer(new Random(SEED + 1), 0.0, sigma);
        for (var i = 0; i < npoints; i++) {
            final var xi = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
            x.setElementAt(i, 0, xi);
            var value = a * xi + b;
            final var error = errorRandomizer.nextDouble();
            value += error;
            y.setElementAt(i, 0, value);
        }

        final var evaluator = new LevenbergMarquardtMultiVariateFunctionEvaluator() {

            @Override
            public int getNumberOfDimensions() {
                return 1;
            }

            @Override
            public int getNumberOfVariables() {
                return 1;
            }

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
            public void evaluate(
                    final int i, final double[] point, final double[] result, final double[] params,
                    final Matrix jacobian) {
                final var a = params[0];
                final var b = params[1];

                // derivatives of function f(x) respect parameters a and b
                jacobian.setElementAt(0, 0, point[0]);
                jacobian.setElementAt(0, 1, 1.0);

                // evaluated function f(x) = a * x + b
                result[0] = a * point[0] + b;
            }
        };

        final var fitter = new LevenbergMarquardtMultiVariateFitter(evaluator, x, y, CONSTANT_SIGMA);
        fitter.setCovarianceAdjusted(false);

        // check default values
        assertNotNull(fitter.getA());
        assertNotNull(fitter.getCovar());
        assertEquals(0.0, fitter.getChisq(), 0.0);
        assertEquals(0.0, fitter.getReducedChisq(), 0.0);
        assertEquals(npoints - LINE2_PARAMS, fitter.getChisqDegreesOfFreedom());
        assertEquals(0.0, fitter.getP(), 0.0);
        assertEquals(1.0, fitter.getQ(), 0.0);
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
     * Checks that parameters are estimated when fitting a unidimensional sine function.
     *
     * @throws FittingException if it occurs.
     * @throws NotReadyException if it occurs.
     * @throws WrongSizeException if it occurs.
     * @throws MaxIterationsExceededException if it occurs.
     */
    @Test
    void fit_whenUnidimensionalSine_estimatesParameters()
            throws FittingException, NotReadyException, WrongSizeException, MaxIterationsExceededException {
        final var randomizer = new UniformRandomizer(new Random(SEED));

        final var npoints = randomizer.nextInt(MIN_POINTS, MAX_POINTS);
        final var amplitude = randomizer.nextDouble(MIN_SINE_AMPLITUDE, MAX_SINE_AMPLITUDE);
        final var freq = randomizer.nextDouble(MIN_SINE_FREQ, MAX_SINE_FREQ);
        final var phase = randomizer.nextDouble(MIN_SINE_PHASE, MAX_SINE_PHASE);

        final var sigma = randomizer.nextDouble(MIN_SIGMA_VALUE, MAX_SIGMA_VALUE);

        final var params = new double[SINE_UNI_PARAMS];
        params[0] = amplitude;
        params[1] = freq;
        params[2] = phase;

        final var y = new Matrix(npoints, 1);
        final var x = new Matrix(npoints, 1);
        final var errorRandomizer = new GaussianRandomizer(new Random(SEED + 1), 0.0, sigma);
        for (int i = 0; i < npoints; i++) {
            x.setElementAt(i, 0, randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE));
            var value = amplitude * Math.sin(freq * x.getElementAt(i, 0) + phase);
            final var error = errorRandomizer.nextDouble();
            value += error;
            y.setElementAt(i, 0, value);
        }

        final var evaluator = new LevenbergMarquardtMultiVariateFunctionEvaluator() {

            @Override
            public int getNumberOfDimensions() {
                return 1;
            }

            @Override
            public int getNumberOfVariables() {
                return 1;
            }

            @Override
            public double[] createInitialParametersArray() {
                final var initParams = new double[SINE_UNI_PARAMS];
                for (var i = 0; i < SINE_UNI_PARAMS; i++) {
                    final var error = errorRandomizer.nextDouble();
                    initParams[i] = params[i] + error;
                }
                return initParams;
            }

            @Override
            public void evaluate(
                    final int i, final double[] point, final double[] result, final double[] params,
                    final Matrix jacobian) {
                final var amplitude = params[0];
                final var freq = params[1];
                final var phase = params[2];
                final var y = amplitude * Math.sin(freq * point[0] + phase);

                // derivative respect amplitude
                jacobian.setElementAt(0, 0, Math.sin(freq * point[0] + phase));
                jacobian.setElementAt(0, 1,
                        amplitude * Math.cos(freq * point[0] + phase) * point[0]);
                jacobian.setElementAt(0, 2, amplitude * Math.cos(freq * point[0] + phase));

                result[0] = y;
            }
        };

        final var fitter = new LevenbergMarquardtMultiVariateFitter(evaluator, x, y, CONSTANT_SIGMA);
        fitter.setCovarianceAdjusted(false);

        // check default values
        assertNotNull(fitter.getA());
        assertNotNull(fitter.getCovar());
        assertEquals(0.0, fitter.getChisq(), 0.0);
        assertEquals(0.0, fitter.getReducedChisq(), 0.0);
        assertEquals(npoints - SINE_UNI_PARAMS, fitter.getChisqDegreesOfFreedom());
        assertEquals(0.0, fitter.getP(), 0.0);
        assertEquals(1.0, fitter.getQ(), 0.0);
        assertFalse(fitter.isResultAvailable());
        assertTrue(fitter.isReady());

        // fit
        fitter.fit();

        // check correctness
        assertTrue(fitter.isResultAvailable());
        assertNotNull(fitter.getA());
        assertEquals(SINE_UNI_PARAMS, fitter.getA().length);
        for (var i = 0; i < SINE_UNI_PARAMS; i++) {
            assertEquals(fitter.getA()[i], params[i], ABSOLUTE_ERROR);
        }
        assertNotNull(fitter.getCovar());
        assertTrue(fitter.getChisq() > 0);

        final var chiSqrDegreesOfFreedom = npoints - SINE_UNI_PARAMS;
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
     * Checks that parameters are estimated when fitting a unidimensional gaussian function.
     *
     * @throws FittingException if it occurs.
     * @throws NotReadyException if it occurs.
     * @throws WrongSizeException if it occurs.
     * @throws MaxIterationsExceededException if it occurs.
     */
    @Test
    void fit_whenUnidimensionalGaussian_estimatesParameters()
            throws FittingException, NotReadyException, WrongSizeException, MaxIterationsExceededException {

        var numValid = 0;
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var errorRandom = new Random(SEED + 1);
        for (var t = 0; t < TIMES; t++) {
            final var npoints = randomizer.nextInt(MIN_POINTS, MAX_POINTS);
            final var numgaussians = randomizer.nextInt(MIN_GAUSSIANS, MAX_GAUSSIANS);
            final var numParams = numgaussians * GAUSS_UNI_PARAMS;

            final var sigma = randomizer.nextDouble(MIN_SIGMA_VALUE, MAX_SIGMA_VALUE);

            final var params = new double[numParams];
            for (var i = 0; i < numParams; i++) {
                params[i] = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
            }

            final var y = new Matrix(npoints, 1);
            final var x = new Matrix(npoints, 1);
            final var errorRandomizer = new GaussianRandomizer(errorRandom, 0.0, sigma);
            for (var i = 0; i < npoints; i++) {
                x.setElementAt(i, 0, randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE));
                var value = 0.0;
                for (var k = 0; k < numgaussians; k++) {
                    final var b = params[k * GAUSS_UNI_PARAMS];
                    final var e = params[k * GAUSS_UNI_PARAMS + 1];
                    final var g = params[k * GAUSS_UNI_PARAMS + 2];
                    value += b * Math.exp(-Math.pow((x.getElementAt(i, 0) - e) / g, 2.0));
                }
                final var error = errorRandomizer.nextDouble();
                value += error;
                y.setElementAt(i, 0, value);
            }

            final var evaluator = new LevenbergMarquardtMultiVariateFunctionEvaluator() {

                @Override
                public int getNumberOfDimensions() {
                    return 1;
                }

                @Override
                public int getNumberOfVariables() {
                    return 1;
                }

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
                public void evaluate(
                        final int pos, final double[] point, final double[] result, final double[] params,
                        final Matrix jacobian) {
                    int i;
                    final var na = params.length;
                    double fac;
                    double ex;
                    double arg;
                    var y = 0.0;
                    for (i = 0; i < na - 1; i += PARAMS_PER_TERM) {
                        arg = (point[0] - params[i + 1]) / params[i + 2];
                        ex = Math.exp(-Math.pow(arg, 2.0));
                        fac = params[i] * ex * 2. * arg;
                        y += params[i] * ex;
                        jacobian.setElementAt(0, i, ex);
                        jacobian.setElementAt(0, i + 1, fac / params[i + 2]);
                        jacobian.setElementAt(0, i + 2, fac * arg / params[i + 2]);
                    }

                    result[0] = y;
                }
            };

            final var fitter = new LevenbergMarquardtMultiVariateFitter(evaluator, x, y, CONSTANT_SIGMA);
            fitter.setCovarianceAdjusted(false);

            // check default values
            assertNotNull(fitter.getA());
            assertNotNull(fitter.getCovar());
            assertEquals(0.0, fitter.getChisq(), 0.0);
            assertEquals(0.0, fitter.getReducedChisq(), 0.0);
            assertEquals(npoints - numParams, fitter.getChisqDegreesOfFreedom());
            assertEquals(0.0, fitter.getP(), 0.0);
            assertEquals(1.0, fitter.getQ(), 0.0);
            assertFalse(fitter.isResultAvailable());
            assertTrue(fitter.isReady());

            // fit
            fitter.fit();

            // check correctness
            assertTrue(fitter.isResultAvailable());
            assertNotNull(fitter.getA());
            assertEquals(numParams, fitter.getA().length);
            var failed = false;
            for (var i = 0; i < numParams; i++) {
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

            numValid++;
            break;
        }

        assertTrue(numValid > 0);
    }

    /**
     * Checks that parameters are estimated when fitting a unidimensional sine with hold and free function.
     *
     * @throws FittingException if it occurs.
     * @throws NotReadyException if it occurs.
     * @throws WrongSizeException if it occurs.
     * @throws MaxIterationsExceededException if it occurs.
     */
    @Test
    void fit_whenUnidimensionalSineWithHoldAndFree_estimatesParameters()
            throws FittingException, NotReadyException, WrongSizeException, MaxIterationsExceededException {
        final var randomizer = new UniformRandomizer(new Random(SEED));

        final var npoints = randomizer.nextInt(MIN_POINTS, MAX_POINTS);
        final var amplitude = randomizer.nextDouble(MIN_SINE_AMPLITUDE, MAX_SINE_AMPLITUDE);
        final var freq = randomizer.nextDouble(MIN_SINE_FREQ, MAX_SINE_FREQ);
        final var phase = randomizer.nextDouble(MIN_SINE_PHASE, MAX_SINE_PHASE);

        final var sigma = randomizer.nextDouble(MIN_SIGMA_VALUE, MAX_SIGMA_VALUE);

        final var params = new double[SINE_UNI_PARAMS];
        params[0] = amplitude;
        params[1] = freq;
        params[2] = phase;

        final var y = new Matrix(npoints, 1);
        final var x = new Matrix(npoints, 1);
        final var errorRandomizer = new GaussianRandomizer(new Random(SEED + 1), 0.0, sigma);
        for (var i = 0; i < npoints; i++) {
            x.setElementAt(i, 0, randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE));
            var value = amplitude * Math.sin(freq * x.getElementAt(i, 0) + phase);
            final var error = errorRandomizer.nextDouble();
            value += error;
            y.setElementAt(i, 0, value);
        }

        final var evaluator = new LevenbergMarquardtMultiVariateFunctionEvaluator() {

            @Override
            public int getNumberOfDimensions() {
                return 1;
            }

            @Override
            public int getNumberOfVariables() {
                return 1;
            }

            @Override
            public double[] createInitialParametersArray() {
                final var initParams = new double[SINE_UNI_PARAMS];
                for (var i = 0; i < SINE_UNI_PARAMS; i++) {
                    final var error = errorRandomizer.nextDouble();
                    initParams[i] = params[i] + error;
                }
                return initParams;
            }

            @Override
            public void evaluate(
                    final int i, final double[] point, final double[] result, final double[] params,
                    final Matrix jacobian) {
                final var amplitude = params[0];
                final var freq = params[1];
                final var phase = params[2];
                final var y = amplitude * Math.sin(freq * point[0] + phase);

                // derivative respect amplitude
                jacobian.setElementAt(0, 0, Math.sin(freq * point[0] + phase));
                jacobian.setElementAt(0, 1, amplitude * Math.cos(
                        freq * point[0] + phase) * point[0]);
                jacobian.setElementAt(0, 2, amplitude * Math.cos(freq * point[0] + phase));

                result[0] = y;
            }
        };

        final var fitter = new LevenbergMarquardtMultiVariateFitter(evaluator, x, y, CONSTANT_SIGMA);
        fitter.setCovarianceAdjusted(false);

        // check default values
        assertNotNull(fitter.getA());
        assertNotNull(fitter.getCovar());
        assertEquals(0.0, fitter.getChisq(), 0.0);
        assertEquals(0.0, fitter.getReducedChisq(), 0.0);
        assertEquals(npoints - SINE_UNI_PARAMS, fitter.getChisqDegreesOfFreedom());
        assertEquals(0.0, fitter.getP(), 0.0);
        assertEquals(1.0, fitter.getQ(), 0.0);
        assertFalse(fitter.isResultAvailable());
        assertTrue(fitter.isReady());

        // hold first parameter
        fitter.hold(0, params[0]);

        // fit
        fitter.fit();

        // check correctness
        assertTrue(fitter.isResultAvailable());
        assertNotNull(fitter.getA());
        assertEquals(SINE_UNI_PARAMS, fitter.getA().length);
        // first parameter is hold and matches exactly
        assertEquals(fitter.getA()[0], params[0], 0.0);
        for (var i = 0; i < SINE_UNI_PARAMS; i++) {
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
        assertEquals(SINE_UNI_PARAMS, fitter.getA().length);
        for (var i = 0; i < SINE_UNI_PARAMS; i++) {
            assertEquals(fitter.getA()[i], params[i], ABSOLUTE_ERROR);
        }
        assertNotNull(fitter.getCovar());
        assertTrue(fitter.getChisq() > 0);

        final var chiSqrDegreesOfFreedom = npoints - SINE_UNI_PARAMS;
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
     * Checks that parameters are estimated when fitting a unidimensional gaussian with jacobian estimator function.
     *
     * @throws FittingException if it occurs.
     * @throws NotReadyException if it occurs.
     * @throws WrongSizeException if it occurs.
     * @throws MaxIterationsExceededException if it occurs.
     */
    @Test
    void fit_whenUnidimensionalGaussianWithJacobianEstimator_estimatesParameters()
            throws FittingException, NotReadyException, WrongSizeException, MaxIterationsExceededException {

        var numValid = 0;
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var errorRandom = new Random(SEED + 1);
        for (var t = 0; t < TIMES; t++) {
            final var npoints = randomizer.nextInt(MIN_POINTS, MAX_POINTS);
            final var numgaussians = randomizer.nextInt(MIN_GAUSSIANS, MAX_GAUSSIANS);
            final var numParams = numgaussians * GAUSS_UNI_PARAMS;

            final var sigma = randomizer.nextDouble(MIN_SIGMA_VALUE, MAX_SIGMA_VALUE);

            final var params = new double[numParams];
            for (var i = 0; i < numParams; i++) {
                params[i] = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
            }

            final var y = new Matrix(npoints, 1);
            final var x = new Matrix(npoints, 1);
            final var errorRandomizer = new GaussianRandomizer(errorRandom, 0.0, sigma);
            for (int i = 0; i < npoints; i++) {
                x.setElementAt(i, 0, randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE));
                var value = 0.0;
                for (var k = 0; k < numgaussians; k++) {
                    final var b = params[k * GAUSS_UNI_PARAMS];
                    final var e = params[k * GAUSS_UNI_PARAMS + 1];
                    final var g = params[k * GAUSS_UNI_PARAMS + 2];
                    value += b * Math.exp(-Math.pow((x.getElementAt(i, 0) - e) / g, 2.0));
                }
                final var error = errorRandomizer.nextDouble();
                value += error;
                y.setElementAt(i, 0, value);
            }

            final var evaluator = new LevenbergMarquardtMultiVariateFunctionEvaluator() {

                private double[] point;

                private final JacobianEstimator jacobianEstimator =
                        new JacobianEstimator(new MultiVariateFunctionEvaluatorListener() {

                            @Override
                            public void evaluate(final double[] params, final double[] result) {
                                evaluateParams(point, params, result);
                            }

                            @Override
                            public int getNumberOfVariables() {
                                return 1;
                            }
                        });

                @Override
                public int getNumberOfDimensions() {
                    return 1;
                }

                @Override
                public int getNumberOfVariables() {
                    return 1;
                }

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
                public void evaluate(
                        final int i, final double[] point, final double[] result, final double[] params,
                        final Matrix jacobian) throws EvaluationException {
                    this.point = point;
                    evaluateParams(point, params, result);
                    jacobianEstimator.jacobian(params, jacobian);
                }

                void evaluateParams(final double[] point, final double[] params, final double[] result) {
                    int i;
                    final var na = params.length;
                    double ex;
                    double arg;
                    var y = 0.0;
                    for (i = 0; i < na - 1; i += PARAMS_PER_TERM) {
                        arg = (point[0] - params[i + 1]) / params[i + 2];
                        ex = Math.exp(-Math.pow(arg, 2.0));
                        y += params[i] * ex;
                    }

                    result[0] = y;
                }
            };

            final var fitter = new LevenbergMarquardtMultiVariateFitter(evaluator, x, y, CONSTANT_SIGMA);

            // check default values
            assertNotNull(fitter.getA());
            assertNotNull(fitter.getCovar());
            assertEquals(0.0, fitter.getChisq(), 0.0);
            assertEquals(0.0, fitter.getReducedChisq(), 0.0);
            assertEquals(npoints - numParams, fitter.getChisqDegreesOfFreedom());
            assertEquals(0.0, fitter.getP(), 0.0);
            assertEquals(1.0, fitter.getQ(), 0.0);
            assertFalse(fitter.isResultAvailable());
            assertTrue(fitter.isReady());

            // fit
            fitter.fit();

            // check correctness
            assertTrue(fitter.isResultAvailable());
            assertNotNull(fitter.getA());
            assertEquals(fitter.getA().length, numParams);
            var allValid = true;
            for (var i = 0; i < numParams; i++) {
                if (Math.abs(fitter.getA()[i] - params[i]) > ABSOLUTE_ERROR) {
                    allValid = false;
                    break;
                }
                assertEquals(fitter.getA()[i], params[i], 10 * ABSOLUTE_ERROR);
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

            if (allValid) {
                numValid++;
                break;
            }
        }

        assertTrue(numValid > 0);
    }

    /**
     * Checks that parameters are estimated when fitting a unidimensional sine with jacobian estimator function.
     *
     * @throws FittingException if it occurs.
     * @throws NotReadyException if it occurs.
     * @throws WrongSizeException if it occurs.
     * @throws MaxIterationsExceededException if it occurs.
     */
    @Test
    void fit_whenUnidimensionalSineWithJacobianEstimator_estimatesParameters()
            throws FittingException, NotReadyException, WrongSizeException, MaxIterationsExceededException {
        final var randomizer = new UniformRandomizer(new Random(SEED));

        final var npoints = randomizer.nextInt(MIN_POINTS, MAX_POINTS);
        final var amplitude = randomizer.nextDouble(MIN_SINE_AMPLITUDE, MAX_SINE_AMPLITUDE);
        final var freq = randomizer.nextDouble(MIN_SINE_FREQ, MAX_SINE_FREQ);
        final var phase = randomizer.nextDouble(MIN_SINE_PHASE, MAX_SINE_PHASE);

        final var sigma = randomizer.nextDouble(MIN_SIGMA_VALUE, MAX_SIGMA_VALUE);

        final var params = new double[SINE_UNI_PARAMS];
        params[0] = amplitude;
        params[1] = freq;
        params[2] = phase;

        final var y = new Matrix(npoints, 1);
        final var x = new Matrix(npoints, 1);
        final var errorRandomizer = new GaussianRandomizer(new Random(SEED + 1), 0.0, sigma);
        for (var i = 0; i < npoints; i++) {
            x.setElementAt(i, 0, randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE));
            var value = amplitude * Math.sin(freq * x.getElementAt(i, 0) + phase);
            final var error = errorRandomizer.nextDouble();
            value += error;
            y.setElementAt(i, 0, value);
        }

        final var evaluator = new LevenbergMarquardtMultiVariateFunctionEvaluator() {

            private double[] point;

            private final JacobianEstimator jacobianEstimator =
                    new JacobianEstimator(new MultiVariateFunctionEvaluatorListener() {

                        @Override
                        public void evaluate(final double[] params, final double[] result) {
                            evaluateParams(point, params, result);
                        }

                        @Override
                        public int getNumberOfVariables() {
                            return 1;
                        }
                    });

            @Override
            public int getNumberOfDimensions() {
                return 1;
            }

            @Override
            public int getNumberOfVariables() {
                return 1;
            }

            @Override
            public double[] createInitialParametersArray() {
                final var initParams = new double[SINE_UNI_PARAMS];
                for (var i = 0; i < SINE_UNI_PARAMS; i++) {
                    final var error = errorRandomizer.nextDouble();
                    initParams[i] = params[i] + error;
                }
                return initParams;
            }

            @Override
            public void evaluate(
                    final int i, final double[] point, final double[] result, final double[] params,
                    final Matrix jacobian) throws EvaluationException {
                this.point = point;
                evaluateParams(point, params, result);
                jacobianEstimator.jacobian(params, jacobian);
            }

            void evaluateParams(
                    final double[] point, final double[] params, final double[] result) {
                final var amplitude = params[0];
                final var freq = params[1];
                final var phase = params[2];
                result[0] = amplitude * Math.sin(freq * point[0] + phase);
            }
        };

        final var fitter = new LevenbergMarquardtMultiVariateFitter(evaluator, x, y, CONSTANT_SIGMA);

        // check default values
        assertNotNull(fitter.getA());
        assertNotNull(fitter.getCovar());
        assertEquals(0.0, fitter.getChisq(), 0.0);
        assertEquals(0.0, fitter.getReducedChisq(), 0.0);
        assertEquals(npoints - SINE_UNI_PARAMS, fitter.getChisqDegreesOfFreedom());
        assertEquals(0.0, fitter.getP(), 0.0);
        assertEquals(1.0, fitter.getQ(), 0.0);
        assertFalse(fitter.isResultAvailable());
        assertTrue(fitter.isReady());

        // fit
        fitter.fit();

        //check correctness
        assertTrue(fitter.isResultAvailable());
        assertNotNull(fitter.getA());
        assertEquals(SINE_UNI_PARAMS, fitter.getA().length);
        for (var i = 0; i < SINE_UNI_PARAMS; i++) {
            assertEquals(fitter.getA()[i], params[i], ABSOLUTE_ERROR);
        }
        assertNotNull(fitter.getCovar());
        assertTrue(fitter.getChisq() > 0);

        final var chiSqrDegreesOfFreedom = npoints - SINE_UNI_PARAMS;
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
     * Checks that parameters are estimated when fitting a multidimensional sine function.
     *
     * @throws FittingException if it occurs.
     * @throws NotReadyException if it occurs.
     * @throws WrongSizeException if it occurs.
     * @throws MaxIterationsExceededException if it occurs.
     */
    @Test
    void fit_whenMultidimensionalSine_estimatesParameters()
            throws FittingException, NotReadyException, WrongSizeException, MaxIterationsExceededException {
        final var randomizer = new UniformRandomizer(new Random(SEED));

        final var npoints = randomizer.nextInt(MIN_POINTS, MAX_POINTS);
        final var amplitude = randomizer.nextDouble(MIN_SINE_AMPLITUDE, MAX_SINE_AMPLITUDE);
        final var freqx = randomizer.nextDouble(MIN_SINE_FREQ, MAX_SINE_FREQ);
        final var freqy = randomizer.nextDouble(MIN_SINE_FREQ, MAX_SINE_FREQ);
        final var phasex = randomizer.nextDouble(MIN_SINE_PHASE, MAX_SINE_PHASE);
        final var phasey = randomizer.nextDouble(MIN_SINE_PHASE, MAX_SINE_PHASE);

        final var sigma = randomizer.nextDouble(MIN_SIGMA_VALUE, MAX_SIGMA_VALUE);

        final var params = new double[SINE_MULTI_PARAMS];
        params[0] = amplitude;
        params[1] = freqx;
        params[2] = freqy;
        params[3] = phasex;
        params[4] = phasey;

        final var y = new Matrix(npoints, 1);
        final var x = new Matrix(npoints, 2);
        final var errorRandomizer = new GaussianRandomizer(new Random(SEED + 1), 0.0, sigma);
        for (var i = 0; i < npoints; i++) {
            x.setElementAt(i, 0, randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE));
            x.setElementAt(i, 1, randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE));

            var value = amplitude * Math.sin(freqx * x.getElementAt(i, 0) + phasex) *
                    Math.sin(freqy * x.getElementAt(i, 1) + phasey);
            final var error = errorRandomizer.nextDouble();
            value += error;
            y.setElementAt(i, 0, value);
        }

        final var evaluator = new LevenbergMarquardtMultiVariateFunctionEvaluator() {

            private double[] point;

            private final JacobianEstimator jacobianEstimator =
                    new JacobianEstimator(new MultiVariateFunctionEvaluatorListener() {

                        @Override
                        public void evaluate(final double[] params, final double[] result) {
                            evaluateParams(point, params, result);
                        }

                        @Override
                        public int getNumberOfVariables() {
                            return 1;
                        }
                    });

            @Override
            public int getNumberOfDimensions() {
                return 2;
            }

            @Override
            public int getNumberOfVariables() {
                return 1;
            }

            @Override
            public double[] createInitialParametersArray() {
                final var initParams = new double[SINE_MULTI_PARAMS];
                for (var i = 0; i < SINE_MULTI_PARAMS; i++) {
                    final var error = errorRandomizer.nextDouble();
                    initParams[i] = params[i] + error;
                }
                return initParams;
            }

            @Override
            public void evaluate(
                    final int i, final double[] point, final double[] result, final double[] params,
                    final Matrix jacobian) throws EvaluationException {
                this.point = point;
                evaluateParams(point, params, result);
                jacobianEstimator.jacobian(params, jacobian);
            }

            void evaluateParams(final double[] point, final double[] params, final double[] result) {
                final var amplitude = params[0];
                final var freqx = params[1];
                final var freqy = params[2];
                final var phasex = params[3];
                final var phasey = params[4];

                final var value = amplitude * Math.sin(freqx * point[0] + phasex) * Math.sin(freqy * point[1] + phasey);

                result[0] = value;
            }
        };

        final var fitter = new LevenbergMarquardtMultiVariateFitter(evaluator, x, y, CONSTANT_SIGMA);
        fitter.setCovarianceAdjusted(false);

        // check default values
        assertNotNull(fitter.getA());
        assertNotNull(fitter.getCovar());
        assertEquals(0.0, fitter.getChisq(), 0.0);
        assertEquals(0.0, fitter.getReducedChisq(), 0.0);
        assertEquals(npoints - SINE_MULTI_PARAMS, fitter.getChisqDegreesOfFreedom());
        assertEquals(0.0, fitter.getP(), 0.0);
        assertEquals(1.0, fitter.getQ(), 0.0);
        assertFalse(fitter.isResultAvailable());
        assertTrue(fitter.isReady());

        // fit
        fitter.fit();

        // check correctness
        assertTrue(fitter.isResultAvailable());
        assertNotNull(fitter.getA());
        assertEquals(SINE_MULTI_PARAMS, fitter.getA().length);
        for (var i = 0; i < SINE_MULTI_PARAMS; i++) {
            assertEquals(fitter.getA()[i], params[i], ABSOLUTE_ERROR);
        }
        assertNotNull(fitter.getCovar());
        assertTrue(fitter.getChisq() > 0);

        final var chiSqrDegreesOfFreedom = npoints - SINE_MULTI_PARAMS;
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
     * Checks that parameters are estimated when fitting a multidimensional gaussian function.
     *
     * @throws FittingException if it occurs.
     * @throws NotReadyException if it occurs.
     * @throws WrongSizeException if it occurs.
     * @throws MaxIterationsExceededException if it occurs.
     */
    @Test
    void fit_whenMultidimensionalGaussian_estimatesParameters()
            throws FittingException, NotReadyException, WrongSizeException, MaxIterationsExceededException {
        var numValid = 0;
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var errorRandom = new Random(SEED + 1);
        for (var t = 0; t < TIMES; t++) {
            final var npoints = randomizer.nextInt(MIN_POINTS * 100, MAX_POINTS * 100);
            final var numgaussians = randomizer.nextInt(MIN_GAUSSIANS, MAX_GAUSSIANS);
            final var numParams = numgaussians * GAUSS_MULTI_PARAMS;

            final var sigma = randomizer.nextDouble(MIN_SIGMA_VALUE, MAX_SIGMA_VALUE);

            final var params = new double[numParams];
            for (var i = 0; i < numParams; i++) {
                params[i] = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
            }

            final var y = new Matrix(npoints, 1);
            final var x = new Matrix(npoints, 2);
            final var errorRandomizer = new GaussianRandomizer(errorRandom, 0.0, sigma);
            for (var i = 0; i < npoints; i++) {
                x.setElementAt(i, 0, randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE));
                x.setElementAt(i, 1, randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE));
                var value = 0.0;
                for (var k = 0; k < numgaussians; k++) {
                    final var b = params[k * GAUSS_MULTI_PARAMS];
                    final var ex = params[k * GAUSS_MULTI_PARAMS + 1];
                    final var ey = params[k * GAUSS_MULTI_PARAMS + 2];
                    final var gx = params[k * GAUSS_MULTI_PARAMS + 3];
                    final var gy = params[k * GAUSS_MULTI_PARAMS + 4];
                    value += b * Math.exp(-(Math.pow(x.getElementAt(i, 0) - ex, 2.0) +
                            Math.pow(x.getElementAt(i, 1) - ey, 2.0)) / Math.pow(gx * gy, 2.0));
                }
                final var error = errorRandomizer.nextDouble();
                value += error;
                y.setElementAt(i, 0, value);
            }

            final var evaluator = new LevenbergMarquardtMultiVariateFunctionEvaluator() {

                private double[] point;

                private final JacobianEstimator jacobianEstimator =
                        new JacobianEstimator(new MultiVariateFunctionEvaluatorListener() {

                            @Override
                            public void evaluate(final double[] params, final double[] result) {
                                evaluateParams(point, params, result);
                            }

                            @Override
                            public int getNumberOfVariables() {
                                return 1;
                            }
                        });

                @Override
                public int getNumberOfDimensions() {
                    return NUM_DIMENSIONS;
                }

                @Override
                public int getNumberOfVariables() {
                    return 1;
                }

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
                public void evaluate(
                        final int i, final double[] point, final double[] result, final double[] params,
                        final Matrix jacobian) throws EvaluationException {
                    this.point = point;
                    evaluateParams(point, params, result);
                    jacobianEstimator.jacobian(params, jacobian);
                }

                void evaluateParams(final double[] point, final double[] params, final double[] result) {
                    var y = 0.0;
                    for (var k = 0; k < numgaussians; k++) {
                        final var b = params[k * GAUSS_MULTI_PARAMS];
                        final var ex = params[k * GAUSS_MULTI_PARAMS + 1];
                        final var ey = params[k * GAUSS_MULTI_PARAMS + 2];
                        final var gx = params[k * GAUSS_MULTI_PARAMS + 3];
                        final var gy = params[k * GAUSS_MULTI_PARAMS + 4];
                        y += b * Math.exp(-(Math.pow(point[0] - ex, 2.0) +
                                Math.pow(point[1] - ey, 2.0)) / Math.pow(gx * gy, 2.0));
                    }

                    result[0] = y;
                }
            };

            final var fitter = new LevenbergMarquardtMultiVariateFitter(evaluator, x, y, CONSTANT_SIGMA);

            // check default values
            assertNotNull(fitter.getA());
            assertNotNull(fitter.getCovar());
            assertEquals(0.0, fitter.getChisq(), 0.0);
            assertEquals(0.0, fitter.getReducedChisq(), 0.0);
            assertEquals(npoints - numParams, fitter.getChisqDegreesOfFreedom());
            assertEquals(0.0, fitter.getP(), 0.0);
            assertEquals(1.0, fitter.getQ(), 0.0);
            assertFalse(fitter.isResultAvailable());
            assertTrue(fitter.isReady());

            // fit
            try {
                fitter.fit();
            } catch (final FittingException fittingException) {
                continue;
            }

            // check correctness
            assertTrue(fitter.isResultAvailable());
            assertNotNull(fitter.getA());
            assertEquals(fitter.getA().length, numParams);
            var failed = false;
            for (var i = 0; i < numParams; i++) {
                if (Math.abs(fitter.getA()[i] - params[i]) > LARGE_ABSOLUTE_ERROR) {
                    failed = true;
                    break;
                }
                assertEquals(fitter.getA()[i], params[i], LARGE_ABSOLUTE_ERROR);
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
     * Checks that parameters are estimated when fitting a multidimensional sine repeat in one dimension function.
     *
     * @throws FittingException if it occurs.
     * @throws NotReadyException if it occurs.
     * @throws WrongSizeException if it occurs.
     * @throws MaxIterationsExceededException if it occurs.
     */
    @Test
    void fit_whenMultidimensionalSineRepeatInOneDimension_estimatesParameters()
            throws FittingException, NotReadyException, WrongSizeException, MaxIterationsExceededException {
        final var randomizer = new UniformRandomizer(new Random(SEED));

        final var npoints = randomizer.nextInt(MIN_POINTS, MAX_POINTS);
        final var amplitude = randomizer.nextDouble(MIN_SINE_AMPLITUDE, MAX_SINE_AMPLITUDE);
        final var freqx = randomizer.nextDouble(MIN_SINE_FREQ, MAX_SINE_FREQ);
        final var phasex = randomizer.nextDouble(MIN_SINE_PHASE, MAX_SINE_PHASE);

        final var sigma = randomizer.nextDouble(MIN_SIGMA_VALUE, MAX_SIGMA_VALUE);

        final var params = new double[SINE_UNI_PARAMS];
        params[0] = amplitude;
        params[1] = freqx;
        params[2] = phasex;

        final var y = new Matrix(npoints, 1);
        final var x = new Matrix(npoints, 2);
        final var errorRandomizer = new GaussianRandomizer(new Random(SEED + 1), 0.0, sigma);
        for (var i = 0; i < npoints; i++) {
            x.setElementAt(i, 0, randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE));
            x.setElementAt(i, 1, randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE));

            var value = amplitude * Math.sin(freqx * x.getElementAt(i, 0) + phasex);
            final var error = errorRandomizer.nextDouble();
            value += error;

            y.setElementAt(i, 0, value);
        }

        final var evaluator = new LevenbergMarquardtMultiVariateFunctionEvaluator() {

            private double[] point;

            private final JacobianEstimator jacobianEstimator =
                    new JacobianEstimator(new MultiVariateFunctionEvaluatorListener() {

                        @Override
                        public void evaluate(final double[] params, final double[] result) {
                            evaluateParams(point, params, result);
                        }

                        @Override
                        public int getNumberOfVariables() {
                            return 1;
                        }
                    });

            @Override
            public int getNumberOfDimensions() {
                return 2;
            }

            @Override
            public int getNumberOfVariables() {
                return 1;
            }

            @Override
            public double[] createInitialParametersArray() {
                final var initParams = new double[SINE_UNI_PARAMS];
                for (var i = 0; i < SINE_UNI_PARAMS; i++) {
                    final var error = errorRandomizer.nextDouble();
                    initParams[i] = params[i] + error;
                }
                return initParams;
            }

            @Override
            public void evaluate(
                    final int i, final double[] point, final double[] result, final double[] params,
                    final Matrix jacobian) throws EvaluationException {
                this.point = point;
                evaluateParams(point, params, result);
                jacobianEstimator.jacobian(params, jacobian);
            }

            void evaluateParams(final double[] point, final double[] params, final double[] result) {
                final var amplitude = params[0];
                final var freqx = params[1];
                final var phasex = params[2];

                result[0] = amplitude * Math.sin(freqx * point[0] + phasex);
            }
        };

        final var fitter = new LevenbergMarquardtMultiVariateFitter(evaluator, x, y, CONSTANT_SIGMA);
        fitter.setCovarianceAdjusted(false);

        // check default values
        assertNotNull(fitter.getA());
        assertNotNull(fitter.getCovar());
        assertEquals(0.0, fitter.getChisq(), 0.0);
        assertEquals(0.0, fitter.getReducedChisq(), 0.0);
        assertEquals(npoints - SINE_UNI_PARAMS, fitter.getChisqDegreesOfFreedom());
        assertEquals(0.0, fitter.getP(), 0.0);
        assertEquals(1.0, fitter.getQ(), 0.0);
        assertFalse(fitter.isResultAvailable());
        assertTrue(fitter.isReady());

        // fit
        fitter.fit();

        // check correctness
        assertTrue(fitter.isResultAvailable());
        assertNotNull(fitter.getA());
        assertEquals(SINE_UNI_PARAMS, fitter.getA().length);
        for (var i = 0; i < SINE_UNI_PARAMS; i++) {
            assertEquals(fitter.getA()[i], params[i], ABSOLUTE_ERROR);
        }
        assertNotNull(fitter.getCovar());
        assertTrue(fitter.getChisq() > 0);

        final var chiSqrDegreesOfFreedom = npoints - SINE_UNI_PARAMS;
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
     * Checks that parameters are estimated when fitting a multi variate gaussian and sine function.
     *
     * @throws FittingException if it occurs.
     * @throws NotReadyException if it occurs.
     * @throws WrongSizeException if it occurs.
     * @throws MaxIterationsExceededException if it occurs.
     */
    @Test
    void fit_whenMultiVariateGaussianAndSine_estimatesParameters()
            throws FittingException, NotReadyException, WrongSizeException, MaxIterationsExceededException {
        final var randomizer = new UniformRandomizer(new Random(SEED));

        final var npoints = randomizer.nextInt(MIN_POINTS * 100, MAX_POINTS * 100);
        final var numParams = SINE_MULTI_PARAMS;

        final var sigma = randomizer.nextDouble(MIN_SIGMA_VALUE, MAX_SIGMA_VALUE);

        final var params = new double[numParams];
        for (int i = 0; i < numParams; i++) {
            params[i] = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
        }

        final var y = new Matrix(npoints, 2);
        final var x = new Matrix(npoints, 2);
        final var errorRandomizer = new GaussianRandomizer(new Random(SEED + 1), 0.0, sigma);
        for (var i = 0; i < npoints; i++) {
            x.setElementAt(i, 0, randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE));
            x.setElementAt(i, 1, randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE));
            double valueGaussian;
            double valueSine;

            final var b = params[0];
            final var ex = params[1];
            final var ey = params[2];
            final var gx = params[3];
            final var gy = params[4];
            final var error = errorRandomizer.nextDouble();

            valueGaussian = b * Math.exp(-(Math.pow(x.getElementAt(i, 0) - ex, 2.0) +
                    Math.pow(x.getElementAt(i, 1) - ey, 2.0)) / Math.pow(gx * gy, 2.0));
            valueGaussian += error;

            var amplitude = params[0];
            var freqx = params[1];
            var freqy = params[2];
            var phasex = params[3];
            var phasey = params[4];

            valueSine = amplitude * Math.sin(freqx * x.getElementAt(i, 0) + phasex) *
                    Math.sin(freqy * x.getElementAt(i, 1) + phasey);
            valueSine += error;

            y.setElementAt(i, 0, valueGaussian);
            y.setElementAt(i, 1, valueSine);
        }

        final var evaluator = new LevenbergMarquardtMultiVariateFunctionEvaluator() {

            private double[] point;

            private final JacobianEstimator jacobianEstimator =
                    new JacobianEstimator(new MultiVariateFunctionEvaluatorListener() {

                        @Override
                        public void evaluate(final double[] params, final double[] result) {
                            evaluateParams(point, params, result);
                        }

                        @Override
                        public int getNumberOfVariables() {
                            return 2;
                        }
                    });

            @Override
            public int getNumberOfDimensions() {
                return 2;
            }

            @Override
            public int getNumberOfVariables() {
                return 2;
            }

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
            public void evaluate(
                    final int i, final double[] point, final double[] result, final double[] params,
                    final Matrix jacobian) throws EvaluationException {
                this.point = point;
                evaluateParams(point, params, result);
                jacobianEstimator.jacobian(params, jacobian);
            }

            void evaluateParams(final double[] point, final double[] params, final double[] result) {
                final var b = params[0];
                final var ex = params[1];
                final var ey = params[2];
                final var gx = params[3];
                final var gy = params[4];

                final var amplitude = params[0];
                final var freqx = params[1];
                final var freqy = params[2];
                final var phasex = params[3];
                final var phasey = params[4];

                final var valueGaussian = b * Math.exp(-(Math.pow(point[0] - ex, 2.0)
                        + Math.pow(point[1] - ey, 2.0)) / Math.pow(gx * gy, 2.0));

                final var valueSine = amplitude * Math.sin(freqx * point[0] + phasex)
                        * Math.sin(freqy * point[1] + phasey);

                result[0] = valueGaussian;
                result[1] = valueSine;
            }
        };

        final var fitter = new LevenbergMarquardtMultiVariateFitter(evaluator, x, y, CONSTANT_SIGMA);

        // check default values
        assertNotNull(fitter.getA());
        assertNotNull(fitter.getCovar());
        assertEquals(0.0, fitter.getChisq(), 0.0);
        assertEquals(0.0, fitter.getReducedChisq(), 0.0);
        assertEquals(npoints * NUM_VARIABLES - numParams, fitter.getChisqDegreesOfFreedom());
        assertEquals(0.0, fitter.getP(), 0.0);
        assertEquals(1.0, fitter.getQ(), 0.0);
        assertFalse(fitter.isResultAvailable());
        assertTrue(fitter.isReady());

        // fit
        fitter.fit();

        // check correctness
        assertTrue(fitter.isResultAvailable());
        assertNotNull(fitter.getA());
        assertEquals(SINE_MULTI_PARAMS, fitter.getA().length);
        for (var i = 0; i < SINE_MULTI_PARAMS; i++) {
            assertEquals(fitter.getA()[i], params[i], ABSOLUTE_ERROR);
        }
        assertNotNull(fitter.getCovar());
        assertTrue(fitter.getChisq() > 0);

        final var chiSqrDegreesOfFreedom = npoints * NUM_VARIABLES - numParams;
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
     * Checks that parameters and their covariance are estimated when fitting a unidimensional constant function.
     *
     * @throws Throwable if any error occurs.
     */
    @Test
    void fit_whenUnidimensionalConstant_estimatesParametersAndCovariance() throws Throwable {
        var numValid = 0;
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var errorRandom = new Random(SEED + 1);
        for (var t = 0; t < TIMES; t++) {
            final var npoints = N_SAMPLES;
            final var constant = randomizer.nextDouble(MIN_CONSTANT, MAX_CONSTANT);

            final var sigma = randomizer.nextDouble(MIN_SIGMA_VALUE, MAX_SIGMA_VALUE);

            final var params = new double[CONSTANT_PARAMS];
            params[0] = constant;

            final var y = new Matrix(npoints, 1);
            final var x = new Matrix(npoints, 1);
            final var sigmas = new double[npoints];
            final var errorRandomizer = new GaussianRandomizer(errorRandom, 0.0, sigma);
            final var dist = new NormalDist();
            for (var i = 0; i < npoints; i++) {
                x.setElementAt(i, 0, randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE));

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
                var value = dist.getMean();
                assertEquals(value, constant, SMALL_ABSOLUTE_ERROR);

                sigmas[i] = dist.getStandardDeviation();

                errorRandomizer.setStandardDeviation(Math.max(sigmas[i], Double.MIN_VALUE));

                final var error = errorRandomizer.nextDouble();
                value += error;
                y.setElementAt(i, 0, value);
            }

            final var evaluator = new LevenbergMarquardtMultiVariateFunctionEvaluator() {

                @Override
                public int getNumberOfDimensions() {
                    return 1;
                }

                @Override
                public int getNumberOfVariables() {
                    return 1;
                }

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
                public void evaluate(
                        final int i, final double[] point, final double[] result, final double[] params,
                        final Matrix jacobian) {
                    final var constant = params[0];

                    // derivative of evaluated function respect constant parameter
                    jacobian.setElementAt(0, 0, 1.0);

                    // evaluated function
                    result[0] = constant;
                }
            };

            final var fitter = new LevenbergMarquardtMultiVariateFitter(evaluator, x, y, sigmas);
            fitter.setCovarianceAdjusted(true);

            // check default values
            assertNotNull(fitter.getA());
            assertNotNull(fitter.getCovar());
            assertEquals(0.0, fitter.getChisq(), 0.0);
            assertEquals(0.0, fitter.getReducedChisq(), 0.0);
            assertEquals(npoints - CONSTANT_PARAMS, fitter.getChisqDegreesOfFreedom());
            assertEquals(0.0, fitter.getP(), 0.0);
            assertEquals(1.0, fitter.getQ(), 0.0);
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
            assertEquals(CONSTANT_PARAMS, fitter.getA().length);
            for (var i = 0; i < CONSTANT_PARAMS; i++) {
                assertEquals(fitter.getA()[i], params[i], ABSOLUTE_ERROR);
            }
            assertNotNull(fitter.getCovar());
            assertEquals(CONSTANT_PARAMS, fitter.getCovar().getRows());
            assertEquals(CONSTANT_PARAMS, fitter.getCovar().getColumns());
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

            final var mse = fitter.getMse();

            // Covariance of parameters is
            // Vp = (J’ * W * J)^-1

            // where J is the jacobian of measures, each row contains derivatives
            // for one sample, each column is the derivative for one parameter
            // W is the inverse of the measurement error covariance. Assuming
            // independent samples, W is diagonal with diagonal terms 1/sigma^2
            // where sigma is the standard deviation of each sample
            // More info: http://people.duke.edu/~hpgavin/ce281/lm.pdf

            final var nVars = evaluator.getNumberOfVariables();
            final var invCov = new Matrix(params.length, params.length);
            final var jacobianTrans = new Matrix(params.length, nVars);
            final var jacobian = new Matrix(nVars, params.length);
            final var tmpInvCov = new Matrix(params.length, params.length);
            final var point = new double[evaluator.getNumberOfDimensions()];
            final var estimatedParams = fitter.getA();
            final var result = new double[nVars];
            var mse2 = 0.0;
            for (var i = 0; i < npoints; i++) {
                x.getSubmatrixAsArray(i, 0, i, evaluator.getNumberOfDimensions() - 1,
                        point);
                evaluator.evaluate(i, point, result, estimatedParams, jacobian);

                jacobian.transpose(jacobianTrans);

                jacobianTrans.multiply(jacobian, tmpInvCov);

                final var w = 1.0 / ((chiSqrDegreesOfFreedom + 1) * sigmas[i] * sigmas[i]);
                tmpInvCov.multiplyByScalar(w);
                invCov.add(tmpInvCov);

                for (var j = 0; j < nVars; j++) {
                    mse2 += Math.pow(y.getElementAt(i, j) - result[j], 2.0) / (npoints - params.length);
                }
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
     * Checks that parameters and their covariance are estimated when fitting a unidimensional line1 function.
     *
     * @throws Throwable if any error occurs.
     */
    @Test
    void fit_whenUnidimensionalLine1_estimatesParametersAndCovariance() throws Throwable {
        var numValid = 0;
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var errorRandom = new Random(SEED + 1);
        for (var t = 0; t < TIMES; t++) {
            final var npoints = N_SAMPLES;
            final var a = randomizer.nextDouble(MIN_LINE1_A, MAX_LINE1_A);

            final var sigma = randomizer.nextDouble(MIN_SIGMA_VALUE, MAX_SIGMA_VALUE);

            final var params = new double[LINE1_PARAMS];
            params[0] = a;

            final var y = new Matrix(npoints, 1);
            final var x = new Matrix(npoints, 1);
            final var sigmas = new double[npoints];
            final var errorRandomizer = new GaussianRandomizer(errorRandom, 0.0, sigma);
            final var dist = new NormalDist();
            for (var i = 0; i < npoints; i++) {
                final var xi = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
                x.setElementAt(i, 0, xi);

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
                var value = dist.getMean();
                assertEquals(value, a * xi, SMALL_ABSOLUTE_ERROR);

                sigmas[i] = dist.getStandardDeviation();

                errorRandomizer.setStandardDeviation(Math.max(sigmas[i], Double.MIN_VALUE));

                final var error = errorRandomizer.nextDouble();
                value += error;
                y.setElementAt(i, 0, value);
            }

            final var evaluator = new LevenbergMarquardtMultiVariateFunctionEvaluator() {

                @Override
                public int getNumberOfDimensions() {
                    return 1;
                }

                @Override
                public int getNumberOfVariables() {
                    return 1;
                }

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
                public void evaluate(
                        final int i, final double[] point, final double[] result, final double[] params,
                        final Matrix jacobian) {
                    final var a = params[0];

                    // derivative of evaluated function respect constant parameter
                    jacobian.setElementAt(0, 0, point[0]);

                    // evaluated function
                    result[0] = a * point[0];
                }
            };

            final var fitter = new LevenbergMarquardtMultiVariateFitter(evaluator, x, y, sigmas);
            fitter.setCovarianceAdjusted(true);

            // check default values
            assertNotNull(fitter.getA());
            assertNotNull(fitter.getCovar());
            assertEquals(0.0, fitter.getChisq(), 0.0);
            assertEquals(0.0, fitter.getReducedChisq(), 0.0);
            assertEquals(npoints - LINE1_PARAMS, fitter.getChisqDegreesOfFreedom());
            assertEquals(0.0, fitter.getP(), 0.0);
            assertEquals(1.0, fitter.getQ(), 0.0);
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
            assertEquals(CONSTANT_PARAMS, fitter.getCovar().getRows());
            assertEquals(CONSTANT_PARAMS, fitter.getCovar().getColumns());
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

            final var nVars = evaluator.getNumberOfVariables();
            final var invCov = new Matrix(params.length, params.length);
            final var jacobianTrans = new Matrix(params.length, nVars);
            final var jacobian = new Matrix(nVars, params.length);
            final var tmpInvCov = new Matrix(params.length, params.length);
            final var point = new double[evaluator.getNumberOfDimensions()];
            final var estimatedParams = fitter.getA();
            final var result = new double[nVars];
            var mse2 = 0.0;
            for (var i = 0; i < npoints; i++) {
                x.getSubmatrixAsArray(i, 0, i, evaluator.getNumberOfDimensions() - 1,
                        point);
                evaluator.evaluate(i, point, result, estimatedParams, jacobian);

                jacobian.transpose(jacobianTrans);

                jacobianTrans.multiply(jacobian, tmpInvCov);

                final var w = 1.0 / ((chiSqrDegreesOfFreedom + 1) * sigmas[i] * sigmas[i]);
                tmpInvCov.multiplyByScalar(w);
                invCov.add(tmpInvCov);

                for (var j = 0; j < nVars; j++) {
                    mse2 += Math.pow(y.getElementAt(i, j) - result[j], 2.0) / (npoints - params.length);
                }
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
     * Checks that parameters and their covariance are estimated when fitting a unidimensional line2 function.
     *
     * @throws Throwable if any error occurs.
     */
    @Test
    void fit_whenUnidimensionalLine2_estimatesParametersAndCovariance() throws Throwable {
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

            final var y = new Matrix(npoints, 1);
            final var x = new Matrix(npoints, 1);
            final var sigmas = new double[npoints];
            final var errorRandomizer = new GaussianRandomizer(errorRandom, 0.0, 1.0);
            final var dist = new MultivariateNormalDist();
            final var covariance = Matrix.diagonal(new double[]{varianceA, varianceB});
            for (var i = 0; i < npoints; i++) {
                final var xi = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
                x.setElementAt(i, 0, xi);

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
                var value = dist.getMean()[0];
                assertEquals(value, a * xi + b, SMALL_ABSOLUTE_ERROR);

                assertEquals(1, dist.getCovariance().getRows());
                assertEquals(1, dist.getCovariance().getColumns());

                sigmas[i] = Math.sqrt(dist.getCovariance().getElementAt(0, 0));

                errorRandomizer.setStandardDeviation(Math.max(sigmas[i], Double.MIN_VALUE));

                final var error = errorRandomizer.nextDouble();
                value += error;
                y.setElementAt(i, 0, value);
            }

            final var evaluator = new LevenbergMarquardtMultiVariateFunctionEvaluator() {

                @Override
                public int getNumberOfDimensions() {
                    return 1;
                }

                @Override
                public int getNumberOfVariables() {
                    return 1;
                }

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
                public void evaluate(
                        final int i, final double[] point, final double[] result, final double[] params,
                        final Matrix jacobian) {
                    final var a = params[0];
                    final var b = params[1];

                    // derivatives of function f(x) respect parameters a and b
                    jacobian.setElementAt(0, 0, point[0]);
                    jacobian.setElementAt(0, 1, 1.0);

                    // evaluated function f(x) = a * x + b
                    result[0] = a * point[0] + b;
                }
            };

            final var fitter = new LevenbergMarquardtMultiVariateFitter(evaluator, x, y, sigmas);
            fitter.setCovarianceAdjusted(true);

            // check default values
            assertNotNull(fitter.getA());
            assertNotNull(fitter.getCovar());
            assertEquals(0.0, fitter.getChisq(), 0.0);
            assertEquals(0.0, fitter.getReducedChisq(), 0.0);
            assertEquals(npoints - LINE2_PARAMS, fitter.getChisqDegreesOfFreedom());
            assertEquals(0.0, fitter.getP(), 0.0);
            assertEquals(1.0, fitter.getQ(), 0.0);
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

            final var nVars = evaluator.getNumberOfVariables();
            final var invCov = new Matrix(params.length, params.length);
            final var jacobianTrans = new Matrix(params.length, nVars);
            final var jacobian = new Matrix(nVars, params.length);
            final var tmpInvCov = new Matrix(params.length, params.length);
            final var point = new double[evaluator.getNumberOfDimensions()];
            final var estimatedParams = fitter.getA();
            final var result = new double[nVars];
            var mse2 = 0.0;
            for (var i = 0; i < npoints; i++) {
                x.getSubmatrixAsArray(i, 0, i, evaluator.getNumberOfDimensions() - 1,
                        point);
                evaluator.evaluate(i, point, result, estimatedParams, jacobian);

                jacobian.transpose(jacobianTrans);

                jacobianTrans.multiply(jacobian, tmpInvCov);

                final var w = 1.0 / ((chiSqrDegreesOfFreedom + 1) * sigmas[i] * sigmas[i]);
                tmpInvCov.multiplyByScalar(w);
                invCov.add(tmpInvCov);

                for (var j = 0; j < nVars; j++) {
                    mse2 += Math.pow(y.getElementAt(i, j) - result[j], 2.0) / (npoints - params.length);
                }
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
     * Checks that parameters and their covariance are estimated when fitting a unidimensional sine function.
     *
     * @throws Throwable if any error occurs.
     */
    @Test
    void fit_whenUnidimensionalSine_estimatesParametersAndCovariance() throws Throwable {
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

            final var params = new double[SINE_UNI_PARAMS];
            params[0] = amplitude;
            params[1] = freq;
            params[2] = phase;

            final var y = new Matrix(npoints, 1);
            final var x = new Matrix(npoints, 1);
            final var sigmas = new double[npoints];
            final var errorRandomizer = new GaussianRandomizer(errorRandom, 0.0, 1.0);
            final var dist = new MultivariateNormalDist();
            final var covariance = Matrix.diagonal(new double[]{varianceAmplitude, varianceFreq, variancePhase});
            for (var i = 0; i < npoints; i++) {
                final var xi = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
                x.setElementAt(i, 0, xi);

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
                        jacobian.setElementAt(0, 2,
                                params[0] * Math.cos(params[1] * xi + params[2]));
                    }

                    @Override
                    public int getNumberOfVariables() {
                        return 1;
                    }
                }, params, covariance, dist);

                // expression below is equal to y[i] = amplitude * Math.sin(freq * x[i] + phase)
                var value = dist.getMean()[0];
                assertEquals(value, amplitude * Math.sin(freq * xi + phase), SMALL_ABSOLUTE_ERROR);

                assertEquals(1, dist.getCovariance().getRows());
                assertEquals(1, dist.getCovariance().getColumns());

                sigmas[i] = Math.sqrt(dist.getCovariance().getElementAt(0, 0));

                errorRandomizer.setStandardDeviation(Math.max(sigmas[i], Double.MIN_VALUE));

                final var error = errorRandomizer.nextDouble();
                value += error;
                y.setElementAt(i, 0, value);
            }

            final var evaluator = new LevenbergMarquardtMultiVariateFunctionEvaluator() {

                @Override
                public int getNumberOfDimensions() {
                    return 1;
                }

                @Override
                public int getNumberOfVariables() {
                    return 1;
                }

                @Override
                public double[] createInitialParametersArray() {
                    final var initParams = new double[SINE_UNI_PARAMS];
                    for (var i = 0; i < SINE_UNI_PARAMS; i++) {
                        final var error = errorRandomizer.nextDouble();
                        initParams[i] = params[i] + error;
                    }
                    return initParams;
                }

                @Override
                public void evaluate(
                        final int i, final double[] point, final double[] result, final double[] params,
                        final Matrix jacobian) {
                    final var amplitude = params[0];
                    final var freq = params[1];
                    final var phase = params[2];
                    final var y = amplitude * Math.sin(freq * point[0] + phase);

                    // derivative respect amplitude
                    jacobian.setElementAt(0, 0, Math.sin(freq * point[0] + phase));
                    jacobian.setElementAt(0, 1, amplitude * Math.cos(
                            freq * point[0] + phase) * point[0]);
                    jacobian.setElementAt(0, 2, amplitude * Math.cos(freq * point[0] + phase));

                    result[0] = y;
                }
            };

            final var fitter = new LevenbergMarquardtMultiVariateFitter(evaluator, x, y, sigmas);
            fitter.setCovarianceAdjusted(true);

            // check default values
            assertNotNull(fitter.getA());
            assertNotNull(fitter.getCovar());
            assertEquals(0.0, fitter.getChisq(), 0.0);
            assertEquals(0.0, fitter.getReducedChisq(), 0.0);
            assertEquals(npoints - SINE_UNI_PARAMS, fitter.getChisqDegreesOfFreedom());
            assertEquals(0.0, fitter.getP(), 0.0);
            assertEquals(1.0, fitter.getQ(), 0.0);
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
            assertEquals(SINE_UNI_PARAMS, fitter.getA().length);
            var valid = true;
            for (var i = 0; i < SINE_UNI_PARAMS; i++) {
                if (Math.abs(fitter.getA()[i] - params[i]) > ABSOLUTE_ERROR) {
                    valid = false;
                    break;
                }
                assertEquals(fitter.getA()[i], params[i], ABSOLUTE_ERROR);
            }
            assertNotNull(fitter.getCovar());
            assertEquals(SINE_UNI_PARAMS, fitter.getCovar().getRows());
            assertEquals(SINE_UNI_PARAMS, fitter.getCovar().getColumns());
            assertTrue(fitter.getChisq() > 0);

            final var chiSqrDegreesOfFreedom = npoints - SINE_UNI_PARAMS;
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

            final var nVars = evaluator.getNumberOfVariables();
            final var invCov = new Matrix(params.length, params.length);
            final var jacobianTrans = new Matrix(params.length, nVars);
            final var jacobian = new Matrix(nVars, params.length);
            final var tmpInvCov = new Matrix(params.length, params.length);
            final var point = new double[evaluator.getNumberOfDimensions()];
            final var estimatedParams = fitter.getA();
            final var result = new double[nVars];
            var mse2 = 0.0;
            for (var i = 0; i < npoints; i++) {
                x.getSubmatrixAsArray(i, 0, i, evaluator.getNumberOfDimensions() - 1,
                        point);
                evaluator.evaluate(i, point, result, estimatedParams, jacobian);

                jacobian.transpose(jacobianTrans);

                jacobianTrans.multiply(jacobian, tmpInvCov);

                final var w = 1.0 / ((chiSqrDegreesOfFreedom + 1) * sigmas[i] * sigmas[i]);
                tmpInvCov.multiplyByScalar(w);
                invCov.add(tmpInvCov);

                for (var j = 0; j < nVars; j++) {
                    mse2 += Math.pow(y.getElementAt(i, j) - result[j], 2.0) / (npoints - params.length);
                }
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
     * Checks that parameters and their covariance are estimated when fitting a unidimensional gaussian function.
     *
     * @throws Throwable if any error occurs.
     */
    @Test
    void fit_whenUnidimensionalGaussian_estimatesParametersAndCovariance() throws Throwable {
        var numValid = 0;
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var errorRandom = new Random(SEED + 1);
        for (var t = 0; t < TIMES; t++) {
            final var npoints = N_SAMPLES;
            final var numgaussians = randomizer.nextInt(MIN_GAUSSIANS, MAX_GAUSSIANS);
            final var numParams = numgaussians * GAUSS_UNI_PARAMS;

            final var sigma = randomizer.nextDouble(MIN_SIGMA_VALUE, MAX_SIGMA_VALUE);

            final var params = new double[numParams];
            final var varianceParams = new double[numParams];
            for (var i = 0; i < numParams; i++) {
                params[i] = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
            }
            Arrays.fill(varianceParams, sigma * sigma);

            final var y = new Matrix(npoints, 1);
            final var x = new Matrix(npoints, 1);
            final var sigmas = new double[npoints];
            final var errorRandomizer = new GaussianRandomizer(errorRandom, 0.0, sigma);
            final var dist = new MultivariateNormalDist();
            final var covariance = Matrix.diagonal(varianceParams);
            for (var i = 0; i < npoints; i++) {
                final var xi = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
                x.setElementAt(i, 0, xi);

                // propagate standard deviation of a (sigma) for x[i] value:
                MultivariateNormalDist.propagate(new MultivariateNormalDist.JacobianEvaluator() {
                    @Override
                    public void evaluate(final double[] params, final double[] y, final Matrix jacobian) {
                        y[0] = 0.0;
                        for (var k = 0; k < numgaussians; k++) {
                            final var b = params[k * GAUSS_UNI_PARAMS];
                            final var e = params[k * GAUSS_UNI_PARAMS + 1];
                            final var g = params[k * GAUSS_UNI_PARAMS + 2];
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
                    final var b = params[k * GAUSS_UNI_PARAMS];
                    final var e = params[k * GAUSS_UNI_PARAMS + 1];
                    final var g = params[k * GAUSS_UNI_PARAMS + 2];
                    yi += b * Math.exp(-Math.pow((xi - e) / g, 2.0));
                }

                var value = dist.getMean()[0];
                assertEquals(value, yi, SMALL_ABSOLUTE_ERROR);

                sigmas[i] = Math.sqrt(dist.getCovariance().getElementAt(0, 0));
                if (sigmas[i] == 0.0) {
                    sigmas[i] = Double.MIN_VALUE;
                }

                errorRandomizer.setStandardDeviation(Math.max(sigmas[i], Double.MIN_VALUE));

                final var error = errorRandomizer.nextDouble();
                value += error;
                y.setElementAt(i, 0, value);
            }

            final var evaluator = new LevenbergMarquardtMultiVariateFunctionEvaluator() {

                @Override
                public int getNumberOfDimensions() {
                    return 1;
                }

                @Override
                public int getNumberOfVariables() {
                    return 1;
                }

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
                public void evaluate(
                        final int pos, final double[] point, final double[] result, final double[] params,
                        final Matrix jacobian) {
                    int i;
                    final var na = params.length;
                    double fac;
                    double ex;
                    double arg;
                    var y = 0.0;
                    for (i = 0; i < na - 1; i += PARAMS_PER_TERM) {
                        arg = (point[0] - params[i + 1]) / params[i + 2];
                        ex = Math.exp(-Math.pow(arg, 2.0));
                        fac = params[i] * ex * 2. * arg;
                        y += params[i] * ex;
                        jacobian.setElementAt(0, i, ex);
                        jacobian.setElementAt(0, i + 1, fac / params[i + 2]);
                        jacobian.setElementAt(0, i + 2, fac * arg / params[i + 2]);
                    }

                    result[0] = y;
                }
            };

            final var fitter = new LevenbergMarquardtMultiVariateFitter(evaluator, x, y, sigmas);
            fitter.setCovarianceAdjusted(true);

            // check default values
            assertNotNull(fitter.getA());
            assertNotNull(fitter.getCovar());
            assertEquals(0.0, fitter.getChisq(), 0.0);
            assertEquals(0.0, fitter.getReducedChisq(), 0.0);
            assertEquals(npoints - numParams, fitter.getChisqDegreesOfFreedom());
            assertEquals(0.0, fitter.getP(), 0.0);
            assertEquals(1.0, fitter.getQ(), 0.0);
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

            final var nVars = evaluator.getNumberOfVariables();
            final var invCov = new Matrix(params.length, params.length);
            final var jacobianTrans = new Matrix(params.length, nVars);
            final var jacobian = new Matrix(nVars, params.length);
            final var tmpInvCov = new Matrix(params.length, params.length);
            final var point = new double[evaluator.getNumberOfDimensions()];
            final var estimatedParams = fitter.getA();
            final var result = new double[nVars];
            var mse2 = 0.0;
            for (var i = 0; i < npoints; i++) {
                x.getSubmatrixAsArray(i, 0, i, evaluator.getNumberOfDimensions() - 1,
                        point);
                evaluator.evaluate(i, point, result, estimatedParams, jacobian);

                jacobian.transpose(jacobianTrans);

                jacobianTrans.multiply(jacobian, tmpInvCov);

                final var w = 1.0 / ((chiSqrDegreesOfFreedom + 1) * sigmas[i] * sigmas[i]);
                tmpInvCov.multiplyByScalar(w);
                invCov.add(tmpInvCov);

                for (var j = 0; j < nVars; j++) {
                    mse2 += Math.pow(y.getElementAt(i, j) - result[j], 2.0) / (npoints - params.length);
                }
            }

            assertEquals(mse, mse2, SMALL_ABSOLUTE_ERROR);

            final var cov = Utils.inverse(invCov);
            assertTrue(cov.equals(fitter.getCovar(), SMALL_ABSOLUTE_ERROR));


            for (var i = 0; i < numParams; i++) {
                final var standardDeviation = Math.sqrt(cov.getElementAt(i, i));

                LOGGER.log(Level.INFO, String.format("real parameter: %f , estimated parameter: %f",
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
     * Checks that parameters and their covariance are estimated when fitting a multidimensional sine function.
     *
     * @throws Throwable if any error occurs.
     */
    @Test
    void fit_whenMultidimensionalSine_estimatesParametersAndCovariance() throws Throwable {
        var numValid = 0;
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var errorRandom = new Random(SEED + 1);
        for (var t = 0; t < TIMES; t++) {
            final var npoints = N_SAMPLES;
            final var amplitude = randomizer.nextDouble(MIN_SINE_AMPLITUDE, MAX_SINE_AMPLITUDE);
            final var freqx = randomizer.nextDouble(MIN_SINE_FREQ, MAX_SINE_FREQ);
            final var freqy = randomizer.nextDouble(MIN_SINE_FREQ, MAX_SINE_FREQ);
            final var phasex = randomizer.nextDouble(MIN_SINE_PHASE, MAX_SINE_PHASE);
            final var phasey = randomizer.nextDouble(MIN_SINE_PHASE, MAX_SINE_PHASE);

            final var sigmaAmplitude = randomizer.nextDouble(MIN_SIGMA_VALUE, MAX_SIGMA_VALUE);
            final var sigmaFreqx = randomizer.nextDouble(MIN_SIGMA_VALUE, MAX_SIGMA_VALUE);
            final var sigmaFreqy = randomizer.nextDouble(MIN_SIGMA_VALUE, MAX_SIGMA_VALUE);
            final var sigmaPhasex = randomizer.nextDouble(MIN_SIGMA_VALUE, MAX_SIGMA_VALUE);
            final var sigmaPhasey = randomizer.nextDouble(MIN_SIGMA_VALUE, MAX_SIGMA_VALUE);

            final var varianceAmplitude = sigmaAmplitude * sigmaAmplitude;
            final var varianceFreqx = sigmaFreqx * sigmaFreqx;
            final var varianceFreqy = sigmaFreqy * sigmaFreqy;
            final var variancePhasex = sigmaPhasex * sigmaPhasex;
            final var variancePhasey = sigmaPhasey * sigmaPhasey;

            final var params = new double[SINE_MULTI_PARAMS];
            params[0] = amplitude;
            params[1] = freqx;
            params[2] = freqy;
            params[3] = phasex;
            params[4] = phasey;

            final var y = new Matrix(npoints, 1);
            final var x = new Matrix(npoints, 2);
            final var sigmas = new double[npoints];
            final var errorRandomizer = new GaussianRandomizer(errorRandom, 0.0, 1.0);
            final var point = new double[2];
            final var dist = new MultivariateNormalDist();
            final var covariance = Matrix.diagonal(new double[]{
                    varianceAmplitude, varianceFreqx, varianceFreqy, variancePhasex, variancePhasey});
            for (var i = 0; i < npoints; i++) {
                final var xi0 = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
                final var xi1 = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
                x.setElementAt(i, 0, xi0);
                x.setElementAt(i, 1, xi1);
                point[0] = xi0;
                point[1] = xi1;

                // propagate standard deviation of a (sigma) for x[i] value:
                MultivariateNormalDist.propagate(new MultivariateNormalDist.JacobianEvaluator() {

                    final double[] derivatives = new double[params.length];

                    private final GradientEstimator gradientEstimator = new GradientEstimator(
                            (final double[] currentParams) -> evaluateParams(point, currentParams));

                    @Override
                    public void evaluate(final double[] params, final double[] y, final Matrix jacobian) {
                        try {
                            gradientEstimator.gradient(params, derivatives);
                            y[0] = evaluateParams(point, params);
                            jacobian.fromArray(derivatives);
                        } catch (final Exception ignore) {
                            // never happens
                        }
                    }

                    @Override
                    public int getNumberOfVariables() {
                        return 1;
                    }

                    double evaluateParams(final double[] point, final double[] params) {
                        final var amplitude = params[0];
                        final var freqx = params[1];
                        final var freqy = params[2];
                        final var phasex = params[3];
                        final var phasey = params[4];

                        return amplitude * Math.sin(freqx * point[0] + phasex) * Math.sin(freqy * point[1] + phasey);
                    }

                }, params, covariance, dist);

                // expression below is equal to:
                // y[i] = amplitude * Math.sin(freqx * x.getElementAt(i, 0) + phasex) *
                //      Math.sin(freqy * x.getElementAt(i, 1) + phasey)
                var value = dist.getMean()[0];
                assertEquals(value, amplitude * Math.sin(freqx * xi0 + phasex)
                        * Math.sin(freqy * xi1 + phasey), SMALL_ABSOLUTE_ERROR);

                assertEquals(1, dist.getCovariance().getRows());
                assertEquals(1, dist.getCovariance().getColumns());

                sigmas[i] = Math.sqrt(dist.getCovariance().getElementAt(0, 0));

                errorRandomizer.setStandardDeviation(Math.max(sigmas[i], Double.MIN_VALUE));

                final var error = errorRandomizer.nextDouble();
                value += error;
                y.setElementAt(i, 0, value);
            }

            final var evaluator = new LevenbergMarquardtMultiVariateFunctionEvaluator() {

                private double[] point;

                private final JacobianEstimator jacobianEstimator = new JacobianEstimator(
                        new MultiVariateFunctionEvaluatorListener() {

                            @Override
                            public void evaluate(final double[] params, final double[] result) {
                                evaluateParams(point, params, result);
                            }

                            @Override
                            public int getNumberOfVariables() {
                                return 1;
                            }
                        });

                @Override
                public int getNumberOfDimensions() {
                    return 2;
                }

                @Override
                public int getNumberOfVariables() {
                    return 1;
                }

                @Override
                public double[] createInitialParametersArray() {
                    final var initParams = new double[SINE_MULTI_PARAMS];
                    for (var i = 0; i < SINE_MULTI_PARAMS; i++) {
                        final var error = errorRandomizer.nextDouble();
                        initParams[i] = params[i] + error;
                    }
                    return initParams;
                }

                @Override
                public void evaluate(
                        final int i, final double[] point, final double[] result, final double[] params,
                        final Matrix jacobian) throws EvaluationException {
                    this.point = point;
                    evaluateParams(point, params, result);
                    jacobianEstimator.jacobian(params, jacobian);
                }

                void evaluateParams(final double[] point, final double[] params, final double[] result) {
                    final var amplitude = params[0];
                    final var freqx = params[1];
                    final var freqy = params[2];
                    final var phasex = params[3];
                    final var phasey = params[4];

                    final var value = amplitude * Math.sin(freqx * point[0] + phasex)
                            * Math.sin(freqy * point[1] + phasey);

                    result[0] = value;
                }
            };

            final var fitter = new LevenbergMarquardtMultiVariateFitter(evaluator, x, y, sigmas);
            fitter.setCovarianceAdjusted(true);

            // check default values
            assertNotNull(fitter.getA());
            assertNotNull(fitter.getCovar());
            assertEquals(0.0, fitter.getChisq(), 0.0);
            assertEquals(0.0, fitter.getReducedChisq(), 0.0);
            assertEquals(npoints - SINE_MULTI_PARAMS, fitter.getChisqDegreesOfFreedom());
            assertEquals(0.0, fitter.getP(), 0.0);
            assertEquals(1.0, fitter.getQ(), 0.0);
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
            assertEquals(SINE_MULTI_PARAMS, fitter.getA().length);
            var valid = true;
            for (var i = 0; i < SINE_MULTI_PARAMS; i++) {
                if (Math.abs(fitter.getA()[i] - params[i]) > ABSOLUTE_ERROR) {
                    valid = false;
                    break;
                }
                assertEquals(fitter.getA()[i], params[i], ABSOLUTE_ERROR);
            }

            assertNotNull(fitter.getCovar());
            assertEquals(SINE_MULTI_PARAMS, fitter.getCovar().getRows());
            assertEquals(SINE_MULTI_PARAMS, fitter.getCovar().getColumns());
            assertTrue(fitter.getChisq() > 0);

            final var chiSqrDegreesOfFreedom = npoints - SINE_MULTI_PARAMS;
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

            final var nVars = evaluator.getNumberOfVariables();
            final var invCov = new Matrix(params.length, params.length);
            final var jacobianTrans = new Matrix(params.length, nVars);
            final var jacobian = new Matrix(nVars, params.length);
            final var tmpInvCov = new Matrix(params.length, params.length);
            final var estimatedParams = fitter.getA();
            final var result = new double[nVars];
            var mse2 = 0.0;
            for (var i = 0; i < npoints; i++) {
                x.getSubmatrixAsArray(i, 0, i, evaluator.getNumberOfDimensions() - 1,
                        point);
                evaluator.evaluate(i, point, result, estimatedParams, jacobian);

                jacobian.transpose(jacobianTrans);

                jacobianTrans.multiply(jacobian, tmpInvCov);

                final var w = 1.0 / ((chiSqrDegreesOfFreedom + 1) * sigmas[i] * sigmas[i]);
                tmpInvCov.multiplyByScalar(w);
                invCov.add(tmpInvCov);

                for (var j = 0; j < nVars; j++) {
                    mse2 += Math.pow(y.getElementAt(i, j) - result[j], 2.0) / (npoints - params.length);
                }
            }

            assertEquals(mse, mse2, ABSOLUTE_ERROR);

            final var cov = Utils.inverse(invCov);
            assertTrue(cov.equals(fitter.getCovar(), SMALL_ABSOLUTE_ERROR));

            final var standardDeviationAmplitude = Math.sqrt(cov.getElementAt(0, 0));
            final var standardDeviationFreqx = Math.sqrt(cov.getElementAt(1, 1));
            final var standardDeviationFreqy = Math.sqrt(cov.getElementAt(2, 2));
            final var standardDeviationPhasex = Math.sqrt(cov.getElementAt(3, 3));
            final var standardDeviationPhasey = Math.sqrt(cov.getElementAt(4, 4));

            LOGGER.log(Level.INFO, String.format("real parameter Amplitude: %f, estimated parameter Amplitude: %f",
                    params[0], fitter.getA()[0]));
            LOGGER.log(Level.INFO, String.format(
                    "real parameter sigma Amplitude: %f, estimated parameter sigma Amplitude: %f",
                    sigmaAmplitude, standardDeviationAmplitude));

            LOGGER.log(Level.INFO, String.format("real parameter Freqx: %f, estimated parameter Freqx: %f",
                    params[1], fitter.getA()[1]));
            LOGGER.log(Level.INFO, String.format("real parameter sigma Freqx: %f, estimated parameter sigma Freqx: %f",
                    sigmaFreqx, standardDeviationFreqx));

            LOGGER.log(Level.INFO, String.format("real parameter Freqy: %f, estimated parameter Freqy: %f",
                    params[2], fitter.getA()[2]));
            LOGGER.log(Level.INFO, String.format("real parameter sigma Freqy: %f, estimated parameter sigma Freqy: %f",
                    sigmaFreqy, standardDeviationFreqy));

            LOGGER.log(Level.INFO, String.format("real parameter Phasex: %f, estimated parameter Phasex: %f",
                    params[3], fitter.getA()[3]));
            LOGGER.log(Level.INFO, String.format(
                    "real parameter sigma Phasex: %f, estimated parameter sigma Phasex: %f",
                    sigmaPhasex, standardDeviationPhasex));

            LOGGER.log(Level.INFO, String.format("real parameter Phasey: %f, estimated parameter Phasey: %f",
                    params[4], fitter.getA()[4]));
            LOGGER.log(Level.INFO, String.format(
                    "real parameter sigma Phasey: %f, estimated parameter sigma Phasey: %f",
                    sigmaPhasey, standardDeviationPhasey));

            if (valid) {
                numValid++;
                break;
            }
        }

        assertTrue(numValid > 0);
    }

    /**
     * Checks that parameters and their covariance are estimated when fitting a multidimensional gaussian function.
     *
     * @throws Throwable if any error occurs.
     */
    @Test
    void fit_whenMultidimensionalGaussian_estimatesParametersAndCovariance() throws Throwable {
        var numValid = 0;
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var errorRandom = new Random(SEED + 1);
        for (var t = 0; t < TIMES; t++) {
            final var npoints = randomizer.nextInt(MIN_POINTS * 100, MAX_POINTS * 100);
            final var numgaussians = randomizer.nextInt(MIN_GAUSSIANS, MAX_GAUSSIANS);
            final var numParams = numgaussians * GAUSS_MULTI_PARAMS;

            final var sigma = randomizer.nextDouble(MIN_SIGMA_VALUE, MAX_SIGMA_VALUE);

            final var params = new double[numParams];
            final var varianceParams = new double[numParams];
            for (var i = 0; i < numParams; i++) {
                params[i] = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
            }
            Arrays.fill(varianceParams, sigma * sigma);

            final var y = new Matrix(npoints, 1);
            final var x = new Matrix(npoints, 2);
            final var sigmas = new double[npoints];
            final var errorRandomizer = new GaussianRandomizer(errorRandom, 0.0, 1.0);
            final var point = new double[2];
            final var dist = new MultivariateNormalDist();
            final var covariance = Matrix.diagonal(varianceParams);
            for (var i = 0; i < npoints; i++) {
                final var xi0 = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
                final var xi1 = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
                x.setElementAt(i, 0, xi0);
                x.setElementAt(i, 1, xi1);
                point[0] = xi0;
                point[1] = xi1;

                // propagate standard deviation of a (sigma) for x[i] value:
                MultivariateNormalDist.propagate(new MultivariateNormalDist.JacobianEvaluator() {

                    final double[] derivatives = new double[params.length];

                    private final GradientEstimator gradientEstimator = new GradientEstimator(
                            (final double[] currentParams) -> evaluateParams(point, currentParams));

                    @Override
                    public void evaluate(final double[] params, final double[] y, final Matrix jacobian) {
                        try {
                            gradientEstimator.gradient(params, derivatives);
                            y[0] = evaluateParams(point, params);
                            jacobian.fromArray(derivatives);
                        } catch (final Exception ignore) {
                            // never happens
                        }
                    }

                    @Override
                    public int getNumberOfVariables() {
                        return 1;
                    }

                    double evaluateParams(final double[] point, final double[] params) {
                        var y = 0.0;
                        for (var k = 0; k < numgaussians; k++) {
                            final var b = params[k * GAUSS_MULTI_PARAMS];
                            final var ex = params[k * GAUSS_MULTI_PARAMS + 1];
                            final var ey = params[k * GAUSS_MULTI_PARAMS + 2];
                            final var gx = params[k * GAUSS_MULTI_PARAMS + 3];
                            final var gy = params[k * GAUSS_MULTI_PARAMS + 4];
                            y += b * Math.exp(-(Math.pow(point[0] - ex, 2.0) + Math.pow(point[1] - ey, 2.0))
                                    / Math.pow(gx * gy, 2.0));
                        }

                        return y;
                    }

                }, params, covariance, dist);

                var yi = 0.0;
                for (var k = 0; k < numgaussians; k++) {
                    final var b = params[k * GAUSS_MULTI_PARAMS];
                    final var ex = params[k * GAUSS_MULTI_PARAMS + 1];
                    final var ey = params[k * GAUSS_MULTI_PARAMS + 2];
                    final var gx = params[k * GAUSS_MULTI_PARAMS + 3];
                    final var gy = params[k * GAUSS_MULTI_PARAMS + 4];
                    yi += b * Math.exp(-(Math.pow(x.getElementAt(i, 0) - ex, 2.0) +
                            Math.pow(x.getElementAt(i, 1) - ey, 2.0)) / Math.pow(gx * gy, 2.0));
                }

                var value = dist.getMean()[0];
                assertEquals(value, yi, SMALL_ABSOLUTE_ERROR);

                assertEquals(1, dist.getCovariance().getRows());
                assertEquals(1, dist.getCovariance().getColumns());

                sigmas[i] = Math.sqrt(dist.getCovariance().getElementAt(0, 0));

                errorRandomizer.setStandardDeviation(Math.max(sigmas[i], Double.MIN_VALUE));

                final var error = errorRandomizer.nextDouble();
                value += error;
                y.setElementAt(i, 0, value);
            }

            final var evaluator = new LevenbergMarquardtMultiVariateFunctionEvaluator() {

                private double[] point;

                private final JacobianEstimator jacobianEstimator =
                        new JacobianEstimator(new MultiVariateFunctionEvaluatorListener() {

                            @Override
                            public void evaluate(
                                    final double[] params, final double[] result) {
                                evaluateParams(point, params, result);
                            }

                            @Override
                            public int getNumberOfVariables() {
                                return 1;
                            }
                        });

                @Override
                public int getNumberOfDimensions() {
                    return NUM_DIMENSIONS;
                }

                @Override
                public int getNumberOfVariables() {
                    return 1;
                }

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
                public void evaluate(
                        final int i, final double[] point, final double[] result, final double[] params,
                        final Matrix jacobian) throws EvaluationException {
                    this.point = point;
                    evaluateParams(point, params, result);
                    jacobianEstimator.jacobian(params, jacobian);
                }

                void evaluateParams(final double[] point, final double[] params, final double[] result) {
                    var y = 0.0;
                    for (var k = 0; k < numgaussians; k++) {
                        final var b = params[k * GAUSS_MULTI_PARAMS];
                        final var ex = params[k * GAUSS_MULTI_PARAMS + 1];
                        final var ey = params[k * GAUSS_MULTI_PARAMS + 2];
                        final var gx = params[k * GAUSS_MULTI_PARAMS + 3];
                        final var gy = params[k * GAUSS_MULTI_PARAMS + 4];
                        y += b * Math.exp(-(Math.pow(point[0] - ex, 2.0) + Math.pow(point[1] - ey, 2.0))
                                / Math.pow(gx * gy, 2.0));
                    }

                    result[0] = y;
                }
            };

            final var fitter = new LevenbergMarquardtMultiVariateFitter(evaluator, x, y, sigmas);
            fitter.setCovarianceAdjusted(true);

            // check default values
            assertNotNull(fitter.getA());
            assertNotNull(fitter.getCovar());
            assertEquals(0.0, fitter.getChisq(), 0.0);
            assertEquals(0.0, fitter.getReducedChisq(), 0.0);
            assertEquals(npoints - numParams, fitter.getChisqDegreesOfFreedom());
            assertEquals(0.0, fitter.getP(), 0.0);
            assertEquals(1.0, fitter.getQ(), 0.0);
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
            assertEquals(fitter.getA().length, numParams);
            var valid = true;
            for (var i = 0; i < numParams; i++) {
                if (Math.abs(fitter.getA()[i] - params[i]) > LARGE_ABSOLUTE_ERROR) {
                    valid = false;
                    break;
                }
                assertEquals(fitter.getA()[i], params[i], LARGE_ABSOLUTE_ERROR);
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

            final var nVars = evaluator.getNumberOfVariables();
            final var invCov = new Matrix(params.length, params.length);
            final var jacobianTrans = new Matrix(params.length, nVars);
            final var jacobian = new Matrix(nVars, params.length);
            final var tmpInvCov = new Matrix(params.length, params.length);
            final var estimatedParams = fitter.getA();
            final var result = new double[nVars];
            var mse2 = 0.0;
            for (var i = 0; i < npoints; i++) {
                x.getSubmatrixAsArray(i, 0, i, evaluator.getNumberOfDimensions() - 1,
                        point);
                evaluator.evaluate(i, point, result, estimatedParams, jacobian);

                jacobian.transpose(jacobianTrans);

                jacobianTrans.multiply(jacobian, tmpInvCov);

                final var w = 1.0 / ((chiSqrDegreesOfFreedom + 1) * sigmas[i] * sigmas[i]);
                tmpInvCov.multiplyByScalar(w);
                invCov.add(tmpInvCov);

                for (var j = 0; j < nVars; j++) {
                    mse2 += Math.pow(y.getElementAt(i, j) - result[j], 2.0) / (npoints - params.length);
                }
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
     * Checks that parameters and their covariance are estimated when fitting a multi variate gaussian and sine function.
     *
     * @throws Throwable if any error occurs.
     */
    @Test
    void fit_whenMultiVariateGaussianAndSine_estimatesParametersAndCovariance() throws Throwable {
        var numValid = 0;
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var errorRandom = new Random(SEED + 1);
        for (var t = 0; t < TIMES; t++) {
            final var npoints = randomizer.nextInt(MIN_POINTS * 100, MAX_POINTS * 100);
            final var numParams = SINE_MULTI_PARAMS;

            final var sigma = randomizer.nextDouble(MIN_SIGMA_VALUE, MAX_SIGMA_VALUE);

            final var params = new double[numParams];
            for (var i = 0; i < numParams; i++) {
                params[i] = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
            }

            final var y = new Matrix(npoints, 2);
            final var x = new Matrix(npoints, 2);
            final var errorRandomizer = new GaussianRandomizer(errorRandom, 0.0, sigma);
            for (var i = 0; i < npoints; i++) {
                final var xi0 = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
                final var xi1 = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
                x.setElementAt(i, 0, xi0);
                x.setElementAt(i, 1, xi1);

                double valueGaussian;
                double valueSine;

                final var b = params[0];
                final var ex = params[1];
                final var ey = params[2];
                final var gx = params[3];
                final var gy = params[4];

                final var error = errorRandomizer.nextDouble();

                valueGaussian = b * Math.exp(-(Math.pow(x.getElementAt(i, 0) - ex, 2.0) +
                        Math.pow(x.getElementAt(i, 1) - ey, 2.0)) / Math.pow(gx * gy, 2.0));
                valueGaussian += error;

                final var amplitude = params[0];
                final var freqx = params[1];
                final var freqy = params[2];
                final var phasex = params[3];
                final var phasey = params[4];

                valueSine = amplitude * Math.sin(freqx * x.getElementAt(i, 0) + phasex) *
                        Math.sin(freqy * x.getElementAt(i, 1) + phasey);
                valueSine += error;

                y.setElementAt(i, 0, valueGaussian);
                y.setElementAt(i, 1, valueSine);
            }

            final var evaluator = new LevenbergMarquardtMultiVariateFunctionEvaluator() {

                private double[] point;

                private final JacobianEstimator jacobianEstimator = new JacobianEstimator(
                        new MultiVariateFunctionEvaluatorListener() {

                            @Override
                            public void evaluate(final double[] params, final double[] result) {
                                evaluateParams(point, params, result);
                            }

                            @Override
                            public int getNumberOfVariables() {
                                return 2;
                            }
                        });

                @Override
                public int getNumberOfDimensions() {
                    return 2;
                }

                @Override
                public int getNumberOfVariables() {
                    return 2;
                }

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
                public void evaluate(
                        final int i, final double[] point, final double[] result, final double[] params,
                        final Matrix jacobian) throws EvaluationException {
                    this.point = point;
                    evaluateParams(point, params, result);
                    jacobianEstimator.jacobian(params, jacobian);
                }

                void evaluateParams(final double[] point, final double[] params, final double[] result) {
                    final var b = params[0];
                    final var ex = params[1];
                    final var ey = params[2];
                    final var gx = params[3];
                    final var gy = params[4];

                    final var amplitude = params[0];
                    final var freqx = params[1];
                    final var freqy = params[2];
                    final var phasex = params[3];
                    final var phasey = params[4];

                    final var valueGaussian = b * Math.exp(-(Math.pow(point[0] - ex, 2.0)
                            + Math.pow(point[1] - ey, 2.0)) / Math.pow(gx * gy, 2.0));

                    final var valueSine = amplitude * Math.sin(freqx * point[0] + phasex)
                            * Math.sin(freqy * point[1] + phasey);

                    result[0] = valueGaussian;
                    result[1] = valueSine;
                }
            };

            final var fitter = new LevenbergMarquardtMultiVariateFitter(evaluator, x, y, sigma);

            // check default values
            assertNotNull(fitter.getA());
            assertNotNull(fitter.getCovar());
            assertEquals(0.0, fitter.getChisq(), 0.0);
            assertEquals(0.0, fitter.getReducedChisq(), 0.0);
            assertEquals(npoints * NUM_VARIABLES - numParams, fitter.getChisqDegreesOfFreedom());
            assertEquals(0.0, fitter.getP(), 0.0);
            assertEquals(1.0, fitter.getQ(), 0.0);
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
            assertEquals(numParams, fitter.getA().length);
            var valid = true;
            for (var i = 0; i < numParams; i++) {
                if (Math.abs(fitter.getA()[i] - params[i]) > LARGE_ABSOLUTE_ERROR) {
                    valid = false;
                    break;
                }
                assertEquals(fitter.getA()[i], params[i], LARGE_ABSOLUTE_ERROR);
            }
            assertNotNull(fitter.getCovar());
            assertEquals(numParams, fitter.getCovar().getRows());
            assertEquals(numParams, fitter.getCovar().getColumns());
            assertTrue(fitter.getChisq() > 0);

            final var chiSqrDegreesOfFreedom = npoints * NUM_VARIABLES - numParams;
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

            final var nVars = evaluator.getNumberOfVariables();
            final var invCov = new Matrix(params.length, params.length);
            final var jacobianTrans = new Matrix(params.length, nVars);
            final var jacobian = new Matrix(nVars, params.length);
            final var tmpInvCov = new Matrix(params.length, params.length);
            final var point = new double[evaluator.getNumberOfDimensions()];
            final var estimatedParams = fitter.getA();
            final var result = new double[nVars];
            var mse2 = 0.0;
            for (var i = 0; i < npoints; i++) {
                x.getSubmatrixAsArray(i, 0, i, evaluator.getNumberOfDimensions() - 1,
                        point);
                evaluator.evaluate(i, point, result, estimatedParams, jacobian);

                jacobian.transpose(jacobianTrans);

                jacobianTrans.multiply(jacobian, tmpInvCov);

                final var w = 1.0 / ((npoints - numParams + 1) * sigma * sigma);
                tmpInvCov.multiplyByScalar(w);
                invCov.add(tmpInvCov);

                for (var j = 0; j < nVars; j++) {
                    mse2 += Math.pow(y.getElementAt(i, j) - result[j], 2.0) / (npoints - params.length);
                }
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
            final var problem = new BlockFittingProblem(SEED + 2L * t, STATISTICS_BLOCK_SIZES,
                    STATISTICS_SAMPLES_PER_BLOCK);
            final var fitter = problem.denseFitter();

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
            final var problem = new BlockFittingProblem(SEED + 2L * t, STATISTICS_BLOCK_SIZES,
                    STATISTICS_SAMPLES_PER_BLOCK);
            final var fitter = problem.denseFitter();
            final var trueParams = problem.trueParams();
            for (var j = problem.offset(0); j < trueParams.length; j++) {
                fitter.hold(j, trueParams[j]);
            }

            fitter.fit();

            assertEquals(problem.y().getRows() * STATISTICS_OUTPUTS - problem.offset(0),
                    fitter.getChisqDegreesOfFreedom());
            statistics.add(fitter.getChisq(), fitter.getChisqDegreesOfFreedom(), fitter.getQ());
        }

        statistics.assertCorrectModel();
    }

    /**
     * Checks that the probability Q is close to zero when the data has a term that the model cannot represent.
     *
     * @throws Exception if the problem cannot be fitted.
     */
    @Test
    void fit_whenModelIsWrong_hasZeroQ() throws Exception {
        final var problem = new BlockFittingProblem(SEED, STATISTICS_BLOCK_SIZES, STATISTICS_SAMPLES_PER_BLOCK);
        final var x = problem.x();
        final var y = new Matrix(problem.y());
        final var sig = problem.sig();
        for (var i = 0; i < y.getRows(); i++) {
            final var term = ChisqStatistics.WRONG_TERM_RATIO * sig[i]
                    * Math.sin(ChisqStatistics.WRONG_TERM_FREQUENCY * x.getElementAt(i, 0));
            for (var n = 0; n < STATISTICS_OUTPUTS; n++) {
                y.setElementAt(i, n, y.getElementAt(i, n) + term);
            }
        }
        final var fitter = problem.denseFitter();
        fitter.setInputData(x, y, sig);

        fitter.fit();

        ChisqStatistics.assertWrongModel(fitter.getChisq(), fitter.getChisqDegreesOfFreedom(), fitter.getQ());
    }

    /**
     * Checks that the degrees of freedom of chi square count every output of every sample.
     *
     * @throws Exception if the problem cannot be fitted.
     */
    @Test
    void getChisqDegreesOfFreedom_whenFunctionHasTwoOutputs_countsEveryOutput() throws Exception {
        final var problem = new BlockFittingProblem(SEED, STATISTICS_BLOCK_SIZES, STATISTICS_SAMPLES_PER_BLOCK);
        final var fitter = problem.denseFitter();

        fitter.fit();

        final var numSamples = STATISTICS_BLOCK_SIZES.length * STATISTICS_SAMPLES_PER_BLOCK;
        assertEquals(numSamples * STATISTICS_OUTPUTS - problem.trueParams().length,
                fitter.getChisqDegreesOfFreedom());
    }

    /**
     * Gets a random number of points.
     *
     * @return random number of points.
     */
    private static int randomPoints() {
        return new UniformRandomizer(new Random(SEED)).nextInt(MIN_POINTS, MAX_POINTS);
    }

    /**
     * Asserts that a fitter has the default configuration.
     *
     * @param fitter fitter to be checked.
     */
    private static void assertDefaultConfiguration(final LevenbergMarquardtMultiVariateFitter fitter) {
        assertEquals(0.0, fitter.getChisq(), 0.0);
        assertEquals(LevenbergMarquardtMultiVariateFitter.DEFAULT_NDONE, fitter.getNdone());
        assertEquals(LevenbergMarquardtMultiVariateFitter.DEFAULT_ITMAX, fitter.getItmax());
        assertEquals(LevenbergMarquardtMultiVariateFitter.DEFAULT_TOL, fitter.getTol(), 0.0);
        assertTrue(fitter.isCovarianceAdjusted());
    }

    /**
     * Asserts the statistics of a fitter.
     *
     * @param fitter             fitter to be checked.
     * @param reducedChisq       expected reduced chi square value.
     * @param degreesOfFreedom   expected chi square degrees of freedom.
     * @param p                  expected probability that chi square can be smaller.
     * @param q                  expected quality measure.
     * @throws MaxIterationsExceededException if probabilities cannot be computed.
     */
    private static void assertStatistics(
            final LevenbergMarquardtMultiVariateFitter fitter, final double reducedChisq,
            final int degreesOfFreedom, final double p, final double q) throws MaxIterationsExceededException {
        assertEquals(reducedChisq, fitter.getReducedChisq(), 0.0);
        assertEquals(degreesOfFreedom, fitter.getChisqDegreesOfFreedom());
        assertEquals(p, fitter.getP(), 0.0);
        assertEquals(q, fitter.getQ(), 0.0);
    }

    /**
     * Asserts that parameters, covariance and alpha matrices of a fitter have the expected size.
     *
     * @param fitter    fitter to be checked.
     * @param numParams expected number of parameters.
     */
    private static void assertEvaluatorSizes(
            final LevenbergMarquardtMultiVariateFitter fitter, final int numParams) {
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
    private static LevenbergMarquardtMultiVariateFunctionEvaluator createEvaluator(final int numParams) {
        return new LevenbergMarquardtMultiVariateFunctionEvaluator() {
            @Override
            public int getNumberOfDimensions() {
                return NUM_DIMENSIONS;
            }

            @Override
            public int getNumberOfVariables() {
                return NUM_VARIABLES;
            }

            @Override
            public double[] createInitialParametersArray() {
                return new double[numParams];
            }

            @Override
            public void evaluate(
                    final int i, final double[] point, final double[] result, final double[] params,
                    final Matrix jacobian) {
                // no action needed
            }
        };
    }
}
