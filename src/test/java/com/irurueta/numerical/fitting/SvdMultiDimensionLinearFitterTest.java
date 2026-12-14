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
import com.irurueta.algebra.WrongSizeException;
import com.irurueta.numerical.NotReadyException;
import com.irurueta.statistics.GaussianRandomizer;
import com.irurueta.statistics.UniformRandomizer;
import org.junit.jupiter.api.Test;

import java.util.Random;

import static org.junit.jupiter.api.Assertions.*;

/**
 * Unit tests for {@link SvdMultiDimensionLinearFitter}.
 */
class SvdMultiDimensionLinearFitterTest {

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
     * Number of parameters for functions like: a*1 + b*x + c*y + d*x*y + e*x^2 + f*y^2.
     */
    private static final int NUM_QUADRATIC_PARAMS = 6;

    /**
     * Number of times a test is repeated to avoid random failures.
     */
    private static final int TIMES = 10;

    /**
     * Number of dimensions of the input data.
     */
    private static final int NUM_DIMENSIONS = 2;

    /**
     * Number of dimensions that does not match the input data.
     */
    private static final int BAD_NUM_DIMENSIONS = 3;

    /**
     * Constant standard deviation used for input data.
     */
    private static final double CONSTANT_SIGMA = 1.0;

    /**
     * Custom tolerance used to check the tolerance setter.
     */
    private static final double CUSTOM_TOL = 1e-3;
    /**
     * Seed of the random generators used by these tests, so that they are reproducible.
     */
    private static final long SEED = 7_930_438_068L;

    /**
     * Checks that the constructor without arguments leaves the fitter with default values.
     */
    @Test
    void constructor_whenNoArguments_setsDefaultValues() {
        final var fitter = new SvdMultiDimensionLinearFitter();

        assertNull(fitter.getFunctionEvaluator());
        assertNull(fitter.getX());
        assertNull(fitter.getY());
        assertNull(fitter.getSig());
        assertFalse(fitter.isReady());
        assertEquals(SvdMultiDimensionLinearFitter.DEFAULT_TOL, fitter.getTol(), 0.0);
    }

    /**
     * Checks that the constructor with input data keeps the provided values.
     *
     * @throws WrongSizeException if matrices cannot be created.
     */
    @Test
    void constructor_whenInputData_setsInputData() throws WrongSizeException {
        final var nPoints = randomPoints();
        final var x = new Matrix(nPoints, NUM_DIMENSIONS);
        final var y = new double[nPoints];
        final var sig = new double[nPoints];

        final var fitter = new SvdMultiDimensionLinearFitter(x, y, sig);

        assertNull(fitter.getFunctionEvaluator());
        assertSame(x, fitter.getX());
        assertSame(y, fitter.getY());
        assertSame(sig, fitter.getSig());
        assertFalse(fitter.isReady());
        assertEquals(SvdMultiDimensionLinearFitter.DEFAULT_TOL, fitter.getTol(), 0.0);
    }

    /**
     * Checks that the constructor with input data throws when sizes differ.
     *
     * @throws WrongSizeException if matrices cannot be created.
     */
    @Test
    void constructor_whenInputDataWithDifferentSizes_throwsIllegalArgumentException() throws WrongSizeException {
        final var nPoints = randomPoints();
        final var x = new Matrix(nPoints, NUM_DIMENSIONS);
        final var y = new double[nPoints];
        final var sig = new double[nPoints];
        final var shortX = new Matrix(nPoints - 1, NUM_DIMENSIONS);
        final var shortY = new double[nPoints - 1];
        final var shortSig = new double[nPoints - 1];

        assertThrows(IllegalArgumentException.class, () -> new SvdMultiDimensionLinearFitter(shortX, y, sig));
        assertThrows(IllegalArgumentException.class, () -> new SvdMultiDimensionLinearFitter(x, shortY, sig));
        assertThrows(IllegalArgumentException.class, () -> new SvdMultiDimensionLinearFitter(x, y, shortSig));
    }

    /**
     * Checks that the constructor with input data and constant sigma fills sigmas with the constant value.
     *
     * @throws WrongSizeException if matrices cannot be created.
     */
    @Test
    void constructor_whenConstantSigma_setsInputDataAndConstantSigmas() throws WrongSizeException {
        final var nPoints = randomPoints();
        final var x = new Matrix(nPoints, NUM_DIMENSIONS);
        final var y = new double[nPoints];

        final var fitter = new SvdMultiDimensionLinearFitter(x, y, CONSTANT_SIGMA);

        assertNull(fitter.getFunctionEvaluator());
        assertSame(x, fitter.getX());
        assertSame(y, fitter.getY());
        assertNotNull(fitter.getSig());
        for (var i = 0; i < fitter.getSig().length; i++) {
            assertEquals(CONSTANT_SIGMA, fitter.getSig()[i], 0.0);
        }
        assertFalse(fitter.isReady());
        assertEquals(SvdMultiDimensionLinearFitter.DEFAULT_TOL, fitter.getTol(), 0.0);
    }

    /**
     * Checks that the constructor with input data and constant sigma throws when sizes differ.
     *
     * @throws WrongSizeException if matrices cannot be created.
     */
    @Test
    void constructor_whenConstantSigmaAndDifferentSizes_throwsIllegalArgumentException() throws WrongSizeException {
        final var nPoints = randomPoints();
        final var x = new Matrix(nPoints, NUM_DIMENSIONS);
        final var y = new double[nPoints];
        final var shortX = new Matrix(nPoints - 1, NUM_DIMENSIONS);
        final var shortY = new double[nPoints - 1];

        assertThrows(IllegalArgumentException.class,
                () -> new SvdMultiDimensionLinearFitter(shortX, y, CONSTANT_SIGMA));
        assertThrows(IllegalArgumentException.class,
                () -> new SvdMultiDimensionLinearFitter(x, shortY, CONSTANT_SIGMA));
    }

    /**
     * Checks that the constructor with an evaluator keeps the evaluator and has no input data.
     *
     * @throws FittingException if fitting fails.
     */
    @Test
    void constructor_whenEvaluator_setsEvaluator() throws FittingException {
        final var evaluator = createEvaluator(randomPoints(), NUM_DIMENSIONS);

        final var fitter = new SvdMultiDimensionLinearFitter(evaluator);

        assertSame(evaluator, fitter.getFunctionEvaluator());
        assertNull(fitter.getX());
        assertNull(fitter.getY());
        assertNull(fitter.getSig());
        assertFalse(fitter.isReady());
        assertEquals(SvdSingleDimensionLinearFitter.DEFAULT_TOL, fitter.getTol(), 0.0);
    }

    /**
     * Checks that the constructor with an evaluator and input data leaves the fitter ready.
     *
     * @throws FittingException if fitting fails.
     * @throws WrongSizeException if matrices cannot be created.
     */
    @Test
    void constructor_whenEvaluatorAndInputData_setsValuesAndIsReady() throws FittingException, WrongSizeException {
        final var nPoints = randomPoints();
        final var evaluator = createEvaluator(nPoints, NUM_DIMENSIONS);
        final var x = new Matrix(nPoints, NUM_DIMENSIONS);
        final var y = new double[nPoints];
        final var sig = new double[nPoints];

        final var fitter = new SvdMultiDimensionLinearFitter(evaluator, x, y, sig);

        assertSame(evaluator, fitter.getFunctionEvaluator());
        assertSame(x, fitter.getX());
        assertSame(y, fitter.getY());
        assertSame(sig, fitter.getSig());
        assertTrue(fitter.isReady());
        assertEquals(SvdSingleDimensionLinearFitter.DEFAULT_TOL, fitter.getTol(), 0.0);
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
        final var evaluator = createEvaluator(nPoints, NUM_DIMENSIONS);
        final var x = new Matrix(nPoints, NUM_DIMENSIONS);
        final var y = new double[nPoints];
        final var sig = new double[nPoints];
        final var shortX = new Matrix(nPoints - 1, NUM_DIMENSIONS);
        final var shortY = new double[nPoints - 1];
        final var shortSig = new double[nPoints - 1];

        assertThrows(IllegalArgumentException.class,
                () -> new SvdMultiDimensionLinearFitter(evaluator, shortX, y, sig));
        assertThrows(IllegalArgumentException.class,
                () -> new SvdMultiDimensionLinearFitter(evaluator, x, shortY, sig));
        assertThrows(IllegalArgumentException.class,
                () -> new SvdMultiDimensionLinearFitter(evaluator, x, y, shortSig));
    }

    /**
     * Checks that the constructor with an evaluator, input data and constant sigma fills sigmas with the constant.
     *
     * @throws FittingException if fitting fails.
     * @throws WrongSizeException if matrices cannot be created.
     */
    @Test
    void constructor_whenEvaluatorAndConstantSigma_setsValuesAndConstantSigmas()
            throws FittingException, WrongSizeException {
        final var nPoints = randomPoints();
        final var evaluator = createEvaluator(nPoints, NUM_DIMENSIONS);
        final var x = new Matrix(nPoints, NUM_DIMENSIONS);
        final var y = new double[nPoints];

        final var fitter = new SvdMultiDimensionLinearFitter(evaluator, x, y, CONSTANT_SIGMA);

        assertSame(evaluator, fitter.getFunctionEvaluator());
        assertSame(x, fitter.getX());
        assertSame(y, fitter.getY());
        assertNotNull(fitter.getSig());
        for (var i = 0; i < fitter.getSig().length; i++) {
            assertEquals(CONSTANT_SIGMA, fitter.getSig()[i], 0.0);
        }
        assertTrue(fitter.isReady());
        assertEquals(SvdMultiDimensionLinearFitter.DEFAULT_TOL, fitter.getTol(), 0.0);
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
        final var evaluator = createEvaluator(nPoints, NUM_DIMENSIONS);
        final var x = new Matrix(nPoints, NUM_DIMENSIONS);
        final var y = new double[nPoints];
        final var shortX = new Matrix(nPoints - 1, NUM_DIMENSIONS);
        final var shortY = new double[nPoints - 1];

        assertThrows(IllegalArgumentException.class,
                () -> new SvdMultiDimensionLinearFitter(evaluator, shortX, y, CONSTANT_SIGMA));
        assertThrows(IllegalArgumentException.class,
                () -> new SvdMultiDimensionLinearFitter(evaluator, x, shortY, CONSTANT_SIGMA));
    }

    /**
     * Checks that a new fitter has no function evaluator.
     */
    @Test
    void getFunctionEvaluator_whenDefault_returnsNull() {
        final var fitter = new SvdMultiDimensionLinearFitter();

        assertNull(fitter.getFunctionEvaluator());
    }

    /**
     * Checks that a function evaluator can be set.
     *
     * @throws FittingException if fitting fails.
     */
    @Test
    void setFunctionEvaluator_whenValidEvaluator_updatesEvaluator() throws FittingException {
        final var fitter = new SvdMultiDimensionLinearFitter();
        final var evaluator = createEvaluator(randomPoints(), NUM_DIMENSIONS);

        fitter.setFunctionEvaluator(evaluator);

        assertSame(evaluator, fitter.getFunctionEvaluator());
    }

    /**
     * Checks that a new fitter has no input data.
     */
    @Test
    void getX_whenDefault_returnsNull() {
        final var fitter = new SvdMultiDimensionLinearFitter();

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
        final var fitter = new SvdMultiDimensionLinearFitter();

        final var x = new Matrix(nPoints, NUM_DIMENSIONS);
        final var y = new double[nPoints];
        final var sig = new double[nPoints];

        fitter.setInputData(x, y, sig);

        assertSame(x, fitter.getX());
        assertSame(y, fitter.getY());
        assertSame(sig, fitter.getSig());
    }

    /**
     * Checks that setting input data with different sizes throws.
     *
     * @throws WrongSizeException if matrices cannot be created.
     */
    @Test
    void setInputData_whenDifferentSizes_throwsIllegalArgumentException() throws WrongSizeException {
        final var nPoints = randomPoints();
        final var fitter = new SvdMultiDimensionLinearFitter();

        final var x = new Matrix(nPoints, NUM_DIMENSIONS);
        final var y = new double[nPoints];
        final var sig = new double[nPoints];
        final var wrongX = new Matrix(nPoints - 1, NUM_DIMENSIONS);
        final var wrongY = new double[nPoints - 1];
        final var wrongSig = new double[nPoints - 1];

        assertThrows(IllegalArgumentException.class, () -> fitter.setInputData(wrongX, y, sig));
        assertThrows(IllegalArgumentException.class, () -> fitter.setInputData(x, wrongY, sig));
        assertThrows(IllegalArgumentException.class, () -> fitter.setInputData(x, y, wrongSig));
    }

    /**
     * Checks that a new fitter has no sigmas.
     */
    @Test
    void getSig_whenDefault_returnsNull() {
        final var fitter = new SvdMultiDimensionLinearFitter();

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
        final var fitter = new SvdMultiDimensionLinearFitter();

        final var x = new Matrix(nPoints, NUM_DIMENSIONS);
        final var y = new double[nPoints];

        fitter.setInputData(x, y, CONSTANT_SIGMA);

        assertSame(x, fitter.getX());
        assertSame(y, fitter.getY());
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
        final var fitter = new SvdMultiDimensionLinearFitter();

        final var x = new Matrix(nPoints, NUM_DIMENSIONS);
        final var y = new double[nPoints];
        final var wrongX = new Matrix(nPoints - 1, NUM_DIMENSIONS);
        final var wrongY = new double[nPoints - 1];

        assertThrows(IllegalArgumentException.class, () -> fitter.setInputData(wrongX, y, CONSTANT_SIGMA));
        assertThrows(IllegalArgumentException.class, () -> fitter.setInputData(x, wrongY, CONSTANT_SIGMA));
    }

    /**
     * Checks that a new fitter is not ready.
     */
    @Test
    void isReady_whenDefault_returnsFalse() {
        final var fitter = new SvdMultiDimensionLinearFitter();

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
        final var fitter = new SvdMultiDimensionLinearFitter();

        fitter.setInputData(new Matrix(nPoints, NUM_DIMENSIONS), new double[nPoints], new double[nPoints]);

        assertFalse(fitter.isReady());
    }

    /**
     * Checks that a fitter with input data and a valid function evaluator is ready.
     *
     * @throws FittingException if fitting fails.
     * @throws WrongSizeException if matrices cannot be created.
     */
    @Test
    void isReady_whenInputDataAndEvaluator_returnsTrue() throws FittingException, WrongSizeException {
        final var nPoints = randomPoints();
        final var fitter = new SvdMultiDimensionLinearFitter();

        fitter.setInputData(new Matrix(nPoints, NUM_DIMENSIONS), new double[nPoints], new double[nPoints]);
        fitter.setFunctionEvaluator(createEvaluator(nPoints, NUM_DIMENSIONS));

        assertTrue(fitter.isReady());
    }

    /**
     * Checks that a fitter whose evaluator has a different number of dimensions than the input data is not ready.
     *
     * @throws FittingException if fitting fails.
     * @throws WrongSizeException if matrices cannot be created.
     */
    @Test
    void isReady_whenEvaluatorHasWrongDimensions_returnsFalse() throws FittingException, WrongSizeException {
        final var nPoints = randomPoints();
        final var fitter = new SvdMultiDimensionLinearFitter();

        fitter.setInputData(new Matrix(nPoints, NUM_DIMENSIONS), new double[nPoints], new double[nPoints]);
        fitter.setFunctionEvaluator(createEvaluator(nPoints, BAD_NUM_DIMENSIONS));

        assertFalse(fitter.isReady());
    }

    /**
     * Checks that the default tolerance is used by a new fitter.
     */
    @Test
    void getTol_whenDefault_returnsDefaultValue() {
        final var fitter = new SvdMultiDimensionLinearFitter();

        assertEquals(SvdMultiDimensionLinearFitter.DEFAULT_TOL, fitter.getTol(), 0.0);
    }

    /**
     * Checks that the tolerance can be set.
     */
    @Test
    void setTol_whenValidValue_updatesTolerance() {
        final var fitter = new SvdMultiDimensionLinearFitter();

        fitter.setTol(CUSTOM_TOL);

        assertEquals(CUSTOM_TOL, fitter.getTol(), 0.0);
    }

    /**
     * Checks that parameters of a quadratic function of two variables are estimated.
     *
     * @throws FittingException if it occurs.
     * @throws NotReadyException if it occurs.
     * @throws WrongSizeException if it occurs.
     */
    @Test
    void fit_whenQuadraticFunction_estimatesParameters()
            throws FittingException, NotReadyException, WrongSizeException {

        var numValid = 0;
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var errorRandom = new Random(SEED + 1);
        for (var t = 0; t < TIMES; t++) {
            final var npoints = randomizer.nextInt(MIN_POINTS, MAX_POINTS);

            final var sigma = randomizer.nextDouble(MIN_SIGMA_VALUE, MAX_SIGMA_VALUE);

            final var params = new double[NUM_QUADRATIC_PARAMS];
            for (var i = 0; i < NUM_QUADRATIC_PARAMS; i++) {
                params[i] = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
            }

            final var x = Matrix.createWithUniformRandomValues(npoints, 2, MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
            final var y = new double[npoints];
            final var errorRandomizer = new GaussianRandomizer(errorRandom, 0.0, sigma);
            for (var i = 0; i < npoints; i++) {
                final var x1 = x.getElementAt(i, 0);
                final var x2 = x.getElementAt(i, 1);
                // function is: a*1 + b*x + c*y + d*x*y + e*x^2 + f*y^2
                y[i] = params[0] + params[1] * x1 + params[2] * x2 + params[3] * x1 * x2 + params[4] * x1 * x1
                        + params[5] * x2 * x2;
                final var error = errorRandomizer.nextDouble();
                y[i] += error;
            }

            final var evaluator = new LinearFitterMultiDimensionFunctionEvaluator() {

                @Override
                public int getNumberOfDimensions() {
                    return 2; // x, y coordinates
                }

                @Override
                public double[] createResultArray() {
                    // parameters a, b, c, d, e, f for function:
                    // a + b*x + c*y + d*x*y + e*x*x + f*y*y
                    return new double[NUM_QUADRATIC_PARAMS];
                }

                @Override
                public void evaluate(final double[] point, final double[] result) {
                    final var x = point[0];
                    final var y = point[1];

                    result[0] = 1.0;
                    result[1] = x;
                    result[2] = y;
                    result[3] = x * y;
                    result[4] = x * x;
                    result[5] = y * y;
                }
            };

            final var fitter = new SvdMultiDimensionLinearFitter(evaluator, x, y, 1.0);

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
            assertEquals(NUM_QUADRATIC_PARAMS, fitter.getA().length);

            var failed = false;
            for (var i = 0; i < NUM_QUADRATIC_PARAMS; i++) {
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
     * Gets a random number of points.
     *
     * @return random number of points.
     */
    private static int randomPoints() {
        return new UniformRandomizer(new Random(SEED)).nextInt(MIN_POINTS, MAX_POINTS);
    }

    /**
     * Creates a function evaluator that does not evaluate anything.
     *
     * @param resultSize    size of the arrays of results.
     * @param numDimensions number of dimensions reported by the evaluator.
     * @return created evaluator.
     */
    private static LinearFitterMultiDimensionFunctionEvaluator createEvaluator(
            final int resultSize, final int numDimensions) {
        return new LinearFitterMultiDimensionFunctionEvaluator() {

            @Override
            public int getNumberOfDimensions() {
                return numDimensions;
            }

            @Override
            public double[] createResultArray() {
                return new double[resultSize];
            }

            @Override
            public void evaluate(final double[] point, final double[] result) {
                // no action needed
            }
        };
    }
}
