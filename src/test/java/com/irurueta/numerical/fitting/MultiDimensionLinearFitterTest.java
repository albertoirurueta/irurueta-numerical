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

import com.irurueta.algebra.Matrix;
import com.irurueta.algebra.WrongSizeException;
import org.junit.jupiter.api.Test;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertFalse;
import static org.junit.jupiter.api.Assertions.assertNotNull;
import static org.junit.jupiter.api.Assertions.assertNull;
import static org.junit.jupiter.api.Assertions.assertSame;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;
import static org.mockito.Mockito.CALLS_REAL_METHODS;
import static org.mockito.Mockito.mock;
import static org.mockito.Mockito.when;
import static org.mockito.Mockito.withSettings;

/**
 * Unit tests for {@link MultiDimensionLinearFitter}.
 */
class MultiDimensionLinearFitterTest {

    /**
     * Number of samples.
     */
    private static final int NUM_SAMPLES = 4;

    /**
     * Number of dimensions of input points.
     */
    private static final int NUM_DIMENSIONS = 2;

    /**
     * Number of basis functions of the evaluator.
     */
    private static final int NUM_FUNCTIONS = 3;

    /**
     * Standard deviation shared by all samples.
     */
    private static final double SIGMA = 0.5;

    /**
     * Verifies that the empty constructor leaves the fitter without evaluator.
     */
    @Test
    void constructor_whenEmpty_hasNoEvaluator() {
        final var fitter = createFitter();

        assertNull(fitter.getFunctionEvaluator());
        assertFalse(fitter.isReady());
    }

    /**
     * Verifies that the constructor with input data and an array of standard deviations stores the data.
     *
     * @throws WrongSizeException never happens.
     */
    @Test
    void constructor_whenInputDataAndSigmaArray_storesInputData() throws WrongSizeException {
        final var x = new Matrix(NUM_SAMPLES, NUM_DIMENSIONS);
        final var y = new double[NUM_SAMPLES];
        final var sig = new double[NUM_SAMPLES];

        final var fitter = mock(MultiDimensionLinearFitter.class,
                withSettings().useConstructor(x, y, sig).defaultAnswer(CALLS_REAL_METHODS));

        assertSame(x, fitter.getX());
        assertSame(y, fitter.getY());
        assertSame(sig, fitter.getSig());
        assertNull(fitter.getFunctionEvaluator());
    }

    /**
     * Verifies that the constructor with input data and a single standard deviation stores the data.
     *
     * @throws WrongSizeException never happens.
     */
    @Test
    void constructor_whenInputDataAndSingleSigma_storesInputData() throws WrongSizeException {
        final var x = new Matrix(NUM_SAMPLES, NUM_DIMENSIONS);
        final var y = new double[NUM_SAMPLES];

        final var fitter = mock(MultiDimensionLinearFitter.class,
                withSettings().useConstructor(x, y, SIGMA).defaultAnswer(CALLS_REAL_METHODS));

        assertSame(x, fitter.getX());
        assertSame(y, fitter.getY());
        assertEquals(SIGMA, fitter.getSig()[0], 0.0);
        assertNull(fitter.getFunctionEvaluator());
    }

    /**
     * Verifies that the constructor with an evaluator initializes the result arrays.
     */
    @Test
    void constructor_whenEvaluator_initializesResultArrays() {
        final var evaluator = createEvaluator(NUM_FUNCTIONS);

        final var fitter = mock(MultiDimensionLinearFitter.class,
                withSettings().useConstructor(evaluator).defaultAnswer(CALLS_REAL_METHODS));

        assertSame(evaluator, fitter.getFunctionEvaluator());
        assertEquals(NUM_FUNCTIONS, fitter.ma);
        assertEquals(NUM_FUNCTIONS, fitter.afunc.length);
        assertEquals(NUM_FUNCTIONS, fitter.getA().length);
        assertEquals(NUM_FUNCTIONS, fitter.getCovar().getRows());
        assertEquals(NUM_FUNCTIONS, fitter.getCovar().getColumns());
    }

    /**
     * Verifies that the constructor with evaluator, input data and an array of standard deviations stores
     * everything.
     *
     * @throws WrongSizeException never happens.
     */
    @Test
    void constructor_whenEvaluatorInputDataAndSigmaArray_storesEverything() throws WrongSizeException {
        final var evaluator = createEvaluator(NUM_FUNCTIONS);
        final var x = new Matrix(NUM_SAMPLES, NUM_DIMENSIONS);
        final var y = new double[NUM_SAMPLES];
        final var sig = new double[NUM_SAMPLES];

        final var fitter = mock(MultiDimensionLinearFitter.class,
                withSettings().useConstructor(evaluator, x, y, sig).defaultAnswer(CALLS_REAL_METHODS));

        assertSame(evaluator, fitter.getFunctionEvaluator());
        assertSame(x, fitter.getX());
        assertSame(y, fitter.getY());
        assertSame(sig, fitter.getSig());
        assertEquals(NUM_FUNCTIONS, fitter.ma);
        assertTrue(fitter.isReady());
    }

    /**
     * Verifies that the constructor with evaluator, input data and a single standard deviation stores everything.
     *
     * @throws WrongSizeException never happens.
     */
    @Test
    void constructor_whenEvaluatorInputDataAndSingleSigma_storesEverything() throws WrongSizeException {
        final var evaluator = createEvaluator(NUM_FUNCTIONS);
        final var x = new Matrix(NUM_SAMPLES, NUM_DIMENSIONS);
        final var y = new double[NUM_SAMPLES];

        final var fitter = mock(MultiDimensionLinearFitter.class,
                withSettings().useConstructor(evaluator, x, y, SIGMA).defaultAnswer(CALLS_REAL_METHODS));

        assertSame(evaluator, fitter.getFunctionEvaluator());
        assertSame(x, fitter.getX());
        assertSame(y, fitter.getY());
        assertEquals(SIGMA, fitter.getSig()[0], 0.0);
        assertEquals(NUM_FUNCTIONS, fitter.ma);
        assertTrue(fitter.isReady());
    }

    /**
     * Verifies that setting an evaluator initializes the result arrays.
     *
     * @throws FittingException never happens.
     */
    @Test
    void setFunctionEvaluator_whenValidEvaluator_initializesResultArrays() throws FittingException {
        final var fitter = createFitter();
        final var evaluator = createEvaluator(NUM_FUNCTIONS);

        fitter.setFunctionEvaluator(evaluator);

        assertSame(evaluator, fitter.getFunctionEvaluator());
        assertEquals(NUM_FUNCTIONS, fitter.ma);
        assertNotNull(fitter.afunc);
        assertEquals(NUM_FUNCTIONS, fitter.getA().length);
        assertEquals(NUM_FUNCTIONS, fitter.getCovar().getRows());
    }

    /**
     * Verifies that setting a null evaluator removes it without touching result arrays.
     *
     * @throws FittingException never happens.
     */
    @Test
    void setFunctionEvaluator_whenNull_removesEvaluator() throws FittingException {
        final var fitter = createFitter();

        fitter.setFunctionEvaluator(null);

        assertNull(fitter.getFunctionEvaluator());
        assertNull(fitter.getA());
        assertNull(fitter.getCovar());
    }

    /**
     * Verifies that an evaluator returning an empty result array is reported as a fitting failure.
     */
    @Test
    void setFunctionEvaluator_whenEmptyResultArray_throwsFittingException() {
        final var fitter = createFitter();
        final var evaluator = createEvaluator(0);

        assertThrows(FittingException.class, () -> fitter.setFunctionEvaluator(evaluator));
    }

    /**
     * Verifies that the fitter is not ready without evaluator.
     *
     * @throws WrongSizeException never happens.
     */
    @Test
    void isReady_whenNoEvaluator_returnsFalse() throws WrongSizeException {
        final var fitter = createFitter();
        fitter.setInputData(new Matrix(NUM_SAMPLES, NUM_DIMENSIONS), new double[NUM_SAMPLES], SIGMA);

        assertFalse(fitter.isReady());
    }

    /**
     * Verifies that the fitter is not ready without input data.
     *
     * @throws FittingException never happens.
     */
    @Test
    void isReady_whenNoInputData_returnsFalse() throws FittingException {
        final var fitter = createFitter();
        fitter.setFunctionEvaluator(createEvaluator(NUM_FUNCTIONS));

        assertFalse(fitter.isReady());
    }

    /**
     * Verifies that the fitter is ready when evaluator and input data are consistent.
     *
     * @throws FittingException   never happens.
     * @throws WrongSizeException never happens.
     */
    @Test
    void isReady_whenEvaluatorAndInputData_returnsTrue() throws FittingException, WrongSizeException {
        final var fitter = createFitter();
        fitter.setFunctionEvaluator(createEvaluator(NUM_FUNCTIONS));
        fitter.setInputData(new Matrix(NUM_SAMPLES, NUM_DIMENSIONS), new double[NUM_SAMPLES], SIGMA);

        assertTrue(fitter.isReady());
    }

    /**
     * Verifies that the fitter is not ready when the number of columns differs from the evaluator dimensions.
     *
     * @throws FittingException   never happens.
     * @throws WrongSizeException never happens.
     */
    @Test
    void isReady_whenColumnsMismatchDimensions_returnsFalse() throws FittingException, WrongSizeException {
        final var fitter = createFitter();
        fitter.setFunctionEvaluator(createEvaluator(NUM_FUNCTIONS));
        fitter.setInputData(new Matrix(NUM_SAMPLES, NUM_DIMENSIONS + 1), new double[NUM_SAMPLES], SIGMA);

        assertFalse(fitter.isReady());
    }

    /**
     * Verifies that the fitter is not ready when the number of rows differs from the number of outputs.
     *
     * @throws FittingException   never happens.
     * @throws WrongSizeException never happens.
     */
    @Test
    void isReady_whenRowsMismatchOutputs_returnsFalse() throws FittingException, WrongSizeException {
        final var fitter = createFitter();
        fitter.setFunctionEvaluator(createEvaluator(NUM_FUNCTIONS));
        fitter.x = new Matrix(NUM_SAMPLES, NUM_DIMENSIONS);
        fitter.y = new double[NUM_SAMPLES + 1];

        assertFalse(fitter.isReady());
    }

    /**
     * Creates a fitter by mocking the abstract class and calling its real methods.
     *
     * @return a fitter.
     */
    private static MultiDimensionLinearFitter createFitter() {
        return mock(MultiDimensionLinearFitter.class,
                withSettings().useConstructor().defaultAnswer(CALLS_REAL_METHODS));
    }

    /**
     * Creates a mocked evaluator returning result arrays of the given size.
     *
     * @param numFunctions number of basis functions.
     * @return a mocked evaluator.
     */
    private static LinearFitterMultiDimensionFunctionEvaluator createEvaluator(final int numFunctions) {
        final var evaluator = mock(LinearFitterMultiDimensionFunctionEvaluator.class);
        when(evaluator.getNumberOfDimensions()).thenReturn(NUM_DIMENSIONS);
        when(evaluator.createResultArray()).thenAnswer(invocation -> new double[numFunctions]);
        return evaluator;
    }
}
