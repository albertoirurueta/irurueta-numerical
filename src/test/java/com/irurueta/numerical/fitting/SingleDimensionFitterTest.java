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

import java.util.Arrays;

import static org.junit.jupiter.api.Assertions.assertArrayEquals;
import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertFalse;
import static org.junit.jupiter.api.Assertions.assertNull;
import static org.junit.jupiter.api.Assertions.assertSame;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.mockito.Mockito.CALLS_REAL_METHODS;
import static org.mockito.Mockito.mock;
import static org.mockito.Mockito.withSettings;

/**
 * Unit tests for {@link SingleDimensionFitter}.
 */
class SingleDimensionFitterTest {

    /**
     * Number of samples.
     */
    private static final int NUM_SAMPLES = 4;

    /**
     * Number of fitted parameters.
     */
    private static final int NUM_PARAMS = 2;

    /**
     * Standard deviation shared by all samples.
     */
    private static final double SIGMA = 0.5;

    /**
     * Value used to fill fitted parameters.
     */
    private static final double PARAM_VALUE = 1.5;

    /**
     * Verifies that the empty constructor leaves the fitter without data.
     */
    @Test
    void constructor_whenEmpty_hasNoData() {
        final var fitter = createFitter();

        assertNull(fitter.getX());
        assertNull(fitter.getY());
        assertNull(fitter.getSig());
        assertNull(fitter.getA());
        assertNull(fitter.getCovar());
        assertEquals(0.0, fitter.getChisq(), 0.0);
        assertEquals(0, fitter.ndat);
    }

    /**
     * Verifies that the constructor with an array of standard deviations stores the data.
     */
    @Test
    void constructor_whenSigmaArray_storesInputData() {
        final var x = new double[NUM_SAMPLES];
        final var y = new double[NUM_SAMPLES];
        final var sig = new double[NUM_SAMPLES];

        final var fitter = mock(SingleDimensionFitter.class,
                withSettings().useConstructor(x, y, sig).defaultAnswer(CALLS_REAL_METHODS));

        assertSame(x, fitter.getX());
        assertSame(y, fitter.getY());
        assertSame(sig, fitter.getSig());
        assertEquals(NUM_SAMPLES, fitter.ndat);
    }

    /**
     * Verifies that the constructor with a single standard deviation stores the data.
     */
    @Test
    void constructor_whenSingleSigma_storesInputData() {
        final var x = new double[NUM_SAMPLES];
        final var y = new double[NUM_SAMPLES];

        final var fitter = mock(SingleDimensionFitter.class,
                withSettings().useConstructor(x, y, SIGMA).defaultAnswer(CALLS_REAL_METHODS));

        assertSame(x, fitter.getX());
        assertSame(y, fitter.getY());
        assertEquals(NUM_SAMPLES, fitter.getSig().length);
        assertEquals(SIGMA, fitter.getSig()[0], 0.0);
        assertEquals(NUM_SAMPLES, fitter.ndat);
    }

    /**
     * Verifies that input data with an array of standard deviations is stored.
     */
    @Test
    void setInputData_whenSigmaArray_storesInputData() {
        final var fitter = createFitter();
        final var x = new double[NUM_SAMPLES];
        final var y = new double[NUM_SAMPLES];
        final var sig = new double[NUM_SAMPLES];

        fitter.setInputData(x, y, sig);

        assertSame(x, fitter.getX());
        assertSame(y, fitter.getY());
        assertSame(sig, fitter.getSig());
        assertEquals(NUM_SAMPLES, fitter.ndat);
    }

    /**
     * Verifies that an array of standard deviations of a different length is rejected.
     */
    @Test
    void setInputData_whenSigmaArrayLengthMismatch_throwsIllegalArgumentException() {
        final var fitter = createFitter();
        final var x = new double[NUM_SAMPLES];
        final var y = new double[NUM_SAMPLES];
        final var sig = new double[NUM_SAMPLES + 1];

        assertThrows(IllegalArgumentException.class, () -> fitter.setInputData(x, y, sig));
    }

    /**
     * Verifies that inputs and outputs of different lengths are rejected when using an array of standard
     * deviations.
     */
    @Test
    void setInputData_whenSigmaArrayAndXYLengthMismatch_throwsIllegalArgumentException() {
        final var fitter = createFitter();
        final var x = new double[NUM_SAMPLES + 1];
        final var y = new double[NUM_SAMPLES];
        final var sig = new double[NUM_SAMPLES];

        assertThrows(IllegalArgumentException.class, () -> fitter.setInputData(x, y, sig));
    }

    /**
     * Verifies that input data with a single standard deviation fills every sample.
     */
    @Test
    void setInputData_whenSingleSigma_fillsStandardDeviations() {
        final var fitter = createFitter();
        final var x = new double[NUM_SAMPLES];
        final var y = new double[NUM_SAMPLES];

        fitter.setInputData(x, y, SIGMA);

        final var expected = new double[NUM_SAMPLES];
        Arrays.fill(expected, SIGMA);
        assertSame(x, fitter.getX());
        assertSame(y, fitter.getY());
        assertArrayEquals(expected, fitter.getSig(), 0.0);
        assertEquals(NUM_SAMPLES, fitter.ndat);
    }

    /**
     * Verifies that inputs and outputs of different lengths are rejected when using a single standard deviation.
     */
    @Test
    void setInputData_whenSingleSigmaAndXYLengthMismatch_throwsIllegalArgumentException() {
        final var fitter = createFitter();
        final var x = new double[NUM_SAMPLES + 1];
        final var y = new double[NUM_SAMPLES];

        assertThrows(IllegalArgumentException.class, () -> fitter.setInputData(x, y, SIGMA));
    }

    /**
     * Verifies that setting input data with an array of standard deviations discards an available result.
     */
    @Test
    void setInputData_whenSigmaArrayAndResultIsAvailable_discardsResult() {
        final var fitter = createFitter();
        fitter.resultAvailable = true;

        fitter.setInputData(new double[NUM_SAMPLES], new double[NUM_SAMPLES], new double[NUM_SAMPLES]);

        assertFalse(fitter.isResultAvailable());
    }

    /**
     * Verifies that setting input data with a single standard deviation discards an available result.
     */
    @Test
    void setInputData_whenSingleSigmaAndResultIsAvailable_discardsResult() {
        final var fitter = createFitter();
        fitter.resultAvailable = true;

        fitter.setInputData(new double[NUM_SAMPLES], new double[NUM_SAMPLES], SIGMA);

        assertFalse(fitter.isResultAvailable());
    }

    /**
     * Verifies that fitted parameters, covariance and chi square are exposed.
     *
     * @throws WrongSizeException never happens.
     */
    @Test
    void getters_whenResultFieldsSet_returnThem() throws WrongSizeException {
        final var fitter = createFitter();
        final var params = new double[NUM_PARAMS];
        params[0] = PARAM_VALUE;
        final var covar = new Matrix(NUM_PARAMS, NUM_PARAMS);
        fitter.a = params;
        fitter.covar = covar;
        fitter.chisq = SIGMA;

        assertSame(params, fitter.getA());
        assertSame(covar, fitter.getCovar());
        assertEquals(SIGMA, fitter.getChisq(), 0.0);
    }

    /**
     * Creates a fitter by mocking the abstract class and calling its real methods.
     *
     * @return a fitter.
     */
    private static SingleDimensionFitter createFitter() {
        return mock(SingleDimensionFitter.class, withSettings().useConstructor().defaultAnswer(CALLS_REAL_METHODS));
    }
}
