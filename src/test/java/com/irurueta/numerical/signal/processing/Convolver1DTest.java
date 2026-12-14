/*
 * Copyright (C) 2016 Alberto Irurueta Carro (alberto@irurueta.com)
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
package com.irurueta.numerical.signal.processing;

import com.irurueta.statistics.UniformRandomizer;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.provider.CsvSource;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.api.extension.ExtendWith;
import org.mockito.Mock;
import org.mockito.junit.jupiter.MockitoExtension;

import java.util.Random;

import static org.junit.jupiter.api.Assertions.assertArrayEquals;
import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertFalse;
import static org.junit.jupiter.api.Assertions.assertNull;
import static org.junit.jupiter.api.Assertions.assertSame;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;
import static org.mockito.ArgumentMatchers.anyFloat;
import static org.mockito.Mockito.clearInvocations;
import static org.mockito.Mockito.times;
import static org.mockito.Mockito.verify;
import static org.mockito.Mockito.verifyNoInteractions;

/**
 * Tests for {@link Convolver1D}.
 */
@ExtendWith(MockitoExtension.class)
class Convolver1DTest {

    /**
     * Seed of the random generators used by these tests, so that they are reproducible.
     */
    private static final long SEED = 9_594_171_548L;

    /**
     * Minimum value used to generate random values.
     */
    private static final double MIN_RANDOM_VALUE = -10.0;

    /**
     * Five-sample signal used to check edge handling positions.
     */
    private static final double[] SIGNAL = {1.0, 2.0, 3.0, 4.0, 5.0};

    /**
     * Maximum value used to generate random values.
     */
    private static final double MAX_RANDOM_VALUE = 10.0;

    /**
     * Length of the convolution result for the signal and kernel used in tests.
     */
    private static final int RESULT_LENGTH = 7;

    /**
     * Value used for constant edge handling.
     */
    private static final double CONSTANT_EDGE_VALUE = 10.0;

    /**
     * Kernel center that is out of range for the tested kernels.
     */
    private static final int INVALID_KERNEL_CENTER = 3;

    /**
     * Mocked listener notified during convolutions.
     */
    @Mock
    private Convolver1D.Convolver1DListener listener;

    /**
     * Checks the empty constructor.
     */
    @Test
    void constructor_whenEmpty_setsDefaultValues() {
        final var convolver = new Convolver1D();

        assertNull(convolver.getSignal());
        assertNull(convolver.getKernel());
        assertEquals(0, convolver.getKernelCenter());
        assertEquals(ConvolverEdgeMethod.ZERO_EDGE, convolver.getEdgeMethod());
        assertEquals(0.0, convolver.getConstantValue(), 0.0);
        assertNull(convolver.getListener());
        assertFalse(convolver.isReady());
    }

    /**
     * Checks the constructor with signal and kernel.
     */
    @Test
    void constructor_whenSignalAndKernel_setsValuesAndIsReady() {
        final double[] signal = {1.0, 2.0, 3.0, 4.0, 5.0};
        final double[] kernel = {1.0, 2.0, 1.0};
        final var convolver = new Convolver1D(signal, kernel);

        assertSame(signal, convolver.getSignal());
        assertSame(kernel, convolver.getKernel());
        assertEquals(0, convolver.getKernelCenter());
        assertEquals(ConvolverEdgeMethod.ZERO_EDGE, convolver.getEdgeMethod());
        assertEquals(0.0, convolver.getConstantValue(), 0.0);
        assertNull(convolver.getListener());
        assertTrue(convolver.isReady());
    }

    /**
     * Checks the default signal.
     */
    @Test
    void getSignal_whenDefault_returnsNull() {
        final var convolver = new Convolver1D();

        assertNull(convolver.getSignal());
    }

    /**
     * Checks that a signal can be set.
     */
    @Test
    void setSignal_whenValidValue_updatesValue() {
        final var convolver = new Convolver1D();

        final double[] signal = {1.0, 2.0, 3.0, 4.0, 5.0};
        convolver.setSignal(signal);

        assertSame(convolver.getSignal(), signal);
    }

    /**
     * Checks the default kernel.
     */
    @Test
    void getKernel_whenDefault_returnsNull() {
        final var convolver = new Convolver1D();

        assertNull(convolver.getKernel());
    }

    /**
     * Checks that a kernel can be set.
     */
    @Test
    void setKernel_whenValidValue_updatesValue() {
        final var convolver = new Convolver1D();

        final double[] kernel = {1.0, 2.0, 1.0};
        convolver.setKernel(kernel);

        assertSame(convolver.getKernel(), kernel);
    }

    /**
     * Checks the default kernel center.
     */
    @Test
    void getKernelCenter_whenDefault_returnsZero() {
        final var convolver = new Convolver1D();

        assertEquals(0, convolver.getKernelCenter());
    }

    /**
     * Checks that a kernel center can be set.
     */
    @Test
    void setKernelCenter_whenValidValue_updatesValue() {
        final var convolver = new Convolver1D();

        convolver.setKernelCenter(2);

        assertEquals(2, convolver.getKernelCenter());
    }

    /**
     * Checks that a negative kernel center is rejected.
     */
    @Test
    void setKernelCenter_whenNegative_throwsIllegalArgumentException() {
        final var convolver = new Convolver1D();

        assertThrows(IllegalArgumentException.class, () -> convolver.setKernelCenter(-1));
    }

    /**
     * Checks the default edge method.
     */
    @Test
    void getEdgeMethod_whenDefault_returnsZeroEdge() {
        final var convolver = new Convolver1D();

        assertEquals(ConvolverEdgeMethod.ZERO_EDGE, convolver.getEdgeMethod());
    }

    /**
     * Checks that an edge method can be set.
     */
    @Test
    void setEdgeMethod_whenValidValue_updatesValue() {
        final var convolver = new Convolver1D();

        convolver.setEdgeMethod(ConvolverEdgeMethod.REPEAT_EDGE);

        assertEquals(ConvolverEdgeMethod.REPEAT_EDGE, convolver.getEdgeMethod());
    }

    /**
     * Checks the default constant value.
     */
    @Test
    void getConstantValue_whenDefault_returnsZero() {
        final var convolver = new Convolver1D();

        assertEquals(0.0, convolver.getConstantValue(), 0.0);
    }

    /**
     * Checks that a constant value can be set.
     */
    @Test
    void setConstantValue_whenValidValue_updatesValue() {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var constantValue = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);

        final var convolver = new Convolver1D();

        convolver.setConstantValue(constantValue);

        assertEquals(constantValue, convolver.getConstantValue(), 0.0);
    }

    /**
     * Checks the default listener.
     */
    @Test
    void getListener_whenDefault_returnsNull() {
        final var convolver = new Convolver1D();

        assertNull(convolver.getListener());
    }

    /**
     * Checks that a listener can be set.
     */
    @Test
    void setListener_whenValidValue_updatesValue() {
        final var convolver = new Convolver1D();

        convolver.setListener(listener);

        assertSame(listener, convolver.getListener());
    }

    /**
     * Checks readiness depending on signal, kernel and kernel center.
     */
    @Test
    void isReady_whenSignalKernelAndCenterChange_returnsExpectedValue() {
        final var convolver = new Convolver1D();

        assertFalse(convolver.isReady());

        final double[] signal = {1.0, 2.0, 3.0, 4.0, 5.0};
        convolver.setSignal(signal);

        assertFalse(convolver.isReady());

        final double[] kernel = {1.0, 2.0, 1.0};
        convolver.setKernel(kernel);

        assertTrue(convolver.isReady());

        convolver.setKernelCenter(INVALID_KERNEL_CENTER);

        assertFalse(convolver.isReady());

        convolver.setKernelCenter(2);

        assertTrue(convolver.isReady());
    }

    /**
     * Checks convolution using zero edge handling for every overload.
     */
    @Test
    void convolve_whenZeroEdge_notifiesListenerAndReturnsExpectedResult() {

        final double[] signal = {1.0, 2.0, 3.0, 4.0, 5.0};
        final double[] kernel = {1.0, 2.0, 1.0};

        clearInvocations(listener);

        verifyNoInteractions(listener);

        // test: center = 0, zero edge
        final var result = new double[RESULT_LENGTH];
        Convolver1D.convolve(signal, kernel, 0, ConvolverEdgeMethod.ZERO_EDGE, 0.0, result, listener);

        verifyConvolutionNotified();

        // check correctness
        assertArrayEquals(new double[]{1.0, 4.0, 8.0, 12.0, 16.0, 14.0, 5.0}, result, 0.0);

        // Force IllegalArgumentException
        assertThrows(IllegalArgumentException.class, () -> Convolver1D.convolve(signal, kernel, 0,
                ConvolverEdgeMethod.ZERO_EDGE, 0.0, new double[1], listener));
        assertThrows(IllegalArgumentException.class, () -> Convolver1D.convolve(signal, kernel, INVALID_KERNEL_CENTER,
                ConvolverEdgeMethod.ZERO_EDGE, 0.0, result, listener));

        Convolver1D.convolve(signal, kernel, 0, ConvolverEdgeMethod.ZERO_EDGE, 0.0, result);

        // check correctness
        assertArrayEquals(new double[]{1.0, 4.0, 8.0, 12.0, 16.0, 14.0, 5.0}, result, 0.0);

        verifyConvolutionNotified();

        clearInvocations(listener);

        var result2 = Convolver1D.convolve(signal, kernel, 0, ConvolverEdgeMethod.ZERO_EDGE,
                0.0, listener);

        // check correctness
        assertArrayEquals(new double[]{1.0, 4.0, 8.0, 12.0, 16.0, 14.0, 5.0}, result2, 0.0);

        verifyConvolutionNotified();

        result2 = Convolver1D.convolve(signal, kernel, 0, ConvolverEdgeMethod.ZERO_EDGE, 0.0);

        // check correctness
        assertArrayEquals(new double[]{1.0, 4.0, 8.0, 12.0, 16.0, 14.0, 5.0}, result2, 0.0);

        clearInvocations(listener);

        verifyNoInteractions(listener);

        Convolver1D.convolve(signal, kernel, 0, ConvolverEdgeMethod.ZERO_EDGE, result, listener);

        // check correctness
        assertArrayEquals(new double[]{1.0, 4.0, 8.0, 12.0, 16.0, 14.0, 5.0}, result, 0.0);

        verifyConvolutionNotified();

        clearInvocations(listener);

        Convolver1D.convolve(signal, kernel, 0, ConvolverEdgeMethod.ZERO_EDGE, result);

        // check correctness
        assertArrayEquals(new double[]{1.0, 4.0, 8.0, 12.0, 16.0, 14.0, 5.0}, result, 0.0);

        result2 = Convolver1D.convolve(signal, kernel, 0, ConvolverEdgeMethod.ZERO_EDGE, listener);

        // check correctness
        assertArrayEquals(new double[]{1.0, 4.0, 8.0, 12.0, 16.0, 14.0, 5.0}, result2, 0.0);

        verifyConvolutionNotified();

        clearInvocations(listener);

        result2 = Convolver1D.convolve(signal, kernel, 0, ConvolverEdgeMethod.ZERO_EDGE);

        // check correctness
        assertArrayEquals(new double[]{1.0, 4.0, 8.0, 12.0, 16.0, 14.0, 5.0}, result2, 0.0);

        Convolver1D.convolve(signal, kernel, 0, result, listener);

        // check correctness
        assertArrayEquals(new double[]{1.0, 4.0, 8.0, 12.0, 16.0, 14.0, 5.0}, result, 0.0);

        verifyConvolutionNotified();

        clearInvocations(listener);

        Convolver1D.convolve(signal, kernel, 0, result);

        // check correctness
        assertArrayEquals(new double[]{1.0, 4.0, 8.0, 12.0, 16.0, 14.0, 5.0}, result, 0.0);

        result2 = Convolver1D.convolve(signal, kernel, 0, listener);

        // check correctness
        assertArrayEquals(new double[]{1.0, 4.0, 8.0, 12.0, 16.0, 14.0, 5.0}, result2, 0.0);

        verifyConvolutionNotified();

        clearInvocations(listener);

        result2 = Convolver1D.convolve(signal, kernel, 0);

        // check correctness
        assertArrayEquals(new double[]{1.0, 4.0, 8.0, 12.0, 16.0, 14.0, 5.0}, result2, 0.0);

        Convolver1D.convolve(signal, kernel, result, listener);

        // check correctness
        assertArrayEquals(new double[]{1.0, 4.0, 8.0, 12.0, 16.0, 14.0, 5.0}, result, 0.0);

        verifyConvolutionNotified();

        clearInvocations(listener);

        Convolver1D.convolve(signal, kernel, result);

        // check correctness
        assertArrayEquals(new double[]{1.0, 4.0, 8.0, 12.0, 16.0, 14.0, 5.0}, result, 0.0);

        result2 = Convolver1D.convolve(signal, kernel, listener);

        // check correctness
        assertArrayEquals(new double[]{1.0, 4.0, 8.0, 12.0, 16.0, 14.0, 5.0}, result2, 0.0);

        verifyConvolutionNotified();

        clearInvocations(listener);

        result2 = Convolver1D.convolve(signal, kernel);

        // check correctness
        assertArrayEquals(new double[]{1.0, 4.0, 8.0, 12.0, 16.0, 14.0, 5.0}, result2, 0.0);

        final var convolver = new Convolver1D(signal, kernel);
        convolver.setListener(listener);
        convolver.convolve(result);

        // check correctness
        assertArrayEquals(new double[]{1.0, 4.0, 8.0, 12.0, 16.0, 14.0, 5.0}, result, 0.0);

        verifyConvolutionNotified();

        clearInvocations(listener);

        result2 = convolver.convolve();

        // check correctness
        assertArrayEquals(new double[]{1.0, 4.0, 8.0, 12.0, 16.0, 14.0, 5.0}, result2, 0.0);

        verifyConvolutionNotified();

        clearInvocations(listener);


        // test: center = 1, zero edge
        Convolver1D.convolve(signal, kernel, 1, ConvolverEdgeMethod.ZERO_EDGE, 0.0, result, listener);

        // check correctness
        assertArrayEquals(new double[]{0.0, 1.0, 4.0, 8.0, 12.0, 16.0, 14.0}, result, 0.0);

        verifyConvolutionNotified();

        clearInvocations(listener);

        Convolver1D.convolve(signal, kernel, 1, ConvolverEdgeMethod.ZERO_EDGE, 0.0, result);

        // check correctness
        assertArrayEquals(new double[]{0.0, 1.0, 4.0, 8.0, 12.0, 16.0, 14.0},
                result, 0.0);


        result2 = Convolver1D.convolve(signal, kernel, 1, ConvolverEdgeMethod.ZERO_EDGE, 0.0, listener);

        // check correctness
        assertArrayEquals(new double[]{0.0, 1.0, 4.0, 8.0, 12.0, 16.0, 14.0}, result2, 0.0);

        verifyConvolutionNotified();

        clearInvocations(listener);

        result2 = Convolver1D.convolve(signal, kernel, 1, ConvolverEdgeMethod.ZERO_EDGE, 0.0);

        // check correctness
        assertArrayEquals(new double[]{0.0, 1.0, 4.0, 8.0, 12.0, 16.0, 14.0}, result2, 0.0);

        Convolver1D.convolve(signal, kernel, 1, ConvolverEdgeMethod.ZERO_EDGE, result, listener);

        // check correctness
        assertArrayEquals(new double[]{0.0, 1.0, 4.0, 8.0, 12.0, 16.0, 14.0}, result, 0.0);

        verifyConvolutionNotified();

        clearInvocations(listener);

        Convolver1D.convolve(signal, kernel, 1, ConvolverEdgeMethod.ZERO_EDGE, result);

        // check correctness
        assertArrayEquals(new double[]{0.0, 1.0, 4.0, 8.0, 12.0, 16.0, 14.0}, result, 0.0);

        result2 = Convolver1D.convolve(signal, kernel, 1, ConvolverEdgeMethod.ZERO_EDGE, listener);

        // check correctness
        assertArrayEquals(new double[]{0.0, 1.0, 4.0, 8.0, 12.0, 16.0, 14.0}, result2, 0.0);

        verifyConvolutionNotified();

        clearInvocations(listener);

        result2 = Convolver1D.convolve(signal, kernel, 1, ConvolverEdgeMethod.ZERO_EDGE);

        // check correctness
        assertArrayEquals(new double[]{0.0, 1.0, 4.0, 8.0, 12.0, 16.0, 14.0}, result2, 0.0);

        Convolver1D.convolve(signal, kernel, 1, result, listener);

        // check correctness
        assertArrayEquals(new double[]{0.0, 1.0, 4.0, 8.0, 12.0, 16.0, 14.0}, result, 0.0);

        verifyConvolutionNotified();

        clearInvocations(listener);

        Convolver1D.convolve(signal, kernel, 1, result);

        // check correctness
        assertArrayEquals(new double[]{0.0, 1.0, 4.0, 8.0, 12.0, 16.0, 14.0}, result, 0.0);

        result2 = Convolver1D.convolve(signal, kernel, 1, listener);

        // check correctness
        assertArrayEquals(new double[]{0.0, 1.0, 4.0, 8.0, 12.0, 16.0, 14.0}, result2, 0.0);

        verifyConvolutionNotified();

        clearInvocations(listener);

        result2 = Convolver1D.convolve(signal, kernel, 1);

        // check correctness
        assertArrayEquals(new double[]{0.0, 1.0, 4.0, 8.0, 12.0, 16.0, 14.0}, result2, 0.0);
    }

    /**
     * Checks convolution using constant edge handling for every overload.
     */
    @Test
    void convolve_whenConstantEdge_notifiesListenerAndReturnsExpectedResult() {

        final double[] signal = {1.0, 2.0, 3.0, 4.0, 5.0};
        final double[] kernel = {1.0, 2.0, 1.0};
        final var constantValue = CONSTANT_EDGE_VALUE;

        clearInvocations(listener);

        verifyNoInteractions(listener);

        // test: center = 0, constant edge
        final var result = new double[RESULT_LENGTH];
        Convolver1D.convolve(signal, kernel, 0, ConvolverEdgeMethod.CONSTANT_EDGE, constantValue, result, listener);

        verifyConvolutionNotified();

        clearInvocations(listener);

        // check correctness
        assertArrayEquals(new double[]{31.0, 14.0, 8.0, 12.0, 16.0, 24.0, 35.0}, result, 0.0);

        // Force IllegalArgumentException
        assertThrows(IllegalArgumentException.class, () -> Convolver1D.convolve(signal, kernel, 0,
                ConvolverEdgeMethod.CONSTANT_EDGE, constantValue, new double[1], listener));
        assertThrows(IllegalArgumentException.class, () -> Convolver1D.convolve(signal, kernel, INVALID_KERNEL_CENTER,
                ConvolverEdgeMethod.CONSTANT_EDGE, constantValue, result, listener));

        Convolver1D.convolve(signal, kernel, 0, ConvolverEdgeMethod.CONSTANT_EDGE, constantValue, result);

        // check correctness
        assertArrayEquals(new double[]{31.0, 14.0, 8.0, 12.0, 16.0, 24.0, 35.0}, result, 0.0);

        var result2 = Convolver1D.convolve(signal, kernel, 0, ConvolverEdgeMethod.CONSTANT_EDGE,
                constantValue, listener);

        // check correctness
        assertArrayEquals(new double[]{31.0, 14.0, 8.0, 12.0, 16.0, 24.0, 35.0}, result2, 0.0);

        verifyConvolutionNotified();

        result2 = Convolver1D.convolve(signal, kernel, 0, ConvolverEdgeMethod.CONSTANT_EDGE, constantValue);

        // check correctness
        assertArrayEquals(new double[]{31.0, 14.0, 8.0, 12.0, 16.0, 24.0, 35.0}, result2, 0.0);

        clearInvocations(listener);

        verifyNoInteractions(listener);


        // test: center = 1, constant edge
        Convolver1D.convolve(signal, kernel, 1, ConvolverEdgeMethod.CONSTANT_EDGE, constantValue, result, listener);

        // check correctness
        assertArrayEquals(new double[]{40.0, 31.0, 14.0, 8.0, 12.0, 16.0, 24.0}, result, 0.0);

        verifyConvolutionNotified();

        clearInvocations(listener);

        Convolver1D.convolve(signal, kernel, 1, ConvolverEdgeMethod.CONSTANT_EDGE, constantValue, result);

        // check correctness
        assertArrayEquals(new double[]{40.0, 31.0, 14.0, 8.0, 12.0, 16.0, 24.0}, result, 0.0);


        result2 = Convolver1D.convolve(signal, kernel, 1, ConvolverEdgeMethod.CONSTANT_EDGE, constantValue, listener);

        // check correctness
        assertArrayEquals(new double[]{40.0, 31.0, 14.0, 8.0, 12.0, 16.0, 24.0}, result2, 0.0);

        verifyConvolutionNotified();

        clearInvocations(listener);

        result2 = Convolver1D.convolve(signal, kernel, 1, ConvolverEdgeMethod.CONSTANT_EDGE, constantValue);

        // check correctness
        assertArrayEquals(new double[]{40.0, 31.0, 14.0, 8.0, 12.0, 16.0, 24.0}, result2, 0.0);
    }

    /**
     * Checks convolution using repeat edge handling for every overload.
     */
    @Test
    void convolve_whenRepeatEdge_notifiesListenerAndReturnsExpectedResult() {
        final double[] signal = {1.0, 2.0, 3.0, 4.0, 5.0};
        final double[] kernel = {1.0, 2.0, 1.0};

        clearInvocations(listener);

        verifyNoInteractions(listener);

        // test: center = 0, repeat edge
        final var result = new double[RESULT_LENGTH];
        Convolver1D.convolve(signal, kernel, 0, ConvolverEdgeMethod.REPEAT_EDGE, 0.0, result, listener);

        verifyConvolutionNotified();

        clearInvocations(listener);

        // check correctness
        assertArrayEquals(new double[]{15.0, 9.0, 8.0, 12.0, 16.0, 15.0, 9.0}, result, 0.0);

        // Force IllegalArgumentException
        assertThrows(IllegalArgumentException.class, () -> Convolver1D.convolve(signal, kernel, 0,
                ConvolverEdgeMethod.REPEAT_EDGE, 0.0, new double[1], listener));
        assertThrows(IllegalArgumentException.class, () -> Convolver1D.convolve(signal, kernel, INVALID_KERNEL_CENTER,
                ConvolverEdgeMethod.REPEAT_EDGE, 0.0, result, listener));

        Convolver1D.convolve(signal, kernel, 0, ConvolverEdgeMethod.REPEAT_EDGE, 0.0, result);

        // check correctness
        assertArrayEquals(new double[]{15.0, 9.0, 8.0, 12.0, 16.0, 15.0, 9.0}, result, 0.0);

        var result2 = Convolver1D.convolve(signal, kernel, 0, ConvolverEdgeMethod.REPEAT_EDGE,
                0.0, listener);

        // check correctness
        assertArrayEquals(new double[]{15.0, 9.0, 8.0, 12.0, 16.0, 15.0, 9.0}, result2, 0.0);

        verifyConvolutionNotified();

        result2 = Convolver1D.convolve(signal, kernel, 0, ConvolverEdgeMethod.REPEAT_EDGE,
                0.0);

        // check correctness
        assertArrayEquals(new double[]{15.0, 9.0, 8.0, 12.0, 16.0, 15.0, 9.0}, result2, 0.0);

        clearInvocations(listener);

        verifyNoInteractions(listener);

        // test: center = 1, repeat edge
        Convolver1D.convolve(signal, kernel, 1, ConvolverEdgeMethod.REPEAT_EDGE, 0.0, result, listener);

        // check correctness
        assertArrayEquals(new double[]{16.0, 15.0, 9.0, 8.0, 12.0, 16.0, 15.0}, result, 0.0);

        verifyConvolutionNotified();

        clearInvocations(listener);

        Convolver1D.convolve(signal, kernel, 1, ConvolverEdgeMethod.REPEAT_EDGE, 0.0, result);

        // check correctness
        assertArrayEquals(new double[]{16.0, 15.0, 9.0, 8.0, 12.0, 16.0, 15.0}, result, 0.0);

        result2 = Convolver1D.convolve(signal, kernel, 1, ConvolverEdgeMethod.REPEAT_EDGE, 0.0, listener);

        // check correctness
        assertArrayEquals(new double[]{16.0, 15.0, 9.0, 8.0, 12.0, 16.0, 15.0}, result2, 0.0);

        verifyConvolutionNotified();

        clearInvocations(listener);

        result2 = Convolver1D.convolve(signal, kernel, 1, ConvolverEdgeMethod.REPEAT_EDGE,
                0.0);

        // check correctness
        assertArrayEquals(new double[]{16.0, 15.0, 9.0, 8.0, 12.0, 16.0, 15.0}, result2, 0.0);
    }

    /**
     * Checks convolution using mirror edge handling for every overload.
     */
    @Test
    void convolve_whenMirrorEdge_notifiesListenerAndReturnsExpectedResult() {
        final double[] signal = {1.0, 2.0, 3.0, 4.0, 5.0};
        final double[] kernel = {1.0, 2.0, 1.0};

        clearInvocations(listener);

        verifyNoInteractions(listener);

        // test: center = 0, mirror edge
        final var result = new double[RESULT_LENGTH];
        Convolver1D.convolve(signal, kernel, 0, ConvolverEdgeMethod.MIRROR_EDGE, 0.0, result, listener);

        verifyConvolutionNotified();

        clearInvocations(listener);

        // check correctness
        assertArrayEquals(new double[]{5.0, 5.0, 8.0, 12.0, 16.0, 19.0, 19.0}, result, 0.0);

        // Force IllegalArgumentException
        assertThrows(IllegalArgumentException.class, () -> Convolver1D.convolve(signal, kernel, 0,
                ConvolverEdgeMethod.MIRROR_EDGE, 0.0, new double[1], listener));
        assertThrows(IllegalArgumentException.class, () -> Convolver1D.convolve(signal, kernel, INVALID_KERNEL_CENTER,
                ConvolverEdgeMethod.MIRROR_EDGE, 0.0, result, listener));

        Convolver1D.convolve(signal, kernel, 0, ConvolverEdgeMethod.MIRROR_EDGE, 0.0, result);

        // check correctness
        assertArrayEquals(new double[]{5.0, 5.0, 8.0, 12.0, 16.0, 19.0, 19.0}, result, 0.0);

        var result2 = Convolver1D.convolve(signal, kernel, 0, ConvolverEdgeMethod.MIRROR_EDGE,
                0.0, listener);

        // check correctness
        assertArrayEquals(new double[]{5.0, 5.0, 8.0, 12.0, 16.0, 19.0, 19.0}, result2, 0.0);

        verifyConvolutionNotified();

        result2 = Convolver1D.convolve(signal, kernel, 0, ConvolverEdgeMethod.MIRROR_EDGE, 0.0);

        // check correctness
        assertArrayEquals(new double[]{5.0, 5.0, 8.0, 12.0, 16.0, 19.0, 19.0}, result2, 0.0);

        clearInvocations(listener);

        verifyNoInteractions(listener);


        // test: center = 1, mirror edge
        Convolver1D.convolve(signal, kernel, 1, ConvolverEdgeMethod.MIRROR_EDGE, 0.0, result, listener);

        // check correctness
        assertArrayEquals(new double[]{8.0, 5.0, 5.0, 8.0, 12.0, 16.0, 19.0}, result, 0.0);

        verifyConvolutionNotified();

        clearInvocations(listener);

        Convolver1D.convolve(signal, kernel, 1, ConvolverEdgeMethod.MIRROR_EDGE, 0.0, result);

        // check correctness
        assertArrayEquals(new double[]{8.0, 5.0, 5.0, 8.0, 12.0, 16.0, 19.0}, result, 0.0);

        result2 = Convolver1D.convolve(signal, kernel, 1, ConvolverEdgeMethod.MIRROR_EDGE, 0.0, listener);

        // check correctness
        assertArrayEquals(new double[]{8.0, 5.0, 5.0, 8.0, 12.0, 16.0, 19.0}, result2, 0.0);

        verifyConvolutionNotified();

        clearInvocations(listener);

        result2 = Convolver1D.convolve(signal, kernel, 1, ConvolverEdgeMethod.MIRROR_EDGE,
                0.0);

        // check correctness
        assertArrayEquals(new double[]{8.0, 5.0, 5.0, 8.0, 12.0, 16.0, 19.0}, result2, 0.0);
    }

    /**
     * Checks signal values using zero edge handling: positions outside the signal return zero.
     *
     * @param position requested position.
     * @param expected expected signal value.
     */
    @ParameterizedTest
    @CsvSource({"-1, 0.0", "0, 1.0", "1, 2.0", "2, 3.0", "3, 4.0", "4, 5.0", "5, 0.0"})
    void getSignalValueZero_whenIndexInAndOutOfRange_returnsExpectedValue(final int position, final double expected) {
        assertEquals(expected, Convolver1D.getSignalValueZero(SIGNAL, position), 0.0);
    }

    /**
     * Checks signal values using constant edge handling: positions outside the signal return the constant value.
     *
     * @param position requested position.
     * @param expected expected signal value, or {@code NaN} when the constant value is expected.
     */
    @ParameterizedTest
    @CsvSource({"-1, NaN", "0, 1.0", "1, 2.0", "2, 3.0", "3, 4.0", "4, 5.0", "5, NaN"})
    void getSignalValueConstant_whenIndexInAndOutOfRange_returnsExpectedValue(
            final int position, final double expected) {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var constantValue = randomizer.nextDouble(MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
        final var value = Double.isNaN(expected) ? constantValue : expected;

        assertEquals(value, Convolver1D.getSignalValueConstant(SIGNAL, position, constantValue), 0.0);
    }

    /**
     * Checks signal values using repeat edge handling: the signal repeats periodically outside its boundaries.
     *
     * @param position requested position.
     * @param expected expected signal value.
     */
    @ParameterizedTest
    @CsvSource({"-12, 4.0", "-11, 5.0", "-10, 1.0", "-9, 2.0", "-8, 3.0", "-7, 4.0", "-6, 5.0", "-5, 1.0",
            "-4, 2.0", "-3, 3.0", "-2, 4.0", "-1, 5.0", "0, 1.0", "1, 2.0", "2, 3.0", "3, 4.0", "4, 5.0", "5, 1.0",
            "6, 2.0", "7, 3.0", "8, 4.0", "9, 5.0", "10, 1.0", "11, 2.0"})
    void getSignalValueRepeat_whenIndexInAndOutOfRange_returnsExpectedValue(final int position, final double expected) {
        assertEquals(expected, Convolver1D.getSignalValueRepeat(SIGNAL, position), 0.0);
    }

    /**
     * Checks signal values using mirror edge handling: the signal is reflected at its boundaries.
     *
     * @param position requested position.
     * @param expected expected signal value.
     */
    @ParameterizedTest
    @CsvSource({"-12, 2.0", "-11, 1.0", "-10, 1.0", "-9, 2.0", "-8, 3.0", "-7, 4.0", "-6, 5.0", "-5, 5.0",
            "-4, 4.0", "-3, 3.0", "-2, 2.0", "-1, 1.0", "0, 1.0", "1, 2.0", "2, 3.0", "3, 4.0", "4, 5.0", "5, 5.0",
            "6, 4.0", "7, 3.0", "8, 2.0", "9, 1.0", "10, 1.0", "11, 2.0"})
    void getSignalValueMirror_whenIndexInAndOutOfRange_returnsExpectedValue(final int position, final double expected) {
        assertEquals(expected, Convolver1D.getSignalValueMirror(SIGNAL, position), 0.0);
    }

    /**
     * Verifies that the mocked listener was notified of exactly one complete convolution.
     */
    private void verifyConvolutionNotified() {
        verify(listener, times(1)).onStartConvolution();
        verify(listener, times(1)).onFinishConvolution();
        verify(listener, times(RESULT_LENGTH)).onConvolveProgressChange(anyFloat());
    }
}
