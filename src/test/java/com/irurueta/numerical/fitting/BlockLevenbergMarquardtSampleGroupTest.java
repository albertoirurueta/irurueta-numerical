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
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

import static org.junit.jupiter.api.Assertions.*;

/**
 * Unit tests for {@link BlockLevenbergMarquardtSampleGroup}.
 */
class BlockLevenbergMarquardtSampleGroupTest {

    /**
     * Number of samples of the groups.
     */
    private static final int SAMPLES = 3;

    /**
     * Number of samples of the arguments of a wrong size.
     */
    private static final int WRONG_SAMPLES = 2;

    /**
     * Position of the standard deviations among the arguments being checked.
     */
    private static final int SIG_ARGUMENT = 3;

    /**
     * Verifies that the arguments are kept without copying them.
     *
     * @throws WrongSizeException if the points cannot be created.
     */
    @Test
    void constructor_whenValidArguments_keepsThemWithoutCopies() throws WrongSizeException {
        final var sampleBlocks = new int[SAMPLES];
        final var commons = new int[][]{{0}, {0}, {0}};
        final var x = new Matrix(SAMPLES, 1);
        final var y = new double[SAMPLES];
        final var sig = new double[SAMPLES];

        final var group = new BlockLevenbergMarquardtSampleGroup(sampleBlocks, commons, x, y, sig);

        assertEquals(SAMPLES, group.getNumberOfSamples());
        assertSame(sampleBlocks, group.getSampleBlocks());
        assertSame(commons, group.getCommonParameters());
        assertSame(x, group.getX());
        assertSame(y, group.getY());
        assertSame(sig, group.getSig());
    }

    /**
     * Verifies that the common parameters are optional.
     *
     * @throws WrongSizeException if the points cannot be created.
     */
    @Test
    void constructor_whenNoCommonParameters_returnsNullCommonParameters() throws WrongSizeException {
        final var group = new BlockLevenbergMarquardtSampleGroup(new int[SAMPLES], null, new Matrix(SAMPLES, 1),
                new double[SAMPLES], new double[SAMPLES]);

        assertNull(group.getCommonParameters());
    }

    /**
     * Verifies that each required argument cannot be null.
     *
     * @param argument position of the null argument.
     * @throws WrongSizeException if the points cannot be created.
     */
    @ParameterizedTest
    @ValueSource(ints = {0, 1, 2, SIG_ARGUMENT})
    void constructor_whenRequiredArgumentIsNull_throwsIllegalArgumentException(final int argument)
            throws WrongSizeException {
        final var sampleBlocks = argument == 0 ? null : new int[SAMPLES];
        final var x = argument == 1 ? null : new Matrix(SAMPLES, 1);
        final var y = argument == 2 ? null : new double[SAMPLES];
        final var sig = argument == SIG_ARGUMENT ? null : new double[SAMPLES];

        assertThrows(IllegalArgumentException.class,
                () -> new BlockLevenbergMarquardtSampleGroup(sampleBlocks, null, x, y, sig));
    }

    /**
     * Verifies that all arguments must have the same number of samples.
     *
     * @param argument position of the argument of a wrong size.
     * @throws WrongSizeException if the points cannot be created.
     */
    @ParameterizedTest
    @ValueSource(ints = {0, 1, 2, SIG_ARGUMENT})
    void constructor_whenSizesDiffer_throwsIllegalArgumentException(final int argument) throws WrongSizeException {
        final var commons = new int[argument == 0 ? WRONG_SAMPLES : SAMPLES][1];
        final var x = new Matrix(argument == 1 ? WRONG_SAMPLES : SAMPLES, 1);
        final var y = new double[argument == 2 ? WRONG_SAMPLES : SAMPLES];
        final var sig = new double[argument == SIG_ARGUMENT ? WRONG_SAMPLES : SAMPLES];

        assertThrows(IllegalArgumentException.class,
                () -> new BlockLevenbergMarquardtSampleGroup(new int[SAMPLES], commons, x, y, sig));
    }

    /**
     * Verifies that the common parameters of a sample cannot be null.
     *
     * @throws WrongSizeException if the points cannot be created.
     */
    @Test
    void constructor_whenCommonParametersOfSampleAreNull_throwsIllegalArgumentException() throws WrongSizeException {
        final var commons = new int[][]{{0}, null, {0}};
        final var x = new Matrix(SAMPLES, 1);

        assertThrows(IllegalArgumentException.class,
                () -> new BlockLevenbergMarquardtSampleGroup(new int[SAMPLES], commons, x, new double[SAMPLES],
                        new double[SAMPLES]));
    }
}
