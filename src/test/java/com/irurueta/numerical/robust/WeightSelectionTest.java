/*
 * Copyright (C) 2013 Alberto Irurueta Carro (alberto@irurueta.com)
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
package com.irurueta.numerical.robust;

import com.irurueta.sorting.SortingException;
import com.irurueta.statistics.UniformRandomizer;
import org.junit.jupiter.api.Test;

import java.util.Random;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertFalse;
import static org.junit.jupiter.api.Assertions.assertTrue;

/**
 * Tests for {@link WeightSelection}.
 */
class WeightSelectionTest {

    /**
     * Seed of the random generators used by these tests, so that they are reproducible.
     */
    private static final long SEED = 3_129_647_478L;

    /**
     * Minimum number of weights.
     */
    private static final int MIN_LENGTH = 6;

    /**
     * Maximum number of weights.
     */
    private static final int MAX_LENGTH = 50;

    /**
     * Minimum random weight value.
     */
    private static final double MIN_RANDOM_VALUE = 0.0;

    /**
     * Maximum random weight value.
     */
    private static final double MAX_RANDOM_VALUE = 1.0;

    /**
     * Checks that the first weights are selected when sorting is disabled and fewer weights than available are
     * requested.
     */
    @Test
    void selectWeights_whenSortingDisabledAndLowerNumSelected_selectsFirstWeights() throws SortingException {
        final var length = randomLength();
        final var weights = randomWeights(length);

        final var maxPoints = length - 1;
        final var selection = WeightSelection.selectWeights(weights, false, maxPoints);

        assertEquals(selection.getNumSelected(), maxPoints);
        // check first maxPoints values are true
        for (var i = 0; i < maxPoints; i++) {
            assertTrue(selection.getSelected()[i]);
        }
        for (var i = maxPoints; i < length; i++) {
            assertFalse(selection.getSelected()[i]);
        }
    }

    /**
     * Checks that all weights are selected when sorting is disabled and more weights than available are
     * requested.
     */
    @Test
    void selectWeights_whenSortingDisabledAndGreaterNumSelected_selectsAllWeights() throws SortingException {
        final var length = randomLength();
        final var weights = randomWeights(length);

        final var maxPoints = length + 1;
        final var selection = WeightSelection.selectWeights(weights, false, maxPoints);

        assertEquals(selection.getNumSelected(), length);
        // check all values are true
        for (var i = 0; i < length; i++) {
            assertTrue(selection.getSelected()[i]);
        }
    }

    /**
     * Checks that the requested number of weights is selected when sorting is enabled.
     */
    @Test
    void selectWeights_whenSortingEnabled_selectsRequestedNumberOfWeights() throws SortingException {
        final var length = randomLength();
        final var weights = randomWeights(length);

        final var maxPoints = length - 1;
        final var selection = WeightSelection.selectWeights(weights, true, maxPoints);

        assertEquals(selection.getNumSelected(), maxPoints);
        // check selected values match number of selected values
        var counter = 0;
        for (var i = 0; i < length; i++) {
            if (selection.getSelected()[i]) {
                counter++;
            }
        }
        assertEquals(counter, selection.getNumSelected());
    }

    /**
     * Gets a random number of weights.
     *
     * @return number of weights.
     */
    private static int randomLength() {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        return randomizer.nextInt(MIN_LENGTH, MAX_LENGTH);
    }

    /**
     * Gets random weights.
     *
     * @param length number of weights.
     * @return random weights.
     */
    private static double[] randomWeights(final int length) {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var weights = new double[length];
        randomizer.fill(weights, MIN_RANDOM_VALUE, MAX_RANDOM_VALUE);
        return weights;
    }
}
