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

import com.irurueta.statistics.UniformRandomizer;
import org.junit.jupiter.api.Test;

import java.util.Random;

import static org.junit.jupiter.api.Assertions.assertArrayEquals;
import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertInstanceOf;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;

/**
 * Tests for {@link SubsetSelector}.
 */
class SubsetSelectorTest {

    /**
     * Seed of the random generators used by these tests, so that they are reproducible.
     */
    private static final long SEED = 7_064_846_525L;

    /**
     * Minimum number of samples.
     */
    private static final int MIN_SAMPLES = 100;

    /**
     * Maximum number of samples.
     */
    private static final int MAX_SAMPLES = 500;

    /**
     * Minimum subset size.
     */
    private static final int MIN_SUBSET_SIZE = 5;

    /**
     * Maximum subset size.
     */
    private static final int MAX_SUBSET_SIZE = 10;

    /**
     * Seed used to build seeded selectors.
     */
    private static final long SELECTOR_SEED = 12_345L;

    /**
     * Number of samples used in the reproducibility test.
     */
    private static final int REPRODUCIBILITY_SAMPLES = 1000;

    /**
     * Subset size used in the reproducibility test.
     */
    private static final int REPRODUCIBILITY_SUBSET_SIZE = 7;

    /**
     * Checks that a selector is created with the default type and the provided number of samples.
     */
    @Test
    void create_whenNumSamples_returnsSelectorWithDefaultType() {
        final var numSamples = randomNumSamples();

        final var selector = SubsetSelector.create(numSamples);

        assertEquals(SubsetSelector.DEFAULT_SUBSET_SELECTOR_TYPE, selector.getType());
        assertEquals(selector.getNumSamples(), numSamples);
    }

    /**
     * Checks that an invalid number of samples is rejected.
     */
    @Test
    void create_whenZeroSamples_throwsIllegalArgumentException() {
        assertThrows(IllegalArgumentException.class, () -> SubsetSelector.create(0));
    }

    /**
     * Checks that a seeded selector is a fast random selector with the provided number of samples.
     */
    @Test
    void create_whenNumSamplesAndSeed_returnsFastRandomSelector() {
        final var numSamples = randomNumSamples();

        final var selector = SubsetSelector.create(numSamples, SELECTOR_SEED);

        assertInstanceOf(FastRandomSubsetSelector.class, selector);
        assertEquals(selector.getNumSamples(), numSamples);
    }

    /**
     * Checks that an invalid number of samples is rejected when creating a seeded selector.
     */
    @Test
    void create_whenZeroSamplesAndSeed_throwsIllegalArgumentException() {
        assertThrows(IllegalArgumentException.class, () -> SubsetSelector.create(0, SELECTOR_SEED));
    }

    /**
     * Checks that seeded selectors created with the same seed return equal subsets.
     */
    @Test
    void computeRandomSubsets_whenSameSeed_returnsEqualSubsets() throws NotEnoughSamplesException,
            InvalidSubsetSizeException {
        final var selector1 = SubsetSelector.create(REPRODUCIBILITY_SAMPLES, SELECTOR_SEED);
        final var selector2 = SubsetSelector.create(REPRODUCIBILITY_SAMPLES, SELECTOR_SEED);

        assertArrayEquals(selector1.computeRandomSubsets(REPRODUCIBILITY_SUBSET_SIZE),
                selector2.computeRandomSubsets(REPRODUCIBILITY_SUBSET_SIZE));
    }

    /**
     * Checks that the type of the selector is the fast random subset selector.
     */
    @Test
    void getType_whenCreated_returnsFastRandomSubsetSelector() {
        final var selector = SubsetSelector.create(randomNumSamples());

        assertEquals(SubsetSelectorType.FAST_RANDOM_SUBSET_SELECTOR, selector.getType());
    }

    /**
     * Checks that the number of samples is the one provided when the selector is created.
     */
    @Test
    void getNumSamples_whenCreated_returnsProvidedValue() {
        final var numSamples = randomNumSamples();

        final var selector = SubsetSelector.create(numSamples);

        assertEquals(selector.getNumSamples(), numSamples);
    }

    /**
     * Checks that the number of samples can be updated.
     */
    @Test
    void setNumSamples_whenValidValue_updatesValue() {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var numSamples1 = randomizer.nextInt(MIN_SAMPLES, MAX_SAMPLES);
        final var numSamples2 = randomizer.nextInt(MIN_SAMPLES, MAX_SAMPLES);
        final var selector = SubsetSelector.create(numSamples1);
        assertEquals(selector.getNumSamples(), numSamples1);

        selector.setNumSamples(numSamples2);

        assertEquals(selector.getNumSamples(), numSamples2);
    }

    /**
     * Checks that an invalid number of samples is rejected.
     */
    @Test
    void setNumSamples_whenZero_throwsIllegalArgumentException() {
        final var selector = SubsetSelector.create(randomNumSamples());

        assertThrows(IllegalArgumentException.class, () -> selector.setNumSamples(0));
    }

    /**
     * Checks that random subsets are valid, both when computed into an array and when returned.
     */
    @Test
    void computeRandomSubsets_whenValidSubsetSize_returnsValidIndices() throws NotEnoughSamplesException,
            InvalidSubsetSizeException {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var numSamples = randomizer.nextInt(MIN_SAMPLES, MAX_SAMPLES);
        final var subsetSize = randomizer.nextInt(MIN_SUBSET_SIZE, MAX_SUBSET_SIZE);

        final var selector = SubsetSelector.create(numSamples);
        final var result1 = new int[subsetSize];
        selector.computeRandomSubsets(subsetSize, result1);
        final var result2 = selector.computeRandomSubsets(subsetSize);

        // check length of results
        assertEquals(result1.length, subsetSize);
        assertEquals(result2.length, subsetSize);

        // check that indices in results are valid
        for (var i = 0; i < subsetSize; i++) {
            assertTrue(result1[i] >= 0 && result1[i] < numSamples);
            assertTrue(result2[i] >= 0 && result2[i] < numSamples);
        }
    }

    /**
     * Checks that invalid subset sizes are rejected when computing random subsets.
     */
    @Test
    void computeRandomSubsets_whenInvalidSubsetSize_throwsInvalidSubsetSizeException() {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var numSamples = randomizer.nextInt(MIN_SAMPLES, MAX_SAMPLES);
        final var subsetSize = randomizer.nextInt(MIN_SUBSET_SIZE, MAX_SUBSET_SIZE);
        final var selector = SubsetSelector.create(numSamples);
        final var result = new int[subsetSize];

        assertThrows(InvalidSubsetSizeException.class, () -> selector.computeRandomSubsets(0));
        assertThrows(InvalidSubsetSizeException.class, () -> selector.computeRandomSubsets(0, result));
        assertThrows(InvalidSubsetSizeException.class, () -> selector.computeRandomSubsets(numSamples + 1,
                result));
    }

    /**
     * Checks that requesting more samples than available is rejected when computing random subsets.
     */
    @Test
    void computeRandomSubsets_whenNotEnoughSamples_throwsNotEnoughSamplesException() {
        final var numSamples = randomNumSamples();
        final var selector = SubsetSelector.create(numSamples);
        final var result = new int[numSamples + 1];

        assertThrows(NotEnoughSamplesException.class, () -> selector.computeRandomSubsets(numSamples + 1));
        assertThrows(NotEnoughSamplesException.class, () -> selector.computeRandomSubsets(numSamples + 1,
                result));
    }

    /**
     * Checks that random subsets computed within a range are valid and inside such range.
     */
    @Test
    void computeRandomSubsetsInRange_whenValidRange_returnsIndicesInRange() throws NotEnoughSamplesException,
            InvalidSubsetSizeException, InvalidSubsetRangeException {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var numSamples = randomizer.nextInt(MIN_SAMPLES, MAX_SAMPLES);
        final var subsetSize = randomizer.nextInt(MIN_SUBSET_SIZE, MAX_SUBSET_SIZE);
        final var minPos = randomizer.nextInt(0, MIN_SAMPLES - subsetSize - 1);
        final var maxPos = randomizer.nextInt(MIN_SAMPLES - 1, numSamples);

        final var selector = SubsetSelector.create(numSamples);
        final var result1 = new int[subsetSize];
        selector.computeRandomSubsetsInRange(minPos, maxPos, subsetSize, false, result1);
        final var result2 = selector.computeRandomSubsetsInRange(minPos, maxPos, subsetSize, false);

        // check length of results
        assertEquals(result1.length, subsetSize);
        assertEquals(result2.length, subsetSize);

        // check that indices in results are valid
        for (var i = 0; i < subsetSize; i++) {
            assertTrue(result1[i] >= minPos && result1[i] < maxPos && result1[i] >= 0
                    && result1[i] < numSamples);
            assertTrue(result2[i] >= minPos && result2[i] < maxPos && result2[i] >= 0
                    && result2[i] < numSamples);
        }
    }

    /**
     * Checks that invalid subset sizes are rejected when computing random subsets within a range.
     */
    @Test
    void computeRandomSubsetsInRange_whenInvalidSubsetSize_throwsInvalidSubsetSizeException() {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var numSamples = randomizer.nextInt(MIN_SAMPLES, MAX_SAMPLES);
        final var subsetSize = randomizer.nextInt(MIN_SUBSET_SIZE, MAX_SUBSET_SIZE);
        final var minPos = randomizer.nextInt(0, MIN_SAMPLES - subsetSize - 1);
        final var maxPos = randomizer.nextInt(MIN_SAMPLES - 1, numSamples);
        final var selector = SubsetSelector.create(numSamples);
        final var result = new int[subsetSize];

        assertThrows(InvalidSubsetSizeException.class,
                () -> selector.computeRandomSubsetsInRange(minPos, maxPos, 0, false));
        assertThrows(InvalidSubsetSizeException.class,
                () -> selector.computeRandomSubsetsInRange(minPos, maxPos, 0, false, result));
        assertThrows(InvalidSubsetSizeException.class,
                () -> selector.computeRandomSubsetsInRange(minPos, maxPos, numSamples + 1, false, result));
        assertThrows(InvalidSubsetSizeException.class, () -> selector.computeRandomSubsetsInRange(minPos,
                minPos + subsetSize - 1, subsetSize, false));
        assertThrows(InvalidSubsetSizeException.class, () -> selector.computeRandomSubsetsInRange(minPos,
                minPos + subsetSize - 1, subsetSize, false, result));
        assertThrows(InvalidSubsetSizeException.class,
                () -> selector.computeRandomSubsetsInRange(minPos, maxPos, numSamples + 1, false));
        assertThrows(InvalidSubsetSizeException.class,
                () -> selector.computeRandomSubsetsInRange(minPos, maxPos, numSamples + 1, false, result));
    }

    /**
     * Checks that a range exceeding the available samples is rejected.
     */
    @Test
    void computeRandomSubsetsInRange_whenRangeExceedsSamples_throwsNotEnoughSamplesException() {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var numSamples = randomizer.nextInt(MIN_SAMPLES, MAX_SAMPLES);
        final var subsetSize = randomizer.nextInt(MIN_SUBSET_SIZE, MAX_SUBSET_SIZE);
        final var minPos = randomizer.nextInt(0, MIN_SAMPLES - subsetSize - 1);
        final var selector = SubsetSelector.create(numSamples);
        final var result = new int[subsetSize];

        assertThrows(NotEnoughSamplesException.class, () -> selector.computeRandomSubsetsInRange(minPos,
                numSamples + 1, subsetSize, false));
        assertThrows(NotEnoughSamplesException.class, () -> selector.computeRandomSubsetsInRange(minPos,
                numSamples + 1, subsetSize, false, result));
    }

    /**
     * Checks that an inverted range is rejected.
     */
    @Test
    void computeRandomSubsetsInRange_whenInvertedRange_throwsInvalidSubsetRangeException() {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var numSamples = randomizer.nextInt(MIN_SAMPLES, MAX_SAMPLES);
        final var subsetSize = randomizer.nextInt(MIN_SUBSET_SIZE, MAX_SUBSET_SIZE);
        final var minPos = randomizer.nextInt(0, MIN_SAMPLES - subsetSize - 1);
        final var maxPos = randomizer.nextInt(MIN_SAMPLES - 1, numSamples);
        final var selector = SubsetSelector.create(numSamples);
        final var result = new int[subsetSize];

        assertThrows(InvalidSubsetRangeException.class, () -> selector.computeRandomSubsetsInRange(maxPos, minPos,
                subsetSize, false));
        assertThrows(InvalidSubsetRangeException.class, () -> selector.computeRandomSubsetsInRange(maxPos, minPos,
                subsetSize, false, result));
    }

    /**
     * Gets a random number of samples.
     *
     * @return number of samples.
     */
    private static int randomNumSamples() {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        return randomizer.nextInt(MIN_SAMPLES, MAX_SAMPLES);
    }
}
