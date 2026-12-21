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

import java.util.Arrays;
import java.util.Random;

import static org.junit.jupiter.api.Assertions.assertArrayEquals;
import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;
import static org.junit.jupiter.api.Assertions.assertNotNull;

/**
 * Tests for {@link FastRandomSubsetSelector}.
 */
class FastRandomSubsetSelectorTest {

    /**
     * Seed of the random generators used by these tests, so that they are reproducible.
     */
    private static final long SEED = 6_592_298_575L;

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
     * Another seed, different from {@link #SELECTOR_SEED}.
     */
    private static final long OTHER_SELECTOR_SEED = 98_765L;

    /**
     * Number of consecutive draws compared in the reproducibility tests.
     */
    private static final int NUM_DRAWS = 20;

    /**
     * Number of samples used in the reproducibility tests.
     */
    private static final int REPRODUCIBILITY_SAMPLES = 1000;

    /**
     * Subset size used in the reproducibility tests.
     */
    private static final int REPRODUCIBILITY_SUBSET_SIZE = 7;

    /**
     * Checks that a selector is created with a randomizer and the provided number of samples.
     */
    @Test
    void constructor_whenNumSamples_createsSelector() {
        final var numSamples = randomNumSamples();

        final var selector = new FastRandomSubsetSelector(numSamples);

        assertNotNull(selector.getRandomizer());
        assertEquals(SubsetSelectorType.FAST_RANDOM_SUBSET_SELECTOR, selector.getType());
        assertEquals(selector.getNumSamples(), numSamples);
    }

    /**
     * Checks that an invalid number of samples is rejected.
     */
    @Test
    void constructor_whenZeroSamples_throwsIllegalArgumentException() {
        assertThrows(IllegalArgumentException.class, () -> new FastRandomSubsetSelector(0));
    }

    /**
     * Checks that a selector is created when indicating that the randomizer is not initialized with the system
     * timer.
     */
    @Test
    void constructor_whenNumSamplesAndNoSystemTimer_createsSelector() {
        final var numSamples = randomNumSamples();

        final var selector = new FastRandomSubsetSelector(numSamples, false);

        assertNotNull(selector.getRandomizer());
        assertEquals(SubsetSelectorType.FAST_RANDOM_SUBSET_SELECTOR, selector.getType());
        assertEquals(numSamples, selector.getNumSamples());
    }

    /**
     * Checks that an invalid number of samples is rejected when indicating the randomizer initialization.
     */
    @Test
    void constructor_whenZeroSamplesAndNoSystemTimer_throwsIllegalArgumentException() {
        assertThrows(IllegalArgumentException.class, () -> new FastRandomSubsetSelector(0, false));
    }

    /**
     * Checks that a seeded selector is created with a randomizer and the provided number of samples.
     */
    @Test
    void constructor_whenNumSamplesAndSeed_createsSelector() {
        final var numSamples = randomNumSamples();

        final var selector = new FastRandomSubsetSelector(numSamples, SELECTOR_SEED);

        assertNotNull(selector.getRandomizer());
        assertEquals(SubsetSelectorType.FAST_RANDOM_SUBSET_SELECTOR, selector.getType());
        assertEquals(selector.getNumSamples(), numSamples);
    }

    /**
     * Checks that an invalid number of samples is rejected by the seeded constructor.
     */
    @Test
    void constructor_whenZeroSamplesAndSeed_throwsIllegalArgumentException() {
        assertThrows(IllegalArgumentException.class, () -> new FastRandomSubsetSelector(0, SELECTOR_SEED));
    }

    /**
     * Checks that selectors with the same seed produce identical sequences of subsets.
     */
    @Test
    void computeRandomSubsets_whenSameSeed_returnsSameSequence() throws NotEnoughSamplesException,
            InvalidSubsetSizeException {
        final var selector1 = new FastRandomSubsetSelector(REPRODUCIBILITY_SAMPLES, SELECTOR_SEED);
        final var selector2 = new FastRandomSubsetSelector(REPRODUCIBILITY_SAMPLES, SELECTOR_SEED);

        for (var i = 0; i < NUM_DRAWS; i++) {
            assertArrayEquals(selector1.computeRandomSubsets(REPRODUCIBILITY_SUBSET_SIZE),
                    selector2.computeRandomSubsets(REPRODUCIBILITY_SUBSET_SIZE));
        }
    }

    /**
     * Checks that selectors with the same seed produce identical sequences of subsets within a range.
     */
    @Test
    void computeRandomSubsetsInRange_whenSameSeed_returnsSameSequence() throws NotEnoughSamplesException,
            InvalidSubsetSizeException, InvalidSubsetRangeException {
        final var selector1 = new FastRandomSubsetSelector(REPRODUCIBILITY_SAMPLES, SELECTOR_SEED);
        final var selector2 = new FastRandomSubsetSelector(REPRODUCIBILITY_SAMPLES, SELECTOR_SEED);

        for (var i = 0; i < NUM_DRAWS; i++) {
            assertArrayEquals(
                    selector1.computeRandomSubsetsInRange(0, REPRODUCIBILITY_SAMPLES,
                            REPRODUCIBILITY_SUBSET_SIZE, true),
                    selector2.computeRandomSubsetsInRange(0, REPRODUCIBILITY_SAMPLES,
                            REPRODUCIBILITY_SUBSET_SIZE, true));
        }
    }

    /**
     * Checks that selectors with different seeds produce different sequences of subsets.
     */
    @Test
    void computeRandomSubsets_whenDifferentSeeds_returnsDifferentSequence() throws NotEnoughSamplesException,
            InvalidSubsetSizeException {
        final var selector1 = new FastRandomSubsetSelector(REPRODUCIBILITY_SAMPLES, SELECTOR_SEED);
        final var selector2 = new FastRandomSubsetSelector(REPRODUCIBILITY_SAMPLES, OTHER_SELECTOR_SEED);

        var different = false;
        for (var i = 0; i < NUM_DRAWS; i++) {
            if (!Arrays.equals(selector1.computeRandomSubsets(REPRODUCIBILITY_SUBSET_SIZE),
                    selector2.computeRandomSubsets(REPRODUCIBILITY_SUBSET_SIZE))) {
                different = true;
            }
        }

        assertTrue(different);
    }

    /**
     * Checks that the type of the selector is the fast random subset selector.
     */
    @Test
    void getType_whenCreated_returnsFastRandomSubsetSelector() {
        final var selector = new FastRandomSubsetSelector(randomNumSamples());

        assertEquals(SubsetSelectorType.FAST_RANDOM_SUBSET_SELECTOR, selector.getType());
    }

    /**
     * Checks that the number of samples is the one provided when the selector is created.
     */
    @Test
    void getNumSamples_whenCreated_returnsProvidedValue() {
        final var numSamples = randomNumSamples();

        final var selector = new FastRandomSubsetSelector(numSamples);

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
        final var selector = new FastRandomSubsetSelector(numSamples1);
        assertEquals(selector.getNumSamples(), numSamples1);

        selector.setNumSamples(numSamples2);

        assertEquals(selector.getNumSamples(), numSamples2);
    }

    /**
     * Checks that an invalid number of samples is rejected.
     */
    @Test
    void setNumSamples_whenZero_throwsIllegalArgumentException() {
        final var selector = new FastRandomSubsetSelector(randomNumSamples());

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

        final var selector = new FastRandomSubsetSelector(numSamples);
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
        final var selector = new FastRandomSubsetSelector(numSamples);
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
        final var selector = new FastRandomSubsetSelector(numSamples);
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

        final var selector = new FastRandomSubsetSelector(numSamples);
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
        final var selector = new FastRandomSubsetSelector(numSamples);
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
        final var selector = new FastRandomSubsetSelector(numSamples);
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
        final var selector = new FastRandomSubsetSelector(numSamples);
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
