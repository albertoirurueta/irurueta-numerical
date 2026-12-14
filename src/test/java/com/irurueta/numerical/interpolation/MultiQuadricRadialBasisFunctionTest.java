package com.irurueta.numerical.interpolation;

import static org.junit.jupiter.api.Assertions.*;

import com.irurueta.statistics.UniformRandomizer;

import org.junit.jupiter.api.Test;

import java.util.Random;

/**
 * Unit tests for {@link MultiQuadricRadialBasisFunction}.
 */
class MultiQuadricRadialBasisFunctionTest {

    /**
     * Seed of the random generators used by these tests, so that they are reproducible.
     */
    private static final long SEED = 4_796_044_993L;

    /**
     * Verifies that evaluate returns expected value when default scale.
     */
    @Test
    void evaluate_whenDefaultScale_returnsExpectedValue() {
    /**
     * Rbf.
     */
        final var rbf = new MultiQuadricRadialBasisFunction();

    /**
     * Randomizer.
     */
        final var randomizer = new UniformRandomizer(new Random(SEED));
    /**
     * R.
     */
        final var r = randomizer.nextDouble();
    /**
     * Expected.
     */
        final var expected = Math.sqrt((r * r) + 1.0);

        assertEquals(expected, rbf.evaluate(r), 0.0);
    }

    /**
     * Verifies that evaluate returns expected value when random scale.
     */
    @Test
    void evaluate_whenRandomScale_returnsExpectedValue() {
    /**
     * Randomizer.
     */
        final var randomizer = new UniformRandomizer(new Random(SEED));
    /**
     * Scale.
     */
        final var scale = randomizer.nextDouble();

    /**
     * Rbf.
     */
        final var rbf = new MultiQuadricRadialBasisFunction(scale);

    /**
     * R.
     */
        final var r = randomizer.nextDouble();
    /**
     * Expected.
     */
        final var expected = Math.sqrt((r * r) + (scale * scale));

        assertEquals(expected, rbf.evaluate(r), 0.0);
    }
}
