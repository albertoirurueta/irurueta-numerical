package com.irurueta.numerical.interpolation;

import static org.junit.jupiter.api.Assertions.*;

import com.irurueta.statistics.UniformRandomizer;

import org.junit.jupiter.api.Test;

/**
 * Unit tests for {@link ThinPlateRadialBasisFunction}.
 */
class ThinPlateRadialBasisFunctionTest {

    /**
     * Verifies that evaluate returns expected value when default scale.
     */
    @Test
    void evaluate_whenDefaultScale_returnsExpectedValue() {
    /**
     * Rbf.
     */
        final var rbf = new ThinPlateRadialBasisFunction();

    /**
     * Randomizer.
     */
        final var randomizer = new UniformRandomizer();
    /**
     * R.
     */
        final var r = randomizer.nextDouble(-1.0, 1.0);
    /**
     * Expected.
     */
        final var expected = r <= 0.0 ? 0.0 : r * r * Math.log(r);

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
        final var randomizer = new UniformRandomizer();
    /**
     * Scale.
     */
        final var scale = randomizer.nextDouble();

    /**
     * Rbf.
     */
        final var rbf = new ThinPlateRadialBasisFunction(scale);

    /**
     * R.
     */
        final var r = randomizer.nextDouble();
    /**
     * Expected.
     */
        final var expected = r <= 0.0 ? 0.0 : r * r * Math.log(r / scale);

        assertEquals(expected, rbf.evaluate(r), 0.0);
    }
}
