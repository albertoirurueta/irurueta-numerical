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
package com.irurueta.numerical.interpolation;

import static org.junit.jupiter.api.Assertions.assertArrayEquals;
import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertFalse;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;

import com.irurueta.statistics.UniformRandomizer;
import java.util.Arrays;
import java.util.Random;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

/**
 * Unit tests for {@link SlerpKeyframeInterpolator}.
 */
class SlerpKeyframeInterpolatorTest {

    /**
     * Seed of the random tracks.
     */
    private static final long SEED = 82L;

    /**
     * Number of components of a quaternion.
     */
    private static final int QUATERNION = 4;

    /**
     * Number of components of the tracks having components besides the quaternion.
     */
    private static final int MIXED_COMPONENTS = 8;

    /**
     * Number of keyframes of the random tracks.
     */
    private static final int KEYFRAMES = 10;

    /**
     * Number of times each random check is repeated.
     */
    private static final int TRIALS = 100;

    /**
     * Number of times checked within a segment.
     */
    private static final int SAMPLES = 20;

    /**
     * Tolerance of the comparisons with the reference.
     */
    private static final double TOLERANCE = 1e-12;

    /**
     * Angle barely distinguishable from zero or from pi.
     */
    private static final double TINY_ANGLE = 1e-9;

    /**
     * Very small angle from zero or from pi.
     */
    private static final double SMALL_ANGLE = 1e-6;

    /**
     * Small angle from zero or from pi.
     */
    private static final double MODERATE_ANGLE = 1e-3;

    /**
     * Minimum duration of a segment.
     */
    private static final double MIN_DURATION = 0.5;

    /**
     * Maximum duration of a segment.
     */
    private static final double MAX_DURATION = 2.0;

    /**
     * Maximum absolute value of the random components.
     */
    private static final double MAX_VALUE = 10.0;

    /**
     * Minimum factor multiplying a keyframe.
     */
    private static final double MIN_FACTOR = 1e-3;

    /**
     * Maximum factor multiplying a keyframe.
     */
    private static final double MAX_FACTOR = 1e3;

    /**
     * Probability of negating each keyframe.
     */
    private static final double NEGATION_PROBABILITY = 0.5;

    /**
     * Time so far from the keyframes that the weights of both quaternions are not exact.
     */
    private static final double FAR = 1e300;

    /**
     * Value written in the result before interpolating, to detect modified positions.
     */
    private static final double UNTOUCHED = -123.0;

    /**
     * Offset of the result where values are written.
     */
    private static final int OFFSET = 3;

    /**
     * Times of the keyframes of the fixed track.
     */
    private static final double[] X = {1.0, 2.0};

    /**
     * Values of the fixed track, whose quaternions are not unit.
     */
    private static final double[] VALUES = {2.0, 0.0, 0.0, 0.0, 0.0, 0.0, 3.0, 4.0};

    /**
     * Unit quaternion of the first keyframe of the fixed track.
     */
    private static final double[] FIRST = {1.0, 0.0, 0.0, 0.0};

    /**
     * Unit quaternion of the last keyframe of the fixed track.
     */
    private static final double[] LAST = {0.0, 0.0, 0.6, 0.8};

    /**
     * A new instance built from doubles holds the given sizes and does not extrapolate.
     */
    @Test
    void constructor_whenDoubleArrays_setsSizesAndHolds() {
        final var interpolator = new SlerpKeyframeInterpolator(X, VALUES, QUATERNION, 0);

        assertSizes(interpolator, QUATERNION, 0);
        assertFalse(interpolator.isExtrapolating());
    }

    /**
     * A new instance built from doubles with extrapolation reports it.
     */
    @Test
    void constructor_whenDoubleArraysAndExtrapolate_extrapolates() {
        final var values = new double[]{1.0, 1.0, 0.0, 0.0, 0.0, 1.0, 1.0, 0.0, 0.0, 0.0};

        final var interpolator = new SlerpKeyframeInterpolator(X, values, QUATERNION + 1, 1, true);

        assertSizes(interpolator, QUATERNION + 1, 1);
        assertTrue(interpolator.isExtrapolating());
    }

    /**
     * A new instance built from floats holds the given sizes and does not extrapolate.
     */
    @Test
    void constructor_whenFloatArrays_setsSizesAndHolds() {
        final var interpolator = new SlerpKeyframeInterpolator(toFloats(X), toFloats(VALUES), QUATERNION, 0);

        assertSizes(interpolator, QUATERNION, 0);
        assertFalse(interpolator.isExtrapolating());
    }

    /**
     * A new instance built from floats with extrapolation reports it.
     */
    @Test
    void constructor_whenFloatArraysAndExtrapolate_extrapolates() {
        final var interpolator = new SlerpKeyframeInterpolator(toFloats(X), toFloats(VALUES), QUATERNION, 0, true);

        assertSizes(interpolator, QUATERNION, 0);
        assertTrue(interpolator.isExtrapolating());
    }

    /**
     * A position of the quaternion out of the value is rejected.
     *
     * @param position rejected position.
     */
    @ParameterizedTest
    @ValueSource(ints = {-1, MIXED_COMPONENTS - QUATERNION + 1})
    void constructor_whenQuaternionPositionOutOfRange_throwsIllegalArgumentException(final int position) {
        final var values = new double[X.length * MIXED_COMPONENTS];
        Arrays.fill(values, 1.0);

        assertThrows(IllegalArgumentException.class,
                () -> new SlerpKeyframeInterpolator(X, values, MIXED_COMPONENTS, position));
    }

    /**
     * Values with fewer than four components cannot hold a quaternion.
     */
    @Test
    void constructor_whenFewerThanFourComponents_throwsIllegalArgumentException() {
        final var values = new double[]{1.0, 0.0, 0.0, 1.0, 0.0, 0.0};

        assertThrows(IllegalArgumentException.class,
                () -> new SlerpKeyframeInterpolator(X, values, QUATERNION - 1, 0));
    }

    /**
     * A quaternion of zeros is rejected, in the first and in the last keyframe.
     *
     * @param keyframe keyframe having the quaternion of zeros.
     */
    @ParameterizedTest
    @ValueSource(ints = {0, 1})
    void constructor_whenQuaternionIsZero_throwsIllegalArgumentException(final int keyframe) {
        final var values = VALUES.clone();
        Arrays.fill(values, keyframe * QUATERNION, (keyframe + 1) * QUATERNION, 0.0);

        assertThrows(IllegalArgumentException.class,
                () -> new SlerpKeyframeInterpolator(X, values, QUATERNION, 0));
    }

    /**
     * A quaternion with a NaN or infinite component is rejected, in the first and in the last keyframe.
     *
     * @param invalid value of the invalid component.
     */
    @ParameterizedTest
    @ValueSource(doubles = {Double.NaN, Double.POSITIVE_INFINITY, Double.NEGATIVE_INFINITY})
    void constructor_whenQuaternionIsNotFinite_throwsIllegalArgumentException(final double invalid) {
        final var first = VALUES.clone();
        first[1] = invalid;
        final var last = VALUES.clone();
        last[QUATERNION + 1] = invalid;

        assertThrows(IllegalArgumentException.class,
                () -> new SlerpKeyframeInterpolator(X, first, QUATERNION, 0));
        assertThrows(IllegalArgumentException.class,
                () -> new SlerpKeyframeInterpolator(X, last, QUATERNION, 0));
    }

    /**
     * Null arrays of doubles are rejected.
     */
    @Test
    void constructor_whenDoubleArraysAreNull_throwsIllegalArgumentException() {
        assertThrows(IllegalArgumentException.class,
                () -> new SlerpKeyframeInterpolator((double[]) null, VALUES, QUATERNION, 0));
        assertThrows(IllegalArgumentException.class,
                () -> new SlerpKeyframeInterpolator(X, null, QUATERNION, 0));
    }

    /**
     * Null arrays of floats are rejected.
     */
    @Test
    void constructor_whenFloatArraysAreNull_throwsIllegalArgumentException() {
        final var x = toFloats(X);
        final var values = toFloats(VALUES);

        assertThrows(IllegalArgumentException.class,
                () -> new SlerpKeyframeInterpolator(null, values, QUATERNION, 0));
        assertThrows(IllegalArgumentException.class,
                () -> new SlerpKeyframeInterpolator(x, (float[]) null, QUATERNION, 0));
    }

    /**
     * Out of range, also at infinite times, the first and last quaternions are held and are unit.
     */
    @Test
    void interpolate_whenOutOfRange_holdsUnitQuaternions() {
        final var interpolator = new SlerpKeyframeInterpolator(X, VALUES, QUATERNION, 0);

        assertQuaternion(FIRST, interpolator, Double.NEGATIVE_INFINITY);
        assertQuaternion(FIRST, interpolator, X[0] - 1.0);
        assertQuaternion(LAST, interpolator, X[1] + 1.0);
        assertQuaternion(LAST, interpolator, Double.POSITIVE_INFINITY);
    }

    /**
     * A track with one keyframe gives its unit quaternion at any time, with and without extrapolation.
     *
     * @param extrapolate whether the interpolator extrapolates.
     */
    @ParameterizedTest
    @ValueSource(booleans = {false, true})
    void interpolate_whenOneKeyframe_returnsItsUnitQuaternion(final boolean extrapolate) {
        final var interpolator = new SlerpKeyframeInterpolator(new double[]{X[0]},
                new double[]{0.0, 0.0, 3.0, 4.0}, QUATERNION, 0, extrapolate);

        assertQuaternion(LAST, interpolator, X[0] - 1.0);
        assertQuaternion(LAST, interpolator, X[0]);
        assertQuaternion(LAST, interpolator, X[0] + 1.0);
    }

    /**
     * At the keyframes of a random track, their quaternions are returned.
     */
    @Test
    void interpolate_whenAtKeyframes_matchesReferenceSlerp() {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        for (var t = 0; t < TRIALS; t++) {
            final var track = Track.random(randomizer);
            final var interpolator = track.interpolator(false);

            for (var k = 0; k < KEYFRAMES; k++) {
                assertQuaternion(track.quaternion(k), interpolator, track.times[k]);
            }
        }
    }

    /**
     * Between the keyframes of a random track, the result matches the reference slerp.
     */
    @Test
    void interpolate_whenBetweenKeyframes_matchesReferenceSlerp() {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        for (var t = 0; t < TRIALS; t++) {
            final var track = Track.random(randomizer);
            final var interpolator = track.interpolator(false);

            for (var k = 0; k < KEYFRAMES - 1; k++) {
                final var s = randomizer.nextDouble(0.0, 1.0);
                assertQuaternion(track.expected(k, s), interpolator, track.time(k, s));
            }
        }
    }

    /**
     * Out of the range of a random track, the first and last quaternions are held.
     */
    @Test
    void interpolate_whenOutOfRangeOfRandomTrack_holdsQuaternions() {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        for (var t = 0; t < TRIALS; t++) {
            final var track = Track.random(randomizer);
            final var interpolator = track.interpolator(false);

            assertQuaternion(track.quaternion(0), interpolator, track.time(0, -randomizer.nextDouble(0.0, 1.0)));
            assertQuaternion(track.quaternion(KEYFRAMES - 1), interpolator,
                    track.time(KEYFRAMES - 2, 1.0 + randomizer.nextDouble(0.0, 1.0)));
        }
    }

    /**
     * Out of the range of a random track, the first and last rotations continue when extrapolating.
     */
    @Test
    void interpolate_whenOutOfRangeAndExtrapolating_matchesReferenceSlerp() {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        for (var t = 0; t < TRIALS; t++) {
            final var track = Track.random(randomizer);
            final var interpolator = track.interpolator(true);
            final var before = -randomizer.nextDouble(0.0, 1.0);
            final var after = 1.0 + randomizer.nextDouble(0.0, 1.0);

            assertQuaternion(track.expected(0, before), interpolator, track.time(0, before));
            assertQuaternion(track.expected(KEYFRAMES - 2, after), interpolator, track.time(KEYFRAMES - 2, after));
        }
    }

    /**
     * Far out of range, two equal quaternions give that quaternion when extrapolating.
     *
     * @param x time to interpolate at.
     */
    @ParameterizedTest
    @ValueSource(doubles = {FAR, -FAR})
    void interpolate_whenExtrapolatingFarFromEqualQuaternions_returnsThatQuaternion(final double x) {
        final var interpolator = new SlerpKeyframeInterpolator(X, concatenate(LAST, LAST), QUATERNION, 0, true);

        assertQuaternion(LAST, interpolator, x);
    }

    /**
     * A quaternion followed by its opposite does not turn.
     */
    @Test
    void interpolate_whenFollowedByOppositeQuaternion_doesNotTurn() {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        for (var t = 0; t < TRIALS; t++) {
            final var q = randomUnit(randomizer, QUATERNION);
            final var values = concatenate(q, negate(q));
            final var interpolator = new SlerpKeyframeInterpolator(X, values, QUATERNION, 0);

            for (var i = 0; i < SAMPLES; i++) {
                assertQuaternion(q, interpolator, X[0] + (double) i / SAMPLES);
            }
            assertQuaternion(negate(q), interpolator, X[1]);
        }
    }

    /**
     * Negating some keyframes of a track gives the same rotations.
     */
    @Test
    void interpolate_whenSomeKeyframesAreNegated_returnsSameRotations() {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        for (var t = 0; t < TRIALS; t++) {
            final var track = Track.random(randomizer);
            final var negated = track.values.clone();
            for (var k = 0; k < KEYFRAMES; k++) {
                if (randomizer.nextDouble(0.0, 1.0) < NEGATION_PROBABILITY) {
                    for (var i = k * QUATERNION; i < (k + 1) * QUATERNION; i++) {
                        negated[i] = -negated[i];
                    }
                }
            }
            final var interpolator = new SlerpKeyframeInterpolator(track.times, negated, QUATERNION, 0);

            for (var k = 0; k < KEYFRAMES - 1; k++) {
                final var s = randomizer.nextDouble(0.0, 1.0);
                final var result = new double[QUATERNION];
                interpolator.interpolate(track.time(k, s), result, 0);

                final var expected = track.expected(k, s);
                final var sameSign = dot(expected, result) >= 0.0;
                assertArrayEquals(sameSign ? expected : negate(expected), result, TOLERANCE);
            }
        }
    }

    /**
     * Quaternions separated by angles close to 0 or to pi match the reference slerp.
     *
     * @param angle angle of the rotation between both keyframes.
     */
    @ParameterizedTest
    @ValueSource(doubles = {0.0, TINY_ANGLE, -TINY_ANGLE, SMALL_ANGLE, MODERATE_ANGLE, Math.PI - MODERATE_ANGLE,
            Math.PI - SMALL_ANGLE, Math.PI - TINY_ANGLE, TINY_ANGLE - Math.PI})
    void interpolate_whenAngleIsCloseToTheLimits_matchesReferenceSlerp(final double angle) {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        for (var t = 0; t < TRIALS; t++) {
            final var q0 = randomUnit(randomizer, QUATERNION);
            final var axis = randomUnit(randomizer, QUATERNION - 1);
            final var values = concatenate(q0, multiply(q0, rotation(axis, angle)));
            final var interpolator = new SlerpKeyframeInterpolator(X, values, QUATERNION, 0);

            for (var i = 0; i <= SAMPLES; i++) {
                final var s = (double) i / SAMPLES;
                assertQuaternion(multiply(q0, rotation(axis, s * angle)), interpolator, X[0] + s);
            }
        }
    }

    /**
     * Multiplying the keyframes by positive factors does not change the result.
     */
    @Test
    void interpolate_whenKeyframesAreScaled_returnsSameResult() {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        for (var t = 0; t < TRIALS; t++) {
            final var track = Track.random(randomizer);
            final var scaled = track.values.clone();
            for (var k = 0; k < KEYFRAMES; k++) {
                final var factor = randomizer.nextDouble(MIN_FACTOR, MAX_FACTOR);
                for (var i = k * QUATERNION; i < (k + 1) * QUATERNION; i++) {
                    scaled[i] *= factor;
                }
            }
            final var interpolator = new SlerpKeyframeInterpolator(track.times, scaled, QUATERNION, 0);

            for (var k = 0; k < KEYFRAMES - 1; k++) {
                final var s = randomizer.nextDouble(0.0, 1.0);
                assertQuaternion(track.expected(k, s), interpolator, track.time(k, s));
            }
            assertQuaternion(track.quaternion(KEYFRAMES - 1), interpolator, track.times[KEYFRAMES - 1]);
        }
    }

    /**
     * With the scalar last instead of first, the result is the same with its components reordered.
     */
    @Test
    void interpolate_whenScalarIsLast_returnsReorderedResult() {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        for (var t = 0; t < TRIALS; t++) {
            final var track = Track.random(randomizer);
            final var reordered = new double[track.values.length];
            for (var k = 0; k < KEYFRAMES; k++) {
                final var q = scalarLast(track.quaternion(k));
                System.arraycopy(q, 0, reordered, k * QUATERNION, QUATERNION);
            }
            final var interpolator = new SlerpKeyframeInterpolator(track.times, reordered, QUATERNION, 0);

            for (var k = 0; k < KEYFRAMES - 1; k++) {
                final var s = randomizer.nextDouble(0.0, 1.0);
                assertQuaternion(scalarLast(track.expected(k, s)), interpolator, track.time(k, s));
            }
        }
    }

    /**
     * The components outside the quaternion are exactly the linear ones, and no other position is modified.
     *
     * @param position position of the quaternion.
     */
    @ParameterizedTest
    @ValueSource(ints = {0, QUATERNION - 1, QUATERNION})
    void interpolate_whenOtherComponents_matchesLinearInterpolator(final int position) {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        for (var t = 0; t < TRIALS; t++) {
            final var times = randomTimes(randomizer);
            final var values = new double[KEYFRAMES * MIXED_COMPONENTS];
            for (var i = 0; i < values.length; i++) {
                values[i] = randomizer.nextDouble(-MAX_VALUE, MAX_VALUE);
            }

            for (final var extrapolate : new boolean[]{false, true}) {
                final var linear = new LinearKeyframeInterpolator(times, values, MIXED_COMPONENTS, extrapolate);
                final var slerp = new SlerpKeyframeInterpolator(times, values, MIXED_COMPONENTS, position,
                        extrapolate);
                final var x = randomizer.nextDouble(times[0] - 1.0, times[KEYFRAMES - 1] + 1.0);
                final var expected = new double[MIXED_COMPONENTS + 2 * OFFSET];
                final var result = new double[expected.length];
                Arrays.fill(expected, UNTOUCHED);
                Arrays.fill(result, UNTOUCHED);

                assertEquals(linear.interpolate(x, expected, OFFSET), slerp.interpolate(x, result, OFFSET));

                final var from = OFFSET + position;
                final var norm = Math.sqrt(dot(Arrays.copyOfRange(result, from, from + QUATERNION),
                        Arrays.copyOfRange(result, from, from + QUATERNION)));
                assertEquals(1.0, norm, TOLERANCE);
                System.arraycopy(result, from, expected, from, QUATERNION);
                assertArrayEquals(expected, result);
            }
        }
    }

    /**
     * Checks the sizes of an interpolator of the fixed times.
     *
     * @param interpolator interpolator to be checked.
     * @param components expected number of components.
     * @param position expected position of the quaternion.
     */
    private static void assertSizes(final SlerpKeyframeInterpolator interpolator, final int components,
                                    final int position) {
        assertEquals(X.length, interpolator.getNumberOfKeyframes());
        assertEquals(components, interpolator.getNumberOfComponents());
        assertEquals(position, interpolator.getQuaternionPosition());
    }

    /**
     * Checks the quaternion given by an interpolator of quaternions at a time.
     *
     * @param expected expected quaternion.
     * @param interpolator interpolator of values of four components.
     * @param x time to interpolate at.
     */
    private static void assertQuaternion(final double[] expected, final SlerpKeyframeInterpolator interpolator,
                                         final double x) {
        final var result = new double[QUATERNION];

        interpolator.interpolate(x, result, 0);

        assertArrayEquals(expected, result, TOLERANCE);
    }

    /**
     * Creates random times of keyframes.
     *
     * @param randomizer source of random values.
     * @return strictly increasing times.
     */
    private static double[] randomTimes(final UniformRandomizer randomizer) {
        final var times = new double[KEYFRAMES];
        for (var k = 1; k < KEYFRAMES; k++) {
            times[k] = times[k - 1] + randomizer.nextDouble(MIN_DURATION, MAX_DURATION);
        }
        return times;
    }

    /**
     * Creates a random vector of unit norm.
     *
     * @param randomizer source of random values.
     * @param length number of components.
     * @return unit vector.
     */
    private static double[] randomUnit(final UniformRandomizer randomizer, final int length) {
        final var result = new double[length];
        for (var i = 0; i < length; i++) {
            result[i] = randomizer.nextDouble(-1.0, 1.0);
        }
        final var norm = Math.sqrt(dot(result, result));
        for (var i = 0; i < length; i++) {
            result[i] /= norm;
        }
        return result;
    }

    /**
     * Creates the quaternion, with the scalar first, of a rotation.
     *
     * @param axis unit axis of the rotation.
     * @param angle angle of the rotation.
     * @return quaternion of the rotation.
     */
    private static double[] rotation(final double[] axis, final double angle) {
        final var sin = Math.sin(angle / 2.0);
        return new double[]{Math.cos(angle / 2.0), sin * axis[0], sin * axis[1], sin * axis[2]};
    }

    /**
     * Multiplies two quaternions having the scalar first.
     *
     * @param a first quaternion.
     * @param b second quaternion.
     * @return product of the quaternions.
     */
    private static double[] multiply(final double[] a, final double[] b) {
        return new double[]{
                a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3],
                a[0] * b[1] + a[1] * b[0] + a[2] * b[3] - a[3] * b[2],
                a[0] * b[2] - a[1] * b[3] + a[2] * b[0] + a[3] * b[1],
                a[0] * b[3] + a[1] * b[2] - a[2] * b[1] + a[3] * b[0]};
    }

    /**
     * Gets the dot product of two vectors.
     *
     * @param a first vector.
     * @param b second vector.
     * @return dot product.
     */
    private static double dot(final double[] a, final double[] b) {
        var result = 0.0;
        for (var i = 0; i < a.length; i++) {
            result += a[i] * b[i];
        }
        return result;
    }

    /**
     * Gets the opposite of a quaternion.
     *
     * @param q quaternion.
     * @return quaternion with all its components negated.
     */
    private static double[] negate(final double[] q) {
        return Arrays.stream(q).map(value -> -value).toArray();
    }

    /**
     * Moves the scalar of a quaternion from the first position to the last one.
     *
     * @param q quaternion having the scalar first.
     * @return quaternion having the scalar last.
     */
    private static double[] scalarLast(final double[] q) {
        return new double[]{q[1], q[2], q[3], q[0]};
    }

    /**
     * Joins two quaternions into the values of two keyframes.
     *
     * @param first first quaternion.
     * @param second second quaternion.
     * @return values of both keyframes.
     */
    private static double[] concatenate(final double[] first, final double[] second) {
        final var result = Arrays.copyOf(first, first.length + second.length);
        System.arraycopy(second, 0, result, first.length, second.length);
        return result;
    }

    /**
     * Converts an array of doubles into an array of floats.
     *
     * @param array array of doubles.
     * @return array of floats.
     */
    private static float[] toFloats(final double[] array) {
        final var result = new float[array.length];
        for (var i = 0; i < array.length; i++) {
            result[i] = (float) array[i];
        }
        return result;
    }

    /**
     * Random track of quaternions, each one being the previous one followed by a rotation, which gives a reference
     * slerp independent of the formula of the tested class.
     *
     * @param times times of the keyframes.
     * @param values quaternions of the keyframes, having the scalar first.
     * @param axes axis of the rotation of each segment.
     * @param angles angle of the rotation of each segment, in (-pi, pi).
     */
    private record Track(double[] times, double[] values, double[][] axes, double[] angles) {

        /**
         * Creates a random track.
         *
         * @param randomizer source of random values.
         * @return track.
         */
        private static Track random(final UniformRandomizer randomizer) {
            final var values = new double[KEYFRAMES * QUATERNION];
            final var axes = new double[KEYFRAMES - 1][];
            final var angles = new double[KEYFRAMES - 1];
            var q = randomUnit(randomizer, QUATERNION);
            System.arraycopy(q, 0, values, 0, QUATERNION);
            for (var k = 0; k < KEYFRAMES - 1; k++) {
                axes[k] = randomUnit(randomizer, QUATERNION - 1);
                angles[k] = randomizer.nextDouble(-Math.PI, Math.PI);
                q = multiply(q, rotation(axes[k], angles[k]));
                System.arraycopy(q, 0, values, (k + 1) * QUATERNION, QUATERNION);
            }
            return new Track(randomTimes(randomizer), values, axes, angles);
        }

        /**
         * Creates an interpolator of the track.
         *
         * @param extrapolate whether the interpolator extrapolates.
         * @return interpolator.
         */
        private SlerpKeyframeInterpolator interpolator(final boolean extrapolate) {
            return new SlerpKeyframeInterpolator(times, values, QUATERNION, 0, extrapolate);
        }

        /**
         * Gets the quaternion of a keyframe.
         *
         * @param keyframe index of the keyframe.
         * @return quaternion.
         */
        private double[] quaternion(final int keyframe) {
            return Arrays.copyOfRange(values, keyframe * QUATERNION, (keyframe + 1) * QUATERNION);
        }

        /**
         * Gets the time at a fraction of a segment.
         *
         * @param segment segment.
         * @param s fraction of the segment.
         * @return time.
         */
        private double time(final int segment, final double s) {
            return times[segment] + s * (times[segment + 1] - times[segment]);
        }

        /**
         * Gets the reference slerp at a fraction of a segment.
         *
         * @param segment segment.
         * @param s fraction of the segment.
         * @return quaternion.
         */
        private double[] expected(final int segment, final double s) {
            return multiply(quaternion(segment), rotation(axes[segment], s * angles[segment]));
        }
    }
}
