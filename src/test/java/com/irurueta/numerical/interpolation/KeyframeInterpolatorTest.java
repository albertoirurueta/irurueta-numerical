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

import static org.junit.jupiter.api.Assertions.assertAll;
import static org.junit.jupiter.api.Assertions.assertArrayEquals;
import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;
import static org.junit.jupiter.api.Assumptions.assumeTrue;
import static org.mockito.ArgumentMatchers.any;
import static org.mockito.ArgumentMatchers.anyDouble;
import static org.mockito.ArgumentMatchers.anyInt;
import static org.mockito.Mockito.CALLS_REAL_METHODS;
import static org.mockito.Mockito.mock;
import static org.mockito.Mockito.never;
import static org.mockito.Mockito.verify;
import static org.mockito.Mockito.withSettings;

import com.irurueta.statistics.UniformRandomizer;
import com.sun.management.ThreadMXBean;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.EnumSource;
import org.mockito.MockMakers;

import java.lang.management.ManagementFactory;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Random;
import java.util.concurrent.Callable;
import java.util.concurrent.CountDownLatch;
import java.util.concurrent.ExecutionException;
import java.util.concurrent.Executors;

/**
 * Unit tests for {@link KeyframeInterpolator}.
 */
class KeyframeInterpolatorTest {

    /**
     * Seed of the random generator.
     */
    private static final long SEED = 1234L;

    /**
     * Number of components of each value.
     */
    private static final int COMPONENTS = 2;

    /**
     * Number of components that makes the required number of values of four keyframes overflow an integer.
     */
    private static final int OVERFLOWING_COMPONENTS = Integer.MAX_VALUE / 2 + 1;

    /**
     * Times of the keyframes.
     */
    private static final double[] X = {1.0, 2.0, 4.0};

    /**
     * Values of the keyframes.
     */
    private static final double[] VALUES = {10.0, 11.0, 20.0, 21.0, 30.0, 31.0};

    /**
     * Largest number of keyframes of the random tracks.
     */
    private static final int MAX_KEYFRAMES = 40;

    /**
     * Number of random times checked for each hint.
     */
    private static final int TRIALS = 20;

    /**
     * Smallest distance between random keyframes.
     */
    private static final double MIN_INTERVAL = 0.1;

    /**
     * Largest distance between random keyframes.
     */
    private static final double MAX_INTERVAL = 10.0;

    /**
     * Value used to fill the result arrays before writing into them.
     */
    private static final double UNTOUCHED = -1.0;

    /**
     * Length of the result arrays used to check the written range.
     */
    private static final int RESULT_LENGTH = 6;

    /**
     * Position where values are written in the result arrays.
     */
    private static final int OFFSET = 3;

    /**
     * Distance out of the range of the keyframes.
     */
    private static final double OUT_OF_RANGE = 100.0;

    /**
     * Number of random tracks compared between modes, layouts or types.
     */
    private static final int TRACKS = 100;

    /**
     * Largest number of keyframes of the tracks compared between modes, layouts or types.
     */
    private static final int MAX_COMPARED_KEYFRAMES = 10;

    /**
     * Number of random times evaluated on each compared track.
     */
    private static final int SAMPLES = 100;

    /**
     * Number of components of the tracks that are split into tracks of one component.
     */
    private static final int SPLIT_COMPONENTS = 3;

    /**
     * Number of components of the slerp tracks: a quaternion between two linear components.
     */
    private static final int SLERP_COMPONENTS = 6;

    /**
     * Component where the quaternion of the slerp tracks starts.
     */
    private static final int SLERP_QUATERNION_POSITION = 1;

    /**
     * Largest absolute value of the random values and tangents.
     */
    private static final double MAX_VALUE = 1.0;

    /**
     * Distance that random control points can be out of their segment, relative to its length.
     */
    private static final double CONTROL_MARGIN = 0.2;

    /**
     * Largest difference accepted between a Bezier curve and its equivalent Hermite curve.
     */
    private static final double HERMITE_TOLERANCE = 1e-12;

    /**
     * Divisor relating the tangent at an end of a segment with the distance to its Bezier control point.
     */
    private static final double DEGREE = 3.0;

    /**
     * Number of evaluations whose allocations are measured, which is also the number used to warm up.
     */
    private static final int EVALUATIONS = 100_000;

    /**
     * Allocated bytes per evaluation that must not be reached.
     */
    private static final double MAX_BYTES_PER_EVALUATION = 0.1;

    /**
     * Number of threads sharing one instance.
     */
    private static final int THREADS = 8;

    /**
     * Number of times each thread evaluates all the times.
     */
    private static final int ROUNDS = 20;

    /**
     * Number of times evaluated by each thread on each round.
     */
    private static final int SHARED_SAMPLES = 1000;

    /**
     * A track without keyframes is rejected.
     */
    @Test
    void constructor_whenNoKeyframes_throwsIllegalArgumentException() {
        assertInvalid(new double[0], new double[0], COMPONENTS);
    }

    /**
     * A null array of times is rejected.
     */
    @Test
    void constructor_whenTimesAreNull_throwsIllegalArgumentException() {
        assertInvalid(null, VALUES, COMPONENTS);
    }

    /**
     * A null array of values is rejected.
     */
    @Test
    void constructor_whenValuesAreNull_throwsIllegalArgumentException() {
        assertInvalid(X, null, COMPONENTS);
    }

    /**
     * Zero components are rejected.
     */
    @Test
    void constructor_whenZeroComponents_throwsIllegalArgumentException() {
        assertInvalid(X, new double[0], 0);
    }

    /**
     * A negative number of components is rejected.
     */
    @Test
    void constructor_whenNegativeComponents_throwsIllegalArgumentException() {
        assertInvalid(X, VALUES, -1);
    }

    /**
     * Fewer values than required are rejected.
     */
    @Test
    void constructor_whenValuesAreTooShort_throwsIllegalArgumentException() {
        assertInvalid(X, Arrays.copyOf(VALUES, VALUES.length - 1), COMPONENTS);
    }

    /**
     * More values than required are rejected.
     */
    @Test
    void constructor_whenValuesAreTooLong_throwsIllegalArgumentException() {
        assertInvalid(X, Arrays.copyOf(VALUES, VALUES.length + 1), COMPONENTS);
    }

    /**
     * A number of values that overflows an integer is rejected.
     */
    @Test
    void constructor_whenRequiredLengthOverflows_throwsIllegalArgumentException() {
        assertInvalid(new double[]{1.0, 2.0, 3.0, 4.0}, new double[0], OVERFLOWING_COMPONENTS);
    }

    /**
     * A NaN time is rejected.
     */
    @Test
    void constructor_whenTimeIsNaN_throwsIllegalArgumentException() {
        assertInvalid(new double[]{1.0, Double.NaN, 4.0}, VALUES, COMPONENTS);
    }

    /**
     * An infinite first time is rejected.
     */
    @Test
    void constructor_whenTimeIsNegativeInfinity_throwsIllegalArgumentException() {
        assertInvalid(new double[]{Double.NEGATIVE_INFINITY, 2.0, 4.0}, VALUES, COMPONENTS);
    }

    /**
     * An infinite last time is rejected.
     */
    @Test
    void constructor_whenTimeIsPositiveInfinity_throwsIllegalArgumentException() {
        assertInvalid(new double[]{1.0, 2.0, Double.POSITIVE_INFINITY}, VALUES, COMPONENTS);
    }

    /**
     * Two equal times are rejected.
     */
    @Test
    void constructor_whenTimesAreEqual_throwsIllegalArgumentException() {
        assertInvalid(new double[]{1.0, 2.0, 2.0}, VALUES, COMPONENTS);
    }

    /**
     * Decreasing times are rejected.
     */
    @Test
    void constructor_whenTimesDecrease_throwsIllegalArgumentException() {
        assertInvalid(new double[]{4.0, 2.0, 1.0}, VALUES, COMPONENTS);
    }

    /**
     * A NaN time to interpolate at is rejected.
     */
    @Test
    void interpolate_whenXIsNaN_throwsIllegalArgumentException() {
        final var interpolator = new StepKeyframeInterpolator(X, VALUES, COMPONENTS);
        final var result = new double[COMPONENTS];

        assertAll(
                () -> assertThrows(IllegalArgumentException.class,
                        () -> interpolator.interpolate(Double.NaN, result, 0)),
                () -> assertThrows(IllegalArgumentException.class,
                        () -> interpolator.interpolate(Double.NaN, 0, result, 0)));
    }

    /**
     * A null result array is rejected.
     */
    @Test
    void interpolate_whenResultIsNull_throwsIllegalArgumentException() {
        final var interpolator = new StepKeyframeInterpolator(X, VALUES, COMPONENTS);

        assertAll(
                () -> assertThrows(IllegalArgumentException.class,
                        () -> interpolator.interpolate(X[0], null, 0)),
                () -> assertThrows(IllegalArgumentException.class,
                        () -> interpolator.interpolate(X[0], 0, null, 0)));
    }

    /**
     * A negative offset is rejected.
     */
    @Test
    void interpolate_whenOffsetIsNegative_throwsIllegalArgumentException() {
        assertDoesNotFit(COMPONENTS, -1);
    }

    /**
     * An offset leaving no room for all components is rejected.
     */
    @Test
    void interpolate_whenComponentsDoNotFitAtOffset_throwsIllegalArgumentException() {
        assertDoesNotFit(COMPONENTS, 1);
    }

    /**
     * A result array shorter than the number of components is rejected.
     */
    @Test
    void interpolate_whenResultIsTooShort_throwsIllegalArgumentException() {
        assertDoesNotFit(COMPONENTS - 1, 0);
    }

    /**
     * Positions of the result array out of the written range do not change.
     */
    @Test
    void interpolate_whenOffsetIsGiven_writesOnlyTheComponents() {
        final var interpolator = new StepKeyframeInterpolator(X, VALUES, COMPONENTS);
        final var result = new double[RESULT_LENGTH];
        Arrays.fill(result, UNTOUCHED);

        interpolator.interpolate(X[1], result, OFFSET);

        assertArrayEquals(new double[]{UNTOUCHED, UNTOUCHED, UNTOUCHED, 20.0, 21.0, UNTOUCHED}, result);
    }

    /**
     * Any hint gives the same segment and values as no hint.
     */
    @Test
    void interpolate_whenAnyHintIsGiven_returnsSameResultAsWithoutHint() {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        for (var keyframes = 1; keyframes <= MAX_KEYFRAMES; keyframes++) {
            final var x = new double[keyframes];
            final var values = new double[keyframes];
            var time = 0.0;
            for (var i = 0; i < keyframes; i++) {
                time += randomizer.nextDouble(MIN_INTERVAL, MAX_INTERVAL);
                x[i] = time;
                values[i] = i;
            }
            final var interpolator = new StepKeyframeInterpolator(x, values, 1);

            for (var hint = -1; hint <= keyframes; hint++) {
                for (var t = 0; t < TRIALS; t++) {
                    assertSameAsWithoutHint(interpolator, randomizer.nextDouble(0.0, time + MAX_INTERVAL), hint);
                    assertSameAsWithoutHint(interpolator, x[randomizer.nextInt(0, keyframes)], hint);
                }
            }
        }
    }

    /**
     * Out of range times are evaluated on the first and last segments when extrapolating.
     */
    @Test
    void interpolate_whenExtrapolatingOutOfRange_evaluatesEndSegments() {
        final var interpolator = newMock(true);
        final var result = new double[COMPONENTS];
        final var before = X[0] - OUT_OF_RANGE;
        final var after = X[2] + OUT_OF_RANGE;

        assertEquals(0, interpolator.interpolate(before, result, 0));
        assertEquals(1, interpolator.interpolate(after, result, 0));

        verify(interpolator).evaluate(0, before, result, 0);
        verify(interpolator).evaluate(1, after, result, 0);
    }

    /**
     * At the last keyframe the last value is written without evaluating, also when extrapolating.
     */
    @Test
    void interpolate_whenExtrapolatingAtLastKeyframe_writesLastValue() {
        final var interpolator = newMock(true);
        final var result = new double[COMPONENTS];

        interpolator.interpolate(X[2], result, 0);

        assertArrayEquals(new double[]{30.0, 31.0}, result);
        verify(interpolator, never()).evaluate(anyInt(), anyDouble(), any(), anyInt());
    }

    /**
     * Out of range times are not evaluated when holding.
     */
    @Test
    void interpolate_whenHoldingOutOfRange_writesEndValuesWithoutEvaluating() {
        final var interpolator = newMock(false);
        final var before = new double[COMPONENTS];
        final var after = new double[COMPONENTS];

        interpolator.interpolate(Double.NEGATIVE_INFINITY, before, 0);
        interpolator.interpolate(Double.POSITIVE_INFINITY, after, 0);

        assertArrayEquals(new double[]{10.0, 11.0}, before);
        assertArrayEquals(new double[]{30.0, 31.0}, after);
        verify(interpolator, never()).evaluate(anyInt(), anyDouble(), any(), anyInt());
    }

    /**
     * A track with one keyframe is never evaluated, even when extrapolating.
     */
    @Test
    void interpolate_whenExtrapolatingWithOneKeyframe_writesItsValue() {
        final var interpolator = mock(KeyframeInterpolator.class, withSettings()
                .useConstructor(KeyframeArray.of(new double[]{X[0]}), KeyframeArray.of(new double[]{VALUES[0]}), 1,
                        true)
                .mockMaker(MockMakers.SUBCLASS)
                .defaultAnswer(CALLS_REAL_METHODS));
        final var result = new double[1];

        assertEquals(0, interpolator.interpolate(X[0] + OUT_OF_RANGE, result, 0));

        assertEquals(VALUES[0], result[0]);
        verify(interpolator, never()).evaluate(anyInt(), anyDouble(), any(), anyInt());
    }

    /**
     * A companion array of the expected length is accepted and any other one is rejected.
     */
    @Test
    void requireLength_whenLengthDiffers_throwsIllegalArgumentException() {
        final var array = KeyframeArray.of(VALUES);

        KeyframeInterpolator.requireLength(array, VALUES.length, "tangents");

        assertThrows(IllegalArgumentException.class,
                () -> KeyframeInterpolator.requireLength(array, VALUES.length + 1L, "tangents"));
    }

    /**
     * A Bezier curve with its control points at one and two thirds of each interval gives the same values as the
     * Hermite curve with the equivalent tangents.
     */
    @Test
    void interpolate_whenBezierControlPointsAreAtThirds_matchesHermite() {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        for (var i = 0; i < TRACKS; i++) {
            final var keyframes = randomizer.nextInt(2, MAX_COMPARED_KEYFRAMES + 1);
            final var track = randomTrack(randomizer, keyframes, SPLIT_COMPONENTS, false);
            final var x = track.x();
            final var values = track.values();
            final var controls = (keyframes - 1) * SPLIT_COMPONENTS;
            final var c1x = new double[controls];
            final var c1y = new double[controls];
            final var c2x = new double[controls];
            final var c2y = new double[controls];
            for (var k = 0; k < keyframes - 1; k++) {
                final var d = x[k + 1] - x[k];
                for (var c = 0; c < SPLIT_COMPONENTS; c++) {
                    final var index = k * SPLIT_COMPONENTS + c;
                    final var next = index + SPLIT_COMPONENTS;
                    c1x[index] = x[k] + d / DEGREE;
                    c2x[index] = x[k + 1] - d / DEGREE;
                    c1y[index] = values[index] + d * track.outTangents()[index] / DEGREE;
                    c2y[index] = values[next] - d * track.inTangents()[next] / DEGREE;
                }
            }
            final var bezier = new BezierKeyframeInterpolator(x, values, c1x, c1y, c2x, c2y, SPLIT_COMPONENTS);
            final var hermite = createInterpolator(Mode.HERMITE, track);
            final var expected = new double[SPLIT_COMPONENTS];
            final var result = new double[SPLIT_COMPONENTS];

            for (final var time : randomTimes(randomizer, x, SAMPLES)) {
                hermite.interpolate(time, expected, 0);
                bezier.interpolate(time, result, 0);

                assertArrayEquals(expected, result, HERMITE_TOLERANCE);
            }
        }
    }

    /**
     * A track of several components gives the same values as one track per component, at any offset. Slerp is
     * excluded because a quaternion cannot be split into components.
     *
     * @param mode interpolation mode.
     */
    @ParameterizedTest
    @EnumSource(mode = EnumSource.Mode.EXCLUDE, names = "SLERP")
    void interpolate_whenTrackHasSeveralComponents_matchesTracksOfOneComponent(final Mode mode) {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        for (var i = 0; i < TRACKS; i++) {
            final var keyframes = randomizer.nextInt(1, MAX_COMPARED_KEYFRAMES + 1);
            final var track = randomTrack(randomizer, keyframes, SPLIT_COMPONENTS, mode == Mode.BEZIER_SHARED_X);
            final var interpolator = createInterpolator(mode, track);
            final var times = randomTimes(randomizer, track.x(), SAMPLES);

            for (var c = 0; c < SPLIT_COMPONENTS; c++) {
                final var single = createInterpolator(mode, track.component(c));
                assertSameComponent(interpolator, single, c, times, 0);
                assertSameComponent(interpolator, single, c, times, OFFSET);
            }
        }
    }

    /**
     * After warming up, evaluating a track with or without a hint does not allocate memory.
     *
     * @param mode interpolation mode.
     */
    @ParameterizedTest
    @EnumSource(Mode.class)
    void interpolate_whenEvaluatedRepeatedly_doesNotAllocate(final Mode mode) {
        final var bean = ManagementFactory.getThreadMXBean();
        assumeTrue(bean instanceof ThreadMXBean);
        final var threadBean = (ThreadMXBean) bean;
        assumeTrue(threadBean.isThreadAllocatedMemorySupported());
        assumeTrue(threadBean.isThreadAllocatedMemoryEnabled());

        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var components = componentsOf(mode);
        final var track = randomTrack(randomizer, MAX_KEYFRAMES, components, mode == Mode.BEZIER_SHARED_X);
        final var interpolator = createInterpolator(mode, track);
        final var times = randomTimes(randomizer, track.x(), SHARED_SAMPLES);
        final var result = new double[components];
        evaluateWithoutHint(interpolator, times, result);
        evaluateWithHint(interpolator, times, result);

        final var start = threadBean.getCurrentThreadAllocatedBytes();
        evaluateWithoutHint(interpolator, times, result);
        final var middle = threadBean.getCurrentThreadAllocatedBytes();
        evaluateWithHint(interpolator, times, result);
        final var end = threadBean.getCurrentThreadAllocatedBytes();

        final var limit = MAX_BYTES_PER_EVALUATION * EVALUATIONS;
        assertAll(
                () -> assertTrue(middle - start < limit, () -> "allocated without hint: " + (middle - start)),
                () -> assertTrue(end - middle < limit, () -> "allocated with hint: " + (end - middle)));
    }

    /**
     * Several threads sharing one instance get exactly the same values as a single thread.
     *
     * @param mode interpolation mode.
     * @throws InterruptedException if the test is interrupted while waiting for the threads.
     * @throws ExecutionException if a thread fails.
     */
    @ParameterizedTest
    @EnumSource(Mode.class)
    void interpolate_whenInstanceIsSharedByThreads_matchesSingleThread(final Mode mode)
            throws InterruptedException, ExecutionException {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        final var components = componentsOf(mode);
        final var track = randomTrack(randomizer, MAX_KEYFRAMES, components, mode == Mode.BEZIER_SHARED_X);
        final var interpolator = createInterpolator(mode, track);
        final var times = randomTimes(randomizer, track.x(), SHARED_SAMPLES);
        final var expected = new double[times.length][components];
        for (var i = 0; i < times.length; i++) {
            interpolator.interpolate(times[i], expected[i], 0);
        }

        final var start = new CountDownLatch(1);
        final var tasks = new ArrayList<Callable<double[][][]>>();
        for (var t = 0; t < THREADS; t++) {
            final var order = randomOrder(randomizer, times.length);
            tasks.add(() -> {
                start.await();
                final var results = new double[ROUNDS][times.length][components];
                final var result = new double[components];
                var hint = 0;
                for (var round = 0; round < ROUNDS; round++) {
                    for (final var i : order) {
                        hint = interpolator.interpolate(times[i], hint, result, 0);
                        System.arraycopy(result, 0, results[round][i], 0, components);
                    }
                }
                return results;
            });
        }

        try (final var executor = Executors.newFixedThreadPool(THREADS)) {
            final var futures = tasks.stream().map(executor::submit).toList();
            start.countDown();

            for (final var future : futures) {
                for (final var results : future.get()) {
                    for (var i = 0; i < times.length; i++) {
                        assertArrayEquals(expected[i], results[i]);
                    }
                }
            }
        }
    }

    /**
     * Keyframes in float arrays give exactly the same values as the same values in double arrays.
     *
     * @param mode interpolation mode.
     */
    @ParameterizedTest
    @EnumSource(Mode.class)
    void interpolate_whenKeyframesAreFloats_matchesDoubles(final Mode mode) {
        final var randomizer = new UniformRandomizer(new Random(SEED));
        for (var i = 0; i < TRACKS; i++) {
            final var keyframes = randomizer.nextInt(1, MAX_COMPARED_KEYFRAMES + 1);
            final var components = componentsOf(mode);
            final var track = randomTrack(randomizer, keyframes, components, mode == Mode.BEZIER_SHARED_X)
                    .roundedToFloat();
            final var doubles = createInterpolator(mode, track);
            final var floats = createFloatInterpolator(mode, track);
            final var expected = new double[components];
            final var result = new double[components];

            for (final var time : randomTimes(randomizer, track.x(), SAMPLES)) {
                final var expectedSegment = doubles.interpolate(time, expected, 0);
                final var segment = floats.interpolate(time, result, 0);

                assertEquals(expectedSegment, segment);
                assertArrayEquals(expected, result);
            }
        }
    }

    /**
     * Creates a mock of the abstract class running its real methods on the test track.
     * <p>
     * Mocks of this class are subclass mocks, because inline mocks instrument the class itself, which then allocates
     * memory on each call of any other instance and breaks the measure of allocations.
     *
     * @param extrapolate whether the instance extrapolates.
     * @return the mock.
     */
    private static KeyframeInterpolator newMock(final boolean extrapolate) {
        return mock(KeyframeInterpolator.class, withSettings()
                .useConstructor(KeyframeArray.of(X), KeyframeArray.of(VALUES), COMPONENTS, extrapolate)
                .mockMaker(MockMakers.SUBCLASS)
                .defaultAnswer(CALLS_REAL_METHODS));
    }

    /**
     * Checks that the given arguments are rejected by a constructor.
     *
     * @param x times of the keyframes.
     * @param values values of the keyframes.
     * @param components number of components.
     */
    private static void assertInvalid(final double[] x, final double[] values, final int components) {
        assertThrows(IllegalArgumentException.class, () -> new StepKeyframeInterpolator(x, values, components));
    }

    /**
     * Checks that both interpolation methods reject a result array and offset.
     *
     * @param length length of the result array.
     * @param offset offset in the result array.
     */
    private static void assertDoesNotFit(final int length, final int offset) {
        final var interpolator = new StepKeyframeInterpolator(X, VALUES, COMPONENTS);
        final var result = new double[length];

        assertThrows(IllegalArgumentException.class, () -> interpolator.interpolate(X[0], result, offset));
        assertThrows(IllegalArgumentException.class, () -> interpolator.interpolate(X[0], 0, result, offset));
    }

    /**
     * Checks that a hint does not change the segment and values.
     *
     * @param interpolator interpolator of one component.
     * @param x time to interpolate at.
     * @param hint hint to be checked.
     */
    private static void assertSameAsWithoutHint(final KeyframeInterpolator interpolator, final double x,
                                                final int hint) {
        final var expected = new double[1];
        final var result = new double[1];

        final var expectedSegment = interpolator.interpolate(x, expected, 0);
        final var segment = interpolator.interpolate(x, hint, result, 0);

        assertEquals(expectedSegment, segment);
        assertArrayEquals(expected, result);
    }

    /**
     * Creates a random track with tangents and control points.
     *
     * @param randomizer random generator.
     * @param keyframes number of keyframes.
     * @param components number of components of each value.
     * @param sharedX true if the x of the control points are shared by all components.
     * @return the track.
     */
    private static Track randomTrack(final UniformRandomizer randomizer, final int keyframes, final int components,
                                     final boolean sharedX) {
        final var x = new double[keyframes];
        var time = 0.0;
        for (var k = 0; k < keyframes; k++) {
            time += randomizer.nextDouble(MIN_INTERVAL, MAX_INTERVAL);
            x[k] = time;
        }

        final var segments = keyframes - 1;
        final var xPerSegment = sharedX ? 1 : components;
        final var c1x = new double[segments * xPerSegment];
        final var c2x = new double[segments * xPerSegment];
        for (var i = 0; i < c1x.length; i++) {
            final var k = i / xPerSegment;
            final var d = x[k + 1] - x[k];
            c1x[i] = x[k] + d * randomizer.nextDouble(-CONTROL_MARGIN, 1.0 + CONTROL_MARGIN);
            c2x[i] = x[k] + d * randomizer.nextDouble(-CONTROL_MARGIN, 1.0 + CONTROL_MARGIN);
        }

        return new Track(x, randomArray(randomizer, keyframes * components),
                randomArray(randomizer, keyframes * components), randomArray(randomizer, keyframes * components),
                c1x, randomArray(randomizer, segments * components),
                c2x, randomArray(randomizer, segments * components));
    }

    /**
     * Creates an array of random values or tangents.
     *
     * @param randomizer random generator.
     * @param length length of the array.
     * @return the array.
     */
    private static double[] randomArray(final UniformRandomizer randomizer, final int length) {
        final var result = new double[length];
        for (var i = 0; i < length; i++) {
            result[i] = randomizer.nextDouble(-MAX_VALUE, MAX_VALUE);
        }
        return result;
    }

    /**
     * Creates random times inside and around a track, followed by the times of its keyframes.
     *
     * @param randomizer random generator.
     * @param x times of the keyframes.
     * @param samples number of random times.
     * @return the times.
     */
    private static double[] randomTimes(final UniformRandomizer randomizer, final double[] x, final int samples) {
        final var result = new double[samples + x.length];
        for (var i = 0; i < samples; i++) {
            result[i] = randomizer.nextDouble(x[0] - MIN_INTERVAL, x[x.length - 1] + MIN_INTERVAL);
        }
        System.arraycopy(x, 0, result, samples, x.length);
        return result;
    }

    /**
     * Creates the positions of an array in random order.
     *
     * @param randomizer random generator.
     * @param length number of positions.
     * @return the shuffled positions.
     */
    private static int[] randomOrder(final UniformRandomizer randomizer, final int length) {
        final var result = new int[length];
        for (var i = 0; i < length; i++) {
            final var j = randomizer.nextInt(0, i + 1);
            result[i] = result[j];
            result[j] = i;
        }
        return result;
    }

    /**
     * Gets the number of components of the values of the random tracks of a mode.
     *
     * @param mode interpolation mode.
     * @return number of components.
     */
    private static int componentsOf(final Mode mode) {
        return mode == Mode.SLERP ? SLERP_COMPONENTS : SPLIT_COMPONENTS;
    }

    /**
     * Creates the interpolator of a mode for a track.
     *
     * @param mode interpolation mode.
     * @param track keyframes of the track.
     * @return the interpolator.
     */
    private static KeyframeInterpolator createInterpolator(final Mode mode, final Track track) {
        final var components = track.components();
        return switch (mode) {
            case STEP -> new StepKeyframeInterpolator(track.x(), track.values(), components);
            case LINEAR -> new LinearKeyframeInterpolator(track.x(), track.values(), components);
            case HERMITE -> new HermiteKeyframeInterpolator(track.x(), track.values(), track.inTangents(),
                    track.outTangents(), components);
            case BEZIER_SHARED_X, BEZIER_COMPONENT_X -> new BezierKeyframeInterpolator(track.x(), track.values(),
                    track.c1x(), track.c1y(), track.c2x(), track.c2y(), components);
            case SLERP -> new SlerpKeyframeInterpolator(track.x(), track.values(), components,
                    SLERP_QUATERNION_POSITION);
        };
    }

    /**
     * Creates the interpolator of a mode for a track, using float arrays.
     *
     * @param mode interpolation mode.
     * @param track keyframes of the track.
     * @return the interpolator.
     */
    private static KeyframeInterpolator createFloatInterpolator(final Mode mode, final Track track) {
        final var components = track.components();
        final var x = toFloats(track.x());
        final var values = toFloats(track.values());
        return switch (mode) {
            case STEP -> new StepKeyframeInterpolator(x, values, components);
            case LINEAR -> new LinearKeyframeInterpolator(x, values, components);
            case HERMITE -> new HermiteKeyframeInterpolator(x, values, toFloats(track.inTangents()),
                    toFloats(track.outTangents()), components);
            case BEZIER_SHARED_X, BEZIER_COMPONENT_X -> new BezierKeyframeInterpolator(x, values,
                    toFloats(track.c1x()), toFloats(track.c1y()), toFloats(track.c2x()), toFloats(track.c2y()),
                    components);
            case SLERP -> new SlerpKeyframeInterpolator(x, values, components, SLERP_QUATERNION_POSITION);
        };
    }

    /**
     * Rounds an array to floats.
     *
     * @param array array to be rounded.
     * @return the float array.
     */
    private static float[] toFloats(final double[] array) {
        final var result = new float[array.length];
        for (var i = 0; i < array.length; i++) {
            result[i] = (float) array[i];
        }
        return result;
    }

    /**
     * Checks that a component of a track is exactly the same as the value of the track of that component.
     *
     * @param interpolator interpolator of several components.
     * @param single interpolator of one component.
     * @param component component of the track of several components.
     * @param times times to be checked.
     * @param offset offset in the result arrays.
     */
    private static void assertSameComponent(final KeyframeInterpolator interpolator,
                                            final KeyframeInterpolator single, final int component,
                                            final double[] times, final int offset) {
        final var expected = new double[offset + 1];
        final var result = new double[offset + SPLIT_COMPONENTS];
        for (final var time : times) {
            single.interpolate(time, expected, offset);
            interpolator.interpolate(time, result, offset);

            assertEquals(expected[offset], result[offset + component]);
        }
    }

    /**
     * Evaluates an interpolator without hint.
     *
     * @param interpolator interpolator to be evaluated.
     * @param times times used in turns.
     * @param result array where values are written.
     */
    private static void evaluateWithoutHint(final KeyframeInterpolator interpolator, final double[] times,
                                            final double[] result) {
        for (var i = 0; i < EVALUATIONS; i++) {
            interpolator.interpolate(times[i % times.length], result, 0);
        }
    }

    /**
     * Evaluates an interpolator passing the last segment as a hint.
     *
     * @param interpolator interpolator to be evaluated.
     * @param times times used in turns.
     * @param result array where values are written.
     */
    private static void evaluateWithHint(final KeyframeInterpolator interpolator, final double[] times,
                                         final double[] result) {
        var hint = 0;
        for (var i = 0; i < EVALUATIONS; i++) {
            hint = interpolator.interpolate(times[i % times.length], hint, result, 0);
        }
    }

    /**
     * Interpolation modes being compared.
     */
    private enum Mode {
        /**
         * Step mode.
         */
        STEP,
        /**
         * Linear mode.
         */
        LINEAR,
        /**
         * Cubic Hermite mode.
         */
        HERMITE,
        /**
         * Cubic Bezier mode with the x of the control points shared by all components.
         */
        BEZIER_SHARED_X,
        /**
         * Cubic Bezier mode with one x of the control points per component.
         */
        BEZIER_COMPONENT_X,
        /**
         * Slerp mode, with a quaternion between linear components.
         */
        SLERP
    }

    /**
     * Keyframes of a track with the data required by all modes.
     *
     * @param x times of the keyframes.
     * @param values values of the keyframes.
     * @param inTangents tangents arriving at the keyframes.
     * @param outTangents tangents leaving the keyframes.
     * @param c1x x of the first control point of each segment.
     * @param c1y y of the first control point of each segment and component.
     * @param c2x x of the second control point of each segment.
     * @param c2y y of the second control point of each segment and component.
     */
    private record Track(double[] x, double[] values, double[] inTangents, double[] outTangents,
                         double[] c1x, double[] c1y, double[] c2x, double[] c2y) {

        /**
         * Gets the number of components of each value.
         *
         * @return number of components.
         */
        int components() {
            return values.length / x.length;
        }

        /**
         * Extracts the track of one component.
         *
         * @param component component to be extracted.
         * @return track of that component.
         */
        Track component(final int component) {
            final var stride = components();
            final var xStride = c1x.length == c1y.length ? stride : 1;
            final var xFirst = c1x.length == c1y.length ? component : 0;
            return new Track(x, every(values, component, stride), every(inTangents, component, stride),
                    every(outTangents, component, stride), every(c1x, xFirst, xStride),
                    every(c1y, component, stride), every(c2x, xFirst, xStride), every(c2y, component, stride));
        }

        /**
         * Rounds all the data to float precision, keeping it in double arrays.
         *
         * @return rounded track.
         */
        Track roundedToFloat() {
            return new Track(widen(x), widen(values), widen(inTangents), widen(outTangents), widen(c1x), widen(c1y),
                    widen(c2x), widen(c2y));
        }

        /**
         * Takes values of an array at regular positions.
         *
         * @param array array to take values from.
         * @param first position of the first value.
         * @param stride distance between positions.
         * @return the values.
         */
        private static double[] every(final double[] array, final int first, final int stride) {
            final var result = new double[array.length / stride];
            for (var i = 0; i < result.length; i++) {
                result[i] = array[first + i * stride];
            }
            return result;
        }

        /**
         * Rounds an array to floats and widens it again.
         *
         * @param array array to be rounded.
         * @return the rounded array.
         */
        private static double[] widen(final double[] array) {
            final var floats = toFloats(array);
            final var result = new double[floats.length];
            for (var i = 0; i < floats.length; i++) {
                result[i] = floats[i];
            }
            return result;
        }
    }
}
