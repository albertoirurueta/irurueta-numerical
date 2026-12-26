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

/**
 * Base class of the keyframe interpolators.
 * <p>
 * A track is made of keyframes, each one having a time (x) and a value of one or several components. Times are finite
 * and strictly increasing, and values are stored keyframe after keyframe, so that component {@code c} of keyframe
 * {@code k} is at position {@code k * components + c}. A segment is the interval between two consecutive keyframes,
 * and segment {@code k} starts at keyframe {@code k}.
 * <p>
 * Instances are immutable and keep no search state, so one instance can be shared by any number of threads. To make
 * consecutive evaluations faster, the caller can keep the returned segment and pass it as a hint to the next call.
 * <p>
 * The arrays provided to the constructors are referenced, not copied, and they must not be modified while the
 * instance is being used.
 */
public abstract class KeyframeInterpolator {

    /**
     * Times of the keyframes.
     */
    private final KeyframeArray times;

    /**
     * Values of the keyframes.
     */
    private final KeyframeArray values;

    /**
     * Number of components of each value.
     */
    private final int components;

    /**
     * Indicates whether the first and last segments are continued out of the range of the keyframes.
     */
    private final boolean extrapolate;

    /**
     * Constructor.
     *
     * @param x times of the keyframes, which must be finite and strictly increasing.
     * @param values values of the keyframes, stored keyframe after keyframe.
     * @param components number of components of each value.
     * @param extrapolate true to continue the first and last segments out of range, false to hold the first and last
     *                    values.
     * @throws IllegalArgumentException if there are no keyframes, the number of components is lower than 1, the
     *                                  length of values is not the number of keyframes times the number of components,
     *                                  or times are not finite and strictly increasing.
     */
    KeyframeInterpolator(final KeyframeArray x, final KeyframeArray values, final int components,
                         final boolean extrapolate) {
        final var keyframes = x.length();
        if (keyframes < 1) {
            throw new IllegalArgumentException("at least one keyframe is required");
        }
        if (components < 1) {
            throw new IllegalArgumentException("components must be at least 1");
        }
        requireLength(values, (long) keyframes * components, "values");

        var previous = Double.NEGATIVE_INFINITY;
        for (var i = 0; i < keyframes; i++) {
            final var time = x.get(i);
            if (!Double.isFinite(time) || time <= previous) {
                throw new IllegalArgumentException("x must be finite and strictly increasing");
            }
            previous = time;
        }

        this.times = x;
        this.values = values;
        this.components = components;
        this.extrapolate = extrapolate;
    }

    /**
     * Gets the number of keyframes.
     *
     * @return number of keyframes.
     */
    public final int getNumberOfKeyframes() {
        return times.length();
    }

    /**
     * Gets the number of components of each value.
     *
     * @return number of components.
     */
    public final int getNumberOfComponents() {
        return components;
    }

    /**
     * Indicates whether the first and last segments are continued out of the range of the keyframes.
     *
     * @return true if values are extrapolated, false if the first and last values are held.
     */
    public final boolean isExtrapolating() {
        return extrapolate;
    }

    /**
     * Interpolates the values at a given time, finding its segment by bisection.
     *
     * @param x time to interpolate at. It can be infinite when values are held. When extrapolating it must be finite:
     *          an infinite time gives infinite or NaN values.
     * @param result array where the values of all the components are written, starting at offset. No other position
     *               is modified.
     * @param offset position of result where the first component is written.
     * @return segment that was used, which is in the range from 0 to the number of keyframes minus 2 (or 0 if there is
     *         only one keyframe). An interior keyframe belongs to the segment that it starts.
     * @throws IllegalArgumentException if x is NaN, result is null or the components do not fit in result at offset.
     */
    public final int interpolate(final double x, final double[] result, final int offset) {
        requireArguments(x, result, offset);

        final var segment = locate(x, 0, getNumberOfKeyframes() - 1);
        write(segment, x, result, offset);
        return segment;
    }

    /**
     * Interpolates the values at a given time, searching its segment from the one used last, which is faster when
     * x changes little between calls.
     *
     * @param x time to interpolate at. It can be infinite when values are held. When extrapolating it must be finite:
     *          an infinite time gives infinite or NaN values.
     * @param hint segment returned by a previous call. Any value is accepted: if it is not a segment of this track,
     *             the segment is found by bisection.
     * @param result array where the values of all the components are written, starting at offset. No other position
     *               is modified.
     * @param offset position of result where the first component is written.
     * @return segment that was used, which is in the range from 0 to the number of keyframes minus 2 (or 0 if there is
     *         only one keyframe). An interior keyframe belongs to the segment that it starts.
     * @throws IllegalArgumentException if x is NaN, result is null or the components do not fit in result at offset.
     */
    public final int interpolate(final double x, final int hint, final double[] result, final int offset) {
        requireArguments(x, result, offset);

        final var segment = hunt(x, hint);
        write(segment, x, result, offset);
        return segment;
    }

    /**
     * Checks the length of an array that accompanies the keyframes, such as values, tangents or control points.
     *
     * @param array array to be checked.
     * @param expected expected length.
     * @param name name of the array, used in the exception message.
     * @throws IllegalArgumentException if the length of the array is not the expected one.
     */
    static void requireLength(final KeyframeArray array, final long expected, final String name) {
        if (array.length() != expected) {
            throw new IllegalArgumentException(name + " must have length " + expected);
        }
    }

    /**
     * Writes the values at x, which is inside the segment, or outside when extrapolating.
     *
     * @param segment segment to be evaluated.
     * @param x time to interpolate at, which is never the time of the last keyframe.
     * @param result array where the values of all the components are written, starting at offset.
     * @param offset position of result where the first component is written.
     */
    abstract void evaluate(int segment, double x, double[] result, int offset);

    /**
     * Gets the time of a keyframe.
     *
     * @param keyframe index of the keyframe.
     * @return time of the keyframe.
     */
    final double time(final int keyframe) {
        return times.get(keyframe);
    }

    /**
     * Gets a value of the array of values.
     *
     * @param index position in the array, which is the keyframe times the number of components plus the component.
     * @return value at that position.
     */
    final double value(final int index) {
        return values.get(index);
    }

    /**
     * Writes the values of a keyframe, as they are stored.
     * <p>
     * A mode can override this method when its values are not written as they are stored.
     *
     * @param keyframe index of the keyframe.
     * @param result array where the values of all the components are written, starting at offset.
     * @param offset position of result where the first component is written.
     */
    void copyKeyframe(final int keyframe, final double[] result, final int offset) {
        final var start = keyframe * components;
        for (var c = 0; c < components; c++) {
            result[offset + c] = value(start + c);
        }
    }

    /**
     * Gets the fraction of the segment elapsed at x: 0 at its start and 1 at its end.
     *
     * @param segment segment, which must have a keyframe at its end.
     * @param x time, which may be out of the segment.
     * @return fraction of the segment, lower than 0 or greater than 1 if x is out of it.
     */
    final double fraction(final int segment, final double x) {
        final var startTime = time(segment);
        return (x - startTime) / (time(segment + 1) - startTime);
    }

    /**
     * Writes the components in [from, to) on the straight line joining the keyframes of the segment.
     *
     * @param segment segment, which must have a keyframe at its end.
     * @param s fraction of the segment.
     * @param from first component to be written.
     * @param to component following the last one to be written.
     * @param result array where the components are written, each one at offset plus its index.
     * @param offset position of result of the first component of the value.
     */
    final void evaluateLinearly(final int segment, final double s, final int from, final int to,
                                final double[] result, final int offset) {
        final var start = segment * components;
        for (var c = from; c < to; c++) {
            final var startValue = value(start + c);
            result[offset + c] = startValue + s * (value(start + components + c) - startValue);
        }
    }

    /**
     * Checks the arguments of an interpolation.
     *
     * @param x time to interpolate at.
     * @param result array where values are written.
     * @param offset position of result where the first component is written.
     * @throws IllegalArgumentException if x is NaN, result is null or the components do not fit in result at offset.
     */
    private void requireArguments(final double x, final double[] result, final int offset) {
        if (Double.isNaN(x)) {
            throw new IllegalArgumentException("x must not be NaN");
        }
        if (result == null) {
            throw new IllegalArgumentException("result must not be null");
        }
        if (offset < 0 || offset > result.length - components) {
            throw new IllegalArgumentException("components do not fit in result at offset");
        }
    }

    /**
     * Writes the values at x, holding the first or last value when required.
     *
     * @param segment segment where x was found.
     * @param x time to interpolate at.
     * @param result array where the values of all the components are written, starting at offset.
     * @param offset position of result where the first component is written.
     */
    private void write(final int segment, final double x, final double[] result, final int offset) {
        final var last = getNumberOfKeyframes() - 1;
        if (last == 0 || x == time(last) || (!extrapolate && x > time(last))) {
            copyKeyframe(last, result, offset);
        } else if (!extrapolate && x < time(0)) {
            copyKeyframe(0, result, offset);
        } else {
            evaluate(segment, x, result, offset);
        }
    }

    /**
     * Finds by bisection the segment containing x, between two keyframes.
     *
     * @param x time to be located.
     * @param low keyframe where the search starts. It is the result if x is before the next keyframe.
     * @param high keyframe where the search ends. The result is lower than it, unless it is equal to low.
     * @return the last keyframe in [low, high) whose time is not greater than x, or low if there is none.
     */
    private int locate(final double x, final int low, final int high) {
        var lower = low;
        var upper = high;
        while (upper - lower > 1) {
            final var middle = (lower + upper) >>> 1;
            if (x >= time(middle)) {
                lower = middle;
            } else {
                upper = middle;
            }
        }
        return lower;
    }

    /**
     * Finds the segment containing x, doubling the step from a hint until x is bracketed and then bisecting.
     *
     * @param x time to be located.
     * @param hint segment where the search starts. If it is out of range, the whole track is bisected.
     * @return segment containing x, or the first or last one if x is out of range.
     */
    private int hunt(final double x, final int hint) {
        final var last = getNumberOfKeyframes() - 1;
        if (hint < 0 || hint >= last) {
            return locate(x, 0, last);
        }

        var low = hint;
        var high = hint;
        var step = 1;
        if (x >= time(hint)) {
            high = hint + 1;
            while (high < last && x >= time(high)) {
                low = high;
                step *= 2;
                high = low + Math.min(step, last - low);
            }
        } else {
            low = Math.max(hint - 1, 0);
            while (low > 0 && x < time(low)) {
                high = low;
                step *= 2;
                low = high - Math.min(step, high);
            }
        }
        return locate(x, low, high);
    }
}
