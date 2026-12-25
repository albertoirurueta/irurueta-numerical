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
 * Keyframe interpolator using the linear mode: each component changes at a constant rate between two keyframes.
 * <p>
 * For a time {@code x} in segment {@code k}, having duration {@code d = x[k+1] - x[k]} and
 * {@code s = (x - x[k]) / d}, the value is {@code v[k] + s * (v[k+1] - v[k])}.
 * <p>
 * Out of the range of the keyframes, the first or the last value is held, unless extrapolation is requested, in which
 * case the first or the last segment is continued.
 * <p>
 * Instances are immutable and can be shared by several threads. The arrays provided to the constructors are
 * referenced, not copied, and they must not be modified.
 */
public final class LinearKeyframeInterpolator extends KeyframeInterpolator {

    /**
     * Constructor of an interpolator that holds the first and last values out of range.
     *
     * @param x times of the keyframes, which must be finite and strictly increasing. It must not be modified.
     * @param values values of the keyframes, stored keyframe after keyframe. It must not be modified.
     * @param components number of components of each value.
     * @throws IllegalArgumentException if an array is null, there are no keyframes, the number of components is lower
     *                                  than 1, the length of values is not the number of keyframes times the number of
     *                                  components, or times are not finite and strictly increasing.
     */
    public LinearKeyframeInterpolator(final double[] x, final double[] values, final int components) {
        this(x, values, components, false);
    }

    /**
     * Constructor.
     *
     * @param x times of the keyframes, which must be finite and strictly increasing. It must not be modified.
     * @param values values of the keyframes, stored keyframe after keyframe. It must not be modified.
     * @param components number of components of each value.
     * @param extrapolate true to continue the first and last segments out of range, false to hold the first and last
     *                    values.
     * @throws IllegalArgumentException if an array is null, there are no keyframes, the number of components is lower
     *                                  than 1, the length of values is not the number of keyframes times the number of
     *                                  components, or times are not finite and strictly increasing.
     */
    public LinearKeyframeInterpolator(final double[] x, final double[] values, final int components,
                                      final boolean extrapolate) {
        super(KeyframeArray.of(x), KeyframeArray.of(values), components, extrapolate);
    }

    /**
     * Constructor using float arrays, whose values are widened to double when they are read, of an interpolator that
     * holds the first and last values out of range.
     *
     * @param x times of the keyframes, which must be finite and strictly increasing. It must not be modified.
     * @param values values of the keyframes, stored keyframe after keyframe. It must not be modified.
     * @param components number of components of each value.
     * @throws IllegalArgumentException if an array is null, there are no keyframes, the number of components is lower
     *                                  than 1, the length of values is not the number of keyframes times the number of
     *                                  components, or times are not finite and strictly increasing.
     */
    public LinearKeyframeInterpolator(final float[] x, final float[] values, final int components) {
        this(x, values, components, false);
    }

    /**
     * Constructor using float arrays, whose values are widened to double when they are read.
     *
     * @param x times of the keyframes, which must be finite and strictly increasing. It must not be modified.
     * @param values values of the keyframes, stored keyframe after keyframe. It must not be modified.
     * @param components number of components of each value.
     * @param extrapolate true to continue the first and last segments out of range, false to hold the first and last
     *                    values.
     * @throws IllegalArgumentException if an array is null, there are no keyframes, the number of components is lower
     *                                  than 1, the length of values is not the number of keyframes times the number of
     *                                  components, or times are not finite and strictly increasing.
     */
    public LinearKeyframeInterpolator(final float[] x, final float[] values, final int components,
                                      final boolean extrapolate) {
        super(KeyframeArray.of(x), KeyframeArray.of(values), components, extrapolate);
    }

    /**
     * Writes the values on the straight line joining the keyframes of the segment.
     *
     * @param segment segment to be evaluated.
     * @param x time to interpolate at, which may be out of the segment when extrapolating.
     * @param result array where the values of all the components are written, starting at offset.
     * @param offset position of result where the first component is written.
     */
    @Override
    void evaluate(final int segment, final double x, final double[] result, final int offset) {
        final var startTime = time(segment);
        final var s = (x - startTime) / (time(segment + 1) - startTime);
        final var components = getNumberOfComponents();
        final var start = segment * components;
        for (var c = 0; c < components; c++) {
            final var startValue = value(start + c);
            result[offset + c] = startValue + s * (value(start + components + c) - startValue);
        }
    }
}
