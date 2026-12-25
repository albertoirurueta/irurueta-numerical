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
 * Keyframe interpolator using a cubic Hermite spline whose tangents are given for each keyframe.
 * <p>
 * Every keyframe has, for each component, an in-tangent (used by the segment that ends at it) and an out-tangent (used
 * by the segment that starts at it), both being derivatives with respect to the time of the keyframes. For a time
 * {@code x} of segment {@code k}, with {@code d = x[k + 1] - x[k]} and {@code s = (x - x[k]) / d}, each component is:
 * <pre>
 * p(s) = (2s&sup3; - 3s&sup2; + 1) v[k] + d (s&sup3; - 2s&sup2; + s) b[k]
 *      + (-2s&sup3; + 3s&sup2;) v[k + 1] + d (s&sup3; - s&sup2;) a[k + 1]
 * </pre>
 * where {@code v} are the values, {@code b} the out-tangents and {@code a} the in-tangents.
 * <p>
 * This is the {@code CUBICSPLINE} interpolation of glTF 2.0. The in-tangent of the first keyframe and the out-tangent
 * of the last one are not used. glTF interleaves the in-tangent, value and out-tangent of each keyframe in a single
 * array, so they have to be separated into three arrays when reading it.
 * <p>
 * Out of the range of the keyframes the first or the last value is held, unless extrapolation is requested, in which
 * case the first or the last segment is continued.
 * <p>
 * Instances are immutable and can be shared by several threads. The arrays provided to the constructors are
 * referenced, not copied, and they must not be modified.
 */
public final class HermiteKeyframeInterpolator extends KeyframeInterpolator {

    /**
     * In-tangents of the keyframes, stored as the values.
     */
    private final KeyframeArray incoming;

    /**
     * Out-tangents of the keyframes, stored as the values.
     */
    private final KeyframeArray outgoing;

    /**
     * Constructor of an interpolator that holds the first and last values out of range.
     *
     * @param x times of the keyframes, which must be finite and strictly increasing. It must not be modified.
     * @param values values of the keyframes, stored keyframe after keyframe. It must not be modified.
     * @param inTangents in-tangents of the keyframes, stored as the values. It must not be modified.
     * @param outTangents out-tangents of the keyframes, stored as the values. It must not be modified.
     * @param components number of components of each value.
     * @throws IllegalArgumentException if an array is null, there are no keyframes, the number of components is lower
     *                                  than 1, the length of values or tangents is not the number of keyframes times
     *                                  the number of components, or times are not finite and strictly increasing.
     */
    public HermiteKeyframeInterpolator(final double[] x, final double[] values, final double[] inTangents,
                                       final double[] outTangents, final int components) {
        this(x, values, inTangents, outTangents, components, false);
    }

    /**
     * Constructor.
     *
     * @param x times of the keyframes, which must be finite and strictly increasing. It must not be modified.
     * @param values values of the keyframes, stored keyframe after keyframe. It must not be modified.
     * @param inTangents in-tangents of the keyframes, stored as the values. It must not be modified.
     * @param outTangents out-tangents of the keyframes, stored as the values. It must not be modified.
     * @param components number of components of each value.
     * @param extrapolate true to continue the first and last segments out of range, false to hold the first and last
     *                    values.
     * @throws IllegalArgumentException if an array is null, there are no keyframes, the number of components is lower
     *                                  than 1, the length of values or tangents is not the number of keyframes times
     *                                  the number of components, or times are not finite and strictly increasing.
     */
    public HermiteKeyframeInterpolator(final double[] x, final double[] values, final double[] inTangents,
                                       final double[] outTangents, final int components, final boolean extrapolate) {
        this(KeyframeArray.of(x), KeyframeArray.of(values), KeyframeArray.of(inTangents),
                KeyframeArray.of(outTangents), components, extrapolate);
    }

    /**
     * Constructor of an interpolator using float arrays, whose values are widened to double when they are read, and
     * holding the first and last values out of range.
     *
     * @param x times of the keyframes, which must be finite and strictly increasing. It must not be modified.
     * @param values values of the keyframes, stored keyframe after keyframe. It must not be modified.
     * @param inTangents in-tangents of the keyframes, stored as the values. It must not be modified.
     * @param outTangents out-tangents of the keyframes, stored as the values. It must not be modified.
     * @param components number of components of each value.
     * @throws IllegalArgumentException if an array is null, there are no keyframes, the number of components is lower
     *                                  than 1, the length of values or tangents is not the number of keyframes times
     *                                  the number of components, or times are not finite and strictly increasing.
     */
    public HermiteKeyframeInterpolator(final float[] x, final float[] values, final float[] inTangents,
                                       final float[] outTangents, final int components) {
        this(x, values, inTangents, outTangents, components, false);
    }

    /**
     * Constructor using float arrays, whose values are widened to double when they are read.
     *
     * @param x times of the keyframes, which must be finite and strictly increasing. It must not be modified.
     * @param values values of the keyframes, stored keyframe after keyframe. It must not be modified.
     * @param inTangents in-tangents of the keyframes, stored as the values. It must not be modified.
     * @param outTangents out-tangents of the keyframes, stored as the values. It must not be modified.
     * @param components number of components of each value.
     * @param extrapolate true to continue the first and last segments out of range, false to hold the first and last
     *                    values.
     * @throws IllegalArgumentException if an array is null, there are no keyframes, the number of components is lower
     *                                  than 1, the length of values or tangents is not the number of keyframes times
     *                                  the number of components, or times are not finite and strictly increasing.
     */
    public HermiteKeyframeInterpolator(final float[] x, final float[] values, final float[] inTangents,
                                       final float[] outTangents, final int components, final boolean extrapolate) {
        this(KeyframeArray.of(x), KeyframeArray.of(values), KeyframeArray.of(inTangents),
                KeyframeArray.of(outTangents), components, extrapolate);
    }

    /**
     * Constructor using views of the arrays of the caller.
     *
     * @param x times of the keyframes.
     * @param values values of the keyframes.
     * @param inTangents in-tangents of the keyframes.
     * @param outTangents out-tangents of the keyframes.
     * @param components number of components of each value.
     * @param extrapolate true to continue the first and last segments out of range.
     * @throws IllegalArgumentException if the keyframes are not valid or the length of the tangents is not the one of
     *                                  the values.
     */
    private HermiteKeyframeInterpolator(final KeyframeArray x, final KeyframeArray values,
                                        final KeyframeArray inTangents, final KeyframeArray outTangents,
                                        final int components, final boolean extrapolate) {
        super(x, values, components, extrapolate);
        requireLength(inTangents, values.length(), "inTangents");
        requireLength(outTangents, values.length(), "outTangents");

        this.incoming = inTangents;
        this.outgoing = outTangents;
    }

    /**
     * Writes the values of the cubic Hermite spline of a segment.
     *
     * @param segment segment to be evaluated.
     * @param x time to interpolate at, which is out of the segment when extrapolating.
     * @param result array where the values of all the components are written, starting at offset.
     * @param offset position of result where the first component is written.
     */
    @Override
    void evaluate(final int segment, final double x, final double[] result, final int offset) {
        final var start = time(segment);
        final var length = time(segment + 1) - start;
        final var s = (x - start) / length;
        final var s2 = s * s;
        final var s3 = s2 * s;

        // Hermite basis functions, the ones of the tangents already scaled by the length of the segment
        final var startValueWeight = 2.0 * s3 - 3.0 * s2 + 1.0;
        final var startTangentWeight = length * (s3 - 2.0 * s2 + s);
        final var endValueWeight = -2.0 * s3 + 3.0 * s2;
        final var endTangentWeight = length * (s3 - s2);

        final var components = getNumberOfComponents();
        final var first = segment * components;
        for (var c = 0; c < components; c++) {
            final var from = first + c;
            final var to = from + components;
            result[offset + c] = startValueWeight * value(from) + startTangentWeight * outgoing.get(from)
                    + endValueWeight * value(to) + endTangentWeight * incoming.get(to);
        }
    }
}
