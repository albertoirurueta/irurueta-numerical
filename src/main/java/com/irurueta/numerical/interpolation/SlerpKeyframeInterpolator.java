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
 * Keyframe interpolator using the slerp mode: four consecutive components of each value are a quaternion, which is
 * interpolated spherically, and the other components change at a constant rate between two keyframes.
 * <p>
 * For a time {@code x} in segment {@code k}, having duration {@code d = x[k+1] - x[k]} and
 * {@code s = (x - x[k]) / d}, the quaternion is
 * {@code (sin((1 - s) * theta) * q0 + sin(s * theta) * q1) / sin(theta)}, where {@code q0} and {@code q1} are the
 * normalised quaternions of keyframes {@code k} and {@code k + 1}, and {@code theta} is the angle between them. When
 * {@code theta} is zero, the quaternion is {@code (1 - s) * q0 + s * q1}. The rotation turns at a constant angular
 * speed about a fixed axis.
 * <p>
 * The interpolation follows the shortest path: if the dot product of {@code q0} and {@code q1} is negative,
 * {@code q1} is negated, which represents the same rotation.
 * <p>
 * The quaternion written is always unit, also at keyframes, out of range and with one keyframe. Keyframes do not need
 * to be unit, as they are normalised when they are read.
 * <p>
 * At a keyframe, the quaternion has the sign of that keyframe, and inside a segment it has the sign of its first
 * keyframe. Hence, when the quaternions of a segment have a negative dot product, the components change sign on
 * reaching its end, although the rotation is the same. Callers needing continuous components must align the signs of
 * the keyframes beforehand.
 * <p>
 * The four components of the quaternion are treated alike, so they can be in any order, with the scalar first or
 * last.
 * <p>
 * The components before and after the quaternion are interpolated as in {@link LinearKeyframeInterpolator}.
 * <p>
 * Out of the range of the keyframes, the first or the last value is held, unless extrapolation is requested, in which
 * case the first or the last segment is continued, with the rotation turning at the same angular speed.
 * <p>
 * Instances are immutable and can be shared by several threads. The arrays provided to the constructors are
 * referenced, not copied, and they must not be modified.
 */
public final class SlerpKeyframeInterpolator extends KeyframeInterpolator {

    /**
     * Number of components of a quaternion.
     */
    private static final int QUATERNION_COMPONENTS = 4;

    /**
     * Offset of the last component within a quaternion.
     */
    private static final int LAST_COMPONENT = QUATERNION_COMPONENTS - 1;

    /**
     * Component of each value where its quaternion starts.
     */
    private final int quaternionPosition;

    /**
     * Constructor of an interpolator that holds the first and last values out of range.
     *
     * @param x times of the keyframes, which must be finite and strictly increasing. It must not be modified.
     * @param values values of the keyframes, stored keyframe after keyframe. It must not be modified.
     * @param components number of components of each value, which must be at least 4.
     * @param quaternionPosition component of each value where its quaternion starts.
     * @throws IllegalArgumentException if an array is null, there are no keyframes, the length of values is not the
     *                                  number of keyframes times the number of components, times are not finite and
     *                                  strictly increasing, quaternionPosition is not in the range from 0 to components
     *                                  minus 4, or the norm of the quaternion of a keyframe is zero or not finite.
     */
    public SlerpKeyframeInterpolator(final double[] x, final double[] values, final int components,
                                     final int quaternionPosition) {
        this(x, values, components, quaternionPosition, false);
    }

    /**
     * Constructor.
     *
     * @param x times of the keyframes, which must be finite and strictly increasing. It must not be modified.
     * @param values values of the keyframes, stored keyframe after keyframe. It must not be modified.
     * @param components number of components of each value, which must be at least 4.
     * @param quaternionPosition component of each value where its quaternion starts.
     * @param extrapolate true to continue the first and last segments out of range, false to hold the first and last
     *                    values.
     * @throws IllegalArgumentException if an array is null, there are no keyframes, the length of values is not the
     *                                  number of keyframes times the number of components, times are not finite and
     *                                  strictly increasing, quaternionPosition is not in the range from 0 to components
     *                                  minus 4, or the norm of the quaternion of a keyframe is zero or not finite.
     */
    public SlerpKeyframeInterpolator(final double[] x, final double[] values, final int components,
                                     final int quaternionPosition, final boolean extrapolate) {
        super(KeyframeArray.of(x), KeyframeArray.of(values), components, extrapolate);
        this.quaternionPosition = requireQuaternions(quaternionPosition);
    }

    /**
     * Constructor using float arrays, whose values are widened to double when they are read, of an interpolator that
     * holds the first and last values out of range.
     *
     * @param x times of the keyframes, which must be finite and strictly increasing. It must not be modified.
     * @param values values of the keyframes, stored keyframe after keyframe. It must not be modified.
     * @param components number of components of each value, which must be at least 4.
     * @param quaternionPosition component of each value where its quaternion starts.
     * @throws IllegalArgumentException if an array is null, there are no keyframes, the length of values is not the
     *                                  number of keyframes times the number of components, times are not finite and
     *                                  strictly increasing, quaternionPosition is not in the range from 0 to components
     *                                  minus 4, or the norm of the quaternion of a keyframe is zero or not finite.
     */
    public SlerpKeyframeInterpolator(final float[] x, final float[] values, final int components,
                                     final int quaternionPosition) {
        this(x, values, components, quaternionPosition, false);
    }

    /**
     * Constructor using float arrays, whose values are widened to double when they are read.
     *
     * @param x times of the keyframes, which must be finite and strictly increasing. It must not be modified.
     * @param values values of the keyframes, stored keyframe after keyframe. It must not be modified.
     * @param components number of components of each value, which must be at least 4.
     * @param quaternionPosition component of each value where its quaternion starts.
     * @param extrapolate true to continue the first and last segments out of range, false to hold the first and last
     *                    values.
     * @throws IllegalArgumentException if an array is null, there are no keyframes, the length of values is not the
     *                                  number of keyframes times the number of components, times are not finite and
     *                                  strictly increasing, quaternionPosition is not in the range from 0 to components
     *                                  minus 4, or the norm of the quaternion of a keyframe is zero or not finite.
     */
    public SlerpKeyframeInterpolator(final float[] x, final float[] values, final int components,
                                     final int quaternionPosition, final boolean extrapolate) {
        super(KeyframeArray.of(x), KeyframeArray.of(values), components, extrapolate);
        this.quaternionPosition = requireQuaternions(quaternionPosition);
    }

    /**
     * Gets the component of each value where its quaternion starts.
     *
     * @return position of the quaternion within each value.
     */
    public int getQuaternionPosition() {
        return quaternionPosition;
    }

    /**
     * Writes the values of the segment, interpolating the quaternion spherically and the other components linearly.
     *
     * @param segment segment to be evaluated.
     * @param x time to interpolate at, which may be out of the segment when extrapolating.
     * @param result array where the values of all the components are written, starting at offset.
     * @param offset position of result where the first component is written.
     */
    @Override
    void evaluate(final int segment, final double x, final double[] result, final int offset) {
        final var s = fraction(segment, x);
        final var components = getNumberOfComponents();
        evaluateLinearly(segment, s, 0, quaternionPosition, result, offset);
        evaluateLinearly(segment, s, quaternionPosition + QUATERNION_COMPONENTS, components, result, offset);
        slerp(segment * components + quaternionPosition, s, result, offset + quaternionPosition);
    }

    /**
     * Writes the values of a keyframe, with its quaternion normalised.
     *
     * @param keyframe index of the keyframe.
     * @param result array where the values of all the components are written, starting at offset.
     * @param offset position of result where the first component is written.
     */
    @Override
    void copyKeyframe(final int keyframe, final double[] result, final int offset) {
        super.copyKeyframe(keyframe, result, offset);
        normalize(result, offset + quaternionPosition);
    }

    /**
     * Checks the position of the quaternion and the quaternions of all the keyframes.
     *
     * @param position component of each value where its quaternion starts.
     * @return the checked position.
     * @throws IllegalArgumentException if the position is not in the range from 0 to the number of components minus 4,
     *                                  or the norm of the quaternion of a keyframe is zero or not finite.
     */
    private int requireQuaternions(final int position) {
        final var components = getNumberOfComponents();
        if (position < 0 || position > components - QUATERNION_COMPONENTS) {
            throw new IllegalArgumentException("quaternionPosition must be between 0 and components - 4");
        }

        final var keyframes = getNumberOfKeyframes();
        for (var k = 0; k < keyframes; k++) {
            final var norm = norm(k * components + position);
            if (!Double.isFinite(norm) || norm <= 0.0) {
                throw new IllegalArgumentException("quaternions must have a finite norm greater than zero");
            }
        }
        return position;
    }

    /**
     * Gets the norm of a quaternion of the array of values, without overflow or underflow of intermediate results.
     *
     * @param start position in the array of values of the first component of the quaternion.
     * @return norm of the quaternion.
     */
    private double norm(final int start) {
        return Math.hypot(Math.hypot(value(start), value(start + 1)),
                Math.hypot(value(start + 2), value(start + LAST_COMPONENT)));
    }

    /**
     * Writes the spherical interpolation of the quaternions of the keyframes of a segment, without creating objects.
     *
     * @param start position in the array of values of the quaternion of the first keyframe of the segment.
     * @param s fraction of the segment.
     * @param result array where the quaternion is written.
     * @param position position of result where the first component of the quaternion is written.
     */
    private void slerp(final int start, final double s, final double[] result, final int position) {
        final var end = start + getNumberOfComponents();
        final var startNorm = norm(start);
        final var endNorm = norm(end);

        var dot = 0.0;
        for (var i = 0; i < QUATERNION_COMPONENTS; i++) {
            dot += value(start + i) / startNorm * (value(end + i) / endNorm);
        }
        // the second quaternion is negated, if needed, to follow the shortest path
        final var signedEndNorm = dot < 0.0 ? -endNorm : endNorm;

        var squaredDifference = 0.0;
        var squaredSum = 0.0;
        for (var i = 0; i < QUATERNION_COMPONENTS; i++) {
            final var startValue = value(start + i) / startNorm;
            final var endValue = value(end + i) / signedEndNorm;
            final var difference = endValue - startValue;
            final var sum = endValue + startValue;
            squaredDifference += difference * difference;
            squaredSum += sum * sum;
        }
        // accurate for close quaternions, unlike the arc cosine of the dot product
        final var theta = 2.0 * Math.atan2(Math.sqrt(squaredDifference), Math.sqrt(squaredSum));

        // theta is not greater than pi / 2, so its sine is only zero when it is zero
        if (theta > 0.0) {
            final var sinTheta = Math.sin(theta);
            final var startWeight = Math.sin((1.0 - s) * theta) / sinTheta;
            final var endWeight = Math.sin(s * theta) / sinTheta;
            for (var i = 0; i < QUATERNION_COMPONENTS; i++) {
                result[position + i] = startWeight * (value(start + i) / startNorm)
                        + endWeight * (value(end + i) / signedEndNorm);
            }
        } else {
            // the weights 1 - s and s cancel each other far out of the segment, so the first quaternion is kept
            // and only the difference is weighted
            for (var i = 0; i < QUATERNION_COMPONENTS; i++) {
                final var startValue = value(start + i) / startNorm;
                result[position + i] = startValue + s * (value(end + i) / signedEndNorm - startValue);
            }
        }
        normalize(result, position);
    }

    /**
     * Normalises a quaternion stored in an array.
     *
     * @param array array containing the quaternion.
     * @param position position of the first component of the quaternion.
     */
    private static void normalize(final double[] array, final int position) {
        final var norm = Math.hypot(Math.hypot(array[position], array[position + 1]),
                Math.hypot(array[position + 2], array[position + LAST_COMPONENT]));
        for (var i = 0; i < QUATERNION_COMPONENTS; i++) {
            array[position + i] /= norm;
        }
    }
}
