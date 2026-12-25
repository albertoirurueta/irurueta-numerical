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
 * Keyframe interpolator using cubic Bezier curves whose control points are in (x, y), as COLLADA does.
 * <p>
 * Segment {@code k} is the curve going from {@code P0 = (x[k], v[k])} to {@code P3 = (x[k+1], v[k+1])} with the control
 * points {@code P1} (start) and {@code P2} (end). For a given x, the parameter {@code s} in [0, 1] with
 * {@code x(s) = x} is found, and the result is {@code y(s)}, where
 * {@code P(s) = (1-s)^3 P0 + 3(1-s)^2 s P1 + 3(1-s) s^2 P2 + s^3 P3}.
 * <p>
 * When evaluating, the x of each control point is clamped to the interval of its segment, so that the curve never goes
 * back in x, while its y is kept. Control points are given per segment and component: component {@code c} of segment
 * {@code k} is at position {@code k * components + c}. The x of the control points can also be shared by all
 * components, in which case there is one value per segment and the parameter is solved once per evaluation.
 * <p>
 * Control points that are not finite are not checked, and the results obtained with them are undefined.
 * <p>
 * This interpolator never extrapolates, because the parameter of a Bezier curve is only defined in [0, 1]: out of the
 * range of the keyframes it always holds the first or the last value.
 * <p>
 * Instances are immutable and can be shared by several threads. The arrays provided to the constructors are
 * referenced, not copied, and they must not be modified.
 */
public final class BezierKeyframeInterpolator extends KeyframeInterpolator {

    /**
     * Largest residual, relative to the length of the segment, at which the parameter of the curve is accepted.
     */
    private static final double TOLERANCE = 4.0 * Math.ulp(1.0);

    /**
     * Maximum number of iterations used to find the parameter of the curve, so that the search always ends.
     */
    private static final int MAX_ITERATIONS = 100;

    /**
     * Factor relating the tangent at an end of a cubic Bezier curve with the distance to its control point.
     */
    private static final double DEGREE = 3.0;

    /**
     * Factor used to take the middle of the bracket when bisecting.
     */
    private static final double HALF = 0.5;

    /**
     * Prefix of the names of the arrays given for the start of the segments.
     */
    private static final String START = "start";

    /**
     * Prefix of the names of the arrays given for the end of the segments.
     */
    private static final String END = "end";

    /**
     * Suffix of the names of the arrays of x values.
     */
    private static final String X_SUFFIX = "X";

    /**
     * Suffix of the names of the arrays of y values.
     */
    private static final String Y_SUFFIX = "Y";

    /**
     * x of the first control point of each segment.
     */
    private final KeyframeArray c1x;

    /**
     * y of the first control point of each segment and component.
     */
    private final KeyframeArray c1y;

    /**
     * x of the second control point of each segment.
     */
    private final KeyframeArray c2x;

    /**
     * y of the second control point of each segment and component.
     */
    private final KeyframeArray c2y;

    /**
     * Indicates whether the x of the control points are shared by all components.
     */
    private final boolean sharedX;

    /**
     * Constructor.
     *
     * @param x times of the keyframes, which must be finite and strictly increasing. It must not be modified.
     * @param values values of the keyframes, stored keyframe after keyframe. It must not be modified.
     * @param startControlX x of the first control point of each segment, with one value per segment, shared by all
     *                      components, or one value per segment and component. It must not be modified.
     * @param startControlY y of the first control point of each segment and component. It must not be modified.
     * @param endControlX x of the second control point of each segment, with the same layout as startControlX. It must
     *                    not be modified.
     * @param endControlY y of the second control point of each segment and component. It must not be modified.
     * @param components number of components of each value.
     * @throws IllegalArgumentException if an array is null, there are no keyframes, the number of components is lower
     *                                  than 1, the length of values is not the number of keyframes times the number of
     *                                  components, times are not finite and strictly increasing, or the arrays of
     *                                  control points have a wrong length.
     */
    public BezierKeyframeInterpolator(final double[] x, final double[] values,
                                      final double[] startControlX, final double[] startControlY,
                                      final double[] endControlX, final double[] endControlY, final int components) {
        this(KeyframeArray.of(x), KeyframeArray.of(values),
                KeyframeArray.of(startControlX), KeyframeArray.of(startControlY),
                KeyframeArray.of(endControlX), KeyframeArray.of(endControlY), components);
    }

    /**
     * Constructor using float arrays, whose values are widened to double when they are read.
     *
     * @param x times of the keyframes, which must be finite and strictly increasing. It must not be modified.
     * @param values values of the keyframes, stored keyframe after keyframe. It must not be modified.
     * @param startControlX x of the first control point of each segment, with one value per segment, shared by all
     *                      components, or one value per segment and component. It must not be modified.
     * @param startControlY y of the first control point of each segment and component. It must not be modified.
     * @param endControlX x of the second control point of each segment, with the same layout as startControlX. It must
     *                    not be modified.
     * @param endControlY y of the second control point of each segment and component. It must not be modified.
     * @param components number of components of each value.
     * @throws IllegalArgumentException if an array is null, there are no keyframes, the number of components is lower
     *                                  than 1, the length of values is not the number of keyframes times the number of
     *                                  components, times are not finite and strictly increasing, or the arrays of
     *                                  control points have a wrong length.
     */
    public BezierKeyframeInterpolator(final float[] x, final float[] values,
                                      final float[] startControlX, final float[] startControlY,
                                      final float[] endControlX, final float[] endControlY, final int components) {
        this(KeyframeArray.of(x), KeyframeArray.of(values),
                KeyframeArray.of(startControlX), KeyframeArray.of(startControlY),
                KeyframeArray.of(endControlX), KeyframeArray.of(endControlY), components);
    }

    /**
     * Constructor from views of the arrays.
     *
     * @param x times of the keyframes.
     * @param values values of the keyframes.
     * @param startControlX x of the first control points.
     * @param startControlY y of the first control points.
     * @param endControlX x of the second control points.
     * @param endControlY y of the second control points.
     * @param components number of components of each value.
     * @throws IllegalArgumentException if the keyframes are invalid or the arrays of control points have a wrong
     *                                  length.
     */
    private BezierKeyframeInterpolator(final KeyframeArray x, final KeyframeArray values,
                                       final KeyframeArray startControlX, final KeyframeArray startControlY,
                                       final KeyframeArray endControlX, final KeyframeArray endControlY,
                                       final int components) {
        super(x, values, components, false);

        final var segments = getNumberOfKeyframes() - 1;
        requireLayout(startControlX, startControlY, endControlX, endControlY, segments, components, "Control");

        this.c1x = startControlX;
        this.c1y = startControlY;
        this.c2x = endControlX;
        this.c2y = endControlY;
        this.sharedX = startControlX.length() == segments;
    }

    /**
     * Creates an interpolator from the 2D tangents of a cubic Hermite curve, given per segment. The control points are
     * {@code P1 = P0 + T0 / 3} and {@code P2 = P3 - T1 / 3}, where {@code T0} is the tangent at the start of the
     * segment and {@code T1} the tangent at its end.
     * <p>
     * Four new {@code double[]} arrays with the control points are created once. Times and values are not copied.
     *
     * @param x times of the keyframes, which must be finite and strictly increasing. It must not be modified.
     * @param values values of the keyframes, stored keyframe after keyframe. It must not be modified.
     * @param startTangentsX x of the tangent at the start of each segment, with one value per segment, shared by all
     *                       components, or one value per segment and component.
     * @param startTangentsY y of the tangent at the start of each segment and component.
     * @param endTangentsX x of the tangent at the end of each segment, with the same layout as startTangentsX.
     * @param endTangentsY y of the tangent at the end of each segment and component.
     * @param components number of components of each value.
     * @return a new interpolator.
     * @throws IllegalArgumentException if an array is null, there are no keyframes, the number of components is lower
     *                                  than 1, the length of values is not the number of keyframes times the number of
     *                                  components, times are not finite and strictly increasing, or the arrays of
     *                                  tangents have a wrong length.
     */
    public static BezierKeyframeInterpolator fromHermite(
            final double[] x, final double[] values,
            final double[] startTangentsX, final double[] startTangentsY,
            final double[] endTangentsX, final double[] endTangentsY, final int components) {
        return fromTangents(KeyframeArray.of(x), KeyframeArray.of(values),
                KeyframeArray.of(startTangentsX), KeyframeArray.of(startTangentsY),
                KeyframeArray.of(endTangentsX), KeyframeArray.of(endTangentsY), components);
    }

    /**
     * Creates an interpolator from the 2D tangents of a cubic Hermite curve, given per segment as float arrays. The
     * control points are {@code P1 = P0 + T0 / 3} and {@code P2 = P3 - T1 / 3}, where {@code T0} is the tangent at the
     * start of the segment and {@code T1} the tangent at its end.
     * <p>
     * Four new {@code double[]} arrays with the control points are created once, which take twice the memory of the
     * tangents. Times and values are not copied.
     *
     * @param x times of the keyframes, which must be finite and strictly increasing. It must not be modified.
     * @param values values of the keyframes, stored keyframe after keyframe. It must not be modified.
     * @param startTangentsX x of the tangent at the start of each segment, with one value per segment, shared by all
     *                       components, or one value per segment and component.
     * @param startTangentsY y of the tangent at the start of each segment and component.
     * @param endTangentsX x of the tangent at the end of each segment, with the same layout as startTangentsX.
     * @param endTangentsY y of the tangent at the end of each segment and component.
     * @param components number of components of each value.
     * @return a new interpolator.
     * @throws IllegalArgumentException if an array is null, there are no keyframes, the number of components is lower
     *                                  than 1, the length of values is not the number of keyframes times the number of
     *                                  components, times are not finite and strictly increasing, or the arrays of
     *                                  tangents have a wrong length.
     */
    public static BezierKeyframeInterpolator fromHermite(
            final float[] x, final float[] values,
            final float[] startTangentsX, final float[] startTangentsY,
            final float[] endTangentsX, final float[] endTangentsY, final int components) {
        return fromTangents(KeyframeArray.of(x), KeyframeArray.of(values),
                KeyframeArray.of(startTangentsX), KeyframeArray.of(startTangentsY),
                KeyframeArray.of(endTangentsX), KeyframeArray.of(endTangentsY), components);
    }

    /**
     * Writes the values of the Bezier curves of the segment at x.
     *
     * @param segment segment to be evaluated.
     * @param x time to interpolate at, which is inside the segment.
     * @param result array where the values of all the components are written, starting at offset.
     * @param offset position of result where the first component is written.
     */
    @Override
    void evaluate(final int segment, final double x, final double[] result, final int offset) {
        final var start = time(segment);
        final var length = time(segment + 1) - start;
        final var u = (x - start) / length;
        final var components = getNumberOfComponents();
        final var first = segment * components;

        var s = sharedX ? parameter(segment, start, length, u) : 0.0;
        for (var c = 0; c < components; c++) {
            final var index = first + c;
            if (!sharedX) {
                s = parameter(index, start, length, u);
            }
            result[offset + c] = bernstein(s, value(index), c1y.get(index), c2y.get(index),
                    value(index + components));
        }
    }

    /**
     * Finds the parameter of a Bezier curve going from 0 to 1 in x, using Newton steps kept inside a bracket.
     *
     * @param u position to be found, relative to the segment, in [0, 1].
     * @param u1 x of the first control point, relative to the segment, in [0, 1].
     * @param u2 x of the second control point, relative to the segment, in [0, 1].
     * @return parameter s in [0, 1] with {@code 3(1-s)^2 s u1 + 3(1-s) s^2 u2 + s^3 = u}.
     */
    static double solveParameter(final double u, final double u1, final double u2) {
        var low = 0.0;
        var high = 1.0;
        var s = u;
        for (var i = 0; i < MAX_ITERATIONS; i++) {
            final var residual = bernstein(s, 0.0, u1, u2, 1.0) - u;
            if (Math.abs(residual) <= TOLERANCE) {
                break;
            }
            if (residual > 0.0) {
                high = s;
            } else {
                low = s;
            }

            final var r = 1.0 - s;
            final var derivative = DEGREE * (r * r * u1 + 2.0 * r * s * (u2 - u1) + s * s * (1.0 - u2));
            var next = s - residual / derivative;
            // a zero derivative gives an infinite or NaN step, which is also out of the bracket
            if (!(next > low && next < high)) {
                next = HALF * (low + high);
            }
            if (Double.compare(next, s) == 0) {
                break;
            }
            s = next;
        }
        return s;
    }

    /**
     * Converts 2D tangents into control points and creates the interpolator.
     *
     * @param x times of the keyframes.
     * @param values values of the keyframes.
     * @param startTangentsX x of the tangents at the start of the segments.
     * @param startTangentsY y of the tangents at the start of the segments.
     * @param endTangentsX x of the tangents at the end of the segments.
     * @param endTangentsY y of the tangents at the end of the segments.
     * @param components number of components of each value.
     * @return a new interpolator.
     * @throws IllegalArgumentException if the keyframes are invalid or the arrays of tangents have a wrong length.
     */
    private static BezierKeyframeInterpolator fromTangents(
            final KeyframeArray x, final KeyframeArray values,
            final KeyframeArray startTangentsX, final KeyframeArray startTangentsY,
            final KeyframeArray endTangentsX, final KeyframeArray endTangentsY, final int components) {
        // the arrays are read before the constructor checks them, so their sizes have to be checked here
        if (components < 1) {
            throw new IllegalArgumentException("components must be at least 1");
        }
        final var keyframes = x.length();
        requireLength(values, (long) keyframes * components, "values");
        final var segments = Math.max(keyframes - 1, 0);
        requireLayout(startTangentsX, startTangentsY, endTangentsX, endTangentsY, segments, components, "Tangents");

        final var startX = new double[startTangentsX.length()];
        final var endX = new double[startX.length];
        final var valuesPerSegment = startX.length == segments ? 1 : components;
        for (var i = 0; i < startX.length; i++) {
            final var segment = i / valuesPerSegment;
            startX[i] = x.get(segment) + startTangentsX.get(i) / DEGREE;
            endX[i] = x.get(segment + 1) - endTangentsX.get(i) / DEGREE;
        }

        final var startY = new double[startTangentsY.length()];
        final var endY = new double[startY.length];
        for (var i = 0; i < startY.length; i++) {
            startY[i] = values.get(i) + startTangentsY.get(i) / DEGREE;
            endY[i] = values.get(i + components) - endTangentsY.get(i) / DEGREE;
        }

        return new BezierKeyframeInterpolator(x, values, KeyframeArray.of(startX), KeyframeArray.of(startY),
                KeyframeArray.of(endX), KeyframeArray.of(endY), components);
    }

    /**
     * Checks the lengths of the four arrays given per segment, which are either control points or tangents.
     *
     * @param startX x values of the start of the segments.
     * @param startY y values of the start of the segments.
     * @param endX x values of the end of the segments.
     * @param endY y values of the end of the segments.
     * @param segments number of segments.
     * @param components number of components of each value.
     * @param kind kind of the arrays, used to name them in the exception message.
     * @throws IllegalArgumentException if a length is wrong or both x arrays do not use the same layout.
     */
    private static void requireLayout(
            final KeyframeArray startX, final KeyframeArray startY,
            final KeyframeArray endX, final KeyframeArray endY,
            final int segments, final int components, final String kind) {
        final var perComponent = (long) segments * components;
        requireLength(startY, perComponent, START + kind + Y_SUFFIX);
        requireLength(endY, perComponent, END + kind + Y_SUFFIX);
        if (startX.length() != segments) {
            requireLength(startX, perComponent, START + kind + X_SUFFIX);
        }
        requireLength(endX, startX.length(), END + kind + X_SUFFIX);
    }

    /**
     * Evaluates a cubic polynomial in Bernstein form, which is exact at both ends.
     *
     * @param s parameter of the curve.
     * @param p0 value at the start.
     * @param p1 first control value.
     * @param p2 second control value.
     * @param p3 value at the end.
     * @return value of the curve at s.
     */
    private static double bernstein(final double s, final double p0, final double p1, final double p2,
                                    final double p3) {
        final var r = 1.0 - s;
        return r * r * r * p0 + DEGREE * r * r * s * p1 + DEGREE * r * s * s * p2 + s * s * s * p3;
    }

    /**
     * Finds the parameter of a curve of a segment, clamping the x of its control points to the segment.
     *
     * @param index position of the control points in the arrays of x.
     * @param start time where the segment starts.
     * @param length length of the segment in time.
     * @param u position to be found, relative to the segment.
     * @return parameter of the curve.
     */
    private double parameter(final int index, final double start, final double length, final double u) {
        final var u1 = Math.clamp((c1x.get(index) - start) / length, 0.0, 1.0);
        final var u2 = Math.clamp((c2x.get(index) - start) / length, 0.0, 1.0);
        return solveParameter(u, u1, u2);
    }
}
