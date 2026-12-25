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
 * Keyframe interpolator using the step mode: the value of a keyframe is kept until the next one.
 * <p>
 * This interpolator never extrapolates: out of the range of the keyframes it always holds the first or the last value.
 * <p>
 * Instances are immutable and can be shared by several threads. The arrays provided to the constructors are
 * referenced, not copied, and they must not be modified.
 */
public final class StepKeyframeInterpolator extends KeyframeInterpolator {

    /**
     * Constructor.
     *
     * @param x times of the keyframes, which must be finite and strictly increasing. It must not be modified.
     * @param values values of the keyframes, stored keyframe after keyframe. It must not be modified.
     * @param components number of components of each value.
     * @throws IllegalArgumentException if an array is null, there are no keyframes, the number of components is lower
     *                                  than 1, the length of values is not the number of keyframes times the number of
     *                                  components, or times are not finite and strictly increasing.
     */
    public StepKeyframeInterpolator(final double[] x, final double[] values, final int components) {
        super(KeyframeArray.of(x), KeyframeArray.of(values), components, false);
    }

    /**
     * Constructor using float arrays, whose values are widened to double when they are read.
     *
     * @param x times of the keyframes, which must be finite and strictly increasing. It must not be modified.
     * @param values values of the keyframes, stored keyframe after keyframe. It must not be modified.
     * @param components number of components of each value.
     * @throws IllegalArgumentException if an array is null, there are no keyframes, the number of components is lower
     *                                  than 1, the length of values is not the number of keyframes times the number of
     *                                  components, or times are not finite and strictly increasing.
     */
    public StepKeyframeInterpolator(final float[] x, final float[] values, final int components) {
        super(KeyframeArray.of(x), KeyframeArray.of(values), components, false);
    }

    /**
     * Writes the value of the keyframe that starts the segment.
     *
     * @param segment segment to be evaluated.
     * @param x time to interpolate at, which does not affect the value.
     * @param result array where the values of all the components are written, starting at offset.
     * @param offset position of result where the first component is written.
     */
    @Override
    void evaluate(final int segment, final double x, final double[] result, final int offset) {
        copyKeyframe(segment, result, offset);
    }
}
