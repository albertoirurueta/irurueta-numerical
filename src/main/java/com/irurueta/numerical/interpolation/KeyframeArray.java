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
 * Read-only view of an array provided by a caller, so that keyframe interpolators can read {@code double[]} and
 * {@code float[]} arrays in the same way without copying them.
 */
interface KeyframeArray {

    /**
     * Gets the number of values of the array.
     *
     * @return number of values.
     */
    int length();

    /**
     * Gets the value at a position of the array.
     *
     * @param index position of the value.
     * @return value at that position.
     * @throws ArrayIndexOutOfBoundsException if the index is out of the array.
     */
    double get(int index);

    /**
     * Creates a view of an array of doubles. The array is not copied.
     *
     * @param array array to be viewed.
     * @return view of the array.
     * @throws IllegalArgumentException if the array is null.
     */
    static KeyframeArray of(final double[] array) {
        return new DoubleKeyframeArray(array);
    }

    /**
     * Creates a view of an array of floats. The array is not copied, and each value is widened to double when it is
     * read.
     *
     * @param array array to be viewed.
     * @return view of the array.
     * @throws IllegalArgumentException if the array is null.
     */
    static KeyframeArray of(final float[] array) {
        return new FloatKeyframeArray(array);
    }
}
