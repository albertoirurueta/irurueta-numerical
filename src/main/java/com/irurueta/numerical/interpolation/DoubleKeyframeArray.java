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
 * View of an array of doubles.
 *
 * @param array viewed array, which is not copied.
 */
record DoubleKeyframeArray(double[] array) implements KeyframeArray {

    /**
     * Creates a view of the array.
     *
     * @param array viewed array, which is not copied.
     * @throws IllegalArgumentException if the array is null.
     */
    DoubleKeyframeArray {
        if (array == null) {
            throw new IllegalArgumentException("array must not be null");
        }
    }

    /**
     * Gets the number of values of the array.
     *
     * @return number of values.
     */
    @Override
    public int length() {
        return array.length;
    }

    /**
     * Gets the value at a position of the array.
     *
     * @param index position of the value.
     * @return value at that position.
     * @throws ArrayIndexOutOfBoundsException if the index is out of the array.
     */
    @Override
    public double get(final int index) {
        return array[index];
    }
}
