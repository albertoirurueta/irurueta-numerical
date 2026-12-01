/*
 * Copyright (C) 2012 Alberto Irurueta Carro (alberto@irurueta.com)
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
package com.irurueta.numerical.roots;

/**
 * Package-private holder of the tolerance used by root estimators, which
 * validates the values being set.
 */
final class RootTolerance {

    /**
     * Constant defining default tolerance or accuracy to be achieved on the
     * root being estimated.
     */
    static final double DEFAULT_TOLERANCE = 1e-6;

    /**
     * Minimum allowed tolerance value.
     */
    static final double MIN_TOLERANCE = 0.0;

    /**
     * Tolerance value.
     */
    private double value;

    /**
     * Constructor.
     *
     * @param value tolerance value.
     * @throws IllegalArgumentException if provided value is negative.
     */
    RootTolerance(final double value) {
        set(value);
    }

    /**
     * Gets tolerance value.
     *
     * @return tolerance value.
     */
    double get() {
        return value;
    }

    /**
     * Sets tolerance value.
     *
     * @param newValue tolerance value.
     * @throws IllegalArgumentException if provided value is negative.
     */
    void set(final double newValue) {
        if (newValue < MIN_TOLERANCE) {
            throw new IllegalArgumentException();
        }
        this.value = newValue;
    }
}
