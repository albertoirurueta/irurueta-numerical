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
package com.irurueta.numerical;

/**
 * Package-private helper with the step computation and validation shared by the
 * finite difference estimators (gradient and Jacobian).
 */
final class FiniteDifferenceStep {

    /**
     * Constructor.
     */
    private FiniteDifferenceStep() {
    }

    /**
     * Computes the step used to perturb an input parameter.
     * The step is {@code max(relativeStep * |x|, minStep)}, and if such value is zero, then
     * {@code relativeStep} is used instead.
     *
     * @param relativeStep relative step respect to the magnitude of the parameter.
     * @param minStep      minimum absolute step.
     * @param x            value of the input parameter to be perturbed.
     * @return step to be used.
     */
    static double compute(final double relativeStep, final double minStep, final double x) {
        final var h = Math.max(relativeStep * Math.abs(x), minStep);
        // Trick to reduce finite-precision error
        return h == 0.0 ? relativeStep : h;
    }

    /**
     * Validates a relative step.
     *
     * @param relativeStep value to be checked.
     * @return provided value if valid.
     * @throws IllegalArgumentException if value is not strictly positive, or is NaN or infinite.
     */
    static double checkRelativeStep(final double relativeStep) {
        if (!(relativeStep > 0.0) || Double.isInfinite(relativeStep)) {
            throw new IllegalArgumentException("relativeStep must be strictly positive and finite");
        }
        return relativeStep;
    }

    /**
     * Indicates whether a minimum step is valid.
     *
     * @param minStep value to be checked.
     * @return true if value is zero or positive and finite, false otherwise.
     */
    static boolean isValidMinStep(final double minStep) {
        return minStep >= 0.0 && !Double.isInfinite(minStep);
    }
}
