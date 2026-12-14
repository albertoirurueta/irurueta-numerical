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
package com.irurueta.numerical;

import org.junit.jupiter.api.Test;

import static org.junit.jupiter.api.Assertions.assertArrayEquals;
import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertThrows;

/**
 * Unit tests for {@link MaximumLikelihoodEstimatorMethod}.
 */
class MaximumLikelihoodEstimatorMethodTest {

    /**
     * Name that does not match any enum constant.
     */
    private static final String UNKNOWN = "UNKNOWN";

    /**
     * Checks that all enum constants are available in declaration order.
     */
    @Test
    void values_whenCalled_returnsAllConstantsInOrder() {
        final var expected = new MaximumLikelihoodEstimatorMethod[]{
                MaximumLikelihoodEstimatorMethod.HISTOGRAM_MAXIMUM_LIKELIHOOD_ESTIMATOR,
                MaximumLikelihoodEstimatorMethod.ACCURATE_MAXIMUM_LIKELIHOOD_ESTIMATOR
        };

        assertArrayEquals(expected, MaximumLikelihoodEstimatorMethod.values());
    }

    /**
     * Checks that every constant can be obtained from its name.
     */
    @Test
    void valueOf_whenValidName_returnsConstant() {
        assertEquals(MaximumLikelihoodEstimatorMethod.HISTOGRAM_MAXIMUM_LIKELIHOOD_ESTIMATOR,
                MaximumLikelihoodEstimatorMethod.valueOf("HISTOGRAM_MAXIMUM_LIKELIHOOD_ESTIMATOR"));
        assertEquals(MaximumLikelihoodEstimatorMethod.ACCURATE_MAXIMUM_LIKELIHOOD_ESTIMATOR,
                MaximumLikelihoodEstimatorMethod.valueOf("ACCURATE_MAXIMUM_LIKELIHOOD_ESTIMATOR"));
    }

    /**
     * Checks that an unknown name is rejected.
     */
    @Test
    void valueOf_whenUnknownName_throwsIllegalArgumentException() {
        assertThrows(IllegalArgumentException.class, () -> MaximumLikelihoodEstimatorMethod.valueOf(UNKNOWN));
    }
}
