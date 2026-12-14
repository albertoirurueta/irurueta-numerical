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
package com.irurueta.numerical.robust;

import org.junit.jupiter.api.Test;

import static org.junit.jupiter.api.Assertions.assertArrayEquals;
import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertNull;
import static org.mockito.Answers.CALLS_REAL_METHODS;
import static org.mockito.Mockito.mock;
import static org.mockito.Mockito.withSettings;

/**
 * Unit tests for {@link InliersData}.
 */
class InliersDataTest {

    /**
     * Residuals used in tests.
     */
    private static final double[] RESIDUALS = {0.1, 0.2, 0.3};

    /**
     * Number of inliers used in tests.
     */
    private static final int NUM_INLIERS = 2;

    /**
     * Checks that a new instance has no residuals and no inliers.
     */
    @Test
    void getResiduals_whenNew_returnsNull() {
        final var data = createInliersData();

        assertNull(data.getResiduals());
        assertEquals(0, data.getNumInliers());
    }

    /**
     * Checks that residuals are returned once available.
     */
    @Test
    void getResiduals_whenAssigned_returnsResiduals() {
        final var data = createInliersData();
        data.residuals = RESIDUALS;

        assertArrayEquals(RESIDUALS, data.getResiduals());
    }

    /**
     * Checks that the number of inliers is returned once available.
     */
    @Test
    void getNumInliers_whenAssigned_returnsNumInliers() {
        final var data = createInliersData();
        data.numInliers = NUM_INLIERS;

        assertEquals(NUM_INLIERS, data.getNumInliers());
    }

    /**
     * Creates inliers data whose inliers are left abstract.
     *
     * @return created inliers data.
     */
    private static InliersData createInliersData() {
        return mock(InliersData.class, withSettings().useConstructor().defaultAnswer(CALLS_REAL_METHODS));
    }
}
