/*
 * Copyright (C) 2013 Alberto Irurueta Carro (alberto@irurueta.com)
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

import java.util.BitSet;

import static org.junit.jupiter.api.Assertions.assertArrayEquals;
import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertNull;

/**
 * Tests for the inliers data kept by robust estimators.
 */
class KeptInliersDataTest {

    /**
     * Total number of samples.
     */
    private static final int TOTAL_SAMPLES = 3;

    /**
     * Index of the first sample.
     */
    private static final int FIRST = 0;

    /**
     * Index of the second sample.
     */
    private static final int SECOND = 1;

    /**
     * Index of the third sample.
     */
    private static final int THIRD = 2;

    /**
     * Residual of the first sample.
     */
    private static final double RESIDUAL_1 = 1.0;

    /**
     * Residual of the second sample.
     */
    private static final double RESIDUAL_2 = 2.0;

    /**
     * Residual of the third sample.
     */
    private static final double RESIDUAL_3 = 3.0;

    /**
     * Checks that nothing is kept when neither inliers nor residuals are requested.
     */
    @Test
    void constructor_whenNothingKept_returnsEmptyData() {
        final var data = new PROSACRobustEstimator.PROSACInliersData(TOTAL_SAMPLES, false, false);

        assertNull(data.getInliers());
        assertNull(data.getResiduals());
        assertEquals(0, data.getNumInliers());
    }

    /**
     * Checks that both inliers and residuals are updated when both are kept.
     */
    @Test
    void update_whenInliersAndResidualsKept_updatesBoth() {
        final var data = new PROSACRobustEstimator.PROSACInliersData(TOTAL_SAMPLES, true, true);

        final var inliers = new BitSet(TOTAL_SAMPLES);
        inliers.set(SECOND);
        final var residuals = new double[]{RESIDUAL_1, 0.0, RESIDUAL_2};
        data.update(inliers, residuals, 1);

        assertEquals(inliers, data.getInliers());
        assertArrayEquals(residuals, data.getResiduals(), 0.0);
        assertEquals(1, data.getNumInliers());
    }

    /**
     * Checks that only inliers are updated when only inliers are kept.
     */
    @Test
    void update_whenOnlyInliersKept_updatesInliers() {
        final var data = new PROSACRobustEstimator.PROSACInliersData(TOTAL_SAMPLES, true, false);

        final var inliers = new BitSet(TOTAL_SAMPLES);
        inliers.set(FIRST);
        inliers.set(THIRD);
        data.update(inliers, new double[]{RESIDUAL_1, RESIDUAL_2, RESIDUAL_3}, 2);

        assertEquals(inliers, data.getInliers());
        assertNull(data.getResiduals());
        assertEquals(2, data.getNumInliers());
    }

    /**
     * Checks that only residuals are updated when only residuals are kept.
     */
    @Test
    void update_whenOnlyResidualsKept_updatesResiduals() {
        final var data = new PROSACRobustEstimator.PROSACInliersData(TOTAL_SAMPLES, false, true);

        final var residuals = new double[]{RESIDUAL_1, RESIDUAL_2, RESIDUAL_3};
        data.update(new BitSet(TOTAL_SAMPLES), residuals, TOTAL_SAMPLES);

        assertNull(data.getInliers());
        assertArrayEquals(residuals, data.getResiduals(), 0.0);
        assertEquals(TOTAL_SAMPLES, data.getNumInliers());
    }
}
