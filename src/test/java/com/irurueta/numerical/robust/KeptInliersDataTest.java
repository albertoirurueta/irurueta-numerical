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

class KeptInliersDataTest {

    private static final int TOTAL_SAMPLES = 3;

    @Test
    void constructor_whenNothingKept_returnsEmptyData() {
        final var data = new PROSACRobustEstimator.PROSACInliersData(TOTAL_SAMPLES, false, false);

        assertNull(data.getInliers());
        assertNull(data.getResiduals());
        assertEquals(0, data.getNumInliers());
    }

    @Test
    void update_whenInliersAndResidualsKept_updatesBoth() {
        final var data = new PROSACRobustEstimator.PROSACInliersData(TOTAL_SAMPLES, true, true);

        final var inliers = new BitSet(TOTAL_SAMPLES);
        inliers.set(1);
        final var residuals = new double[]{1.0, 0.0, 2.0};
        data.update(inliers, residuals, 1);

        assertEquals(inliers, data.getInliers());
        assertArrayEquals(residuals, data.getResiduals(), 0.0);
        assertEquals(1, data.getNumInliers());
    }

    @Test
    void update_whenOnlyInliersKept_updatesInliers() {
        final var data = new PROSACRobustEstimator.PROSACInliersData(TOTAL_SAMPLES, true, false);

        final var inliers = new BitSet(TOTAL_SAMPLES);
        inliers.set(0);
        inliers.set(2);
        data.update(inliers, new double[]{1.0, 2.0, 3.0}, 2);

        assertEquals(inliers, data.getInliers());
        assertNull(data.getResiduals());
        assertEquals(2, data.getNumInliers());
    }

    @Test
    void update_whenOnlyResidualsKept_updatesResiduals() {
        final var data = new PROSACRobustEstimator.PROSACInliersData(TOTAL_SAMPLES, false, true);

        final var residuals = new double[]{1.0, 2.0, 3.0};
        data.update(new BitSet(TOTAL_SAMPLES), residuals, 3);

        assertNull(data.getInliers());
        assertArrayEquals(residuals, data.getResiduals(), 0.0);
        assertEquals(3, data.getNumInliers());
    }
}
