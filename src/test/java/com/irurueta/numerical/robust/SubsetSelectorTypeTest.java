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
import static org.junit.jupiter.api.Assertions.assertThrows;

/**
 * Unit tests for {@link SubsetSelectorType}.
 */
class SubsetSelectorTypeTest {

    /**
     * Name that does not match any enum constant.
     */
    private static final String UNKNOWN = "UNKNOWN";

    /**
     * Checks that all enum constants are available in declaration order.
     */
    @Test
    void values_whenCalled_returnsAllConstantsInOrder() {
        final var expected = new SubsetSelectorType[]{
                SubsetSelectorType.FAST_RANDOM_SUBSET_SELECTOR
        };

        assertArrayEquals(expected, SubsetSelectorType.values());
    }

    /**
     * Checks that every constant can be obtained from its name.
     */
    @Test
    void valueOf_whenValidName_returnsConstant() {
        assertEquals(SubsetSelectorType.FAST_RANDOM_SUBSET_SELECTOR,
                SubsetSelectorType.valueOf("FAST_RANDOM_SUBSET_SELECTOR"));
    }

    /**
     * Checks that an unknown name is rejected.
     */
    @Test
    void valueOf_whenUnknownName_throwsIllegalArgumentException() {
        assertThrows(IllegalArgumentException.class, () -> SubsetSelectorType.valueOf(UNKNOWN));
    }
}
