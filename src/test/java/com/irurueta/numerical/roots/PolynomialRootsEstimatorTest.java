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
package com.irurueta.numerical.roots;

import com.irurueta.algebra.Complex;
import com.irurueta.numerical.LockedException;
import com.irurueta.numerical.NotAvailableException;
import org.junit.jupiter.api.Test;

import static org.junit.jupiter.api.Assertions.assertFalse;
import static org.junit.jupiter.api.Assertions.assertSame;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;
import static org.mockito.ArgumentMatchers.any;
import static org.mockito.Mockito.CALLS_REAL_METHODS;
import static org.mockito.Mockito.doNothing;
import static org.mockito.Mockito.mock;
import static org.mockito.Mockito.verify;
import static org.mockito.Mockito.never;
import static org.mockito.Mockito.withSettings;

/**
 * Unit tests for {@link PolynomialRootsEstimator}.
 */
class PolynomialRootsEstimatorTest {

    /**
     * Number of polynomial parameters used in tests.
     */
    private static final int NUM_PARAMS = 3;

    /**
     * Verifies that a new estimator has neither parameters nor roots.
     */
    @Test
    void constructor_whenDefault_hasNoParametersNorRoots() {
        final var estimator = createEstimator();

        assertFalse(estimator.arePolynomialParametersAvailable());
        assertFalse(estimator.areRootsAvailable());
        assertFalse(estimator.isReady());
        assertFalse(estimator.isLocked());
    }

    /**
     * Verifies that polynomial parameters are not available by default.
     */
    @Test
    void getPolynomialParameters_whenNotSet_throwsNotAvailableException() {
        final var estimator = createEstimator();

        assertThrows(NotAvailableException.class, estimator::getPolynomialParameters);
    }

    /**
     * Verifies that roots are not available by default.
     */
    @Test
    void getRoots_whenNotAvailable_throwsNotAvailableException() {
        final var estimator = createEstimator();

        assertThrows(NotAvailableException.class, estimator::getRoots);
    }

    /**
     * Verifies that setting polynomial parameters delegates to the subclass hook while unlocked.
     *
     * @throws LockedException never happens.
     */
    @Test
    void setPolynomialParameters_whenUnlocked_delegatesToInternalSetter() throws LockedException {
        final var estimator = createEstimator();
        final var params = new Complex[NUM_PARAMS];
        doNothing().when(estimator).internalSetPolynomialParameters(any());

        estimator.setPolynomialParameters(params);

        verify(estimator).internalSetPolynomialParameters(params);
    }

    /**
     * Verifies that polynomial parameters cannot be changed while locked.
     */
    @Test
    void setPolynomialParameters_whenLocked_throwsLockedException() {
        final var estimator = createEstimator();
        final var params = new Complex[NUM_PARAMS];
        estimator.locked = true;

        assertThrows(LockedException.class, () -> estimator.setPolynomialParameters(params));

        verify(estimator, never()).internalSetPolynomialParameters(any());
    }

    /**
     * Verifies that parameters and readiness are exposed once parameters are stored.
     *
     * @throws NotAvailableException never happens.
     */
    @Test
    void getPolynomialParameters_whenParametersStored_returnsThemAndIsReady() throws NotAvailableException {
        final var estimator = createEstimator();
        final var params = new Complex[NUM_PARAMS];
        estimator.polyParams = params;

        assertTrue(estimator.arePolynomialParametersAvailable());
        assertTrue(estimator.isReady());
        assertSame(params, estimator.getPolynomialParameters());
    }

    /**
     * Verifies that roots are exposed once they are stored.
     *
     * @throws NotAvailableException never happens.
     */
    @Test
    void getRoots_whenRootsStored_returnsRoots() throws NotAvailableException {
        final var estimator = createEstimator();
        final var roots = new Complex[NUM_PARAMS - 1];
        estimator.roots = roots;

        assertTrue(estimator.areRootsAvailable());
        assertSame(roots, estimator.getRoots());
    }

    /**
     * Creates an estimator by mocking the abstract class and calling its real methods.
     *
     * @return an estimator.
     */
    private static PolynomialRootsEstimator createEstimator() {
        return mock(PolynomialRootsEstimator.class,
                withSettings().useConstructor().defaultAnswer(CALLS_REAL_METHODS));
    }
}
