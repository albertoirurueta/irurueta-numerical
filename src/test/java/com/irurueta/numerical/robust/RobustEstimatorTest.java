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

import com.irurueta.numerical.LockedException;
import org.junit.jupiter.api.Test;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertFalse;
import static org.junit.jupiter.api.Assertions.assertNull;
import static org.junit.jupiter.api.Assertions.assertSame;
import static org.junit.jupiter.api.Assertions.assertThrows;
import static org.junit.jupiter.api.Assertions.assertTrue;
import static org.mockito.Answers.CALLS_REAL_METHODS;
import static org.mockito.Mockito.mock;
import static org.mockito.Mockito.when;
import static org.mockito.Mockito.withSettings;

/**
 * Unit tests for {@link RobustEstimator}.
 */
class RobustEstimatorTest {

    /**
     * Progress delta used in tests.
     */
    private static final float PROGRESS_DELTA = 0.5f;

    /**
     * Progress delta below the minimum allowed value.
     */
    private static final float BELOW_MIN_PROGRESS_DELTA = -0.1f;

    /**
     * Progress delta above the maximum allowed value.
     */
    private static final float ABOVE_MAX_PROGRESS_DELTA = 1.1f;

    /**
     * Seed used in tests.
     */
    private static final Long TEST_SEED = 1234L;

    /**
     * Checks that the default constructor sets default values.
     */
    @Test
    void constructor_whenDefault_setsDefaultValues() {
        final var estimator = createEstimator();

        assertNull(estimator.getListener());
        assertFalse(estimator.isListenerAvailable());
        assertFalse(estimator.isLocked());
        assertEquals(RobustEstimator.DEFAULT_PROGRESS_DELTA, estimator.getProgressDelta(), 0.0f);
    }

    /**
     * Checks that the constructor with a listener keeps the listener.
     */
    @Test
    void constructor_whenListener_keepsListener() {
        final var listener = createListener();

        final var estimator = createEstimator(listener);

        assertSame(listener, estimator.getListener());
        assertTrue(estimator.isListenerAvailable());
        assertFalse(estimator.isLocked());
        assertEquals(RobustEstimator.DEFAULT_PROGRESS_DELTA, estimator.getProgressDelta(), 0.0f);
    }

    /**
     * Checks that the listener can be replaced when the estimator is not locked.
     *
     * @throws LockedException if the estimator is locked.
     */
    @Test
    void setListener_whenNotLocked_replacesListener() throws LockedException {
        final var estimator = createEstimator();
        final var listener = createListener();

        estimator.setListener(listener);

        assertSame(listener, estimator.getListener());
    }

    /**
     * Checks that the listener cannot be replaced when the estimator is locked.
     */
    @Test
    void setListener_whenLocked_throwsLockedException() {
        final var estimator = createEstimator();
        estimator.locked = true;

        assertThrows(LockedException.class, () -> estimator.setListener(createListener()));
        assertNull(estimator.getListener());
    }

    /**
     * Checks that the progress delta can be replaced when the estimator is not locked.
     *
     * @throws LockedException if the estimator is locked.
     */
    @Test
    void setProgressDelta_whenValid_replacesProgressDelta() throws LockedException {
        final var estimator = createEstimator();

        estimator.setProgressDelta(PROGRESS_DELTA);

        assertEquals(PROGRESS_DELTA, estimator.getProgressDelta(), 0.0f);
    }

    /**
     * Checks that the progress delta bounds are accepted.
     *
     * @throws LockedException if the estimator is locked.
     */
    @Test
    void setProgressDelta_whenBounds_acceptsValues() throws LockedException {
        final var estimator = createEstimator();

        estimator.setProgressDelta(RobustEstimator.MIN_PROGRESS_DELTA);
        assertEquals(RobustEstimator.MIN_PROGRESS_DELTA, estimator.getProgressDelta(), 0.0f);

        estimator.setProgressDelta(RobustEstimator.MAX_PROGRESS_DELTA);
        assertEquals(RobustEstimator.MAX_PROGRESS_DELTA, estimator.getProgressDelta(), 0.0f);
    }

    /**
     * Checks that a progress delta out of range is rejected.
     */
    @Test
    void setProgressDelta_whenOutOfRange_throwsIllegalArgumentException() {
        final var estimator = createEstimator();

        assertThrows(IllegalArgumentException.class, () -> estimator.setProgressDelta(BELOW_MIN_PROGRESS_DELTA));
        assertThrows(IllegalArgumentException.class, () -> estimator.setProgressDelta(ABOVE_MAX_PROGRESS_DELTA));
        assertEquals(RobustEstimator.DEFAULT_PROGRESS_DELTA, estimator.getProgressDelta(), 0.0f);
    }

    /**
     * Checks that the progress delta cannot be replaced when the estimator is locked.
     */
    @Test
    void setProgressDelta_whenLocked_throwsLockedException() {
        final var estimator = createEstimator();
        estimator.locked = true;

        assertThrows(LockedException.class, () -> estimator.setProgressDelta(PROGRESS_DELTA));
        assertEquals(RobustEstimator.DEFAULT_PROGRESS_DELTA, estimator.getProgressDelta(), 0.0f);
    }

    /**
     * Checks that the seed is null by default.
     */
    @Test
    void getSeed_whenDefault_returnsNull() {
        final var estimator = createEstimator();

        assertNull(estimator.getSeed());
    }

    /**
     * Checks that the seed is stored.
     *
     * @throws LockedException if the estimator is locked.
     */
    @Test
    void setSeed_whenNotLocked_storesSeed() throws LockedException {
        final var estimator = createEstimator();

        estimator.setSeed(TEST_SEED);

        assertEquals(TEST_SEED, estimator.getSeed());
    }

    /**
     * Checks that a null seed clears the seed.
     *
     * @throws LockedException if the estimator is locked.
     */
    @Test
    void setSeed_whenNull_clearsSeed() throws LockedException {
        final var estimator = createEstimator();
        estimator.setSeed(TEST_SEED);

        estimator.setSeed(null);

        assertNull(estimator.getSeed());
    }

    /**
     * Checks that the seed cannot be replaced when the estimator is locked.
     */
    @Test
    void setSeed_whenLocked_throwsLockedException() {
        final var estimator = createEstimator();
        estimator.locked = true;

        assertThrows(LockedException.class, () -> estimator.setSeed(TEST_SEED));
        assertNull(estimator.getSeed());
    }

    /**
     * Checks that the estimator is not ready without a listener.
     */
    @Test
    void isReady_whenNoListener_returnsFalse() {
        assertFalse(createEstimator().isReady());
    }

    /**
     * Checks that readiness is taken from the listener.
     */
    @Test
    void isReady_whenListener_returnsListenerReadiness() {
        final var listener = createListener();
        final var estimator = createEstimator(listener);

        when(listener.isReady()).thenReturn(false);
        assertFalse(estimator.isReady());

        when(listener.isReady()).thenReturn(true);
        assertTrue(estimator.isReady());
    }

    /**
     * Creates an estimator without listener whose estimation is left abstract.
     *
     * @return created estimator.
     */
    @SuppressWarnings("unchecked")
    private static RobustEstimator<Object> createEstimator() {
        return mock(RobustEstimator.class, withSettings().useConstructor().defaultAnswer(CALLS_REAL_METHODS));
    }

    /**
     * Creates an estimator with a listener whose estimation is left abstract.
     *
     * @param listener listener to be used.
     * @return created estimator.
     */
    @SuppressWarnings("unchecked")
    private static RobustEstimator<Object> createEstimator(final RobustEstimatorListener<Object> listener) {
        return mock(RobustEstimator.class,
                withSettings().useConstructor(listener).defaultAnswer(CALLS_REAL_METHODS));
    }

    /**
     * Creates a mocked listener.
     *
     * @return mocked listener.
     */
    @SuppressWarnings("unchecked")
    private static RobustEstimatorListener<Object> createListener() {
        return mock(RobustEstimatorListener.class);
    }
}
