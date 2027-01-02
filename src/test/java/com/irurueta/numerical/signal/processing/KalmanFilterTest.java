/*
 * Copyright (C) 2015 Alberto Irurueta Carro (alberto@irurueta.com)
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
package com.irurueta.numerical.signal.processing;

import com.irurueta.algebra.AlgebraException;
import com.irurueta.algebra.Matrix;
import com.irurueta.algebra.Utils;
import com.irurueta.algebra.WrongSizeException;
import com.irurueta.numerical.signal.processing.AccelerationFileLoader.Data;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

import java.io.File;
import java.io.IOException;
import java.io.PrintStream;
import java.util.List;
import java.util.Random;
import java.util.function.BiConsumer;

import static org.junit.jupiter.api.Assertions.*;

/**
 * Tests for {@link KalmanFilter}.
 */
class KalmanFilterTest {

    /**
     * Seed of the random generators used by these tests, so that they are reproducible.
     */
    private static final long SEED = 4_608_507_851L;

    /**
     * Number of dynamic parameters used in tests.
     */
    private static final int DYNAMIC_PARAMETERS = 6;

    /**
     * Number of measure parameters used in tests.
     */
    private static final int MEASURE_PARAMETERS = 9;

    /**
     * Number of control parameters used in tests.
     */
    private static final int CONTROL_PARAMETERS = 1;

    /**
     * Number of samples processed in simulations.
     */
    private static final int N_SAMPLES = 500;

    /**
     * Indicates that no sample is skipped when correcting the state.
     */
    private static final boolean DO_NOT_SKIP = true;

    /**
     * Number of attempts for tests relying on random data.
     */
    private static final int TIMES = 100;

    /**
     * Path to acceleration samples with motion.
     */
    private static final String ACCELERATION_MOTION =
            "./src/test/java/com/irurueta/numerical/signal/processing/acceleration-motion.dat";

    /**
     * Path to acceleration samples without motion.
     */
    private static final String ACCELERATION_NO_MOTION =
            "./src/test/java/com/irurueta/numerical/signal/processing/acceleration-no-motion.dat";

    /**
     * Path to the CSV file where results with motion are written.
     */
    private static final String CSV_FILE_MOTION =
            "./src/test/java/com/irurueta/numerical/signal/processing/motion.csv";

    /**
     * Path to the CSV file where results without motion are written.
     */
    private static final String CSV_FILE_NO_MOTION =
            "./src/test/java/com/irurueta/numerical/signal/processing/no-motion.csv";

    /**
     * Path to fast sampled acceleration samples with motion.
     */
    private static final String ACCELERATION_MOTION_FAST =
            "./src/test/java/com/irurueta/numerical/signal/processing/acceleration-motion-fast.dat";

    /**
     * Path to fast sampled acceleration samples without motion.
     */
    private static final String ACCELERATION_NO_MOTION_FAST =
            "./src/test/java/com/irurueta/numerical/signal/processing/acceleration-no-motion-fast.dat";

    /**
     * Path to the CSV file where fast sampled results with motion are written.
     */
    private static final String CSV_FILE_MOTION_FAST =
            "./src/test/java/com/irurueta/numerical/signal/processing/motion-fast.csv";

    /**
     * Path to the CSV file where fast sampled results without motion are written.
     */
    private static final String CSV_FILE_NO_MOTION_FAST =
            "./src/test/java/com/irurueta/numerical/signal/processing/no-motion-fast.csv";

    /**
     * Number of measure parameters used to test the setter.
     */
    private static final int NEW_MEASURE_PARAMETERS = 10;

    /**
     * Probability of keeping a sample when randomly skipping samples.
     */
    private static final double SAMPLE_KEEP_PROBABILITY = 0.75;

    /**
     * Index of the last row or column of the extended state matrices.
     */
    private static final int LAST_STATE_INDEX = 8;

    /**
     * Size of each repeated block of a block matrix.
     */
    private static final int BLOCK_SIZE = 3;

    /**
     * Size of the block matrices made of repeated blocks.
     */
    private static final int BLOCK_MATRIX_SIZE = 9;

    /**
     * Time interval between samples, in seconds.
     */
    private static final double DELTA_TIME = 20e-3;

    /**
     * Time interval between samples of fast motion data, in seconds.
     */
    private static final double FAST_DELTA_TIME = 4e-3;

    /**
     * Length of the samples used by the measurement noise covariance estimator.
     */
    private static final int NOISE_SAMPLE_LENGTH = 3;

    /**
     * Maximum error allowed when comparing values computed exactly.
     */
    private static final double ABSOLUTE_ERROR = 1e-12;

    /**
     * Position of the position and speed series at the initial instant.
     */
    private static final double INITIAL_POSITION = 10.0;

    /**
     * Constant speed of the position and speed series.
     */
    private static final double SPEED = 0.5;

    /**
     * Standard deviation of the noise of the measured positions.
     */
    private static final double POSITION_NOISE_STD = 0.1;

    /**
     * Maximum error allowed in the position estimated from a noisy series.
     */
    private static final double POSITION_TOLERANCE = 0.2;

    /**
     * Maximum error allowed in the speed estimated from a noisy series.
     */
    private static final double SPEED_TOLERANCE = 0.01;

    /**
     * Process noise variance of the local level model used to check the steady state.
     */
    private static final double LEVEL_PROCESS_VARIANCE = 0.5;

    /**
     * Measurement noise variance of the local level model used to check the steady state.
     */
    private static final double LEVEL_MEASUREMENT_VARIANCE = 2.0;

    /**
     * Initial error variance of the local level model, far from its steady state.
     */
    private static final double LEVEL_INITIAL_VARIANCE = 100.0;

    /**
     * Number of steps needed by the local level model to reach its steady state.
     */
    private static final int STEADY_STATE_STEPS = 200;

    /**
     * Process noise variance of the short series whose log-likelihood is computed by hand.
     */
    private static final double SERIES_PROCESS_VARIANCE = 1.0;

    /**
     * Measurement noise variance of the short series whose log-likelihood is computed by hand.
     */
    private static final double SERIES_MEASUREMENT_VARIANCE = 2.0;

    /**
     * Innovation variance of every step of the short series.
     */
    private static final double SERIES_INNOVATION_VARIANCE = 4.0;

    /**
     * Accumulated log-likelihood of the short series: -(3*ln(2*pi)+3*ln(4)+26/4)/2.
     */
    private static final double SERIES_LOG_LIKELIHOOD = -8.0862571413;

    /**
     * Maximum error of the values given with ten decimal digits.
     */
    private static final double LOG_LIKELIHOOD_ERROR = 1e-10;

    /**
     * Negative a priori error variance, which makes the innovation covariance negative definite.
     */
    private static final double INDEFINITE_ERROR_VARIANCE = -3.0;

    /**
     * Time step of the constant acceleration model used in long runs.
     */
    private static final double LONG_RUN_TIME_STEP = 0.02;

    /**
     * Number of dynamic parameters of the constant acceleration model: position, speed and acceleration.
     */
    private static final int ACCELERATION_STATE_SIZE = 3;

    /**
     * Very small measurement noise variance used in long runs.
     */
    private static final double SMALL_MEASUREMENT_VARIANCE = 1e-9;

    /**
     * Number of iterations of the long runs.
     */
    private static final int LONG_RUN_ITERATIONS = 100_000;

    /**
     * Measurement noise variance of the ill-conditioned problem.
     */
    private static final double ILL_CONDITIONED_MEASUREMENT_VARIANCE = 1e-15;

    /**
     * Initial error variance of the ill-conditioned problem.
     */
    private static final double ILL_CONDITIONED_INITIAL_VARIANCE = 1e6;

    /**
     * Number of iterations checked in the ill-conditioned problem.
     */
    private static final int ILL_CONDITIONED_ITERATIONS = 1_000;

    /**
     * Process noise variance of the well conditioned problem.
     */
    private static final double WELL_CONDITIONED_PROCESS_VARIANCE = 1e-3;

    /**
     * Measurement noise variance of the well conditioned problem.
     */
    private static final double WELL_CONDITIONED_MEASUREMENT_VARIANCE = 1e-2;

    /**
     * Maximum error, relative to the largest expected element, when comparing two recursions.
     */
    private static final double RELATIVE_TOLERANCE = 1e-9;

    /**
     * Checks that control parameters default to the dynamic parameters when a negative value is provided.
     *
     * @throws SignalProcessingException if the filter cannot be created.
     */
    @Test
    void constructor_whenNegativeControlParameters_usesDynamicParametersAsControlParameters()
            throws SignalProcessingException {
        final var filter = new KalmanFilter(DYNAMIC_PARAMETERS, MEASURE_PARAMETERS, -1);

        assertEquals(DYNAMIC_PARAMETERS, filter.getDynamicParameters());
        assertEquals(MEASURE_PARAMETERS, filter.getMeasureParameters());
        // and because control parameters were set to negative value...
        assertEquals(DYNAMIC_PARAMETERS, filter.getControlParameters());

        assertCommonMatrixSizes(filter);

        assertEquals(DYNAMIC_PARAMETERS, filter.getControlMatrix().getRows());
        assertEquals(DYNAMIC_PARAMETERS, filter.getControlMatrix().getColumns());
    }

    /**
     * Checks the constructor with control parameters.
     *
     * @throws SignalProcessingException if the filter cannot be created.
     */
    @Test
    void constructor_whenControlParameters_setsSizes() throws SignalProcessingException {
        final var filter = new KalmanFilter(DYNAMIC_PARAMETERS, MEASURE_PARAMETERS, CONTROL_PARAMETERS);

        assertEquals(DYNAMIC_PARAMETERS, filter.getDynamicParameters());
        assertEquals(MEASURE_PARAMETERS, filter.getMeasureParameters());
        assertEquals(CONTROL_PARAMETERS, filter.getControlParameters());

        assertCommonMatrixSizes(filter);

        assertEquals(DYNAMIC_PARAMETERS, filter.getControlMatrix().getRows());
        assertEquals(CONTROL_PARAMETERS, filter.getControlMatrix().getColumns());
    }

    /**
     * Checks the constructor without control parameters.
     *
     * @throws SignalProcessingException if the filter cannot be created.
     */
    @Test
    void constructor_whenNoControlParameters_setsSizesAndHasNoControlMatrix() throws SignalProcessingException {
        final var filter = new KalmanFilter(DYNAMIC_PARAMETERS, MEASURE_PARAMETERS);

        assertEquals(DYNAMIC_PARAMETERS, filter.getDynamicParameters());
        assertEquals(MEASURE_PARAMETERS, filter.getMeasureParameters());
        assertEquals(0, filter.getControlParameters());

        assertCommonMatrixSizes(filter);

        assertNull(filter.getControlMatrix());
    }

    /**
     * Checks that invalid dynamic parameters are rejected.
     */
    @Test
    void constructor_whenInvalidDynamicParameters_throwsIllegalArgumentException() {
        assertThrows(IllegalArgumentException.class, () -> new KalmanFilter(-1, MEASURE_PARAMETERS, 1));
    }

    /**
     * Checks that invalid measure parameters are rejected.
     */
    @Test
    void constructor_whenInvalidMeasureParameters_throwsIllegalArgumentException() {
        assertThrows(IllegalArgumentException.class, () -> new KalmanFilter(DYNAMIC_PARAMETERS, -1, 1));
    }

    /**
     * Checks that the measure parameters can be read.
     *
     * @throws SignalProcessingException if the filter cannot be created.
     */
    @Test
    void getMeasureParameters_whenDefault_returnsConstructorValue() throws SignalProcessingException {
        final var filter = new KalmanFilter(DYNAMIC_PARAMETERS, MEASURE_PARAMETERS, -1);

        assertEquals(MEASURE_PARAMETERS, filter.getMeasureParameters());
    }

    /**
     * Checks that the measure parameters can be set.
     *
     * @throws SignalProcessingException if the filter cannot be created.
     */
    @Test
    void setMeasureParameters_whenValidValue_updatesValue() throws SignalProcessingException {
        final var filter = new KalmanFilter(DYNAMIC_PARAMETERS, MEASURE_PARAMETERS, -1);

        filter.setMeasureParameters(NEW_MEASURE_PARAMETERS);

        assertEquals(NEW_MEASURE_PARAMETERS, filter.getMeasureParameters());
    }

    /**
     * Checks that invalid measure parameters are rejected by the setter.
     *
     * @throws SignalProcessingException if the filter cannot be created.
     */
    @Test
    void setMeasureParameters_whenZero_throwsIllegalArgumentException() throws SignalProcessingException {
        final var filter = new KalmanFilter(DYNAMIC_PARAMETERS, MEASURE_PARAMETERS, -1);

        assertThrows(IllegalArgumentException.class, () -> filter.setMeasureParameters(0));
    }

    /**
     * Checks that the filter converges to a constant acceleration measured with noise.
     *
     * @throws SignalProcessingException if the filter fails.
     * @throws WrongSizeException if a matrix has an invalid size.
     */
    @Test
    void predictAndCorrect_whenConstantAcceleration_convergesToTrueAcceleration()
            throws SignalProcessingException, WrongSizeException {
        final var rand = new Random(SEED);
        var numValid = 0;
        for (var t = 0; t < TIMES; t++) {

            // using a Kalman filter we take noisy measures of acceleration (for
            // simplicity we only consider one dimension).
            // Using acceleration samples we want to obtain the state of speed and
            // position
            final var kalman = new KalmanFilter(1, 1);

            // constant acceleration
            final var acceleration = rand.nextDouble();
            double sampleNoise;
            var correctedAcceleration = 0.0;

            // setup Kalman filter
            //[ acceleration]
            Matrix correctedState;

            // measurement (acceleration)
            final var measurement = new Matrix(1, 1);
            measurement.setElementAtIndex(0, acceleration);

            // transitions for acceleration
            // [1]
            final var transitionMatrix = new Matrix(1, 1);
            transitionMatrix.setElementAtIndex(0, 1.0);
            kalman.setTransitionMatrix(transitionMatrix);

            // assume each sample happens every second
            for (var i = 0; i < N_SAMPLES; i++) {
                sampleNoise = 1e-3 * rand.nextGaussian();

                // take measure with noise
                measurement.setElementAtIndex(0, measurement.getElementAtIndex(0) + sampleNoise);

                // correct
                correctedState = kalman.correct(measurement);

                correctedAcceleration = correctedState.getElementAtIndex(0);

            }

            if (Math.abs(acceleration - correctedAcceleration) > KalmanFilter.DEFAULT_MEASUREMENT_NOISE_VARIANCE) {
                continue;
            }
            assertEquals(acceleration, correctedAcceleration, KalmanFilter.DEFAULT_MEASUREMENT_NOISE_VARIANCE);

            numValid++;
            break;
        }

        assertTrue(numValid > 0);
    }

    /**
     * Checks that the filter converges to a constant acceleration when estimating position, speed and acceleration.
     *
     * @throws SignalProcessingException if the filter fails.
     * @throws WrongSizeException if a matrix has an invalid size.
     */
    @Test
    void predictAndCorrect_whenConstantAccelerationWithState_convergesToTrueAcceleration()
            throws SignalProcessingException, WrongSizeException {

        // using a Kalman filter we take noisy measures of acceleration (for
        // simplicity we only consider one dimension).
        // Using acceleration samples we want to obtain the state of speed and
        // position
        final var kalman = new KalmanFilter(3, 1);

        final var rand = new Random(SEED);
        // constant acceleration
        final var acceleration = rand.nextDouble();
        double rawAcceleration;
        double sampleNoise;
        var correctedAcceleration = 0.0;

        // setup Kalman filter
        Matrix predictedState; //[position, speed, acceleration]
        Matrix correctedState; //[position, speed, acceleration]

        final var measurement = new Matrix(1, 1); //measurement (acceleration)
        measurement.setElementAtIndex(0, acceleration);

        // assuming delta time between samples of 1 second
        final var deltaTime = 1.0;
        // transitions for position, speed and acceleration
        // [1,   deltaTime,    deltaTime^2/2]
        // [0,   1,            deltaTime]
        // [0,   0,            1]
        final var transitionMatrix = new Matrix(3, 3);
        // column order
        transitionMatrix.setSubmatrix(0, 0, 2, 2, new double[]
                {
                        1.0, 0.0, 0.0,
                        deltaTime, 1.0, 0.0,
                        0.5 * deltaTime * deltaTime, deltaTime, 1.0
                }, true);
        kalman.setTransitionMatrix(transitionMatrix);

        final var processNoiseStd = Math.sqrt(1e-6);
        final var processNoiseVariance = processNoiseStd * processNoiseStd;

        // process noise covariance =
        // processNoiseVariance * [deltaTime^4/4,   deltaTime^3/2,  deltaTime^2/2]
        //                        [deltaTime^3/2,   deltaTime^2,    deltaTime]
        //                        [deltaTime^2/2,   deltaTime,      1]
        final var processNoiseCov = new Matrix(3, 3);
        // column order
        processNoiseCov.setSubmatrix(0, 0, 2, 2, new double[]
                {
                        processNoiseVariance * Math.pow(deltaTime, 4.0) * 0.25,
                        processNoiseVariance * Math.pow(deltaTime, 3.0) * 0.5,
                        processNoiseVariance * Math.pow(deltaTime, 2.0) * 0.5,
                        processNoiseVariance * Math.pow(deltaTime, 3.0) * 0.5,
                        processNoiseVariance * Math.pow(deltaTime, 2.0),
                        processNoiseVariance * deltaTime,
                        processNoiseVariance * Math.pow(deltaTime, 2.0) * 0.5,
                        processNoiseVariance * deltaTime,
                        processNoiseVariance
                }, true);
        kalman.setProcessNoiseCov(processNoiseCov);

        final var measureNoiseStd = Math.sqrt(1e-1);
        final var measureNoiseVariance = measureNoiseStd * measureNoiseStd;

        // measurement noise covariance = [measureNoiseVariance]
        final var measurementNoiseCov = new Matrix(1, 1);
        measurementNoiseCov.setElementAtIndex(0, measureNoiseVariance);
        kalman.setMeasurementNoiseCov(measurementNoiseCov);

        final var measurementMatrix = new Matrix(1, 3);
        measurementMatrix.setSubmatrix(0, 0, 0, 2,
                new double[]{0.0, 0.0, 1.0}, true);
        kalman.setMeasurementMatrix(measurementMatrix);

        // assume each sample happens every second
        for (var i = 0; i < N_SAMPLES; i++) {

            sampleNoise = measureNoiseStd * rand.nextGaussian();

            rawAcceleration = acceleration + sampleNoise;

            predictedState = kalman.predict();
            assertNotNull(predictedState);

            // correct state for the 75% of samples if  DO_NOT_SKIP is enabled
            if (rand.nextDouble() <= SAMPLE_KEEP_PROBABILITY || DO_NOT_SKIP) {
                // take measure with noise
                measurement.setElementAtIndex(0, rawAcceleration);

                // correct
                correctedState = kalman.correct(measurement);

                correctedAcceleration = correctedState.getElementAtIndex(2);

            }
        }

        // check that the filter state converged to the true acceleration
        assertEquals(acceleration, correctedAcceleration, measureNoiseVariance);
    }

    /**
     * Checks that the filter converges to a constant 3D acceleration measured with noise.
     *
     * @throws SignalProcessingException if the filter fails.
     * @throws WrongSizeException if a matrix has an invalid size.
     */
    @Test
    void predictAndCorrect_whenConstantAcceleration3D_convergesToTrueAcceleration()
            throws SignalProcessingException, WrongSizeException {

        // using a Kalman filter we take noisy measures of acceleration in 3D.
        // Using acceleration samples we want to obtain the state of speed and
        // position in 3D
        final var kalman = new KalmanFilter(9, 3);

        final var rand = new Random(SEED);
        // constant acceleration
        final var accelerationX = rand.nextDouble();
        final var accelerationY = rand.nextDouble();
        final var accelerationZ = rand.nextDouble();
        double rawAccelerationX;
        double rawAccelerationY;
        double rawAccelerationZ;
        double sampleNoiseX;
        double sampleNoiseY;
        double sampleNoiseZ;
        var correctedAccelerationX = 0.0;
        var correctedAccelerationY = 0.0;
        var correctedAccelerationZ = 0.0;

        // setup Kalman filter
        // [positionX, speedX, accelerationX, positionY, speedY, accelerationY, positionZ, speedZ, accelerationZ]
        Matrix predictedState;
        // [positionX, speedX, accelerationX, positionY, speedY, accelerationY, positionZ, speedZ, accelerationZ]
        Matrix correctedState;

        // measurement (accelerationX, accelerationY, accelerationZ)
        final var measurement = new Matrix(3, 1);
        measurement.setElementAtIndex(0, accelerationX);
        measurement.setElementAtIndex(1, accelerationY);
        measurement.setElementAtIndex(2, accelerationZ);

        // assuming delta time between samples of 1 second
        final var deltaTime = 1.0;
        // transitions for position, speed and acceleration
        // [1,   deltaTime,    deltaTime^2/2,    0,  0,          0,              0,  0,          0]
        // [0,   1,            deltaTime,        0,  0,          0,              0,  0,          0]
        // [0,   0,            1,                0,  0,          0,              0,  0,          0]
        // [0,   0,            0,                1,  deltaTime,  deltaTime^2/2,  0,  0,          0]
        // [0,   0,            0,                0,  1,          deltaTime,      0,  0,          0]
        // [0,   0,            0,                0,  0,          1,              0,  0,          0]
        // [0,   0,            0,                0,  0,          0,              1,  deltaTime,  deltaTime^2/2]
        // [0,   0,            0,                0,  0,          0,              0,  1,          deltaTime]
        // [0,   0,            0,                0,  0,          0,              0,  0,          1]
        final var transitionMatrix = new Matrix(9, 9);
        // column order
        transitionMatrix.setSubmatrix(0, 0, LAST_STATE_INDEX, LAST_STATE_INDEX, new double[]
                {
                        1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
                        deltaTime, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
                        0.5 * deltaTime * deltaTime, deltaTime, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
                        0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0,
                        0.0, 0.0, 0.0, deltaTime, 1.0, 0.0, 0.0, 0.0, 0.0,
                        0.0, 0.0, 0.0, 0.5 * deltaTime * deltaTime, deltaTime, 1.0, 0.0, 0.0, 0.0,
                        0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0,
                        0.0, 0.0, 0.0, 0.0, 0.0, 0.0, deltaTime, 1.0, 0.0,
                        0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.5 * deltaTime * deltaTime, deltaTime, 1.0
                }, true);
        kalman.setTransitionMatrix(transitionMatrix);

        final var processNoiseStd = Math.sqrt(1e-6);
        final var processNoiseVariance = processNoiseStd * processNoiseStd;

        // process noise covariance is a symmetric matrix obtained as a result of:
        // processNoiseVariance * v'*v, where v is the row vector formed by repeating three times
        // [deltaTime^2/2, deltaTime, 1]
        // which results in a symmetric matrix containing 9 times whe following block:
        // processNoiseVariance * [deltaTime^4/4,   deltaTime^3/2,  deltaTime^2/2]
        //                        [deltaTime^3/2,   deltaTime^2,    deltaTime]
        //                        [deltaTime^2/2,   deltaTime,      1]
        final var block = new Matrix(3, 3);
        // column order
        block.setSubmatrix(0, 0, 2, 2, new double[]
                {
                        processNoiseVariance * Math.pow(deltaTime, 4.0) * 0.25,
                        processNoiseVariance * Math.pow(deltaTime, 3.0) * 0.5,
                        processNoiseVariance * Math.pow(deltaTime, 2.0) * 0.5,
                        processNoiseVariance * Math.pow(deltaTime, 3.0) * 0.5,
                        processNoiseVariance * Math.pow(deltaTime, 2.0),
                        processNoiseVariance * deltaTime,
                        processNoiseVariance * Math.pow(deltaTime, 2.0) * 0.5,
                        processNoiseVariance * deltaTime,
                        processNoiseVariance
                }, true);
        var processNoiseCov = new Matrix(9, 9);
        for (var i = 0; i < BLOCK_MATRIX_SIZE; i += BLOCK_SIZE) {
            for (var j = 0; j < BLOCK_MATRIX_SIZE; j += BLOCK_SIZE) {
                processNoiseCov.setSubmatrix(i, j, i + 2, j + 2, block);
            }
        }
        kalman.setProcessNoiseCov(processNoiseCov);

        final var measureNoiseStd = Math.sqrt(1e-1);
        final var measureNoiseVariance = measureNoiseStd * measureNoiseStd;

        // measurement noise covariance = measureNoiseVariance * I
        final var measurementNoiseCov = Matrix.identity(3, 3);
        measurementNoiseCov.multiplyByScalar(measureNoiseVariance);
        kalman.setMeasurementNoiseCov(measurementNoiseCov);

        // H = [0, 0, 1, 0, 0, 0, 0, 0, 0]
        //     [0, 0, 0, 0, 0, 1, 0, 0, 0]
        //     [0, 0, 0, 0, 0, 0, 0, 0, 1]
        final var measurementMatrix = new Matrix(3, 9);
        // column order
        measurementMatrix.setSubmatrix(0, 0, 2, LAST_STATE_INDEX, new double[]
                {
                        0.0, 0.0, 0.0,
                        0.0, 0.0, 0.0,
                        1.0, 0.0, 0.0,
                        0.0, 0.0, 0.0,
                        0.0, 0.0, 0.0,
                        0.0, 1.0, 0.0,
                        0.0, 0.0, 0.0,
                        0.0, 0.0, 0.0,
                        0.0, 0.0, 1.0
                }, true);
        kalman.setMeasurementMatrix(measurementMatrix);

        // assume each sample happens every second
        for (var i = 0; i < N_SAMPLES; i++) {

            sampleNoiseX = measureNoiseStd * rand.nextGaussian();
            sampleNoiseY = measureNoiseStd * rand.nextGaussian();
            sampleNoiseZ = measureNoiseStd * rand.nextGaussian();

            rawAccelerationX = accelerationX + sampleNoiseX;
            rawAccelerationY = accelerationY + sampleNoiseY;
            rawAccelerationZ = accelerationZ + sampleNoiseZ;

            predictedState = kalman.predict();
            assertNotNull(predictedState);

            // correct state for the 75% of samples if  DO_NOT_SKIP is enabled
            if (rand.nextDouble() <= SAMPLE_KEEP_PROBABILITY || DO_NOT_SKIP) {
                // take measure with noise
                measurement.setElementAtIndex(0, rawAccelerationX);
                measurement.setElementAtIndex(1, rawAccelerationY);
                measurement.setElementAtIndex(2, rawAccelerationZ);

                // correct
                correctedState = kalman.correct(measurement);

                correctedAccelerationX = correctedState.getElementAtIndex(2);
                correctedAccelerationY = correctedState.getElementAtIndex(5);
                correctedAccelerationZ = correctedState.getElementAtIndex(8);

            }
        }

        // check that the filter state converged to the true acceleration
        assertEquals(accelerationX, correctedAccelerationX, measureNoiseVariance);
        assertEquals(accelerationY, correctedAccelerationY, measureNoiseVariance);
        assertEquals(accelerationZ, correctedAccelerationZ, measureNoiseVariance);
    }

    /**
     * Runs the filter over real accelerometer data without motion and writes the results to a CSV file.
     *
     * @throws IOException if the acceleration data cannot be loaded.
     * @throws SignalProcessingException if the filter fails.
     * @throws WrongSizeException if a matrix has an invalid size.
     */
    @Test
    void predictAndCorrect_whenRealDataNoMotion_writesCsvFile()
            throws IOException, SignalProcessingException, WrongSizeException {

        var f = new File(ACCELERATION_NO_MOTION);
        final var data = AccelerationFileLoader.load(f);

        // using a Kalman filter we take noisy measures of acceleration in 3D.
        // Using acceleration samples we want to obtain the state of speed and
        // position in 3D
        final var kalman = new KalmanFilter(9, 3);

        var rawSpeedX = 0.0;
        var rawSpeedY = 0.0;
        var rawSpeedZ = 0.0;
        var rawPositionX = 0.0;
        var rawPositionY = 0.0;
        var rawPositionZ = 0.0;
        double rawAccelerationX;
        double rawAccelerationY;
        double rawAccelerationZ;
        double predictedPositionX;
        double predictedPositionY;
        double predictedPositionZ;
        double predictedSpeedX;
        double predictedSpeedY;
        double predictedSpeedZ;
        double predictedAccelerationX;
        double predictedAccelerationY;
        double predictedAccelerationZ;
        double correctedPositionX;
        double correctedPositionY;
        double correctedPositionZ;
        double correctedSpeedX;
        double correctedSpeedY;
        double correctedSpeedZ;
        double correctedAccelerationX;
        double correctedAccelerationY;
        double correctedAccelerationZ;

        // setup Kalman filter
        // [positionX, speedX, accelerationX, positionY, speedY, accelerationY, positionZ, speedZ, accelerationZ]
        Matrix predictedState;
        // [positionX, speedX, accelerationX, positionY, speedY, accelerationY, positionZ, speedZ, accelerationZ]
        Matrix correctedState;

        // measurement (accelerationX, accelerationY, accelerationZ)
        final var measurement = new Matrix(3, 1);

        final var transitionMatrix = new Matrix(9, 9);
        updateTransitionMatrix(1.0, transitionMatrix);
        kalman.setTransitionMatrix(transitionMatrix);

        final var processNoiseStd = Math.sqrt(1e-6);
        final var processNoiseVariance = processNoiseStd * processNoiseStd;

        final var block = new Matrix(3, 3);
        final var processNoiseCov = new Matrix(9, 9);
        updateProcessNoiseCov(processNoiseVariance, 1.0, block, processNoiseCov);
        kalman.setProcessNoiseCov(processNoiseCov);

        // noise covariance matrix is obtained by sampling data when system state
        // is held constant (no motion). Ideally noise should be statistically
        // independent (i.e. a diagonal noise matrix)
        final var measurementNoiseCov = noiseCovarianceMatrix(data);
        kalman.setMeasurementNoiseCov(measurementNoiseCov);

        // measurement matrix relates system state to measured data. This matrix
        // for the acceleration case is constant and has the following form:
        // H = [0, 0, 1, 0, 0, 0, 0, 0, 0]
        //     [0, 0, 0, 0, 0, 1, 0, 0, 0]
        //     [0, 0, 0, 0, 0, 0, 0, 0, 1]
        final var measurementMatrix = new Matrix(3, 9);
        // column order
        measurementMatrix.setSubmatrix(0, 0, 2, LAST_STATE_INDEX, new double[]
                {
                        0.0, 0.0, 0.0,
                        0.0, 0.0, 0.0,
                        1.0, 0.0, 0.0,
                        0.0, 0.0, 0.0,
                        0.0, 0.0, 0.0,
                        0.0, 1.0, 0.0,
                        0.0, 0.0, 0.0,
                        0.0, 0.0, 0.0,
                        0.0, 0.0, 1.0
                }, true);
        kalman.setMeasurementMatrix(measurementMatrix);

        f = new File(CSV_FILE_NO_MOTION);
        final var stream = new PrintStream(f);

        stream.println("time;truePositionX;trueSpeedX;trueAccelerationX;" +
                "predictedPositionX;predictedSpeedX;predictedAccelerationX;" +
                "correctedPositionX;correctedSpeedX;correctedAccelerationX;" +
                "rawPositionX;rawSpeedX;rawAccelerationX;" +
                "truePositionY;trueSpeedY;trueAccelerationY;" +
                "predictedPositionY;predictedSpeedY;predictedAccelerationY;" +
                "correctedPositionY;correctedSpeedY;correctedAccelerationY;" +
                "rawPositionY;rawSpeedY;rawAccelerationY;" +
                "truePositionZ;trueSpeedZ;trueAccelerationZ;" +
                "predictedPositionZ;predictedSpeedZ;predictedAccelerationZ;" +
                "correctedPositionZ;correctedSpeedZ;correctedAccelerationZ;" +
                "rawPositionZ;rawSpeedZ;rawAccelerationZ;");

        var deltaTime = DELTA_TIME;
        long prevTimestampNanos;
        var timestampNanos = 0L;
        var time = 0.0;
        for (var i = 0; i < data.numSamples; i++) {
            prevTimestampNanos = timestampNanos;
            timestampNanos = data.timestamp[i];
            if (i > 0) {
                deltaTime = (timestampNanos - prevTimestampNanos) * 1e-9;
                time += deltaTime;
            }

            rawAccelerationX = data.accelerationX[i];
            rawAccelerationY = data.accelerationY[i];
            rawAccelerationZ = data.accelerationZ[i];
            rawSpeedX += rawAccelerationX;
            rawSpeedY += rawAccelerationY;
            rawSpeedZ += rawAccelerationZ;
            rawPositionX += rawSpeedX;
            rawPositionY += rawSpeedY;
            rawPositionZ += rawSpeedZ;

            updateTransitionMatrix(deltaTime, transitionMatrix);
            kalman.setTransitionMatrix(transitionMatrix);

            updateProcessNoiseCov(processNoiseVariance, deltaTime, block, processNoiseCov);
            kalman.setProcessNoiseCov(processNoiseCov);

            predictedState = kalman.predict();

            predictedPositionX = predictedState.getElementAtIndex(0);
            predictedSpeedX = predictedState.getElementAtIndex(1);
            predictedAccelerationX = predictedState.getElementAtIndex(2);

            predictedPositionY = predictedState.getElementAtIndex(3);
            predictedSpeedY = predictedState.getElementAtIndex(4);
            predictedAccelerationY = predictedState.getElementAtIndex(5);

            predictedPositionZ = predictedState.getElementAtIndex(6);
            predictedSpeedZ = predictedState.getElementAtIndex(7);
            predictedAccelerationZ = predictedState.getElementAtIndex(8);

            // correct system using new acceleration measures
            measurement.setElementAtIndex(0, rawAccelerationX);
            measurement.setElementAtIndex(1, rawAccelerationY);
            measurement.setElementAtIndex(2, rawAccelerationZ);

            // correct
            correctedState = kalman.correct(measurement);

            correctedPositionX = correctedState.getElementAtIndex(0);
            correctedSpeedX = correctedState.getElementAtIndex(1);
            correctedAccelerationX = correctedState.getElementAtIndex(2);

            correctedPositionY = correctedState.getElementAtIndex(3);
            correctedSpeedY = correctedState.getElementAtIndex(4);
            correctedAccelerationY = correctedState.getElementAtIndex(5);

            correctedPositionZ = correctedState.getElementAtIndex(6);
            correctedSpeedZ = correctedState.getElementAtIndex(7);
            correctedAccelerationZ = correctedState.getElementAtIndex(8);

            stream.println(time + ";;;;" +
                    predictedPositionX + ";" + predictedSpeedX + ";" + predictedAccelerationX + ";" +
                    correctedPositionX + ";" + correctedSpeedX + ";" + correctedAccelerationX + ";" +
                    rawPositionX + ";" + rawSpeedX + ";" + rawAccelerationX + ";" +
                    ";;;" +
                    predictedPositionY + ";" + predictedSpeedY + ";" + predictedAccelerationY + ";" +
                    correctedPositionY + ";" + correctedSpeedY + ";" + correctedAccelerationY + ";" +
                    rawPositionY + ";" + rawSpeedY + ";" + rawAccelerationY + ";" +
                    ";;;" +
                    predictedPositionZ + ";" + predictedSpeedZ + ";" + predictedAccelerationZ + ";" +
                    correctedPositionZ + ";" + correctedSpeedZ + ";" + correctedAccelerationZ + ";" +
                    rawPositionZ + ";" + rawSpeedZ + ";" + rawAccelerationZ);
        }

        stream.close();

        assertTrue(f.exists());
    }

    /**
     * Runs the filter over real accelerometer data with motion and writes the results to a CSV file.
     *
     * @throws IOException if the acceleration data cannot be loaded.
     * @throws SignalProcessingException if the filter fails.
     * @throws WrongSizeException if a matrix has an invalid size.
     */
    @Test
    void predictAndCorrect_whenRealDataMotion_writesCsvFile()
            throws IOException, SignalProcessingException, WrongSizeException {

        var f = new File(ACCELERATION_NO_MOTION);
        final var dataNoMotion = AccelerationFileLoader.load(f);

        f = new File(ACCELERATION_MOTION);
        final var data = AccelerationFileLoader.load(f);

        // using a Kalman filter we take noisy measures of acceleration in 3D.
        // Using acceleration samples we want to obtain the state of speed and
        // position in 3D
        final var kalman = new KalmanFilter(9, 3);

        var rawSpeedX = 0.0;
        var rawSpeedY = 0.0;
        var rawSpeedZ = 0.0;
        var rawPositionX = 0.0;
        var rawPositionY = 0.0;
        var rawPositionZ = 0.0;
        double rawAccelerationX;
        double rawAccelerationY;
        double rawAccelerationZ;
        double predictedPositionX;
        double predictedPositionY;
        double predictedPositionZ;
        double predictedSpeedX;
        double predictedSpeedY;
        double predictedSpeedZ;
        double predictedAccelerationX;
        double predictedAccelerationY;
        double predictedAccelerationZ;
        double correctedPositionX;
        double correctedPositionY;
        double correctedPositionZ;
        double correctedSpeedX;
        double correctedSpeedY;
        double correctedSpeedZ;
        double correctedAccelerationX;
        double correctedAccelerationY;
        double correctedAccelerationZ;

        // setup Kalman filter
        // [positionX, speedX, accelerationX, positionY, speedY, accelerationY, positionZ, speedZ, accelerationZ]
        Matrix predictedState;
        // [positionX, speedX, accelerationX, positionY, speedY, accelerationY, positionZ, speedZ, accelerationZ]
        Matrix correctedState;

        // measurement (accelerationX, accelerationY, accelerationZ)
        final var measurement = new Matrix(3, 1);

        final var transitionMatrix = new Matrix(9, 9);
        updateTransitionMatrix(1.0, transitionMatrix);
        kalman.setTransitionMatrix(transitionMatrix);

        final var processNoiseStd = Math.sqrt(1e-6);
        final var processNoiseVariance = processNoiseStd * processNoiseStd;

        final var block = new Matrix(3, 3);
        final var processNoiseCov = new Matrix(9, 9);
        updateProcessNoiseCov(processNoiseVariance, 1.0, block, processNoiseCov);
        kalman.setProcessNoiseCov(processNoiseCov);

        // noise covariance matrix is obtained by sampling data when system state
        // is held constant (no motion). Ideally noise should be statistically
        // independent (i.e. a diagonal noise matrix)
        final var measurementNoiseCov = noiseCovarianceMatrix(dataNoMotion);
        kalman.setMeasurementNoiseCov(measurementNoiseCov);

        // measurement matrix relates system state to measured data. This matrix
        // for the acceleration case is constant and has the following form:
        // H = [0, 0, 1, 0, 0, 0, 0, 0, 0]
        //     [0, 0, 0, 0, 0, 1, 0, 0, 0]
        //     [0, 0, 0, 0, 0, 0, 0, 0, 1]
        final var measurementMatrix = new Matrix(3, 9);
        // column order
        measurementMatrix.setSubmatrix(0, 0, 2, LAST_STATE_INDEX, new double[]
                {
                        0.0, 0.0, 0.0,
                        0.0, 0.0, 0.0,
                        1.0, 0.0, 0.0,
                        0.0, 0.0, 0.0,
                        0.0, 0.0, 0.0,
                        0.0, 1.0, 0.0,
                        0.0, 0.0, 0.0,
                        0.0, 0.0, 0.0,
                        0.0, 0.0, 1.0
                }, true);
        kalman.setMeasurementMatrix(measurementMatrix);

        f = new File(CSV_FILE_MOTION);
        final var stream = new PrintStream(f);

        stream.println("time;truePositionX;trueSpeedX;trueAccelerationX;" +
                "predictedPositionX;predictedSpeedX;predictedAccelerationX;" +
                "correctedPositionX;correctedSpeedX;correctedAccelerationX;" +
                "rawPositionX;rawSpeedX;rawAccelerationX;" +
                "truePositionY;trueSpeedY;trueAccelerationY;" +
                "predictedPositionY;predictedSpeedY;predictedAccelerationY;" +
                "correctedPositionY;correctedSpeedY;correctedAccelerationY;" +
                "rawPositionY;rawSpeedY;rawAccelerationY;" +
                "truePositionZ;trueSpeedZ;trueAccelerationZ;" +
                "predictedPositionZ;predictedSpeedZ;predictedAccelerationZ;" +
                "correctedPositionZ;correctedSpeedZ;correctedAccelerationZ;" +
                "rawPositionZ;rawSpeedZ;rawAccelerationZ;");

        var deltaTime = DELTA_TIME;
        long prevTimestampNanos;
        var timestampNanos = 0L;
        var time = 0.0;
        for (var i = 0; i < data.numSamples; i++) {
            prevTimestampNanos = timestampNanos;
            timestampNanos = data.timestamp[i];
            if (i > 0) {
                deltaTime = (timestampNanos - prevTimestampNanos) * 1e-9;
                time += deltaTime;
            }

            rawAccelerationX = data.accelerationX[i];
            rawAccelerationY = data.accelerationY[i];
            rawAccelerationZ = data.accelerationZ[i];
            rawSpeedX += rawAccelerationX;
            rawSpeedY += rawAccelerationY;
            rawSpeedZ += rawAccelerationZ;
            rawPositionX += rawSpeedX;
            rawPositionY += rawSpeedY;
            rawPositionZ += rawSpeedZ;

            updateTransitionMatrix(deltaTime, transitionMatrix);
            kalman.setTransitionMatrix(transitionMatrix);

            updateProcessNoiseCov(processNoiseVariance, deltaTime, block, processNoiseCov);
            kalman.setProcessNoiseCov(processNoiseCov);

            predictedState = kalman.predict();

            predictedPositionX = predictedState.getElementAtIndex(0);
            predictedSpeedX = predictedState.getElementAtIndex(1);
            predictedAccelerationX = predictedState.getElementAtIndex(2);

            predictedPositionY = predictedState.getElementAtIndex(3);
            predictedSpeedY = predictedState.getElementAtIndex(4);
            predictedAccelerationY = predictedState.getElementAtIndex(5);

            predictedPositionZ = predictedState.getElementAtIndex(6);
            predictedSpeedZ = predictedState.getElementAtIndex(7);
            predictedAccelerationZ = predictedState.getElementAtIndex(8);

            // correct system using new acceleration measures
            measurement.setElementAtIndex(0, rawAccelerationX);
            measurement.setElementAtIndex(1, rawAccelerationY);
            measurement.setElementAtIndex(2, rawAccelerationZ);

            // correct
            correctedState = kalman.correct(measurement);

            correctedPositionX = correctedState.getElementAtIndex(0);
            correctedSpeedX = correctedState.getElementAtIndex(1);
            correctedAccelerationX = correctedState.getElementAtIndex(2);

            correctedPositionY = correctedState.getElementAtIndex(3);
            correctedSpeedY = correctedState.getElementAtIndex(4);
            correctedAccelerationY = correctedState.getElementAtIndex(5);

            correctedPositionZ = correctedState.getElementAtIndex(6);
            correctedSpeedZ = correctedState.getElementAtIndex(7);
            correctedAccelerationZ = correctedState.getElementAtIndex(8);

            stream.println(time + ";;;;" +
                    predictedPositionX + ";" + predictedSpeedX + ";" + predictedAccelerationX + ";" +
                    correctedPositionX + ";" + correctedSpeedX + ";" + correctedAccelerationX + ";" +
                    rawPositionX + ";" + rawSpeedX + ";" + rawAccelerationX + ";" +
                    ";;;" +
                    predictedPositionY + ";" + predictedSpeedY + ";" + predictedAccelerationY + ";" +
                    correctedPositionY + ";" + correctedSpeedY + ";" + correctedAccelerationY + ";" +
                    rawPositionY + ";" + rawSpeedY + ";" + rawAccelerationY + ";" +
                    ";;;" +
                    predictedPositionZ + ";" + predictedSpeedZ + ";" + predictedAccelerationZ + ";" +
                    correctedPositionZ + ";" + correctedSpeedZ + ";" + correctedAccelerationZ + ";" +
                    rawPositionZ + ";" + rawSpeedZ + ";" + rawAccelerationZ);
        }

        stream.close();

        assertTrue(f.exists());
    }

    /**
     * Runs the filter over fast sampled real accelerometer data without motion and writes the results to a CSV file.
     *
     * @throws IOException if the acceleration data cannot be loaded.
     * @throws SignalProcessingException if the filter fails.
     * @throws WrongSizeException if a matrix has an invalid size.
     */
    @Test
    void predictAndCorrect_whenRealDataNoMotionFast_writesCsvFile()
            throws IOException, SignalProcessingException, WrongSizeException {

        var f = new File(ACCELERATION_NO_MOTION_FAST);
        final var data = AccelerationFileLoader.load(f);

        // using a Kalman filter we take noisy measures of acceleration in 3D.
        // Using acceleration samples we want to obtain the state of speed and
        // position in 3D
        final var kalman = new KalmanFilter(9, 3);

        var rawSpeedX = 0.0;
        var rawSpeedY = 0.0;
        var rawSpeedZ = 0.0;
        var rawPositionX = 0.0;
        var rawPositionY = 0.0;
        var rawPositionZ = 0.0;
        double rawAccelerationX;
        double rawAccelerationY;
        double rawAccelerationZ;
        double predictedPositionX;
        double predictedPositionY;
        double predictedPositionZ;
        double predictedSpeedX;
        double predictedSpeedY;
        double predictedSpeedZ;
        double predictedAccelerationX;
        double predictedAccelerationY;
        double predictedAccelerationZ;
        double correctedPositionX;
        double correctedPositionY;
        double correctedPositionZ;
        double correctedSpeedX;
        double correctedSpeedY;
        double correctedSpeedZ;
        double correctedAccelerationX;
        double correctedAccelerationY;
        double correctedAccelerationZ;

        // setup Kalman filter
        // [positionX, speedX, accelerationX, positionY, speedY, accelerationY, positionZ, speedZ, accelerationZ]
        Matrix predictedState;
        // [positionX, speedX, accelerationX, positionY, speedY, accelerationY, positionZ, speedZ, accelerationZ]
        Matrix correctedState;

        // measurement (accelerationX, accelerationY, accelerationZ)
        final var measurement = new Matrix(3, 1);

        final var transitionMatrix = new Matrix(9, 9);
        updateTransitionMatrix(1.0, transitionMatrix);
        kalman.setTransitionMatrix(transitionMatrix);

        final var processNoiseStd = Math.sqrt(1e-6);
        final var processNoiseVariance = processNoiseStd * processNoiseStd;

        final var block = new Matrix(3, 3);
        final var processNoiseCov = new Matrix(9, 9);
        updateProcessNoiseCov(processNoiseVariance, 1.0, block, processNoiseCov);
        kalman.setProcessNoiseCov(processNoiseCov);

        // noise covariance matrix is obtained by sampling data when system state
        // is held constant (no motion). Ideally noise should be statistically
        // independent (i.e. a diagonal noise matrix)
        final var measurementNoiseCov = noiseCovarianceMatrix(data);
        kalman.setMeasurementNoiseCov(measurementNoiseCov);

        // measurement matrix relates system state to measured data. This matrix
        // for the acceleration case is constant and has the following form:
        // H = [0, 0, 1, 0, 0, 0, 0, 0, 0]
        //     [0, 0, 0, 0, 0, 1, 0, 0, 0]
        //     [0, 0, 0, 0, 0, 0, 0, 0, 1]
        final var measurementMatrix = new Matrix(3, 9);
        // column order
        measurementMatrix.setSubmatrix(0, 0, 2, LAST_STATE_INDEX, new double[]
                {
                        0.0, 0.0, 0.0,
                        0.0, 0.0, 0.0,
                        1.0, 0.0, 0.0,
                        0.0, 0.0, 0.0,
                        0.0, 0.0, 0.0,
                        0.0, 1.0, 0.0,
                        0.0, 0.0, 0.0,
                        0.0, 0.0, 0.0,
                        0.0, 0.0, 1.0
                }, true);
        kalman.setMeasurementMatrix(measurementMatrix);

        f = new File(CSV_FILE_NO_MOTION_FAST);
        final var stream = new PrintStream(f);

        stream.println("time;truePositionX;trueSpeedX;trueAccelerationX;" +
                "predictedPositionX;predictedSpeedX;predictedAccelerationX;" +
                "correctedPositionX;correctedSpeedX;correctedAccelerationX;" +
                "rawPositionX;rawSpeedX;rawAccelerationX;" +
                "truePositionY;trueSpeedY;trueAccelerationY;" +
                "predictedPositionY;predictedSpeedY;predictedAccelerationY;" +
                "correctedPositionY;correctedSpeedY;correctedAccelerationY;" +
                "rawPositionY;rawSpeedY;rawAccelerationY;" +
                "truePositionZ;trueSpeedZ;trueAccelerationZ;" +
                "predictedPositionZ;predictedSpeedZ;predictedAccelerationZ;" +
                "correctedPositionZ;correctedSpeedZ;correctedAccelerationZ;" +
                "rawPositionZ;rawSpeedZ;rawAccelerationZ;");

        var deltaTime = FAST_DELTA_TIME;
        long prevTimestampNanos;
        var timestampNanos = 0L;
        var time = 0.0;
        for (var i = 0; i < data.numSamples; i++) {
            prevTimestampNanos = timestampNanos;
            timestampNanos = data.timestamp[i];
            if (i > 0) {
                deltaTime = (timestampNanos - prevTimestampNanos) * 1e-9;
                time += deltaTime;
            }

            rawAccelerationX = data.accelerationX[i];
            rawAccelerationY = data.accelerationY[i];
            rawAccelerationZ = data.accelerationZ[i];
            rawSpeedX += rawAccelerationX;
            rawSpeedY += rawAccelerationY;
            rawSpeedZ += rawAccelerationZ;
            rawPositionX += rawSpeedX;
            rawPositionY += rawSpeedY;
            rawPositionZ += rawSpeedZ;

            updateTransitionMatrix(deltaTime, transitionMatrix);
            kalman.setTransitionMatrix(transitionMatrix);

            updateProcessNoiseCov(processNoiseVariance, deltaTime, block, processNoiseCov);
            kalman.setProcessNoiseCov(processNoiseCov);

            predictedState = kalman.predict();

            predictedPositionX = predictedState.getElementAtIndex(0);
            predictedSpeedX = predictedState.getElementAtIndex(1);
            predictedAccelerationX = predictedState.getElementAtIndex(2);

            predictedPositionY = predictedState.getElementAtIndex(3);
            predictedSpeedY = predictedState.getElementAtIndex(4);
            predictedAccelerationY = predictedState.getElementAtIndex(5);

            predictedPositionZ = predictedState.getElementAtIndex(6);
            predictedSpeedZ = predictedState.getElementAtIndex(7);
            predictedAccelerationZ = predictedState.getElementAtIndex(8);

            // correct system using new acceleration measures
            measurement.setElementAtIndex(0, rawAccelerationX);
            measurement.setElementAtIndex(1, rawAccelerationY);
            measurement.setElementAtIndex(2, rawAccelerationZ);

            // correct
            correctedState = kalman.correct(measurement);

            correctedPositionX = correctedState.getElementAtIndex(0);
            correctedSpeedX = correctedState.getElementAtIndex(1);
            correctedAccelerationX = correctedState.getElementAtIndex(2);

            correctedPositionY = correctedState.getElementAtIndex(3);
            correctedSpeedY = correctedState.getElementAtIndex(4);
            correctedAccelerationY = correctedState.getElementAtIndex(5);

            correctedPositionZ = correctedState.getElementAtIndex(6);
            correctedSpeedZ = correctedState.getElementAtIndex(7);
            correctedAccelerationZ = correctedState.getElementAtIndex(8);

            stream.println(time + ";;;;" +
                    predictedPositionX + ";" + predictedSpeedX + ";" + predictedAccelerationX + ";" +
                    correctedPositionX + ";" + correctedSpeedX + ";" + correctedAccelerationX + ";" +
                    rawPositionX + ";" + rawSpeedX + ";" + rawAccelerationX + ";" +
                    ";;;" +
                    predictedPositionY + ";" + predictedSpeedY + ";" + predictedAccelerationY + ";" +
                    correctedPositionY + ";" + correctedSpeedY + ";" + correctedAccelerationY + ";" +
                    rawPositionY + ";" + rawSpeedY + ";" + rawAccelerationY + ";" +
                    ";;;" +
                    predictedPositionZ + ";" + predictedSpeedZ + ";" + predictedAccelerationZ + ";" +
                    correctedPositionZ + ";" + correctedSpeedZ + ";" + correctedAccelerationZ + ";" +
                    rawPositionZ + ";" + rawSpeedZ + ";" + rawAccelerationZ);
        }

        stream.close();

        assertTrue(f.exists());
    }

    /**
     * Runs the filter over fast sampled real accelerometer data with motion and writes the results to a CSV file.
     *
     * @throws IOException if the acceleration data cannot be loaded.
     * @throws SignalProcessingException if the filter fails.
     * @throws WrongSizeException if a matrix has an invalid size.
     */
    @Test
    void predictAndCorrect_whenRealDataMotionFast_writesCsvFile()
            throws IOException, SignalProcessingException, WrongSizeException {

        var f = new File(ACCELERATION_NO_MOTION_FAST);
        final var dataNoMotion = AccelerationFileLoader.load(f);

        f = new File(ACCELERATION_MOTION_FAST);
        final var data = AccelerationFileLoader.load(f);

        // using a Kalman filter we take noisy measures of acceleration in 3D.
        // Using acceleration samples we want to obtain the state of speed and
        // position in 3D
        final var kalman = new KalmanFilter(9, 3);

        var rawSpeedX = 0.0;
        var rawSpeedY = 0.0;
        var rawSpeedZ = 0.0;
        var rawPositionX = 0.0;
        var rawPositionY = 0.0;
        var rawPositionZ = 0.0;
        double rawAccelerationX;
        double rawAccelerationY;
        double rawAccelerationZ;
        double predictedPositionX;
        double predictedPositionY;
        double predictedPositionZ;
        double predictedSpeedX;
        double predictedSpeedY;
        double predictedSpeedZ;
        double predictedAccelerationX;
        double predictedAccelerationY;
        double predictedAccelerationZ;
        double correctedPositionX;
        double correctedPositionY;
        double correctedPositionZ;
        double correctedSpeedX;
        double correctedSpeedY;
        double correctedSpeedZ;
        double correctedAccelerationX;
        double correctedAccelerationY;
        double correctedAccelerationZ;

        // setup Kalman filter
        // [positionX, speedX, accelerationX, positionY, speedY, accelerationY, positionZ, speedZ, accelerationZ]
        Matrix predictedState;
        // [positionX, speedX, accelerationX, positionY, speedY, accelerationY, positionZ, speedZ, accelerationZ]
        Matrix correctedState;

        // measurement (accelerationX, accelerationY, accelerationZ)
        final var measurement = new Matrix(3, 1);

        final var transitionMatrix = new Matrix(9, 9);
        updateTransitionMatrix(1.0, transitionMatrix);
        kalman.setTransitionMatrix(transitionMatrix);

        final var processNoiseStd = Math.sqrt(1e-6);
        final var processNoiseVariance = processNoiseStd * processNoiseStd;

        final var block = new Matrix(3, 3);
        final var processNoiseCov = new Matrix(9, 9);
        updateProcessNoiseCov(processNoiseVariance, 1.0, block, processNoiseCov);
        kalman.setProcessNoiseCov(processNoiseCov);

        // noise covariance matrix is obtained by sampling data when system state
        // is held constant (no motion). Ideally noise should be statistically
        // independent (i.e. a diagonal noise matrix)
        final var measurementNoiseCov = noiseCovarianceMatrix(dataNoMotion);
        kalman.setMeasurementNoiseCov(measurementNoiseCov);

        // measurement matrix relates system state to measured data. This matrix
        // for the acceleration case is constant and has the following form:
        // H = [0, 0, 1, 0, 0, 0, 0, 0, 0]
        //     [0, 0, 0, 0, 0, 1, 0, 0, 0]
        //     [0, 0, 0, 0, 0, 0, 0, 0, 1]
        final var measurementMatrix = new Matrix(3, 9);
        // column order
        measurementMatrix.setSubmatrix(0, 0, 2, LAST_STATE_INDEX, new double[]
                {
                        0.0, 0.0, 0.0,
                        0.0, 0.0, 0.0,
                        1.0, 0.0, 0.0,
                        0.0, 0.0, 0.0,
                        0.0, 0.0, 0.0,
                        0.0, 1.0, 0.0,
                        0.0, 0.0, 0.0,
                        0.0, 0.0, 0.0,
                        0.0, 0.0, 1.0
                }, true);
        kalman.setMeasurementMatrix(measurementMatrix);

        f = new File(CSV_FILE_MOTION_FAST);
        final var stream = new PrintStream(f);

        stream.println("time;truePositionX;trueSpeedX;trueAccelerationX;" +
                "predictedPositionX;predictedSpeedX;predictedAccelerationX;" +
                "correctedPositionX;correctedSpeedX;correctedAccelerationX;" +
                "rawPositionX;rawSpeedX;rawAccelerationX;" +
                "truePositionY;trueSpeedY;trueAccelerationY;" +
                "predictedPositionY;predictedSpeedY;predictedAccelerationY;" +
                "correctedPositionY;correctedSpeedY;correctedAccelerationY;" +
                "rawPositionY;rawSpeedY;rawAccelerationY;" +
                "truePositionZ;trueSpeedZ;trueAccelerationZ;" +
                "predictedPositionZ;predictedSpeedZ;predictedAccelerationZ;" +
                "correctedPositionZ;correctedSpeedZ;correctedAccelerationZ;" +
                "rawPositionZ;rawSpeedZ;rawAccelerationZ;");

        var deltaTime = FAST_DELTA_TIME;
        long prevTimestampNanos;
        var timestampNanos = 0L;
        var time = 0.0;
        for (var i = 0; i < data.numSamples; i++) {
            prevTimestampNanos = timestampNanos;
            timestampNanos = data.timestamp[i];
            if (i > 0) {
                deltaTime = (timestampNanos - prevTimestampNanos) * 1e-9;
                time += deltaTime;
            }

            rawAccelerationX = data.accelerationX[i];
            rawAccelerationY = data.accelerationY[i];
            rawAccelerationZ = data.accelerationZ[i];
            rawSpeedX += rawAccelerationX;
            rawSpeedY += rawAccelerationY;
            rawSpeedZ += rawAccelerationZ;
            rawPositionX += rawSpeedX;
            rawPositionY += rawSpeedY;
            rawPositionZ += rawSpeedZ;

            updateTransitionMatrix(deltaTime, transitionMatrix);
            kalman.setTransitionMatrix(transitionMatrix);

            updateProcessNoiseCov(processNoiseVariance, deltaTime, block, processNoiseCov);
            kalman.setProcessNoiseCov(processNoiseCov);

            predictedState = kalman.predict();

            predictedPositionX = predictedState.getElementAtIndex(0);
            predictedSpeedX = predictedState.getElementAtIndex(1);
            predictedAccelerationX = predictedState.getElementAtIndex(2);

            predictedPositionY = predictedState.getElementAtIndex(3);
            predictedSpeedY = predictedState.getElementAtIndex(4);
            predictedAccelerationY = predictedState.getElementAtIndex(5);

            predictedPositionZ = predictedState.getElementAtIndex(6);
            predictedSpeedZ = predictedState.getElementAtIndex(7);
            predictedAccelerationZ = predictedState.getElementAtIndex(8);

            // correct system using new acceleration measures
            measurement.setElementAtIndex(0, rawAccelerationX);
            measurement.setElementAtIndex(1, rawAccelerationY);
            measurement.setElementAtIndex(2, rawAccelerationZ);

            // correct
            correctedState = kalman.correct(measurement);

            correctedPositionX = correctedState.getElementAtIndex(0);
            correctedSpeedX = correctedState.getElementAtIndex(1);
            correctedAccelerationX = correctedState.getElementAtIndex(2);

            correctedPositionY = correctedState.getElementAtIndex(3);
            correctedSpeedY = correctedState.getElementAtIndex(4);
            correctedAccelerationY = correctedState.getElementAtIndex(5);

            correctedPositionZ = correctedState.getElementAtIndex(6);
            correctedSpeedZ = correctedState.getElementAtIndex(7);
            correctedAccelerationZ = correctedState.getElementAtIndex(8);

            stream.println(time + ";;;;" +
                    predictedPositionX + ";" + predictedSpeedX + ";" + predictedAccelerationX + ";" +
                    correctedPositionX + ";" + correctedSpeedX + ";" + correctedAccelerationX + ";" +
                    rawPositionX + ";" + rawSpeedX + ";" + rawAccelerationX + ";" +
                    ";;;" +
                    predictedPositionY + ";" + predictedSpeedY + ";" + predictedAccelerationY + ";" +
                    correctedPositionY + ";" + correctedSpeedY + ";" + correctedAccelerationY + ";" +
                    rawPositionY + ";" + rawSpeedY + ";" + rawAccelerationY + ";" +
                    ";;;" +
                    predictedPositionZ + ";" + predictedSpeedZ + ";" + predictedAccelerationZ + ";" +
                    correctedPositionZ + ";" + correctedSpeedZ + ";" + correctedAccelerationZ + ";" +
                    rawPositionZ + ";" + rawSpeedZ + ";" + rawAccelerationZ);
        }

        stream.close();

        assertTrue(f.exists());
    }

    /**
     * Checks that consecutive predictions without correction advance the state and the error covariance, using values
     * computed by hand.
     *
     * @throws SignalProcessingException if the filter fails.
     * @throws WrongSizeException if a matrix has an invalid size.
     */
    @Test
    void predict_whenCalledRepeatedlyWithoutCorrect_advancesStateAndErrorCovariance()
            throws SignalProcessingException, WrongSizeException {
        final var kalman = new KalmanFilter(2, 1);
        kalman.setTransitionMatrix(newMatrix(2, 2, new double[]{1.0, 0.0, 1.0, 1.0}));
        kalman.setStatePost(newMatrix(2, 1, new double[]{1.0, 2.0}));
        kalman.setProcessNoiseCov(Matrix.identity(2, 2));

        // column order, covariance matrices are symmetric
        final var expectedStates = new double[][]{{3.0, 2.0}, {5.0, 2.0}, {7.0, 2.0}};
        final var expectedCovariances = new double[][]{
                {3.0, 1.0, 1.0, 2.0},
                {8.0, 3.0, 3.0, 3.0},
                {18.0, 6.0, 6.0, 4.0}
        };

        for (var i = 0; i < expectedStates.length; i++) {
            final var state = kalman.predict();

            assertArrayEquals(expectedStates[i], state.getBuffer(), ABSOLUTE_ERROR);
            assertArrayEquals(expectedStates[i], kalman.getStatePre().getBuffer(), ABSOLUTE_ERROR);
            assertArrayEquals(expectedCovariances[i], kalman.getErrorCovPre().getBuffer(), ABSOLUTE_ERROR);
        }
    }

    /**
     * Checks that consecutive predictions with a control vector apply the control at each step.
     *
     * @throws SignalProcessingException if the filter fails.
     * @throws WrongSizeException if a matrix has an invalid size.
     */
    @Test
    void predict_whenControlAndCalledRepeatedly_appliesControlAtEachStep()
            throws SignalProcessingException, WrongSizeException {
        final var kalman = new KalmanFilter(1, 1, 1);
        kalman.setControlMatrix(newMatrix(1, 1, new double[]{2.0}));
        kalman.setStatePost(newMatrix(1, 1, new double[]{1.0}));
        final var control = newMatrix(1, 1, new double[]{3.0});

        assertArrayEquals(new double[]{7.0}, kalman.predict(control).getBuffer(), ABSOLUTE_ERROR);
        assertArrayEquals(new double[]{13.0}, kalman.predict(control).getBuffer(), ABSOLUTE_ERROR);
    }

    /**
     * Checks that a prediction is copied into the a posteriori state and error covariance, without sharing the
     * matrices.
     *
     * @throws SignalProcessingException if the filter fails.
     * @throws WrongSizeException if a matrix has an invalid size.
     */
    @Test
    void predict_whenNotCorrected_copiesPredictionIntoPosterioriValues()
            throws SignalProcessingException, WrongSizeException {
        final var kalman = new KalmanFilter(2, 1);
        kalman.setTransitionMatrix(newMatrix(2, 2, new double[]{1.0, 0.0, 1.0, 1.0}));
        kalman.setStatePost(newMatrix(2, 1, new double[]{1.0, 2.0}));

        kalman.predict();

        assertNotSame(kalman.getStatePre(), kalman.getStatePost());
        assertArrayEquals(kalman.getStatePre().getBuffer(), kalman.getStatePost().getBuffer(), ABSOLUTE_ERROR);
        assertNotSame(kalman.getErrorCovPre(), kalman.getErrorCovPost());
        assertArrayEquals(kalman.getErrorCovPre().getBuffer(), kalman.getErrorCovPost().getBuffer(), ABSOLUTE_ERROR);
    }

    /**
     * Checks that a prediction made after a correction starts from the corrected state and error covariance.
     *
     * @throws SignalProcessingException if the filter fails.
     * @throws WrongSizeException if a matrix has an invalid size.
     */
    @Test
    void predict_whenCalledAfterCorrect_startsFromCorrectedState()
            throws SignalProcessingException, WrongSizeException {
        final var kalman = new KalmanFilter(1, 1);
        kalman.setProcessNoiseCov(newMatrix(1, 1, new double[]{1.0}));
        kalman.setMeasurementNoiseCov(newMatrix(1, 1, new double[]{2.0}));

        kalman.predict();
        assertArrayEquals(new double[]{2.0}, kalman.getErrorCovPre().getBuffer(), ABSOLUTE_ERROR);

        kalman.correct(newMatrix(1, 1, new double[]{4.0}));
        assertArrayEquals(new double[]{0.5}, kalman.getGain().getBuffer(), ABSOLUTE_ERROR);
        assertArrayEquals(new double[]{2.0}, kalman.getStatePost().getBuffer(), ABSOLUTE_ERROR);
        assertArrayEquals(new double[]{1.0}, kalman.getErrorCovPost().getBuffer(), ABSOLUTE_ERROR);

        assertArrayEquals(new double[]{2.0}, kalman.predict().getBuffer(), ABSOLUTE_ERROR);
        assertArrayEquals(new double[]{2.0}, kalman.getErrorCovPre().getBuffer(), ABSOLUTE_ERROR);
    }

    /**
     * Checks that the filter converges to the true position and speed when some measurements of a constant speed
     * series are missing.
     *
     * @throws SignalProcessingException if the filter fails.
     * @throws WrongSizeException if a matrix has an invalid size.
     */
    @Test
    void predictAndCorrect_whenSomeMeasurementsAreMissing_convergesToTrueState()
            throws SignalProcessingException, WrongSizeException {
        final var rand = new Random(SEED);

        // state is [position, speed], sampled every unit of time, and only the position is measured
        final var kalman = new KalmanFilter(2, 1);
        kalman.setTransitionMatrix(newMatrix(2, 2, new double[]{1.0, 0.0, 1.0, 1.0}));
        kalman.setMeasurementNoiseCov(newMatrix(1, 1, new double[]{POSITION_NOISE_STD * POSITION_NOISE_STD}));

        final var measurement = new Matrix(1, 1);
        var numSkipped = 0;
        for (var i = 1; i <= N_SAMPLES; i++) {
            kalman.predict();

            if (rand.nextDouble() <= SAMPLE_KEEP_PROBABILITY) {
                final var noise = POSITION_NOISE_STD * rand.nextGaussian();
                measurement.setElementAtIndex(0, INITIAL_POSITION + SPEED * i + noise);
                kalman.correct(measurement);
            } else {
                numSkipped++;
            }
        }

        assertTrue(numSkipped > 0);
        final var state = kalman.getStatePost();
        assertEquals(INITIAL_POSITION + SPEED * N_SAMPLES, state.getElementAtIndex(0), POSITION_TOLERANCE);
        assertEquals(SPEED, state.getElementAtIndex(1), SPEED_TOLERANCE);
    }

    /**
     * Checks the default State pre size.
     *
     * @throws SignalProcessingException if the filter cannot be created.
     */
    @Test
    void getStatePre_whenDefault_returnsMatrixWithExpectedSize() throws SignalProcessingException {
        final var filter = new KalmanFilter(DYNAMIC_PARAMETERS, MEASURE_PARAMETERS);

        final var statePre = filter.getStatePre();

        assertEquals(DYNAMIC_PARAMETERS, statePre.getRows());
        assertEquals(1, statePre.getColumns());
    }

    /**
     * Checks that the State pre can be set.
     *
     * @throws SignalProcessingException if the filter cannot be created.
     * @throws WrongSizeException if a matrix cannot be created.
     */
    @Test
    void setStatePre_whenValidValue_updatesValue() throws SignalProcessingException, WrongSizeException {
        final var filter = new KalmanFilter(DYNAMIC_PARAMETERS, MEASURE_PARAMETERS);

        final var statePre2 = new Matrix(6, 1);
        filter.setStatePre(statePre2);

        assertSame(statePre2, filter.getStatePre());
    }

    /**
     * Checks that a State pre with wrong number of rows is rejected.
     *
     * @throws SignalProcessingException if the filter cannot be created.
     * @throws WrongSizeException if a matrix cannot be created.
     */
    @Test
    void setStatePre_whenWrongRows_throwsIllegalArgumentException()
            throws SignalProcessingException, WrongSizeException {
        final var filter = new KalmanFilter(DYNAMIC_PARAMETERS, MEASURE_PARAMETERS);

        final var wrongStatePre = new Matrix(5, 1);
        assertThrows(IllegalArgumentException.class, () -> filter.setStatePre(wrongStatePre));
    }

    /**
     * Checks that a State pre with wrong number of columns is rejected.
     *
     * @throws SignalProcessingException if the filter cannot be created.
     * @throws WrongSizeException if a matrix cannot be created.
     */
    @Test
    void setStatePre_whenWrongColumns_throwsIllegalArgumentException()
            throws SignalProcessingException, WrongSizeException {
        final var filter = new KalmanFilter(DYNAMIC_PARAMETERS, MEASURE_PARAMETERS);

        final var wrongStatePre = new Matrix(6, 2);
        assertThrows(IllegalArgumentException.class, () -> filter.setStatePre(wrongStatePre));
    }

    /**
     * Checks the default State post size.
     *
     * @throws SignalProcessingException if the filter cannot be created.
     */
    @Test
    void getStatePost_whenDefault_returnsMatrixWithExpectedSize() throws SignalProcessingException {
        final var filter = new KalmanFilter(DYNAMIC_PARAMETERS, MEASURE_PARAMETERS);

        final var statePost = filter.getStatePost();

        assertEquals(DYNAMIC_PARAMETERS, statePost.getRows());
        assertEquals(1, statePost.getColumns());
    }

    /**
     * Checks that the State post can be set.
     *
     * @throws SignalProcessingException if the filter cannot be created.
     * @throws WrongSizeException if a matrix cannot be created.
     */
    @Test
    void setStatePost_whenValidValue_updatesValue() throws SignalProcessingException, WrongSizeException {
        final var filter = new KalmanFilter(DYNAMIC_PARAMETERS, MEASURE_PARAMETERS);

        final var statePost2 = new Matrix(6, 1);
        filter.setStatePost(statePost2);

        assertSame(statePost2, filter.getStatePost());
    }

    /**
     * Checks that a State post with wrong number of rows is rejected.
     *
     * @throws SignalProcessingException if the filter cannot be created.
     * @throws WrongSizeException if a matrix cannot be created.
     */
    @Test
    void setStatePost_whenWrongRows_throwsIllegalArgumentException()
            throws SignalProcessingException, WrongSizeException {
        final var filter = new KalmanFilter(DYNAMIC_PARAMETERS, MEASURE_PARAMETERS);

        final var wrongStatePost = new Matrix(5, 1);
        assertThrows(IllegalArgumentException.class, () -> filter.setStatePost(wrongStatePost));
    }

    /**
     * Checks that a State post with wrong number of columns is rejected.
     *
     * @throws SignalProcessingException if the filter cannot be created.
     * @throws WrongSizeException if a matrix cannot be created.
     */
    @Test
    void setStatePost_whenWrongColumns_throwsIllegalArgumentException()
            throws SignalProcessingException, WrongSizeException {
        final var filter = new KalmanFilter(DYNAMIC_PARAMETERS, MEASURE_PARAMETERS);

        final var wrongStatePost = new Matrix(6, 2);
        assertThrows(IllegalArgumentException.class, () -> filter.setStatePost(wrongStatePost));
    }

    /**
     * Checks the default Transition matrix size.
     *
     * @throws SignalProcessingException if the filter cannot be created.
     */
    @Test
    void getTransitionMatrix_whenDefault_returnsMatrixWithExpectedSize() throws SignalProcessingException {
        final var filter = new KalmanFilter(DYNAMIC_PARAMETERS, MEASURE_PARAMETERS);

        final var transitionMatrix = filter.getTransitionMatrix();

        assertEquals(DYNAMIC_PARAMETERS, transitionMatrix.getRows());
        assertEquals(DYNAMIC_PARAMETERS, transitionMatrix.getColumns());
    }

    /**
     * Checks that the Transition matrix can be set.
     *
     * @throws SignalProcessingException if the filter cannot be created.
     * @throws WrongSizeException if a matrix cannot be created.
     */
    @Test
    void setTransitionMatrix_whenValidValue_updatesValue() throws SignalProcessingException, WrongSizeException {
        final var filter = new KalmanFilter(DYNAMIC_PARAMETERS, MEASURE_PARAMETERS);

        final var transitionMatrix2 = new Matrix(6, 6);
        filter.setTransitionMatrix(transitionMatrix2);

        assertSame(transitionMatrix2, filter.getTransitionMatrix());
    }

    /**
     * Checks that a Transition matrix with wrong number of rows is rejected.
     *
     * @throws SignalProcessingException if the filter cannot be created.
     * @throws WrongSizeException if a matrix cannot be created.
     */
    @Test
    void setTransitionMatrix_whenWrongRows_throwsIllegalArgumentException()
            throws SignalProcessingException, WrongSizeException {
        final var filter = new KalmanFilter(DYNAMIC_PARAMETERS, MEASURE_PARAMETERS);

        final var wrongTransitionMatrix = new Matrix(5, 6);
        assertThrows(IllegalArgumentException.class, () -> filter.setTransitionMatrix(wrongTransitionMatrix));
    }

    /**
     * Checks that a Transition matrix with wrong number of columns is rejected.
     *
     * @throws SignalProcessingException if the filter cannot be created.
     * @throws WrongSizeException if a matrix cannot be created.
     */
    @Test
    void setTransitionMatrix_whenWrongColumns_throwsIllegalArgumentException()
            throws SignalProcessingException, WrongSizeException {
        final var filter = new KalmanFilter(DYNAMIC_PARAMETERS, MEASURE_PARAMETERS);

        final var wrongTransitionMatrix = new Matrix(6, 5);
        assertThrows(IllegalArgumentException.class, () -> filter.setTransitionMatrix(wrongTransitionMatrix));
    }

    /**
     * Checks the default Control matrix size.
     *
     * @throws SignalProcessingException if the filter cannot be created.
     */
    @Test
    void getControlMatrix_whenDefault_returnsMatrixWithExpectedSize() throws SignalProcessingException {
        final var filter = new KalmanFilter(DYNAMIC_PARAMETERS, MEASURE_PARAMETERS, CONTROL_PARAMETERS);

        final var controlMatrix = filter.getControlMatrix();

        assertEquals(DYNAMIC_PARAMETERS, controlMatrix.getRows());
        assertEquals(1, controlMatrix.getColumns());
    }

    /**
     * Checks that the Control matrix can be set.
     *
     * @throws SignalProcessingException if the filter cannot be created.
     * @throws WrongSizeException if a matrix cannot be created.
     */
    @Test
    void setControlMatrix_whenValidValue_updatesValue() throws SignalProcessingException, WrongSizeException {
        final var filter = new KalmanFilter(DYNAMIC_PARAMETERS, MEASURE_PARAMETERS, CONTROL_PARAMETERS);

        final var controlMatrix2 = new Matrix(6, 1);
        filter.setControlMatrix(controlMatrix2);

        assertSame(controlMatrix2, filter.getControlMatrix());
    }

    /**
     * Checks that a Control matrix with wrong number of rows is rejected.
     *
     * @throws SignalProcessingException if the filter cannot be created.
     * @throws WrongSizeException if a matrix cannot be created.
     */
    @Test
    void setControlMatrix_whenWrongRows_throwsIllegalArgumentException()
            throws SignalProcessingException, WrongSizeException {
        final var filter = new KalmanFilter(DYNAMIC_PARAMETERS, MEASURE_PARAMETERS, CONTROL_PARAMETERS);

        final var wrongControlMatrix = new Matrix(5, 1);
        assertThrows(IllegalArgumentException.class, () -> filter.setControlMatrix(wrongControlMatrix));
    }

    /**
     * Checks that a Control matrix with wrong number of columns is rejected.
     *
     * @throws SignalProcessingException if the filter cannot be created.
     * @throws WrongSizeException if a matrix cannot be created.
     */
    @Test
    void setControlMatrix_whenWrongColumns_throwsIllegalArgumentException()
            throws SignalProcessingException, WrongSizeException {
        final var filter = new KalmanFilter(DYNAMIC_PARAMETERS, MEASURE_PARAMETERS, CONTROL_PARAMETERS);

        final var wrongControlMatrix = new Matrix(6, 2);
        assertThrows(IllegalArgumentException.class, () -> filter.setControlMatrix(wrongControlMatrix));
    }

    /**
     * Checks the default Measurement matrix size.
     *
     * @throws SignalProcessingException if the filter cannot be created.
     */
    @Test
    void getMeasurementMatrix_whenDefault_returnsMatrixWithExpectedSize() throws SignalProcessingException {
        final var filter = new KalmanFilter(DYNAMIC_PARAMETERS, MEASURE_PARAMETERS);

        final var measurementMatrix = filter.getMeasurementMatrix();

        assertEquals(MEASURE_PARAMETERS, measurementMatrix.getRows());
        assertEquals(DYNAMIC_PARAMETERS, measurementMatrix.getColumns());
    }

    /**
     * Checks that the Measurement matrix can be set.
     *
     * @throws SignalProcessingException if the filter cannot be created.
     * @throws WrongSizeException if a matrix cannot be created.
     */
    @Test
    void setMeasurementMatrix_whenValidValue_updatesValue() throws SignalProcessingException, WrongSizeException {
        final var filter = new KalmanFilter(DYNAMIC_PARAMETERS, MEASURE_PARAMETERS);

        final var measurementMatrix2 = new Matrix(9, 6);
        filter.setMeasurementMatrix(measurementMatrix2);

        assertSame(measurementMatrix2, filter.getMeasurementMatrix());
    }

    /**
     * Checks that a Measurement matrix with wrong number of rows is rejected.
     *
     * @throws SignalProcessingException if the filter cannot be created.
     * @throws WrongSizeException if a matrix cannot be created.
     */
    @Test
    void setMeasurementMatrix_whenWrongRows_throwsIllegalArgumentException()
            throws SignalProcessingException, WrongSizeException {
        final var filter = new KalmanFilter(DYNAMIC_PARAMETERS, MEASURE_PARAMETERS);

        final var wrongMeasurementMatrix = new Matrix(8, 6);
        assertThrows(IllegalArgumentException.class, () -> filter.setMeasurementMatrix(wrongMeasurementMatrix));
    }

    /**
     * Checks that a Measurement matrix with wrong number of columns is rejected.
     *
     * @throws SignalProcessingException if the filter cannot be created.
     * @throws WrongSizeException if a matrix cannot be created.
     */
    @Test
    void setMeasurementMatrix_whenWrongColumns_throwsIllegalArgumentException()
            throws SignalProcessingException, WrongSizeException {
        final var filter = new KalmanFilter(DYNAMIC_PARAMETERS, MEASURE_PARAMETERS);

        final var wrongMeasurementMatrix = new Matrix(9, 5);
        assertThrows(IllegalArgumentException.class, () -> filter.setMeasurementMatrix(wrongMeasurementMatrix));
    }

    /**
     * Checks the default Process noise cov size.
     *
     * @throws SignalProcessingException if the filter cannot be created.
     */
    @Test
    void getProcessNoiseCov_whenDefault_returnsMatrixWithExpectedSize() throws SignalProcessingException {
        final var filter = new KalmanFilter(DYNAMIC_PARAMETERS, MEASURE_PARAMETERS);

        final var processNoiseCov = filter.getProcessNoiseCov();

        assertEquals(DYNAMIC_PARAMETERS, processNoiseCov.getRows());
        assertEquals(DYNAMIC_PARAMETERS, processNoiseCov.getColumns());
    }

    /**
     * Checks that the Process noise cov can be set.
     *
     * @throws SignalProcessingException if the filter cannot be created.
     * @throws WrongSizeException if a matrix cannot be created.
     */
    @Test
    void setProcessNoiseCov_whenValidValue_updatesValue() throws SignalProcessingException, WrongSizeException {
        final var filter = new KalmanFilter(DYNAMIC_PARAMETERS, MEASURE_PARAMETERS);

        final var processNoiseCov2 = Matrix.diagonal(new double[]{1, 2, 3, 4, 5, 6});
        filter.setProcessNoiseCov(processNoiseCov2);

        assertSame(processNoiseCov2, filter.getProcessNoiseCov());
    }

    /**
     * Checks that a Process noise cov with wrong number of rows is rejected.
     *
     * @throws SignalProcessingException if the filter cannot be created.
     * @throws WrongSizeException if a matrix cannot be created.
     */
    @Test
    void setProcessNoiseCov_whenWrongRows_throwsIllegalArgumentException()
            throws SignalProcessingException, WrongSizeException {
        final var filter = new KalmanFilter(DYNAMIC_PARAMETERS, MEASURE_PARAMETERS);

        final var wrongProcessNoiseCov = new Matrix(5, 6);
        assertThrows(IllegalArgumentException.class, () -> filter.setProcessNoiseCov(wrongProcessNoiseCov));
    }

    /**
     * Checks that a Process noise cov with wrong number of columns is rejected.
     *
     * @throws SignalProcessingException if the filter cannot be created.
     * @throws WrongSizeException if a matrix cannot be created.
     */
    @Test
    void setProcessNoiseCov_whenWrongColumns_throwsIllegalArgumentException()
            throws SignalProcessingException, WrongSizeException {
        final var filter = new KalmanFilter(DYNAMIC_PARAMETERS, MEASURE_PARAMETERS);

        final var wrongProcessNoiseCov = new Matrix(6, 5);
        assertThrows(IllegalArgumentException.class, () -> filter.setProcessNoiseCov(wrongProcessNoiseCov));
    }

    /**
     * Checks that a Process noise cov with a non symmetric matrix is rejected.
     *
     * @throws SignalProcessingException if the filter cannot be created.
     * @throws WrongSizeException if a matrix cannot be created.
     */
    @Test
    void setProcessNoiseCov_whenNotSymmetric_throwsIllegalArgumentException()
            throws SignalProcessingException, WrongSizeException {
        final var filter = new KalmanFilter(DYNAMIC_PARAMETERS, MEASURE_PARAMETERS);

        final var wrongProcessNoiseCov = Matrix.diagonal(new double[]{1, 2, 3, 4, 5, 6});
        wrongProcessNoiseCov.setElementAt(0, 1, 1.0);
        assertThrows(IllegalArgumentException.class, () -> filter.setProcessNoiseCov(wrongProcessNoiseCov));
    }

    /**
     * Checks the default Measurement noise cov size.
     *
     * @throws SignalProcessingException if the filter cannot be created.
     */
    @Test
    void getMeasurementNoiseCov_whenDefault_returnsMatrixWithExpectedSize() throws SignalProcessingException {
        final var filter = new KalmanFilter(DYNAMIC_PARAMETERS, MEASURE_PARAMETERS);

        final var measurementNoiseCov = filter.getMeasurementNoiseCov();

        assertEquals(MEASURE_PARAMETERS, measurementNoiseCov.getRows());
        assertEquals(MEASURE_PARAMETERS, measurementNoiseCov.getColumns());
    }

    /**
     * Checks that the Measurement noise cov can be set.
     *
     * @throws SignalProcessingException if the filter cannot be created.
     * @throws WrongSizeException if a matrix cannot be created.
     */
    @Test
    void setMeasurementNoiseCov_whenValidValue_updatesValue() throws SignalProcessingException, WrongSizeException {
        final var filter = new KalmanFilter(DYNAMIC_PARAMETERS, MEASURE_PARAMETERS);

        final var measurementNoiseCov2 = Matrix.diagonal(new double[]{1, 2, 3, 4, 5, 6, 7, 8, 9});
        filter.setMeasurementNoiseCov(measurementNoiseCov2);

        assertSame(measurementNoiseCov2, filter.getMeasurementNoiseCov());
    }

    /**
     * Checks that a Measurement noise cov with wrong number of rows is rejected.
     *
     * @throws SignalProcessingException if the filter cannot be created.
     * @throws WrongSizeException if a matrix cannot be created.
     */
    @Test
    void setMeasurementNoiseCov_whenWrongRows_throwsIllegalArgumentException()
            throws SignalProcessingException, WrongSizeException {
        final var filter = new KalmanFilter(DYNAMIC_PARAMETERS, MEASURE_PARAMETERS);

        final var wrongMeasurementNoiseCov = new Matrix(8, 9);
        assertThrows(IllegalArgumentException.class, () -> filter.setMeasurementNoiseCov(wrongMeasurementNoiseCov));
    }

    /**
     * Checks that a Measurement noise cov with wrong number of columns is rejected.
     *
     * @throws SignalProcessingException if the filter cannot be created.
     * @throws WrongSizeException if a matrix cannot be created.
     */
    @Test
    void setMeasurementNoiseCov_whenWrongColumns_throwsIllegalArgumentException()
            throws SignalProcessingException, WrongSizeException {
        final var filter = new KalmanFilter(DYNAMIC_PARAMETERS, MEASURE_PARAMETERS);

        final var wrongMeasurementNoiseCov = new Matrix(9, 8);
        assertThrows(IllegalArgumentException.class, () -> filter.setMeasurementNoiseCov(wrongMeasurementNoiseCov));
    }

    /**
     * Checks that a Measurement noise cov with a non symmetric matrix is rejected.
     *
     * @throws SignalProcessingException if the filter cannot be created.
     * @throws WrongSizeException if a matrix cannot be created.
     */
    @Test
    void setMeasurementNoiseCov_whenNotSymmetric_throwsIllegalArgumentException()
            throws SignalProcessingException, WrongSizeException {
        final var filter = new KalmanFilter(DYNAMIC_PARAMETERS, MEASURE_PARAMETERS);

        final var wrongMeasurementNoiseCov = Matrix.diagonal(new double[]{1, 2, 3, 4, 5, 6, 7, 8, 9});
        wrongMeasurementNoiseCov.setElementAt(0, 1, 1.0);
        assertThrows(IllegalArgumentException.class, () -> filter.setMeasurementNoiseCov(wrongMeasurementNoiseCov));
    }

    /**
     * Checks the default Error cov pre size.
     *
     * @throws SignalProcessingException if the filter cannot be created.
     */
    @Test
    void getErrorCovPre_whenDefault_returnsMatrixWithExpectedSize() throws SignalProcessingException {
        final var filter = new KalmanFilter(DYNAMIC_PARAMETERS, MEASURE_PARAMETERS);

        final var errorCovPre = filter.getErrorCovPre();

        assertEquals(DYNAMIC_PARAMETERS, errorCovPre.getRows());
        assertEquals(DYNAMIC_PARAMETERS, errorCovPre.getColumns());
    }

    /**
     * Checks that the Error cov pre can be set.
     *
     * @throws SignalProcessingException if the filter cannot be created.
     * @throws WrongSizeException if a matrix cannot be created.
     */
    @Test
    void setErrorCovPre_whenValidValue_updatesValue() throws SignalProcessingException, WrongSizeException {
        final var filter = new KalmanFilter(DYNAMIC_PARAMETERS, MEASURE_PARAMETERS);

        final var errorCovPre2 = Matrix.diagonal(new double[]{1, 2, 3, 4, 5, 6});
        filter.setErrorCovPre(errorCovPre2);

        assertSame(errorCovPre2, filter.getErrorCovPre());
    }

    /**
     * Checks that a Error cov pre with wrong number of rows is rejected.
     *
     * @throws SignalProcessingException if the filter cannot be created.
     * @throws WrongSizeException if a matrix cannot be created.
     */
    @Test
    void setErrorCovPre_whenWrongRows_throwsIllegalArgumentException()
            throws SignalProcessingException, WrongSizeException {
        final var filter = new KalmanFilter(DYNAMIC_PARAMETERS, MEASURE_PARAMETERS);

        final var wrongErrorCovPre = new Matrix(5, 6);
        assertThrows(IllegalArgumentException.class, () -> filter.setErrorCovPre(wrongErrorCovPre));
    }

    /**
     * Checks that a Error cov pre with wrong number of columns is rejected.
     *
     * @throws SignalProcessingException if the filter cannot be created.
     * @throws WrongSizeException if a matrix cannot be created.
     */
    @Test
    void setErrorCovPre_whenWrongColumns_throwsIllegalArgumentException()
            throws SignalProcessingException, WrongSizeException {
        final var filter = new KalmanFilter(DYNAMIC_PARAMETERS, MEASURE_PARAMETERS);

        final var wrongErrorCovPre = new Matrix(6, 5);
        assertThrows(IllegalArgumentException.class, () -> filter.setErrorCovPre(wrongErrorCovPre));
    }

    /**
     * Checks that a Error cov pre with a non symmetric matrix is rejected.
     *
     * @throws SignalProcessingException if the filter cannot be created.
     * @throws WrongSizeException if a matrix cannot be created.
     */
    @Test
    void setErrorCovPre_whenNotSymmetric_throwsIllegalArgumentException()
            throws SignalProcessingException, WrongSizeException {
        final var filter = new KalmanFilter(DYNAMIC_PARAMETERS, MEASURE_PARAMETERS);

        final var wrongErrorCovPre = Matrix.diagonal(new double[]{1, 2, 3, 4, 5, 6});
        wrongErrorCovPre.setElementAt(0, 1, 1.0);
        assertThrows(IllegalArgumentException.class, () -> filter.setErrorCovPre(wrongErrorCovPre));
    }

    /**
     * Checks the default Gain size.
     *
     * @throws SignalProcessingException if the filter cannot be created.
     */
    @Test
    void getGain_whenDefault_returnsMatrixWithExpectedSize() throws SignalProcessingException {
        final var filter = new KalmanFilter(DYNAMIC_PARAMETERS, MEASURE_PARAMETERS);

        final var gain = filter.getGain();

        assertEquals(DYNAMIC_PARAMETERS, gain.getRows());
        assertEquals(MEASURE_PARAMETERS, gain.getColumns());
    }

    /**
     * Checks that the Gain can be set.
     *
     * @throws SignalProcessingException if the filter cannot be created.
     * @throws WrongSizeException if a matrix cannot be created.
     */
    @Test
    void setGain_whenValidValue_updatesValue() throws SignalProcessingException, WrongSizeException {
        final var filter = new KalmanFilter(DYNAMIC_PARAMETERS, MEASURE_PARAMETERS);

        final var gain2 = new Matrix(6, 9);
        filter.setGain(gain2);

        assertSame(gain2, filter.getGain());
    }

    /**
     * Checks that a Gain with wrong number of rows is rejected.
     *
     * @throws SignalProcessingException if the filter cannot be created.
     * @throws WrongSizeException if a matrix cannot be created.
     */
    @Test
    void setGain_whenWrongRows_throwsIllegalArgumentException() throws SignalProcessingException, WrongSizeException {
        final var filter = new KalmanFilter(DYNAMIC_PARAMETERS, MEASURE_PARAMETERS);

        final var wrongGain = new Matrix(5, 9);
        assertThrows(IllegalArgumentException.class, () -> filter.setGain(wrongGain));
    }

    /**
     * Checks that a Gain with wrong number of columns is rejected.
     *
     * @throws SignalProcessingException if the filter cannot be created.
     * @throws WrongSizeException if a matrix cannot be created.
     */
    @Test
    void setGain_whenWrongColumns_throwsIllegalArgumentException()
            throws SignalProcessingException, WrongSizeException {
        final var filter = new KalmanFilter(DYNAMIC_PARAMETERS, MEASURE_PARAMETERS);

        final var wrongGain = new Matrix(6, 8);
        assertThrows(IllegalArgumentException.class, () -> filter.setGain(wrongGain));
    }

    /**
     * Checks the default Error cov post size.
     *
     * @throws SignalProcessingException if the filter cannot be created.
     */
    @Test
    void getErrorCovPost_whenDefault_returnsMatrixWithExpectedSize() throws SignalProcessingException {
        final var filter = new KalmanFilter(DYNAMIC_PARAMETERS, MEASURE_PARAMETERS);

        final var errorCovPost = filter.getErrorCovPost();

        assertEquals(DYNAMIC_PARAMETERS, errorCovPost.getRows());
        assertEquals(DYNAMIC_PARAMETERS, errorCovPost.getColumns());
    }

    /**
     * Checks that the Error cov post can be set.
     *
     * @throws SignalProcessingException if the filter cannot be created.
     * @throws WrongSizeException if a matrix cannot be created.
     */
    @Test
    void setErrorCovPost_whenValidValue_updatesValue() throws SignalProcessingException, WrongSizeException {
        final var filter = new KalmanFilter(DYNAMIC_PARAMETERS, MEASURE_PARAMETERS);

        final var errorCovPost2 = Matrix.diagonal(new double[]{1, 2, 3, 4, 5, 6});
        filter.setErrorCovPost(errorCovPost2);

        assertSame(errorCovPost2, filter.getErrorCovPost());
    }

    /**
     * Checks that a Error cov post with wrong number of rows is rejected.
     *
     * @throws SignalProcessingException if the filter cannot be created.
     * @throws WrongSizeException if a matrix cannot be created.
     */
    @Test
    void setErrorCovPost_whenWrongRows_throwsIllegalArgumentException()
            throws SignalProcessingException, WrongSizeException {
        final var filter = new KalmanFilter(DYNAMIC_PARAMETERS, MEASURE_PARAMETERS);

        final var wrongErrorCovPost = new Matrix(5, 6);
        assertThrows(IllegalArgumentException.class, () -> filter.setErrorCovPost(wrongErrorCovPost));
    }

    /**
     * Checks that a Error cov post with wrong number of columns is rejected.
     *
     * @throws SignalProcessingException if the filter cannot be created.
     * @throws WrongSizeException if a matrix cannot be created.
     */
    @Test
    void setErrorCovPost_whenWrongColumns_throwsIllegalArgumentException()
            throws SignalProcessingException, WrongSizeException {
        final var filter = new KalmanFilter(DYNAMIC_PARAMETERS, MEASURE_PARAMETERS);

        final var wrongErrorCovPost = new Matrix(6, 5);
        assertThrows(IllegalArgumentException.class, () -> filter.setErrorCovPost(wrongErrorCovPost));
    }

    /**
     * Checks that a Error cov post with a non symmetric matrix is rejected.
     *
     * @throws SignalProcessingException if the filter cannot be created.
     * @throws WrongSizeException if a matrix cannot be created.
     */
    @Test
    void setErrorCovPost_whenNotSymmetric_throwsIllegalArgumentException()
            throws SignalProcessingException, WrongSizeException {
        final var filter = new KalmanFilter(DYNAMIC_PARAMETERS, MEASURE_PARAMETERS);

        final var wrongErrorCovPost = Matrix.diagonal(new double[]{1, 2, 3, 4, 5, 6});
        wrongErrorCovPost.setElementAt(0, 1, 1.0);
        assertThrows(IllegalArgumentException.class, () -> filter.setErrorCovPost(wrongErrorCovPost));
    }

    /**
     * Checks that the gain and error covariances of a scalar local level model converge to their closed form steady
     * state values with both update formulas.
     *
     * @param josephForm whether the Joseph form is used.
     * @throws SignalProcessingException if the filter fails.
     * @throws WrongSizeException if a matrix has an invalid size.
     */
    @ParameterizedTest
    @ValueSource(booleans = {false, true})
    void predictAndCorrect_whenLocalLevelModel_convergesToSteadyState(final boolean josephForm)
            throws SignalProcessingException, WrongSizeException {
        final var q = LEVEL_PROCESS_VARIANCE;
        final var r = LEVEL_MEASUREMENT_VARIANCE;
        final var expectedErrorCovPre = (q + Math.sqrt(q * q + 4.0 * q * r)) / 2.0;
        final var expectedGain = expectedErrorCovPre / (expectedErrorCovPre + r);
        final var expectedErrorCovPost = expectedErrorCovPre - q;

        final var filter = newLocalLevelFilter(q, r, LEVEL_INITIAL_VARIANCE);
        filter.setJosephFormEnabled(josephForm);

        final var measurement = new Matrix(1, 1);
        for (var i = 0; i < STEADY_STATE_STEPS; i++) {
            filter.predict();
            filter.correct(measurement);
        }

        assertEquals(expectedErrorCovPre, filter.getErrorCovPre().getElementAtIndex(0), ABSOLUTE_ERROR);
        assertEquals(expectedGain, filter.getGain().getElementAtIndex(0), ABSOLUTE_ERROR);
        assertEquals(expectedErrorCovPost, filter.getErrorCovPost().getElementAtIndex(0), ABSOLUTE_ERROR);
    }

    /**
     * Checks the innovation, its covariance and the log-likelihoods of a short series computed by hand.
     *
     * @throws SignalProcessingException if the filter fails.
     * @throws WrongSizeException if a matrix has an invalid size.
     */
    @Test
    void getAccumulatedLogLikelihood_whenShortSeries_matchesValueComputedByHand()
            throws SignalProcessingException, WrongSizeException {
        final var filter = newLocalLevelFilter(SERIES_PROCESS_VARIANCE, SERIES_MEASUREMENT_VARIANCE, 1.0);
        final var measurements = new double[]{4.0, 5.0, 2.5};
        final var innovations = new double[]{4.0, 3.0, -1.0};

        final var measurement = new Matrix(1, 1);
        var expectedSum = 0.0;
        for (var i = 0; i < measurements.length; i++) {
            measurement.setElementAtIndex(0, measurements[i]);
            filter.predict();
            filter.correct(measurement);

            final var expected = -(Math.log(2.0 * Math.PI) + Math.log(SERIES_INNOVATION_VARIANCE)
                    + innovations[i] * innovations[i] / SERIES_INNOVATION_VARIANCE) / 2.0;
            expectedSum += expected;

            assertEquals(innovations[i], filter.getInnovation().getElementAtIndex(0), ABSOLUTE_ERROR);
            assertEquals(SERIES_INNOVATION_VARIANCE, filter.getInnovationCov().getElementAtIndex(0),
                    ABSOLUTE_ERROR);
            assertEquals(expected, filter.getLogLikelihood(), ABSOLUTE_ERROR);
        }

        assertEquals(SERIES_LOG_LIKELIHOOD, filter.getAccumulatedLogLikelihood(), LOG_LIKELIHOOD_ERROR);
        assertEquals(expectedSum, filter.getAccumulatedLogLikelihood(), ABSOLUTE_ERROR);
    }

    /**
     * Checks the innovation, its covariance and the log-likelihood with two measurements computed by hand.
     *
     * @throws SignalProcessingException if the filter fails.
     * @throws WrongSizeException if a matrix has an invalid size.
     */
    @Test
    void getLogLikelihood_whenSeveralMeasurements_matchesValueComputedByHand()
            throws SignalProcessingException, WrongSizeException {
        final var filter = new KalmanFilter(2, 2);
        filter.setErrorCovPre(newMatrix(2, 2, new double[]{3.0, 2.0, 2.0, 2.0}));
        filter.setMeasurementNoiseCov(newMatrix(2, 2, new double[]{1.0, 0.0, 0.0, 1.0}));

        filter.correct(newMatrix(2, 1, new double[]{1.0, 2.0}));

        // |S| = 8 and yt * inv(S) * y = 11/8
        final var determinant = 8.0;
        final var squaredDistance = 11.0 / 8.0;
        final var expected = -(2.0 * Math.log(2.0 * Math.PI) + Math.log(determinant) + squaredDistance) / 2.0;

        assertArrayEquals(new double[]{1.0, 2.0}, filter.getInnovation().getBuffer(), ABSOLUTE_ERROR);
        assertArrayEquals(new double[]{4.0, 2.0, 2.0, 3.0}, filter.getInnovationCov().getBuffer(),
                ABSOLUTE_ERROR);
        assertEquals(expected, filter.getLogLikelihood(), ABSOLUTE_ERROR);
        assertEquals(expected, filter.getAccumulatedLogLikelihood(), ABSOLUTE_ERROR);
    }

    /**
     * Checks that a new filter has a zero innovation, innovation covariance and log-likelihoods.
     *
     * @throws SignalProcessingException if the filter cannot be created.
     */
    @Test
    void getLogLikelihood_whenNoCorrectionDone_returnsZeroValues() throws SignalProcessingException {
        final var filter = new KalmanFilter(DYNAMIC_PARAMETERS, MEASURE_PARAMETERS);

        assertArrayEquals(new double[MEASURE_PARAMETERS], filter.getInnovation().getBuffer());
        assertEquals(1, filter.getInnovation().getColumns());
        assertEquals(MEASURE_PARAMETERS, filter.getInnovationCov().getRows());
        assertEquals(MEASURE_PARAMETERS, filter.getInnovationCov().getColumns());
        assertArrayEquals(new double[MEASURE_PARAMETERS * MEASURE_PARAMETERS],
                filter.getInnovationCov().getBuffer());
        assertEquals(0.0, filter.getLogLikelihood());
        assertEquals(0.0, filter.getAccumulatedLogLikelihood());
    }

    /**
     * Checks that resetting the accumulated log-likelihood keeps the values of the last correction.
     *
     * @throws SignalProcessingException if the filter fails.
     * @throws WrongSizeException if a matrix has an invalid size.
     */
    @Test
    void resetAccumulatedLogLikelihood_whenCorrected_resetsOnlyAccumulatedValue()
            throws SignalProcessingException, WrongSizeException {
        final var filter = newCorrectedFilter();
        final var logLikelihood = filter.getLogLikelihood();

        filter.resetAccumulatedLogLikelihood();

        assertEquals(0.0, filter.getAccumulatedLogLikelihood());
        assertEquals(logLikelihood, filter.getLogLikelihood());
        assertNotEquals(0.0, filter.getInnovation().getElementAtIndex(0));
    }

    /**
     * Checks that predicting without correcting does not change the values of the last correction.
     *
     * @throws SignalProcessingException if the filter fails.
     * @throws WrongSizeException if a matrix has an invalid size.
     */
    @Test
    void predict_whenNoCorrectionFollows_keepsInnovationAndLogLikelihoods()
            throws SignalProcessingException, WrongSizeException {
        final var filter = newCorrectedFilter();
        final var innovation = new Matrix(filter.getInnovation());
        final var innovationCov = new Matrix(filter.getInnovationCov());
        final var logLikelihood = filter.getLogLikelihood();
        final var accumulated = filter.getAccumulatedLogLikelihood();

        filter.predict();

        assertEquals(innovation, filter.getInnovation());
        assertEquals(innovationCov, filter.getInnovationCov());
        assertEquals(logLikelihood, filter.getLogLikelihood());
        assertEquals(accumulated, filter.getAccumulatedLogLikelihood());
    }

    /**
     * Checks that changing the measure parameters resets the last correction with the new sizes, keeping the
     * accumulated log-likelihood, and that later corrections are added to it.
     *
     * @throws SignalProcessingException if the filter fails.
     * @throws WrongSizeException if a matrix has an invalid size.
     */
    @Test
    void setMeasureParameters_whenCorrected_resetsLastValuesAndKeepsAccumulatedLogLikelihood()
            throws SignalProcessingException, WrongSizeException {
        final var filter = newCorrectedFilter();
        final var accumulated = filter.getAccumulatedLogLikelihood();

        filter.setMeasureParameters(2);

        assertEquals(2, filter.getInnovation().getRows());
        assertEquals(2, filter.getInnovationCov().getRows());
        assertEquals(2, filter.getInnovationCov().getColumns());
        assertArrayEquals(new double[2], filter.getInnovation().getBuffer());
        assertEquals(0.0, filter.getLogLikelihood());
        assertEquals(accumulated, filter.getAccumulatedLogLikelihood());

        filter.predict();
        filter.correct(new Matrix(2, 1));

        assertNotEquals(0.0, filter.getLogLikelihood());
        assertEquals(accumulated + filter.getLogLikelihood(), filter.getAccumulatedLogLikelihood(), ABSOLUTE_ERROR);
    }

    /**
     * Checks that an innovation covariance which is not positive definite, although its determinant is positive, gives
     * a log-likelihood that is not a number until the accumulated value is reset.
     *
     * @throws SignalProcessingException if the filter fails.
     * @throws WrongSizeException if a matrix has an invalid size.
     */
    @Test
    void getLogLikelihood_whenInnovationCovarianceNotPositiveDefinite_returnsNaN()
            throws SignalProcessingException, WrongSizeException {
        final var filter = new KalmanFilter(2, 2);
        filter.setErrorCovPre(newMatrix(2, 2,
                new double[]{INDEFINITE_ERROR_VARIANCE, 0.0, 0.0, INDEFINITE_ERROR_VARIANCE}));
        filter.setMeasurementNoiseCov(newMatrix(2, 2, new double[]{1.0, 0.0, 0.0, 1.0}));

        filter.correct(new Matrix(2, 1));

        assertTrue(Double.isNaN(filter.getLogLikelihood()));
        assertTrue(Double.isNaN(filter.getAccumulatedLogLikelihood()));

        filter.predict();
        filter.correct(new Matrix(2, 1));

        assertTrue(Double.isNaN(filter.getAccumulatedLogLikelihood()));

        filter.resetAccumulatedLogLikelihood();

        assertEquals(0.0, filter.getAccumulatedLogLikelihood());
    }

    /**
     * Checks that a failed correction does not change the log-likelihoods.
     *
     * @throws SignalProcessingException if the filter fails.
     * @throws WrongSizeException if a matrix has an invalid size.
     */
    @Test
    void correct_whenWrongMeasurementSize_keepsAccumulatedLogLikelihood()
            throws SignalProcessingException, WrongSizeException {
        final var filter = newCorrectedFilter();
        final var logLikelihood = filter.getLogLikelihood();
        final var accumulated = filter.getAccumulatedLogLikelihood();
        final var wrongMeasurement = new Matrix(2, 1);

        assertThrows(SignalProcessingException.class, () -> filter.correct(wrongMeasurement));

        assertEquals(logLikelihood, filter.getLogLikelihood());
        assertEquals(accumulated, filter.getAccumulatedLogLikelihood());
    }

    /**
     * Checks that the innovation and its covariance are not allocated again on each correction.
     *
     * @throws SignalProcessingException if the filter fails.
     * @throws WrongSizeException if a matrix has an invalid size.
     */
    @Test
    void getInnovation_whenSeveralCorrections_returnsSameInstances()
            throws SignalProcessingException, WrongSizeException {
        final var filter = newCorrectedFilter();
        final var innovation = filter.getInnovation();
        final var innovationCov = filter.getInnovationCov();

        final var measurement = new Matrix(1, 1);
        for (var i = 0; i < TIMES; i++) {
            filter.predict();
            filter.correct(measurement);
        }

        assertSame(innovation, filter.getInnovation());
        assertSame(innovationCov, filter.getInnovationCov());
    }

    /**
     * Checks that the innovation covariance returned by the filter can be used as any of its covariances, with the
     * same results as using a copy of it.
     *
     * @throws SignalProcessingException if the filter fails.
     * @throws WrongSizeException if a matrix has an invalid size.
     */
    @Test
    void correct_whenInnovationCovarianceUsedAsFilterCovariance_matchesUsingCopy()
            throws SignalProcessingException, WrongSizeException {
        final var setters = List.<BiConsumer<KalmanFilter, Matrix>>of(
                KalmanFilter::setMeasurementNoiseCov, KalmanFilter::setProcessNoiseCov,
                KalmanFilter::setErrorCovPre, KalmanFilter::setErrorCovPost);
        final var measurement = newMatrix(1, 1, new double[]{2.0});

        for (final var setter : setters) {
            final var filter = newCorrectedFilter();
            final var expected = newCorrectedFilter();
            setter.accept(filter, filter.getInnovationCov());
            setter.accept(expected, new Matrix(expected.getInnovationCov()));

            for (var i = 0; i < TIMES; i++) {
                // the first correction is done without predicting, so that it uses the provided a priori covariance
                filter.correct(measurement);
                expected.correct(measurement);

                assertEquals(expected.getInnovationCov(), filter.getInnovationCov());
                assertEquals(expected.getMeasurementNoiseCov(), filter.getMeasurementNoiseCov());
                assertEquals(expected.getErrorCovPost(), filter.getErrorCovPost());
                assertEquals(expected.getLogLikelihood(), filter.getLogLikelihood());

                filter.predict();
                expected.predict();
            }
        }
    }

    /**
     * Checks that the standard update keeps a symmetric positive semi-definite covariance after many iterations with
     * a very small measurement noise.
     *
     * @throws SignalProcessingException if the filter fails.
     * @throws WrongSizeException if a matrix has an invalid size.
     */
    @Test
    void predictAndCorrect_whenManyIterationsWithStandardForm_keepsErrorCovarianceSymmetricPositiveSemiDefinite()
            throws SignalProcessingException, WrongSizeException {
        final var filter = newConstantAccelerationFilter(SMALL_MEASUREMENT_VARIANCE);

        final var measurement = new Matrix(1, 1);
        for (var i = 0; i < LONG_RUN_ITERATIONS; i++) {
            filter.predict();
            filter.correct(measurement);
        }

        assertTrue(Utils.isSymmetric(filter.getErrorCovPost(), 0.0));
        assertTrue(Utils.isSymmetricPositiveSemiDefinite(filter.getErrorCovPost()));
    }

    /**
     * Checks that the Joseph form keeps a symmetric positive semi-definite covariance after many iterations with a
     * very small measurement noise.
     *
     * @throws SignalProcessingException if the filter fails.
     * @throws WrongSizeException if a matrix has an invalid size.
     */
    @Test
    void predictAndCorrect_whenManyIterationsWithJosephForm_keepsErrorCovarianceSymmetricPositiveSemiDefinite()
            throws SignalProcessingException, WrongSizeException {
        final var filter = newConstantAccelerationFilter(SMALL_MEASUREMENT_VARIANCE);
        filter.setJosephFormEnabled(true);

        final var measurement = new Matrix(1, 1);
        for (var i = 0; i < LONG_RUN_ITERATIONS; i++) {
            filter.predict();
            filter.correct(measurement);
        }

        assertTrue(Utils.isSymmetric(filter.getErrorCovPost(), 0.0));
        assertTrue(Utils.isSymmetricPositiveSemiDefinite(filter.getErrorCovPost()));
    }

    /**
     * Checks that the Joseph form keeps a valid covariance at every step of an ill-conditioned problem.
     *
     * @throws SignalProcessingException if the filter fails.
     * @throws WrongSizeException if a matrix has an invalid size.
     */
    @Test
    void predictAndCorrect_whenIllConditionedWithJosephForm_keepsEveryErrorCovarianceValid()
            throws SignalProcessingException, WrongSizeException {
        final var filter = newConstantAccelerationFilter(ILL_CONDITIONED_MEASUREMENT_VARIANCE);
        final var errorCov = Matrix.identity(ACCELERATION_STATE_SIZE, ACCELERATION_STATE_SIZE);
        errorCov.multiplyByScalar(ILL_CONDITIONED_INITIAL_VARIANCE);
        filter.setErrorCovPost(errorCov);
        filter.setJosephFormEnabled(true);

        final var measurement = new Matrix(1, 1);
        for (var i = 0; i < ILL_CONDITIONED_ITERATIONS; i++) {
            filter.predict();
            filter.correct(measurement);

            assertTrue(Utils.isSymmetric(filter.getErrorCovPost(), 0.0));
            assertTrue(Utils.isSymmetricPositiveSemiDefinite(filter.getErrorCovPost()));
        }
    }

    /**
     * Checks that the default update gives the same state, gain and covariance as the recursion that does not
     * symmetrize the covariances.
     *
     * @throws SignalProcessingException if the filter fails.
     * @throws AlgebraException if the reference recursion fails.
     */
    @Test
    void predictAndCorrect_whenDefaultMode_matchesPreviousRecursion()
            throws SignalProcessingException, AlgebraException {
        final var filter = newWellConditionedFilter();
        final var a = filter.getTransitionMatrix();
        final var h = filter.getMeasurementMatrix();
        final var q = filter.getProcessNoiseCov();
        final var r = filter.getMeasurementNoiseCov();
        var x = new Matrix(ACCELERATION_STATE_SIZE, 1);
        var p = Matrix.identity(ACCELERATION_STATE_SIZE, ACCELERATION_STATE_SIZE);

        final var random = new Random(SEED);
        final var measurement = new Matrix(1, 1);
        for (var i = 0; i < N_SAMPLES; i++) {
            measurement.setElementAtIndex(0, random.nextGaussian());
            filter.predict();
            filter.correct(measurement);

            final var xPre = a.multiplyAndReturnNew(x);
            final var pPre = a.multiplyAndReturnNew(p).multiplyAndReturnNew(a.transposeAndReturnNew())
                    .addAndReturnNew(q);
            final var hp = h.multiplyAndReturnNew(pPre);
            final var s = hp.multiplyAndReturnNew(h.transposeAndReturnNew()).addAndReturnNew(r);
            final var gain = Utils.solve(s, hp).transposeAndReturnNew();
            final var innovation = measurement.subtractAndReturnNew(h.multiplyAndReturnNew(xPre));
            x = xPre.addAndReturnNew(gain.multiplyAndReturnNew(innovation));
            p = pPre.subtractAndReturnNew(gain.multiplyAndReturnNew(hp));

            assertRelativeEquals(x, filter.getStatePost());
            assertRelativeEquals(gain, filter.getGain());
            assertRelativeEquals(p, filter.getErrorCovPost());
        }
    }

    /**
     * Checks that both update formulas give the same results in a well conditioned problem.
     *
     * @throws SignalProcessingException if the filter fails.
     * @throws WrongSizeException if a matrix has an invalid size.
     */
    @Test
    void predictAndCorrect_whenWellConditioned_givesSameResultsWithBothForms()
            throws SignalProcessingException, WrongSizeException {
        final var standard = newWellConditionedFilter();
        final var joseph = newWellConditionedFilter();
        joseph.setJosephFormEnabled(true);

        final var random = new Random(SEED);
        final var measurement = new Matrix(1, 1);
        for (var i = 0; i < N_SAMPLES; i++) {
            measurement.setElementAtIndex(0, random.nextGaussian());
            standard.predict();
            standard.correct(measurement);
            joseph.predict();
            joseph.correct(measurement);

            assertRelativeEquals(standard.getStatePost(), joseph.getStatePost());
            assertRelativeEquals(standard.getGain(), joseph.getGain());
            assertRelativeEquals(standard.getErrorCovPost(), joseph.getErrorCovPost());
        }

        assertEquals(standard.getAccumulatedLogLikelihood(), joseph.getAccumulatedLogLikelihood(),
                RELATIVE_TOLERANCE * Math.abs(standard.getAccumulatedLogLikelihood()));
    }

    /**
     * Checks that the Joseph form is disabled by default.
     *
     * @throws SignalProcessingException if the filter cannot be created.
     */
    @Test
    void isJosephFormEnabled_whenDefault_returnsFalse() throws SignalProcessingException {
        final var filter = new KalmanFilter(DYNAMIC_PARAMETERS, MEASURE_PARAMETERS);

        assertFalse(filter.isJosephFormEnabled());
    }

    /**
     * Checks that the Joseph form can be enabled.
     *
     * @throws SignalProcessingException if the filter cannot be created.
     */
    @Test
    void setJosephFormEnabled_whenTrue_updatesValue() throws SignalProcessingException {
        final var filter = new KalmanFilter(DYNAMIC_PARAMETERS, MEASURE_PARAMETERS);

        filter.setJosephFormEnabled(true);

        assertTrue(filter.isJosephFormEnabled());
    }

    /**
     * Asserts the sizes of the matrices that do not depend on the control parameters.
     *
     * @param filter filter to be checked.
     */
    private static void assertCommonMatrixSizes(final KalmanFilter filter) {
        assertEquals(DYNAMIC_PARAMETERS, filter.getStatePre().getRows());
        assertEquals(1, filter.getStatePre().getColumns());

        assertEquals(DYNAMIC_PARAMETERS, filter.getStatePost().getRows());
        assertEquals(1, filter.getStatePost().getColumns());

        assertEquals(DYNAMIC_PARAMETERS, filter.getTransitionMatrix().getRows());
        assertEquals(DYNAMIC_PARAMETERS, filter.getTransitionMatrix().getColumns());

        assertEquals(DYNAMIC_PARAMETERS, filter.getProcessNoiseCov().getRows());
        assertEquals(DYNAMIC_PARAMETERS, filter.getProcessNoiseCov().getColumns());

        assertEquals(MEASURE_PARAMETERS, filter.getMeasurementMatrix().getRows());
        assertEquals(DYNAMIC_PARAMETERS, filter.getMeasurementMatrix().getColumns());

        assertEquals(MEASURE_PARAMETERS, filter.getMeasurementNoiseCov().getRows());
        assertEquals(MEASURE_PARAMETERS, filter.getMeasurementNoiseCov().getColumns());

        assertEquals(DYNAMIC_PARAMETERS, filter.getErrorCovPre().getRows());
        assertEquals(DYNAMIC_PARAMETERS, filter.getErrorCovPre().getColumns());

        assertEquals(DYNAMIC_PARAMETERS, filter.getErrorCovPost().getRows());
        assertEquals(DYNAMIC_PARAMETERS, filter.getErrorCovPost().getColumns());

        assertEquals(DYNAMIC_PARAMETERS, filter.getGain().getRows());
        assertEquals(MEASURE_PARAMETERS, filter.getGain().getColumns());
    }

    /**
     * Updates the process noise covariance matrix for the given time interval.
     *
     * @param processNoiseVariance process noise variance.
     * @param deltaTime            time interval between samples expressed in seconds.
     * @param block                3x3 block matrix used as work space.
     * @param result               matrix where the process noise covariance is stored.
     */
    private static void updateProcessNoiseCov(
            final double processNoiseVariance, final double deltaTime, final Matrix block, final Matrix result) {

        // block matrix has the following form:
        // processNoiseVariance * [deltaTime^4/4,   deltaTime^3/2,  deltaTime^2/2]
        //                        [deltaTime^3/2,   deltaTime^2,    deltaTime]
        //                        [deltaTime^2/2,   deltaTime,      1]

        // set elements in column order
        block.setElementAtIndex(0, processNoiseVariance * Math.pow(deltaTime, 4.0) * 0.25,
                true);
        block.setElementAtIndex(1, processNoiseVariance * Math.pow(deltaTime, 3.0) * 0.5,
                true);
        block.setElementAtIndex(2, processNoiseVariance * Math.pow(deltaTime, 2.0) * 0.5,
                true);

        block.setElementAtIndex(3, processNoiseVariance * Math.pow(deltaTime, 3.0) * 0.5,
                true);
        block.setElementAtIndex(4, processNoiseVariance * Math.pow(deltaTime, 2.0), true);
        block.setElementAtIndex(5, processNoiseVariance * deltaTime, true);

        block.setElementAtIndex(6, processNoiseVariance * Math.pow(deltaTime, 2.0) * 0.5,
                true);
        block.setElementAtIndex(7, processNoiseVariance * deltaTime, true);
        block.setElementAtIndex(8, processNoiseVariance);

        // repeat block matrix throughout result matrix (9 times)
        for (var i = 0; i < BLOCK_MATRIX_SIZE; i += BLOCK_SIZE) {
            for (var j = 0; j < BLOCK_MATRIX_SIZE; j += BLOCK_SIZE) {
                result.setSubmatrix(i, j, i + 2, j + 2, block);
            }
        }
    }

    /**
     * Updates the transition matrix for the given time interval.
     *
     * @param deltaTime time interval between samples expressed in seconds.
     * @param result    matrix where the transition matrix is stored.
     */
    private static void updateTransitionMatrix(final double deltaTime, final Matrix result) {
        //transitions for position, speed and acceleration
        //[1,   deltaTime,    deltaTime^2/2,    0,  0,          0,              0,  0,          0]
        //[0,   1,            deltaTime,        0,  0,          0,              0,  0,          0]
        //[0,   0,            1,                0,  0,          0,              0,  0,          0]
        //[0,   0,            0,                1,  deltaTime,  deltaTime^2/2,  0,  0,          0]
        //[0,   0,            0,                0,  1,          deltaTime,      0,  0,          0]
        //[0,   0,            0,                0,  0,          1,              0,  0,          0]
        //[0,   0,            0,                0,  0,          0,              1,  deltaTime,  deltaTime^2/2]
        //[0,   0,            0,                0,  0,          0,              0,  1,          deltaTime]
        //[0,   0,            0,                0,  0,          0,              0,  0,          1]

        // set elements in column order
        result.setElementAtIndex(0, 1.0, true);
        result.setElementAtIndex(1, 0.0, true);
        result.setElementAtIndex(2, 0.0, true);
        result.setElementAtIndex(3, 0.0, true);
        result.setElementAtIndex(4, 0.0, true);
        result.setElementAtIndex(5, 0.0, true);
        result.setElementAtIndex(6, 0.0, true);
        result.setElementAtIndex(7, 0.0, true);
        result.setElementAtIndex(8, 0.0, true);

        result.setElementAtIndex(9, deltaTime, true);
        result.setElementAtIndex(10, 1.0, true);
        result.setElementAtIndex(11, 0.0, true);
        result.setElementAtIndex(12, 0.0, true);
        result.setElementAtIndex(13, 0.0, true);
        result.setElementAtIndex(14, 0.0, true);
        result.setElementAtIndex(15, 0.0, true);
        result.setElementAtIndex(16, 0.0, true);
        result.setElementAtIndex(17, 0.0, true);

        result.setElementAtIndex(18, 0.5 * deltaTime * deltaTime, true);
        result.setElementAtIndex(19, deltaTime, true);
        result.setElementAtIndex(20, 1.0, true);
        result.setElementAtIndex(21, 0.0, true);
        result.setElementAtIndex(22, 0.0, true);
        result.setElementAtIndex(23, 0.0, true);
        result.setElementAtIndex(24, 0.0, true);
        result.setElementAtIndex(25, 0.0, true);
        result.setElementAtIndex(26, 0.0, true);

        result.setElementAtIndex(27, 0.0, true);
        result.setElementAtIndex(28, 0.0, true);
        result.setElementAtIndex(29, 0.0, true);
        result.setElementAtIndex(30, 1.0, true);
        result.setElementAtIndex(31, 0.0, true);
        result.setElementAtIndex(32, 0.0, true);
        result.setElementAtIndex(33, 0.0, true);
        result.setElementAtIndex(34, 0.0, true);
        result.setElementAtIndex(35, 0.0, true);

        result.setElementAtIndex(36, 0.0, true);
        result.setElementAtIndex(37, 0.0, true);
        result.setElementAtIndex(38, 0.0, true);
        result.setElementAtIndex(39, deltaTime, true);
        result.setElementAtIndex(40, 1.0, true);
        result.setElementAtIndex(41, 0.0, true);
        result.setElementAtIndex(42, 0.0, true);
        result.setElementAtIndex(43, 0.0, true);
        result.setElementAtIndex(44, 0.0, true);

        result.setElementAtIndex(45, 0.0, true);
        result.setElementAtIndex(46, 0.0, true);
        result.setElementAtIndex(47, 0.0, true);
        result.setElementAtIndex(48, 0.5 * deltaTime * deltaTime, true);
        result.setElementAtIndex(49, deltaTime, true);
        result.setElementAtIndex(50, 1.0, true);
        result.setElementAtIndex(51, 0.0, true);
        result.setElementAtIndex(52, 0.0, true);
        result.setElementAtIndex(53, 0.0, true);

        result.setElementAtIndex(54, 0.0, true);
        result.setElementAtIndex(55, 0.0, true);
        result.setElementAtIndex(56, 0.0, true);
        result.setElementAtIndex(57, 0.0, true);
        result.setElementAtIndex(58, 0.0, true);
        result.setElementAtIndex(59, 0.0, true);
        result.setElementAtIndex(60, 1.0, true);
        result.setElementAtIndex(61, 0.0, true);
        result.setElementAtIndex(62, 0.0, true);

        result.setElementAtIndex(63, 0.0, true);
        result.setElementAtIndex(64, 0.0, true);
        result.setElementAtIndex(65, 0.0, true);
        result.setElementAtIndex(66, 0.0, true);
        result.setElementAtIndex(67, 0.0, true);
        result.setElementAtIndex(68, 0.0, true);
        result.setElementAtIndex(69, deltaTime, true);
        result.setElementAtIndex(70, 1.0, true);
        result.setElementAtIndex(71, 0.0, true);

        result.setElementAtIndex(72, 0.0, true);
        result.setElementAtIndex(73, 0.0, true);
        result.setElementAtIndex(74, 0.0, true);
        result.setElementAtIndex(75, 0.0, true);
        result.setElementAtIndex(76, 0.0, true);
        result.setElementAtIndex(77, 0.0, true);
        result.setElementAtIndex(78, 0.5 * deltaTime * deltaTime, true);
        result.setElementAtIndex(79, deltaTime, true);
        result.setElementAtIndex(80, 1.0, true);
    }

    /**
     * Estimates the measurement noise covariance from accelerometer samples.
     *
     * @param data accelerometer samples.
     * @return estimated measurement noise covariance.
     * @throws SignalProcessingException if the estimation fails.
     */
    private static Matrix noiseCovarianceMatrix(final Data data) throws SignalProcessingException {

        final var estimator = new MeasurementNoiseCovarianceEstimator(3);

        final var sample = new double[NOISE_SAMPLE_LENGTH];

        for (var i = 0; i < data.numSamples; i++) {
            sample[0] = data.accelerationX[i];
            sample[1] = data.accelerationY[i];
            sample[2] = data.accelerationZ[i];

            estimator.update(sample);
        }

        return estimator.getMeasurementNoiseCov();
    }

    /**
     * Creates a matrix with the provided values.
     *
     * @param rows    number of rows.
     * @param columns number of columns.
     * @param values  values of the matrix in column order.
     * @return a new matrix.
     * @throws WrongSizeException if the size is invalid.
     */
    private static Matrix newMatrix(final int rows, final int columns, final double[] values)
            throws WrongSizeException {
        final var result = new Matrix(rows, columns);
        result.setSubmatrix(0, 0, rows - 1, columns - 1, values, true);
        return result;
    }

    /**
     * Creates a scalar local level filter: A = H = 1, with a zero initial state.
     *
     * @param processVariance     process noise variance.
     * @param measurementVariance measurement noise variance.
     * @param initialVariance     initial error variance.
     * @return a new filter.
     * @throws SignalProcessingException if the filter cannot be created.
     * @throws WrongSizeException if a matrix has an invalid size.
     */
    private static KalmanFilter newLocalLevelFilter(
            final double processVariance, final double measurementVariance, final double initialVariance)
            throws SignalProcessingException, WrongSizeException {
        final var filter = new KalmanFilter(1, 1);
        filter.setProcessNoiseCov(newMatrix(1, 1, new double[]{processVariance}));
        filter.setMeasurementNoiseCov(newMatrix(1, 1, new double[]{measurementVariance}));
        filter.setErrorCovPost(newMatrix(1, 1, new double[]{initialVariance}));
        return filter;
    }

    /**
     * Creates a local level filter that has already done one correction with a non-zero innovation.
     *
     * @return a new corrected filter.
     * @throws SignalProcessingException if the filter fails.
     * @throws WrongSizeException if a matrix has an invalid size.
     */
    private static KalmanFilter newCorrectedFilter() throws SignalProcessingException, WrongSizeException {
        final var filter = newLocalLevelFilter(SERIES_PROCESS_VARIANCE, SERIES_MEASUREMENT_VARIANCE, 1.0);
        filter.predict();
        filter.correct(newMatrix(1, 1, new double[]{1.0}));
        return filter;
    }

    /**
     * Creates a constant acceleration filter with position, speed and acceleration as state, where only the position
     * is measured. There is no process noise and the initial error covariance is the identity.
     *
     * @param measurementVariance measurement noise variance.
     * @return a new filter.
     * @throws SignalProcessingException if the filter cannot be created.
     * @throws WrongSizeException if a matrix has an invalid size.
     */
    private static KalmanFilter newConstantAccelerationFilter(final double measurementVariance)
            throws SignalProcessingException, WrongSizeException {
        final var t = LONG_RUN_TIME_STEP;
        final var filter = new KalmanFilter(ACCELERATION_STATE_SIZE, 1);
        filter.setTransitionMatrix(newMatrix(ACCELERATION_STATE_SIZE, ACCELERATION_STATE_SIZE, new double[]{
            1.0, 0.0, 0.0,
            t, 1.0, 0.0,
            0.5 * t * t, t, 1.0}));
        filter.setProcessNoiseCov(new Matrix(ACCELERATION_STATE_SIZE, ACCELERATION_STATE_SIZE));
        filter.setMeasurementNoiseCov(newMatrix(1, 1, new double[]{measurementVariance}));
        return filter;
    }

    /**
     * Creates a constant acceleration filter with process and measurement noise large enough to be well conditioned.
     *
     * @return a new filter.
     * @throws SignalProcessingException if the filter cannot be created.
     * @throws WrongSizeException if a matrix has an invalid size.
     */
    private static KalmanFilter newWellConditionedFilter() throws SignalProcessingException, WrongSizeException {
        final var filter = newConstantAccelerationFilter(WELL_CONDITIONED_MEASUREMENT_VARIANCE);
        final var processNoiseCov = Matrix.identity(ACCELERATION_STATE_SIZE, ACCELERATION_STATE_SIZE);
        processNoiseCov.multiplyByScalar(WELL_CONDITIONED_PROCESS_VARIANCE);
        filter.setProcessNoiseCov(processNoiseCov);
        return filter;
    }

    /**
     * Checks that two matrices are equal up to an error relative to the largest element of the expected one.
     *
     * @param expected expected matrix.
     * @param actual   actual matrix.
     */
    private static void assertRelativeEquals(final Matrix expected, final Matrix actual) {
        var scale = 0.0;
        for (final var value : expected.getBuffer()) {
            scale = Math.max(scale, Math.abs(value));
        }
        assertArrayEquals(expected.getBuffer(), actual.getBuffer(), RELATIVE_TOLERANCE * scale);
    }
}
