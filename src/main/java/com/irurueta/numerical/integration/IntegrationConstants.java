/*
 * Copyright (C) 2023 Alberto Irurueta Carro (alberto@irurueta.com)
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
package com.irurueta.numerical.integration;

/**
 * Constants shared by the classes of this package.
 */
final class IntegrationConstants {

    /**
     * One half, used to compute midpoints, averages and half steps.
     */
    static final double HALF = 0.5;

    /**
     * One quarter.
     */
    static final double QUARTER = 0.25;

    /**
     * Constant value three.
     */
    static final double THREE = 3.0;

    /**
     * Constant value nine.
     */
    static final double NINE = 9.0;

    /**
     * Minus two.
     */
    static final double MINUS_TWO = -2.0;

    /**
     * Factor by which the number of points triples at each refinement step.
     */
    static final int TRIPLE_FACTOR = 3;

    /**
     * Constructor.
     */
    private IntegrationConstants() {
    }
}
