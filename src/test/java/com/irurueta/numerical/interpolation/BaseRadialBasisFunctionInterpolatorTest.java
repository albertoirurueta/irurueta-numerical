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
package com.irurueta.numerical.interpolation;

import com.irurueta.algebra.Matrix;
import com.irurueta.algebra.WrongSizeException;
import org.junit.jupiter.api.Test;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertSame;
import static org.mockito.Answers.CALLS_REAL_METHODS;
import static org.mockito.Mockito.mock;
import static org.mockito.Mockito.withSettings;

/**
 * Unit tests for {@link BaseRadialBasisFunctionInterpolator}.
 */
class BaseRadialBasisFunctionInterpolatorTest {

    /**
     * Number of points.
     */
    private static final int POINTS = 3;

    /**
     * Number of dimensions.
     */
    private static final int DIMENSIONS = 2;

    /**
     * Horizontal distance of the 3-4-5 triangle.
     */
    private static final double LEG_X = 3.0;

    /**
     * Vertical distance of the 3-4-5 triangle.
     */
    private static final double LEG_Y = 4.0;

    /**
     * Hypotenuse of the 3-4-5 triangle.
     */
    private static final double HYPOTENUSE = 5.0;

    /**
     * Absolute tolerance used in comparisons.
     */
    private static final double ABSOLUTE_ERROR = 1e-12;

    /**
     * Checks that the constructor keeps the points and derives dimensions.
     *
     * @throws WrongSizeException if the matrix cannot be created.
     */
    @Test
    void constructor_whenPoints_keepsPointsAndDimensions() throws WrongSizeException {
        final var points = new Matrix(POINTS, DIMENSIONS);

        final var interpolator = createInterpolator(points);

        assertSame(points, interpolator.pts);
        assertEquals(POINTS, interpolator.n);
        assertEquals(DIMENSIONS, interpolator.dim);
        assertEquals(DIMENSIONS, interpolator.pi.length);
    }

    /**
     * Checks that rad computes the euclidean distance between two points.
     *
     * @throws WrongSizeException if the matrix cannot be created.
     */
    @Test
    void rad_whenTwoPoints_returnsEuclideanDistance() throws WrongSizeException {
        final var interpolator = createInterpolator(new Matrix(POINTS, DIMENSIONS));

        final var result = interpolator.rad(new double[]{0.0, 0.0}, new double[]{LEG_X, LEG_Y});

        assertEquals(HYPOTENUSE, result, ABSOLUTE_ERROR);
    }

    /**
     * Checks that rad returns zero for identical points.
     *
     * @throws WrongSizeException if the matrix cannot be created.
     */
    @Test
    void rad_whenSamePoint_returnsZero() throws WrongSizeException {
        final var interpolator = createInterpolator(new Matrix(POINTS, DIMENSIONS));
        final var point = new double[]{LEG_X, LEG_Y};

        assertEquals(0.0, interpolator.rad(point, point), 0.0);
    }

    /**
     * Creates an interpolator whose interpolation is left abstract.
     *
     * @param points points matrix.
     * @return created interpolator.
     */
    private static BaseRadialBasisFunctionInterpolator createInterpolator(final Matrix points) {
        return mock(BaseRadialBasisFunctionInterpolator.class,
                withSettings().useConstructor(points).defaultAnswer(CALLS_REAL_METHODS));
    }
}
