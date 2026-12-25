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
package com.irurueta.numerical.fitting;

import com.irurueta.algebra.Matrix;
import com.irurueta.sorting.Sorter;
import com.irurueta.statistics.UniformRandomizer;
import org.junit.jupiter.api.Test;

import java.io.File;
import java.io.IOException;
import java.net.URISyntaxException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.concurrent.TimeUnit;
import java.util.stream.Collectors;
import java.util.stream.Stream;

import static org.junit.jupiter.api.Assertions.assertEquals;
import static org.junit.jupiter.api.Assertions.assertTrue;

/**
 * Checks that {@link BlockLevenbergMarquardtGroupFitter} fits a large problem read by groups within a small heap, by
 * running {@link BlockLevenbergMarquardtGroupFitterMemoryProblem} in another virtual machine.
 */
class BlockLevenbergMarquardtGroupFitterMemoryTest {

    /**
     * Maximum heap of the virtual machine fitting the problem.
     */
    private static final String MAX_HEAP = "-Xmx256m";

    /**
     * Maximum duration of the fit, in minutes.
     */
    private static final long TIMEOUT_MINUTES = 5;

    /**
     * Fits 120 common parameters and 100 000 blocks of 3 parameters with 10 samples each, with 256 MB of heap.
     *
     * @throws IOException          if the process cannot be started or its output cannot be read.
     * @throws InterruptedException if the test is interrupted while waiting for the process.
     * @throws URISyntaxException   if the class path cannot be obtained.
     */
    @Test
    void fit_whenManyBlocksAreReadByGroups_finishesWithinSmallHeapAndTimeLimit()
            throws IOException, InterruptedException, URISyntaxException {
        final var java = Path.of(System.getProperty("java.home"), "bin", "java").toString();
        final var output = Files.createTempFile("block-group-fitter-memory", ".log");
        try {
            final var process = new ProcessBuilder(java, MAX_HEAP, "-XX:+ExitOnOutOfMemoryError", "-cp",
                    classPath(), BlockLevenbergMarquardtGroupFitterMemoryProblem.class.getName())
                    .redirectErrorStream(true)
                    .redirectOutput(output.toFile())
                    .start();
            try {
                final var finished = process.waitFor(TIMEOUT_MINUTES, TimeUnit.MINUTES);

                assertTrue(finished, () -> "fit did not finish in time: " + read(output));
                assertEquals(0, process.exitValue(), () -> "fit failed: " + read(output));
            } finally {
                process.destroyForcibly();
            }
        } finally {
            Files.deleteIfExists(output);
        }
    }

    /**
     * Builds the class path from the locations of the classes needed to fit the problem, since the one of this virtual
     * machine may only have a jar referring to them.
     *
     * @return class path.
     * @throws URISyntaxException if a location is not valid.
     */
    private static String classPath() throws URISyntaxException {
        final var classes = Stream.of(BlockLevenbergMarquardtGroupFitter.class,
                BlockLevenbergMarquardtGroupFitterMemoryProblem.class, Matrix.class, UniformRandomizer.class,
                Sorter.class).toList();
        final var locations = Stream.<String>builder();
        for (final var type : classes) {
            locations.add(Path.of(type.getProtectionDomain().getCodeSource().getLocation().toURI()).toString());
        }
        return locations.build().distinct().collect(Collectors.joining(File.pathSeparator));
    }

    /**
     * Reads the output of the process.
     *
     * @param output file having the output.
     * @return contents of the file, or the reason why it cannot be read.
     */
    private static String read(final Path output) {
        try {
            return Files.readString(output);
        } catch (final IOException e) {
            return e.toString();
        }
    }
}
