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

import com.irurueta.numerical.EvaluationException;

/**
 * Provides on demand the samples of a problem solved by a {@link BlockLevenbergMarquardtGroupFitter}, split into groups
 * of blocks, so that only one group of samples needs to be in memory at a time.
 * <p>
 * Groups contain consecutive blocks, in order: the first group has the first blocks, the second group the following
 * ones, and so on. All the samples of a block belong to the group of the block.
 * <p>
 * The fitter does not use a group after asking for the next one, so implementations can reuse the same buffers for all
 * groups.
 */
public interface BlockLevenbergMarquardtGroupReader {

    /**
     * Gets number of groups.
     *
     * @return number of groups.
     */
    int getNumberOfGroups();

    /**
     * Gets number of blocks of a group. Groups contain consecutive blocks, in order.
     *
     * @param group position of the group.
     * @return number of blocks of the group.
     */
    int getNumberOfBlocks(int group);

    /**
     * Gets number of samples of a group. It is known without reading the group, because the degrees of freedom are
     * needed before the first pass over the data.
     *
     * @param group position of the group.
     * @return number of samples of the group.
     */
    int getNumberOfSamples(int group);

    /**
     * Reads a group. It is called several times for each group, and it must always give the same samples.
     *
     * @param group position of the group.
     * @return samples of the group.
     * @throws EvaluationException if the group cannot be read.
     */
    BlockLevenbergMarquardtSampleGroup read(int group) throws EvaluationException;

    /**
     * Creates a reader of a single group kept in memory, which contains all blocks.
     *
     * @param group     samples of all blocks.
     * @param numBlocks number of blocks.
     * @return reader of the group.
     * @throws IllegalArgumentException if the group is null or the number of blocks is less than 1.
     */
    static BlockLevenbergMarquardtGroupReader of(final BlockLevenbergMarquardtSampleGroup group,
                                                 final int numBlocks) {
        if (group == null || numBlocks < 1) {
            throw new IllegalArgumentException("a group and at least one block are required");
        }
        return new BlockLevenbergMarquardtGroupReader() {
            @Override
            public int getNumberOfGroups() {
                return 1;
            }

            @Override
            public int getNumberOfBlocks(final int position) {
                return numBlocks;
            }

            @Override
            public int getNumberOfSamples(final int position) {
                return group.getNumberOfSamples();
            }

            @Override
            public BlockLevenbergMarquardtSampleGroup read(final int position) {
                return group;
            }
        };
    }
}
