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

/**
 * Contains classes to fit curves to sets of data. Includes linear fitters (plain and SVD based), a
 * straight line fitter and non-linear Levenberg-Marquardt fitters for single dimension, multi dimension and
 * multi variate functions, including a block-sparse multi variate fitter for problems whose parameters are split
 * into common parameters and independent blocks, and a variant of it that reads samples on demand by groups of
 * blocks.
 */
package com.irurueta.numerical.fitting;
