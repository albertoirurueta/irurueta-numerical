# Implementation Plan: Code best practices (Issue #57)

## 1. Task summary

Source: GitHub issue #57
Base branch: develop
Evidence: none

Bring `src/main/java` and `src/test/java` in line with the Java conventions of
`.claude/skills/iru-java-code-one-task/reference/` (`mandatory-rules.md`, `code-style.md`, `class-member-ordering.md`,
`testing.md`, `javadoc.md`). Then make Checkstyle enforce what it can and document the rest in `CLAUDE.md`, so the
conventions stay in place. The change is behaviour-neutral: no public API change and no numerical result change. Tests
are renamed, split, reordered and documented, and gain Mockito.

Scope decided with the user on 2026-12-14:
- **Everything** from the issue: member ordering, type inference, test method naming and `CLAUDE.md` (items 1–3 and 5).
  Also all of item 4: `final` parameters, `switch` expressions, no `System.out`, Javadoc in test sources, Mockito
  instead of hand-written fakes, one `*Test` class per public class, and named constants in tests.
- **Enforcement**: add `FinalParameters` and `OverloadMethodsDeclarationOrder` to `checkstyle.xml`, and add a
  test-source Checkstyle configuration that checks test-method names and other test rules.
- **Combined get/set tests** (`testGetSetXxx`) are split, one behaviour per test method.

Choices made on the user's behalf (challenge during review):
- **Function evaluators are inputs, not fakes.** A `*FunctionEvaluatorListener` / `*FunctionEvaluator`, whether
  anonymous or implemented by the test class, defines the mathematical function being integrated, fitted or
  optimized. It stays a real implementation, written as a lambda or method reference wherever the interface has a
  single abstract method. Mocking a mathematical function with `thenAnswer` would only hide the formula.
- **Callback listeners become Mockito mocks.** This covers progress, iteration and start/end callbacks:
  `OnIterationCompletedListener`, `PolynomialEstimatorListener`, `PolynomialRobustEstimatorListener`,
  `Convolver1D.Convolver1DListener`, and the progress methods of the `robust` listeners. Each one becomes a
  `@Mock`, with `verify(...)` replacing hand-kept counters. Test classes stop `implements`-ing these interfaces.
- **The `Test*RobustEstimatorListener` classes** in `robust/*RobustEstimatorTest` are removed. Their callbacks
  (`getTotalSamples`, `getSubsetSize`, `estimatePreliminarSolutions`, `computeResidual`, `isReady`, the progress
  methods) become a Mockito `mock(...)` stubbed with `when(...)` / `thenAnswer(...)`. The answers delegate to private
  static helper methods of the test class, which hold the line-model computation.
- **`TestIntegrator`** (subclass of the abstract `SimpsonIntegrator` / `SimpsonMatrixIntegrator`) is replaced by
  `mock(SimpsonIntegrator.class, withSettings().useConstructor(...).defaultAnswer(CALLS_REAL_METHODS))`.
- **Mockito**: `org.mockito:mockito-core` plus `org.mockito:mockito-junit-jupiter`, test scope, on the latest 5.x
  release from Maven Central. On JDK 21, the inline mock maker is loaded as a `-javaagent` through Surefire's
  `argLine`. JaCoCo's `@{argLine}` is preserved by declaring an empty `argLine` property.
- **Method visibility order cannot be enforced by Checkstyle.** `DeclarationOrder` covers only fields and
  constructors, so method order is documented in `CLAUDE.md`. Overload grouping is enforced through
  `OverloadMethodsDeclarationOrder`.
- **Test-method names are enforced with `MatchXpath`** in a separate `checkstyle-test.xml`. Checkstyle's
  `MethodName` cannot tell `@Test` methods from helpers.
- **The work follows the #50 precedent** (`.archive/implementation_plan_50.md`): production changes in
  package-disjoint parallel tasks first, then test changes per package, then new test classes, then enforcement and
  baselines.
- **Allowed exceptions to `var`**: no initialiser (the Numerical Recipes ports have about 320 such locals), a `null`
  initialiser, a lambda or method-reference target, and a numeric width that matters (`long`/`float` from `int`
  arithmetic).

Open clarifications: none

## Acceptance criteria coverage

| # | Criterion | Verification method | Covered by tasks | Evidence |
|---|---|---|---|---|
| 1 | "Method, variable, inner classes ordering (from public to private depending on access modifier)" | Checkstyle `DeclarationOrder`/`OverloadMethodsDeclarationOrder`/`InnerTypeLast` on main and test sources + review of the member-order lists in "Current code state" | Task 2, Task 3, Task 4, Task 5, Task 6, Task 7, Task 8–17, Task 21 | text |
| 2 | "Type inference usage" | code review against the lists in "Current code state"; `mvn clean install` | Task 2–7, Task 8–17 | text |
| 3 | "Test method naming. Refactor test method names to make sure they follow the pattern: methodBeingTested + "" + conditionOfTest + "" + expectedResult." | `checkstyle-test.xml` `MatchXpath` rule reports 0 | Task 1, Task 8–17, Task 21 | text |
| 4 | "Then update CLAUDE.md to make sure that these conventions are preserved in the future" | manual: `CLAUDE.md` has the "Code conventions" section and updated baselines | Task 22 | none |
| 5 | "All 22 main and 39 test files above follow the public → private member order; overload groups are contiguous." | Checkstyle (main + test) and manual review of the listed files | Task 2–7, Task 8–17, Task 21 | text |
| 6 | "Remaining explicitly typed initialised locals use `final var` (with type witnesses), except the documented exceptions; non-reassigned `var` locals are `final`." | code review; compile | Task 2–7, Task 8–17 | text |
| 7 | "All 1181 test methods match `^[a-z][a-zA-Z0-9]*_when[A-Z][a-zA-Z0-9]*_[a-z][a-zA-Z0-9]*$`; combined get/set tests are split." | `checkstyle-test.xml` `MatchXpath` | Task 8–17, Task 21 | text |
| 8 | "Parameters are `final`, old `switch` statements are `switch` expressions, `KalmanFilterTest` no longer prints to `System.out`." | Checkstyle `FinalParameters` (main + test), `RegexpSinglelineJava` for `System.out`, review | Task 1, Task 2–7, Task 17, Task 21 | text |
| 9 | "No public API change: only member order, local declarations and test names change in production behaviour terms." | `mvn clean install`; review that no public/protected signature changed | Task 2–7, Task 21 | text |
| 10 | "`mvn clean install` passes; Checkstyle, PMD, CPD and SpotBugs stay at 0; JaCoCo coverage does not drop." | `iru-gate-runner` with `iru-java-test`, `iru-java-coverage`, `iru-java-code-quality` | Task 21 | text |
| 11 | "`CLAUDE.md` documents the conventions above." | manual: review `CLAUDE.md` | Task 22 | none |
| 12 | derived: every test class, test method, lifecycle method, field, constant and helper in `src/test/java` has Javadoc | `checkstyle-test.xml` `MissingJavadocType`/`MissingJavadocMethod`/`JavadocVariable` (scope private) | Task 1, Task 8–20, Task 21 | text |
| 13 | derived: no hand-written fake/stub listener or subclass remains in tests; callbacks use Mockito mocks/spies | review (grep for `class Test`, `implements .*Listener` on test classes) | Task 1, Task 8–17 | text |
| 14 | derived: every public production type has its own `*Test` class | script/grep comparing public types with test classes | Task 18, Task 19, Task 20 | text |

## 2. Current code state

- Java 21 library, Maven (no wrapper). There are 254 main files and 162 test files with 1181 test methods, in JUnit
  Jupiter 5.13.4. Neither Mockito nor AssertJ is present. Coverage at #50 was 93.21% line / 84.0% branch.
- `checkstyle.xml` already has `DeclarationOrder`, `InnerTypeLast` and `ConstantName`, but not `FinalParameters` or
  `OverloadMethodsDeclarationOrder`. Checkstyle runs on `src/main` only: `maven-checkstyle-plugin` 3.6.0 at
  `pom.xml:286` and in `<reporting>` at `pom.xml:333`. Surefire 3.5.4 has no configuration, and there is no `argLine`
  property.
- Conventions already met: no AssertJ, no `get(0)`, no `System.lineSeparator()`/`%n` in main, `var` widely used
  (715 locals in main, 6044 in tests), PMD/CPD/SpotBugs/Checkstyle at 0.

### Member order (public → protected → package-private → private, overloads contiguous, nested types last)

Production files with violations:
- `polynomials/estimators/PolynomialRobustEstimator`: 26 members out of band. Public `abstract estimate()`,
  `getMethod()` and every public static `create(...)` come after package-private `checkNotLocked()`/`checkCanEstimate()`.
- `optimization/SimplexMultiOptimizer` (9, plus 2 split overload groups), `optimization/QuasiNewtonMultiOptimizer` (8),
  `roots/BracketedSingleRootEstimator` (8), `optimization/DerivativeLineMultiOptimizer` (6),
  `integration/RombergMatrixIntegrator` (5), `robust/PROMedSRobustEstimator` (4, plus nested `PROMedSInliersData` 1),
  `signal/processing/Convolver1D` (4), `optimization/PowellMultiOptimizer` (3).
- `fitting/MultiDimensionLinearFitter`: private `internalSetFunctionEvaluator` sits between public methods, and the
  protected constructors are out of order.
- One method each: `fitting/LevenbergMarquardt{SingleDimension,MultiDimension,MultiVariate}Fitter`,
  `fitting/SingleDimensionLinearFitter`, `integration/RombergTrapezoidalQuadratureMatrixIntegrator`,
  `roots/{First,Second,Third}DegreePolynomialRootsEstimator`, `roots/RealPolynomialRootsEstimator`.
- Split overload groups: `interpolation/InterpolatingPolynomialEstimator`, `optimization/ConjugateGradientHelper`,
  `robust/SubsetSelector`, `roots/RealPolynomialRootsEstimator`.

Test files with violations:
- A constant declared after methods (`MAX_EVALUATIONS`): all 8 `integration/Simpson*MidPointQuadrature{,Matrix}IntegratorTest`.
- Test methods after private helpers: `DerivativeEstimatorTest`, `GradientEstimatorTest`, `JacobianEstimatorTest`,
  `SavitzkyGolay{Derivative,Gradient}EstimatorTest`, `Symmetric{Derivative,Gradient}EstimatorTest`, all
  `optimization/*OptimizerTest`, all `polynomials/estimators/*EstimatorTest`, `signal/processing/Convolver1DTest`.
- Field order: `fitting/LevenbergMarquardtMultiDimensionFitterTest`, and `signal/processing/AccelerationFileLoader`
  (nested `Data`).

### Type inference

- `SavitzkyGolayDerivativeEstimator:130,137`.
- `polynomials/estimators/{RANSAC:198,LMedS:235,MSAC:198,PROSAC:243,PROMedS:288}PolynomialRobustEstimator`:
  ```java
  // now
  final RANSACRobustEstimator<Polynomial> innerEstimator = new RANSACRobustEstimator<>(...);
  // target
  final var innerEstimator = new RANSACRobustEstimator<Polynomial>(...);
  ```
- `optimization/ConjugateGradientHelper:272`, `optimization/PowellMultiOptimizer:273`,
  `roots/BrentSingleRootEstimator:160-161`, `roots/ThirdDegreePolynomialRootsEstimator:364`,
  `roots/LaguerrePolynomialRootsEstimator:328`.
- Initialised primitive locals: `AccurateMaximumLikelihoodEstimator:320`, `HistogramMaximumLikelihoodEstimator:254`,
  `robust/PROSACRobustEstimator:337`, `robust/PROMedSRobustEstimator:453`, `fitting/LevenbergMarquardtSolver:304-305`,
  `fitting/StraightLineFitter:315-318`, `polynomials/Polynomial:1065,1192`, `interpolation/PolynomialInterpolator:95`.
- `for (int i = 0; …)`: 19 in main (`Polynomial` ×8, `SecantSingleRootEstimator:116`, `RombergMatrixIntegrator:121`,
  `SimplexMultiOptimizer:548`, …) and 14 in tests.
- 187 non-final `var` in main and 453 in tests: these become `final var` unless reassigned.
- Tests: `robust/FastRandomSubsetSelectorTest:37,60`, `robust/SubsetSelectorTest:121`,
  `robust/LMedSRobustEstimatorTest:118`, `polynomials/estimators/PROMedSPolynomialRobustEstimatorTest:740`,
  `signal/processing/Convolver1DTest:342`, `SavitzkyGolayDerivativeEstimatorTest:81`, `integration/IntegratorTest:371-379`,
  `fitting/LevenbergMarquardtMultiDimensionFitterTest:2967`, plus about 40 other initialised non-lambda locals.

### Other rules

- **Non-final parameters**: 22 in main (`DoubleExponentialRuleMatrixQuadrature`, `CubicSplineInterpolator`,
  `RationalInterpolator`, `BarycentricRationalInterpolator`, `LinearInterpolator`, `LMedSRobustEstimator`, …) and
  284 in tests (mostly `integration/*MatrixIntegratorTest` anonymous listeners).
- **Old-style `switch`**: `polynomials/Polynomial`, `polynomials/estimators/{PolynomialEstimator:463,503,
  LMSEPolynomialEstimator,WeightedPolynomialEstimator}`, `signal/processing/Convolver1D`. There are also 21
  `} else if (` chains in 10 main files; only those choosing a value by equality become `switch`.
- **`System.out`**: `signal/processing/KalmanFilterTest:231,249,347,378,384,528,583,593`.
- **Test Javadoc**: 161 of 162 test classes and 1109 of 1181 test methods have none.
- **Fakes**:
  - `robust/{RANSAC,LMedS,MSAC,PROSAC,PROMedS}RobustEstimatorTest` → `Test*RobustEstimatorListener`.
  - `integration/Simpson{,Matrix}IntegratorTest` → `TestIntegrator`.
  - Test classes implementing callback listeners: `optimization/*OptimizerTest` (`OnIterationCompletedListener`),
    `polynomials/estimators/*Test` (`PolynomialEstimatorListener` / `PolynomialRobustEstimatorListener`),
    `signal/processing/Convolver1DTest`.
  - Function-evaluator implementations stay (see Task summary): about 230 anonymous ones, `SquareListener`, and the
    derivative/gradient/Jacobian test classes.
- **Test method names**: 739 of 1181 are non-compliant. Per package: root 68/163, fitting 107/107,
  integration 101/364, interpolation 21/101, optimization 81/81, polynomials 59/59, polynomials.estimators 149/149,
  robust 63/67, roots 49/49, signal.processing 41/41.
- **Public types without a `*Test` class** (42):
  - enums: `MaximumLikelihoodEstimatorMethod`, `integration/{IntegratorType,QuadratureType}`,
    `polynomials/estimators/{PolynomialEstimatorType,PolynomialEvaluationType}`,
    `robust/{RobustEstimatorMethod,SubsetSelectorType}`, `signal/processing/ConvolverEdgeMethod`;
  - exception: `NumericalException`;
  - abstract classes:
    - fitting: `Fitter`, `MultiDimensionFitter`, `MultiDimensionLinearFitter`, `MultiVariateFitter`,
      `SingleDimensionFitter`, `SingleDimensionLinearFitter`;
    - integration: `MatrixQuadrature`, `Quadrature`;
    - interpolation: `BaseInterpolator`, `BaseRadialBasisFunctionInterpolator`, `InterpolatingPolynomialEstimator`;
    - optimization: `BracketedSingleOptimizer`, `DerivativeLineMultiOptimizer`, `LineMultiOptimizer`,
      `MultiOptimizer`, `Optimizer`, `SingleOptimizer`;
    - polynomials.estimators: `PolynomialEvaluation`;
    - robust: `InliersData`, `RobustEstimator`;
    - roots: `BracketedSingleRootEstimator`, `DerivativeSingleRootEstimator`, `PolynomialRootsEstimator`,
      `RootEstimator`, `SingleRootEstimator`;
  - concrete classes: `integration/{DoubleExponentialRule,ExponentialMidPoint,InfinityMidPoint,
    LowerSquareRootMidPoint,MidPoint,Trapezoidal,UpperSquareRootMidPoint}MatrixQuadrature`,
    `interpolation/GaussianRadialBasisFunction`.

## 3. Implementation steps

General rules for every task:
- Behaviour-neutral. Never change a public/protected signature, a `throws` clause or a numerical expression. Move
  members whole, Javadoc included.
- Follow `.claude/skills/iru-java-code-one-task/reference/`. Test names are `method_whenCondition_expectedResult`,
  with `constructor_…` for constructors. Split `testGetSetX` into `getX_whenDefault_returnsDefaultValue`,
  `setX_whenValidValue_updatesValue`, and `setX_whenLocked_throwsLockedException` /
  `setX_when<Invalid>_throwsIllegalArgumentException` when that branch exists. Numbered conditions (`Exponential1/2/3`)
  get descriptive names.
- A test-class task also covers: member order (constants, fields, lifecycle, tests, private helpers, nested types),
  `final var`, `final` parameters, named constants for magic numbers, Javadoc on every class/method/field/constant,
  lambdas/method references for single-method function evaluators, and Mockito for callback listeners.
- Group validation (tests, coverage, quality) runs once per group through `iru-java-code-one-task-group`. Running a
  single test class is delegated to `iru-gate-runner`:
  `Agent({description: "Run tests for <Class>", subagent_type: "iru-gate-runner", prompt: "Invoke Skill({skill: \"iru-java-test\", args: \"<Class>\"}) and report a compact summary"})`.

### Group 1 — Build infrastructure (Parallelizable: yes — single task)

- [x] Task 1. Add Mockito and the Checkstyle enforcement configuration _(java)_
  - [x] Task 1.1. `pom.xml`: add the test-scoped `org.mockito:mockito-core` and `org.mockito:mockito-junit-jupiter`
    dependencies, with a `mockito.version` property set to the latest 5.x on Maven Central (check with
    `mvn versions:display-dependency-updates`).
  - [x] Task 1.2. `pom.xml`: load Mockito as a Java agent on JDK 21, keeping JaCoCo working:
    - add `maven-dependency-plugin` with the `properties` goal (phase `initialize`);
    - add `<argLine></argLine>` to `<properties>`;
    - configure Surefire with
      `<argLine>@{argLine} -javaagent:${org.mockito:mockito-core:jar} -Xshare:off</argLine>`.

    Verify with `mvn clean jacoco:prepare-agent test jacoco:report -Dtest=LockedExceptionTest`: no "dynamically
    loading agent" warning, and `jacoco.exec` is written.
  - [x] Task 1.3. `checkstyle.xml`: add `FinalParameters` (it skips bodiless interface/abstract methods) and
    `OverloadMethodsDeclarationOrder`, each with a comment. They report violations until Group 2 fixes them; Checkstyle
    is report-only.
  - [x] Task 1.4. Create `checkstyle-test.xml` for `src/test/java`, with the same `Checker`/`TreeWalker` basics as
    `checkstyle.xml` (tabs forbidden, 120-char lines, UTF-8, LF). Add these modules:
    - `DeclarationOrder`, `OverloadMethodsDeclarationOrder`, `InnerTypeLast`, `FinalParameters`;
    - `MissingJavadocType` and `MissingJavadocMethod` with `scope=private` and `allowMissingPropertyJavadoc=false`,
      `JavadocVariable` with `scope=private`, and `JavadocMethod`;
    - `IllegalImport` with `illegalPkgs=org.assertj`;
    - `RegexpSinglelineJava` banning `System\.(out|err)`, `System\.lineSeparator` and `%n`;
    - the test-name rule:
      ```xml
      <module name="MatchXpath">
        <property name="query" value="//METHOD_DEF[./MODIFIERS/ANNOTATION/IDENT[@text='Test' or @text='ParameterizedTest' or @text='RepeatedTest']]/IDENT[not(matches(@text, '^[a-z][a-zA-Z0-9]*_when[A-Z][a-zA-Z0-9]*_[a-z][a-zA-Z0-9]*$'))]"/>
        <message key="matchxpath.match" value="Test method name must follow methodBeingTested_whenCondition_expectedResult."/>
      </module>
      ```
  - [x] Task 1.5. `pom.xml` `<build>`: add a `maven-checkstyle-plugin` execution with id `checkstyle-test`. It uses
    `configLocation=checkstyle-test.xml`, `sourceDirectories=${project.build.testSourceDirectory}`,
    `includeTestSourceDirectory=false`, an `outputFile` of `target/checkstyle-test-result.xml`, and no phase binding
    (report-only). Run it with `mvn checkstyle:check@checkstyle-test -Dcheckstyle.failOnViolation=false`, or with
    `checkstyle:checkstyle@checkstyle-test`. Record the starting counts in the task note.

  Note (Task 1): pom.xml (mockito 5.25.0 test deps, argLine property, dependency-plugin, Surefire argLine,
  `checkstyle-test` execution), checkstyle.xml (FinalParameters, OverloadMethodsDeclarationOrder), new
  checkstyle-test.xml. LockedExceptionTest passes, jacoco.exec written, no dynamic-agent warning. Starting counts:
  checkstyle main 32 (FinalParameters 22, OverloadMethodsDeclarationOrder 10); checkstyle-test 3848
  (MissingJavadocMethod 1305, JavadocVariable 1242, test-name MatchXpath 739, FinalParameters 284,
  MissingJavadocType 170, NewlineAtEndOfFile 75, LineLength 15, DeclarationOrder 10, RegexpSinglelineJava 8).
  Run: `mvn checkstyle:checkstyle@checkstyle-test`.

### Group 2 — Production code conventions (Parallelizable: yes — every task edits a disjoint set of `src/main` packages; depends on Group 1)

In every Group 2 task:
- members follow the public → private order and overloads are contiguous (fixing every file in "Current code state");
- locals are `final var` (type witnesses where needed; exceptions as in the Task summary);
- classic `for (int …)` loops become `for (var …)`;
- `final` is added on every concrete method/constructor parameter;
- old-style `switch` statements become `switch` expressions;
- value-selecting `else if` chains become `switch`.

Do not reorder untouched files that already comply. Run Checkstyle main for the package, which must reach 0
including `FinalParameters` and `OverloadMethodsDeclarationOrder`.

- [x] Task 2. Root package `com.irurueta.numerical` and `signal/processing` _(java)_ — implemented; validated: 1191 tests pass, Checkstyle/PMD/CPD/SpotBugs main 0, coverage 94.04% line / 86.09% branch.
  - [x] Task 2.1. `SavitzkyGolayDerivativeEstimator`, `AccurateMaximumLikelihoodEstimator`,
    `HistogramMaximumLikelihoodEstimator`, `ExponentialMatrixEstimator`, `MaximumLikelihoodEstimator`: type
    inference and `final var`.
  - [x] Task 2.2. `signal/processing/Convolver1D`: member order (4 methods) and `switch` expression;
    `KalmanFilter` and `MeasurementNoiseCovarianceEstimator`: `final var`/parameters.
- [x] Task 3. `fitting` _(java)_ — done; validated: 1191 tests pass, Checkstyle/PMD/CPD/SpotBugs main 0, coverage 94.04% line / 86.09% branch.
  - [x] Task 3.1. Member order: `MultiDimensionLinearFitter` (constructors, `internalSetFunctionEvaluator`),
    `LevenbergMarquardt{SingleDimension,MultiDimension,MultiVariate}Fitter`, `SingleDimensionLinearFitter`.
  - [x] Task 3.2. `LevenbergMarquardtSolver:304-305` and `StraightLineFitter:315-318` to `var`; `final var` and
    `final` parameters across the package.
- [x] Task 4. `integration` _(java)_ -- done; validated: 1191 tests pass, Checkstyle/PMD/CPD/SpotBugs main 0, coverage 94.04% line / 86.09% branch.
  - [x] Task 4.1. Member order: `RombergMatrixIntegrator` (5) and `RombergTrapezoidalQuadratureMatrixIntegrator`. -- done; validated: 1191 tests pass, Checkstyle/PMD/CPD/SpotBugs main 0, coverage 94.04% line / 86.09% branch.
  - [x] Task 4.2. `DoubleExponentialRuleMatrixQuadrature`: `final` parameters (4) and the anonymous listener at
    line 150 to a lambda when the interface is functional. `RombergMatrixIntegrator:121` loop to `var`.
    `SimpsonMatrixIntegrator:274` and `QuadratureMatrixIntegrator:213` to `final var`. Done (listener kept anonymous: interface has 3 methods); validated: 1191 tests pass, Checkstyle/PMD/CPD/SpotBugs main 0, coverage 94.04% line / 86.09% branch.
- [x] Task 5. `interpolation` and `polynomials` (the `Polynomial` class only) _(java)_ — implemented; validated: 1191 tests pass, Checkstyle/PMD/CPD/SpotBugs main 0, coverage 94.04% line / 86.09% branch.
  - [x] Task 5.1. `InterpolatingPolynomialEstimator`: make the overload group contiguous.
    `CubicSplineInterpolator`, `RationalInterpolator`, `BarycentricRationalInterpolator`, `LinearInterpolator`:
    `final` parameters. `PolynomialInterpolator:95` to `var`.
  - [x] Task 5.2. `polynomials/Polynomial`: 8 `for (int …)` loops, lines 1065 and 1192, the enhanced-for loops at
    394 and 1043 to `final var`, and the `switch` expression.
- [x] Task 6. `polynomials/estimators` and `robust` _(java)_ — implemented (6.1-6.3); validated: 1191 tests pass, Checkstyle/PMD/CPD/SpotBugs main 0, coverage 94.04% line / 86.09% branch.
  - [x] Task 6.1. `PolynomialRobustEstimator`: move public `abstract estimate()`/`getMethod()` and all public static
    `create(...)` overloads (contiguous) into the public band, above the package-private `checkNotLocked()`/
    `checkCanEstimate()`.
  - [x] Task 6.2. The five `*PolynomialRobustEstimator` `innerEstimator` declarations to `final var` with a type
    witness. `PolynomialEstimator:463,503`, `LMSEPolynomialEstimator` and `WeightedPolynomialEstimator`: `switch`
    expressions. `LMSEPolynomialEstimator:195` to `final var`.
  - [x] Task 6.3. `robust/PROMedSRobustEstimator` (+ `PROMedSInliersData`): member order. `SubsetSelector`:
    overloads. `PROSACRobustEstimator:337` and `PROMedSRobustEstimator:453` to `var`. `LMedSRobustEstimator`:
    `final` parameter. `RANSACRobustEstimator:229-230` keeps its explicit `null`-initialised types.
- [x] Task 7. `optimization` and `roots` _(java)_ - implemented; validated: 1191 tests pass, Checkstyle/PMD/CPD/SpotBugs main 0, coverage 94.04% line / 86.09% branch.
  - [x] Task 7.1. Member order: `SimplexMultiOptimizer` (9 + overloads), `QuasiNewtonMultiOptimizer` (8),
    `DerivativeLineMultiOptimizer` (6), `PowellMultiOptimizer` (3), `ConjugateGradientHelper` (overloads).
    `ConjugateGradientHelper:272`, `PowellMultiOptimizer:273` and `SimplexMultiOptimizer:548` to `var`.
  - [x] Task 7.2. Member order: `BracketedSingleRootEstimator` (8), `{First,Second,Third}DegreePolynomialRootsEstimator`,
    `RealPolynomialRootsEstimator` (+ overloads). `BrentSingleRootEstimator:160-161`,
    `ThirdDegreePolynomialRootsEstimator:364`, `LaguerrePolynomialRootsEstimator:328` and
    `SecantSingleRootEstimator:116` to `var`.

### Group 3 — Test sources per package (Parallelizable: yes — every task edits a disjoint set of `src/test` files; depends on Groups 1–2)

Each task applies the full test-class checklist from "General rules" to every existing test class of its package.
It must leave 0 `checkstyle-test.xml` findings for those files. The test count grows only through `testGetSet*`
splits; no assertion is removed.

- [x] Task 8. Root package tests (`src/test/java/com/irurueta/numerical/*.java`, 68 names) _(java)_. Covers the Done; validated: 1973 tests pass, checkstyle-test 0 for its files, Checkstyle/PMD/CPD/SpotBugs main 0, coverage ~94.0% line / 86.1% branch (random-test variance, see group note).
  derivative/gradient/Jacobian/Savitzky-Golay tests: they keep the function under test as a private static method
  reference instead of the test class implementing the listener, and their order is fixed.
- [x] Task 9. `fitting` tests (107 names) _(java)_. The anonymous `LevenbergMarquardt*FunctionEvaluator` / Done; validated: 1973 tests pass, checkstyle-test 0 for its files, Checkstyle/PMD/CPD/SpotBugs main 0, coverage ~94.0% line / 86.1% branch (random-test variance, see group note).
  `LinearFitter*FunctionEvaluator` implementations stay; only the multi-method ones keep anonymous classes. Fix the
  field order in `LevenbergMarquardtMultiDimensionFitterTest`, and line 2967 to `var`.
- [x] Task 10. `integration` tests: scalar integrators and quadratures (every `integration/*Test` not ending in Done; validated: 1973 tests pass, checkstyle-test 0 for its files, Checkstyle/PMD/CPD/SpotBugs main 0, coverage ~94.0% line / 86.1% branch (random-test variance, see group note).
  `MatrixIntegratorTest`/`MatrixQuadratureTest`) _(java)_. Move the `MAX_EVALUATIONS` constants to the top. In
  `SimpsonIntegratorTest`, replace `TestIntegrator` with a `CALLS_REAL_METHODS` Mockito mock. In `IntegratorTest`,
  rename `comparePerformance` and convert lines 371-379.
- [x] Task 11. `integration` tests: matrix integrators (`integration/*MatrixIntegratorTest`, about 280 non-final Done; validated: 1973 tests pass, checkstyle-test 0 for its files, Checkstyle/PMD/CPD/SpotBugs main 0, coverage ~94.0% line / 86.1% branch (random-test variance, see group note).
  anonymous-listener parameters) _(java)_. Replace `TestIntegrator` in `SimpsonMatrixIntegratorTest`, and turn
  `SquareListener` into a lambda.
- [x] Task 12. `interpolation` tests (21 names; `RadialBasisFunctionInterpolatorTest` `interpolate_dimN…` → Done; validated: 1973 tests pass, checkstyle-test 0 for its files, Checkstyle/PMD/CPD/SpotBugs main 0, coverage ~94.0% line / 86.1% branch (random-test variance, see group note).
  `interpolate_whenDimN…`) _(java)_.
- [x] Task 13. `optimization` tests (81 names) _(java)_. Replace `OnIterationCompletedListener` implemented by the Done; validated: 1973 tests pass, checkstyle-test 0 for its files, Checkstyle/PMD/CPD/SpotBugs main 0, coverage ~94.0% line / 86.1% branch (random-test variance, see group note).
  test classes with `@Mock OnIterationCompletedListener` + `verify(listener, atLeastOnce()).onIterationCompleted(...)`.
  The function evaluators stay as method references.
- [x] Task 14. `polynomials` and `polynomials/estimators` tests (59 + 149 names) _(java)_. Test classes stop Done; validated: 1973 tests pass, checkstyle-test 0 for its files, Checkstyle/PMD/CPD/SpotBugs main 0, coverage ~94.0% line / 86.1% branch (random-test variance, see group note).
  implementing `PolynomialEstimatorListener`/`PolynomialRobustEstimatorListener`; use `@Mock` + `verify` for
  `onEstimateStart`/`onEstimateEnd`/`onEstimateNextIteration`/`onEstimateProgressChange`. Fix line 740 of
  `PROMedSPolynomialRobustEstimatorTest`.
- [x] Task 15. `robust` tests (63 names) _(java)_. Replace the `Test*RobustEstimatorListener` classes with Mockito Done; validated: 1973 tests pass, checkstyle-test 0 for its files, Checkstyle/PMD/CPD/SpotBugs main 0, coverage ~94.0% line / 86.1% branch (random-test variance, see group note).
  mocks stubbed through `thenAnswer` delegating to private static helpers, for example:
  ```java
  final var listener = mock(RANSACRobustEstimatorListener.class);
  when(listener.getTotalSamples()).thenReturn(NUM_SAMPLES);
  doAnswer(inv -> { estimateLine(inv.getArgument(0), inv.getArgument(1)); return null; })
          .when(listener).estimatePreliminarSolutions(any(), any());
  ```
  Also fix `FastRandomSubsetSelectorTest:37,60`, `SubsetSelectorTest:121` and `LMedSRobustEstimatorTest:118`.
- [x] Task 16. `roots` tests (49 names) _(java)_. Done; validated: 1973 tests pass, checkstyle-test 0 for its files, Checkstyle/PMD/CPD/SpotBugs main 0, coverage ~94.0% line / 86.1% branch (random-test variance, see group note).
- [x] Task 17. `signal/processing` tests (41 names) _(java)_. `Convolver1DTest` stops implementing Done; validated: 1973 tests pass, checkstyle-test 0 for its files, Checkstyle/PMD/CPD/SpotBugs main 0, coverage ~94.0% line / 86.1% branch (random-test variance, see group note).
  `Convolver1DListener` (use a `@Mock`), and line 342 becomes `var`. `KalmanFilterTest`: delete the `System.out`
  CSV output (lines 231–593). `AccelerationFileLoader` (test helper): nested `Data` field order and Javadoc.

### Group 4 — Missing test classes (Parallelizable: yes — new files only, in disjoint packages; depends on Group 3)

Each new class `<Type>Test` follows every test rule, ships with Javadoc, and is named per rule. Enums assert
`values()` and `valueOf(...)`; the exception asserts each constructor's message and cause. Abstract classes are
tested through `mock(<Type>.class, withSettings().useConstructor(...).defaultAnswer(CALLS_REAL_METHODS))`, covering
their concrete methods and every documented `@throws`.

- [x] Task 18. `integration` _(java)_ — 11 test classes added, validated: 2237 tests pass, checkstyle-test 0, Checkstyle/PMD/CPD/SpotBugs main 0, coverage 94.95% line / 87.72% branch:
  - `IntegratorTypeTest`, `QuadratureTypeTest`, `QuadratureTest`, `MatrixQuadratureTest`;
  - `{DoubleExponentialRule,ExponentialMidPoint,InfinityMidPoint,LowerSquareRootMidPoint,MidPoint,Trapezoidal,UpperSquareRootMidPoint}MatrixQuadratureTest`.
    Each asserts `next()` and `getType()`, and that its result converges to the scalar quadrature's result for a
    matrix of polynomials.
- [x] Task 19. `fitting`, `optimization`, `roots` abstract bases _(java)_ — implemented, 17 test classes / 177 tests added; validated: 2237 tests pass, checkstyle-test 0, Checkstyle/PMD/CPD/SpotBugs main 0, coverage 94.95% line / 87.72% branch:
  - `fitting`: `FitterTest`, `MultiDimensionFitterTest`, `MultiDimensionLinearFitterTest`, `MultiVariateFitterTest`,
    `SingleDimensionFitterTest`, `SingleDimensionLinearFitterTest`;
  - `optimization`: `OptimizerTest`, `SingleOptimizerTest`, `MultiOptimizerTest`, `BracketedSingleOptimizerTest`,
    `LineMultiOptimizerTest`, `DerivativeLineMultiOptimizerTest`;
  - `roots`: `RootEstimatorTest`, `SingleRootEstimatorTest`, `BracketedSingleRootEstimatorTest`,
    `DerivativeSingleRootEstimatorTest`, `PolynomialRootsEstimatorTest`.
- [x] Task 20. Root package, `interpolation`, `polynomials/estimators`, `robust`, `signal/processing` _(java)_: implemented, 14 test classes added (63 tests); validated: 2237 tests pass, checkstyle-test 0, Checkstyle/PMD/CPD/SpotBugs main 0, coverage 94.95% line / 87.72% branch.
  - root package: `MaximumLikelihoodEstimatorMethodTest`, `NumericalExceptionTest`;
  - `interpolation`: `BaseInterpolatorTest`, `BaseRadialBasisFunctionInterpolatorTest`,
    `InterpolatingPolynomialEstimatorTest`, `GaussianRadialBasisFunctionTest`;
  - `polynomials/estimators`: `PolynomialEstimatorTypeTest`, `PolynomialEvaluationTypeTest`, `PolynomialEvaluationTest`;
  - `robust`: `RobustEstimatorMethodTest`, `SubsetSelectorTypeTest`, `InliersDataTest`, `RobustEstimatorTest`;
  - `signal/processing`: `ConvolverEdgeMethodTest`.

### Group 5 — Final validation and documentation (Parallelizable: no — Task 22 records the numbers Task 21 measures; depends on Groups 2–4)

- [x] Task 21. Full gates _(java)_
  - [x] Task 21.1. Through `iru-gate-runner`:
    - `iru-java-test` (full suite);
    - `iru-java-coverage`: line and branch coverage must be ≥ the baseline measured before Group 2 (93.21% line /
      84.0% branch at #50);
    - `iru-java-code-quality`: Checkstyle main 0, PMD 0, CPD 0, SpotBugs 0.
  - [x] Task 21.2. `mvn checkstyle:checkstyle@checkstyle-test` reports 0. Run the scripted checks:
    - no `@Test` name outside the pattern;
    - no `implements .*Listener` on a test class other than function evaluators;
    - every public main type has a `*Test`.

    Fix any remainder in the owning file.
  - [x] Task 21.3. `mvn clean install -P '!extras'` passes, and `git diff develop -- src/main` shows no public or
    protected signature change (review with `git diff -w`).
- [x] Task 22. Update `CLAUDE.md` _(untagged, documentation)_
  - [x] Task 22.1. Add a "Code conventions" section. It points to `.claude/skills/iru-java-code-one-task/reference/`
    and states:
    - member order (with the note that method visibility order is not enforced by Checkstyle);
    - `final var` and type witnesses, with the allowed exceptions;
    - test names `method_whenCondition_expectedResult` and one behaviour per test (no `testGetSet*`);
    - Javadoc in tests;
    - Mockito for collaborators/callbacks, with function evaluators kept as real lambdas or classes;
    - one `*Test` per public type;
    - `final` parameters, `switch` expressions, no `System.out`.
  - [x] Task 22.2. Update the build notes: the Mockito agent `argLine`, the `checkstyle-test` execution and its
    command, the new `checkstyle.xml` modules, and the Checkstyle/PMD/CPD/SpotBugs baselines and coverage measured in
    Task 21, dated.
