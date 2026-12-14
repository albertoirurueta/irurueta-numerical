# Implementation plan — Document reuse of irurueta dependencies in `CLAUDE.md`

## Task summary

Source: GitHub issue #58 (https://github.com/albertoirurueta/irurueta-numerical/issues/58)
Base branch: develop
Evidence: none

Add a section to `CLAUDE.md` that tells Claude Code to check the source code of the `com.irurueta` dependencies
(`irurueta-algebra`, `irurueta-statistics`, `irurueta-sorting`) before implementing an algorithm or utility, and to
reuse an existing irurueta implementation instead of reimplementing it. The section explains that those sources are
published on Maven Central as `-sources.jar` artifacts and how to obtain them, and lists the irurueta dependencies
declared in `pom.xml` with version and scope. The project overview's "likely siblings checked out separately" wording
is replaced. Mirrors albertoirurueta/irurueta-sorting#30.

Choices made on the user's behalf (challenge them in review):

- **New `## irurueta dependencies` section placed after `## Architecture`** (the last section today), as in
  irurueta-sorting: reuse is a design decision taken before writing code, so it sits next to the architecture
  description. Its wording follows the sorting section so both repositories read the same.
- **Download command is `mvn dependency:resolve-sources -DincludeGroupIds=com.irurueta`** (the one irurueta-sorting
  documents) rather than the issue's `dependency:sources` example: same effect, limited to irurueta artifacts, and
  consistent across repositories. `unzip -l` / `unzip -p` read the jars without extracting them.
- **Reuse applies to dependencies already declared**: the section must not encourage new dependencies; the rule
  "No new runtime dependency" in `.claude/skills/iru-java-code-one-task/reference/code-style.md:151` stays
  authoritative.
- **Per-library examples of what to reuse**, drawn from what this repository already imports, so the instruction is
  concrete (matrices/decompositions, distributions/randomizers, sorting/median).
- **Documentation-only change**: no source, test, `pom.xml` or Antora change; no CHANGELOG entry, since `CLAUDE.md` is
  contributor tooling, not part of the library.

Open clarifications: none

## Acceptance criteria coverage

| # | Criterion | Verification method | Covered by tasks | Evidence |
|---|---|---|---|---|
| 1 | "`CLAUDE.md` has a section about irurueta dependencies instructing to consult their source code and reuse existing implementations instead of reimplementing them." | manual: read the new section in `CLAUDE.md` | Task 1.1, Task 1.2 | none |
| 2 | "The section says the sources are available in Maven Central and how to obtain them for the version declared in `pom.xml`." | manual: read the section; run the documented command and check the three `-sources.jar` files are in `~/.m2` | Task 1.3, Task 3 | none |
| 3 | "The section lists `irurueta-algebra`, `irurueta-statistics` and `irurueta-sorting` with their version and scope as currently declared in `pom.xml`." | manual: compare the list against `grep -A3 '<groupId>com.irurueta' pom.xml` | Task 1.4, Task 3 | none |
| 4 | "The project overview no longer says the dependencies are \"likely siblings checked out separately\"." | manual: `grep -n "siblings" CLAUDE.md` returns nothing | Task 2, Task 3 | none |

## Current code state

- `CLAUDE.md` sections: `## Project overview` (line 5), `## Build and test commands` (13, with `###` baselines),
  `## Code conventions` (129), `## Architecture` (157, last section, with `### Package map` and
  `### Common patterns to know before editing`). None mentions reusing dependency code.
- `CLAUDE.md:9-11` (overview): "depends on `irurueta-algebra`, `irurueta-statistics`, and `irurueta-sorting` (also
  `com.irurueta` artifacts, likely siblings checked out separately)."
- `pom.xml:41-58` declares, all `<scope>compile</scope>`: `irurueta-statistics` 1.4.2, `irurueta-sorting` 1.4.2,
  `irurueta-algebra` 1.7.0. Transitively, algebra 1.7.0 and sorting 1.4.2 both depend on statistics 1.4.2 (no other
  irurueta artifact).
- Current usage (files importing): algebra main 79 / test 60 (`Matrix`, `Complex`, `Utils`, `ArrayUtils`,
  `SingularValueDecomposer`, `LUDecomposer`, `GaussJordanElimination`, `AlgebraException`, `WrongSizeException`);
  statistics main 5 / test 127 (`UniformRandomizer`, `GaussianRandomizer`, `NormalDist`, `ChiSqDist`, `Gamma`,
  `MultivariateNormalDist`, `MaxIterationsExceededException`); sorting main 7 / test 10 (`Sorter`,
  `SortingException`).
- `~/.m2/repository/com/irurueta/<artifactId>/<version>/` already holds the `-sources.jar` for all three versions,
  confirming publication on Maven Central.
- Precedent: `../irurueta-sorting/CLAUDE.md` `## irurueta dependencies` (from irurueta-sorting#30, plan posted on
  that issue) — intro sentence, three rule bullets, sources paragraph with a `bash` block, dependency list with a
  keep-in-sync reminder.

## Implementation steps

### Group 1 — `Parallelizable: no — Task 1 and Task 2 both edit CLAUDE.md`

- [x] Task 1. Add the `## irurueta dependencies` section at the end of `CLAUDE.md`, after `## Architecture`
  - [x] Task 1.1. Open with one sentence: this library belongs to the `com.irurueta` family, so the source code of its
    irurueta dependencies must be taken into account: reuse what already exists there instead of reimplementing it.
  - [x] Task 1.2. Add the rules as bullets (same wording as irurueta-sorting):
    - Before implementing an algorithm, data structure or utility, search the sources of the declared irurueta
      dependencies for an existing implementation.
    - When one covers the need, reuse it (call it, extend it) instead of reimplementing it here.
    - Adding a new irurueta dependency (or any other) is a decision to raise with the user, consistent with "no new
      runtime dependency" in `.claude/skills/iru-java-code-one-task/reference/code-style.md`.
  - [x] Task 1.3. Explain where the sources are: published on Maven Central as `<artifactId>-<version>-sources.jar`
    next to each binary under group `com.irurueta`; download them for the exact versions in `pom.xml`; they land in
    `~/.m2/repository/com/irurueta/<artifactId>/<version>/` and can be read without extracting:
    ```bash
    mvn dependency:resolve-sources -DincludeGroupIds=com.irurueta
    unzip -l ~/.m2/repository/com/irurueta/<artifactId>/<version>/<artifactId>-<version>-sources.jar
    unzip -p ~/.m2/repository/com/irurueta/<artifactId>/<version>/<artifactId>-<version>-sources.jar <path>
    ```
  - [x] Task 1.4. List the current irurueta dependencies, "keep in sync with `pom.xml` when one is added, removed,
    upgraded or rescoped", each with version-as-declared, scope and what to look for there:
    - `com.irurueta:irurueta-algebra` 1.7.0, compile — `Matrix`, `Complex`, `Utils`/`ArrayUtils`, decompositions
      (`LUDecomposer`, `SingularValueDecomposer`, ...) and linear solvers (`GaussJordanElimination`).
    - `com.irurueta:irurueta-statistics` 1.4.2, compile — distributions (`NormalDist`, `ChiSqDist`,
      `MultivariateNormalDist`), `Gamma`, randomizers (`UniformRandomizer`, `GaussianRandomizer`, used by tests).
    - `com.irurueta:irurueta-sorting` 1.4.2, compile — `Sorter` (sorting, median/selection).
    - Note: algebra and sorting depend transitively on the same `irurueta-statistics` 1.4.2.
  - [x] Task 1.5. Keep lines within 120 characters and match the existing bullet style of `CLAUDE.md`.
- [x] Task 2. Fix the project overview in `CLAUDE.md:9-11`: replace "(also `com.irurueta` artifacts, likely siblings
  checked out separately)" with a pointer such as "(also `com.irurueta` artifacts; their sources are on Maven
  Central, see [irurueta dependencies](#irurueta-dependencies))", reflowing the paragraph to ≤120 characters.

### Group 2 — `Parallelizable: yes` (single task)

- [x] Task 3. Verify the documented facts
  - [x] Task 3.1. Run `mvn -q dependency:resolve-sources -DincludeGroupIds=com.irurueta` and check the three
    `-sources.jar` files exist under `~/.m2/repository/com/irurueta/`.
  - [x] Task 3.2. Run `unzip -l` on the algebra sources jar and check `com/irurueta/algebra/Matrix.java` is listed
    (validates the documented read command).
  - [x] Task 3.3. Compare the list in the new section against `grep -A3 '<groupId>com.irurueta' pom.xml` (artifact,
    version, scope).
  - [x] Task 3.4. `grep -n "siblings" CLAUDE.md` returns nothing; `awk 'length > 120' CLAUDE.md` returns nothing.
