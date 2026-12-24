# Implementation plan — Update `irurueta-sorting` to 1.5.0-SNAPSHOT

## Task summary

Source: GitHub issue #75 (https://github.com/albertoirurueta/irurueta-numerical/issues/75)
Base branch: develop
Evidence: none

Update the `irurueta-sorting` dependency from 1.4.2 to 1.5.0-SNAPSHOT.

Choices made on the user's behalf (challenge them in review):

- **No source or test changes**: the compiled classes of the published snapshot are identical to those of 1.4.2, so
  there is nothing to adapt and no new API to adopt.
- **`irurueta-algebra` and `irurueta-statistics` keep their versions**: they are already the snapshots that sorting
  1.5.0-SNAPSHOT is built with.

Follow-up, not part of this change: the sorting snapshot, like the other two, must be replaced by a final version before
releasing 1.9.0. `maven-enforcer-plugin` already fails a release build that forgets it.

Open clarifications: none

## Acceptance criteria coverage

| # | Criterion | Verification method | Covered by tasks | Evidence |
|---|---|---|---|---|
| 1 | "Update irurueta-sorting to 1.5.0-SNAPSHOT" | `mvn dependency:tree -Dincludes=com.irurueta` shows sorting 1.5.0-SNAPSHOT | Task 1.1, Task 3.1 | text |
| 2 | derived: the snapshot resolves from the POM alone, without a custom settings file | resolve into a temporary local repository without `com/irurueta` | Task 3.2 | text |
| 3 | derived: no regression | full unit test suite, same totals as the `develop` baseline and 0 failures | Task 3.3 | text |
| 4 | derived: the changelog, release notes and `CLAUDE.md` state the new version | manual: `grep` the version in the three files | Task 2 | none |

## Current code state

- `pom.xml:47-52` declares `irurueta-sorting` 1.4.2 (`compile`). Statistics is at 1.5.0-SNAPSHOT and algebra at
  1.8.0-SNAPSHOT since issue #72, which also added the `central-portal-snapshots` repository (`pom.xml:72-85`). The
  comment of that repository names only algebra and statistics.
- Published snapshot checked on 2026-12-24: `1.5.0-20261223.105908-27`. Compared with 1.4.2, only `pom.xml`,
  `pom.properties` and `build-info.properties` differ inside the jar. It uses statistics 1.5.0-SNAPSHOT in `test` scope
  only, so it adds no transitive dependency.
- `Sorter` / `SortingException` are used in `robust` (`WeightSelection`, `RobustEstimatorUtils`, and the MSAC, LMedS,
  PROSAC and PROMedS estimators) and in `WeightedPolynomialEstimator`; none of them needs changes.
- The developer's `~/.m2` holds a locally installed 1.5.0-SNAPSHOT, so a normal build there does not prove that the
  published one resolves: Task 3.2 covers it.
- Documentation naming the version: `CHANGELOG.md` `[Unreleased]` / `Changed`, `docs/modules/ROOT/pages/whats-new.adoc`
  `== 1.9.0 (unreleased)`, and `CLAUDE.md` `## irurueta dependencies`.
- `.secrets.baseline` and `build-info.properties` had uncommitted edits before this work started. They are not part of
  this change and must be neither committed nor discarded.
- Precedent: `.archive/implementation_plan_72.md`.

## Implementation steps

### Group 1 — `Parallelizable: yes`

- [x] Task 1. Update the dependency in `pom.xml` — `pom.xml` updated; no Java tests or coverage apply; full suite 2490 run, 0 failures, 0 errors, 1 skipped (same as baseline); no Java changes, so quality checks were not run; no license header added (none used for this file type).
  - [x] Task 1.1. Set `irurueta-sorting` to `1.5.0-SNAPSHOT`
  - [x] Task 1.2. Update the comment of the snapshots repository so it also names `irurueta-sorting` (120-character
    limit):
    ```xml
    <!-- Maven Central snapshots, needed while irurueta dependencies are consumed as SNAPSHOT -->
    ```
- [x] Task 2. Update the documentation — `CHANGELOG.md`, `whats-new.adoc`, `CLAUDE.md` updated; documentation only, so no tests, coverage or quality checks apply; no license header added (none used for these file types).
  - [x] Task 2.1. `CHANGELOG.md`, `[Unreleased]` / `### Changed`: add, after the algebra and statistics entry,
    "Updated `irurueta-sorting` to 1.5.0-SNAPSHOT (#75)."
  - [x] Task 2.2. `docs/modules/ROOT/pages/whats-new.adoc`, `== 1.9.0 (unreleased)`: add the matching `⬆️` bullet after
    the algebra and statistics one
  - [x] Task 2.3. `CLAUDE.md`, `## irurueta dependencies`: set sorting to 1.5.0-SNAPSHOT, and replace the final note
    with: algebra 1.8.0-SNAPSHOT needs statistics 1.5.0-SNAPSHOT (it uses `Copyable`), so upgrade both together, while
    sorting 1.5.0-SNAPSHOT uses statistics only in its own tests, so its version is independent

### Group 2 — `Parallelizable: no — verifies the result of Group 1`

- [x] Task 3. Verify the update (with `JAVA_HOME` set to a JDK 21) — all checks passed; verification only, so no license, Javadoc, coverage or quality steps apply.
  - [x] Task 3.1. Run `mvn test-compile` and `mvn dependency:tree -Dincludes=com.irurueta`; expect sorting
    1.5.0-SNAPSHOT, statistics 1.5.0-SNAPSHOT and algebra 1.8.0-SNAPSHOT — `test-compile` succeeded; the tree shows the three expected versions.
  - [x] Task 3.2. Resolve the `com.irurueta` artifacts without `--settings` into a temporary local repository, outside
    the project, that has no `com/irurueta` folder (`-Dmaven.repo.local=<temp-dir>`) — sorting `1.5.0-20261223.105908-27` downloaded from `central-portal-snapshots`.
  - [x] Task 3.3. Run the full test suite through the `iru-gate-runner` agent (`iru-java-test`); expect 0 failures, 0
    errors and the same totals as the baseline — 2490 run, 0 failures, 0 errors, 1 skipped.
  - [x] Task 3.4. Check `git diff`: only `pom.xml`, `CHANGELOG.md`, `whats-new.adoc`, `CLAUDE.md` and plan files belong to
    this change; leave `.secrets.baseline` and the generated `build-info.properties` out of any commit — confirmed; those two files differ only in timestamps and version metadata.
