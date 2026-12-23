# Implementation plan — Update `irurueta-algebra` to 1.8.0-SNAPSHOT

## Task summary

Source: GitHub issue #72 (https://github.com/albertoirurueta/irurueta-numerical/issues/72)
Base branch: develop
Evidence: none

Update the `irurueta-algebra` dependency from 1.7.0 to 1.8.0-SNAPSHOT.

Choices made on the user's behalf (challenge them in review):

- **`irurueta-statistics` moves from 1.4.2 to 1.5.0-SNAPSHOT in the same change.** It is required, not optional: algebra
  1.8.0-SNAPSHOT depends on statistics 1.5.0-SNAPSHOT, but this project declares statistics directly, so its own
  version wins. Keeping 1.4.2 breaks test compilation (`class file for com.irurueta.statistics.Copyable not found`).
- **The Central Portal Snapshots repository is declared in `pom.xml`**, with releases disabled, because Maven does not
  look for snapshots in Maven Central. Same `central-portal-snapshots` entry as the algebra 1.8.0-SNAPSHOT POM. It goes
  in `pom.xml` and not in `mvnsettings.xml` because the CI build and site steps do not pass that settings file.
- **`irurueta-sorting` stays at 1.4.2**: the ticket does not ask for it and the suite passes with it.
- **No source changes and no adoption of new statistics classes**: out of scope.

Follow-up, not part of this change: both SNAPSHOT versions must be replaced by final ones before releasing 1.9.0.

Open clarifications: none

## Acceptance criteria coverage

| # | Criterion | Verification method | Covered by tasks | Evidence |
|---|---|---|---|---|
| 1 | "Update irurueta-algebra to 1.8.0-SNAPSHOT version" | `mvn dependency:tree -Dincludes=com.irurueta` shows algebra 1.8.0-SNAPSHOT | Task 1.1, Task 3.1 | text |
| 2 | derived: the resolved irurueta dependencies are mutually compatible (statistics 1.5.0-SNAPSHOT) | `mvn test-compile` succeeds | Task 1.2, Task 3.1 | text |
| 3 | derived: the snapshots resolve from the POM alone, without a custom settings file | `mvn dependency:resolve` with an empty temporary local repository | Task 1.3, Task 3.2 | text |
| 4 | derived: no regression | full unit test suite: 2362 tests, 0 failures, 0 errors, 1 skipped (same as baseline) | Task 3.3 | text |
| 5 | derived: the changelog, release notes and `CLAUDE.md` state the new versions | manual: `grep` the versions in the three files | Task 2 | none |

## Current code state

- `pom.xml:41-58` declares, all `compile`: `irurueta-statistics` 1.4.2, `irurueta-sorting` 1.4.2, `irurueta-algebra`
  1.7.0. There is no `<repositories>` element, and `mvnsettings.xml` only holds credentials and signing properties.
- Published snapshots checked on 2026-12-23: algebra `1.8.0-20261223.124821-4`, statistics `1.5.0-20261223.131436-29`.
- Relevant changes in them:
  - algebra: `SingularValueDecomposer` range/nullspace getters throw `NotAvailableException` for rank/nullity 0, and
    `ArrayUtils` clamps the cosine when computing angles. `src/main` calls neither.
  - statistics: many new distributions and randomizers; accuracy fixes in `Gamma` and `ChiSqDist`, used by
    `StraightLineFitter`, `MultiVariateFitter` and the Levenberg-Marquardt fitters for chi-square probabilities.
- Trial in a scratch copy with the three POM edits below: compiles and passes the full suite (2362 tests, 0 failures,
  1 skipped), identical to the untouched `develop` baseline.
- `CLAUDE.md` `## irurueta dependencies` lists the versions and must stay in sync with `pom.xml`.
- `CHANGELOG.md` `[Unreleased]` has `Added` and `Fixed` but no `Changed`; `docs/modules/ROOT/pages/whats-new.adoc` has a
  `== 1.9.0 (unreleased)` section.
- Open PR #71 edits the same three documentation files, so a small text conflict is possible for whichever merges last.

## Implementation steps

### Group 1 — `Parallelizable: yes`

- [x] Task 1. Update the dependencies in `pom.xml`
  - [x] Task 1.1. Set `irurueta-algebra` to `1.8.0-SNAPSHOT`
  - [x] Task 1.2. Set `irurueta-statistics` to `1.5.0-SNAPSHOT`
  - [x] Task 1.3. Add a `<repositories>` element right after `</dependencies>`:
    ```xml
    <repositories>
        <!-- Maven Central snapshots, needed while irurueta-algebra and irurueta-statistics are consumed as SNAPSHOT -->
        <repository>
            <id>central-portal-snapshots</id>
            <name>Central Portal Snapshots</name>
            <url>https://central.sonatype.com/repository/maven-snapshots/</url>
            <releases>
                <enabled>false</enabled>
            </releases>
            <snapshots>
                <enabled>true</enabled>
            </snapshots>
        </repository>
    </repositories>
    ```
  - Done: `pom.xml` edited; no tests or code changes. Verified by Group 2.
- [x] Task 2. Update the documentation
  - [x] Task 2.1. `CHANGELOG.md`: under `[Unreleased]`, add a `### Changed` section between `Added` and `Fixed`: updated
    `irurueta-algebra` to 1.8.0-SNAPSHOT and `irurueta-statistics` to 1.5.0-SNAPSHOT, which it requires (#72)
  - [x] Task 2.2. `docs/modules/ROOT/pages/whats-new.adoc`: add the matching `⬆️` bullet to `== 1.9.0 (unreleased)`
  - [x] Task 2.3. `CLAUDE.md`, `## irurueta dependencies`: set the two new versions; say that SNAPSHOT versions (binaries
    and sources) come from the Central Portal Snapshots repository declared in `pom.xml`; replace the final note with:
    algebra 1.8.0-SNAPSHOT needs statistics 1.5.0-SNAPSHOT (it uses `Copyable`), so upgrade both together, while
    sorting 1.4.2 asks for statistics 1.4.2 and works with the version declared here
  - Done: `CHANGELOG.md`, `whats-new.adoc`, `CLAUDE.md` updated.

### Group 2 — `Parallelizable: no — verifies the result of Group 1`

- [x] Task 3. Verify the update
  - [x] Task 3.1. Run `mvn test-compile` and `mvn dependency:tree -Dincludes=com.irurueta`; expect algebra
    1.8.0-SNAPSHOT, statistics 1.5.0-SNAPSHOT and sorting 1.4.2
  - [x] Task 3.2. Resolve the `com.irurueta` artifacts into an empty temporary local repository outside the project
    (`-Dmaven.repo.local=<temp-dir>`) without `--settings`, to prove a clean CI machine can build
  - [x] Task 3.3. Run the full test suite through the `iru-gate-runner` agent (`iru-java-test`); expect 2362 tests, 0
    failures, 0 errors, 1 skipped
  - [x] Task 3.4. Check `git diff`: only `pom.xml`, `CHANGELOG.md`, `whats-new.adoc`, `CLAUDE.md` and plan files change;
    leave the generated `build-info.properties` out of the commit if it shows up
  - Done: tree shows algebra 1.8.0-SNAPSHOT, statistics 1.5.0-SNAPSHOT, sorting 1.4.2; the `com.irurueta` artifacts
    resolved without `--settings` into a local repository holding a copy of the cache minus `com/irurueta`; 2362 tests
    (1049 + 1313 in two parallel runs), 0 failures, 0 errors, 1 skipped; coverage 95.28% line / 88.23% branch;
    Checkstyle, PMD, SpotBugs 0; full build (`install`) succeeds; `build-info.properties` restored.
