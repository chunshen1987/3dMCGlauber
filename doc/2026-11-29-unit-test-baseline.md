# Unit-test baseline and related crashes

## Question and scope

Which unit tests fail before any new change, where do they fail, and do the
failures reflect production code or the tests? Related crashes found while
checking `CLAUDE.md` are included. No source or physics was changed.

## Setup and reproduction

The source under test is `c584368`; `src/`, `eps09/`, `tables/`, and
the CMake files are identical on branch `add-claude-md`, whose only local
changes are documentation. Environment: Linux 7.0.0-44-generic x86_64, GNU C++
15.2.0, CMake 4.2.3, default flags `-g -O3 -Wall -std=c++17`, asserts active.

```sh
repo=$PWD
scratch=$(mktemp -d)
cmake -S "$repo" -B "$scratch/build" -Dunittest=ON
cmake --build "$scratch/build" -j 8
mkdir "$scratch/run" && cd "$scratch/run"
ln -s "$repo/tables" "$repo/eps09" "$repo/test/test_input" .
bin=$scratch/build/src

for i in 1 2 3 4 5; do
    "$bin/unittest_Nucleus.e" -tc='Test generate nucleus configuratin'; echo $?
    "$bin/unittest_Nucleus.e" -tc='Test Woods-Saxon sampling'; echo $?
    "$bin/unittest_Quark.e" -tc='Test new variables in constructors'; echo $?
done

"$bin/3dMCGlb.e" 2 "$repo/input" 1 Projectile=d Target=Au; echo $?
"$bin/3dMCGlb.e" 2 "$repo/input" 1 Projectile=Au Target=Au; echo $?
"$bin/3dMCGlb.e" 10 "$repo/input" 1 useQuarks=0 Projectile=O Target=O; echo $?
"$bin/3dMCGlb.e" 10 "$repo/input" 1 useQuarks=0 Projectile=O Target=O \
    FSBaryonFluctStringBreaking=1 FSElectricQFluctStringBreaking=1; echo $?
```

Simulation runs use the [input](../input) defaults otherwise: 200 GeV, impact
parameter 0–20 fm, `2 <= Npart <= 500`, 0–100% centrality (`Nstrings` estimator,
so no calibration), Woods-Saxon nuclei, and the tracked quark tables at
`Q2=1` GeV². The Nucleus tests seed from the system random device.

## Results

Seven of the nine test executables pass. Each case of `unittest_Nucleus.e` (17)
and `unittest_Quark.e` (5) was run alone five times; the outcome was the same
every time. All cases passed except these three:

| Executable | Case | Exit status (5 of 5) |
| --- | --- | --- |
| `unittest_Nucleus.e` | Test generate nucleus configuratin | 139 (segfault) |
| `unittest_Nucleus.e` | Test Woods-Saxon sampling | 1 (failed check) |
| `unittest_Quark.e` | Test new variables in constructors | 134 (assertion abort) |

- **Deuteron segfault, production code.** gdb places it at
  [Nucleus.cpp](../src/Nucleus.cpp) line 522. `generate_deuteron_configuration`
  moves `nucleon1_ptr` into `nucleon_list_` and then dereferences it. The d+Au
  run above also segfaults (status 139); the Au+Au control exits 0.
- **Woods-Saxon check, test normalization.** The relative difference was
  195.913–195.915 in five runs. `sample_r_from_woods_saxon` returns one radius
  per nucleon, while the test normalizes by the number of calls, so the sampled
  sum is about A = 197 times the unit-normalized expectation.
- **Quark assertion, test input.** The test passes mass 1.234 with
  `p = (5, 0, -4, 3)`, which has zero invariant mass squared, so the mass-shell
  check in [Particle.h](../src/Particle.h) line 42 aborts as written.
- **`useQuarks=0` segfault, production code.** The default charge options crash
  (status 139); setting both string-breaking options to 1 exits 0. In
  [Glauber.cpp](../src/Glauber.cpp), the block at line 709 dereferences
  `get_proj_q()`, which is null without quarks.
- **`cache_tables=0` order.** By inspection, the `Nucleus` constructors read the
  quark samples before the `Glauber` constructor deletes the proton and neutron
  files, so regeneration happens only in a later run. Dipole samples are kept.
- **CI.** `test/run_all_UnitTests.sh` ends with `rm`, so its exit status does not
  reflect the test results.

## Validation and limitations

The segfault and abort agree with the
[minimum-bias table report](2026-11-28-minimum-bias-table.md), which saw them on
its own baseline. Only one compiler and machine were used. gdb confirmed the
locations of both production segfaults. `cache_tables=0` was
not run because it deletes tracked tables. A passing status does not imply
coverage: "Test rotate_nucleus" checks only `0.0 == 0.0`, and "Test recenter the
nucleus" operates on an empty nucleon list. No fixes were tested.
