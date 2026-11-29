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
    "$bin/unittest_Nucleus.e" -tc='*null string junction flag'; echo $?
    "$bin/unittest_Nucleus.e" -tc='*positive string junction flag'; echo $?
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
every time. All cases passed except these five:

| Executable | Case | Exit status (5 of 5) |
| --- | --- | --- |
| `unittest_Nucleus.e` | Test generate nucleus configuratin | 139 (segfault) |
| `unittest_Nucleus.e` | Test Woods-Saxon sampling | 1 (failed check) |
| `unittest_Nucleus.e` | Test particle baryon, charge & strange number with null string junction flag | 1 (failed check) |
| `unittest_Nucleus.e` | Test particle baryon, charge & strange number with positive string junction flag | 1 (failed check) |
| `unittest_Quark.e` | Test new variables in constructors | 134 (assertion abort) |

- **Deuteron segfault, production code.** gdb places it at
  [Nucleus.cpp](../src/Nucleus.cpp) line 522. `generate_deuteron_configuration`
  moves `nucleon1_ptr` into `nucleon_list_` and then dereferences it. The d+Au
  run above also segfaults (status 139); the Au+Au control exits 0.
- **Woods-Saxon check, test normalization.** The relative difference was
  195.913–195.915 in five runs. `sample_r_from_woods_saxon` returns one radius
  per nucleon, while the test normalizes by the number of calls, so the sampled
  sum is about A = 197 times the unit-normalized expectation.
- **Baryon and charge checks, test setup (by inspection).** The quark sums are
  zero. `sample_valence_quarks_inside_nucleons` samples only wounded nucleons,
  and these tests never wound any.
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
nucleus" operates on an empty nucleon list.

An earlier revision of this report listed the two string-junction cases as
passing. doctest splits `-tc` at commas, so the filter matched nothing and exited
0. Use a wildcard for those names and check that the summary counts a test.

## Follow-up: deuteron fix

`generate_deuteron_configuration` now sets the charge before moving the pointer.
It makes the same random draws, and `generate_nucleus_3d_configuration`
reassigns the charges afterward, so no approximation is introduced. The baseline
binary was `d851b15` (same source as `c584368`), built with the flags above.

- `unittest_Nucleus.e` now runs to completion. The deuteron checks pass, including
  opposite nucleon positions. "Test generate nucleus configuratin" still fails,
  at its Au check `get_nucleon_minimum_distance() == 0.9`: the test sets no
  `d_min`, and the `Parameters` default is 0. The other three Nucleus failures and
  the Quark abort are unchanged.
- d+Au, Au+d, and d+d each completed 200 events for seeds 1, 2, and 3
  (`batch_density_output=0`). A 50-event d+Au run repeated with seed 7 gave
  identical `.dat` output.
- 1000 d+Au events for each of the same seeds (`only_event_statistics=1`) all
  satisfied `2 <= Npart <= 199` and participant protons plus neutrons = `Npart`.
- Au+Au and O+O, 20 events each with seed 7 and `batch_density_output=0`, gave
  identical `.dat` output before and after (SHA-256 over all files).

Polarized deuterons were not validated: `DeuteronPol0Configs.bin.in` was absent,
and a missing file exits with status 1 rather than falling back to Hulthén. The
d+Au `Npart` distribution was not compared with a reference.

## Follow-up: unit-test fixes

Only test code changed (`src/Nucleus_UnitTest.cpp`, `src/Quark_UnitTest.cpp`), on
top of `0262b92`; the model and its defaults are untouched.

- "Test generate nucleus configuratin" sets `d_min=0.9` fm explicitly and checks
  that the `Parameters` default is 0.
- "Test Woods-Saxon sampling" normalizes per nucleon, requires A radii per call,
  and compares the mean radius with the numerical expectation. The relative
  tolerance is 0.001 (about 0.005 fm). With about 2e7 radii the statistical error
  on the mean is of order 3e-4 fm, so the tolerance leaves a wide margin.
- The string-junction cases wound every nucleon and use 200 GeV beams. They
  previously used 1 GeV, below the two-nucleon mass, where the beam rapidity is
  undefined. They check baryon number, charge, and strangeness per nucleon and
  in total, and which partons carry the baryon number. The tolerance is 1e-12 per
  nucleon because the quark charges are thirds.
- "Test new variables in constructors" uses on-shell input (mass 4,
  `p = (5, 0, 0, 3)`) and checks the mass.

All nine executables passed 20 of 20 runs; the tests that seed from the system
device used a new seed each time. Deliberate faults in a copy of the source each
made the relevant case fail: dropped junction baryon number, valence baryon
number 1/2, wrong neutron quark charge, proton Woods-Saxon radius 2% larger, one
nucleon radius not sampled, `d_min` ignored, and a wrong mass in the massive
constructor.

The other production
problems listed under Results were addressed later; see the
[useQuarks and cache_tables report](2026-11-29-usequarks-cache-tables.md).

## Follow-up: CI test script

`test/run_all_UnitTests.sh` now returns a failure if any executable fails or none
are installed. It also links `tables/` next to `eps09/`: without it,
`unittest_Nucleus.e` exits in `test/` with "Can not generate
tables/proton_valence_quark_samples_NPDFAu.dat", which the old script hid by
returning 0.

The script was run after the CI build and install commands in an isolated copy
of the tracked files (without `utilities/`), with `TERM` unset and an existing
LHAPDF build. All nine executables passed with status 0, also when called from
another directory. A stub that exits 1, a stub that segfaults, and a missing set
of executables each gave status 1, and no links were left behind. The GitHub
workflow itself was not run.

## Follow-up: recenter and rotation tests

On top of `13d62f2`, two cases that verified nothing were replaced in
`src/Nucleus_UnitTest.cpp`. Only test code changed.

- "Test recenter the nucleus" generates p, d, and Au, shifts each in space and
  time, and checks that recentering restores every nucleon position, puts the
  mean position at the origin, and leaves the time unchanged.
- "Test rotate_nucleus" compares `rotate_nucleus_phiOnly`, `rotate_nucleus`, and
  `rotate_nucleus_3D` for Au with composed single-axis rotations: Rz(phi),
  Rz(phi) Ry(theta), and Rx(phi) Rz(theta) Rx(gamma). It covers four values of
  each angle, zero angles, and unchanged time, and checks that the transverse
  polarization rotation takes +z to +y.

The tolerance is 1e-12 fm, above double-precision rounding for positions of order
10 fm. `unittest_Nucleus.e` passed 50 of 50 runs with new seeds. Thirteen
deliberate faults in a copy of the source (five in recentering, one in
`rotate_nucleus_phiOnly`, three in `rotate_nucleus`, four in
`rotate_nucleus_3D`) each made the relevant case fail, and an unmodified control
passed. The angle distributions drawn in `generate_nucleus_3d_configuration` are
not tested.
