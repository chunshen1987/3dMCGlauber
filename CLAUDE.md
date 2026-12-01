# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

Rules for scientific changes, investigation reports (`doc/`), and commit sign-offs are in AGENTS.md:

@AGENTS.md

## Build

```sh
./get_LHAPDF.sh                              # once; builds LHAPDF into LHAPDF_Lib/ and downloads CT10nnlo
cmake -S . -B build -Dunittest=ON            # unittest defaults to OFF
cmake --build build -j8                      # binaries land in build/src/
cmake --build build -j8 --target 3dMCGlb.e   # main program only
```

- LHAPDF is needed only by `Metropolis.e` and `Metropolis_for_dipole.e`, but a full build includes them.
- `make install` writes into the source tree: executables to the repo root, the library to `lib/`, unit tests to `test/`. Binaries in the root may therefore be stale; use the ones in the build directory when checking a change.
- `compile.sh` reformats all of `src/`, wipes `build/`, builds, installs, and deletes `build/`. Use the CMake commands for incremental work.
- `./formatCode.sh` runs clang-format (repo `.clang-format`) over all of `src/`, including `doctest.h`. For a small change, run `clang-format -i -style=file` on the files you touched.
- The README says C++11; the build requires C++17. `NDEBUG` is not set, so `assert`s are active.

## Tests

Unit tests use doctest (`src/doctest.h`), one executable per class: `src/<Class>_UnitTest.cpp` becomes `unittest_<Class>.e`. New ones must be added to both the target list and the `install` list in `src/CMakeLists.txt`.

Run them from a scratch directory that has `test_input` (from `test/`), `eps09/`, and `tables/` linked in, because paths are relative to the working directory and some tests write output files:

```sh
mkdir -p /path/to/run && cd /path/to/run
ln -s $REPO/tables $REPO/eps09 $REPO/test/test_input .
$REPO/build/src/unittest_Nucleus.e -ltc                         # list test cases
$REPO/build/src/unittest_Nucleus.e -tc='Test shift the nucleus' # run one test case
```

CI (`.github/workflows/BuildTest.yml`) installs and runs `test/run_all_UnitTests.sh`, which links `eps09/` and `tables/` into `test/` while it runs and fails if any test fails or none are installed.

All unit tests pass; `doc/2026-11-29-unit-test-baseline.md` records earlier failures and their causes.

- doctest splits `-tc` at commas, and a filter that matches nothing exits 0: use wildcards and check the test count.

## Running

```sh
3dMCGlb.e nev [input_file] [seed] [param=value ...]
3dMCGlb.e 20 $REPO/input 12345 Projectile=O Target=O batch_density_output=0
```

- Overrides are read from the fourth argument on, so the input file and seed must be given first. A nonzero seed overrides `seed` in the input file; 0 keeps it; -1 uses the system random device.
- Run from a directory containing `tables/`. If quark samples must be generated, it also needs `Metropolis.e` / `Metropolis_for_dipole.e` (called as `./Metropolis.e` through `std::system`) and, for Au or Pb, `eps09/`.
- **`cache_tables=0` runs `rm -fr` on `tables/{proton,neutron}_valence_quark_samples*`.** The path is relative to the working directory, so running from the repo root, or with `tables` symlinked to it, deletes tracked files. Run elsewhere with a copy of `tables/`. The run then regenerates the tables it needs through `./Metropolis.e` (about 9 minutes for p+Au) and exits before deleting anything if that executable is missing. All variants (including other `Q2`) are deleted, but only those for the current nuclei and `Q2` are rebuilt.
- `Q2` other than 1 uses its own quark tables (`..._Q2_<Q2>.dat`), generated through `./Metropolis.e A Q2` if missing. The tracked tables are for `Q2=1`; the dipole table does not depend on it.
- `*.dat` is gitignored, but the quark sample tables are tracked. Nucleus configuration files (`tables/*.bin.in`) are not; get them with `tables/download_nucleusTables.sh`, run inside `tables/`. They are read only with `nucleon_configuration_from_file=1` (variant chosen by `light_nucleus_option`); otherwise nuclei, including light ones, use Woods-Saxon. Deuterons differ: unpolarized ones use Hulthén, and polarized ones read their file regardless of the flag.
- `batch_density_output=1` (the `input` default) appends each event's profiles as raw float32 to one file per observable (1D eta files: the eta grid, then one row per event; nothing is averaged; energy and charges outside the eta grid are not included); `0` writes `strings_event_N.dat`, `binaryCollisions_`, `participants_`, and `spectators_event_N.dat` per event. `only_event_statistics=1` skips density and string output. Every run writes `events_summary.dat` and `rapidity_shift.dat`.
- A centrality range narrower than 0–100% (`cenMin`/`cenMax`) uses 50,000 calibration events, cached in `minimum_bias_collisions.dat` or `minBiasTableFile`. Generation uses OpenMP threads (`OMP_NUM_THREADS`; `-Dopenmp=OFF` disables it) with one `Random` stream per block of 20 events, set by the seed and block index: the table does not depend on the thread count, and the production RNG is untouched, so generating and loading runs give the same events. Use the same saved table when comparing seeds. Tables are not invalidated when nuclear or parton input tables change; choose a new path then. The header stores every parameter except the `excluded` set in `EventGenerator.cpp`: add new parameters there if they do not affect string counts.

## Architecture

All code is in namespace `MCGlb`. `main` → `EventGenerator` (parameters, RNG, centrality selection, event loop, output) → `Glauber` (physics of one event) → `MakeDensity` (strings to Gaussian-smeared density profiles and eccentricities).

Each event in `EventGenerator::generate_events` goes through these `Glauber` steps, and the order of 1–4 matters because they consume the shared RNG and mutate nucleon state (5 only reads):

1. `make_nuclei`: sample both `Nucleus` configurations, boost them, sample the impact parameter, and shift the nuclei by ±b/2.
2. `make_collision_schedule`: test every nucleon pair with `hit()` and build a time-ordered `std::set` of `CollisionEvent`s. `hit()` draws its random number before the distance cut so that the cut does not change the RNG stream.
3. `decide_QCD_strings_production`: sample valence quarks and soft partons, then assign how many strings each collision produces (order set by `QCD_string_production_mode`). Its return value, `Nstrings`, is the centrality estimator, so events are accepted or rejected here, before any string is made.
4. `perform_string_production` (accepted events only): walk the schedule in time, propagate nucleons, pair partons, apply rapidity loss (`rapidity_loss_method`, `evolve_QCD_string_mode`), and reschedule the pair's later collisions. It then assigns baryon and electric charge to strings or remnants (with an `FS...FluctStringBreaking` flag at 0 that charge follows its parton, and remnants take only partons in no string; at 1 the nucleon's charge is shared using `FSbaryonInStringProb` or `FSelectricChargeInStringProb`), and calls `produce_remnant_strings`.
5. `prepare_output_QCD_strings`: flatten normal and remnant strings into rows, recentered on the string center of mass. Remnant strings are output only when `useQuarks > 0`. Skipped with `only_event_statistics=1`. `useQuarks=0` is not a main running mode and has deferred known issues ("Open issues" in `doc/2026-11-29-usequarks-cache-tables.md`). Set `FSBaryonFluctStringBreaking` and `FSElectricQFluctStringBreaking` to 0, because charges put on remnants (either flag at 1) are lost from the output. Some wounded nucleons also get no string, so charge is not fully conserved for large nuclei.

Things to know across files:

- The projectile moves in +z and is the **right** end of a string; the target moves in −z and is the **left** end. With quarks on, a normal string's output endpoints (`x_l`, `x_r`) are the nucleon position plus that quark's offset, and its center is the collision point plus the mean of the two offsets. Remnant strings have no quark pointers; their endpoints are the bare nucleon position.
- The string row is a positional array. `prepare_output_QCD_strings`, the header in `output_QCD_strings`, `MakeDensity.cpp`, and downstream readers (including MUSIC) must agree on the columns; keep the order when adding any.
- `Particle` is the base of `Nucleon` and `Quark`; a `Nucleus` with `A_ == 0` is treated as a color dipole (photon-like projectile) and reads the dipole quark table. Nuclear PDF quark tables exist only for A = 197 and 208; every other nucleus uses the free-nucleon tables.
- `Parameters` wraps the string-valued `ParametersMap` with typed getters and defaults; `getParam(name, default)` reads parameters without a dedicated getter. Unknown names are accepted silently, so check spelling. Document new parameters in `input`.
- Event production uses one `RandomUtil::Random` (mt19937) shared through `EventGenerator`, so adding or removing a draw changes every later event for a given seed.
- Minimum-bias calibration threads each use a `Glauber::clone` with its own nuclei and RNG, and share the (read-only) quark and configuration tables and `Parameters`. New `Glauber` members must be added to the private clone constructor, and code reached from steps 1–3 must not write shared or static state.
- `src/Sample*Metropolis.cpp` are standalone programs that produce the quark x tables; `eps09/` supplies the nuclear PDF corrections they use.
