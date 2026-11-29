# useQuarks=0 crash and cache_tables=0 ordering

## Question and scope

Fix two problems recorded in the
[unit-test baseline report](2026-11-29-unit-test-baseline.md): the segfault with
`useQuarks=0` and default charge options, and `cache_tables=0` deleting the quark
tables after they were loaded. Both changes are in
[Glauber.cpp](../src/Glauber.cpp).

## Setup and reproduction

The baseline is `906ac73` with the changes described here. Environment: Linux
7.0.0-44-generic x86_64, GNU C++ 15.2.0, CMake defaults `-g -O3 -Wall -std=c++17`
with `-Dunittest=ON`. Simulations use the [input](../input) defaults (200 GeV,
0-20 fm, `2 <= Npart <= 500`, 0-100% centrality so no calibration, Woods-Saxon
nuclei, `Q2=1` GeV²) with the overrides below, from a scratch directory with a
copy of `tables/`.

```sh
# crash and conservation (seeds 1, 2, 3; O+O, Au+Au, p+Au, d+Au)
3dMCGlb.e 20 $repo/input 1 Projectile=O Target=O useQuarks=0 batch_density_output=0
# unchanged paths: compare all .dat output with the baseline binary
3dMCGlb.e 20 $repo/input 7 Projectile=Au Target=Au batch_density_output=0
# table regeneration (needs ./Metropolis.e, and eps09/ for Au and Pb)
3dMCGlb.e 5 $repo/input 1 Projectile=O Target=O cache_tables=0 batch_density_output=0
```

Conservation compares the sums of the baryon and electric-charge columns in
`strings_event_*.dat` with the participant counts in `events_summary.dat`.

## Changes

- **`useQuarks=0`.** Each nucleon's whole baryon number and electric charge go to
  the end of one randomly chosen string of that nucleon (right for the
  projectile, left for the target). No charge goes to remnants, because remnant
  strings are not output in this mode. This is a new modeling choice. It applies
  only with `useQuarks=0` and only to a charge whose
  `FS...FluctStringBreaking` flag is 0.
- **`cache_tables=0`.** The proton and neutron tables are removed before the nuclei
  are constructed, so the same run regenerates and uses them. If `./Metropolis.e`
  is not executable, the run exits with status 1 and keeps the tables.

## Results

- `useQuarks=0` runs complete for all four systems and three seeds, also in batch
  mode, with finite output. Valgrind reported no errors for three O+O events.
- O+O conserves both charges in each of 200 events (seed 1), and in total for
  seeds 1-3.
- Larger systems lose charge, because some wounded nucleons get no string. An
  instrumented copy (50 events, seed 1) gave:

| System | Mode | Wounded | Without a string | Baryon number in output |
| --- | --- | --- | --- | --- |
| O+O | `useQuarks=0` | 528 | 0 | 528 |
| d+Au | `useQuarks=0` | 372 | 52 | 320 |
| Au+Au | `useQuarks=0` | 5822 | 90 | 5732 |
| O+O | `useQuarks=1` | 476 | 0 | 476 |
| d+Au | `useQuarks=1` | 444 | 0 | 444 |
| Au+Au | `useQuarks=1` | 5778 | 0 | 5778 |

  In the `useQuarks=0` rows, 1, 54, and 281 scheduled pairs never produce their
  string, while other pairs produce more strings than scheduled. The unmodified
  baseline shows the same with both `FS` flags at 1 (d+Au, 50 events: 359
  scheduled, 496 produced), so this comes from the existing collision
  rescheduling, not from this change. It was not fixed and the cause was not
  traced further.
- With `useQuarks=0` and an `FS` flag at 1, most of that charge is assigned to
  remnants and missing from the output (O+O, 50 events: baryon number 57 of 481
  with both flags at 1). This is unchanged.
- Output is identical (SHA-256 over all `.dat` files, 20 events, seed 7) before
  and after for Au+Au, O+O, and d+Au with default flags, Au+Au with the baryon
  flag, O+O with both flags, and O+O with `useQuarks=0` and both flags.
- `cache_tables=0` without `Metropolis.e` exits with status 1 and the tables are
  intact. With `useQuarks=0` nothing is deleted. O+O regenerates its tables in
  about 14 s, and a following `cache_tables=1` run with the same seed gives
  identical string output, so the first run used the new tables.
- p+Au with `cache_tables=0` regenerates the free-nucleon and Au tables (553 s in
  total) and completes; the following `cache_tables=1` run is also identical.

## Validation and limitations

All nine unit-test executables pass. There is no unit test for `Glauber`, so these
checks are simulation runs. One compiler and machine were used. Pb tables, the
dipole projectile, and polarized deuterons were not run. The Au and Pb tables
that a run does not need are deleted but not rebuilt, as before, and the dipole
table is never deleted. The contents of regenerated tables were not compared with
the tracked ones. The nucleon-mode scheduling loss above remains open.

## Open issues

`useQuarks=0` is not a main running mode, so the items below are deferred. The
code is in [Glauber.cpp](../src/Glauber.cpp), marked with `TODO` at the first and
second locations:

1. **Lost and duplicated strings** (`update_collision_schedule`). After a
   collision, the pair's later collisions are rescheduled. Some scheduled pairs
   never produce their string and others produce more than scheduled, so some
   wounded nucleons have no string and their charge is missing (table above).
   The number and placement of strings are affected too, not only the charges.
   The cause is not known. A lead, not tested: nucleon mode applies the full
   rapidity loss to the nucleons in `perform_string_production`, while quark mode
   shifts them by only 0.1%, so the recomputed collision points in
   `create_a_collision_event` can differ much more. A pair whose new collision
   time is not in the future is dropped there, and `update_collision_schedule`
   does not exclude pairs that already collided.
   To reproduce: d+Au, `useQuarks=0`, seed 1, and compare the number of rows in
   `strings_event_*.dat` with the scheduled strings. A fix would change event
   dynamics in this mode.
2. **Charge assignment is a placeholder** (`!sample_valence_quark` branches in
   `perform_string_production`). Each nucleon's whole charge goes to one random
   string. This was chosen to avoid the crash and has not been compared with data
   or with another prescription.
3. **Charge on remnants is lost** (`FSBaryonFluctStringBreaking` or
   `FSElectricQFluctStringBreaking` at 1). Remnant strings are output only with
   `useQuarks > 0` (`prepare_output_QCD_strings`). Set both flags to 0.
4. **No unit test** covers `Glauber`, in either mode.
