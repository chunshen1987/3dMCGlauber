# Issues when running with useQuarks=1

## Question and scope

Which bugs affect runs with `useQuarks=1` (the request wrote `use_quark = 1`; the
parameter is `useQuarks`)? The main program was reviewed and run. The table
generators were read but not run. Bugs 1-6 below were fixed and item 7 was changed afterwards
(see the sections after "Results"); results and line numbers elsewhere are for the baseline.

## Setup and reproduction

Baseline `e4698ff`, clean tree, Linux 7.0.0-44-generic x86_64 (i7-9750H), GNU C++
15.2.0, `-DCMAKE_BUILD_TYPE=Release`. This sets `NDEBUG`, so asserts were off in the
measurements; they were repeated separately (Validation). Sanitizer runs used a Debug
build with `-fsanitize=address,undefined` and asserts on. All runs use the [input](../input) defaults
(200 GeV unless stated, `useQuarks=1`, `N_sea_partons=1`, Woods-Saxon nuclei,
0-20 fm, 2 <= Npart <= 500, 0-100%, so no calibration; `b_max=2` for p+p) from a
scratch directory with a copy of `tables/`:

```sh
3dMCGlb.e NEV $repo/input SEED roots=ROOTS batch_density_output=0 [param=value ...]
```

First 8 hex digits of the table SHA-256: p `209996ed`, n `a688a88a`, p-Au
`9b7dc06e`, n-Au `e0b8ab0c`, p-Pb `0fa4fc76`, n-Pb `81193376`, dipole `735c9da4`.

The checker summed the columns of `strings_event_*.dat`. Energy per row is
`mass*(cosh y_l_i + cosh y_r_i - cosh y_l - cosh y_r)` plus
`mass*cosh(y_l or y_r)` for each end with its remnant flag set. Baryon number and
charge were compared with `Npart` and the participant protons, and energy with
`Npart*roots/2`. Instrumented and patched copies of `src/` were used for the
measurements below; they are described with each result.

The scratch disk quota ran out twice. Every run that reported a failed or short
write was discarded and repeated; only complete runs are quoted.

## Results

### Confirmed bugs

1. **Valence flavors are attached to the wrong x.** The generator writes
   (d, u, u) for protons and (d, d, u) for neutrons
   ([SampleValenceQuarkMetropolis.cpp](../src/SampleValenceQuarkMetropolis.cpp#L211)),
   but [Nucleus.cpp](../src/Nucleus.cpp#L419) assigns charges as (u, u, d) and
   (u, d, d). The tracked tables agree with the generator: mean x by column is
   0.285, 0.313, 0.313 (p) and 0.287, 0.286, 0.313 (n), and u is harder than d.
   A patched copy using (-1/3, 2/3, 2/3) and (-1/3, -1/3, 2/3) leaves the RNG
   stream and energy profiles identical and changes the charge profiles. Au+Au,
   200 GeV, 600 events for each of seeds 22-25, mean of the `nQ_etas_distribution`
   bins with |eta_s| < 1: 0.1794 +- 0.0072 (baseline), 0.1117 +- 0.0065 (patched),
   paired change -0.0677 +- 0.0093. The paired change is negative for all four
   seeds. Seed 21: Ru+Ru 0.0755 to 0.0285 (-0.0470 +- 0.0125) and Zr+Zr 0.0674 to
   0.0383 (-0.0291 +- 0.0120), 500 events each; Au+Au at 7.7 GeV 14.65 to 14.50
   (-0.144 +- 0.035), 600 events. Total charge is conserved either way.

2. **Dipole projectiles gain baryon number.** If no soft parton fits,
   [add_soft_parton_ball](../src/Nucleus.cpp#L477) gives baryon number 1 to a
   valence parton without the `A_ > 0` check used for soft partons. With
   `ISBaryonInStringJunction=1`, the mean excess per event was 0.72 (dipole+Au,
   200 GeV, 300 events), 1.00 (dipole+Au, 20 GeV, 300), and 1.00 (dipole+p, 5 GeV,
   1000). It was 0 with the check added, or with `ISBaryonInStringJunction=0`
   (200 GeV only).

3. **NaN batch energy profiles at LHC energies.** An end more than 5 sigma
   (2.5 units) beyond the grid, which covers -7.2 to 7.0, has normalization 0, and
   [0/0](../src/MakeDensity.cpp#L649) makes the whole event's
   `ed_etas_distribution` NaN. An endpoint rule (eta_s_right >= 9.5 or
   eta_s_left <= -9.7) reproduced the set of NaN events exactly:

   | p+p, 2000 events | NaN events | dE/deta(0) over wide grid |
   | --- | --- | --- |
   | 2.76 TeV | 9 | 1.12 |
   | 5.02 TeV | 23 | 1.33 |
   | 13 TeV | 211 | 2.18 |

   A 13 TeV run of 5000 events had 521, and at 100 TeV all 3000 were NaN. None
   were seen in 150 Pb+Pb events at 5.02 TeV. The last column is a separate
   effect of the same normalization: energy outside the grid is put back inside
   it. It compares the string term at eta_s = 0 (200 events) on the code's grid
   with the same formula on -20 to 20. The ratio is 1.02 for Pb+Pb at 5.02 TeV
   and 1.00 for Au+Au at 200 GeV. The 2D, 3D, and eccentricity outputs use the
   same normalization but were not run. The string files are not affected, and
   this code does not depend on `useQuarks`.

4. **One extra (0, 0, 0) sample is read from each table.** The `while (!eof())`
   loops ([Nucleus.cpp](../src/Nucleus.cpp#L627)) append one entry after the last
   triplet, so one draw in 100,001 gives all three quarks x = 0, i.e. y = 0.
   Because it is always accepted by the energy check, its share grows at low
   energy: 4 cases in about 389,000 draws (3.9 expected), all at 2-3 GeV. A fix
   changes the sample count, hence the events for a given seed.

5. **`Q2` is ignored.** It is stored in `Nucleus::Q2` and never read. Runs with
   `Q2=1` and `Q2=100` gave identical output. The tables are at Q2 = 1 GeV^2.

6. **Remnants start at the end of the event.** The
   [comment](../src/Glauber.cpp#L1089) says the position is taken at the nucleon's
   last string, but `get_x()` is read after all collisions, so every remnant gets
   its position at the last collision time. A copy that records the position
   when each string is made changed only remnant rows:

   | System (events) | tau_0 baseline (fm) | tau_0 at last string (fm) | shift of remnant-end eta_s |
   | --- | --- | --- | --- |
   | Au+Au 7.7 GeV (40) | 2.696 | 1.850 | 0.179 (max 0.54) |
   | Au+Au 19.6 GeV (40) | 1.006 | 0.710 | 0.050 (max 0.17) |
   | Au+Au 200 GeV (40) | 0.094 | 0.068 | 0.0006 |
   | Pb+Pb 5.02 TeV (20) | 0.0042 | 0.0030 | < 0.0001 |

   Errors on the means are below 1%. Positive shifts are outward; remnant
   `eta_s_0` moves out by 0.36-0.37. This matters most at beam-energy-scan
   energies.

### Behavior to decide on

7. **Charges of string partons often go to the remnant.** Strings and remnants
   are visited in random order, and a [remnant](../src/Glauber.cpp#L782) takes all
   unused charges of its nucleon, including those of partons already in strings
   whose momentum was subtracted from it. Of the charged partons in strings,
   41-50% (48% for Au+Au at 200 GeV) have their charge on the remnant; the same
   holds for the soft parton carrying the baryon number. The sweep predates
   `70e65e7`. It was intended, for compatibility with the earlier implementation;
   see "Charges of partons in strings".

8. **Remnant kinematics.** Many remnants are spacelike (|p_z| >= E): 69% of
   Au+Au and 44% of p+p remnants at 200 GeV. They are put at beam rapidity with E
   kept and p_z changed, so p_z is not conserved. The sum of |change in p_z| is
   0.03% of the remnant energy at 200 GeV, 4.6% at 7.7 GeV, and 26% at 2.4 GeV
   (`shadowing_factor=0`). Timelike remnants with |p_z| close to E can be far
   beyond the beam: 1.7% (Au+Au) and 2.4% (p+p) at 200 GeV exceed
   `ybeam + ln 3`, the largest rapidity of a valence quark; the maxima are 9.4
   and 10.3 for `ybeam = 5.36`. They add to the NaN events in item 3.

### Not observed

- **Wounded nucleon without a string.** Its remnant position would be (0, 0, 0, 0)
  and `eta_s_0` NaN. It needs every string of the nucleon to be skipped. Skips
  occur only at low energy (14 strings in 300 Au+Au events at 2.4 GeV,
  `shadowing_factor=0`); no such nucleon was seen in the instrumented runs.

## Fixes for bugs 1-3

- **Flavors.** `Nucleus` assigns charges in the generator's order. The tables and
  the random-number stream are unchanged.
- **Dipole.** The valence fallback requires `A_ > 0`. Dipole events with no soft
  parton change for a given seed, because a shuffle is no longer done.
- **Density profiles.** The three copies of the normalization in
  [MakeDensity.cpp](../src/MakeDensity.cpp) are one function, whose sums use the
  same eta_s spacing and cover the whole string instead of the output grid. Energy
  outside the grid is now left out, so the integral of a profile can be below the
  event energy. The grid itself is unchanged.

New unit tests (`Nucleus_UnitTest.cpp`, `MakeDensity_UnitTest.cpp`) cover each fix
and fail on the baseline source. All ten test executables passed.

Old and new builds (default CMake flags, asserts on) were compared with seed 61,
batch and string output. "Inside" counts events with every end at least 2.5 units
inside the grid; their energy profiles are bit-identical.

| System | Events | Inside | NaN old / new | dE/deta(0) old | new |
| --- | --- | --- | --- | --- | --- |
| Au+Au 7.7 GeV | 40 | 40 | 0 / 0 | 191.33 | 191.33 |
| Au+Au 200 GeV | 40 | 22 | 0 / 0 | 188.42 | 188.42 |
| O+O 200 GeV | 200 | 88 | 0 / 0 | 13.054 | 13.054 |
| p+p 5.02 TeV | 250 | 0 | 3 / 0 | 6.309 | 4.620 |
| p+p 13 TeV | 250 | 0 | 17 / 0 | 13.54 | 6.303 |
| Pb+Pb 5.02 TeV | 20 | 0 | 0 / 0 | 383.6 | 375.9 |

dE/deta(0) is in GeV and averaged over events finite in both builds. In all six,
string files differ only in the two electric-charge columns and net-baryon
profiles are identical. The new dE/deta(0) agrees with an independent sum over a
wide grid to 2e-6 per event. In 3000 p+p events (seed 62) NaN events go from 42
to 0 at 5.02 TeV and from 318 to 0 at 13 TeV. At 100 TeV (12 p+p events) the 1D,
2D, 3D, and eccentricity outputs, with NaN before, are finite. The dipole excess
is 0 in every event at 200, 20, and 5 GeV (300, 300, and 500 events). Sanitizer
runs of the new test, p+p at 13 TeV, and dipole+Au are clean.

## Fixes for bugs 4-6

Compared with `a0aaf6b`, which has the fixes for bugs 1-3. Default CMake flags.

- **Extra sample (4).** The tables are read entry by entry, so only complete
  entries are kept; an empty table stops the run. Sample counts are now 100,000
  and 199,992 (dipole). Every sample index changes, so events for a given seed
  differ from earlier revisions. O+O at 200 GeV, 2000 events for each of seeds 1-4,
  old and new: Nstrings/Npart 0.9099 and 0.9076 (difference -0.0023 +- 0.0041),
  (dE/deta at eta_s = 0)/Npart 1.2956 and 1.2938 GeV (-0.0019 +- 0.0080).
- **Q2 (5).** `Metropolis.e A Q2` takes the scale in GeV^2 (default 1). `Q2 != 1`
  uses `tables/*_valence_quark_samples[_NPDFAu|_NPDFPb]_Q2_<Q2>.dat`, generated if
  missing. The names without a label are the Q2 = 1 tables, which are unchanged.
  Dipole tables do not depend on Q2. `Q2` must be positive. CT10nnlo has
  Qmin = 1.3 GeV, so Q2 < 1.69 (including the default) is extrapolated, and EPS09
  is frozen there. Free-nucleon means for proton columns (d, u, u): 0.285, 0.313,
  0.313 at Q2 = 1 (tracked), 0.263, 0.288, 0.289 at 4, and 0.230, 0.253, 0.253 at
  100; the fall with Q2 is as expected from evolution. At Q2 = 10 the Au table is
  3-4% below the free one, the same as the tracked Q2 = 1 tables. p+p runs with
  Q2 = 4 generate once, then repeat identically from the cache; without
  `Metropolis.e` they exit with status 1; returning to Q2 = 1 reproduces the first
  output.
  The minimum-bias table version is now v2, because cached v1 tables with
  `Q2 != 1` were made with the Q2 = 1 samples. A v1 header is rejected and
  regenerated (p+p, 0-50%).
- **Remnant position (6).** It is stored when a string is made, so the last string
  of the nucleon sets it. To keep the same events, the new build read tables
  padded with one zero entry. Normal string rows are identical for Au+Au (7.7 and
  200 GeV), Pb+Pb (5.02 TeV), and dipole+Au (20 GeV). In remnant rows only tau_0,
  the spacetime rapidities, and the placeholder columns of the free end (which copy
  its spacetime rapidity) change. Mean tau_0 (fm): 2.712 to 1.919, 0.099 to 0.071,
  0.0042 to 0.0029, and 0.260 to 0.023.

New tests: `Glauber_UnitTest.cpp` (every remnant starts at the production point of a
string; O+O, 7.7 GeV) and the table size, which both fail on `a0aaf6b`, and table
names. All eleven test executables pass; the Glauber test and the table, clone, and
flavor tests are clean under address and undefined-behavior sanitizers. With the new build and real tables,
Au+Au (3, 200 GeV), O+O, Pb+Pb (5.02 TeV), p+p (13 TeV), dipole+Au, and Au+Au with
both `FS` flags conserve baryon number, charge, and energy with no NaN. Au tables at
Q2 = 1 were not regenerated to completion (stopped after 400 s), and the Pb tables
were not generated.

The scratch quota ran out again in this round; affected runs were discarded and
repeated.

## Charges of partons in strings

Item 7 was a modeling choice. The earlier rule gave a parton in k strings its charge
on a string with probability k/(k+1), the `FS...InStringProb = 1` case of the string
breaking mode applied to each parton. Compared with `1a5f763`, with a
`FS...FluctStringBreaking` flag at 0, that charge now follows its parton: a
[remnant](../src/Glauber.cpp#L785) takes only the charges of partons in no string.
This was chosen as the more physical picture when the final-state string breaking
effects are off. With a flag at 1 that charge belongs to the nucleon, so
`FSbaryonInStringProb` and `FSelectricChargeInStringProb` act as before.

The random draws are the same, so old and new events are paired. In 14 runs (seed
81; Au+Au at 3, 7.7, and 200 GeV, Pb+Pb at 5.02 TeV, O+O, d+Au, p+p, dipole+Au,
`N_sea_partons=2.957`, `ISBaryonInStringJunction=0`, and the flags) only the charge
columns of the string files change. With only `FSBaryon...` at 1 the baryon columns
do not change, with only `FSElectricQ...` at 1 the electric ones do not, and with
both, or `useQuarks=0`, nothing does. Baryon number and charge are conserved in
every event. The remnants' share of the baryon number goes from 0.69 to 0.38 for
Au+Au at 200 GeV.

Net-baryon and net-charge densities per unit eta_s, averaged over the bins with
|eta_s| < 1, seeds 1-4, with paired standard errors; energy profiles are identical:

| System | Events | nB old | nB new | change | nQ old | nQ new | change |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Au+Au 7.7 GeV | 1200 | 41.37 | 43.21 | 1.85 +- 0.06 | 16.39 | 16.97 | 0.58 +- 0.02 |
| Au+Au 19.6 GeV | 1200 | 21.88 | 28.16 | 6.28 +- 0.20 | 7.67 | 9.04 | 1.37 +- 0.05 |
| Au+Au 200 GeV | 2000 | 1.715 | 3.101 | 1.386 +- 0.039 | 0.105 | 0.162 | 0.057 +- 0.005 |
| O+O 200 GeV | 8000 | 0.113 | 0.219 | 0.106 +- 0.002 | 0.0015 | 0.0033 | 0.0018 +- 0.0004 |
| Pb+Pb 5.02 TeV | 600 | 0.210 | 0.324 | 0.114 +- 0.009 | 0.0144 | 0.0231 | 0.0087 +- 0.0026 |

These are for the [input](../input) parameters, which were not refitted, and were
not compared with data. The new p+p test in `Glauber_UnitTest.cpp` fails on
`1a5f763` (101 of 200 string ends had no charge); all eleven test executables pass.

## Validation and limitations

- Hadronic systems conserve baryon number, charge, and energy per event within
  printed precision, with no NaN in string rows, no reversed endpoints, and no
  negative string energy: p+p, p+Au, d+Au, O+O, Au+Au, Pb+Pb between 1.9 GeV and
  13 TeV; all `evolve_QCD_string_mode` (1-4) and `rapidity_loss_method` (1-4)
  values; both `FS` flags; `ISBaryonInStringJunction=0`;
  `QCD_string_production_mode=2`; `remnant_energy_loss_fraction` 0 and 1;
  `N_sea_partons` up to 3; `useQuarks=2`.
- Rows equal scheduled minus skipped strings everywhere. Ncoll is unchanged by
  rescheduling in all instrumented runs. The string loss seen with
  `useQuarks=0` does not occur here.
- Address, leak, and undefined-behavior sanitizers were clean for Au+Au
  (200 GeV), Pb+Pb (5.02 TeV), p+Au (3 GeV), and dipole+Au (200 GeV), 3-40 events
  each.
- With the default CMake flags (asserts on), 25 further runs (seed 51, 40-20000 events
  each) covering the systems above from 1.9 GeV to 100 TeV, dipole+Au, both `FS` flags,
  evolution modes 1-3, and loss methods 1-3 completed with no assert failure.
- Not run: polarized deuterons, configuration files, `use_roots_distribution`,
  centrality calibration, and table regeneration. One compiler and machine. No comparison with data was made.
- The behavior in 8 and the possible NaN under "Not observed" are not
  changed.
