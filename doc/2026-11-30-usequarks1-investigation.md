# Issues when running with useQuarks=1

## Question and scope

Which bugs affect runs with `useQuarks=1` (the request wrote `use_quark = 1`; the
parameter is `useQuarks`)? The main program was reviewed and run; nothing was
fixed. The table generators were read but not run.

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
   `70e65e7`, so it may be intended.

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
  centrality calibration, table regeneration, and the unit tests (no source
  changed). One compiler and machine. No comparison with data was made.
- Patches above are tests of the cause, not reviewed fixes. Fixing 1, 4, or 6
  changes physics output, and 4 also changes the random-number use. Fixing 2
  removes a shuffle and so changes dipole events.
