# Rest mass for baryon charges in the initial state

## Question and scope

With `useQuarks=1` and `FSBaryonFluctStringBreaking=1`, a baryon charge on a
string is put at a rapidity sampled along the string
([Glauber.cpp](../src/Glauber.cpp#L1043)), independently of where the energy is.
Baryon number in a cell with too little energy (less than about mN per baryon in
the local rest frame) is unphysical. The question was whether a minimal fix can
give each baryon charge a rest mass, e = mN nB with mN about 1 GeV in its rest
frame, balanced by the rest of the event so that the total energy and Pz are
conserved.

In scope: how often and why baryons lack energy, and the cost and effect of
balancing the baryon rest mass in different ways. The fixes were tried as a
Python prototype on string files. The capped fix was then implemented in
`MakeDensity` (see "Implementation in MakeDensity"). MUSIC, which
deposits the strings in hydro, was read at `cde110b` (`../MUSIC`) but not
changed or run.

## Setup and reproduction

- 3dMCGlauber `7ad59b4`, clean tree. macOS 26 (Darwin 25.6), Apple silicon,
  Homebrew GCC 15 (Apple clang lacks `std::cyl_bessel_k`), default CMake flags
  (asserts on):
  `CXX=g++-15 CC=gcc-15 cmake -S . -B build -Dunittest=ON && cmake --build build -j8 --target 3dMCGlb.e`.
- Runs use the [input](../input) defaults (`useQuarks=1`, `ISBaryonInStringJunction=1`,
  `lambdaB=1`, `lambdaBs=0`, `FSbaryonInStringProb=0.2`, Woods-Saxon, 0-100%,
  `rapidity_loss_method=4`, `evolve_QCD_string_mode=4`), seed 11, string output,
  from a scratch directory with a copy of `tables/`:

  ```sh
  REPO=$PWD WORK=/scratch doc/2026-12-05-baryon-rest-mass/run.sh AuAu200 100 Au Au 200 FSBaryonFluctStringBreaking=1
  ```

  Systems: Au+Au at 200, 19.6, and 7.7 GeV (100 events each) and p+p at
  200 GeV (2000 events), with `FSBaryonFluctStringBreaking` 1 and 0 (19.6 GeV
  only with 1 in the tables below).
- Analysis scripts are in [2026-12-05-baryon-rest-mass/](2026-12-05-baryon-rest-mass/):
  `strings.py` (reading and deposition), `local.py` (per-event deficit),
  `breakdown.py` (transverse-offset test), `remmass.py` (remnant masses), and
  `fix.py` (the fixes):

  ```sh
  python3 fix.py 0.938 $WORK/runs/AuAu200 40     # 600 events for p+p
  python3 breakdown.py 0.938 $WORK/runs/AuAu200 50
  ```

### Local test

The sources of each event are deposited like
[MakeDensity.cpp](../src/MakeDensity.cpp) (`sigma_eta = 0.5`, `sigma_x = 0.4 fm`)
on a grid of 0.2 fm x 0.2 fm x 0.1 in eta_s. Each cell gets E and Pz; the string
centre carries rapidity y(eta_s) as in the energy profile, and an end source
carries the rapidity of its end. As in MUSIC, remnant and baryon sources sit at
the transverse position of their end (`x_l` or `x_r`); the string centre is at
`x_perp`. The test is the share of the baryon number in cells with invariant mass
density M = sqrt(E^2 - Pz^2) < mN nB, mN = 0.938 GeV. M is a lower bound on the
energy in the cell's rest frame. Sources are integrated over time (MUSIC deposits
them at different tau), and the share depends somewhat on the widths and grid.

## Results

### Size of the problem

Share of the baryon number in cells with M < mN nB (pooled over events, before
any fix):

| System | FS flag | All baryons | On string rows | On remnant rows | Share on remnant rows |
| --- | --- | --- | --- | --- | --- |
| Au+Au 200 GeV | 1 | 0.021 | 0.030 | 0.018 | 0.78 |
| Au+Au 19.6 GeV | 1 | 0.017 | 0.025 | 0.015 | 0.79 |
| Au+Au 7.7 GeV | 1 | 0.017 | 0.027 | 0.014 | 0.78 |
| p+p 200 GeV | 1 | 0.172 | 0.428 | 0.126 | 0.85 |
| Au+Au 200 GeV | 0 | 0.014 | 0.017 | 0.009 | |
| Au+Au 7.7 GeV | 0 | 0.023 | 0.029 | 0.012 | |
| p+p 200 GeV | 0 | 0.182 | 0.329 | 0.099 | |

40 Au+Au and 600 p+p events. Means of per-event shares, which weight peripheral
events more, are 0.035-0.063 for Au+Au with either flag (100 events) and
0.175 (FS 1) and 0.188 (FS 0) for p+p (1000 events). The problem is not specific
to `FSBaryonFluctStringBreaking=1`: overall it is the same size with 0. With 1,
78% of the baryon number is on remnant rows, because a baryon goes to the
remnant with probability 0.8.

### Causes

1. **Transverse offset.** MUSIC deposits a baryon at the transverse position of
   its end (`x_pl` or `x_pr` in `hydro_source_strings.cpp`), whatever its eta_s,
   while the energy of the string around eta_B is at the string centre. With the
   baryons of string rows moved to `x_perp`, their share in deficit cells falls from
   0.030 to 0.003 (Au+Au 200 GeV, 50 events), 0.030 to 0.007 (7.7 GeV), and 0.43
   to 0.10 (p+p, 500 events). The median distance between a baryon's end and
   its string's centre is 0.51 fm (Au+Au 200 GeV) and 0.48 fm (p+p), more than
   `sigma_x = 0.4 fm`. This is the main cause for
   baryons on strings, including those that `FSBaryonFluctStringBreaking=1` moves
   inside a string.
2. **Light remnants.** Every remnant that carries a baryon is lighter than a
   nucleon. The median remnant mass is 0.35 GeV (Au+Au 200 GeV), 0.37 (19.6), 0.32
   (7.7), and 0.59 (p+p); 60% (Au+Au) and 32% (p+p) are below 0.5 GeV. Overlap with
   other sources hides most of this in Au+Au; in p+p it is the main cause.

### Literal fix: every baryon carries mN, balanced by the event

Every baryon gets a source with four-momentum |B| mN (cosh y_B, sinh y_B) at
(`x_end`, eta_B), with the baryon's Gaussians. If the other sources stay
non-negative, the invariant mass of a cell is at least mN nB, because the
invariant mass of a sum of future timelike vectors is at least the sum of their
masses. The deficit becomes 0 in every system. But most baryons are close to beam
rapidity, so the rest masses carry much of the event energy:

| System (FS 1) | E_B / E_event | dE/deta(\|eta_s\| < 0.5) change, global | own row first | Events with no global solution |
| --- | --- | --- | --- | --- |
| Au+Au 200 GeV | 0.33 | -39 +- 7% | -14 +- 3% | 2 / 40 |
| Au+Au 19.6 GeV | 0.40 | -21 +- 3% | -9 +- 2% | 0 / 40 |
| Au+Au 7.7 GeV | 0.48 | -1.4 +- 0.7% | -0.7 +- 0.6% | 9 / 40 |
| p+p 200 GeV | 0.37 | -30 +- 2% | -4 +- 1% | 88 / 600 |

E_B / E_event is over all events; the dE/deta changes are over the events with a
solution (`fix.py ... global own capped`).

- *Global*: the string centres are refitted as MUSIC already does when the header
  gives `total_energy` and `net_Pz`: one energy factor and one rapidity shift for
  all centres, with remnants (and here the baryon sources) fixed. The factor is
  0.58 on average at 200 GeV. In some events the four-momentum left for the
  centres is not timelike and there is no solution (last column).
- *Own row first*: E_B is taken from the baryon's row (the remnant end on its side,
  then the string centre, then the other remnant end); the rest goes to the global
  refit. The row cannot pay for 36% (200 GeV), 40% (19.6), 48% (7.7), and 15% (p+p)
  of the baryons, almost all on remnant rows.

At 7.7 GeV mid-rapidity changes little, but dE/deta at |eta_s| = 3-6 grows by
factors of 2-12. Both versions move energy that is already next to most baryons,
because they ignore the other sources in the cell. They are not minimal.

### Capped fix: the baryon takes its rest mass from its own row only

As "own row first", but a baryon source keeps only what its row gives: up to
|B| mN cosh y_B, taken from the same-side remnant end, then the centre (scaled
down uniformly), then the other remnant end. Nothing is borrowed from other rows,
so each row keeps its energy exactly. Its Pz changes a little, because the energy
taken from the centre had the centre's mean velocity. The MUSIC refit then shifts
all centres by a common rapidity delta, and leaves their energy alone (factor 1).

| System | FS flag | Deficit share: all (string rows, remnant rows) | dE/deta(\|eta_s\| < 0.5) change | delta range |
| --- | --- | --- | --- | --- |
| Au+Au 200 GeV | 1 | 0.021 to 0.015 (0.030 to 0.0001, 0.018 to 0.019) | +1.4 +- 0.3% | -0.02 to 0.01 |
| Au+Au 19.6 GeV | 1 | 0.017 to 0.013 (0.025 to 0.001, 0.015 to 0.016) | +1.0 +- 0.2% | -0.03 to 0.04 |
| Au+Au 7.7 GeV | 1 | 0.017 to 0.012 (0.027 to 0.003, 0.014 to 0.015) | +2.1 +- 0.4% | -0.08 to 0.12 |
| p+p 200 GeV | 1 | 0.172 to 0.088 (0.428 to 0.000, 0.126 to 0.104) | +1.9 +- 0.3% | -0.73 to 0.23 |
| Au+Au 200 GeV | 0 | 0.014 to 0.003 (0.017 to 0.000, 0.009 to 0.010) | -3.9 +- 0.7% | -0.29 to 0.04 |
| Au+Au 7.7 GeV | 0 | 0.023 to 0.007 (0.029 to 0.004, 0.012 to 0.012) | +2.0 +- 0.3% | -0.07 to 0.08 |
| p+p 200 GeV | 0 | 0.182 to 0.050 (0.329 to 0.004, 0.099 to 0.076) | -3.2 +- 0.3% | -0.70 to 4.08 |

All events (`fix.py ... capped`; 40 Au+Au, 600 p+p). Errors are paired standard
errors over events (same events before and after). In unit bins of eta_s up to
|eta_s| = 5, dE/deta changes by at most 3.1% (FS 1) and 3.9% (FS 0) in Au+Au and
7.5% in p+p (bins with less than 1 GeV per unit eta_s excluded). Baryons on
string rows are fixed: their row can pay for all but 0.1% (200 GeV), 2.6%
(19.6 GeV), and 17% (7.7 GeV) of them. Baryons on remnant rows are not: the
remnant end is already where the baryon is, and the row is too light (cause 2).
|delta| exceeds 0.1 in at most 2 of 40 Au+Au events, and in 28 (FS 1) and 137
(FS 0) of 600 p+p events; it exceeds 0.5 in 1 and 12 of them. A large delta means
a row's centre gave much of its energy to a baryon at a very different rapidity,
and the whole event is boosted to compensate.

### Baryon on its string, then the capped fix

Here the baryon charge is first put at the string's transverse position at its
eta_s (`x_perp`, since `stringTransverseShiftFrac` is 0). Remnant rows are
unchanged by this, because their `x_perp`, `x_l`, and `x_r` are equal (5293
remnant rows checked). The capped fix then puts the rest-mass source at the new
position. In the prototype the baryon density moves too, as it would in MUSIC
with the same change. Deficit shares (all; string rows, remnant rows), same
events as above (`fix.py ... capped onstring onstring_capped`):

| System | FS flag | Before | On string only | On string, then capped | Capped only |
| --- | --- | --- | --- | --- | --- |
| Au+Au 200 GeV | 1 | 0.021 (0.030, 0.018) | 0.014 (0.0008, 0.018) | 0.015 (0.0000, 0.019) | 0.015 (0.0001, 0.019) |
| Au+Au 19.6 GeV | 1 | 0.017 (0.025, 0.015) | 0.013 (0.004, 0.015) | 0.013 (0.001, 0.016) | 0.013 (0.001, 0.016) |
| Au+Au 7.7 GeV | 1 | 0.017 (0.027, 0.014) | 0.012 (0.006, 0.014) | 0.012 (0.002, 0.015) | 0.012 (0.003, 0.015) |
| p+p 200 GeV | 1 | 0.172 (0.428, 0.126) | 0.124 (0.114, 0.126) | 0.088 (0.000, 0.104) | 0.088 (0.000, 0.104) |
| Au+Au 200 GeV | 0 | 0.014 (0.017, 0.009) | 0.003 (0.0007, 0.009) | 0.003 (0.000, 0.010) | 0.003 (0.000, 0.010) |
| Au+Au 7.7 GeV | 0 | 0.023 (0.029, 0.012) | 0.010 (0.009, 0.011) | 0.006 (0.002, 0.012) | 0.007 (0.004, 0.012) |
| p+p 200 GeV | 0 | 0.182 (0.329, 0.099) | 0.090 (0.076, 0.099) | 0.050 (0.004, 0.076) | 0.050 (0.004, 0.076) |

The move alone removes most of the deficit of baryons on strings without moving
any energy. After it, the capped fix removes what is left: there is less left at
7.7 GeV than with the capped fix alone. Eta_s profiles do not depend on the
transverse position, so dE/deta changes as in the capped fix.

## Recommendation

1. **Minimal fix: the capped rest mass in the deposition** (now in
   `MakeDensity`). It needs no new
   columns, no change of the string files or the random-number stream, and
   only one parameter (mN, with 0 turning it off). It must be added in two places
   so they agree: `MakeDensity` energy profiles (1D, 2D, 3D, eccentricities)
   and the MUSIC string source (add the baryon sources to the fixed `remnants`
   list before the existing refit, and deposit them with the baryon at
   `tau_baryon`, eta_B, `x_pl`/`x_pr`, with rapidity `y_l_baryon`/`y_r_baryon`).
   A version that only changes 3dMCGlauber would have to add baryon rows and
   lower the energy of the parent string through its `y_l_i`/`y_r_i` columns,
   which would no longer be the initial rapidities. That is not recommended.
2. **Smaller step: move the baryon onto the string** (the rest-mass source in
   `MakeDensity` now does this; the baryon density needs it in MUSIC). Depositing the baryon of
   a string at the string's transverse position at eta_B (MUSIC only, no energy
   moved) gives most of the improvement for baryons on string rows (cause 1). It does nothing
   for remnants.
3. **Remnants need a change to the physics.** A remnant that carries baryon
   number has mass well below mN. Fixing it locally means taking energy from the
   nucleon's strings when the remnant is formed, so that a remnant carrying
   baryon number has mass at least |B| mN. That reduces string energy, and
   mid-rapidity dE/deta, by the order of the "own row first" column (4-14% at
   200 GeV), which would need refitting the input parameters. In Au+Au the
   remaining deficit after the capped fix is 1.2-1.5% of the baryon number; in
   p+p it is 5% (FS 0) and 9% (FS 1).

## Implementation in MakeDensity

The capped fix is in [MakeDensity.cpp](../src/MakeDensity.cpp), behind the parameter
`baryon_rest_mass` (GeV; default 0, off; documented in [input](../input)).
`split_string_energy` splits each row's energy into its string centre, two
remnants, and two baryon sources. A baryon charge B takes up to
|B| `baryon_rest_mass` cosh(y_B) from the remnant at its end, then the centre, then
the other remnant, as in `fix.py`. Its source is a Gaussian at `eta_s_baryon` with
the shared eta_s normalization. In the 2D and 3D profiles (and so the
eccentricities) it sits at the transverse position of its end (`x_l` or `x_r`),
where MUSIC puts the baryon. The centre and remnants stay where they were.

Update: the source now sits at the string's transverse position at
`eta_s_baryon` (`string_transverse_position`: `x_perp`, shifted toward the ends with
`stringTransverseShiftFrac` like the string's energy), as for a baryon moved onto
its string first ("Baryon on its string, then the capped fix"). For remnant rows
this is the same point as before. MakeDensity writes no transverse baryon
profile, and the string files carry no baryon transverse position. The baryon
density itself therefore moves only when MUSIC places the baryon the same way
(its `getStringTransverseCoord` at the baryon's eta_s instead of `x_pl` or `x_pr`). Only
energy profiles change: string files, baryon and charge profiles, the
random-number stream, and the events are unchanged. The parameter is left out of
the minimum-bias table header because it does not change string counts. Nothing
corrects Pz, because these profiles hold energy only.

Validation, with the same build and runs as above (seed 11, FS 1, batch output with
2D, 3D, and eccentricities):

- With the parameter absent, all 13 output files are bit-identical to `7ad59b4`
  (Au+Au 200 GeV, 30 events).
- With `baryon_rest_mass=0.938`, string files (5 events), `nB`, `nQ`,
  `events_summary.dat`, `rapidity_shift.dat`, and the TATB eccentricities are
  bit-identical to `7ad59b4` for Au+Au at 200 and 7.7 GeV (30 events each) and
  p+p at 200 GeV (400 events).
- Change of dE/deta at |eta_s| < 0.5 (paired, same events): Au+Au 200 GeV
  +1.5 +- 0.5%, 7.7 GeV +2.2 +- 0.4%, p+p +1.6 +- 0.4%. The prototype's capped
  numbers on a superset of these events are +1.4, +2.1, and +1.9%. In bins with
  more than 1 GeV per unit eta_s and |eta_s| < 5, the largest change of the mean
  is 2.4% (200 GeV), 3.8% (7.7 GeV), and 8.8% (p+p).
- Energy is conserved. On the output grid (|eta_s| <= 7.2) the event energy
  changes by up to 5e-4 in Au+Au, and by more than 1e-3 in 13 of 400 p+p events
  (at most 11%). In those events 37-60% of the energy is within 2.5 units of the
  grid edge, and moving energy across the edge changes what is on the grid. A
  driver that deposits the same 400 p+p string files on a grid of -20 to 20 finds
  the total energy with and without the fix equal to the rows' energy to 2e-8.
- With the source on the string (Au+Au 200 and 7.7 GeV, 30 events each; p+p,
  400 events): with the parameter absent all 13 outputs are again bit-identical to
  `7ad59b4`. With 0.938, the 1D energy profile and `nB` are bit-identical to those
  with the source at the end, and only the 2D, 3D, and eccentricity outputs
  change. Mean |change of eps_2| at |eta_s| < 0.5 against `7ad59b4`, with the
  source at the end and on the string: 0.0084 and 0.0074 (Au+Au 200 GeV, |eps_2|
  0.47), 0.017 and 0.008 (7.7 GeV, 0.36), 0.016 and 0.001 (p+p, 0.15).
- Four new tests in [MakeDensity_UnitTest.cpp](../src/MakeDensity_UnitTest.cpp):
  energy moved from the centre (exact profile), the cap (a baryon takes the whole
  energy of a light string), a baryon at a heavy remnant (profile unchanged),
  and the transverse position in 2D and 3D (energy moments with
  `stringTransverseShiftFrac` 0 and 1, and consistency with 1D). The last test
  fails, as intended, when the source is put at the end. All 11 test executables pass. On macOS with GCC, doctest 1.2.7 emits an x86
  `int $3` that the arm64 assembler rejects, on the baseline as well. The tests
  were therefore built from a copy of the source with that macro replaced by
  `__builtin_trap()`; the repository's `doctest.h` is unchanged.
- Not done: MUSIC, which must get the same rule to deposit what these profiles
  show; and baryon or local-deficit profiles in 3D, which MakeDensity does not output.

## Validation and limitations

- Every fix conserves the event's E and Pz to 1e-6 relative (checked per event in
  `fix.py`). Without borrowing, the refit energy factor is 1.0000 in every event.
- With the literal fix the deficit is exactly 0, as the mass inequality
  requires. This checks the deposition code.
- The prototype changes the centre energy by a uniform factor. Taking a band
  around eta_B would keep each row's Pz but cannot be written in the current
  string-row format.
- The deposition imitates MakeDensity and MUSIC but is not the same: the centre is
  at `x_perp` (MUSIC uses the midpoint of `x_pl` and `x_pr`, without tilt
  update), sources are integrated over time, and electric charge is ignored.
- One seed, 40-100 Au+Au and 600-2000 p+p events, default parameters.
  `ISBaryonInStringJunction=0`, `lambdaBs > 0`, other systems, and centrality
  selection were not run. No hydro was run, so the effect on the EoS lookup
  (mu_B) and observables is not measured.
