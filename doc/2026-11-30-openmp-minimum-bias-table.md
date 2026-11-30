# OpenMP generation of the minimum-bias table

## Question and scope

Can the 50,000-event centrality calibration run on several threads, with a
table that is fixed by the seed, and without changing event production? The
sampling is in `EventGenerator::sampleMinBiasEventList`
([EventGenerator.cpp](../src/EventGenerator.cpp)). The physics of an event,
the estimator (`Nstrings`), the acceptance (`Npart >= 2`), and the adaptive
`b_max` (largest accepted b so far plus 1 fm, updated every 5,000 accepted
events, starting from 25 fm) are unchanged. The event-production loop is still
serial.

## Implementation

- Each thread uses `Glauber::clone`: its own nuclei, nucleons, and random
  generator, with the quark and configuration tables shared read-only. The
  clone keeps the collision energy of the original, so
  `use_roots_distribution=1` uses one energy for all threads, and it does not
  repeat the file operations of the constructor (`rapidity_shift.dat`,
  `cache_tables=0`).
- Every block of 20 accepted events has its own mt19937 stream, seeded with
  `std::seed_seq{seed, block index}`. Blocks are scheduled dynamically.
  `b_max` changes only between batches, at a barrier. The table therefore does
  not depend on the thread count.
- The production generator is not used in calibration. A run that generates
  the table now gives the same events as one that loads it.
- The table for a given seed differs from that of earlier revisions. The file
  format is unchanged, and the tables are statistically equivalent, so saved
  tables still load.
- `cmake -Dopenmp=OFF`, or a compiler without OpenMP, gives a serial build
  with the same tables. `OMP_NUM_THREADS` sets the number of threads.

## Setup and reproduction

Baseline `572131e`, clean; changes as committed with this report. Linux x86_64,
GCC 15.2.0, `-g -O3 -Wall -std=c++17`, Intel i7-9750H (6 cores, 12 hardware
threads), single wall-clock timings on an otherwise idle machine. Tracked quark
tables, repository `input` (200 GeV, Woods-Saxon nuclei, `useQuarks=1`,
`shadowing_factor=0.6`, `2 <= Npart <= 500` in production). Runs used a copy of
`tables/` in a separate directory:

```sh
OMP_NUM_THREADS=$n $build/src/3dMCGlb.e 100 $REPO/input 1 \
    Projectile=O Target=O only_event_statistics=1 cenMin=0 cenMax=20
```

## Results

Wall time in seconds for 50,000 accepted calibration events plus 100 accepted
production events (1 for Au+Au). The time includes start-up and production.

| System | Baseline | 1 thread | 3 | 6 | 12 | Speed-up (12) |
| --- | --- | --- | --- | --- | --- | --- |
| p+p | 4.26 | 3.64 | 1.40 | 0.81 | 0.74 | 5.7 |
| O+O | 20.0 | 18.2 | 6.6 | 3.7 | 3.2 | 6.2 |
| p+Au | 37.9 | 36.8 | 14.0 | 7.5 | 6.4 | 6.0 |
| dipole+Pb | 40.3 | 38.5 | 14.5 | 8.0 | 6.9 | 5.9 |
| Au+Au | 90.8 | 89.6 | not run | 20.1 | 16.4 | 5.5 |

Baseline and new tables were compared over independent seeds (mean ± standard
error over seeds). The 5, 20, 50, and 80% cuts were the same in every table.

| System | Seeds | Baseline mean `Nstrings` | New | Difference | chi2/bins of pooled histograms |
| --- | --- | --- | --- | --- | --- |
| p+p | 101–108 | 1.5013 ± 0.0009 | 1.4990 ± 0.0009 | −1.9σ | 3.2/4 |
| p+p | 201–240 | 1.5004 ± 0.0007 | 1.5002 ± 0.0005 | −0.2σ | 0.3/4 |
| O+O | 101–108 | 9.054 ± 0.018 | 9.050 ± 0.005 | −0.2σ | 44.6/40 |
| p+Au | 101–108 | 5.183 ± 0.006 | 5.180 ± 0.004 | −0.3σ | 12.6/19 |

The second p+p sample was run because of the −1.9σ in the first. The largest
`Nstrings` in a table differed by −2.3σ in O+O and +2.0σ in p+Au. It is an
extreme value that sets only the upper cut of ranges starting at 0%, and it
also varied between baseline seeds.

## Validation and limitations

- Tables and production summaries were byte-identical with 1, 3, 6, and 12
  threads, with `openmp=OFF`, and with `link_with_lib=OFF` (p+p, O+O, p+Au,
  dipole+Pb; Au+Au tables with 1, 6, and 12 threads).
- 0–100% runs (30 events, seed 7, all per-event files) matched the baseline
  byte for byte for Au+Au, p+Au, O+O, d+Au, and dipole+Pb. With a saved table,
  the baseline executable gave the same O+O events as the new one.
- `nucleon_configuration_from_file=1` was run with a synthetic O-16 file of
  2,000 Gaussian configurations: each nucleus read the file once, and tables
  were identical with 1 and 12 threads. Real configuration files and polarized
  deuterons were not run.
- AddressSanitizer and UBSan reported nothing (p+p, 6 threads). ThreadSanitizer
  with GCC reported 7 races, between a batch's `single` section and other
  threads. libgomp's synchronization is not visible to it. With a preloaded
  wrapper that marks `GOMP_parallel`, `GOMP_barrier`, `GOMP_loop_end`, and
  `GOMP_critical_*` as acquire/release for ThreadSanitizer, there were no
  reports for p+p and d+Au, and a deliberate race was still reported.
- All nine unit-test executables passed, with new tests for random streams and
  nucleus cloning.
- `std::shared_ptr` counts become atomic after threads start, so production
  after a fresh calibration is slightly slower: for 3,000 O+O events,
  10.8–11.5 s instead of 10.6–10.7 s. Runs that load a table are unaffected.
- On batch systems that do not bind jobs to cores, set `OMP_NUM_THREADS`; the
  default uses every core available to the process.
