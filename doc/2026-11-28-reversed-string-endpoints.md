# Reversed spacetime rapidity endpoints in the Pb+Pb string file

## Question and scope

Why did MUSIC reject line 1256 in
`../iEBE-MUSIC/testGPU/event_0/EVENT_RESULTS_0/strings_0.dat`?
Here `y` denotes momentum rapidity and `eta_s` denotes spacetime rapidity.
The Glauber generator uses left and right internally for the target and
projectile, respectively. MUSIC's reader requires `eta_s_left <= eta_s_right`.

## Setup and reproduction

The 3dMCGlauber baseline was `d57afac1a5a3382779f0e48c10628d0e7d3cdacf`
with a clean worktree before this investigation. The testGPU copy of
`Glauber.cpp` differed from that baseline only in comment wrapping, and
`QCDString.cpp` matched byte for byte. The neighboring iEBE-MUSIC checkout
was at `b4fb4fbb7e9cf749e10992b3e09477bce1e9fefc`, with the run and its
code snapshots under the untracked `testGPU/` directory.

The event is Pb+Pb at 5020 GeV in the driver's 0–1% centrality class
using the minimum-bias `Nstrings` distribution. Event 0 has `b = 1.90748 fm`,
`Npart = 397`, `Ncoll = 1964`, and `Nstrings = 1446`. The inelastic
nucleon–nucleon cross section is 67.57 mb. The sample uses
analytic nuclear configurations, quarks with `Q2 = 1 GeV²`, `N_sea_partons =
2.957`, `shadowing_factor = 0.052`, rapidity-loss method 4 with fluctuations,
and evolution mode 4 with `tau_form_mean = 0.5 fm`. See the complete input at
`../iEBE-MUSIC/testGPU/event_0/3dMCGlauber/input`. The same unsigned seed
(`4077371705`) appears in the string header and the existing minimum-bias
table header.

| Input | SHA-256 |
| --- | --- |
| `strings_0.dat` | `3b3b2b81426ff761a71a14fcb8520e9f61883252bd8b0813a806b1bd09f77a25` |
| Event's `3dMCGlauber/input` | `4655baa4120852583fe3785b031096fa40103e053dee2d3724df868bb91121f8` |
| `proton_valence_quark_samples_NPDFPb.dat` | `0fa4fc761e65078a5ebf38d506b038ade63d9dcd03c6bd64b81fc207dff1d4f8` |
| `neutron_valence_quark_samples_NPDFPb.dat` | `8119337647dc5d53eb276c1fd9a20140091bdc6812665d326e03935c56cc23d0` |

Run from the 3dMCGlauber checkout to inspect the stored event and replay the
normal executable in an empty scratch directory. The empty directory makes
the executable regenerate the calibration before producing the event.

```sh
job="$PWD/../iEBE-MUSIC/testGPU"
original="$job/event_0/EVENT_RESULTS_0/strings_0.dat"
awk 'NR > 2 && $12 > $13 {print NR, $12, $13, $14, $15, $18, $19}' "$original"
run_dir=$(mktemp -d)
cp "$job/event_0/3dMCGlauber/input" "$run_dir/"
ln -s "$job/codes/3dMCGlauber_code/tables" "$run_dir/"
cd "$run_dir"
"$job/codes/3dMCGlauber_code/3dMCGlb.e" 1 input 4077371705 cenMin=0 cenMax=1 > replay.log
cmp strings_event_0.dat "$original"
```

For the traced replay, I copied the baseline source to a scratch directory
and inserted a log immediately before `real y_shift = y_loss;` in
`Glauber::perform_string_production`. For each regular string it records
`QCD_string_list.size()` and, for `targ_q` and `proj_q`, the pointer,
`get_rapidity()`, and `get_number_of_connections()`, followed by
`y_loss`. The pointer links successive strings for the same parton within
this event. I used GNU C++ 15.2.0 and the CMake target `3dMCGlb.e` with
`-Dlink_with_lib=OFF -DCMAKE_BUILD_TYPE=RelWithDebInfo
-DCMAKE_CXX_FLAGS_RELWITHDEBINFO=-g0`, then ran the same command in an
empty run directory. The traced build produced the original string file,
binary collision list, and minimum-bias table byte for byte. Its 0–1%
inclusive cut was `1443 <= Nstrings <= 1658`.

## Results

Line 1256 is regular string 1254, counting from one after the two header
lines. It is the only one of the file's 1843 rows with reversed spacetime
rapidity endpoints. The file contains 1446 regular strings and 397 separate
beam-remnant strings. The left remnant flag on line 1256 marks the last
string connected to that target quark.

| Rapidity | Target-side end (left) | Projectile-side end (right) |
| --- | ---: | ---: |
| Incoming momentum `y_i` | −1.20984907 | −1.30549400 |
| Final momentum `y_f` | −1.17334568 | −1.34199739 |
| Final spacetime `eta_s` | −1.18015538 | −1.31041763 |

For each endpoint, string 1254 was its second connection. The partons
had already been shifted by different collisions earlier in the same event.
The trace links these earlier file lines to their respective incoming
endpoints on line 1256.

| Parton | Earlier file line | Momentum rapidity before | Momentum rapidity after |
| --- | ---: | ---: | ---: |
| Projectile | 567 | +0.7554306713 | −1.3054939967 |
| Target | 907 | −3.3195816460 | −1.2098490677 |

The projectile crossed zero momentum rapidity on its first connection,
while interacting with a target parton at `y = -6.7380025667`. The target
parton on line 1256 moved toward positive rapidity on its first connection,
while interacting with a projectile at `y = +2.8062599182`. The two
tracked partons therefore arrived at their second connection with the
projectile at lower momentum rapidity than the target.

The incoming signed momentum-rapidity gap, projectile minus target, is
already −0.09564493. String production uses the absolute half-gap to
sample the loss. With `tau_form = 0.5 fm` and `m_over_sigma =
13.6965968 fm`, the loss is `2 asinh(tau_form / (2 m_over_sigma)) =
0.0365033919`, below the absolute half-gap of 0.047822465. The code
adds the loss to the target endpoint and subtracts it from the projectile
endpoint, both when updating the quarks and when evolving the
`QCDString`. For this input ordering, the signs increase the
momentum-rapidity separation from 0.09564493 to 0.16865171.
The constant-deceleration position update then gives a spacetime
rapidity width of −0.13026225. The writer uses those endpoint values
directly. [String production](../src/Glauber.cpp#L576)
[Quark updates](../src/Glauber.cpp#L637)
[Endpoint evolution](../src/QCDString.cpp#L124)
[Output field order](../src/Glauber.cpp#L1205)

The pair gains approximately 0.002863 GeV under the signed update.
This is also the file's only negative string energy loss when evaluated
with MUSIC's formula `mass * (cosh(y_l_i) + cosh(y_r_i) - cosh(y_l) -
cosh(y_r))`. Sorting the spacetime endpoints would leave the energy loss
negative, which MUSIC checks independently during source normalization.
See `hydro_source_strings.cpp` at lines 111 and 535–539 in
`../iEBE-MUSIC/testGPU/codes/MUSIC_code/src/`.

## Validation and limitations

Recomputing the endpoint positions from the row gives spacetime rapidities
of −1.180155382953 and −1.310417629591. The calculation reconstructs
`t_0 = tau_0 cosh(eta_s_0)` and `z_0 = tau_0 sinh(eta_s_0)`, with
displacement rapidities `y_i_left + loss/2` and `y_i_right - loss/2`.
Over all 1446 regular strings the maximum absolute residual was
`1.7e-8` in final momentum rapidity and `1.2e-8` in spacetime rapidity,
consistent with reconstructing from rounded output columns.

## Parton reselection

For regular parton strings, the generator now selects a target whose
incoming momentum rapidity is strictly below the projectile's. Target
selection uses the existing priorities of fewest connections and shortest
transverse distance, applied to eligible targets. If the preferred
projectile parton has no eligible partner, the generator tries the other
projectile partons in order of fewest connections, retaining the shuffled
order for ties. The retry uses no additional random draws. Connection
counts and first-connection remnant subtraction are applied only to the
accepted pair. Equal rapidities are excluded to avoid a zero-width pairing
and the corresponding singular interpolation. If the two nucleons have no
eligible pair, the generator skips that scheduled string and logs the
number skipped in the event. Centrality still uses the scheduled string
count.

The build used the same compiler and optimization as the traced baseline,
with `-Dunittest=ON -DCMAKE_BUILD_TYPE=RelWithDebInfo
-DCMAKE_CXX_FLAGS_RELWITHDEBINFO=-g0`. Build targets include
`3dMCGlb.e`, `unittest_Nucleon.e`, and `unittest_CollisionEvent.e`.
The focused selector regression checks reversed and equal rapidities,
connection and distance priority, and the unchanged connection counts of
excluded partons.

For a paired comparison, generate one event per executable per seed with
the same Pb+Pb input and tables and command-line overrides
`b_max=2 outputInitialEst=0`. Use seeds 101–128, 12345, 314159, 271828,
and 8675309. These runs use the 0–100% centrality setting with a 0–2 fm
impact-parameter selection and no calibration. Of the 32 files, 29 matched
byte for byte. The baseline had a negative spacetime width and a negative
energy loss in one string each at seeds 105, 116, and 122. The fixed
sample had zero such rows and zero exhausted-pair warnings. The output
endpoint positions confirmed target-only reselection at seeds 105 and 122,
and reselection on both sides at seed 116. All six p+p
string files also matched in a control run at 5020 GeV with seed 12345
and overrides `Projectile=p Target=p b_max=2 outputInitialEst=0`.

| Observable over the Pb+Pb sample | Baseline mean | Fixed mean | Mean paired change ± standard error |
| --- | ---: | ---: | ---: |
| Scheduled strings per event | 1450.03125 | 1450.03125 | 0 |
| Total string-file rows per event | 1851.96875 | 1851.96875 | 0 |
| Sum of string energy losses per event (GeV) | 945541.94 | 945542.29 | 0.35 ± 0.34 |
| Mean row width in spacetime rapidity per event | 7.274597 | 7.274684 | 0.000088 ± 0.000062 |

The standard errors use the independent seed-level paired differences.
The row scan checks spacetime width directly and allows a `1e-9 GeV`
tolerance on negative energy loss from the printed values.

In the full replay at seed 4077371705, the minimum-bias table and binary
collision list matched the original byte for byte. The first change in
string kinematics was line 1256. The original projectile parton at
`y_i = -1.30549400` paired with a different target at
`y_i = -4.78002012`. The replacement has
`eta_s_left = -3.92305809`, `eta_s_right = -1.94213001`, and an energy loss
of 12.0824457 GeV. All 1843 rows had ordered spacetime endpoints and
nonnegative energy loss with a zero-tolerance check on the printed values.

For the MUSIC check, I ran the supplied `MUSIChydro` from isolated
directories with the supplied EOS and `music_input_mode_2`. The only
overrides were `gpu_backend 0` and `Total_evolution_time_tau 0.02`.
Each directory exposed its event through `initial/strings.dat`. The
original failed at line 1256. MUSIC parsed and normalized the regenerated
file, obtaining a source energy of 996470 GeV, longitudinal momentum of
−2510 GeV, baryon number of 397, and electric charge of 154. This check
covers source initialization, normalization, and entry into CPU evolution.
