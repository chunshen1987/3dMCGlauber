"""Which baryons sit where M < mN nB: split by row kind (string or remnant
row) and test the transverse offset (baryon at its end x vs string centre).

usage: breakdown.py mN run_dir nev
"""
import sys, glob
import numpy as np
sys.path.insert(0, sys.path[0])
from strings import load, Grid, deposit, row_sources, gauss_eta, C

mN = float(sys.argv[1])
files = sorted(glob.glob(sys.argv[2] + "/strings_event_*.dat"),
               key=lambda f: int(f.split('_')[-1].split('.')[0]))[:int(sys.argv[3])]
acc = {}
for fn in files:
    h, d = load(fn)
    n = int(h['Nstrings'])
    g = Grid()
    deposit(g, d)
    M = np.sqrt(np.clip(g.E**2 - g.P**2, 0, None))
    for kind, rows in (('string rows', d[:n]), ('remnant rows', d[n:])):
        for at_centre in (False, True):
            gb = Grid()
            for s in rows:
                for side in 'lr':
                    B = s[C['B' + side]]
                    if B == 0:
                        continue
                    xc = s[C['x']] if at_centre else s[C['x' + side]]
                    yc = s[C['y']] if at_centre else s[C['y' + side]]
                    gg = B * gauss_eta(gb.eta, s[C['etaB' + side]])
                    gb.add(xc, yc, 0 * gg, 0 * gg, gg)
            Btot = g.B if not at_centre else (g.B - 0)  # total B for ratio
            sel = gb.B > 1e-12
            r = M[sel] / (mN * np.maximum(g.B[sel], 1e-30))
            key = (kind, at_centre)
            a = acc.setdefault(key, [0., 0.])
            a[0] += np.sum(gb.B[sel][r < 1])
            a[1] += np.sum(gb.B[sel])
T = sum(v[1] for k, v in acc.items() if not k[1])
for (kind, ac), (bad, tot) in acc.items():
    print(f"  {sys.argv[2].split('/')[-1]:>10s} {kind:13s} "
          f"{'B at string centre x' if ac else 'B at end x (as MUSIC)':22s}: "
          f"share of B {tot / T:.2f}, in deficit cells {bad / tot:.3f}")
