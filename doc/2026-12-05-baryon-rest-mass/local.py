"""Local test: invariant mass density M = sqrt(E^2 - Pz^2) of the deposited
sources versus mN * nB, cell by cell (time-integrated sources).

usage: local.py mN run_dir [max_events]
Prints the fraction of the baryon number in cells with M < mN nB, and with
M < 2 mN nB, and the eta-integrated dE/deta and dNB/deta at |eta| < 0.5.
"""
import sys, glob
import numpy as np
sys.path.insert(0, sys.path[0])
from strings import load, Grid, deposit

mN = float(sys.argv[1])
files = sorted(glob.glob(sys.argv[2] + "/strings_event_*.dat"),
               key=lambda f: int(f.split('_')[-1].split('.')[0]))
nmax = int(sys.argv[3]) if len(sys.argv) > 3 else len(files)
f1, f2, Bt = [], [], []
pool = [0., 0.]
for fn in files[:nmax]:
    h, d = load(fn)
    g = Grid()
    deposit(g, d)
    M = np.sqrt(np.clip(g.E**2 - g.P**2, 0, None))
    B = g.B
    sel = B > 1e-12
    w = B[sel]
    r = M[sel] / (mN * w)
    pool[0] += np.sum(w[r < 1]); pool[1] += np.sum(w)
    f1.append(np.sum(w[r < 1]) / np.sum(w))
    f2.append(np.sum(w[r < 2]) / np.sum(w))
f1, f2 = np.array(f1), np.array(f2)
n = len(f1)
print(f"{sys.argv[2].split('/')[-1]:>10s} {n:4d} ev: frac(B with M<mN nB) = "
      f"{f1.mean():.3f}+-{f1.std()/np.sqrt(n):.3f}, frac(M<2mN nB) = "
      f"{f2.mean():.3f}+-{f2.std()/np.sqrt(n):.3f}; pooled frac(M<mN nB) = {pool[0]/pool[1]:.3f}")
