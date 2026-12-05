import sys, glob, numpy as np
sys.path.insert(0, sys.path[0])
from strings import load, C
for run in sys.argv[1:]:
    ms = []
    for fn in glob.glob(run + "/strings_event_*.dat"):
        h, d = load(fn)
        for s in d[int(h['Nstrings']):]:
            for side in 'lr':
                if s[C['B' + side]] != 0:
                    ms.append(s[C['rem' + side]] * s[C['mass']])
    ms = np.array(ms)
    print(f"{run.split('/')[-1]:>12s}: remnant-row baryons {len(ms)}, remnant mass "
          f"median {np.median(ms):.3f} GeV, < 0.938 GeV: {np.mean(ms < 0.938):.3f}, "
          f"< 0.5 GeV: {np.mean(ms < 0.5):.3f}")
