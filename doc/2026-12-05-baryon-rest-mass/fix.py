"""Prototype of the baryon rest-mass fix on existing string files.

Every baryon charge B at (x_end, eta_B, y_B) gets a point source with
four-momentum |B| mN (cosh y_B, sinh y_B), deposited with the same Gaussians
as the baryon density.  The event's E and Pz are restored by one of:

  global : the string-centre sources are refitted as in MUSIC
           (hydro_source_strings.cpp): common energy factor alpha and common
           rapidity shift delta, remnants (and baryon sources) fixed.
  own    : E_B is first taken from the baryon's own row (remnant end on the
           baryon's side, then the string centre, then the other remnant end);
           whatever is left, and the Pz mismatch, goes to the global fit.
  capped : as own, but a baryon source keeps only the energy its row gave
           (nothing is borrowed); the global fit only corrects Pz.
  onstring: the baryon charge (density and nothing else) is moved to the
           string's transverse position at its eta_s (x_perp; remnant rows
           have x_perp = x_l = x_r); no rest mass.
  onstring_capped: onstring first, then capped (the rest-mass source is at
           the new baryon position).

A centre source loses energy by a uniform scale of its profile.  Outputs:
fraction of the baryon number in cells (0.2 fm x 0.2 fm x 0.1) where the
invariant mass density M = sqrt(E^2 - Pz^2) of all deposited sources is below
mN nB, split by string rows and remnant rows; mid-rapidity dE/deta change
(paired, per event); the refit parameters; dE/deta ratios in unit eta bins.

usage: fix.py mN run_dir nev [variant ...]

Events in which a variant has no solution are left out of every variant;
name variants (base is always run) to avoid that.
"""
import sys, glob
import numpy as np
sys.path.insert(0, sys.path[0])
from strings import load, Grid, gauss_eta, C, SIG_ETA

mN = float(sys.argv[1])
files = sorted(glob.glob(sys.argv[2] + "/strings_event_*.dat"),
               key=lambda f: int(f.split('_')[-1].split('.')[0]))[:int(sys.argv[3])]
ETA = np.arange(-12, 12 + 1e-9, 0.02)   # fine grid for norms and fits


def shape(eta, el, er):
    """MakeDensity shape without the cosh(y) weight."""
    sh = ((eta > el) & (eta < er)).astype(float)
    dr, dl = eta - er, el - eta
    sh += np.where((dr > 0) & (dr < 5 * SIG_ETA), np.exp(-dr**2 / (2 * SIG_ETA**2)), 0)
    sh += np.where((dl > 0) & (dl < 5 * SIG_ETA), np.exp(-dl**2 / (2 * SIG_ETA**2)), 0)
    return sh


def rap(eta, el, er, yl, yr):
    return np.where(eta <= el, yl, np.where(eta >= er, yr,
                    yl + (yr - yl) * (eta - el) / max(er - el, 1e-16)))


class Centre:
    def __init__(self, s, E):
        self.x, self.y = s[C['x']], s[C['y']]
        self.a = (s[C['etal']], s[C['etar']], s[C['ylf']], s[C['yrf']])
        self.E = E
        sh = shape(ETA, self.a[0], self.a[1])
        yy = rap(ETA, *self.a)
        self.plus = np.sum(sh * np.exp(yy))
        self.minus = np.sum(sh * np.exp(-yy))
        self.delta = 0.

    def v(self, d):
        p, m = self.plus * np.exp(d), self.minus * np.exp(-d)
        return (p - m) / (p + m)

    def profile(self, eta):
        sh = shape(eta, self.a[0], self.a[1])
        yy = rap(eta, *self.a) + self.delta
        norm = 0.5 * (self.plus * np.exp(self.delta) + self.minus * np.exp(-self.delta)) * (ETA[1] - ETA[0])
        return self.E * sh * np.cosh(yy) / norm, self.E * sh * np.sinh(yy) / norm


class Point:
    delta = 0.

    def __init__(self, x, y, eta, yr, E, B=0., kind='r', side=None):
        self.x, self.y, self.eta, self.yr, self.E, self.B = x, y, eta, yr, E, B
        self.kind, self.side = kind, side

    def v(self, d=0.):
        return np.tanh(self.yr)

    def profile(self, eta):
        g = gauss_eta(eta, self.eta)
        return self.E * g * np.cosh(self.yr) / np.cosh(self.yr), self.E * g * np.tanh(self.yr)


def sources(d, nstr=10**9):
    rows = []
    for irow, s in enumerate(d):
        m = s[C['mass']]
        Ec = m * (np.cosh(s[C['yli']]) + np.cosh(s[C['yri']])
                  - np.cosh(s[C['ylf']]) - np.cosh(s[C['yrf']]))
        row = {'c': Centre(s, Ec) if Ec > 0 else None, 'r': {}, 'b': {},
               'xc': (s[C['x']], s[C['y']])}
        for side in 'lr':
            if s[C['rem' + side]] > 0:
                yy = s[C['y' + side + 'f']]
                row['r'][side] = Point(s[C['x' + side]], s[C['y' + side]],
                                       s[C['eta' + side]], yy,
                                       s[C['rem' + side]] * m * np.cosh(yy))
            B = s[C['B' + side]]
            if B != 0:
                row['b'][side] = Point(s[C['x' + side]], s[C['y' + side]],
                                       s[C['etaB' + side]], s[C['yB' + side]],
                                       0., B, 'b' if irow < nstr else 'B', side)
        rows.append(row)
    return rows


def totals(rows):
    E = P = 0.
    for r in rows:
        srcs = list(r['r'].values()) + list(r['b'].values())
        if r['c'] is not None:
            srcs.append(r['c'])
        for x in srcs:
            v = x.v(x.delta) if isinstance(x, Centre) else x.v()
            E += x.E
            P += x.E * v
    return E, P


def fit(rows, E0, P0):
    """MUSIC-style refit of string centres to (E0, P0)."""
    cs = [r['c'] for r in rows if r['c'] is not None and r['c'].E > 0]
    Efix = Pfix = 0.
    for r in rows:
        for x in list(r['r'].values()) + list(r['b'].values()):
            Efix += x.E
            Pfix += x.E * x.v()
    Ein = sum(c.E for c in cs)
    Et, Pt = E0 - Efix, P0 - Pfix
    if Et <= abs(Pt) or Ein <= 0:
        return None
    alpha = Et / Ein
    vt = Pt / Et
    lo, hi = -1., 1.
    vel = lambda d: sum(c.E * c.v(d) for c in cs) / Ein
    while vel(lo) > vt and lo > -2048: lo *= 2
    while vel(hi) < vt and hi < 2048: hi *= 2
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if vel(mid) < vt: lo = mid
        else: hi = mid
    for c in cs:
        c.E *= alpha
        c.delta = 0.5 * (lo + hi)
    return alpha, 0.5 * (lo + hi)


SHORT = {'b': [0, 0], 'B': [0, 0]}


def take_own(rows):
    """subtract E_B from the baryon's own row; return the energy not found."""
    short = 0.
    nshort = 0
    for r in rows:
        for side, b in r['b'].items():
            need = b.E
            other = 'l' if side == 'r' else 'r'
            for src in (r['r'].get(side), r['c'], r['r'].get(other)):
                if src is None or need <= 0:
                    continue
                t = min(src.E, need)
                src.E -= t
                need -= t
            b.given = b.E - need
            SHORT[b.kind][0] += 1
            if need > 1e-12:
                SHORT[b.kind][1] += 1
                short += need
                nshort += 1
    return short, nshort


def rows_cap(rows):
    for r in rows:
        for b in r['b'].values():
            b.E = b.given


def grid_of(rows, only=None):
    g = Grid()
    for r in rows:
        srcs = list(r['r'].values()) + list(r['b'].values())
        if r['c'] is not None:
            srcs.append(r['c'])
        for x in srcs:
            fE, fP = x.profile(g.eta)
            fB = x.B * gauss_eta(g.eta, x.eta) if isinstance(x, Point) and x.B else None
            if only is not None:
                if fB is None or x.kind != only:
                    continue
                fE, fP = 0 * fE, 0 * fP
            g.add(x.x, x.y, fE, fP, fB)
    return g


def dEdeta(g):
    return g.E.sum(axis=(0, 1)) * g.dx**2


def deficit(g, gk=None):
    M = np.sqrt(np.clip(g.E**2 - g.P**2, 0, None))
    sel = g.B > 1e-12
    w = g.B[sel]
    r = M[sel] / (mN * w)
    if gk is not None:
        wk = gk.B[sel]
        return np.sum(wk[r < 1 - 1e-6]), np.sum(wk)
    return np.sum(w[r < 1 - 1e-6]), np.sum(w)


VARIANTS = ('base',) + (tuple(sys.argv[4:])
                        or ('global', 'own', 'capped', 'onstring',
                            'onstring_capped'))
res = {k: dict(de=[], bad=0., tot=0., badS=0., totS=0., badR=0., totR=0., fits=[], short=0., nshort=0, nB=0, EB=0., E0=0.)
       for k in VARIANTS}
failed = {k: 0 for k in VARIANTS}
for fn in files:
    h, d = load(fn)
    ev = {}
    for k in VARIANTS:
        rows = sources(d, int(h['Nstrings']))
        E0, P0 = totals(rows)
        acc = dict(EB=0., nB=0, short=0., nshort=0, fit=(1., 0.), E0=E0)
        if k.startswith('onstring'):
            for r in rows:
                for b in r['b'].values():
                    b.x, b.y = r['xc']
        if k != 'base' and k != 'onstring':
            for r in rows:
                for b in r['b'].values():
                    b.E = abs(b.B) * mN * np.cosh(b.yr)
                    acc['EB'] += b.E
                    acc['nB'] += 1
            if k in ('own', 'capped', 'onstring_capped'):
                acc['short'], acc['nshort'] = take_own(rows)
            if k in ('capped', 'onstring_capped'):
                rows_cap(rows)
            f = fit(rows, E0, P0)
            if f is None:
                failed[k] += 1
                ev = None
                break
            acc['fit'] = f
            E1, P1 = totals(rows)
            assert abs(E1 - E0) < 1e-6 * E0 and abs(P1 - P0) < 1e-6 * max(E0, 1), (E0, E1, P0, P1)
        g = grid_of(rows)
        acc['de'] = dEdeta(g)
        acc['bad'], acc['tot'] = deficit(g)
        acc['badS'], acc['totS'] = deficit(g, grid_of(rows, 'b'))
        acc['badR'], acc['totR'] = deficit(g, grid_of(rows, 'B'))
        ev[k] = acc
    if ev is None:
        continue
    for k, a in ev.items():
        v = res[k]
        v['de'].append(a['de'])
        v['bad'] += a['bad']
        v['tot'] += a['tot']
        for q in ('badS', 'totS', 'badR', 'totR'):
            v[q] += a[q]
        v['E0'] += a['E0']
        if k != 'base':
            v['fits'].append(a['fit'])
            for q in ('EB', 'nB', 'short', 'nshort'):
                v[q] += a[q]
print("events where the global refit has no solution:", failed)

eta = Grid().eta
mid = np.abs(eta) < 0.5
name = sys.argv[2].rstrip('/').split('/')[-1]
base = np.array(res['base']['de'])
print(f"== {name}: {len(files)} events, mN = {mN} GeV")
for k, v in res.items():
    de = np.array(v['de'])
    line = (f"  {k:6s}: B in cells with M < mN nB: {v['bad'] / v['tot']:.4f}"
            f" (string rows {v['badS'] / max(v['totS'], 1e-30):.4f}, remnant rows {v['badR'] / max(v['totR'], 1e-30):.4f})")
    if k != 'base':
        diff = de[:, mid].mean(axis=1) - base[:, mid].mean(axis=1)
        rel = diff.mean() / base[:, mid].mean()
        line += (f"; dE/deta(|eta|<0.5) change {rel*100:+.2f}% "
                 f"(+-{diff.std()/np.sqrt(len(diff))/base[:, mid].mean()*100:.2f}%)")
        a = np.array(v['fits'])
        line += (f"; E_B/E_event {v['EB'] / v['E0']:.3f}"
                 f"; fit alpha {a[:,0].mean():.4f} [{a[:,0].min():.4f},{a[:,0].max():.4f}]"
                 f", delta {a[:,1].mean():+.4f} [{a[:,1].min():+.4f},{a[:,1].max():+.4f}]")
        if k in ('own', 'capped', 'onstring_capped'):
            line += (f"; baryons not covered by own row {v['nshort'] / v['nB']:.3f}"
                     f" (energy {v['short'] / max(v['EB'], 1e-30):.3f} of E_B)")
    print(line)
# profile comparison in coarse eta bins
edges = np.arange(-6, 6.01, 1.)
print("  eta bin    base dE/deta  " + "  ".join(f"{k:>10s}/base" for k in VARIANTS[1:]))
for lo, hi in zip(edges[:-1], edges[1:]):
    s = (eta >= lo) & (eta < hi)
    b = base[:, s].mean()
    r = [np.array(res[k]['de'])[:, s].mean() / b if b else 0 for k in VARIANTS[1:]]
    print(f"  [{lo:+.0f},{hi:+.0f})  {b:12.3f}  " + "  ".join(f"{x:15.4f}" for x in r))
for k in VARIANTS[1:]:
    a = np.array(res[k]['fits'])[:, 1]
    print(f"  {k}: events {len(a)}, |delta| > 0.1 in {np.sum(np.abs(a) > 0.1)}, > 0.5 in {np.sum(np.abs(a) > 0.5)}")
if set(VARIANTS) & {'own', 'capped', 'onstring_capped'}:
  print(f"  own-row shortfall (counted in own and capped): string-row baryons "
      f"{SHORT['b'][1] / max(SHORT['b'][0], 1):.3f}, remnant-row baryons "
      f"{SHORT['B'][1] / max(SHORT['B'][0], 1):.3f}")
