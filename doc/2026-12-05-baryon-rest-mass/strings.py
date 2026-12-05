"""Shared helpers: read 3dMCGlauber string files and deposit sources on a grid.

The deposition follows MakeDensity.cpp (eta profiles, sigma_eta = 0.5,
sigma_x = 0.4 fm) except that, like MUSIC, end sources (remnants, baryons)
sit at the transverse position of their end (x_l or x_r) and the string
centre at x_perp.  Every source carries E and p_z, so the invariant mass
of a cell is available.
"""
import re
import numpy as np

SIG_ETA, SIG_X = 0.5, 0.4
C = dict(mass=0, x=5, y=6, xl=7, yl=8, xr=9, yr=10, etal=11, etar=12,
         ylf=13, yrf=14, reml=15, remr=16, yli=17, yri=18,
         etaBl=19, etaBr=20, yBl=21, yBr=22, Bl=23, Br=24)


def load(fn):
    with open(fn) as f:
        head = f.readline()
    h = dict(re.findall(r"(\w+) = ([-+\d.eE]+)", head))
    d = np.loadtxt(fn, ndmin=2)
    return {k: float(v) for k, v in h.items()}, d


class Grid:
    def __init__(self, dx=0.2, xmax=12., deta=0.1, etamax=8.):
        self.x = np.arange(-xmax, xmax + 1e-9, dx)
        self.eta = np.arange(-etamax, etamax + 1e-9, deta)
        self.dx, self.deta = dx, deta
        n = (len(self.x), len(self.x), len(self.eta))
        self.E = np.zeros(n)
        self.P = np.zeros(n)
        self.B = np.zeros(n)

    def _tr(self, xc, yc):
        """transverse Gaussian window (slices, weights), normalised to 1."""
        h = int(np.ceil(5 * SIG_X / self.dx))
        i0 = int(round((xc - self.x[0]) / self.dx))
        j0 = int(round((yc - self.x[0]) / self.dx))
        si = slice(max(i0 - h, 0), min(i0 + h + 1, len(self.x)))
        sj = slice(max(j0 - h, 0), min(j0 + h + 1, len(self.x)))
        gx = np.exp(-(self.x[si] - xc)**2 / (2 * SIG_X**2))
        gy = np.exp(-(self.x[sj] - yc)**2 / (2 * SIG_X**2))
        w = np.outer(gx, gy)
        return si, sj, w / (2 * np.pi * SIG_X**2)

    def add(self, xc, yc, fE, fP, fB=None):
        si, sj, w = self._tr(xc, yc)
        self.E[si, sj, :] += w[:, :, None] * fE[None, None, :]
        self.P[si, sj, :] += w[:, :, None] * fP[None, None, :]
        if fB is not None:
            self.B[si, sj, :] += w[:, :, None] * fB[None, None, :]


def gauss_eta(eta, c):
    return np.exp(-(eta - c)**2 / (2 * SIG_ETA**2)) / (np.sqrt(2 * np.pi) * SIG_ETA)


def centre_profile(eta, eta_l, eta_r, y_l, y_r):
    """normalised (per unit eta) energy shape and rapidity of a string centre."""
    y = np.where(eta <= eta_l, y_l, np.where(eta >= eta_r, y_r,
                 y_l + (y_r - y_l) * (eta - eta_l) / max(eta_r - eta_l, 1e-16)))
    f = np.where((eta > eta_l) & (eta < eta_r), np.cosh(y), 0.)
    dr, dl = eta - eta_r, eta_l - eta
    f = f + np.where((dr > 0) & (dr < 5 * SIG_ETA),
                     np.exp(-dr**2 / (2 * SIG_ETA**2)) * np.cosh(y_r), 0.)
    f = f + np.where((dl > 0) & (dl < 5 * SIG_ETA),
                     np.exp(-dl**2 / (2 * SIG_ETA**2)) * np.cosh(y_l), 0.)
    # analytic norm over the whole string (MakeDensity sums over all eta)
    deta = eta_r - eta_l
    if deta > 1e-12 and abs(y_r - y_l) > 1e-12:
        inner = deta / (y_r - y_l) * (np.sinh(y_r) - np.sinh(y_l))
    else:
        inner = deta * np.cosh(y_l)
    tail = np.sqrt(np.pi / 2) * SIG_ETA * (np.cosh(y_l) + np.cosh(y_r))
    return f / (inner + tail), y


def row_sources(s):
    """list of sources (kind, xc, yc, eta, y, E, B) for one row; the centre
    is ('c', xc, yc, (eta_l, eta_r, y_l, y_r), None, E, 0)."""
    m = s[C['mass']]
    out = []
    Ec = m * (np.cosh(s[C['yli']]) + np.cosh(s[C['yri']])
              - np.cosh(s[C['ylf']]) - np.cosh(s[C['yrf']]))
    if Ec > 0:
        out.append(('c', s[C['x']], s[C['y']],
                    (s[C['etal']], s[C['etar']], s[C['ylf']], s[C['yrf']]),
                    None, Ec, 0.))
    for side in 'lr':
        rem = s[C['rem' + side]]
        if rem > 0:
            y = s[C['y' + side + 'f']]
            out.append(('r', s[C['x' + side]], s[C['y' + side]],
                        s[C['eta' + side]], y, rem * m * np.cosh(y), 0.))
        B = s[C['B' + side]]
        if B != 0:
            out.append(('b', s[C['x' + side]], s[C['y' + side]],
                        s[C['etaB' + side]], s[C['yB' + side]], 0., B))
    return out


def deposit(grid, rows):
    eta = grid.eta
    for s in rows:
        for kind, xc, yc, a, y, E, B in row_sources(s):
            if kind == 'c':
                f, yy = centre_profile(eta, *a)
                grid.add(xc, yc, E * f, E * f * np.tanh(yy))
            else:
                g = gauss_eta(eta, a)
                grid.add(xc, yc, E * g, E * g * np.tanh(y),
                         B * g if B != 0 else None)


def four_momentum(rows):
    E = P = 0.
    for s in rows:
        for kind, xc, yc, a, y, e, B in row_sources(s):
            if kind == 'c':
                el, er, yl, yr = a
                # uniform rest mass per unit rapidity on [yl, yr]
                if yr - yl > 1e-12:
                    E += e
                    P += e * (np.cosh(yr) - np.cosh(yl)) / (np.sinh(yr) - np.sinh(yl))
                else:
                    E += e
                    P += e * np.tanh(yl)
            else:
                E += e
                P += e * np.tanh(y)
    return E, P
