import numpy as np
from .constants import JD_ORVARA_REF, AU_PER_DAY_MS
from .kepler import solve_kepler

PLANET_KEYS = ('msec', 'sau', 'esino', 'ecoso', 'inc', 'asc', 'lam')


class PlanetSet:

    def __init__(self, mpri, pl):
        pl = np.atleast_2d(np.asarray(pl, float))
        self.n = pl.shape[0]
        self.mpri = float(mpri)
        self.msec, self.sau, self.esino, self.ecoso, self.inc, self.asc, self.lam = pl.T
        self.mint = np.array([self.mpri + np.sum(self.msec[self.sau < self.sau[i]]) for i in range(self.n)])
        self.mtot = self.mint + self.msec
        self.e = self.esino ** 2 + self.ecoso ** 2
        self.omega = np.arctan2(self.esino, self.ecoso)
        self.per_yr = np.sqrt(self.sau ** 3 / self.mtot)
        self.per_d = self.per_yr * 365.25
        self.frac = self.msec / self.mtot
        sw, cw = np.sin(self.omega), np.cos(self.omega)
        sO, cO = np.sin(self.asc), np.cos(self.asc)
        ci = np.cos(self.inc)
        self.A = cw * cO - sw * sO * ci
        self.B = cw * sO + sw * cO * ci
        self.F = -sw * cO - cw * sO * ci
        self.G = -sw * sO + cw * cO * ci
        sq = np.sqrt(np.clip(1.0 - self.e ** 2, 1e-300, None))
        self.K = 2 * np.pi * self.sau * np.sin(self.inc) / (self.per_d * sq) * AU_PER_DAY_MS * self.frac
        self.sinw, self.cosw = sw, cw

    def mean_anomaly(self, i, t_jd):
        return 2 * np.pi * (np.asarray(t_jd, float) - JD_ORVARA_REF) / self.per_d[i] + self.lam[i] - self.omega[i]

    def solve(self, i, t_jd):
        return solve_kepler(self.mean_anomaly(i, t_jd), self.e[i])

    def offsets_rv(self, i, t_jd, need_rv=True, need_ast=True):
        E, sE, cE = self.solve(i, t_jd)
        e = self.e[i]
        out = {}
        if need_ast:
            X = cE - e
            Y = np.sqrt(1 - e * e) * sE
            a1 = -self.sau[i] * self.frac[i]
            out['dra'] = a1 * (self.B[i] * X + self.G[i] * Y)
            out['ddec'] = a1 * (self.A[i] * X + self.F[i] * Y)
        if need_rv:
            den = 1 - e * cE
            cnu = (cE - e) / den
            snu = np.sqrt(1 - e * e) * sE / den
            out['rv'] = self.K[i] * (cnu * self.cosw[i] - snu * self.sinw[i] + e * self.cosw[i])
        return out


def star_rv(ps, t_jd):
    t_jd = np.asarray(t_jd, float)
    rv = np.zeros_like(t_jd)
    for i in range(ps.n):
        rv += ps.offsets_rv(i, t_jd, need_ast=False)['rv']
    return rv


def star_offsets(ps, t_jd, per_planet=False):
    t_jd = np.asarray(t_jd, float)
    dra, ddec = np.zeros_like(t_jd), np.zeros_like(t_jd)
    parts = []
    for i in range(ps.n):
        o = ps.offsets_rv(i, t_jd, need_rv=False)
        dra += o['dra']; ddec += o['ddec']
        parts.append((o['dra'], o['ddec']))
    return (dra, ddec, parts) if per_planet else (dra, ddec)


def elements_from_rv(mpri, P_d, K, e, omega, M0_ref, inc=np.pi / 2, asc=0.0, mint_extra=0.0):
    mint = mpri + mint_extra
    P_yr = P_d / 365.25
    sq = np.sqrt(1 - e * e)
    m = 1e-3
    for _ in range(100):
        a = (P_yr ** 2 * (mint + m)) ** (1 / 3)
        Kunit = 2 * np.pi * a * np.sin(inc) / (P_d * sq) * AU_PER_DAY_MS
        m_new = K / Kunit * (mint + m)
        if abs(m_new - m) < 1e-14:
            m = m_new
            break
        m = m_new
    a = (P_yr ** 2 * (mint + m)) ** (1 / 3)
    lam = M0_ref + omega
    return np.array([m, a, np.sqrt(e) * np.sin(omega), np.sqrt(e) * np.cos(omega), inc, asc, lam])
