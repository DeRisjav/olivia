import numpy as np
from .astrometry import triad, project, deproject, radec_of
from .constants import JD_HIP, JD_DR3_START, JD_DR3_END, jyear_to_jd, JULIAN_YEAR_D
from .io import hgca_measurements

LABELS = ('pmra_hip', 'pmdec_hip', 'pmra_hg', 'pmdec_hg', 'pmra_gaia', 'pmdec_gaia')


class _Mission:
    def __init__(self, t, dx, dy, f, sig, tr, t_c):
        self.t, self.dx, self.dy, self.f, self.sig = t, dx, dy, f, sig
        self.tr, self.t_c = tr, t_c
        tau = (t - t_c) / JULIAN_YEAR_D
        A = np.c_[dx, dy, f, dx * tau, dy * tau] / sig[:, None]
        self.L = np.linalg.solve(A.T @ A, A.T) / sig[None, :]


class HGCAModel:
    def __init__(self, row, sky, hip_al, gaia_al, g_ref):
        self.row = row
        self.meas = hgca_measurements(row)
        self.mu = np.concatenate([m[3] for m in self.meas])
        C = np.zeros((6, 6))
        for k, m in enumerate(self.meas):
            C[2 * k:2 * k + 2, 2 * k:2 * k + 2] = m[4]
        self.C = C
        self.Linv = np.linalg.inv(np.linalg.cholesky(C))
        self.sky = sky
        self.ep = {m[0]: (jyear_to_jd(m[1]), jyear_to_jd(m[2])) for m in self.meas}
        self.hip = _Mission(hip_al.t, hip_al.dx, hip_al.dy, hip_al.f, hip_al.sig, hip_al.tr, JD_HIP)
        sel = (gaia_al.t >= JD_DR3_START) & (gaia_al.t <= JD_DR3_END)
        if sel.sum() < 6:
            raise ValueError('fewer than 6 DR4 transits inside the EDR3 window: cannot model the HGCA Gaia proper motion')
        g16 = jyear_to_jd(2016.0)
        u16 = sky.path(g_ref, np.array([g16]))[0][:, 0]
        self.gaia = _Mission(gaia_al.t[sel], gaia_al.dx[sel], gaia_al.dy[sel], gaia_al.f[sel], gaia_al.sig[sel],
                             triad(*radec_of(u16)), g16)
        self.gaia_sel = sel
        self.n_gaia = int(sel.sum())
        self.relinearize(g_ref)

    def _fit(self, m, g, orb):
        u, plx_t, _ = self.sky.path(g, m.t)
        xi, eta = project(u, m.tr)
        if orb is not None:
            xi = xi + orb[0]; eta = eta + orb[1]
        return m.L @ (m.dx * xi + m.dy * eta + m.f * plx_t)

    def exact(self, g, orb_hip=None, orb_gaia=None):
        xh = self._fit(self.hip, g, orb_hip)
        xg = self._fit(self.gaia, g, orb_gaia)
        (eh_ra, eh_de), (eg_ra, eg_de) = self.ep['hip'], self.ep['gaia']
        def pos(x, m, e_ra, e_de):
            return (x[0] + x[3] * (e_ra - m.t_c) / JULIAN_YEAR_D, x[1] + x[4] * (e_de - m.t_c) / JULIAN_YEAR_D)
        ph = deproject(*pos(xh, self.hip, eh_ra, eh_de), self.hip.tr)[:, 0]
        pg = deproject(*pos(xg, self.gaia, eg_ra, eg_de), self.gaia.tr)[:, 0]
        mid = triad(*radec_of(ph / np.linalg.norm(ph) + pg / np.linalg.norm(pg)))
        xh_m, eh_m = project(ph[:, None], mid)
        xg_m, eg_m = project(pg[:, None], mid)
        hg = np.array([(xg_m - xh_m).item() / ((eg_ra - eh_ra) / JULIAN_YEAR_D),
                       (eg_m - eh_m).item() / ((eg_de - eh_de) / JULIAN_YEAR_D)])
        return np.r_[xh[3:5], hg, xg[3:5]]

    def relinearize(self, g_ref):
        self.g_ref = np.asarray(g_ref, float).copy()
        self.h0 = self.exact(self.g_ref)
        steps = np.array([1e-2, 1e-2, 1e-3, 1e-3, 1e-3])
        self.H = np.empty((6, 5))
        for k in range(5):
            dg = np.zeros(5); dg[k] = steps[k]
            self.H[:, k] = (self.exact(self.g_ref + dg) - self.exact(self.g_ref - dg)) / (2 * steps[k])
        (eh_ra, eh_de), (eg_ra, eg_de) = self.ep['hip'], self.ep['gaia']
        self._dt_ra = (eg_ra - eh_ra) / JULIAN_YEAR_D
        self._dt_de = (eg_de - eh_de) / JULIAN_YEAR_D
        self._tau = {'hip': ((eh_ra - self.hip.t_c) / JULIAN_YEAR_D, (eh_de - self.hip.t_c) / JULIAN_YEAR_D),
                     'gaia': ((eg_ra - self.gaia.t_c) / JULIAN_YEAR_D, (eg_de - self.gaia.t_c) / JULIAN_YEAR_D)}

    def orbit_part(self, orb_hip, orb_gaia):
        xh = self.hip.L @ (self.hip.dx * orb_hip[0] + self.hip.dy * orb_hip[1])
        xg = self.gaia.L @ (self.gaia.dx * orb_gaia[0] + self.gaia.dy * orb_gaia[1])
        th, tg = self._tau['hip'], self._tau['gaia']
        pra = (xg[0] + xg[3] * tg[0]) - (xh[0] + xh[3] * th[0])
        pde = (xg[1] + xg[4] * tg[1]) - (xh[1] + xh[4] * th[1])
        return np.r_[xh[3:5], pra / self._dt_ra, pde / self._dt_de, xg[3:5]]

    def predict(self, dg, orb_hip, orb_gaia):
        return self.h0 + self.H @ dg + self.orbit_part(orb_hip, orb_gaia)

    def chi2(self, pred):
        r = self.Linv @ (self.mu - pred)
        return float(r @ r)
