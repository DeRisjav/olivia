import numpy as np
from .constants import MAS2RAD, RAD2MAS, A_V, TAU_A_YR, PC_AU, JD_HIP, JULIAN_YEAR_D

HIP_FRAME_EPS0_MAS = (-0.401, -1.138, +0.335)
HIP_FRAME_OMEGA_MAS_YR = (-0.072, +0.215, +0.077)


def triad(ra_deg, dec_deg):
    a, d = np.radians(ra_deg), np.radians(dec_deg)
    p = np.array([-np.sin(a), np.cos(a), 0.0])
    q = np.array([-np.sin(d) * np.cos(a), -np.sin(d) * np.sin(a), np.cos(d)])
    r = np.array([np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)])
    return p, q, r


def radec_of(u):
    u = np.asarray(u, float)
    ra = np.degrees(np.arctan2(u[1], u[0])) % 360
    dec = np.degrees(np.arctan2(u[2], np.hypot(u[0], u[1])))
    return ra, dec


def project(u, tr):
    p, q, r = tr
    den = r @ u
    return (p @ u) / den * RAD2MAS, (q @ u) / den * RAD2MAS


def deproject(xi, eta, tr):
    p, q, r = tr
    return r[:, None] + np.outer(p, np.asarray(xi) * MAS2RAD) + np.outer(q, np.asarray(eta) * MAS2RAD)


def time_factor(plx_mas, mu2, mur, t):
    tau = TAU_A_YR * PC_AU * 1000.0 / plx_mas
    Z = np.sqrt(1.0 + (mu2 + mur ** 2) * t ** 2 + 2.0 * t * (tau * mu2 + mur))
    return (t + 2.0 * tau) / (t + tau * (1.0 + Z - mur * t))


class SkyFrame:

    def __init__(self, ra0_deg, dec0_deg, t_ref_jd, vr_kms=0.0, light_time=True):
        self.ra0, self.dec0 = float(ra0_deg), float(dec0_deg)
        self.tr = triad(self.ra0, self.dec0)
        self.t_ref = float(t_ref_jd)
        self.vr = float(vr_kms)
        self.light_time = bool(light_time)

    def path(self, g, t_jd):
        dra, ddec, plx, pma, pmd = [float(x) for x in g]
        p, q, r = self.tr
        r0 = r + p * dra * MAS2RAD + q * ddec * MAS2RAD
        r0 /= np.linalg.norm(r0)
        p0, q0, _ = triad(*radec_of(r0))
        mua, mud = pma * MAS2RAD, pmd * MAS2RAD
        mur = self.vr * plx / A_V * MAS2RAD
        t = (np.asarray(t_jd, float) - self.t_ref) / JULIAN_YEAR_D
        fT = time_factor(plx, mua ** 2 + mud ** 2, mur, t) if self.light_time else np.ones_like(t)
        ts = t * fT
        u = np.outer(r0, 1.0 + mur * ts) + np.outer(p0 * mua + q0 * mud, ts)
        plx_t = plx / np.linalg.norm(u, axis=0)
        return u, plx_t, self.t_ref + ts * JULIAN_YEAR_D


class ALSet:
    
    def __init__(self, name, t_jd, dx, dy, f, w, sig, tangent, frame='gaia', meta=None):
        self.name = name
        self.t = np.asarray(t_jd, float)
        self.dx, self.dy, self.f = (np.asarray(v, float) for v in (dx, dy, f))
        self.w, self.sig = np.asarray(w, float), np.asarray(sig, float)
        self.tangent = tuple(float(x) for x in tangent)
        self.tr = triad(*self.tangent)
        self.frame = frame
        self.meta = dict(meta or {})

    def __len__(self):
        return len(self.t)

    def subset(self, mask, name=None):
        m = np.asarray(mask)
        return ALSet(name or self.name, self.t[m], self.dx[m], self.dy[m], self.f[m], self.w[m], self.sig[m],
                     self.tangent, self.frame, self.meta)


class FrameRotation:
    def __init__(self, eps0_mas=HIP_FRAME_EPS0_MAS, omega_mas_yr=HIP_FRAME_OMEGA_MAS_YR, t0_jd=JD_HIP):
        self.eps0 = np.asarray(eps0_mas, float) * MAS2RAD
        self.omega = np.asarray(omega_mas_yr, float) * MAS2RAD
        self.t0 = float(t0_jd)

    def apply(self, u, t_jd):
        dt = (np.asarray(t_jd, float) - self.t0) / JULIAN_YEAR_D
        eps = self.eps0[:, None] + self.omega[:, None] * dt[None, :]
        return u + np.cross(eps, u, axis=0)


def al_exact(sky, g, al, rot=None, orbit_xy=None):
    u, plx_t, _ = sky.path(g, al.t)
    xi, eta = project(u, sky.tr)
    if orbit_xy is not None:
        xi = xi + orbit_xy[0]
        eta = eta + orbit_xy[1]
    if al.frame == 'hip':
        uu = deproject(xi, eta, sky.tr)
        if rot is not None:
            uu = rot.apply(uu, al.t)
        xi, eta = project(uu, al.tr)
    else:
        if al.tangent != (sky.ra0, sky.dec0):
            xi, eta = project(deproject(xi, eta, sky.tr), al.tr)
    return al.dx * xi + al.dy * eta + al.f * plx_t


G_STEPS = np.array([1e-2, 1e-2, 1e-3, 1e-3, 1e-3])


def linearize(sky, g_ref, al, rot=None):
    g_ref = np.asarray(g_ref, float)
    m0 = al_exact(sky, g_ref, al, rot)
    J = np.empty((len(al), 5))
    for k in range(5):
        dg = np.zeros(5); dg[k] = G_STEPS[k]
        J[:, k] = (al_exact(sky, g_ref + dg, al, rot) - al_exact(sky, g_ref - dg, al, rot)) / (2 * G_STEPS[k])
    h = 1.0
    z = np.zeros(len(al))
    cx = (al_exact(sky, g_ref, al, rot, (z + h, z)) - al_exact(sky, g_ref, al, rot, (z - h, z))) / (2 * h)
    cy = (al_exact(sky, g_ref, al, rot, (z, z + h)) - al_exact(sky, g_ref, al, rot, (z, z - h))) / (2 * h)
    t_emit = sky.path(g_ref, al.t)[2]
    return m0, J, cx, cy, t_emit


def linear_5p(al, t_ref_jd):
    t = (al.t - t_ref_jd) / JULIAN_YEAR_D
    A = np.c_[al.dx, al.dy, al.f, al.dx * t, al.dy * t] / al.sig[:, None]
    x, *_ = np.linalg.lstsq(A, al.w / al.sig, rcond=None)
    r = al.w / al.sig - A @ x
    return x, float(r @ r)


def fit_exact(sky, als, g0, rot=None, orbit_xy=None, prior=None, niter=8):
    g = np.asarray(g0, float).copy()
    orbit_xy = orbit_xy or [None] * len(als)
    for _ in range(niter):
        rows, ys = [], []
        for al, oxy in zip(als, orbit_xy):
            m0 = al_exact(sky, g, al, rot, oxy)
            J = np.empty((len(al), 5))
            for k in range(5):
                dg = np.zeros(5); dg[k] = G_STEPS[k]
                J[:, k] = (al_exact(sky, g + dg, al, rot, oxy) - al_exact(sky, g - dg, al, rot, oxy)) / (2 * G_STEPS[k])
            rows.append(J / al.sig[:, None]); ys.append((al.w - m0) / al.sig)
        if prior is not None:
            rows.append(np.array([[0, 0, 1.0 / prior[1], 0, 0]])); ys.append(np.array([(prior[0] - g[2]) / prior[1]]))
        A, y = np.vstack(rows), np.concatenate(ys)
        dx, *_ = np.linalg.lstsq(A, y, rcond=None)
        g += dx
        if np.max(np.abs(dx / G_STEPS)) < 1e-4:
            break
    chi2 = 0.0
    for al, oxy in zip(als, orbit_xy):
        r = (al.w - al_exact(sky, g, al, rot, oxy)) / al.sig
        chi2 += float(r @ r)
    return g, chi2
