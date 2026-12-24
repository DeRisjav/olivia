import numpy as np, warnings
from astropy.coordinates import SkyCoord, Distance
from astropy.time import Time
import astropy.units as u
from olivia.astrometry import SkyFrame, project, triad
from olivia.constants import JD_DR4, JD_HIP, AU_KM, PC_AU, JULIAN_YEAR_S, MAS2RAD

CASES = [(269.452, 4.693, 546.98, -802.8, 10362.4, -110.5, "Barnard's star"),
         (262.546, -51.637, 62.54, -260.0, -184.0, -39.04, "GJ 676 A-like"),
         (45.0, 80.0, 200.0, 3000.0, -2000.0, 80.0, "high dec, high pm")]

def cartesian(ra0, dec0, plx, pma, pmd, vr, t):
    p, q, r = triad(ra0, dec0)
    d = PC_AU * 1000 / plx * AU_KM
    v = p * pma * MAS2RAD * d / JULIAN_YEAR_S + q * pmd * MAS2RAD * d / JULIAN_YEAR_S + r * vr
    x = d * r[:, None] + np.outer(v, (t - JD_DR4) * 86400.0)
    return x, 1000 * PC_AU * AU_KM / np.linalg.norm(x, axis=0)

def astropy_dir(ra0, dec0, plx, pma, pmd, vr, t):
    c = SkyCoord(ra=ra0*u.deg, dec=dec0*u.deg, distance=Distance(parallax=plx*u.mas),
                 pm_ra_cosdec=pma*u.mas/u.yr, pm_dec=pmd*u.mas/u.yr, radial_velocity=vr*u.km/u.s,
                 obstime=Time(JD_DR4, format='jd', scale='tdb'))
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        c2 = c.apply_space_motion(new_obstime=Time(t, format='jd', scale='tdb'))
    return np.array(c2.cartesian.xyz.value)

def test_propagation():
    t = np.linspace(JD_HIP - 400, JD_DR4 + 1500, 80)
    worst = 0
    for ra0, dec0, plx, pma, pmd, vr, label in CASES:
        g = np.array([0.0, 0.0, plx, pma, pmd])
        sky = SkyFrame(ra0, dec0, JD_DR4, vr, light_time=False)
        uu, plx_t, _ = sky.path(g, t); xi, eta = project(uu, sky.tr)
        x, plx_c = cartesian(ra0, dec0, plx, pma, pmd, vr, t); xc, ec = project(x, sky.tr)
        e_cart = max(np.max(np.abs(xi - xc)), np.max(np.abs(eta - ec)), np.max(np.abs(plx_t - plx_c)))
        sky0 = SkyFrame(ra0, dec0, JD_DR4, 0.0, light_time=False)
        u0, _, _ = sky0.path(g, t); x0, e0 = project(u0, sky.tr)
        xa, ea = project(astropy_dir(ra0, dec0, plx, pma, pmd, 0.0, t), sky.tr)
        e_ast0 = max(np.max(np.abs(x0 - xa)), np.max(np.abs(e0 - ea)))
        xa, ea = project(astropy_dir(ra0, dec0, plx, pma, pmd, vr, t), sky.tr)
        e_astv = max(np.max(np.abs(xi - xa)), np.max(np.abs(eta - ea)))
        th = np.array([JD_HIP]); skyL = SkyFrame(ra0, dec0, JD_DR4, vr, light_time=True)
        d_p = np.hypot(*np.subtract(project(sky.path(g, th)[0], sky.tr), project(sky0.path(g, th)[0], sky.tr))).item()
        d_l = np.hypot(*np.subtract(project(skyL.path(g, th)[0], sky.tr), project(sky.path(g, th)[0], sky.tr))).item()
        print(f"{label:18s} |model-cartesian| {e_cart*1e3:.1e} uas | |model-astropy| vr=0: {e_ast0*1e3:.1e} uas,"
              f" vr!=0: {e_astv*1e3:6.2f} uas | at J1991.25 perspective {d_p:8.3f} mas, light time {d_l:6.3f} mas")
        worst = max(worst, e_cart, e_ast0)
    assert worst < 1e-3

if __name__ == '__main__':
    test_propagation(); print('ok')


def test_light_time():
    from scipy.optimize import brentq
    from olivia.astrometry import time_factor
    from olivia.constants import A_V
    C_KMS = 299792.458
    for ra0, dec0, plx, pma, pmd, vr, label in CASES:
        d = PC_AU * 1000 / plx * AU_KM
        vt = np.hypot(pma, pmd) * MAS2RAD * d / JULIAN_YEAR_S
        mu2 = (np.hypot(pma, pmd) * MAS2RAD) ** 2; mur = vr * plx / A_V * MAS2RAD
        worst = 0
        for t_yr in (-30.0, -26.25, -5.0, 3.0):
            tobs = t_yr * JULIAN_YEAR_S
            f = lambda te: te + (np.sqrt((d + vr * te) ** 2 + (vt * te) ** 2) - d) / C_KMS - tobs
            te = brentq(f, 2 * tobs - 1e9, 0.5 * tobs + 1e9 if tobs > 0 else 0.5 * tobs)
            k = 1 + vr / C_KMS
            fT = time_factor(plx, mu2 / k ** 2, mur / k, t_yr)
            worst = max(worst, abs(te * k / tobs - fT))
        print(f"{label:18s} max |f_T(B&L) - f_T(numerical)| = {worst:.2e}")
        assert worst < 1e-10


if __name__ == '__main__':
    test_light_time(); print('ok')
