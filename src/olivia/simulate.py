import os
import numpy as np
from .astrometry import SkyFrame, FrameRotation, ALSet, al_exact, triad, project, deproject, radec_of
from .constants import JD_HIP, JD_DR4, JULIAN_YEAR_D, jyear_to_jd, RAD2MAS
from .orbit import PlanetSet, star_rv, star_offsets
from .io import write_hip2_iad


def earth_bary_au(t_jd):
    from astropy.coordinates import get_body_barycentric
    from astropy.time import Time
    e = get_body_barycentric('earth', Time(t_jd, format='jd', scale='tdb'))
    return np.array(e.xyz.to('au').value)


def parallax_factor_al(t_jd, ra, dec, dx, dy):
    p, q, r = triad(ra, dec)
    E = earth_bary_au(t_jd)
    return -(dx * (p @ E) + dy * (q @ E))


def make_system(outdir, truth, seed=1, n_gaia=90, gaia_sig=0.06, n_hip=110, hip_sig=2.0,
                rv_sets=(('HARPS', 2453000, 2461500, 140, 1.2, True),), rv_jitter=2.5, rv_trend=0.0,
                rv_curv=0.0, hip_rot=True, write_hgca=True, hgca_err=(0.6, 0.02, 0.03)):
    rng = np.random.default_rng(seed)
    os.makedirs(outdir, exist_ok=True)
    ps = PlanetSet(truth['mpri'], truth['planets'])
    sky = SkyFrame(truth['ra0'], truth['dec0'], JD_DR4, truth['vr'], light_time=True)
    g_true = np.array([truth.get('dra', 0.3), truth.get('ddec', -0.2), truth['plx'], truth['pmra'], truth['pmdec']])
    rot = FrameRotation() if hip_rot else FrameRotation((0, 0, 0), (0, 0, 0))

    tg = np.sort(rng.uniform(jyear_to_jd(2014.6), jyear_to_jd(2020.05), n_gaia))
    th = rng.uniform(0, 2 * np.pi, n_gaia)
    dx, dy = np.sin(th), np.cos(th)
    f = parallax_factor_al(tg, truth['ra0'], truth['dec0'], dx, dy)
    sg = gaia_sig * rng.uniform(0.8, 1.3, n_gaia)
    alg = ALSet('Gaia DR4', tg, dx, dy, f, np.zeros(n_gaia), sg, (truth['ra0'], truth['dec0']), 'gaia')
    temit = sky.path(g_true, tg)[2]
    dra, ddec = star_offsets(ps, temit)
    wg = al_exact(sky, g_true, alg, None, (dra * truth['plx'], ddec * truth['plx'])) + rng.normal(0, sg)
    gpath = os.path.join(outdir, f"gaia_dr4_epochs_{truth['source_id']}.csv")
    with open(gpath, 'w') as fh:
        fh.write(f"# source_id={truth['source_id']} ra0_deg={truth['ra0']:.10f} dec0_deg={truth['dec0']:.10f} "
                 f"G=8.80 agis_excess_noise_mas=0.0000\n")
        fh.write('jd_tcb,scan_angle_deg,plx_factor_al,w_mas,sigma_mas,n_ccd\n')
        for i in range(n_gaia):
            fh.write(f"{tg[i]:.6f},{np.degrees(th[i]):.6f},{f[i]:.6f},{wg[i]:.6f},{sg[i]:.6f},9\n")

    th_ = np.sort(rng.uniform(jyear_to_jd(1989.85), jyear_to_jd(1993.2), n_hip))
    psi = rng.uniform(0, 2 * np.pi, n_hip)
    cpsi, spsi = np.cos(psi), np.sin(psi)
    u91 = rot.apply(sky.path(g_true, np.array([JD_HIP]))[0], np.array([JD_HIP]))[:, 0]
    ra_h, de_h = radec_of(u91)
    parf = parallax_factor_al(th_, ra_h, de_h, cpsi, spsi)
    sh = hip_sig * rng.uniform(0.8, 1.3, n_hip)
    temit_h = sky.path(g_true, th_)[2]
    dra_h, ddec_h = star_offsets(ps, temit_h)
    orb_h = (dra_h * truth['plx'], ddec_h * truth['plx'])
    noise = rng.normal(0, sh)
    t91 = (th_ - JD_HIP) / JULIAN_YEAR_D
    A = np.c_[cpsi, spsi, parf, cpsi * t91, spsi * t91] / sh[:, None]
    alT = ALSet('Hipparcos', th_, cpsi, spsi, parf, np.zeros(n_hip), sh, (ra_h, de_h), 'hip')
    vT = al_exact(sky, g_true, alT, rot, orb_h) + noise
    x, *_ = np.linalg.lstsq(A, vT / sh, rcond=None)
    ra_c, de_c = radec_of(deproject(np.array([x[0]]), np.array([x[1]]), alT.tr)[:, 0])
    alh = ALSet('Hipparcos', th_, cpsi, spsi, parf, np.zeros(n_hip), sh, (ra_c, de_c), 'hip')
    vC = al_exact(sky, g_true, alh, rot, orb_h) + noise
    x, *_ = np.linalg.lstsq(A, vC / sh, rcond=None)
    sol = dict(RAdeg=ra_c, DEdeg=de_c, Plx=x[2], pm_RA=x[3], pm_DE=x[4], e_RA=1.0, e_DE=1.0, e_Plx=1.0,
               e_pmRA=1.0, e_pmDE=1.0)
    res = vC - (A * sh[:, None]) @ np.r_[0.0, 0.0, x[2:]]
    alh.w = vC
    hpath = os.path.join(outdir, f"H{int(truth['hip_id']):06d}.d")
    write_hip2_iad(hpath, truth['hip_id'], sol, t91, parf, cpsi, spsi, res, sh, f2=0.0)

    rows = []
    for k, (name, t0, t1, n, s, sa_corr) in enumerate(rv_sets):
        t = np.sort(rng.uniform(t0, t1, n))
        tau = (t - 2455197.5) / JULIAN_YEAR_D
        v = star_rv(ps, t) + rv_trend * tau + 0.5 * rv_curv * tau ** 2 + rng.normal(0, np.hypot(s, rv_jitter), n) \
            + 10.0 * (k + 1)
        if not sa_corr:
            mu = np.hypot(truth['pmra'], truth['pmdec'])
            from .constants import A_V, MAS2RAD
            v += 1e3 * A_V * mu / truth['plx'] * mu * MAS2RAD * (t - np.round(np.median(t), 0)) / JULIAN_YEAR_D
        for i in range(n):
            rows.append((t[i], v[i], s, k))
    rows.sort()
    rpath = os.path.join(outdir, f"{truth['name'].replace(' ', '_')}_RV.dat")
    np.savetxt(rpath, rows, fmt='%.6f %.4f %.4f %d', header='BJD RV[m/s] err[m/s] inst')

    out = dict(gaia=gpath, hip=hpath, rv=rpath, g_true=g_true, hip_solution=sol, hip_abscissae=vC)
    if write_hgca:
        out['hgca'] = _write_hgca(outdir, truth, sky, g_true, ps, alh, alg, rng, hgca_err)
    return out


def _write_hgca(outdir, truth, sky, g_true, ps, alh, alg, rng, errs):
    from astropy.io import fits
    from .hgca import HGCAModel
    row = dict(hip_id=int(truth['hip_id']), gaia_source_id=int(truth['source_id']),
               epoch_ra_hip=1991.25, epoch_dec_hip=1991.25, epoch_ra_gaia=2016.0, epoch_dec_gaia=2016.0)
    for lab, e in zip(('hip', 'hg', 'gaia'), errs):
        row.update({f'pmra_{lab}': 0.0, f'pmdec_{lab}': 0.0, f'pmra_{lab}_error': e, f'pmdec_{lab}_error': e,
                    f'pmra_pmdec_{lab}': 0.0})
    hm = HGCAModel(row, sky, alh, alg, g_true)
    p = truth['plx']
    oh = star_offsets(ps, sky.path(g_true, hm.hip.t)[2]); og = star_offsets(ps, sky.path(g_true, hm.gaia.t)[2])
    mu = hm.exact(g_true, (oh[0] * p, oh[1] * p), (og[0] * p, og[1] * p))
    mu = mu + rng.normal(0, np.repeat(errs, 2))
    for k, lab in enumerate(('hip', 'hg', 'gaia')):
        row[f'pmra_{lab}'], row[f'pmdec_{lab}'] = mu[2 * k], mu[2 * k + 1]
    row['parallax_gaia'] = p; row['parallax_gaia_error'] = 0.02; row['radial_velocity'] = truth['vr']
    cols = [fits.Column(name=k, format='K' if k in ('hip_id', 'gaia_source_id') else 'D', array=np.array([v]))
            for k, v in row.items()]
    path = os.path.join(outdir, 'HGCA_synthetic.fits')
    fits.BinTableHDU.from_columns(cols).writeto(path, overwrite=True)
    return path
