import os
import platform
import sys
import time
import numpy as np
from .constants import MSUN_MJUP, JD_ORVARA_REF, JULIAN_YEAR_D

STATS = ('med', 'errp', 'errm', 'lo95', 'hi95', 'map')

COMPANION_PARAMS = [
    ('mass_mjup', 'M_Jup', 'true mass of the companion (RV+astrometry fits only)'),
    ('mass_msun', 'M_sun', 'true mass of the companion (RV+astrometry fits only)'),
    ('msini_mjup', 'M_Jup', 'minimum mass m sin i (for RV-only fits: the fitted mass parameter, which is m sin i)'),
    ('a_au', 'AU', 'semi-major axis of the relative orbit'),
    ('period_d', 'd', 'orbital period'),
    ('period_yr', 'yr', 'orbital period'),
    ('ecc', '', 'eccentricity'),
    ('omega_deg', 'deg', 'argument of periastron of the stellar orbit'),
    ('inc_deg', 'deg', 'orbital inclination (RV+astrometry fits only)'),
    ('Omega_nss_deg', 'deg', 'longitude of the ascending node, Gaia NSS convention (RV+astrometry fits only)'),
    ('mean_lon_2010_deg', 'deg', 'mean longitude at J2010.0'),
    ('tperi_jd', 'JD', 'time of periastron passage'),
    ('K_ms', 'm/s', 'RV semi-amplitude'),
    ('mass_ratio', '', 'companion mass over the mass inside its orbit (host plus inner companions); m sin i for RV-only fits'),
    ('alpha_mas', 'mas', 'semi-major axis of the reflex orbit of the star on the sky (RV+astrometry fits only)'),
]
CIRC = ('omega_deg', 'Omega_nss_deg', 'mean_lon_2010_deg')

STAT_DOC = {'med': 'posterior median', 'errp': '84th percentile minus median', 'errm': 'median minus 16th percentile',
            'lo95': '2.5th percentile', 'hi95': '97.5th percentile', 'map': 'value at the maximum a posteriori (MAP) solution'}

COLUMNS = [
    ('system', '', 'target name (target.name)'),
    ('companion', '', 'companion number, by period (1 = innermost)'),
    ('designation', '', 'system name plus the label from target.companion_names or --names (empty if not given)'),
    ('hip_id', '', 'Hipparcos number'),
    ('gaia_dr4_id', '', 'Gaia DR4 source_id'),
    ('fit_type', '', 'RV+astrometry (the companion has an astrometric orbit) or RV-only'),
    ('astrometry_data', '', 'astrometric data constraining this companion: DR4+HIP, DR4, HIP, or none (RV-only)'),
    ('astrometry_reason', '', 'why the companion got (or did not get) an astrometric orbit'),
    ('n_companions', '', 'number of companions in the fit'),
    ('n_astrometric_companions', '', 'number of companions with an astrometric orbit'),
    ('nplanets_mode', '', 'auto (number of companions chosen by OLIVIA) or fixed'),
    ('selection_bic', '', 'auto mode: BIC of each tested number of companions, as N:BIC separated by semicolons'),
    ('selection_preferred', '', 'auto mode: number of companions chosen'),
    ('interactions', '', 'keplerian or nbody'),
    ('hgca_mode', '', 'use of the HGCA: off, check (comparison only) or likelihood (added to the likelihood)'),
    ('inclination_prior', '', 'prior on the inclination (priors.inclination)'),
    ('mass_prior', '', 'prior on the companion mass (priors.mass_prior)'),
    ('ecc_max', '', 'upper limit of the eccentricity prior'),
    ('mpri_prior_msun', 'M_sun', 'mean of the Gaussian prior on the host mass'),
    ('mpri_prior_err_msun', 'M_sun', 'standard deviation of the Gaussian prior on the host mass'),
]
COLUMNS += [(f'mpri_msun_{s}', 'M_sun', f'host mass: {STAT_DOC[s]}') for s in STATS]
COLUMNS += [(f'parallax_mas_{s}', 'mas', f'parallax: {STAT_DOC[s]} (fixed value if the parallax is not fitted)') for s in STATS[:3]]
COLUMNS += [(f'distance_pc_{s}', 'pc', f'distance (1000 / parallax): {STAT_DOC[s]}') for s in STATS[:3]]
COLUMNS += [(f'pmra_masyr_{s}', 'mas/yr', f'proper motion in RA (barycentric, at the reference epoch): {STAT_DOC[s]}') for s in STATS[:3]]
COLUMNS += [(f'pmdec_masyr_{s}', 'mas/yr', f'proper motion in Dec (barycentric, at the reference epoch): {STAT_DOC[s]}') for s in STATS[:3]]
COLUMNS += [
    ('systemic_rv_kms', 'km/s', 'systemic RV used for the perspective acceleration'),
    ('systemic_rv_source', '', 'where the systemic RV came from'),
    ('rv_file', '', 'RV data file'),
    ('rv_n_instruments', '', 'number of RV instruments'),
    ('rv_instruments', '', 'instrument names, separated by semicolons (in the order of the instrument index)'),
    ('rv_n_per_instrument', '', 'number of RVs of each instrument, separated by semicolons'),
    ('rv_n_total', '', 'total number of RVs'),
    ('rv_first_bjd', 'BJD', 'epoch of the first RV'),
    ('rv_last_bjd', 'BJD', 'epoch of the last RV'),
    ('rv_baseline_d', 'd', 'combined RV baseline (last minus first epoch, all instruments)'),
    ('rv_baseline_yr', 'yr', 'combined RV baseline'),
    ('rv_baseline_per_instrument_d', 'd', 'baseline of each instrument, separated by semicolons'),
    ('rv_span_per_instrument_bjd', 'BJD', 'first-last epoch of each instrument, separated by semicolons'),
    ('rv_median_err_per_instrument_ms', 'm/s', 'median RV error of each instrument, separated by semicolons'),
    ('rv_jitter_mode', '', 'per_instrument or shared'),
    ('rv_jitter_med_ms', 'm/s', 'RV jitter: posterior median of each jitter term, separated by semicolons'),
    ('rv_jitter_errp_ms', 'm/s', 'RV jitter: +1 sigma of each jitter term, separated by semicolons'),
    ('rv_jitter_errm_ms', 'm/s', 'RV jitter: -1 sigma of each jitter term, separated by semicolons'),
    ('rv_offset_med_ms', 'm/s', 'RV offset of each instrument: posterior median, separated by semicolons'),
    ('rv_offset_errp_ms', 'm/s', 'RV offset of each instrument: +1 sigma, separated by semicolons'),
    ('rv_offset_errm_ms', 'm/s', 'RV offset of each instrument: -1 sigma, separated by semicolons'),
    ('rv_rms_map_ms', 'm/s', 'RMS of the RV residuals at the MAP solution, all instruments'),
    ('rv_rms_map_per_instrument_ms', 'm/s', 'RMS of the RV residuals at the MAP solution, per instrument, separated by semicolons'),
    ('rv_trend', '', 'RV trend model: none, linear or quadratic'),
]
COLUMNS += [(f'rv_dvdt_msyr_{s}', 'm/s/yr', f'linear RV trend: {STAT_DOC[s]}') for s in STATS[:3]]
COLUMNS += [(f'rv_d2vdt2_msyr2_{s}', 'm/s/yr^2', f'quadratic RV trend: {STAT_DOC[s]}') for s in STATS[:3]]
for k, lab in (('gaia', 'Gaia DR4'), ('hip', 'Hipparcos')):
    COLUMNS += [
        (f'{k}_used', '', f'whether {lab} epoch astrometry is in the likelihood'),
        (f'{k}_n_epochs', '', f'number of {lab} along-scan measurements'),
        (f'{k}_baseline_yr', 'yr', f'time span of the {lab} measurements'),
        (f'{k}_median_sigma_mas', 'mas', f'median along-scan error of {lab} used in the likelihood at the MAP (with error inflation, err_scale and any fitted jitter)'),
        (f'{k}_err_scale', '', f'error scale factor applied to {lab} (model.{k}.err_scale)'),
    ]
    COLUMNS += [(f'{k}_jitter_mas_{s}', 'mas', f'fitted {lab} astrometric jitter: {STAT_DOC[s]}') for s in STATS[:3]]
for p, u, d in COMPANION_PARAMS:
    COLUMNS += [(f'{p}_{s}', u, f'{d}: {STAT_DOC[s]}') for s in STATS]
COLUMNS += [
    ('mass_snr', '', 'mass significance: median over the mean of the two 1 sigma errors (true mass, or m sin i for RV-only fits)'),
    ('K_snr', '', 'RV semi-amplitude over the mean of its two 1 sigma errors'),
    ('astrometric_snr', '', 'alpha (median) over the median Gaia DR4 along-scan error (RV+astrometry fits with DR4 only)'),
    ('hemisphere_tested', '', 'whether this companion was the one used for the hemisphere comparison'),
    ('hemisphere_dlnp', '', 'ln p of the best fit with i > 90 deg minus that with i < 90 deg (the tested companion only)'),
    ('hemisphere_preferred', '', 'i<90 or i>90 (the tested companion only)'),
]
COLUMNS += [(f'period_ratio_next_{s}', '', f'period of the next companion outward over this one: {STAT_DOC[s]}') for s in STATS[:3]]
COLUMNS += [(f'mutual_inc_next_deg_{s}', 'deg', f'mutual inclination with the next astrometric companion outward: {STAT_DOC[s]}') for s in STATS[:5]]
for k, lab in (('rv', 'RV'), ('gaia', 'Gaia DR4'), ('hip', 'Hipparcos'), ('hgca', 'HGCA')):
    COLUMNS += [(f'chi2_{k}_map', '', f'chi2 of the {lab} data at the MAP solution'),
                (f'chi2_{k}_med', '', f'chi2 of the {lab} data: posterior median')]
COLUMNS += [
    ('hgca_pvalue', '', 'probability of a chi2 at least as large as chi2_hgca_med for 6 values (approximate: the HGCA shares data with Hipparcos and Gaia)'),
    ('lnp_map', '', 'ln posterior at the MAP solution'),
    ('lnL_map', '', 'ln likelihood at the MAP solution'),
    ('lnp_max_chain', '', 'largest ln posterior in the chain'),
    ('n_data', '', 'number of measurements in the likelihood (RVs + Gaia + Hipparcos, + 6 with hgca.mode: likelihood)'),
    ('n_sampled_params', '', 'number of parameters explored by the sampler'),
    ('n_marginalized_params', '', 'parameters marginalized analytically (RV offsets, 5 astrometric parameters)'),
    ('n_params_total', '', 'n_sampled_params + n_marginalized_params'),
    ('bic_map', '', 'BIC = -2 lnL_map + n_params_total ln n_data'),
    ('aic_map', '', 'AIC = -2 lnL_map + 2 n_params_total'),
    ('linearization_error_uas', 'uas', 'largest error of the linearized astrometric model at the MAP solution'),
    ('sampler', '', 'emcee, ptemcee or dynesty'),
    ('nwalkers', '', 'number of walkers'),
    ('nsteps', '', 'number of steps per walker'),
    ('thin', '', 'thinning factor of the stored chain'),
    ('ntemps', '', 'number of temperatures (ptemcee)'),
    ('burn_frac', '', 'fraction of the stored chain removed as burn-in'),
    ('n_posterior_samples', '', 'number of posterior samples after burn-in'),
    ('acceptance', '', 'mean acceptance fraction'),
    ('tau_max', 'stored steps', 'largest integrated autocorrelation time among the sampled parameters'),
    ('tau_max_param', '', 'parameter with the largest autocorrelation time'),
    ('n_over_tau_min', '', 'chain length (stored steps after burn-in) over tau_max'),
    ('ess_min', '', 'smallest effective sample size: walkers x stored steps / tau_max'),
    ('rhat_max', '', 'largest split R-hat over walkers among the sampled parameters'),
    ('rhat_max_param', '', 'parameter with the largest R-hat'),
    ('logz', '', 'ln evidence (dynesty)'),
    ('logz_err', '', 'uncertainty of ln evidence (dynesty)'),
    ('n_warnings', '', 'number of diagnostic warnings of olivia summary'),
    ('warnings', '', 'the warnings, separated by " | "'),
    ('time_select_s', 's', 'wall time of the choice of the number of companions'),
    ('time_map_s', 's', 'wall time of the starting points, MAP fit and hemisphere comparison'),
    ('time_sample_s', 's', 'wall time of the sampling'),
    ('time_total_s', 's', 'sum of the three wall times'),
    ('sampler_evaluations', '', 'number of posterior evaluations during sampling'),
    ('sampler_evaluations_per_s', '1/s', 'sampler_evaluations / time_sample_s'),
    ('time_logprob_single_us', 'us', 'time of one posterior evaluation (scalar model), measured by olivia table'),
    ('time_logprob_batch_us', 'us', 'time per posterior evaluation of the vectorized model in batches of 1000, measured by olivia table'),
    ('batch_speedup', '', 'time_logprob_single_us / time_logprob_batch_us'),
    ('cpu_count', '', 'number of CPU cores of the machine that ran olivia table'),
    ('cpu_model', '', 'CPU model of that machine'),
    ('platform', '', 'operating system of that machine'),
    ('python_version', '', 'Python version'),
    ('numpy_version', '', 'NumPy version'),
    ('olivia_version', '', 'OLIVIA version that wrote the chain'),
    ('run_folder', '', 'run folder'),
    ('date_fit', '', 'start of the fit (run_info.yaml)'),
]
COLUMN_NAMES = [c[0] for c in COLUMNS]


def _stats(x, circ=False):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    if not len(x):
        return [np.nan] * 5
    mu = 0.0
    if circ:
        mu = np.degrees(np.angle(np.mean(np.exp(1j * np.radians(x)))))
        x = (x - mu + 180) % 360 - 180
    lo2, lo, m, hi, hi2 = np.percentile(x, [2.5, 15.865, 50, 84.135, 97.5])
    if circ:
        return [(m + mu) % 360, hi - m, m - lo, (lo2 + mu) % 360, (hi2 + mu) % 360]
    return [m, hi - m, m - lo, lo2, hi2]


def _put(row, base, x, xmap=np.nan, circ=False, n=6):
    v = _stats(x, circ) + [float(xmap) if xmap is not None else np.nan]
    for s, val in zip(STATS[:n], v[:n]):
        row[f'{base}_{s}'] = val


def _join(xs, fmt='{:.4g}'):
    return ';'.join(fmt.format(x) if isinstance(x, (float, np.floating)) else str(x) for x in xs)


def _theta_rows(model, c, idx):
    return np.array([[c[n][i] for n in model.names] for i in idx])


def companion_samples(model, T, plx):
    n = len(T)
    N = model.N
    out = {p: np.full((n, N), np.nan) for p, _, _ in COMPANION_PARAMS}
    incs = np.full((n, N), np.nan)
    ascs = np.full((n, N), np.nan)
    for s in range(n):
        ps = model.planets(T[s])
        m, a, inc, asc, lam = ps.msec, ps.sau, ps.inc, ps.asc, ps.lam
        P, K, mint, e, w = ps.per_d, ps.K, ps.mint, ps.e, ps.omega
        for i in range(N):
            astro = model.astro[i]
            out['msini_mjup'][s, i] = m[i] * MSUN_MJUP * (abs(np.sin(inc[i])) if astro else 1.0)
            out['a_au'][s, i] = a[i]
            out['period_d'][s, i] = P[i]
            out['period_yr'][s, i] = P[i] / 365.25
            out['ecc'][s, i] = e[i]
            out['omega_deg'][s, i] = np.degrees(w[i]) % 360
            out['mean_lon_2010_deg'][s, i] = np.degrees(lam[i]) % 360
            out['tperi_jd'][s, i] = JD_ORVARA_REF - P[i] * (((lam[i] - w[i]) / (2 * np.pi)) % 1.0)
            out['K_ms'][s, i] = K[i]
            out['mass_ratio'][s, i] = m[i] / mint[i]
            if astro:
                out['mass_mjup'][s, i] = m[i] * MSUN_MJUP
                out['mass_msun'][s, i] = m[i]
                out['inc_deg'][s, i] = np.degrees(inc[i])
                out['Omega_nss_deg'][s, i] = (np.degrees(asc[i]) + 180) % 360
                out['alpha_mas'][s, i] = plx[s] * a[i] * m[i] / (mint[i] + m[i])
                incs[s, i], ascs[s, i] = inc[i], asc[i]
    return out, incs, ascs


def split_rhat(x):
    x = np.asarray(x, float)
    if x.ndim != 2 or x.shape[1] < 4 or x.shape[0] < 2:
        return np.nan
    h = x.shape[1] // 2
    ch = np.vstack([x[:, :h], x[:, h:2 * h]])
    n = ch.shape[1]
    W = np.mean(np.var(ch, axis=1, ddof=1))
    B = n * np.var(np.mean(ch, axis=1), ddof=1)
    if not np.isfinite(W) or W <= 0:
        return np.nan
    return float(np.sqrt(((n - 1) / n * W + B / n) / W))


def _rhat(chain, name):
    x = chain[name]
    if name.startswith(('asc', 'lam')) and name[-1:].isdigit():
        return max(split_rhat(np.sin(x)), split_rhat(np.cos(x)))
    return split_rhat(x)


def _cpu_model():
    try:
        for ln in open('/proc/cpuinfo'):
            if ln.lower().startswith('model name'):
                return ln.split(':', 1)[1].strip()
    except OSError:
        pass
    return platform.processor() or platform.machine()


def benchmark(model, T, nrep_min=0.5):
    out = {'time_logprob_single_us': np.nan, 'time_logprob_batch_us': np.nan, 'batch_speedup': np.nan}
    th = T[0]
    model.log_prob(th)
    n, t0 = 0, time.perf_counter()
    while time.perf_counter() - t0 < nrep_min or n < 20:
        model.log_prob(T[n % len(T)])
        n += 1
    out['time_logprob_single_us'] = (time.perf_counter() - t0) / n * 1e6
    try:
        from .batch import BatchEvaluator
        ev = BatchEvaluator(model)
        if ev.ok:
            B = T[np.arange(1000) % len(T)]
            ev.log_prob(B)
            n, t0 = 0, time.perf_counter()
            while time.perf_counter() - t0 < nrep_min or n < 3:
                ev.log_prob(B)
                n += 1
            out['time_logprob_batch_us'] = (time.perf_counter() - t0) / (n * len(B)) * 1e6
            out['batch_speedup'] = out['time_logprob_single_us'] / out['time_logprob_batch_us']
    except Exception:
        pass
    return out


def _read_selection(out, tag):
    p = os.path.join(out, f'{tag}_nplanets.txt')
    if not os.path.exists(p):
        return '', ''
    rows, pref = [], ''
    for ln in open(p):
        f = ln.split()
        if not f:
            continue
        if f[0] == 'preferred:':
            pref = f[1]
        elif f[0].isdigit() and len(f) >= 3:
            rows.append(f'{f[0]}:{float(f[2]):.2f}')
    return ';'.join(rows), pref


def _read_hemispheres(out, tag):
    p = os.path.join(out, f'{tag}_hemispheres.txt')
    if not os.path.exists(p):
        return None, np.nan
    k, d = None, np.nan
    for ln in open(p):
        if ln.startswith('# best fit with companion'):
            k = int(ln.split()[5]) - 1
        if ln.startswith('Delta ln p'):
            d = float(ln.split('=')[1].split()[0])
    return k, d


def _yaml(path):
    if not os.path.exists(path):
        return {}
    import yaml
    return yaml.safe_load(open(path)) or {}


def _header(path):
    if not os.path.exists(path):
        return {}
    from astropy.io import fits
    with fits.open(path) as h:
        return dict(h[0].header)


def system_rows(model, chain, out, tag, names=None, warnings=None, bench=True, max_samples=None):
    from .results import flat
    from .analysis import convergence
    cfg = model.cfg
    mc, sc, pc = cfg['model'], cfg['sampler'], cfg['priors']
    f = flat(chain)
    nsamp = len(f['lnp'])
    idx = np.arange(nsamp)
    if max_samples and nsamp > max_samples:
        idx = np.linspace(0, nsamp - 1, max_samples).astype(int)
    T = _theta_rows(model, f, idx)
    mp = os.path.join(out, f'{tag}_map.txt')
    th_map = np.atleast_1d(np.loadtxt(mp)) if os.path.exists(mp) else T[np.argmax(f['lnp'][idx])]
    lnp_map, (lnL_map, b_map) = model.log_prob(th_map), model.log_like(th_map, blobs=True)
    bn = model.blob_names()
    bmap = dict(zip(bn, b_map))
    if model.has_ast and 'ast_plx_mas' in f:
        plx = f['ast_plx_mas'][idx]
    else:
        plx = np.full(len(idx), model.g_ref[2] if model.has_ast else np.nan)
    cs, incs, ascs = companion_samples(model, T, plx)
    plx_map = bmap.get('ast_plx_mas', model.g_ref[2] if model.has_ast else np.nan)
    cmap_, _, _ = companion_samples(model, th_map[None, :], np.array([plx_map]))
    hdr = _header(os.path.join(out, f'{tag}_chain.fits'))
    tim = _yaml(os.path.join(out, f'{tag}_timing.yaml'))
    info = _yaml(os.path.join(out, 'run_info.yaml'))
    sel, pref = _read_selection(out, tag)
    hk, hd = _read_hemispheres(out, tag)
    rv, sets = model.rv, {al.key: al for al in model.sets}
    used = [k for k in ('gaia', 'hip') if k in sets]
    ast_label = {('gaia', 'hip'): 'DR4+HIP', ('gaia',): 'DR4', ('hip',): 'HIP'}.get(tuple(used), 'none')
    sysrow = {c: np.nan for c in COLUMN_NAMES}
    sysrow.update(system=cfg['target']['name'], hip_id=cfg['target'].get('hip_id') or '',
                  gaia_dr4_id=cfg['target'].get('gaia_dr4_id') or '', n_companions=model.N,
                  n_astrometric_companions=int(np.sum(model.astro)),
                  nplanets_mode='auto' if sel else 'fixed', selection_bic=sel, selection_preferred=pref,
                  interactions=mc.get('interactions', 'keplerian'), hgca_mode=model.hgca_mode if model.has_ast else 'off',
                  inclination_prior=pc.get('inclination'), mass_prior=pc.get('mass_prior'), ecc_max=pc.get('ecc_max'),
                  mpri_prior_msun=cfg['star']['mpri'][0], mpri_prior_err_msun=cfg['star']['mpri'][1],
                  systemic_rv_kms=model.vr, systemic_rv_source=model.vr_source)
    _put(sysrow, 'mpri_msun', f['mpri'][idx], th_map[model.idx['mpri']])
    _put(sysrow, 'parallax_mas', plx, n=3)
    _put(sysrow, 'distance_pc', 1000.0 / plx, n=3)
    if 'ast_pmra_masyr' in f:
        _put(sysrow, 'pmra_masyr', f['ast_pmra_masyr'][idx], n=3)
        _put(sysrow, 'pmdec_masyr', f['ast_pmdec_masyr'][idx], n=3)
    if rv is not None:
        jn = model.names[model.j0:model.j0 + model.njit_rv]
        js = [_stats(f[n][idx]) for n in jn]
        offs = [_stats(f[f'rv_offset_{n}'][idx]) for n in rv.names]
        gam = np.array([bmap[f'rv_offset_{n}'] for n in rv.names])
        tau = (rv.t - model.t_trend) / JULIAN_YEAR_D
        v = model.rv_orbit(th_map, rv.t)
        if 'rv_dvdt' in model.idx:
            v = v + th_map[model.idx['rv_dvdt']] * tau
        if 'rv_d2vdt2' in model.idx:
            v = v + 0.5 * th_map[model.idx['rv_d2vdt2']] * tau ** 2
        res = rv.rv - gam[rv.inst] - model.sa_term - v
        ins = range(rv.ninst)
        sysrow.update(
            rv_file=os.path.basename(str(cfg['data'].get('rv') or '')), rv_n_instruments=rv.ninst,
            rv_instruments=';'.join(rv.names), rv_n_per_instrument=_join([int(np.sum(rv.inst == j)) for j in ins], '{}'),
            rv_n_total=len(rv), rv_first_bjd=float(rv.t.min()), rv_last_bjd=float(rv.t.max()),
            rv_baseline_d=float(np.ptp(rv.t)), rv_baseline_yr=float(np.ptp(rv.t)) / 365.25,
            rv_baseline_per_instrument_d=_join([float(np.ptp(rv.t[rv.inst == j])) if np.any(rv.inst == j) else np.nan for j in ins], '{:.1f}'),
            rv_span_per_instrument_bjd=';'.join(f'{rv.t[rv.inst == j].min():.2f}-{rv.t[rv.inst == j].max():.2f}' if np.any(rv.inst == j) else ''
                                                for j in ins),
            rv_median_err_per_instrument_ms=_join([float(np.median(rv.err[rv.inst == j])) if np.any(rv.inst == j) else np.nan for j in ins]),
            rv_jitter_mode=mc.get('rv_jitter'),
            rv_jitter_med_ms=_join([s[0] for s in js]), rv_jitter_errp_ms=_join([s[1] for s in js]),
            rv_jitter_errm_ms=_join([s[2] for s in js]),
            rv_offset_med_ms=_join([s[0] for s in offs], '{:.6g}'), rv_offset_errp_ms=_join([s[1] for s in offs]),
            rv_offset_errm_ms=_join([s[2] for s in offs]),
            rv_rms_map_ms=float(np.std(res)),
            rv_rms_map_per_instrument_ms=_join([float(np.std(res[rv.inst == j])) if np.any(rv.inst == j) else np.nan for j in ins]),
            rv_trend=mc.get('rv_trend', 'none'))
        for nm, base in (('rv_dvdt', 'rv_dvdt_msyr'), ('rv_d2vdt2', 'rv_d2vdt2_msyr2')):
            if nm in f:
                _put(sysrow, base, f[nm][idx], n=3)
    for k in ('gaia', 'hip'):
        al = sets.get(k)
        sysrow[f'{k}_used'] = al is not None
        sysrow[f'{k}_err_scale'] = mc.get(k, {}).get('err_scale', np.nan)
        if al is not None:
            sig = model._sigmas(th_map)[model.a_set == [a.key for a in model.sets].index(k)]
            sysrow.update({f'{k}_n_epochs': len(al), f'{k}_baseline_yr': float(np.ptp(al.t)) / 365.25,
                           f'{k}_median_sigma_mas': float(np.median(sig))})
            if f'jit_{k}' in f:
                _put(sysrow, f'{k}_jitter_mas', f[f'jit_{k}'][idx], n=3)
        key = f'chi2_{k}'
        if key in f:
            sysrow[f'{key}_med'] = float(np.nanmedian(f[key][idx]))
            sysrow[f'{key}_map'] = bmap.get(key, np.nan)
    for key in ('chi2_rv', 'chi2_hgca'):
        if key in f:
            sysrow[f'{key}_med'] = float(np.nanmedian(f[key][idx]))
            sysrow[f'{key}_map'] = bmap.get(key, np.nan)
    if np.isfinite(sysrow['chi2_hgca_med']):
        from scipy.stats import chi2 as _chi2
        sysrow['hgca_pvalue'] = float(_chi2.sf(sysrow['chi2_hgca_med'], 6))
    ndata = (len(rv) if rv is not None else 0) + sum(len(al) for al in model.sets)
    if model.has_ast and model.hgca_mode == 'likelihood':
        ndata += 6
    nmarg = (rv.ninst if rv is not None else 0) + (5 if model.has_ast else 0)
    ktot = model.ndim + nmarg
    sysrow.update(lnp_map=float(lnp_map), lnL_map=float(lnL_map), lnp_max_chain=float(np.nanmax(f['lnp'])), n_data=ndata,
                  n_sampled_params=model.ndim, n_marginalized_params=nmarg, n_params_total=ktot,
                  bic_map=float(-2 * lnL_map + ktot * np.log(ndata)), aic_map=float(-2 * lnL_map + 2 * ktot))
    if model.has_ast:
        try:
            sysrow['linearization_error_uas'] = float(model.linearization_error(th_map)) * 1e3
        except Exception:
            pass
    nw, nst = chain['lnp'].shape
    tau = convergence(chain, [n for n in model.names if n in chain])
    tfin = {n: t for n, t in tau.items() if np.isfinite(t)}
    rh = {n: _rhat(chain, n) for n in model.names if n in chain}
    rh = {n: r for n, r in rh.items() if np.isfinite(r)}
    sysrow.update(sampler=sc.get('kind', 'emcee'), nwalkers=sc.get('nwalkers'), nsteps=sc.get('nsteps'), thin=sc.get('thin', 1),
                  ntemps=sc.get('ntemps') if sc.get('kind') == 'ptemcee' else np.nan, burn_frac=sc.get('burn_frac', 0.5),
                  n_posterior_samples=nsamp, acceptance=hdr.get('ACCEPTAN', np.nan),
                  logz=hdr.get('LOGZ', np.nan), logz_err=hdr.get('LOGZ_ERR', np.nan))
    if tfin:
        tm = max(tfin, key=tfin.get)
        sysrow.update(tau_max=tfin[tm], tau_max_param=tm, n_over_tau_min=nst / tfin[tm], ess_min=nw * nst / tfin[tm])
    if rh:
        rm = max(rh, key=rh.get)
        sysrow.update(rhat_max=rh[rm], rhat_max_param=rm)
    ws = list(warnings or [])
    sysrow.update(n_warnings=len(ws), warnings=' | '.join(ws))
    ts, tmap, tsam = (float(tim.get(k, np.nan)) for k in ('select_seconds', 'map_seconds', 'sample_seconds'))
    if not np.isfinite(tsam):
        tsam = float(hdr.get('SECONDS', np.nan))
    nev = tim.get('sampler_evaluations')
    if nev is None and sc.get('kind', 'emcee') == 'emcee':
        nev = int(sc['nwalkers']) * int(sc['nsteps'])
    sysrow.update(time_select_s=ts, time_map_s=tmap, time_sample_s=tsam, time_total_s=np.nansum([ts, tmap, tsam]) if np.isfinite([ts, tmap, tsam]).any() else np.nan,
                  sampler_evaluations=nev if nev is not None else np.nan,
                  sampler_evaluations_per_s=nev / tsam if nev and np.isfinite(tsam) and tsam > 0 else np.nan)
    if bench:
        sysrow.update(benchmark(model, T))
    import numpy
    sysrow.update(cpu_count=os.cpu_count(), cpu_model=_cpu_model(), platform=f'{platform.system()} {platform.release()}',
                  python_version=platform.python_version(), numpy_version=numpy.__version__,
                  olivia_version=hdr.get('OLIVIAV', ''), run_folder=os.path.abspath(out), date_fit=str(info.get('started', '')))
    labels = list(names) if names else list(cfg['target'].get('companion_names') or [])
    if labels and len(labels) != model.N:
        print(f'warning: {len(labels)} companion names for {model.N} companions: names ignored', file=sys.stderr)
        labels = []
    order = np.argsort(np.nanmedian(cs['period_d'], axis=0))
    rows = []
    for rank, i in enumerate(order):
        r = dict(sysrow)
        astro = bool(model.astro[i])
        r.update(companion=rank + 1, designation=f'{cfg["target"]["name"]} {labels[rank]}' if labels else '',
                 fit_type='RV+astrometry' if astro else 'RV-only', astrometry_data=ast_label if astro else 'none',
                 astrometry_reason=model.astro_reason[i])
        for p, _, _ in COMPANION_PARAMS:
            _put(r, p, cs[p][:, i], cmap_[p][0, i], circ=p in CIRC)
        mk = 'mass_mjup' if astro else 'msini_mjup'
        e = 0.5 * (r[f'{mk}_errp'] + r[f'{mk}_errm'])
        r['mass_snr'] = r[f'{mk}_med'] / e if e > 0 else np.nan
        e = 0.5 * (r['K_ms_errp'] + r['K_ms_errm'])
        r['K_snr'] = r['K_ms_med'] / e if e > 0 else np.nan
        if astro and np.isfinite(sysrow['gaia_median_sigma_mas']):
            r['astrometric_snr'] = r['alpha_mas_med'] / sysrow['gaia_median_sigma_mas']
        r['hemisphere_tested'] = hk == i
        if hk == i:
            r['hemisphere_dlnp'] = hd
            r['hemisphere_preferred'] = 'i>90' if hd > 0 else 'i<90'
        else:
            r['hemisphere_preferred'] = ''
        if rank + 1 < len(order):
            j = order[rank + 1]
            _put(r, 'period_ratio_next', cs['period_d'][:, j] / cs['period_d'][:, i], n=3)
        if astro:
            nxt = [j for j in order[rank + 1:] if model.astro[j]]
            if nxt:
                j = nxt[0]
                cm = np.cos(incs[:, i]) * np.cos(incs[:, j]) + np.sin(incs[:, i]) * np.sin(incs[:, j]) * np.cos(ascs[:, i] - ascs[:, j])
                _put(r, 'mutual_inc_next_deg', np.degrees(np.arccos(np.clip(cm, -1, 1))), n=5)
        rows.append(r)
    return rows


def _fmt(v):
    if v is None:
        return ''
    if isinstance(v, (bool, np.bool_)):
        return 'yes' if v else 'no'
    if isinstance(v, (float, np.floating)):
        return '' if not np.isfinite(v) else repr(float(v))
    return str(v)


def write_csv(rows, path):
    import csv
    with open(path, 'w', newline='') as fh:
        w = csv.writer(fh)
        w.writerow(COLUMN_NAMES)
        for r in rows:
            w.writerow([_fmt(r.get(c)) for c in COLUMN_NAMES])
    return path


def read_csv(path):
    import csv
    with open(path, newline='') as fh:
        return list(csv.DictReader(fh))


def columns_markdown():
    lines = ['| column | unit | meaning |', '|---|---|---|']
    for n, u, d in COLUMNS:
        lines.append(f'| `{n}` | {u} | {d} |')
    return '\n'.join(lines)
