import copy
import os
import time
import warnings
import numpy as np
from scipy.optimize import minimize
from . import config as cfgmod
from .io import read_gaia_dr4_csv, read_hip2_iad, read_rv, read_hgca
from .model import JointModel
from .orbit import PlanetSet
from .constants import JD_ORVARA_REF


def load_data(cfg, base_dir='.', log=print):
    from .paths import resolve_inputs
    resolve_inputs(cfg, base_dir, log=log)
    P = lambda p: p
    d = cfg['data']
    rv = read_rv(P(d['rv']), d.get('rv_instruments'), d.get('rv_sa_corrected')) if d.get('rv') else None
    gaia = read_gaia_dr4_csv(P(d['gaia_epochs'])) if d.get('gaia_epochs') else None
    hip = read_hip2_iad(P(d['hip_iad']), cfg['model']['hip'].get('error_inflation', True)) if d.get('hip_iad') else None
    row = None
    if d.get('hgca') and (cfg['model'].get('hgca') or {}).get('mode', 'check') != 'off':
        row = read_hgca(P(d['hgca']), hip_id=cfg['target'].get('hip_id'),
                        gaia_source_id=None if cfg['target'].get('hip_id') else cfg['target'].get('gaia_dr4_id'))
        if row is None:
            warnings.warn('target not found in the HGCA: HGCA not used')
    return rv, gaia, hip, row


def build_model(cfg, base_dir='.', verbose=True, log=print):
    rv, gaia, hip, row = load_data(cfg, base_dir, log=log)
    return JointModel(cfg, rv, gaia, hip, row, verbose=verbose)


def to_u(model, theta):
    u = np.array(theta, float)
    for k, p in enumerate(model.spec):
        if p['prior'] == 'logflat':
            u[k] = np.log(theta[k])
    return u


def from_u(model, u):
    th = np.array(u, float)
    for k, p in enumerate(model.spec):
        if p['prior'] == 'logflat':
            th[k] = np.exp(u[k])
    return th


def neg_logp_u(u, model):
    v = model.log_prob(from_u(model, u))
    return 1e30 if not np.isfinite(v) else -v


def optimize(model, theta0, rounds=3, maxiter=20000, maxfev=None):
    u = to_u(model, theta0)
    best = neg_logp_u(u, model)
    for _ in range(rounds):
        for method in ('Powell', 'Nelder-Mead'):
            mf = maxfev or 1500 * len(u)
            opt = dict(maxiter=maxiter, maxfev=mf, xtol=1e-8, ftol=1e-10) if method == 'Powell' else \
                dict(maxiter=maxiter, maxfev=mf, xatol=1e-9, fatol=1e-9, adaptive=True)
            r = minimize(neg_logp_u, u, args=(model,), method=method, options=opt)
            if r.fun < best:
                u, best = r.x, r.fun
    return from_u(model, u), -best


def theta_from_start_file(model, path):
    v = np.atleast_2d(np.loadtxt(path))[:, 0]
    N = model.N
    njit = len(v) - 1 - 7 * N
    if njit < 0:
        raise ValueError(f'{path}: {len(v)} rows is too few for {N} companions')
    pl = v[njit + 1:].reshape(N, 7)
    th = model.theta_from_orvara(v[njit], pl, jit=v[0] if njit else 3.0)
    return _fill_nuisance(model, th)


def _fill_nuisance(model, th):
    for n in model.names:
        if n.startswith('rv_d'):
            th[model.idx[n]] = 0.0
        elif n in ('jit_gaia', 'jit_hip'):
            th[model.idx[n]] = 0.05
    return th


def theta_from_guesses(model, guesses, inc_deg=None, asc_deg=None):
    th = np.zeros(model.ndim)
    th[0] = model.cfg['star']['mpri'][0]
    gs = sorted(guesses, key=lambda g: g['P_days'])
    for k, g in enumerate(gs):
        P = g['P_days']
        w = np.radians(g.get('omega_deg', 90.0))
        e = max(g.get('e', 0.1), 1e-4)
        if 'Tp_jd' in g:
            M_ref = 2 * np.pi * (model.lam_ref_jd - g['Tp_jd']) / P
        else:
            M_ref = np.radians(g.get('M0_deg', 0.0)) + 2 * np.pi * (model.lam_ref_jd - JD_ORVARA_REF) / P
        vals = [P, g['K_ms'], np.sqrt(e) * np.sin(w), np.sqrt(e) * np.cos(w)]
        if model.own_geom[k]:
            vals += [np.radians(inc_deg[k] if inc_deg is not None else g.get('inc_deg', 90.0)),
                     np.radians(asc_deg[k] if asc_deg is not None else g.get('asc_deg', 0.0)) % (2 * np.pi)]
        th[model.pidx[k]] = vals + [(M_ref + w) % (2 * np.pi)]
    if model.j0 is not None:
        th[model.j0:model.j0 + model.njit_rv] = 3.0
    return _fill_nuisance(model, th)


def _wrap_angles(model, th):
    th = th.copy()
    for n in model.names:
        if n.startswith(('asc', 'lam')):
            th[model.idx[n]] = th[model.idx[n]] % (2 * np.pi)
    return th


def period_window(model, theta, factor):
    saved = (model.lo.copy(), model.hi.copy())
    if not factor:
        return saved
    model.lo = model.lo.copy(); model.hi = model.hi.copy()
    for k in range(model.N):
        if (getattr(model, 'p_ranges', None) or [None] * model.N)[k]:
            continue
        i = model.pidx[k][0]
        lo, hi = theta[i] / factor, theta[i] * factor
        if model.rv is not None:
            T = np.ptp(model.rv.t)
            if theta[i] > T:
                lo = min(lo, T / factor)
            if hi > 0.5 * T:
                hi = np.inf
        model.lo[i] = max(model.lo[i], lo)
        model.hi[i] = min(model.hi[i], hi)
    return saved


def rv_only_start(model, theta0, nstart=24, seed=0, log=print):
    cfg = copy.deepcopy(model.cfg)
    cfg['model']['gaia']['use'] = False; cfg['model']['hip']['use'] = False; cfg['model']['hgca'] = {'mode': 'off'}
    cfg['model']['interactions'] = 'keplerian'
    m_rv = JointModel(cfg, model.rv, None, None, None, verbose=False)
    rng = np.random.default_rng(seed)

    def to_rv(th):
        out = np.zeros(m_rv.ndim)
        for n in m_rv.names:
            out[m_rv.idx[n]] = th[model.idx[n]]
        return out

    def from_rv(t_rv, th):
        th = th.copy()
        for n in m_rv.names:
            th[model.idx[n]] = t_rv[m_rv.idx[n]]
        return th
    best = (-np.inf, None)
    base = to_rv(theta0)
    m_rv.lo, m_rv.hi = to_rv(model.lo), to_rv(model.hi)
    if not np.isfinite(m_rv.log_prob(base)):
        base = base.copy()
        for k in range(model.N):
            i = m_rv.pidx[k]
            e = base[i[2]] ** 2 + base[i[3]] ** 2
            if e > 0.9:
                base[i[2]] *= np.sqrt(0.9 / e); base[i[3]] *= np.sqrt(0.9 / e)
        if not np.isfinite(m_rv.log_prob(base)):
            bad = [n for n in m_rv.names if not m_rv.lo[m_rv.idx[n]] <= base[m_rv.idx[n]] <= m_rv.hi[m_rv.idx[n]]]
            raise ValueError('the starting guesses are outside the prior' + (f' ({", ".join(bad)})' if bad else ''))
    cand = [base]
    if nstart > 1 and model.N:
        T = np.repeat(base[None], 20000, axis=0)
        for k in range(model.N):
            i = m_rv.pidx[k]
            e = np.where(rng.random(len(T)) < 0.5, base[i[2]] ** 2 + base[i[3]] ** 2, rng.uniform(0, 0.8, len(T)))
            w = rng.uniform(0, 2 * np.pi, len(T))
            T[:, i[2]], T[:, i[3]] = np.sqrt(e) * np.sin(w), np.sqrt(e) * np.cos(w)
            T[:, i[-1]] = rng.uniform(0, 2 * np.pi, len(T))
        T[0] = base
        from .batch import BatchEvaluator
        ev = BatchEvaluator(m_rv)
        if ev.ok:
            ll, lp = ev(T)
            score = np.where(np.isfinite(ll + lp), ll + lp, -np.inf)
        else:
            score = np.array([m_rv.log_prob(t) for t in T[:2000]] + [-np.inf] * (len(T) - 2000))
        order = np.argsort(-score)
        cand = [T[j] for j in order[:max(1, min(nstart, 6))] if np.isfinite(score[j])] or [base]
        log(f'RV-only start: {len(T)} random phases/eccentricities screened, optimising the best {len(cand)}')
    t0 = time.time()
    for s, th in enumerate(cand):
        if not np.isfinite(m_rv.log_prob(th)):
            continue
        th, lp = optimize(m_rv, th, rounds=1, maxiter=4000)
        if lp > best[0] or best[1] is None:
            best = (lp, th)
        log(f'  RV-only start {s + 1}/{len(cand)}: ln p = {lp:.2f} (best {best[0]:.2f}), {time.time() - t0:.0f} s')
    if best[1] is None:
        raise ValueError('no RV-only starting point has a finite posterior')
    log(f'RV-only MAP: ln p = {best[0]:.2f}; P = ' + ', '.join(f'{best[1][m_rv.pidx[k][0]]:.2f}' for k in range(model.N)) + ' d')
    th = from_rv(best[1], theta0)
    for k in range(model.N):
        if f'inc{k}' in model.idx:
            th[model.idx[f'inc{k}']] = np.pi / 2
    return _wrap_angles(model, th), m_rv


def inclination_scan(model, theta, log=print):
    ks = [k for k in range(model.N) if model.own_geom[k]]
    if not ks or not model.has_ast:
        return {'lt': (model.log_prob(theta), theta)}
    ps = model.planets(theta)
    order = sorted(ks, key=lambda k: -(ps.msec[k] * ps.sau[k]))
    incs = np.radians(np.r_[np.arange(5, 90, 5), np.arange(95, 180, 5)])
    ascs = np.radians(np.arange(0, 360, 10))

    def scan(th, k, hemi=None):
        best = (-np.inf, th)
        ii, ia = model.idx[f'inc{k}'], model.idx[f'asc{k}']
        for inc in incs:
            if hemi == 'lt' and inc > np.pi / 2 or hemi == 'gt' and inc < np.pi / 2:
                continue
            if not model.lo[ii] <= inc <= model.hi[ii]:
                continue
            for asc in ascs:
                t2 = th.copy(); t2[ii] = inc; t2[ia] = asc
                v = model.log_prob(t2)
                if v > best[0]:
                    best = (v, t2)
        return best
    out = {}
    i0 = model.idx[f'inc{order[0]}']
    hemis = [h for h, ok in (('lt', model.lo[i0] < np.pi / 2), ('gt', model.hi[i0] > np.pi / 2)) if ok]
    for hemi in hemis:
        th = theta.copy()
        for _ in range(2):
            for k in order:
                lp, th = scan(th, k, hemi if k == order[0] else None)
        out[hemi] = (lp, th)
        log(f'inclination scan, strongest companion {"i < 90" if hemi == "lt" else "i > 90"}: ln p = {lp:.2f}, '
            + ', '.join(f'i{k}={np.degrees(th[model.idx[f"inc{k}"]]):.0f} asc{k}={np.degrees(th[model.idx[f"asc{k}"]]):.0f}'
                        for k in ks))
    return out


def find_map(model, theta_starts, log=print):
    best = (-np.inf, None)
    t0 = time.time()
    for j, th in enumerate(theta_starts):
        log(f'  joint MAP from start {j + 1}/{len(theta_starts)}: optimising all {model.ndim} parameters ...')
        th, lp = optimize(model, th, rounds=1)
        log(f'    ln p = {lp:.3f} after the first pass ({time.time() - t0:.0f} s); relinearising and refining ...')
        model.relinearize(th)
        th, lp = optimize(model, th, rounds=1)
        log(f'  local MAP ln p = {lp:.3f} ({time.time() - t0:.0f} s)')
        if lp > best[0] or best[1] is None:
            best = (lp, th)
    if not np.isfinite(best[0]):
        raise ValueError('no joint MAP start has a finite posterior')
    model.relinearize(best[1])
    log('  final refinement of the best start ...')
    th, lp = optimize(model, best[1], rounds=1)
    log(f'MAP: ln p = {lp:.3f}; linearisation error at MAP = {model.linearization_error(th) * 1e3:.3f} uas')
    return th, lp


def hessian_cov(model, theta, eps=1e-4):
    u0 = to_u(model, theta)
    n = len(u0)
    f0 = -neg_logp_u(u0, model)
    H = np.zeros((n, n))
    h = eps * np.maximum(1.0, np.abs(u0))
    for i in range(n):
        for j in range(i, n):
            def f(di, dj):
                u = u0.copy(); u[i] += di; u[j] += dj
                return -neg_logp_u(u, model)
            if i == j:
                H[i, i] = (f(h[i], 0) - 2 * f0 + f(-h[i], 0)) / h[i] ** 2
            else:
                H[i, j] = H[j, i] = (f(h[i], h[j]) - f(h[i], -h[j]) - f(-h[i], h[j]) + f(-h[i], -h[j])) / (4 * h[i] * h[j])
    try:
        C = np.linalg.inv(-H)
        w, V = np.linalg.eigh(C)
        w = np.clip(w, 1e-12, None)
        return V @ np.diag(w) @ V.T
    except np.linalg.LinAlgError:
        return np.diag(h ** 2)


def init_walkers(model, theta, nwalkers, rng, scale=0.5):
    C = hessian_cov(model, theta)
    u0 = to_u(model, theta)
    out = []
    tries = 0
    while len(out) < nwalkers and tries < 100000:
        tries += 1
        u = rng.multivariate_normal(u0, scale ** 2 * C)
        th = from_u(model, u)
        if np.isfinite(model.log_prob(th)):
            out.append(th)
    if len(out) < nwalkers:
        raise RuntimeError('could not initialise the walkers around the MAP')
    return np.array(out)


def _progress(log, i, n, acc, t0):
    dt = time.time() - t0
    log(f'  emcee step {i}/{n}, acceptance {acc:.2f}, {dt:.0f} s elapsed, ~{dt * (n - i) / i:.0f} s left')


def run_emcee(model, theta_map, sc, log=print, pool=None):
    import emcee
    rng = np.random.default_rng(sc.get('seed', 1))
    p0 = init_walkers(model, theta_map, sc['nwalkers'], rng)
    nb = len(model.blob_names())
    if sc.get('vectorize', True):
        from .batch import BatchEvaluator
        ev = BatchEvaluator(model)
        if ev.ok:
            return _run_emcee_vectorized(model, ev, p0, sc, log)
    sampler = emcee.EnsembleSampler(sc['nwalkers'], model.ndim, model, pool=pool,
                                    moves=[(emcee.moves.DEMove(), 0.8), (emcee.moves.DESnookerMove(), 0.2)],
                                    blobs_dtype=[('b', float, (nb,))] if nb else None)
    t0 = time.time()
    for i, _ in enumerate(sampler.sample(p0, iterations=sc['nsteps'], thin_by=1, progress=False)):
        if (i + 1) % max(1, sc['nsteps'] // 20) == 0:
            _progress(log, i + 1, sc['nsteps'], np.mean(sampler.acceptance_fraction), t0)
    thin = sc.get('thin', 1)
    chain = sampler.get_chain(thin=thin).transpose(1, 0, 2)
    lnp = sampler.get_log_prob(thin=thin).T
    blobs = sampler.get_blobs(thin=thin)['b'].transpose(1, 0, 2) if nb else None
    try:
        tau = sampler.get_autocorr_time(tol=0)
    except Exception:
        tau = np.full(model.ndim, np.nan)
    info = dict(acceptance=float(np.mean(sampler.acceptance_fraction)), autocorr=tau)
    return chain, lnp, blobs, info


def _run_emcee_vectorized(model, ev, p0, sc, log=print):
    import emcee
    seed = int(sc.get('seed', 1))

    def logp(T):
        ll, lp = ev(T)
        out = ll + lp
        out[~np.isfinite(out)] = -np.inf
        return out
    sampler = emcee.EnsembleSampler(sc['nwalkers'], model.ndim, logp, vectorize=True,
                                    moves=[(emcee.moves.DEMove(), 0.8), (emcee.moves.DESnookerMove(), 0.2)])
    sampler._random = np.random.RandomState(seed)
    nsteps = int(sc['nsteps'])
    log(f'emcee: {sc["nwalkers"]} walkers, {nsteps} steps, thin {sc.get("thin", 1)}, seed {seed}, vectorised likelihood')
    t0 = time.time()
    for i, _ in enumerate(sampler.sample(p0, iterations=nsteps, progress=False)):
        if (i + 1) % max(1, nsteps // 20) == 0:
            _progress(log, i + 1, nsteps, np.mean(sampler.acceptance_fraction), t0)
    thin = int(sc.get('thin', 1))
    chain = sampler.get_chain(thin=thin).transpose(1, 0, 2)
    lnp = sampler.get_log_prob(thin=thin).T
    flat = chain.reshape(-1, model.ndim)
    blobs = np.vstack([ev.blobs(flat[i:i + 5000]) for i in range(0, len(flat), 5000)]).reshape(*chain.shape[:2], -1)
    try:
        tau = sampler.get_autocorr_time(tol=0)
    except Exception:
        tau = np.full(model.ndim, np.nan)
    info = dict(acceptance=float(np.mean(sampler.acceptance_fraction)), autocorr=tau, seconds=time.time() - t0)
    return chain, lnp, blobs, info


def run_ptemcee(model, theta_map, sc, log=print, p0=None):
    if not hasattr(np, 'float'):
        np.float = float
    import ptemcee
    from .batch import BatchPool
    seed = int(sc.get('seed', 1))
    rng = np.random.default_rng(seed)
    nt, nw = int(sc.get('ntemps', 5)), int(sc['nwalkers'])
    if p0 is None:
        p0 = init_walkers(model, theta_map, nt * nw, rng).reshape(nt, nw, model.ndim)
    kw = {'Tmax': float(sc['tmax'])} if sc.get('tmax') else {}
    pool = BatchPool(model)
    s = ptemcee.Sampler(nw, model.ndim, model.log_like, model.log_prior, ntemps=nt, pool=pool,
                        random=np.random.RandomState(seed), **kw)
    nsteps, thin = int(sc['nsteps']), int(sc.get('thin', 1))
    log(f'ptemcee: {nt} temperatures' + (f', Tmax = {sc["tmax"]}' if kw else ' (default ladder)') +
        f', {nw} walkers, {nsteps} steps, thin {thin}, seed {seed}, '
        f'{"vectorised" if pool.ev.ok else "scalar"} likelihood')
    t0 = time.time()
    for i, _ in enumerate(s.sample(p0, iterations=nsteps, thin=thin)):
        if (i + 1) % max(1, nsteps // 10) == 0:
            log(f'  ptemcee step {i + 1}/{nsteps}, cold acceptance {np.mean(s.acceptance_fraction[0]):.3f}, '
                f'{time.time() - t0:.0f} s')
    chain = s.chain[0]
    lnl = s.loglikelihood[0]
    lnp = s.logprobability[0]
    log('  computing blobs (astrometric solution, chi2, RV offsets) for every stored sample')
    blobs = np.array([[model(th)[1] for th in w] for w in chain])
    info = dict(acceptance=float(np.mean(s.acceptance_fraction[0])),
                acceptance_per_temperature=[float(x) for x in np.mean(s.acceptance_fraction, 1)],
                tswap_acceptance=[float(x) for x in np.atleast_1d(s.tswap_acceptance_fraction)],
                betas=[float(x) for x in s.betas], seconds=time.time() - t0,
                autocorr=np.full(model.ndim, np.nan))
    return chain, lnp, blobs, info, lnl


def run_dynesty(model, sc, log=print):
    import dynesty
    from scipy.stats import norm
    lo, hi = model.lo.copy(), model.hi.copy()
    for k, p in enumerate(model.spec):
        if p['name'].startswith(('asc', 'lam')):
            lo[k], hi[k] = 0.0, 2 * np.pi

    def ptform(u):
        x = np.empty_like(u)
        for k, p in enumerate(model.spec):
            if p['prior'] == 'logflat':
                x[k] = np.exp(np.log(lo[k]) + u[k] * (np.log(hi[k]) - np.log(lo[k])))
            elif p['prior'] == 'gauss':
                x[k] = p['mu'] + p['sig'] * norm.ppf(u[k])
            elif p['prior'] == 'sin':
                x[k] = np.arccos(1 - 2 * u[k])
            else:
                x[k] = lo[k] + u[k] * (hi[k] - lo[k])
        return x

    def loglike(x):
        lp = model.log_prior(x)
        if not np.isfinite(lp):
            return -1e300
        ll = model.log_like(x)
        return ll if np.isfinite(ll) else -1e300

    nlive = sc.get('dynesty_nlive', 1000)
    rng = np.random.default_rng(sc.get('seed', 1))
    kw = dict(nlive=nlive, sample=sc.get('dynesty_sample', 'rslice'), bound='multi', bootstrap=0, rstate=rng)
    if sc.get('dynesty_dynamic', False):
        s = dynesty.DynamicNestedSampler(loglike, ptform, model.ndim, **kw)
        s.run_nested(dlogz_init=sc.get('dynesty_dlogz', 0.1), print_progress=False)
    else:
        s = dynesty.NestedSampler(loglike, ptform, model.ndim, **kw)
        s.run_nested(dlogz=sc.get('dynesty_dlogz', 0.1), print_progress=False)
    res = s.results
    w = np.exp(res.logwt - res.logz[-1])
    samples = dynesty.utils.resample_equal(res.samples, w / w.sum())
    chain = samples[None, :, :]
    lnp = np.array([[model.log_prob(th) for th in samples]])
    blobs = np.array([[model(th)[1] for th in samples]])
    return chain, lnp, blobs, dict(logz=float(res.logz[-1]), logz_err=float(res.logzerr[-1]), ncall=int(np.sum(res.ncall)))


def save_chain(path, model, chain, lnp, blobs, info, cfg):
    from astropy.io import fits
    cols = [fits.Column(name=n, format=f'{chain.shape[1]}D', dim=f'({chain.shape[1]})', array=chain[:, :, k])
            for k, n in enumerate(model.names)]
    cols.append(fits.Column(name='lnp', format=f'{chain.shape[1]}D', dim=f'({chain.shape[1]})', array=lnp))
    if blobs is not None:
        for k, n in enumerate(model.blob_names()):
            cols.append(fits.Column(name=n, format=f'{chain.shape[1]}D', dim=f'({chain.shape[1]})', array=blobs[:, :, k]))
    hdr = fits.Header()
    hdr['OLIVIAV'] = __import__('olivia').__version__
    hdr['NPLANETS'] = model.N
    hdr['GREF'] = ' '.join(f'{x:.10g}' for x in model.g_ref) if model.has_ast else ''
    for k, v in info.items():
        if np.isscalar(v):
            hdr[k[:8].upper()] = v
    fits.HDUList([fits.PrimaryHDU(header=hdr), fits.BinTableHDU.from_columns(cols)]).writeto(path, overwrite=True)


def load_chain(path, burn_frac=0.0):
    from astropy.io import fits
    with fits.open(path) as h:
        d = {n: np.array(h[1].data[n]) for n in h[1].columns.names}
    n = d['lnp'].shape[1]
    i0 = int(burn_frac * n)
    return {k: v[:, i0:] for k, v in d.items()}


def write_model_comparison(model, twin, th_nb, th_k, path, log=print):
    rows = []
    names = model.blob_names()
    for lab, m, th in (('Keplerian', twin, th_k), ('N-body', model, th_nb)):
        lp = m.log_prob(th); ll, b = m.log_like(th, blobs=True)
        chi = {n: b[names.index(n)] for n in names if n.startswith('chi2_')}
        rows.append((lab, lp, ll, chi))
    with open(path, 'w') as fh:
        fh.write(f'{"model":10s} {"ln p":>12s} {"ln L":>12s} ' + ' '.join(f'{k:>12s}' for k in rows[0][3]) + '\n')
        for lab, lp, ll, chi in rows:
            fh.write(f'{lab:10s} {lp:12.3f} {ll:12.3f} ' + ' '.join(f'{v:12.3f}' for v in chi.values()) + '\n')
        d = rows[1][2] - rows[0][2]
        fh.write(f'Delta ln L (N-body - Keplerian) = {d:.3f}; Delta BIC = {-2 * d:.3f} (same number of parameters)\n')
        fh.write('chi2_rv uses the jitter of each MAP; compare ln L.\n')
    log(f'N-body vs Keplerian MAP: Delta ln L = {d:.2f} (Delta BIC = {-2 * d:.2f})')


def keplerian_twin(model):
    c = copy.deepcopy(model.cfg)
    c['model']['interactions'] = 'keplerian'
    return JointModel(c, model.rv, model.gaia, model.hip, model.hgca_row, verbose=False, layout=model.layout)


def nbody_map(model, theta_kep, log=print, extra_starts=(), scan=True):
    lp0 = model.log_prob(theta_kep)
    log(f'N-body ln p at the Keplerian MAP: {lp0:.2f}')
    starts = [theta_kep] + list(extra_starts)
    ref = int(np.argmax(model.own_geom)) if model.N else 0
    key = f'inc{ref}'
    if scan and key in model.idx:
        i0 = theta_kep[model.idx[key]]
        own = [k for k in range(model.N) if f'inc{k}' in model.idx]
        for inc in np.radians([20, 35, 50, 65, 80]):
            th = theta_kep.copy()
            for k in own:
                th[model.idx[f'inc{k}']] = inc if i0 < np.pi / 2 else np.pi - inc
                th[model.idx[f'asc{k}']] = theta_kep[model.idx[f'asc{ref}']]
            if np.isfinite(model.log_prob(th)):
                starts.append(th)
    trial = []
    for th in starts:
        t2, lp = optimize(model, th, rounds=1, maxfev=300 * model.ndim)
        trial.append((lp, t2))
        incs = ', '.join('i%d=%.0f' % (k, np.degrees(t2[model.idx['inc%d' % k]])) for k in range(model.N) if 'inc%d' % k in model.idx)
        log(f'  N-body start ({incs}): ln p = {lp:.2f}')
    trial.sort(key=lambda x: -x[0])
    best = (-np.inf, None)
    for lp, th in trial[:3]:
        th, lp = optimize(model, th, rounds=1)
        if model.has_ast:
            model.relinearize(th)
            th, lp = optimize(model, th, rounds=1)
        log(f'  N-body local MAP ln p = {lp:.3f}')
        if lp > best[0]:
            best = (lp, th)
    th, lp = best[1], best[0]
    if model.has_ast:
        model.relinearize(th)
        th, lp = optimize(model, th, rounds=1)
        log(f'N-body MAP: ln p = {lp:.3f}; linearisation error at MAP = {model.linearization_error(th) * 1e3:.3f} uas')
    else:
        log(f'N-body MAP: ln p = {lp:.3f}')
    return th, lp


def map_pipeline(model, cfg, base='.', log=print, nstart=24, quick=False):
    if getattr(model, 'nbody', False):
        twin = keplerian_twin(model)
        log('N-body model: Keplerian MAP with the same parameters first')
        th_k, lp_k = map_pipeline(twin, cfg, base, log, nstart, quick)
        model._kepler_map = (th_k, lp_k, twin)
        if model.has_ast:
            model.g_ref = twin.g_ref.copy(); model._setup_astrometry(); model._setup_rv()
        return nbody_map(model, th_k, log=log)
    if cfg.get('start_file'):
        starts = [theta_from_start_file(model, os.path.join(base, cfg['start_file']))]
        return find_map(model, starts, log=log)
    th0 = theta_from_guesses(model, cfg.get('planets') or [])
    w = cfg['model'].get('start_period_window', 2.0)
    saved = period_window(model, th0, w)
    if w:
        log(f'periods restricted to [P/{w:g}, P x {w:g}] around the guesses during the MAP search '
            '(model.start_period_window; planets[k].P_range_days overrides)')
    try:
        return _map_from_guesses(model, th0, log, nstart, quick)
    finally:
        model.lo, model.hi = saved


def long_period_scan(model, th0, nper=7, nstart=2, log=print):
    if model.rv is None or not model.has_ast:
        return []
    T = float(np.ptp(model.rv.t))
    ks = [k for k in range(model.N) if model.astro[k] and model.own_geom[k]]
    if not ks:
        return []
    k = max(ks, key=lambda j: th0[model.pidx[j][0]])
    ip = model.pidx[k][0]
    p0 = float(th0[ip])
    if p0 < 0.5 * T:
        return []
    inner = max([th0[model.pidx[j][0]] for j in range(model.N) if j != k] + [0.0])
    lo = max(0.5 * T, 1.2 * inner, model.lo[ip])
    hi = min(10.0 * T, model.hi[ip])
    grid = sorted(set([p0] + list(np.geomspace(lo, hi, nper)))) if hi > lo else [p0]
    saved = (model.lo.copy(), model.hi.copy())
    out = []
    t0 = time.time()
    try:
        for P in grid:
            model.lo = saved[0].copy(); model.hi = saved[1].copy()
            model.lo[ip], model.hi[ip] = max(saved[0][ip], P / 1.03), min(saved[1][ip], P * 1.03)
            th = th0.copy(); th[ip] = np.clip(P, model.lo[ip], model.hi[ip])
            try:
                th, _ = rv_only_start(model, th, nstart=nstart, log=lambda s: None)
                sc = inclination_scan(model, th, log=lambda s: None)
            except ValueError:
                continue
            for lp, ths in sc.values():
                if np.isfinite(lp):
                    out.append((float(lp), ths, float(ths[ip])))
    finally:
        model.lo, model.hi = saved
    out.sort(key=lambda x: -x[0])
    if out:
        log(f'long-period scan of companion {k + 1} ({len(grid)} periods, {time.time() - t0:.0f} s): best ln p = '
            f'{out[0][0]:.2f} at P = {out[0][2]:.0f} d (RV-only MAP period {p0:.0f} d)')
    return out


def _map_from_guesses(model, th0, log=print, nstart=24, quick=False):
    if model.rv is not None:
        th0, _ = rv_only_start(model, th0, nstart=nstart if model.N else 1, log=log)
    starts = [th0]
    if model.has_ast and any(model.astro):
        sc = inclination_scan(model, th0, log=log)
        top = max(v[0] for v in sc.values())
        starts = [v[1] for v in sc.values() if not quick or v[0] > top - 100.0]
        nbest = 1 if quick else 2
        for lp, ths, P in long_period_scan(model, th0, nper=5 if quick else 7, log=log):
            if nbest == 0:
                break
            starts.append(ths)
            nbest -= 1
        th, lp = find_map(model, starts, log=log)
        if quick:
            return th, lp
        model._hemispheres = hemisphere_comparison(model, th, lp, sc, log)
        return th, lp
    return find_map(model, starts, log=log)


def hemisphere_comparison(model, th_map, lp_map, scan_res, log=print):
    from .constants import MSUN_MJUP
    ks = [k for k in range(model.N) if model.own_geom[k]]
    if not ks or not model.has_ast:
        return None
    ps = model.planets(th_map)
    k = max(ks, key=lambda j: ps.msec[j] * ps.sau[j])
    ii = model.idx[f'inc{k}']
    rows = []
    for hemi, lo, hi in (('i < 90', 0.0, np.pi / 2), ('i > 90', np.pi / 2, np.pi)):
        if model.hi[ii] <= lo or model.lo[ii] >= hi:
            continue
        if lo <= th_map[ii] <= hi:
            th, lp = th_map, lp_map
        else:
            m2 = copy.copy(model)
            m2.restrict_inclination(k, lo + 1e-6, hi - 1e-6)
            st = scan_res.get('lt' if hi <= np.pi / 2 else 'gt', (None, None))[1]
            if st is None:
                st = th_map.copy(); st[ii] = np.pi - th_map[ii]
            st = st.copy(); st[ii] = np.clip(st[ii], lo + 1e-3, hi - 1e-3)
            log(f'  hemisphere comparison: best fit with {hemi} (companion {k + 1}) ...')
            th, lp = optimize(m2, st, rounds=2)
        p2 = model.planets(th)
        rows.append((hemi, lp, np.degrees(th[ii]), (np.degrees(p2.asc[k]) + 180) % 360, p2.msec[k] * MSUN_MJUP))
    if len(rows) == 2:
        d = rows[1][1] - rows[0][1]
        log(f'hemispheres (companion {k + 1}): best i < 90: ln p = {rows[0][1]:.2f} (i = {rows[0][2]:.1f}); '
            f'best i > 90: ln p = {rows[1][1]:.2f} (i = {rows[1][2]:.1f}); Delta ln p (i>90 - i<90) = {d:.2f}')
    return dict(companion=k, rows=rows)


def choose_companions(cfg, base, out, tag, log=print):
    from .select import select_nplanets
    mc = cfg['model']
    N = mc.get('nplanets', 'auto')
    guesses = cfg.get('planets') or []
    if N not in (None, 'auto') and (len(guesses) >= int(N) or cfg.get('start_file')):
        mc['nplanets'] = int(N)
        cfg['planets'] = sorted(guesses, key=lambda g: -g.get('K_ms', 0))[:int(N)] if guesses else guesses
        return cfg
    rv, gaia, hip, row = load_data(cfg, base, log=log)
    c = copy.deepcopy(cfg)
    if N in (None, 'auto'):
        log('number of companions: automatic selection')
    else:
        log(f'nplanets = {N} with {len(guesses)} guesses: remaining companions from the residual periodogram')
        c['model'].update(max_planets=int(N), auto_min_dbic=-np.inf, auto_max_fap=1.0)
    nsel, g, table = select_nplanets(c, rv, gaia, hip, row, lambda m, cc, log: map_pipeline(m, cc, base, log, nstart=3, quick=True),
                                     log=log)
    with open(os.path.join(out, f'{tag}_nplanets.txt'), 'w') as fh:
        fh.write(f'{"N":>3s} {"lnL":>12s} {"BIC":>12s}  added\n')
        for r in table:
            fh.write(f"{r['N']:3d} {r['lnL']:12.3f} {r['BIC']:12.3f}  {r['added']}\n")
        fh.write(f'preferred: {nsel}\n')
    mc['nplanets'] = nsel
    cfg['planets'] = g
    return cfg


def run(cfg_path, stage='all', log=print, run_name=None, label=None):
    import shutil
    from .paths import new_run_dir, find_run_dir, default_label
    cfg = cfgmod.load(cfg_path)
    base = os.path.dirname(os.path.abspath(cfg_path))
    root = os.path.join(base, cfg.get('output_dir', 'out'))
    if stage in ('all', 'map'):
        out = new_run_dir(root, label or cfg.get('run_label') or default_label(cfg))
        shutil.copy(cfg_path, os.path.join(out, 'config_input.yaml'))
        with open(os.path.join(out, 'run_info.yaml'), 'w') as fh:
            fh.write(f'config: {os.path.abspath(cfg_path)}\nbase_dir: {base}\nstarted: {time.strftime("%Y-%m-%d %H:%M:%S")}\n')
    else:
        out = find_run_dir(root, run_name)
        if out is None:
            raise FileNotFoundError(f'no run in {root}: run "olivia fit {cfg_path}" first')
    log(f'run folder: {out}')
    try:
        return _run_in(cfg_path, cfg, base, out, stage, log)
    except BaseException:
        if stage in ('all', 'map') and not os.path.exists(os.path.join(out, 'config_used.yaml')):
            shutil.rmtree(out, ignore_errors=True)
            log(f'run failed before producing results: removed {out}')
        raise


def write_timing(path, **kw):
    import yaml
    d = {}
    if os.path.exists(path):
        d = yaml.safe_load(open(path)) or {}
    d.update({k: (float(v) if isinstance(v, (float, np.floating)) else v) for k, v in kw.items()})
    with open(path, 'w') as fh:
        yaml.safe_dump(d, fh, sort_keys=False)


def _run_in(cfg_path, cfg, base, out, stage, log):
    tag = cfg['target']['name'].replace(' ', '_')
    map_path = os.path.join(out, f'{tag}_map.txt')
    tpath = os.path.join(out, f'{tag}_timing.yaml')
    if stage in ('all', 'map'):
        t0 = time.time()
        cfg = choose_companions(cfg, base, out, tag, log)
        write_timing(tpath, select_seconds=time.time() - t0)
    else:
        cfg = cfgmod.load(os.path.join(out, 'config_used.yaml'))
    model = build_model(cfg, base)
    log(f'systemic RV for perspective acceleration: {model.vr:.3f} km/s ({model.vr_source})')
    log(f'{cfg["target"]["name"]}: {model.N} companion(s), {model.ndim} sampled parameters: {", ".join(model.names)}')
    for k in range(model.N):
        log(f'  companion {k + 1}: {"astrometric orbit" if model.astro[k] else "RV-only"} ({model.astro_reason[k]})')
    if stage in ('all', 'map'):
        t0 = time.time()
        th_map, lp = map_pipeline(model, cfg, base, log)
        write_timing(tpath, map_seconds=time.time() - t0)
        np.savetxt(map_path, np.c_[th_map], header=' '.join(model.names) + f'  lnp={lp:.4f}')
        cfgmod.dump(cfg, os.path.join(out, 'config_used.yaml'))
        hm = getattr(model, '_hemispheres', None)
        if hm and hm['rows']:
            with open(os.path.join(out, f'{tag}_hemispheres.txt'), 'w') as fh:
                fh.write(f'# best fit with companion {hm["companion"] + 1} restricted to each inclination hemisphere\n')
                fh.write(f'{"hemisphere":10s} {"ln p":>10s} {"inc (deg)":>10s} {"Omega_NSS":>10s} {"Msec (MJup)":>12s}\n')
                for r in hm['rows']:
                    fh.write(f'{r[0]:10s} {r[1]:10.3f} {r[2]:10.2f} {r[3]:10.2f} {r[4]:12.3f}\n')
                if len(hm['rows']) == 2:
                    d = hm['rows'][1][1] - hm['rows'][0][1]
                    fh.write(f'Delta ln p (i>90 - i<90) = {d:.3f}  (posterior odds ~ exp(Delta ln p) for equal-volume hemispheres)\n')
        if getattr(model, '_kepler_map', None):
            th_k, lp_k, twin = model._kepler_map
            np.savetxt(os.path.join(out, f'{tag}_map_keplerian.txt'), np.c_[th_k],
                       header=' '.join(model.names) + f'  lnp={lp_k:.4f}  (Keplerian model, same parameters)')
            write_model_comparison(model, twin, th_map, th_k, os.path.join(out, f'{tag}_nbody_vs_keplerian.txt'), log)
    else:
        th_map = np.loadtxt(map_path)
        model.relinearize(th_map)
    if stage in ('all', 'mcmc'):
        sc = cfg['sampler']
        kind = sc.get('kind', 'emcee')
        log(f'sampling with {kind}')
        t0 = time.time()
        if kind == 'emcee':
            pool = None
            if sc.get('nthreads', 1) > 1:
                from multiprocessing import Pool
                pool = Pool(sc['nthreads'])
            chain, lnp, blobs, info = run_emcee(model, th_map, sc, log, pool)
            if pool is not None:
                pool.close()
        elif kind == 'ptemcee':
            chain, lnp, blobs, info, _ = run_ptemcee(model, th_map, sc, log)
        elif kind == 'dynesty':
            chain, lnp, blobs, info = run_dynesty(model, sc, log)
        else:
            raise ValueError(kind)
        dt = time.time() - t0
        nst = int(sc.get('nsteps', 0))
        nev = {'emcee': int(sc['nwalkers']) * nst, 'ptemcee': int(sc.get('ntemps', 1)) * int(sc['nwalkers']) * nst}.get(kind, info.get('ncall'))
        write_timing(tpath, sample_seconds=dt, sampler_evaluations=nev, sampler=kind)
        info['seconds'] = dt
        path = os.path.join(out, f'{tag}_chain.fits')
        save_chain(path, model, chain, lnp, blobs, info, cfg)
        log(f'wrote {path}')
    return model, th_map
