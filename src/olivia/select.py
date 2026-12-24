import copy
import os
import numpy as np
from .model import JointModel
from .constants import JD_ORVARA_REF

LN2PI = np.log(2 * np.pi)


def gls(t, r, w, inst, pmin, pmax, oversample=10, chunk=2000):
    T = np.ptp(t)
    fmin, fmax = 1.0 / pmax, 1.0 / pmin
    nf = int(np.clip(oversample * T * (fmax - fmin), 500, 400000))
    f = np.linspace(fmin, fmax, nf)
    ni = int(inst.max()) + 1
    O = np.eye(ni)[inst]
    sw = O.T @ w
    swr = O.T @ (w * r)
    chi0 = float(np.sum(w * r * r) - np.sum(swr ** 2 / sw))
    dchi = np.empty(nf); amp = np.empty(nf)
    tt = t - t.mean()
    for a in range(0, nf, chunk):
        ff = f[a:a + chunk]
        ph = 2 * np.pi * ff[:, None] * tt[None, :]
        C, S = np.cos(ph), np.sin(ph)
        m = len(ff); p = 2 + ni
        N = np.zeros((m, p, p)); b = np.zeros((m, p))
        N[:, 0, 0] = (C * C) @ w; N[:, 1, 1] = (S * S) @ w; N[:, 0, 1] = N[:, 1, 0] = (C * S) @ w
        wc, ws = (C * w) @ O, (S * w) @ O
        N[:, 0, 2:] = N[:, 2:, 0] = wc; N[:, 1, 2:] = N[:, 2:, 1] = ws
        N[:, 2:, 2:] = np.diag(sw)[None]
        b[:, 0] = C @ (w * r); b[:, 1] = S @ (w * r); b[:, 2:] = swr[None]
        x = np.linalg.solve(N, b[..., None])[..., 0]
        chi = np.sum(w * r * r) - np.sum(b * x, axis=1)
        dchi[a:a + m] = chi0 - chi
        amp[a:a + m] = np.hypot(x[:, 0], x[:, 1])
    return 1.0 / f, dchi, amp, T


def rv_residuals(model, theta):
    ll, b = model.log_like(theta, blobs=True)
    names = model.blob_names()
    rv = model.rv
    gam = np.array([b[names.index(f'rv_offset_{n}')] for n in rv.names])
    ps = model.planets(theta)
    m = np.zeros(len(rv))
    for i in range(ps.n):
        m += ps.offsets_rv(i, rv.t, need_ast=False)['rv']
    if 'rv_dvdt' in model.idx:
        m += theta[model.idx['rv_dvdt']] * model._tau_rv
    if 'rv_d2vdt2' in model.idx:
        m += 0.5 * theta[model.idx['rv_d2vdt2']] * model._tau_rv ** 2
    m += model.sa_term
    jit = theta[model.j0:model.j0 + model.njit_rv]
    jj = jit[0] if model.njit_rv == 1 else jit[rv.inst]
    return rv.rv - m - gam[rv.inst], 1.0 / (rv.err ** 2 + jj ** 2)


def night_groups(t, gap=0.3):
    t = np.asarray(t, float)
    o = np.argsort(t)
    lab = np.empty(len(t), int)
    lab[o] = np.concatenate([[0], np.cumsum(np.diff(t[o]) > gap)])
    return lab


def rv_point_loglike(model, theta):
    r, w = rv_residuals(model, theta)
    return 0.5 * (np.log(w) - w * r * r - LN2PI)


def night_jackknife(t, ll_new, ll_old, gap=0.3):
    lab = night_groups(t, gap)
    gain = np.bincount(lab, weights=ll_new - ll_old)
    j = int(np.argmax(gain))
    return max(float(gain[j]), 0.0), float(np.min(np.asarray(t)[lab == j]))


def long_period_candidates(T, factors, k_ms, pmax=None):
    out = []
    for f in factors or []:
        P = float(f) * T
        if pmax is not None and P > pmax:
            continue
        out.append(dict(P_days=P, K_ms=float(max(k_ms, 0.1)), e=0.1))
    return out


def theta_to_guesses(model, theta):
    ps = model.planets(theta)
    out = []
    for i in range(ps.n):
        M0 = (ps.lam[i] - ps.omega[i]) % (2 * np.pi)
        g = dict(P_days=float(ps.per_d[i]), K_ms=float(ps.K[i]), e=float(ps.e[i]),
                 omega_deg=float(np.degrees(ps.omega[i]) % 360), M0_deg=float(np.degrees(M0)),
                 astrometry=bool(model.astro[i]))
        if model.astro[i]:
            g['inc_deg'] = float(np.degrees(ps.inc[i])); g['asc_deg'] = float(np.degrees(ps.asc[i]) % 360)
        if model.p_ranges[i]:
            g['P_range_days'] = model.p_ranges[i]
        out.append(g)
    return out


def bic(model, theta):
    n = (len(model.rv) if model.rv is not None else 0) + (len(model.a_w) if model.has_ast else 0)
    lnL = model.log_like(theta)
    return model.ndim * np.log(n) - 2 * lnL, lnL


_TASK = {}


def _fit_job(j):
    try:
        N, guesses = _TASK['jobs'][j]
        m, th, B, lnL, c = _TASK['fit'](N, guesses)
        return 'ok', (th, B, lnL, c)
    except Exception as ex:
        return 'error', f'{type(ex).__name__}: {ex}'


def n_workers(setting, njobs):
    import multiprocessing as mp
    if njobs <= 1 or mp.parent_process() is not None:
        return 1
    cpu = os.cpu_count() or 1
    if setting in (None, 'auto'):
        return max(1, min(njobs, cpu - 1))
    return max(1, min(njobs, int(setting), cpu))


def run_jobs(jobs, fit, rebuild, workers, log=print):
    if workers > 1:
        try:
            import multiprocessing as mp
            from concurrent.futures import ProcessPoolExecutor
            ctx = mp.get_context('fork')
            _TASK.update(jobs=jobs, fit=fit)
            with ProcessPoolExecutor(max_workers=workers, mp_context=ctx) as ex:
                raw = list(ex.map(_fit_job, range(len(jobs))))
            out = []
            for (N, g), (status, val) in zip(jobs, raw):
                if status != 'ok':
                    log(f'    fit with {N} companion(s) failed ({val}); skipped')
                    out.append(None)
                    continue
                th, B, lnL, c = val
                out.append((rebuild(c, th), th, B, lnL, c))
            return out
        except Exception as ex:
            log(f'    parallel fitting unavailable ({type(ex).__name__}: {ex}); fitting one after the other')
        finally:
            _TASK.clear()
    out = []
    for N, g in jobs:
        try:
            out.append(fit(N, g))
        except Exception as ex:
            log(f'    fit with {N} companion(s) failed ({type(ex).__name__}: {ex}); skipped')
            out.append(None)
    return out


def _moved(prev, new, tol=0.1):
    pn = np.array([g['P_days'] for g in new])
    return any(np.min(np.abs(pn / g['P_days'] - 1.0)) > tol for g in prev) if len(pn) else bool(prev)


def select_nplanets(cfg, rv, gaia, hip, row, map_pipeline, log=print):
    mc = cfg['model']
    nmax = int(mc.get('max_planets', 4))
    dmin = float(mc.get('auto_min_dbic', 10.0))
    fmax = mc.get('auto_max_fap', 0.01)
    fmax = float(fmax) if fmax is not None else None
    pr = mc.get('auto_period_days') or [1.5, None]
    longf = mc.get('auto_long_periods', [2.0])
    jack = bool(mc.get('auto_jackknife', True))
    wset = mc.get('auto_workers', 'auto')
    hints = sorted(cfg.get('planets') or [], key=lambda g: -g.get('K_ms', 0))
    T = np.ptp(rv.t)
    pmin, pmax = float(pr[0]), float(pr[1] or 5 * T)
    pcap = mc.get('auto_long_period_max_days')
    pcap = float(pcap) if pcap is not None else None

    def cfg_for(N, guesses):
        c = copy.deepcopy(cfg)
        c['model']['nplanets'] = N
        c['planets'] = guesses
        return c

    def fit(N, guesses):
        c = cfg_for(N, guesses)
        m = JointModel(c, rv, gaia, hip, row, verbose=False)
        th, lp = map_pipeline(m, c, log=lambda s: None)
        B, lnL = bic(m, th)
        return m, th, B, lnL, c

    def rebuild(c, th):
        m = JointModel(c, rv, gaia, hip, row, verbose=False)
        m.relinearize(th)
        return m

    table = []
    m, th, B, lnL, c = fit(0, [])
    table.append(dict(N=0, BIC=B, lnL=lnL, added='-', fap=np.nan))
    log(f'  N = 0: ln L = {lnL:.2f}, BIC = {B:.2f}')
    best = (0, m, th, B, c)
    hint_i = 0
    for N in range(1, nmax + 1):
        prev = theta_to_guesses(best[1], best[2])
        r, w = rv_residuals(best[1], best[2])
        cands = []
        if hint_i < len(hints):
            cands.append((dict(hints[hint_i]), np.nan, 'literature guess'))
            hint_i += 1
        P, d, amp, _ = gls(rv.t, r, w, rv.inst, pmin, pmax)
        k = int(np.argmax(d))
        M = max(T / pmin, 1.0)
        fap = float(-np.expm1(M * np.log1p(-min(np.exp(-0.5 * d[k]), 1 - 1e-16))))
        peak = dict(P_days=float(P[k]), K_ms=float(max(amp[k], 0.1)), e=0.1)
        if fmax is not None and fap > fmax and P[k] < 0.5 * T:
            log(f'    N = {N}: periodogram peak at P = {P[k]:.2f} d skipped (FAP = {fap:.2e} > {fmax:g})')
        else:
            cands.append((peak, fap, f'periodogram peak (dchi2 = {d[k]:.1f}, FAP = {fap:.1e})'))
        krms = 2.0 * float(np.sqrt(np.sum(w * r * r) / np.sum(w)))
        has_long = any(g['P_days'] > 0.5 * T for g in prev)
        for g in ([] if has_long else long_period_candidates(T, longf, krms, pcap)):
            cands.append((g, np.nan, f'long period ({g["P_days"] / T:g} x RV baseline)'))
        if not cands:
            table.append(dict(N=N, BIC=np.nan, lnL=np.nan, added=f'P = {P[k]:.2f} d (not significant)', fap=fap))
            break
        jobs = [(N, prev + [cand]) for cand, _, _ in cands]
        nw = n_workers(wset, len(jobs))
        log(f'    N = {N}: fitting {len(jobs)} candidate(s)' + (f' in {nw} parallel processes' if nw > 1 else '') + ' ...')
        res = run_jobs(jobs, fit, rebuild, nw, log)
        trial = []
        for rr, (cand, fp, sr) in zip(res, cands):
            if rr is None:
                continue
            trial.append((rr, cand, fp, sr))
            log(f'    N = {N}, starting from {sr} at P = {cand["P_days"]:.2f} d: BIC = {rr[2]:.2f}')
        if not trial:
            log(f'  N = {N}: every candidate fit failed; stopping here')
            break
        (m, th, B, lnL, c), cand, fap, src = min(trial, key=lambda x: x[0][2])
        gN = theta_to_guesses(m, th)
        if N > 1 and _moved(prev, gN):
            rjobs = [(N - 1, gN[:j] + gN[j + 1:]) for j in range(len(gN))]
            log(f'    an existing period moved by more than 10%: refitting the {N - 1}-companion model from the '
                f'{N}-companion solution without each companion in turn ...')
            alts = [a for a in run_jobs(rjobs, fit, rebuild, n_workers(wset, len(rjobs)), log) if a is not None]
            if alts:
                alt = min(alts, key=lambda a: a[2])
                if alt[2] < best[3] - 0.5:
                    log(f'    {N - 1}-companion model improved: BIC {best[3]:.2f} -> {alt[2]:.2f} (periods '
                        + ', '.join(f'{p:.2f}' for p in alt[0].planets(alt[1]).per_d) + ' d)')
                    best = (N - 1, alt[0], alt[1], alt[2], alt[4])
                    table[-1].update(BIC=alt[2], lnL=alt[3])
        dB = best[3] - B
        ps = m.planets(th)
        added = f'{src} at P = {cand["P_days"]:.2f} d; fitted periods ' + ', '.join(f'{p:.2f}' for p in ps.per_d) + ' d'
        jtxt = ''
        dBj = dB
        if jack and rv is not None and best[1].rv is not None:
            g, t1 = night_jackknife(rv.t, rv_point_loglike(m, th), rv_point_loglike(best[1], best[2]))
            dBj = dB - 2.0 * g
            jtxt = f' ({dBj:+.2f} without the night of JD {t1:.1f})'
        table.append(dict(N=N, BIC=B, lnL=lnL, added=added, fap=fap))
        log(f'  N = {N}: ln L = {lnL:.2f}, BIC = {B:.2f}, dBIC = {dB:+.2f}{jtxt}; best start: {added}')
        if dB > dmin and dBj > dmin:
            best = (N, m, th, B, c)
            log(f'  companion {N} kept')
        else:
            why = (f'dBIC = {dB:.2f}' if dB <= dmin else f'dBIC = {dBj:.2f} without one night') + f' < {dmin:g}'
            log(f'  companion {N} rejected: {why}')
            if src == 'literature guess':
                continue
            break
    N, m, th, B, c = best
    log(f'preferred number of companions: {N}')
    return N, theta_to_guesses(m, th), table
