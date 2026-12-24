import csv
import json
import os
import re
import numpy as np
from . import campaign as cp
from . import config as cfgmod
from .constants import JD_ORVARA_REF

MJ_MSINI = 1047.35
MJ_MP = 1047.57
LETTERS = 'bcdefghij'


def pct(x, q=68.27, circ=False):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    if x.size == 0:
        return np.nan, np.nan, np.nan
    lo_q, hi_q = 50 - q / 2, 50 + q / 2
    if circ:
        mu = np.degrees(np.angle(np.mean(np.exp(1j * np.radians(x))))) % 360
        y = (x - mu + 180) % 360 - 180
        lo, m, hi = np.percentile(y, [lo_q, 50, hi_q])
        return (m + mu) % 360, hi - m, m - lo
    lo, m, hi = np.percentile(x, [lo_q, 50, hi_q])
    return m, hi - m, m - lo


def interval(x, q=95.0):
    if not np.isfinite(x).any():
        return np.nan, np.nan
    lo, hi = np.percentile(x[np.isfinite(x)], [50 - q / 2, 50 + q / 2])
    return lo, hi


def acf_walker_mean(x):
    nw, n = x.shape
    f = np.fft.rfft(x - x.mean(1, keepdims=True), n=2 * n, axis=1)
    ac = np.fft.irfft(f * np.conj(f), axis=1)[:, :n]
    ac = ac.mean(0)
    return ac / ac[0] if ac[0] > 0 else np.full(n, np.nan)


def tau_sokal(x, c=5.0):
    rho = acf_walker_mean(x)
    if not np.isfinite(rho[0]):
        return np.nan
    taus = 2.0 * np.cumsum(rho) - 1.0
    m = np.arange(len(taus)) < c * taus
    w = np.argmin(m) if not m.all() else len(taus) - 1
    return float(taus[w])


def convergence(c, names, c_window=5.0):
    out = {}
    for n in names:
        x = c[n]
        if re.match(r'(asc|lam)\d', n):
            out[n] = max(tau_sokal(np.sin(x), c_window), tau_sokal(np.cos(x), c_window))
        else:
            out[n] = tau_sokal(x, c_window)
    return out


class Run:
    def __init__(self, path, burn):
        from .fit import load_chain
        self.path = path
        with open(os.path.join(path, 'run_info.json')) as f:
            self.info = json.load(f)
        import glob
        cp_ = os.path.join(path, 'chain.fits')
        if not os.path.exists(cp_):
            cs = [f for f in glob.glob(os.path.join(path, '*_chain.fits')) if not f.endswith('rv_only_chain.fits')]
            if len(cs) != 1:
                raise FileNotFoundError(f'{path}: expected one chain file, found {len(cs)}')
            cp_ = cs[0]
        self.chain_file = cp_
        self.full = load_chain(cp_, 0.0)
        n = self.full['lnp'].shape[1]
        self.i0 = int(burn * n)
        self.c = {k: v[:, self.i0:] for k, v in self.full.items()}
        self.flat = {k: v.reshape(-1) for k, v in self.c.items()}
        self._model = None

    @property
    def model(self):
        if self._model is None:
            from .fit import build_model
            cfg = cfgmod.load(os.path.join(self.path, 'config_used.yaml'))
            m = build_model(cfg, self.path, verbose=False, log=lambda *a: None)
            if m.has_ast and self.info.get('g_ref') is not None:
                m.g_ref = np.array(self.info['g_ref'], float)
                m._setup_astrometry(); m._setup_rv()
            self._model = m
        return self._model

    def best_index(self):
        return int(np.nanargmax(self.flat['lnp']))

    def max_lnl(self):
        p = os.path.join(self.path, 'lnlike_cold.npy')
        if os.path.exists(p):
            return float(np.nanmax(np.load(p)[:, self.i0:]))
        from .batch import BatchEvaluator
        m = self.model
        T = np.stack([self.flat[n] for n in m.names], 1)
        ev = BatchEvaluator(m)
        if ev.ok:
            ll = np.concatenate([ev(T[i:i + 5000])[0] for i in range(0, len(T), 5000)])
        else:
            j = np.argsort(self.flat['lnp'])[-200:]
            ll = np.array([m.log_like(T[k]) for k in j])
        return float(np.nanmax(ll))


def parallax_posterior(run, seed=1):
    m = run.model
    f = run.flat
    if not m.has_ast or 'ast_plx_mas' not in f:
        return None
    g = np.asarray(f['ast_plx_mas'], float)
    if m._fixed_sig:
        sig = m._sig
    else:
        j = run.best_index()
        sig = m._sigmas(np.array([f[nm][j] for nm in m.names]))
    rows = [m.a_J / sig[:, None]]
    if m.hgca_mode == 'likelihood':
        rows.append(m.h_A)
    if m.plx_prior is not None:
        rows.append(np.array([[0, 0, 1.0 / m.plx_prior[1], 0, 0]]))
    A = np.vstack(rows)
    C = np.linalg.inv(A.T @ A)
    rng = np.random.default_rng(seed)
    return g + np.sqrt(C[2, 2]) * rng.standard_normal(len(g))


def derived(run, names=None):
    m = run.model
    f = run.flat
    n = len(f['lnp'])
    N = m.N
    t0_rv = float(np.min(m.rv.t)) if m.rv is not None else m.t_ref
    keys = ('P_yr', 'P_d', 'K', 'e', 'omega', 'Omega', 'inc', 'Tp', 'M0', 'a', 'astar', 'alpha_mas', 'msini', 'mp',
            'q', 'lam2010')
    out = [{k: np.empty(n) for k in keys} for _ in range(N)]
    plx = f.get('ast_plx_mas', np.full(n, np.nan))
    for s in range(n):
        th = np.array([f[nm][s] for nm in m.names])
        ps = m.planets(th)
        for k in range(N):
            P = ps.per_d[k]
            w = ps.omega[k]
            lam = ps.lam[k]
            M0 = (lam + 2 * np.pi * (t0_rv - JD_ORVARA_REF) / P - w) % (2 * np.pi)
            q = ps.msec[k] / ps.mint[k]
            o = out[k]
            o['P_d'][s] = P; o['P_yr'][s] = P / 365.25; o['K'][s] = ps.K[k]; o['e'][s] = ps.e[k]
            o['omega'][s] = np.degrees(w) % 360
            o['Omega'][s] = (np.degrees(ps.asc[k]) + 180) % 360 if m.astro[k] else np.nan
            o['inc'][s] = np.degrees(ps.inc[k]) if m.astro[k] else np.nan
            o['M0'][s] = np.degrees(M0)
            o['Tp'][s] = t0_rv - P * np.degrees(M0) / 360.0
            o['a'][s] = ps.sau[k]
            o['q'][s] = q
            o['astar'][s] = ps.sau[k] * q / (1 + q)
            o['alpha_mas'][s] = ps.sau[k] * plx[s]
            sini = abs(np.sin(ps.inc[k])) if m.astro[k] else 1.0
            o['msini'][s] = ps.msec[k] * sini * MJ_MSINI
            o['mp'][s] = ps.msec[k] * MJ_MP if m.astro[k] else np.nan
            o['lam2010'][s] = np.degrees(lam) % 360
    return out


def delta_chi2(run):
    m = run.model
    if not m.has_ast or m.gaia is None:
        return np.nan, np.nan, np.nan
    j = run.best_index()
    th = np.array([run.flat[n][j] for n in m.names])
    c_null = m.chi2_set_refit('gaia', jit_theta=th)
    c_best = m.chi2_set_refit('gaia', th)
    return c_null - c_best, c_best, c_null


def _eval_rule(expr, **kw):
    return bool(eval(expr, {'__builtins__': {}, 'abs': abs, 'min': min, 'max': max}, kw))


def _fmt(v, u, l, nd=None):
    if not np.isfinite(v):
        return '--'
    err = min(u, l) if min(u, l) > 0 else max(u, l)
    if nd is None:
        nd = max(0, int(-np.floor(np.log10(err))) + 1) if err > 0 and np.isfinite(err) else 2
        nd = min(nd, 6)
    a, b, c = f'{v:.{nd}f}', f'{u:.{nd}f}', f'{l:.{nd}f}'
    return f'${a}\\pm{b}$' if b == c else f'${a}^{{+{b}}}_{{-{c}}}$'


def _write_csv(path, rows):
    if not rows:
        return
    keys = list(rows[0].keys())
    for r in rows[1:]:
        keys += [k for k in r if k not in keys]
    with open(path, 'w', newline='') as f:
        w = csv.DictWriter(f, keys)
        w.writeheader()
        w.writerows(rows)


def _planet_names(tgt, N):
    names = tgt.get('planet_names') or list(LETTERS[:N])
    return [f'{tgt["host"]} {x}' for x in names]


def macro_key(s):
    return re.sub(r'[^A-Za-z0-9]', '', s)


def _analyse_part(args):
    man_path, figures, dr4_rv, hosts, sims = args
    for v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
        os.environ[v] = '1'
    import io
    import matplotlib
    matplotlib.use('Agg')
    buf = io.StringIO()
    try:
        res = analyse(man_path, figures=figures, dr4_rv=dr4_rv, hosts=hosts, sims=sims, _collect=True,
                      log=lambda *a: buf.write(' '.join(str(x) for x in a) + '\n'))
        return res, buf.getvalue(), ''
    except Exception:
        import traceback
        return None, buf.getvalue(), f'{hosts}: ' + traceback.format_exc()


def analyse(man_path, figures=False, log=print, dr4_rv=False, workers=1, hosts=None, sims=True, _collect=False):
    man = cp.load_manifest(man_path)
    if workers and int(workers) > 1 and not _collect:
        return _analyse_parallel(man_path, man, figures, log, dr4_rv, int(workers), hosts)
    an = man['analysis']
    burn = float(man['settings']['sampler'].get('burn_frac', 0.5))
    out = os.path.join(man['_root'], 'analysis_dr4_rv' if dr4_rv else 'analysis')

    def vdir(tgt, variant):
        if dr4_rv and tgt.get('hip_id') and variant not in ('rv_only',):
            variant = 'dr4_rv' if variant == 'main' else f'{variant}_dr4_rv'
        return cp.variant_dir(man, tgt['host'], variant)
    os.makedirs(out, exist_ok=True)
    adopt_rows, conv_rows, conv_par, fit_rows, star_rows = [], [], [], [], []
    flat_rows, var_rows, rvo_rows, sim_rows = [], [], [], []
    prior_rows = []
    hip_rows, forced_rows = [], []
    fa = man['analysis'].get('forced_astrometry') or {}
    fa_ntau = float(fa.get('min_N_over_tau', 50)); fa_drift = float(fa.get('max_plateau_drift', 1.0))
    fa_sig = float(fa.get('max_sigma_i_deg', 20)); fa_width = float(fa.get('max_width_fraction_of_prior', 0.5))
    PRIOR_W68 = 2 * np.degrees(np.arccos(0.3173))
    macros = {}

    def conv_entry(run, host, variant, label):
        names = run.model.names
        taus = convergence(run.c, names)
        nst = run.c['lnp'].shape[1]
        nw = run.c['lnp'].shape[0]
        tmax = np.nanmax(list(taus.values()))
        lnp = run.c['lnp']
        blocks = np.array_split(np.arange(nst), 5)
        plateau = [(float(np.median(lnp[:, b])), float(np.max(lnp[:, b]))) for b in blocks]
        conv_rows.append({'host': host, 'variant': variant, 'run': label, 'nwalkers': nw,
                          'n_stored_post_burn': nst, 'tau_max_stored': tmax,
                          'tau_max_steps': tmax * int(run.info['sampler'].get('thin') or 1),
                          'worst_parameter': max(taus, key=lambda k: np.nan_to_num(taus[k])),
                          'N_over_tau': nst / tmax, 'N_eff': nw * nst / tmax,
                          'acceptance': run.info.get('acceptance_cold', run.info.get('acceptance')),
                          'swap_acceptance_min': min(run.info.get('tswap_acceptance') or [np.nan]),
                          **{f'block{i + 1}_median_lnp': p[0] for i, p in enumerate(plateau)},
                          **{f'block{i + 1}_max_lnp': p[1] for i, p in enumerate(plateau)},
                          'plateau_drift_median': plateau[-1][0] - plateau[0][0]})
        conv_par.append({'host': host, 'variant': variant, 'run': label, **taus})

    def adoption(vdir, host, variant):
        if not os.path.exists(os.path.join(vdir, 'adopted.json')):
            run = Run(vdir, burn)
            conv_entry(run, host, variant, 'run')
            hemi = ''
            import glob
            hf = glob.glob(os.path.join(vdir, '*_hemispheres.txt'))
            if hf:
                hemi = [l.strip() for l in open(hf[0]) if l.startswith('Delta')]
                hemi = hemi[0] if hemi else ''
            fi = float(np.mean(run.flat[[k for k in run.flat if k.startswith('inc')][-1]] > np.pi / 2)) \
                if any(k.startswith('inc') for k in run.flat) else np.nan
            adopt_rows.append({'host': host, 'variant': variant, 'adopted': 'single run (software procedure)',
                               'hemisphere_map_comparison': hemi, 'fraction_i_gt_90_last_companion': fi,
                               'max_lnp': float(np.nanmax(run.flat['lnp']))})
            return {'adopted': 'run'}, run, {'run': run}
        with open(os.path.join(vdir, 'adopted.json')) as f:
            ad = json.load(f)
        r = {'host': host, 'variant': variant, 'adopted': ad['adopted'], 'delta_chi2_total': ad['delta_chi2_total'],
             'reason': ad['reason']}
        for h in ('lo', 'hi'):
            x = ad['runs'].get(h)
            r[f'chi2min_{h}'] = None if x is None else x['chi2_total_min']
        adopt_rows.append(r)
        runs = {}
        for h in ('lo', 'hi'):
            p = os.path.join(vdir, f'run_{h}')
            if os.path.exists(os.path.join(p, 'DONE.json')):
                runs[h] = Run(p, burn)
                conv_entry(runs[h], host, variant, f'run_{h}')
        return ad, runs[ad['adopted'].split('_')[1]], runs

    for tgt in man['targets']:
        host = tgt['host']
        if hosts is not None and host not in hosts and cp.slug(host) not in hosts:
            continue
        hd = vdir(tgt, 'main')
        if not os.path.exists(os.path.join(hd, 'adopted.json')) and not os.path.exists(os.path.join(hd, 'DONE.json')):
            log(f'{host}: not finished, skipped')
            continue
        ad, run, runs = adoption(hd, host, 'main')
        m = run.model
        D = derived(run)
        dchi2, chi2_best, chi2_null = delta_chi2(run)
        n_al = int(len(m.gaia.t)) if (m.has_ast and m.gaia is not None) else 0
        nast = int(sum(m.astro))
        dof = eval(an['dof'], {'__builtins__': {}}, {'n_al': n_al, 'n_companions': nast, 'n_params': m.ndim})
        chi2nu = chi2_best / dof if dof > 0 else np.nan
        names = _planet_names(tgt, m.N)
        mstar = pct(run.flat['mpri'])
        pp = parallax_posterior(run)
        plx_fit = pct(pp) if pp is not None else None
        star_rows.append({'host': host, 'mstar': mstar, 'plx': tgt.get('parallax_mas'), 'G': tgt.get('G'),
                          'plx_fit': plx_fit,
                          'plx_fit_formal': float(np.std(pp - run.flat['ast_plx_mas'])) if pp is not None else None,
                          'plx_fit_scatter_of_conditional': float(np.std(run.flat['ast_plx_mas'])) if pp is not None else None})
        if plx_fit is not None:
            macros[(macro_key(host), 'plx')] = _fmt(*plx_fit, nd=3)
        macros[(macro_key(host), 'Mstar')] = _fmt(*mstar, nd=3)
        macros[(macro_key(host), 'dchisq')] = f'{dchi2:.1f}'
        macros[(macro_key(host), 'chisqnu')] = f'{chi2nu:.2f}'
        for k in range(m.N):
            o = D[k]
            s = {q: pct(o[q], circ=q in ('omega', 'Omega', 'M0', 'lam2010')) for q in o}
            sig_i = 0.5 * (s['inc'][1] + s['inc'][2]) if m.astro[k] else np.nan
            if not np.isfinite(s['inc'][0]):
                sig_i = np.nan
            ilo, ihi = np.percentile(o['inc'][np.isfinite(o['inc'])], [15.865, 84.135]) \
                if (m.astro[k] and np.isfinite(o['inc']).any()) else (np.nan,) * 2
            sense = 'not established' if (m.astro[k] and ilo <= 90 <= ihi) else \
                ('prograde (i<90)' if s['inc'][0] < 90 else 'retrograde (i>90)') if m.astro[k] else '--'
            show_mp = bool(m.astro[k]) and np.isfinite(sig_i) and _eval_rule(an['report_true_mass'], dchi2=dchi2, sigma_i=sig_i,
                                                      sig_i_up=s['inc'][1], sig_i_lo=s['inc'][2],
                                                      i_contains_90=bool(ilo <= 90 <= ihi))
            row = {'planet': names[k], 'in_fits_table': tgt.get('in_fits_table', True), 'adopted': ad['adopted'], 'Delta_chi2': dchi2, 'chi2_AL_best': chi2_best,
                   'chi2_5par': chi2_null, 'dof': dof, 'chi2_nu': chi2nu, 'sigma_i': sig_i, 'sense_of_motion': sense,
                   'Mp_reported': show_mp,
                   'P(yr)': s['P_yr'], 'K': s['K'], 'e': s['e'], 'omega': s['omega'], 'Omega': s['Omega'],
                   'i': s['inc'], 'Tp-2450000': tuple([s['Tp'][0] - 2450000] + list(s['Tp'][1:])), 'M0': s['M0'],
                   'a': s['a'], 'a_star': s['astar'], 'alpha_mas': s['alpha_mas'], 'Msini': s['msini'],
                   'Mp': s['mp'], 'q': s['q'], 'f_i_gt_90': float(np.mean(o['inc'] > 90)) if m.astro[k] else np.nan}
            fit_rows.append(row)
            key = macro_key(names[k])
            for q in ('P(yr)', 'K', 'e', 'omega', 'Omega', 'i', 'Tp-2450000', 'M0', 'a', 'a_star', 'alpha_mas',
                      'Msini', 'Mp'):
                macros[(key, macro_key(q))] = _fmt(*row[q])
        for i in range(m.N):
            for j in range(i + 1, m.N):
                if m.astro[i] and m.astro[j]:
                    ci, cj = np.radians(D[i]['inc']), np.radians(D[j]['inc'])
                    dO = np.radians(D[i]['Omega'] - D[j]['Omega'])
                    phi = np.degrees(np.arccos(np.clip(np.cos(ci) * np.cos(cj) + np.sin(ci) * np.sin(cj) * np.cos(dO), -1, 1)))
                    macros[(macro_key(host), f'mutinc{i + 1}{j + 1}')] = _fmt(*pct(phi), nd=1)
        fp = vdir(tgt, 'flat_parallax')
        if os.path.exists(os.path.join(fp, 'DONE.json')):
            rf = Run(fp, burn)
            conv_entry(rf, host, 'flat_parallax', 'flat')
            Df = derived(rf)
            for k in range(m.N):
                if not m.astro[k]:
                    continue
                r = {'planet': names[k]}
                for q, lab in (('mp', 'Mp'), ('inc', 'i'), ('a', 'a')):
                    g, fl = pct(D[k][q]), pct(Df[k][q])
                    sg = 0.5 * (g[1] + g[2])
                    r[f'{lab}_gauss'] = g; r[f'{lab}_flat'] = fl; r[f'{lab}_shift_sigma'] = (fl[0] - g[0]) / sg
                pg, pf = pct(run.flat['ast_plx_mas']), pct(rf.flat['ast_plx_mas'])
                r['plx_gauss'] = pg; r['plx_flat'] = pf
                r['plx_shift_sigma'] = (pf[0] - pg[0]) / (0.5 * (pg[1] + pg[2]))
                flat_rows.append(r)
        dp = vdir(tgt, 'dr3_prior')
        if os.path.exists(os.path.join(dp, 'DONE.json')):
            rp = Run(dp, burn)
            conv_entry(rp, host, 'dr3_prior', 'run')
            Dp = derived(rp)
            for k in range(m.N):
                if not m.astro[k]:
                    continue
                r = {'planet': names[k]}
                for q, lab in (('mp', 'Mp'), ('inc', 'i'), ('a', 'a')):
                    fr, pr = pct(D[k][q]), pct(Dp[k][q])
                    sf = 0.5 * (fr[1] + fr[2]); sp = 0.5 * (pr[1] + pr[2])
                    r[f'{lab}_free'] = fr; r[f'{lab}_dr3prior'] = pr
                    r[f'{lab}_shift_sigma'] = (pr[0] - fr[0]) / sf
                    r[f'{lab}_unc_ratio_prior_over_free'] = sp / sf
                pf_, pp_ = parallax_posterior(run), parallax_posterior(rp)
                if pf_ is not None and pp_ is not None:
                    r['plx_free'] = pct(pf_); r['plx_dr3prior'] = pct(pp_)
                    r['plx_dr3'] = tgt.get('parallax_mas')
                prior_rows.append(r)
        nobs = (len(m.rv) if m.rv is not None else 0) + n_al
        allv = [('main', run)]
        for vname in (tgt.get('variants') or {}):
            vd = vdir(tgt, vname)
            if os.path.exists(os.path.join(vd, 'adopted.json')) or os.path.exists(os.path.join(vd, 'DONE.json')):
                _, rv_, _ = adoption(vd, host, vname)
                allv.append((vname, rv_))
        if len(allv) > 1:
            for vname, r_ in allv:
                ll = r_.max_lnl()
                kpar = r_.model.ndim + 5 * r_.model.has_ast + (r_.model.rv.ninst if r_.model.rv is not None else 0)
                dc, cb, _ = delta_chi2(r_)
                conv = [c for c in conv_rows if c['host'] == host and c['variant'] == vname]
                var_rows.append({'host': host, 'variant': vname, 'n_companions': r_.model.N, 'max_lnL': ll,
                                 'k': kpar, 'n_obs': nobs, 'BIC': kpar * np.log(nobs) - 2 * ll, 'AIC': 2 * kpar - 2 * ll,
                                 'Delta_chi2_ast': dc, 'chi2_AL_best': cb,
                                 'min_N_over_tau': min(c['N_over_tau'] for c in conv) if conv else np.nan})
        dv = cp.variant_dir(man, host, 'dr4_rv')
        if tgt.get('hip_id') and not dr4_rv and os.path.exists(os.path.join(dv, 'DONE.json')):
            rd = Run(dv, burn)
            conv_entry(rd, host, 'dr4_rv', 'run')
            Dd = derived(rd)
            dchi_d, _, _ = delta_chi2(rd)
            for k in range(m.N):
                r = {'planet': names[k], 'hip_id': tgt['hip_id']}
                for q, lab in (('mp', 'Mp'), ('inc', 'i'), ('msini', 'Msini'), ('P_yr', 'P(yr)'), ('e', 'e')):
                    a_, b_ = pct(D[k][q]), pct(Dd[k][q])
                    r[f'{lab}_hip_hgca_dr4_rv'] = a_; r[f'{lab}_dr4_rv'] = b_
                r['Delta_chi2_DR4_main'] = dchi2; r['Delta_chi2_DR4_dr4rv'] = dchi_d
                hip_rows.append(r)
                macros[(macro_key(names[k]), 'Mpdrfour')] = _fmt(*pct(Dd[k]['mp']))
                macros[(macro_key(names[k]), 'idrfour')] = _fmt(*pct(Dd[k]['inc']))
        fv = vdir(tgt, 'astrometry_forced')
        if tgt.get('astrometry_forced') and os.path.exists(os.path.join(fv, 'DONE.json')):
            rf_ = Run(fv, burn)
            conv_entry(rf_, host, 'astrometry_forced', 'run')
            cv = conv_rows[-1]
            Df = derived(rf_)
            pn = tgt.get('planet_names') or list(LETTERS[:m.N])
            for lt in tgt['astrometry_forced']:
                k = pn.index(lt)
                ii = Df[k]['inc'][np.isfinite(Df[k]['inc'])]
                si = pct(ii); p16, p84 = np.percentile(ii, [15.865, 84.135])
                mp = Df[k]['mp']
                crit = {'converged (N/tau >= %g)' % fa_ntau: cv['N_over_tau'] >= fa_ntau,
                        'stable ln p (|drift| < %g)' % fa_drift: abs(cv['plateau_drift_median']) < fa_drift,
                        'sigma_i up and down < %g deg' % fa_sig: si[1] < fa_sig and si[2] < fa_sig,
                        '68%% width of i < %g x prior width' % fa_width: (p84 - p16) < fa_width * PRIOR_W68}
                ok = all(crit.values())
                m95 = float(np.percentile(mp, 95))
                row = {'planet': f'{host} {lt}', 'i': si, 'i_68_width': p84 - p16, 'Mp': pct(mp), 'M95_upper': m95,
                       'Msini': pct(Df[k]['msini']), 'N_over_tau': cv['N_over_tau'],
                       'plateau_drift': cv['plateau_drift_median'], **crit,
                       'decision': 'quote Mp' if ok else 'Msini only, Mp < M95'}
                forced_rows.append(row)
                key = macro_key(f'{host} {lt}')
                macros[(key, 'Mpforced')] = _fmt(*pct(mp)) if ok else '--'
                macros[(key, 'Mninetyfive')] = f'{m95:.3g}'
        ro = cp.variant_dir(man, host, 'rv_only')
        if os.path.exists(os.path.join(ro, 'DONE.json')):
            rr = Run(ro, burn)
            conv_entry(rr, host, 'rv_only', 'run')
            Dr = derived(rr)
            for k in range(rr.model.N):
                rvo_rows.append({'planet': f'{host} {LETTERS[k]}', 'P(d)': pct(Dr[k]['P_d']), 'K': pct(Dr[k]['K']),
                                 'e': pct(Dr[k]['e']), 'omega': pct(Dr[k]['omega'], circ=True),
                                 'Msini': pct(Dr[k]['msini']), 'a': pct(Dr[k]['a']),
                                 'jitter': pct(rr.flat['jit_rv']) if 'jit_rv' in rr.flat else None})
        if figures:
            from .plotting import all_figures
            fd = os.path.join(out, 'figures', cp.slug(host))
            os.makedirs(fd, exist_ok=True)
            m.cfg.setdefault('plot', {}).update(sky_draws=True, sky_orbit_label='MAP Orbit', sky_barycenter_in_legend=True)
            try:
                if figures == 'sky':
                    import numpy as _np
                    from .plotting import sky_orbit, style
                    style()
                    if m.has_ast:
                        b_ = int(_np.nanargmax(run.flat['lnp']))
                        tg = cp.slug(host)
                        sky_orbit(m, run.flat, b_, os.path.join(fd, f'{tg}_sky_orbit'))
                else:
                    all_figures(m, run.flat, fd, cp.slug(host))
            except Exception:
                import traceback
                log(f'{host}: figures failed:\n' + traceback.format_exc())
        log(f'{host}: adopted {ad["adopted"]}, Delta chi2 = {dchi2:.1f}')

    q = float(an.get('injection_interval', 95))
    for sim in (man['simulations'] if sims else []):
        vd = cp.variant_dir(man, sim['host'], f'sim_{cp.slug(sim["run"])}')
        if not os.path.exists(os.path.join(vd, 'adopted.json')) and not os.path.exists(os.path.join(vd, 'DONE.json')):
            continue
        ad, run, _ = adoption(vd, sim['host'], f'sim_{sim["run"]}')
        D = derived(run)
        dchi2, _, _ = delta_chi2(run)
        o = D[0]
        Pi, ii, Mi = interval(o['P_d'], q), interval(o['inc'], q), interval(o['mp'], q)
        tr = sim.get('truth') or {}
        r = {'run': sim['run'], 'host': sim['host'], 'kind': sim.get('kind', 'injection'), 'Delta_chi2': dchi2,
             'P95': Pi, 'i95': ii, 'M95_interval': Mi, 'M95_upper': float(np.percentile(o['mp'], q)),
             'P_med': np.median(o['P_d']), 'i_med': np.median(o['inc']), 'M_med': np.median(o['mp']), **tr}
        if r['kind'] == 'null':
            r['pass'] = bool(dchi2 < an['detection_dchi2'] and ii[0] <= 90 <= ii[1])
        else:
            inside = lambda v, iv: v is None or iv[0] <= v <= iv[1]
            r['pass'] = bool(dchi2 > an['detection_dchi2'] and inside(tr.get('P_days'), Pi)
                             and inside(tr.get('inc_deg'), ii) and inside(tr.get('msec_mjup'), Mi))
        sim_rows.append(r)

    parts = dict(adopt_rows=adopt_rows, conv_rows=conv_rows, conv_par=conv_par, fit_rows=fit_rows,
                 star_rows=star_rows, flat_rows=flat_rows, prior_rows=prior_rows, var_rows=var_rows, rvo_rows=rvo_rows, sim_rows=sim_rows,
                 hip_rows=hip_rows, forced_rows=forced_rows, macros=macros)
    if _collect:
        return parts
    if hosts is not None:
        log('--only: tables not rewritten (they would hold only these systems)')
        return out
    return _write_outputs(out, parts, log)


def _analyse_parallel(man_path, man, figures, log, dr4_rv, workers, hosts):
    import concurrent.futures as cf
    import multiprocessing as mp
    for v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS',
              'VECLIB_MAXIMUM_THREADS', 'BLIS_NUM_THREADS'):
        os.environ[v] = '1'
    tl = [t['host'] for t in man['targets'] if hosts is None or t['host'] in hosts or cp.slug(t['host']) in hosts]
    tasks = [(man_path, figures, dr4_rv, [h], False) for h in tl]
    if hosts is None:
        tasks.append((man_path, False, dr4_rv, [], True))
    res = [None] * len(tasks)
    log(f'analysing {len(tl)} systems with {workers} workers' + (' (with figures)' if figures else ''))
    with cf.ProcessPoolExecutor(max_workers=workers, mp_context=mp.get_context('spawn')) as ex:
        futs = {ex.submit(_analyse_part, t): i for i, t in enumerate(tasks)}
        for f in cf.as_completed(futs):
            i = futs[f]
            r, text, err = f.result()
            if text.strip():
                log(text.rstrip())
            if err:
                log('FAILED ' + err)
            res[i] = r
    keys = ['adopt_rows', 'conv_rows', 'conv_par', 'fit_rows', 'star_rows', 'flat_rows', 'prior_rows', 'var_rows', 'rvo_rows',
            'sim_rows', 'hip_rows', 'forced_rows']
    parts = {k: [] for k in keys}
    parts['macros'] = {}
    for r in res:
        if r is None:
            continue
        for k in keys:
            parts[k].extend(r[k])
        parts['macros'].update(r['macros'])
    out = os.path.join(man['_root'], 'analysis_dr4_rv' if dr4_rv else 'analysis')
    os.makedirs(out, exist_ok=True)
    if hosts is not None:
        log('--only: tables not rewritten (they would hold only these systems)')
        return out
    return _write_outputs(out, parts, log)


def _write_outputs(out, parts, log):
    adopt_rows, conv_rows, conv_par, fit_rows = parts['adopt_rows'], parts['conv_rows'], parts['conv_par'], parts['fit_rows']
    star_rows, flat_rows, var_rows, rvo_rows = parts['star_rows'], parts['flat_rows'], parts['var_rows'], parts['rvo_rows']
    prior_rows = parts.get('prior_rows', [])
    sim_rows, hip_rows, forced_rows, macros = parts['sim_rows'], parts['hip_rows'], parts['forced_rows'], parts['macros']
    flatfmt = lambda rows: [{k: (';'.join(f'{x:.6g}' for x in v) if isinstance(v, tuple) else v) for k, v in r.items()}
                            for r in rows]
    for name, rows in (('adoption', adopt_rows), ('convergence', conv_rows), ('convergence_params', conv_par),
                       ('fits', fit_rows), ('stars', star_rows), ('flat_parallax', flat_rows), ('parallax_prior_test', prior_rows), ('variants', var_rows),
                       ('rv_only', rvo_rows), ('simulations', sim_rows), ('hip_vs_dr4', hip_rows),
                       ('forced_astrometry', forced_rows)):
        _write_csv(os.path.join(out, f'{name}.csv'), flatfmt(rows))
    _tex_fits(os.path.join(out, 'fits_table.tex'), fit_rows)
    _tex_stars2(os.path.join(out, 'stars2_table.tex'), star_rows)
    _tex_generic(os.path.join(out, 'flat_parallax.tex'), flat_rows,
                 ['planet', 'Mp_gauss', 'Mp_flat', 'Mp_shift_sigma', 'i_gauss', 'i_flat', 'i_shift_sigma',
                  'plx_gauss', 'plx_flat', 'plx_shift_sigma'])
    _tex_generic(os.path.join(out, 'variants.tex'), var_rows,
                 ['host', 'variant', 'n_companions', 'max_lnL', 'k', 'BIC', 'Delta_chi2_ast', 'min_N_over_tau'])
    _tex_generic(os.path.join(out, 'rv_only.tex'), rvo_rows, ['planet', 'P(d)', 'K', 'e', 'omega', 'Msini', 'a'])
    _tex_generic(os.path.join(out, 'hip_vs_dr4.tex'), hip_rows,
                 ['planet', 'Mp_hip_hgca_dr4_rv', 'Mp_dr4_rv', 'i_hip_hgca_dr4_rv', 'i_dr4_rv', 'Delta_chi2_DR4_main'])
    _tex_generic(os.path.join(out, 'forced_astrometry.tex'), forced_rows,
                 ['planet', 'Msini', 'i', 'Mp', 'M95_upper', 'N_over_tau', 'decision'])
    _tex_generic(os.path.join(out, 'simulations.tex'), sim_rows,
                 ['run', 'kind', 'Delta_chi2', 'P95', 'i95', 'M95_interval', 'M95_upper', 'pass'])
    _tex_generic(os.path.join(out, 'convergence.tex'), conv_rows,
                 ['host', 'variant', 'run', 'tau_max_steps', 'N_over_tau', 'N_eff', 'acceptance'])
    with open(os.path.join(out, 'numbers.tex'), 'w') as f:
        f.write('% generated by olivia campaign analyse; usage: \\odr{HD111232b}{Mp}\n'
                '\\makeatletter\n\\newcommand{\\odr}[2]{\\@ifundefined{odr@#1@#2}{\\textbf{??}}{\\csname odr@#1@#2\\endcsname}}\n')
        for (a, b), v in sorted(macros.items()):
            f.write(f'\\expandafter\\def\\csname odr@{a}@{b}\\endcsname{{{v}}}\n')
        n_adopt_hi = sum(r['adopted'] == 'run_hi' for r in adopt_rows if r['variant'] == 'main')
        f.write(f'\\def\\odrNsystems{{{sum(r["variant"] == "main" for r in adopt_rows)}}}\n'
                f'\\def\\odrNadoptedHi{{{n_adopt_hi}}}\n\\makeatother\n')
    log(f'wrote tables to {out}')
    return out


def _cell(v):
    if isinstance(v, tuple) and len(v) == 3:
        return _fmt(*v)
    if isinstance(v, tuple) and len(v) == 2:
        return f'[{v[0]:.4g}, {v[1]:.4g}]'
    if isinstance(v, (bool, np.bool_)):
        return 'yes' if v else 'no'
    if isinstance(v, (float, np.floating)):
        return '--' if not np.isfinite(v) else f'{v:.4g}'
    return '--' if v is None else str(v)


def _tex_generic(path, rows, cols):
    if not rows:
        return
    with open(path, 'w') as f:
        f.write('\\begin{tabular}{' + 'l' * len(cols) + '}\n\\hline\n')
        f.write(' & '.join(c.replace('_', '\\_') for c in cols) + ' \\\\\n\\hline\n')
        for r in rows:
            f.write(' & '.join(_cell(r.get(c)) for c in cols) + ' \\\\\n')
        f.write('\\hline\n\\end{tabular}\n')


def _tex_fits(path, rows):
    cols = ['P(yr)', 'K', 'e', 'omega', 'Omega', 'i', 'Tp-2450000', 'M0', 'a', 'Msini', 'Mp']
    with open(path, 'w') as f:
        f.write('% Planet & P (yr) & K (m/s) & e & omega & Omega & i & Tp-2450000 & M0 & a (au) & Msini & Mp & '
                'sigma_i & Delta chi2\n')
        for r in rows:
            if not r.get('in_fits_table', True):
                continue
            cells = [r['planet']]
            for c in cols:
                v = r[c]
                if c == 'Mp' and not r['Mp_reported']:
                    cells.append('--')
                elif c in ('Omega', 'i', 'Mp') and not np.isfinite(v[0]):
                    cells.append('--')
                else:
                    cells.append(_fmt(*v))
            cells.append('--' if not np.isfinite(r['sigma_i']) else f'{r["sigma_i"]:.1f}')
            cells.append(f'{r["Delta_chi2"]:.1f}')
            f.write(' & '.join(cells) + ' \\\\\n')


def _tex_stars2(path, rows):
    with open(path, 'w') as f:
        for r in rows:
            p = r['plx']
            plx = f'${p[0]:.3f}\\pm{p[1]:.3f}$' if p else '--'
            pf = r.get('plx_fit')
            plxf = _fmt(*pf, nd=3) if pf else '--'
            f.write(f'{r["host"]} & {_fmt(*r["mstar"], nd=3)} & {plxf} & {plx} & '
                    f'{r["G"] if r["G"] is not None else "--"} \\\\\n')
