import warnings
import numpy as np
from scipy.linalg import cho_factor, cho_solve
from .astrometry import SkyFrame, FrameRotation, linearize, linear_5p, fit_exact, al_exact, ALSet
from .orbit import PlanetSet, PLANET_KEYS
from .constants import jyear_to_jd, JULIAN_YEAR_D, A_V, MAS2RAD, AU_PER_DAY_MS, JD_ORVARA_REF
from .hgca import HGCAModel, LABELS as HGCA_LABELS

LN2PI = np.log(2 * np.pi)


class JointModel:
    def __init__(self, cfg, rv=None, gaia=None, hip=None, hgca_row=None, verbose=True, layout=None):
        self.cfg = cfg
        mc = cfg['model']
        self.nbody = str(mc.get('interactions', 'keplerian')).lower() in ('nbody', 'n-body', 'interacting')
        self.nb_cfg = cfg.get('nbody') or {}
        self.last_stable = True
        self.N = int(mc['nplanets'])
        self.verbose = verbose
        self.rv = rv if (rv is not None and len(rv)) else None
        self.gaia = gaia if (gaia is not None and mc['gaia'].get('use', True)) else None
        self.hip = hip if (hip is not None and mc['hip'].get('use', True)) else None
        if self.gaia is None and self.hip is None and self.rv is None:
            raise ValueError('no data')
        self.sets = []
        for al, key in ((self.gaia, 'gaia'), (self.hip, 'hip')):
            if al is not None:
                al.sig0 = al.sig * float(mc[key].get('err_scale', 1.0))
                al.key = key
                self.sets.append(al)
        self.has_ast = len(self.sets) > 0
        self.t_ref = jyear_to_jd(mc['reference_epoch_jyear'])
        vr = cfg['star'].get('radial_velocity_kms')
        self.vr_source = 'config'
        if vr is None and hgca_row is not None and np.isfinite(hgca_row.get('radial_velocity') or np.nan):
            vr, self.vr_source = float(hgca_row['radial_velocity']), 'HGCA (Gaia)'
        if vr is None:
            vr, self.vr_source = 0.0, 'none given: perspective acceleration ignored'
        vr = float(vr)
        self.vr = vr
        if self.has_ast:
            tan = self.gaia.tangent if self.gaia is not None else self.hip.tangent
            self.sky = SkyFrame(tan[0], tan[1], self.t_ref, vr, mc.get('light_time', True))
        fr = mc['hip'].get('frame_rotation') or {}
        self.rot = FrameRotation(fr.get('eps0_mas', (0, 0, 0)), fr.get('omega_mas_yr', (0, 0, 0)),
                                 jyear_to_jd(fr.get('epoch_jyear', 1991.25))) if self.hip is not None else None
        pp = cfg['star'].get('parallax_prior_mas')
        p0 = cfg['star'].get('parallax_mas')
        kind = str(mc.get('parallax_prior', 'gaussian' if p0 else 'flat')).lower()
        self.plx_prior = tuple(pp) if pp else (tuple(p0) if (p0 and kind == 'gaussian') else None)
        self.plx_fixed = float(p0[0]) if (p0 and str(mc.get('orbit_parallax', 'fixed' if p0 else 'fitted')).lower()
                                          == 'fixed') else None
        self.hgca_mode = (mc.get('hgca') or {}).get('mode', 'check') if hgca_row is not None else 'off'
        self.hgca_row = hgca_row
        self.hgca = None
        if self.rv is not None:
            self.t_trend = float(mc.get('rv_trend_ref_jd') or np.round(np.median(self.rv.t), 0))
            self._tau_rv = (self.rv.t - self.t_trend) / JULIAN_YEAR_D
        self._decide_astrometry()
        self._decide_geometry(layout)
        self._build_params()
        if self.has_ast:
            self.g_ref = self._initial_g()
            self._setup_astrometry()
        self._setup_rv()

    def _decide_astrometry(self):
        P = self.cfg.get('planets') or []
        thr = float(self.cfg['model'].get('astro_auto_threshold', 0.25))
        self.astro = []
        self.astro_reason = []
        sig = min(np.median(al.sig0) for al in self.sets) if self.has_ast else np.inf
        plx = None
        if self.gaia is not None:
            plx = linear_5p(self.gaia, self.t_ref)[0][2]
        elif self.hip is not None:
            plx = self.hip.meta['solution']['Plx']
        order = np.argsort([g.get('P_days', 0) for g in P]) if len(P) == self.N else range(self.N)
        guesses = [P[i] for i in order] if len(P) == self.N else [{} for _ in range(self.N)]
        mint = self.cfg['star']['mpri'][0]
        for g in guesses:
            mode = g.get('astrometry', 'auto')
            if not self.has_ast:
                self.astro.append(False); self.astro_reason.append('no astrometry'); continue
            if 'P_days' in g and 'K_ms' in g:
                from .orbit import elements_from_rv
                el = elements_from_rv(mint, g['P_days'], g['K_ms'], max(g.get('e', 0.1), 1e-4), 0.0, 0.0, np.pi / 2, 0.0)
                alpha = el[0] / (mint + el[0]) * el[1] * plx
                mint += el[0]
            else:
                alpha = np.nan
            if mode == 'auto':
                use = not (np.isfinite(alpha) and alpha < thr * sig)
                why = f'auto: alpha_min = {alpha * 1e3:.1f} uas vs {thr:g} x sigma_AL = {thr * sig * 1e3:.1f} uas'
            else:
                use = bool(mode)
                why = f'set in config (alpha_min = {alpha * 1e3:.1f} uas)'
            self.astro.append(use); self.astro_reason.append(why)
        self.astro = np.array(self.astro, bool)
        self.lam_ref_jd = float(self.cfg['model'].get('lambda_ref_jd') or
                                (np.round(np.median(self.rv.t), 1) if self.rv is not None else self.t_ref))
        self.p_ranges = [g.get('P_range_days') for g in guesses]
        self.e_max = [g.get('e_max', self.cfg['priors']['ecc_max']) for g in guesses]
        glob = self.cfg['model'].get('inclination_range_deg') or [0, 180]
        self.inc_ranges = [np.radians(g.get('inc_range_deg') or glob) for g in guesses]

    def _decide_geometry(self, layout=None):
        N = self.N
        if layout is not None:
            own, src, astro = layout
            self.own_geom = np.array(own, bool); self.geom_src = np.array(src, int); self.astro = np.array(astro, bool)
            return
        if not self.nbody or N == 0:
            self.own_geom = self.astro.copy(); self.geom_src = np.arange(N)
            return
        mode = str(self.nb_cfg.get('geometry', 'auto')).lower()
        first = int(np.argmax(self.astro)) if self.astro.any() else 0
        if mode == 'free':
            own = np.ones(N, bool)
        elif mode == 'coplanar':
            own = np.zeros(N, bool); own[first] = True
        else:
            own = self.astro.copy(); own[first] = True
        self.own_geom = own
        self.geom_src = np.array([k if own[k] else first for k in range(N)])
        for k in range(N):
            if not own[k]:
                self.astro_reason[k] = f'N-body: coplanar with companion {first + 1}; ' + self.astro_reason[k]
        self.astro = np.ones(N, bool)

    @property
    def layout(self):
        return self.own_geom.copy(), self.geom_src.copy(), self.astro.copy()

    def _build_params(self):
        P = self.cfg['priors']
        sp = []
        m, s = self.cfg['star']['mpri']
        sp.append(dict(name='mpri', lo=1e-3, hi=1e3, prior='gauss' if s else 'logflat', mu=m, sig=s))
        Pb = P.get('period_days_bounds', [0.1, 1e7])
        Kb = P.get('K_ms_bounds', [1e-3, 1e5])
        self.pidx = []
        for k in range(self.N):
            lo, hi = self.p_ranges[k] if self.p_ranges[k] else Pb
            blk = [dict(name=f'P{k}', lo=lo, hi=hi, prior='logflat'),
                   dict(name=f'K{k}', lo=Kb[0], hi=Kb[1], prior='logflat'),
                   dict(name=f'esino{k}', lo=-1, hi=1, prior='uniform'),
                   dict(name=f'ecoso{k}', lo=-1, hi=1, prior='uniform')]
            if self.own_geom[k]:
                ilo, ihi = (self.inc_ranges[k] if k < len(self.inc_ranges) else (0.0, np.pi))
                blk += [dict(name=f'inc{k}', lo=max(0.0, float(ilo)), hi=min(np.pi, float(ihi)), prior='sin' if P.get('inclination', 'sin') == 'sin' else 'uniform'),
                        dict(name=f'asc{k}', lo=-np.pi, hi=3 * np.pi, prior='uniform')]
            blk.append(dict(name=f'lam{k}', lo=-np.pi, hi=3 * np.pi, prior='uniform'))
            self.pidx.append(list(range(len(sp), len(sp) + len(blk))))
            sp += blk
        self.njit_rv = 0
        if self.rv is not None:
            names = ['jit_rv'] if self.cfg['model']['rv_jitter'] == 'shared' else [f'jit_rv_{n}' for n in self.rv.names]
            for n in names:
                sp.append(dict(name=n, lo=P['rv_jitter_ms'][0], hi=P['rv_jitter_ms'][1], prior='logflat'))
            self.njit_rv = len(names)
            tr = self.cfg['model'].get('rv_trend', 'none')
            if tr in ('linear', 'quadratic'):
                sp.append(dict(name='rv_dvdt', lo=P['rv_trend'][0], hi=P['rv_trend'][1], prior='uniform'))
            if tr == 'quadratic':
                sp.append(dict(name='rv_d2vdt2', lo=P['rv_curv'][0], hi=P['rv_curv'][1], prior='uniform'))
        for al in self.sets:
            if self.cfg['model'][al.key].get('fit_jitter'):
                sp.append(dict(name=f'jit_{al.key}', lo=P['ast_jitter_mas'][0], hi=P['ast_jitter_mas'][1], prior='logflat'))
        self.spec = sp
        self.names = [p['name'] for p in sp]
        self.ndim = len(sp)
        self.idx = {n: i for i, n in enumerate(self.names)}
        self.lo = np.array([p['lo'] for p in sp]); self.hi = np.array([p['hi'] for p in sp])
        self.j0 = self.idx.get('jit_rv', self.idx.get(f'jit_rv_{self.rv.names[0]}') if self.rv is not None else None)
        pr = P.get('period_days')
        self.period_prior = pr if pr else None
        self.prior_kind = P.get('mass_prior', 'orvara')

    def orvara(self, theta):
        theta = np.asarray(theta, float)
        mpri = theta[0]
        pl = np.empty((self.N, 7))
        q = np.empty(self.N)
        mint = mpri
        for k in range(self.N):
            b = theta[self.pidx[k]]
            P_d, K, es, ec = b[0], b[1], b[2], b[3]
            if self.own_geom[k]:
                inc, asc, lam = b[4], b[5], b[6]
            elif self.geom_src[k] != k:
                bs = theta[self.pidx[self.geom_src[k]]]
                inc, asc, lam = bs[4], bs[5], b[4]
            else:
                inc, asc, lam = np.pi / 2, 0.0, b[4]
            e = es * es + ec * ec
            w = np.arctan2(es, ec)
            P_yr = P_d / 365.25
            bq = K * np.sqrt(max(1 - e * e, 1e-300)) * P_d / (2 * np.pi * abs(np.sin(inc)) * AU_PER_DAY_MS)
            f = (bq / P_yr ** (2.0 / 3.0)) ** 3
            m = (f * mint ** 2) ** (1.0 / 3.0)
            for _ in range(30):
                g = m ** 3 - f * (mint + m) ** 2
                dm = g / (3 * m * m - 2 * f * (mint + m))
                m -= dm
                if abs(dm) < 1e-15 * m:
                    break
            with np.errstate(invalid='ignore'):
                sau = (P_yr ** 2 * (mint + m)) ** (1.0 / 3.0)
            lam10 = lam - 2 * np.pi * (self.lam_ref_jd - JD_ORVARA_REF) / P_d
            pl[k] = (m, sau, es, ec, inc, asc, lam10)
            q[k] = m / (mint + m)
            mint += m
        return mpri, pl, q

    def planets(self, theta):
        mpri, pl, _ = self.orvara(theta)
        ps = PlanetSet(mpri, pl)
        ps.astro = self.astro
        return ps

    def theta_from_orvara(self, mpri, pl, jit=3.0):
        ps = PlanetSet(mpri, pl)
        th = np.zeros(self.ndim)
        th[0] = mpri
        order = np.argsort(ps.per_d)
        for k, i in enumerate(order):
            lam_ref = pl[i, 6] + 2 * np.pi * (self.lam_ref_jd - JD_ORVARA_REF) / ps.per_d[i]
            lam_ref = lam_ref % (2 * np.pi)
            vals = [ps.per_d[i], ps.K[i], pl[i, 2], pl[i, 3]]
            if self.own_geom[k]:
                vals += [pl[i, 4], pl[i, 5] % (2 * np.pi)]
            th[self.pidx[k]] = vals + [lam_ref]
        if self.j0 is not None:
            th[self.j0:self.j0 + self.njit_rv] = jit
        return th

    def blob_names(self):
        n = []
        if self.has_ast:
            n += ['ast_dra_mas', 'ast_ddec_mas', 'ast_plx_mas', 'ast_pmra_masyr', 'ast_pmdec_masyr']
            n += [f'chi2_{al.key}' for al in self.sets]
        if self.rv is not None:
            n += [f'rv_offset_{nm}' for nm in self.rv.names] + ['chi2_rv']
        if self.hgca_mode != 'off' and self.has_ast:
            n += ['chi2_hgca'] + [f'hgca_model_{l}' for l in HGCA_LABELS]
        return n

    def _initial_g(self):
        if self.gaia is not None:
            x, _ = linear_5p(self.gaia, self.t_ref)
            g, _ = fit_exact(self.sky, [self.gaia], x, self.rot, prior=self.plx_prior)
        else:
            s = self.hip.meta['solution']
            dt = (self.t_ref - self.hip.t.mean()) / JULIAN_YEAR_D
            g0 = np.array([s['pm_RA'] * dt, s['pm_DE'] * dt, s['Plx'], s['pm_RA'], s['pm_DE']])
            g, _ = fit_exact(self.sky, [self.hip], g0, self.rot, prior=self.plx_prior)
        return g

    def _setup_astrometry(self):
        parts = [linearize(self.sky, self.g_ref, al, self.rot) for al in self.sets]
        self.a_w = np.concatenate([al.w for al in self.sets])
        self.a_m0 = np.concatenate([p[0] for p in parts])
        self.a_J = np.vstack([p[1] for p in parts])
        self.a_cx = np.concatenate([p[2] for p in parts])
        self.a_cy = np.concatenate([p[3] for p in parts])
        self.a_temit = np.concatenate([p[4] for p in parts])
        self.a_sig0 = np.concatenate([al.sig0 for al in self.sets])
        self.a_set = np.concatenate([np.full(len(al), i) for i, al in enumerate(self.sets)])
        self.a_jit_fixed = np.concatenate([np.full(len(al), float(self.cfg['model'][al.key].get('jitter_mas', 0.0)))
                                           for al in self.sets])
        self.a_jit_free = [self.idx.get(f'jit_{al.key}') for al in self.sets]
        self.plx_ref = self.plx_fixed if getattr(self, 'plx_fixed', None) else float(self.g_ref[2])
        self.hgca = None
        if self.hgca_mode != 'off' and (self.gaia is None or self.hip is None):
            if self.hgca_mode == 'likelihood':
                raise ValueError('the HGCA model needs both the Gaia epochs and the Hipparcos IAD (for the scan geometry)')
            warnings.warn('HGCA check skipped: it needs both the Gaia DR4 epochs and the Hipparcos IAD')
            self.hgca_mode = 'off'
        if self.hgca_mode != 'off':
            self.hgca = HGCAModel(self.hgca_row, self.sky, self.hip, self.gaia, self.g_ref)
            off = 0
            for al in self.sets:
                if al.key == 'gaia':
                    self._hg_gaia_idx = off + np.where(self.hgca.gaia_sel)[0]
                if al.key == 'hip':
                    self._hg_hip_idx = off + np.arange(len(al))
                off += len(al)
            self.h_A = self.hgca.Linv @ self.hgca.H
        self._fixed_sig = all(i is None for i in self.a_jit_free)
        if self._fixed_sig:
            sig = np.sqrt(self.a_sig0 ** 2 + self.a_jit_fixed ** 2)
            self._prep_normal(sig)

    def _prep_normal(self, sig):
        A = self.a_J / sig[:, None]
        rows = [A]
        if self.hgca_mode == 'likelihood':
            rows.append(self.h_A)
        if self.plx_prior is not None:
            rows.append(np.array([[0, 0, 1.0 / self.plx_prior[1], 0, 0]]))
        Afull = np.vstack(rows)
        Nm = Afull.T @ Afull
        self._cho = cho_factor(Nm)
        self._logdetN = 2 * np.sum(np.log(np.diag(self._cho[0])))
        self._A = A
        self._sig = sig
        self._sumlogsig = np.sum(np.log(sig))

    def relinearize(self, theta):
        if not self.has_ast:
            return
        ps = self.planets(theta)
        sig = self._sigmas(theta)
        sets, oxy = [], []
        off = 0
        for al in self.sets:
            n = len(al)
            te = self.a_temit[off:off + n]
            dra, ddec = self._offsets(ps, te)
            s = al.subset(np.ones(n, bool)); s.sig = sig[off:off + n]
            sets.append(s); oxy.append((dra * self.plx_ref, ddec * self.plx_ref))
            off += n
        g, _ = fit_exact(self.sky, sets, self.g_ref, self.rot, oxy, prior=self.plx_prior)
        self.g_ref = g
        self._setup_astrometry()
        self._setup_rv()

    def linearization_error(self, theta):
        if not self.has_ast:
            return 0.0
        ll, b = self.log_like(theta, blobs=True)
        g = b[:5]
        ps = self.planets(theta)
        dra, ddec = self._offsets(ps, self.a_temit)
        lin = self.a_m0 + self.a_J @ (g - self.g_ref) + self.plx_ref * (self.a_cx * dra + self.a_cy * ddec)
        ex = []
        off = 0
        for al in self.sets:
            n = len(al)
            oxy = (dra[off:off + n] * float(g[2]), ddec[off:off + n] * float(g[2]))
            ex.append(al_exact(self.sky, g, al, self.rot, oxy)); off += n
        return float(np.max(np.abs(np.concatenate(ex) - lin)))

    def _setup_rv(self):
        if self.rv is None:
            return
        self.sa_term = np.zeros(len(self.rv))
        self.sa_rate = 0.0
        if self.has_ast:
            mu = np.hypot(self.g_ref[3], self.g_ref[4])
            self.sa_rate = 1e3 * A_V * mu / self.g_ref[2] * mu * MAS2RAD
            unc = ~self.rv.sa_corrected[self.rv.inst]
            self.sa_term = np.where(unc, self.sa_rate * self._tau_rv, 0.0)

    def motion(self, ps, t_ast=None, t_rv=None):
        ta = np.zeros(0) if t_ast is None else np.asarray(t_ast, float)
        tr = np.zeros(0) if t_rv is None else np.asarray(t_rv, float)
        if self.nbody and ps.n:
            from .nbody import NBody
            nc = self.nb_cfg
            nb = NBody(ps, self.lam_ref_jd, integrator=nc.get('integrator', 'whfast'), epsilon=nc.get('epsilon', 1e-9),
                       dt_frac=nc.get('dt_frac', 0.005), unbound_check=nc.get('unbound_check', True))
            x, y, v = nb.evolve(np.r_[ta, tr])
            self.last_stable = nb.stable
            n = len(ta)
            return x[:n], y[:n], v[n:]
        self.last_stable = True
        dra = np.zeros_like(ta); ddec = np.zeros_like(ta); rv = np.zeros_like(tr)
        for i in range(ps.n):
            if len(ta) and ps.astro[i]:
                o = ps.offsets_rv(i, ta, need_rv=False)
                dra += o['dra']; ddec += o['ddec']
            if len(tr):
                rv += ps.offsets_rv(i, tr, need_ast=False)['rv']
        return dra, ddec, rv

    def _offsets(self, ps, t):
        dra, ddec, _ = self.motion(ps, t, None)
        return dra, ddec

    def chi2_set_refit(self, key='gaia', theta=None, jit_theta=None):
        keys = [al.key for al in self.sets]
        if key not in keys:
            return np.nan
        msk = self.a_set == keys.index(key)
        r = (self.a_w - self.a_m0)[msk]
        if theta is not None:
            dra, ddec, _ = self.motion(self.planets(np.asarray(theta, float)), self.a_temit, None)
            r = r - self.plx_ref * (self.a_cx * dra + self.a_cy * ddec)[msk]
        if self._fixed_sig:
            sig = self._sig[msk]
        else:
            tj = theta if theta is not None else jit_theta
            if tj is None:
                raise ValueError('chi2_set_refit: the astrometric jitter is a free parameter; pass theta or jit_theta')
            sig = self._sigmas(np.asarray(tj, float))[msk]
        A = self.a_J[msk] / sig[:, None]
        y = r / sig
        N = A.T @ A
        b = A.T @ y
        if self.plx_prior is not None:
            yp = (self.plx_prior[0] - self.g_ref[2]) / self.plx_prior[1]
            N[2, 2] += 1.0 / self.plx_prior[1] ** 2
            b = b + np.array([0, 0, yp / self.plx_prior[1], 0, 0])
        dg = np.linalg.solve(N, b)
        res = y - A @ dg
        return float(res @ res)

    def chi2_al_null(self, jit_theta=None):
        return {al.key: self.chi2_set_refit(al.key, jit_theta=jit_theta) for al in self.sets}

    def rv_orbit(self, theta, t):
        return self.motion(self.planets(theta), None, t)[2]

    def _sigmas(self, theta):
        jit = self.a_jit_fixed.copy()
        for i, j in enumerate(self.a_jit_free):
            if j is not None:
                jit[self.a_set == i] = theta[j]
        return np.sqrt(self.a_sig0 ** 2 + jit ** 2)

    def restrict_inclination(self, k, lo_rad, hi_rad):
        i = self.idx[f'inc{k}']
        self.lo = self.lo.copy(); self.hi = self.hi.copy()
        self.lo[i] = max(self.lo[i], lo_rad); self.hi[i] = min(self.hi[i], hi_rad)

    def log_prior(self, theta):
        theta = np.asarray(theta, float)
        if np.any(theta < self.lo) or np.any(theta > self.hi):
            return -np.inf
        lp = 0.0
        for k, p in enumerate(self.spec):
            x = theta[k]
            if p['prior'] == 'logflat':
                lp -= np.log(x)
            elif p['prior'] == 'gauss':
                lp -= 0.5 * ((x - p['mu']) / p['sig']) ** 2
            elif p['prior'] == 'sin':
                lp += np.log(np.sin(x))
        for k in range(self.N):
            b = theta[self.pidx[k]]
            if b[2] ** 2 + b[3] ** 2 >= self.e_max[k]:
                return -np.inf
            if k and b[0] <= theta[self.pidx[k - 1][0]]:
                return -np.inf
        mpri, pl, q = self.orvara(theta)
        mb = self.cfg['priors']['msec_msun']
        if np.any(pl[:, 0] < mb[0]) or np.any(pl[:, 0] > mb[1]) or not np.all(np.isfinite(pl)):
            return -np.inf
        if self.prior_kind == 'orvara':
            lp -= np.sum(np.log(1.5 - q))
        if self.period_prior:
            for k, pr in enumerate(self.period_prior):
                if pr:
                    lp -= 0.5 * ((theta[self.pidx[k][0]] - pr[0]) / pr[1]) ** 2
        return lp

    def log_like(self, theta, blobs=False):
        theta = np.asarray(theta, float)
        ps = self.planets(theta)
        if not np.all(np.isfinite(ps.per_d)) or np.any(ps.per_d <= 0) or not np.all(np.isfinite(ps.msec)):
            return (-np.inf, None) if blobs else -np.inf
        lnL = 0.0
        out = []
        dra, ddec, rv_orb = self.motion(ps, self.a_temit if self.has_ast else None,
                                        self.rv.t if self.rv is not None else None)
        if not self.last_stable:
            return (-np.inf, None) if blobs else -np.inf
        if self.has_ast:
            o = self.plx_ref * (self.a_cx * dra + self.a_cy * ddec)
            r = self.a_w - self.a_m0 - o
            if self._fixed_sig:
                sig, A, cho, logdet, sumlog = self._sig, self._A, self._cho, self._logdetN, self._sumlogsig
            else:
                sig = self._sigmas(theta)
                A = self.a_J / sig[:, None]
                rows = [A]
                if self.hgca_mode == 'likelihood':
                    rows.append(self.h_A)
                if self.plx_prior is not None:
                    rows.append(np.array([[0, 0, 1.0 / self.plx_prior[1], 0, 0]]))
                Af = np.vstack(rows)
                cho = cho_factor(Af.T @ Af)
                logdet = 2 * np.sum(np.log(np.diag(cho[0])))
                sumlog = np.sum(np.log(sig))
            y = r / sig
            b = A.T @ y
            yy = float(y @ y)
            hg_orb = None
            if self.hgca is not None:
                ih, ig = self._hg_hip_idx, self._hg_gaia_idx
                hg_orb = self.hgca.orbit_part((self.plx_ref * dra[ih], self.plx_ref * ddec[ih]),
                                              (self.plx_ref * dra[ig], self.plx_ref * ddec[ig]))
            if self.hgca_mode == 'likelihood':
                yh = self.hgca.Linv @ (self.hgca.mu - self.hgca.h0 - hg_orb)
                b = b + self.h_A.T @ yh
                yy += float(yh @ yh)
            if self.plx_prior is not None:
                yp = (self.plx_prior[0] - self.g_ref[2]) / self.plx_prior[1]
                b = b + np.array([0, 0, yp / self.plx_prior[1], 0, 0])
                yy += yp * yp
            dg = cho_solve(cho, b)
            chi2 = yy - float(b @ dg)
            lnL += -0.5 * chi2 - 0.5 * logdet - sumlog - 0.5 * len(r) * LN2PI + 2.5 * LN2PI
            if blobs:
                g = self.g_ref + dg
                res = (r - self.a_J @ dg) / sig
                out += list(g) + [float(np.sum(res[self.a_set == i] ** 2)) for i in range(len(self.sets))]
        if self.rv is not None:
            rvm = rv_orb.copy()
            if 'rv_dvdt' in self.idx:
                rvm += theta[self.idx['rv_dvdt']] * self._tau_rv
            if 'rv_d2vdt2' in self.idx:
                rvm += 0.5 * theta[self.idx['rv_d2vdt2']] * self._tau_rv ** 2
            rvm += self.sa_term
            jit = theta[self.j0:self.j0 + self.njit_rv]
            jsq = jit[0] ** 2 if self.njit_rv == 1 else jit[self.rv.inst] ** 2
            w = 1.0 / (self.rv.err ** 2 + jsq)
            rr = self.rv.rv - rvm
            n = self.rv.ninst
            Aj = np.bincount(self.rv.inst, w, n)
            Bj = np.bincount(self.rv.inst, w * rr, n)
            Cj = np.bincount(self.rv.inst, w * rr * rr, n)
            ok = Aj > 0
            chi2 = float(np.sum(Cj[ok] - Bj[ok] ** 2 / Aj[ok]))
            lnL += -0.5 * chi2 + 0.5 * np.sum(np.log(w)) - 0.5 * np.sum(np.log(Aj[ok])) \
                - 0.5 * len(rr) * LN2PI + 0.5 * ok.sum() * LN2PI
            if blobs:
                gam = np.where(ok, Bj / np.where(ok, Aj, 1), np.nan)
                out += list(gam) + [chi2]
        if self.hgca is not None and blobs and self.has_ast:
            pred = self.hgca.h0 + self.hgca.H @ dg + hg_orb
            out += [self.hgca.chi2(pred)] + list(pred)
        if blobs:
            return lnL, np.array(out)
        return lnL

    def __call__(self, theta):
        lp = self.log_prior(theta)
        if not np.isfinite(lp):
            return -np.inf, np.full(len(self.blob_names()), np.nan)
        ll, b = self.log_like(theta, blobs=True)
        if not np.isfinite(ll):
            return -np.inf, np.full(len(self.blob_names()), np.nan)
        return lp + ll, b

    def log_prob(self, theta):
        lp = self.log_prior(theta)
        if not np.isfinite(lp):
            return -np.inf
        ll = self.log_like(theta)
        return lp + ll if np.isfinite(ll) else -np.inf
