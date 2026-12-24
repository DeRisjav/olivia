import numpy as np
from scipy.linalg import cho_solve
from .constants import JD_ORVARA_REF, AU_PER_DAY_MS

LN2PI = np.log(2 * np.pi)


def kepler_batch(M, e, tol=1e-9, maxiter=40):
    M = np.remainder(M + np.pi, 2.0 * np.pi) - np.pi
    ee = np.broadcast_to(e, M.shape)
    E = M + 0.85 * ee * np.where(np.sin(M) >= 0.0, 1.0, -1.0)
    Ef, Mf, ef = E.ravel(), M.ravel(), np.ascontiguousarray(ee).ravel()
    act = np.arange(Ef.size)
    Ea, Ma, ea = Ef, Mf, ef
    for _ in range(maxiter):
        sE, cE = np.sin(Ea), np.cos(Ea)
        f = Ea - ea * sE - Ma
        fp = 1.0 - ea * cE
        dE = -f / (fp - 0.5 * f * (ea * sE) / fp)
        Ea = Ea + dE
        Ef[act] = Ea
        keep = np.abs(dE) >= tol
        if not keep.any():
            break
        act, Ea, Ma, ea = act[keep], Ea[keep], Ma[keep], ea[keep]
    E = Ef.reshape(M.shape)
    return np.sin(E), np.cos(E)


class BatchEvaluator:
    def __init__(self, model):
        self.m = model
        self.ok = self.supported(model)
        if not self.ok:
            return
        m = model
        self.spec_kind = [p['prior'] for p in m.spec]
        self.logflat = np.array([k == 'logflat' for k in self.spec_kind])
        self.sinp = np.array([k == 'sin' for k in self.spec_kind])
        self.gauss = [(i, p['mu'], p['sig']) for i, p in enumerate(m.spec) if p['prior'] == 'gauss']
        if m.rv is not None:
            self.H = np.zeros((len(m.rv), m.rv.ninst))
            self.H[np.arange(len(m.rv)), m.rv.inst] = 1.0
            self.okinst = self.H.sum(0) > 0
        if m.has_ast:
            self.ast_const = -0.5 * m._logdetN - m._sumlogsig - 0.5 * len(m.a_w) * LN2PI + 2.5 * LN2PI
            self.prior_b = np.zeros(5); self.prior_yy = 0.0
            if m.plx_prior is not None:
                yp = (m.plx_prior[0] - m.g_ref[2]) / m.plx_prior[1]
                self.prior_b[2] = yp / m.plx_prior[1]
                self.prior_yy = yp * yp

    @staticmethod
    def supported(model):
        return (not getattr(model, 'nbody', False) and getattr(model, '_fixed_sig', True) and model.N >= 0)

    def hgca_orbit(self, dra, ddec):
        m = self.m
        hg = m.hgca
        ih, ig = m._hg_hip_idx, m._hg_gaia_idx
        p = m.plx_ref
        xh = (hg.hip.dx[None, :] * (p * dra[:, ih]) + hg.hip.dy[None, :] * (p * ddec[:, ih])) @ hg.hip.L.T
        xg = (hg.gaia.dx[None, :] * (p * dra[:, ig]) + hg.gaia.dy[None, :] * (p * ddec[:, ig])) @ hg.gaia.L.T
        th, tg = hg._tau['hip'], hg._tau['gaia']
        pra = (xg[:, 0] + xg[:, 3] * tg[0]) - (xh[:, 0] + xh[:, 3] * th[0])
        pde = (xg[:, 1] + xg[:, 4] * tg[1]) - (xh[:, 1] + xh[:, 4] * th[1])
        return np.column_stack([xh[:, 3], xh[:, 4], pra / hg._dt_ra, pde / hg._dt_de, xg[:, 3], xg[:, 4]])

    def _ast(self, dra, ddec):
        m = self.m
        o = m.plx_ref * (m.a_cx[None, :] * dra + m.a_cy[None, :] * ddec)
        Y = (m.a_w - m.a_m0)[None, :] / m._sig[None, :] - o / m._sig[None, :]
        b = Y @ m._A + self.prior_b[None, :]
        yy = np.sum(Y * Y, 1) + self.prior_yy
        hg_orb = None
        if m.hgca is not None:
            hg_orb = self.hgca_orbit(dra, ddec)
            if m.hgca_mode == 'likelihood':
                yh = (m.hgca.mu - m.hgca.h0)[None, :] - hg_orb
                yh = yh @ m.hgca.Linv.T
                b = b + yh @ m.h_A
                yy = yy + np.sum(yh * yh, 1)
        return Y, b, yy, hg_orb

    def orvara(self, T):
        m = self.m
        B = T.shape[0]
        mpri = T[:, 0]
        pl = np.empty((B, m.N, 7)); q = np.empty((B, m.N))
        mint = mpri.copy()
        for k in range(m.N):
            b = T[:, m.pidx[k]]
            P_d, K, es, ec = b[:, 0], b[:, 1], b[:, 2], b[:, 3]
            if m.own_geom[k]:
                inc, asc, lam = b[:, 4], b[:, 5], b[:, 6]
            elif m.geom_src[k] != k:
                bs = T[:, m.pidx[m.geom_src[k]]]
                inc, asc, lam = bs[:, 4], bs[:, 5], b[:, 4]
            else:
                inc, asc, lam = np.full(B, np.pi / 2), np.zeros(B), b[:, 4]
            e = es * es + ec * ec
            P_yr = P_d / 365.25
            with np.errstate(invalid='ignore', divide='ignore'):
                bq = K * np.sqrt(np.maximum(1 - e * e, 1e-300)) * P_d / (2 * np.pi * np.abs(np.sin(inc)) * AU_PER_DAY_MS)
                f = (bq / P_yr ** (2.0 / 3.0)) ** 3
                mm = (f * mint ** 2) ** (1.0 / 3.0)
                done = np.zeros(B, bool)
                for _ in range(30):
                    g = mm ** 3 - f * (mint + mm) ** 2
                    dm = g / (3 * mm * mm - 2 * f * (mint + mm))
                    mm = np.where(done, mm, mm - dm)
                    done |= np.abs(dm) < 1e-15 * mm
                    if done.all():
                        break
                sau = (P_yr ** 2 * (mint + mm)) ** (1.0 / 3.0)
            lam10 = lam - 2 * np.pi * (m.lam_ref_jd - JD_ORVARA_REF) / P_d
            pl[:, k] = np.stack([mm, sau, es, ec, inc, asc, lam10], 1)
            q[:, k] = mm / (mint + mm)
            mint = mint + mm
        return mpri, pl, q

    def log_prior(self, T, cache=None):
        m = self.m
        B = T.shape[0]
        lp = np.zeros(B)
        bad = np.any(T < m.lo, 1) | np.any(T > m.hi, 1)
        with np.errstate(invalid='ignore', divide='ignore'):
            if self.logflat.any():
                lp -= np.sum(np.log(np.where(self.logflat, T, 1.0)), 1)
            if self.sinp.any():
                lp += np.sum(np.log(np.where(self.sinp, np.sin(T), 1.0)), 1)
            for i, mu, sg in self.gauss:
                lp -= 0.5 * ((T[:, i] - mu) / sg) ** 2
            for k in range(m.N):
                b = T[:, m.pidx[k]]
                bad |= b[:, 2] ** 2 + b[:, 3] ** 2 >= m.e_max[k]
                if k:
                    bad |= b[:, 0] <= T[:, m.pidx[k - 1][0]]
            mpri, pl, q = self.orvara(T)
            mb = m.cfg['priors']['msec_msun']
            bad |= np.any(pl[:, :, 0] < mb[0], 1) | np.any(pl[:, :, 0] > mb[1], 1) | ~np.all(np.isfinite(pl), (1, 2))
            if m.prior_kind == 'orvara':
                lp -= np.sum(np.log(1.5 - q), 1)
            if m.period_prior:
                for k, pr in enumerate(m.period_prior):
                    if pr:
                        lp -= 0.5 * ((T[:, m.pidx[k][0]] - pr[0]) / pr[1]) ** 2
        lp[bad] = -np.inf
        if cache is not None:
            cache['orvara'] = (mpri, pl, q)
        return lp

    def motion(self, mpri, pl, t_ast, t_rv):
        m = self.m
        B, N = pl.shape[:2]
        msec, sau, es, ec, inc, asc, lam = [pl[:, :, j] for j in range(7)]
        mint = mpri[:, None] + np.stack([np.sum(np.where(sau < sau[:, [i]], msec, 0.0), 1) for i in range(N)], 1) \
            if N else np.zeros((B, 0))
        mtot = mint + msec
        e = es ** 2 + ec ** 2
        om = np.arctan2(es, ec)
        with np.errstate(invalid='ignore', divide='ignore'):
            per_d = np.sqrt(sau ** 3 / mtot) * 365.25
            frac = msec / mtot
            sw, cw = np.sin(om), np.cos(om)
            sO, cO = np.sin(asc), np.cos(asc)
            ci = np.cos(inc)
            A = cw * cO - sw * sO * ci
            Bc = cw * sO + sw * cO * ci
            F = -sw * cO - cw * sO * ci
            G = -sw * sO + cw * cO * ci
            sq = np.sqrt(np.clip(1.0 - e ** 2, 1e-300, None))
            K = 2 * np.pi * sau * np.sin(inc) / (per_d * sq) * AU_PER_DAY_MS * frac
        good = np.all(np.isfinite(per_d) & (per_d > 0) & np.isfinite(msec), 1)
        nta = 0 if t_ast is None else len(t_ast)
        t = np.concatenate([np.zeros(0) if t_ast is None else t_ast, np.zeros(0) if t_rv is None else t_rv])
        dra = np.zeros((B, nta)); ddec = np.zeros((B, nta)); rv = np.zeros((B, len(t) - nta))
        astro = m.astro
        for i in range(N):
            ok = good
            Pd = np.where(ok, per_d[:, i], 1.0)
            Mn = 2 * np.pi * (t[None, :] - JD_ORVARA_REF) / Pd[:, None] + (lam[:, i] - om[:, i])[:, None]
            ei = np.where(ok, e[:, i], 0.0)[:, None]
            sE, cE = kepler_batch(Mn, ei)
            if nta and astro[i]:
                X = cE[:, :nta] - ei
                Y = np.sqrt(1 - ei * ei) * sE[:, :nta]
                a1 = (-sau[:, i] * frac[:, i])[:, None]
                dra += a1 * (Bc[:, i, None] * X + G[:, i, None] * Y)
                ddec += a1 * (A[:, i, None] * X + F[:, i, None] * Y)
            if len(t) > nta:
                cEr, sEr = cE[:, nta:], sE[:, nta:]
                den = 1 - ei * cEr
                cnu = (cEr - ei) / den
                snu = np.sqrt(1 - ei * ei) * sEr / den
                rv += K[:, i, None] * (cnu * cw[:, i, None] - snu * sw[:, i, None] + ei * cw[:, i, None])
        return good, dra, ddec, rv

    def log_like(self, T, cache=None):
        m = self.m
        B = T.shape[0]
        if cache is not None and 'orvara' in cache:
            mpri, pl, q = cache['orvara']
        else:
            mpri, pl, q = self.orvara(T)
        good, dra, ddec, rv_orb = self.motion(mpri, pl, m.a_temit if m.has_ast else None,
                                              m.rv.t if m.rv is not None else None)
        lnL = np.zeros(B)
        if m.has_ast:
            Y, b, yy, _ = self._ast(dra, ddec)
            dg = cho_solve(m._cho, b.T).T
            chi2 = yy - np.sum(b * dg, 1)
            lnL += -0.5 * chi2 + self.ast_const
        if m.rv is not None:
            rvm = rv_orb
            if 'rv_dvdt' in m.idx:
                rvm = rvm + T[:, [m.idx['rv_dvdt']]] * m._tau_rv[None, :]
            if 'rv_d2vdt2' in m.idx:
                rvm = rvm + 0.5 * T[:, [m.idx['rv_d2vdt2']]] * m._tau_rv[None, :] ** 2
            rvm = rvm + m.sa_term[None, :]
            jit = T[:, m.j0:m.j0 + m.njit_rv]
            jsq = jit[:, [0]] ** 2 if m.njit_rv == 1 else jit[:, m.rv.inst] ** 2
            w = 1.0 / (m.rv.err[None, :] ** 2 + jsq)
            rr = m.rv.rv[None, :] - rvm
            Aj = w @ self.H; Bj = (w * rr) @ self.H; Cj = (w * rr * rr) @ self.H
            ok = self.okinst
            with np.errstate(invalid='ignore', divide='ignore'):
                chi2 = np.sum(Cj[:, ok] - Bj[:, ok] ** 2 / Aj[:, ok], 1)
                lnL += -0.5 * chi2 + 0.5 * np.sum(np.log(w), 1) - 0.5 * np.sum(np.log(Aj[:, ok]), 1) \
                    - 0.5 * len(m.rv) * LN2PI + 0.5 * ok.sum() * LN2PI
        lnL[~good] = -np.inf
        lnL[~np.isfinite(lnL)] = -np.inf
        return lnL

    def blobs(self, T):
        m = self.m
        nb = len(m.blob_names())
        if not self.ok:
            return np.array([m(t)[1] for t in T]).reshape(len(T), nb)
        mpri, pl, q = self.orvara(T)
        good, dra, ddec, rv_orb = self.motion(mpri, pl, m.a_temit if m.has_ast else None,
                                              m.rv.t if m.rv is not None else None)
        cols = []
        hg_orb = dg = None
        if m.has_ast:
            Y, b, _, hg_orb = self._ast(dra, ddec)
            dg = cho_solve(m._cho, b.T).T
            cols.append(m.g_ref[None, :] + dg)
            res = Y - dg @ m._A.T
            cols.append(np.stack([np.sum(res[:, m.a_set == i] ** 2, 1) for i in range(len(m.sets))], 1))
        if m.rv is not None:
            rvm = rv_orb
            if 'rv_dvdt' in m.idx:
                rvm = rvm + T[:, [m.idx['rv_dvdt']]] * m._tau_rv[None, :]
            if 'rv_d2vdt2' in m.idx:
                rvm = rvm + 0.5 * T[:, [m.idx['rv_d2vdt2']]] * m._tau_rv[None, :] ** 2
            rvm = rvm + m.sa_term[None, :]
            jit = T[:, m.j0:m.j0 + m.njit_rv]
            jsq = jit[:, [0]] ** 2 if m.njit_rv == 1 else jit[:, m.rv.inst] ** 2
            w = 1.0 / (m.rv.err[None, :] ** 2 + jsq)
            rr = m.rv.rv[None, :] - rvm
            Aj = w @ self.H; Bj = (w * rr) @ self.H; Cj = (w * rr * rr) @ self.H
            ok = self.okinst
            with np.errstate(invalid='ignore', divide='ignore'):
                gam = np.where(ok[None, :], Bj / np.where(ok[None, :], Aj, 1), np.nan)
                chi2 = np.sum(Cj[:, ok] - Bj[:, ok] ** 2 / Aj[:, ok], 1)
            cols += [gam, chi2[:, None]]
        if m.hgca is not None and m.has_ast:
            pred = m.hgca.h0[None, :] + dg @ m.hgca.H.T + hg_orb
            r = (m.hgca.mu[None, :] - pred) @ m.hgca.Linv.T
            cols += [np.sum(r * r, 1)[:, None], pred]
        out = np.hstack(cols) if cols else np.zeros((len(T), 0))
        out[~good] = np.nan
        return out

    def chi2_ast(self, T):
        m = self.m
        mpri, pl, q = self.orvara(T)
        good, dra, ddec, _ = self.motion(mpri, pl, m.a_temit, None)
        Y, b, yy, _ = self._ast(dra, ddec)
        dg = cho_solve(m._cho, b.T).T
        out = yy - np.sum(b * dg, 1)
        out[~good] = np.inf
        return out

    def __call__(self, T):
        T = np.atleast_2d(np.asarray(T, float))
        if not self.ok:
            lp = np.array([self.m.log_prior(t) for t in T])
            ll = np.array([self.m.log_like(t) if np.isfinite(p) else 0.0 for t, p in zip(T, lp)])
            return ll, lp
        cache = {}
        lp = self.log_prior(T, cache)
        ll = np.zeros(len(T))
        sel = np.isfinite(lp)
        if sel.any():
            c2 = {'orvara': tuple(x[sel] for x in cache['orvara'])}
            ll[sel] = self.log_like(T[sel], c2)
        return ll, lp

    def log_prob(self, T):
        ll, lp = self(T)
        out = ll + lp
        out[~np.isfinite(lp)] = -np.inf
        return out


class BatchPool:

    def __init__(self, model):
        self.ev = BatchEvaluator(model)

    def map(self, func, iterable):
        T = np.array(list(iterable), float)
        ll, lp = self.ev(T)
        return list(zip(ll.tolist(), lp.tolist()))
