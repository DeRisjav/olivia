import numpy as np
from .orbit import PlanetSet
from .constants import MSUN_MJUP, JD_ORVARA_REF


def flat(chain_dict):
    return {k: v.reshape(-1) for k, v in chain_dict.items()}


def derived(model, c):
    N = model.N
    n = len(c['mpri'])
    out = {'Mpri (Msun)': c['mpri']}
    pl = np.empty((n, N, 7))
    P = np.empty((n, N)); K = np.empty((n, N)); mint = np.empty((n, N)); e = np.empty((n, N)); w = np.empty((n, N))
    for s in range(n):
        th = np.array([c[nm][s] for nm in model.names])
        ps = model.planets(th)
        pl[s] = np.c_[ps.msec, ps.sau, ps.esino, ps.ecoso, ps.inc, ps.asc, ps.lam]
        P[s], K[s], mint[s], e[s], w[s] = ps.per_d, ps.K, ps.mint, ps.e, ps.omega
    plx = c.get('ast_plx_mas', np.full(n, model.g_ref[2] if model.has_ast else np.nan))
    for i in range(N):
        t = f'[{i + 1}] ' if N > 1 else ''
        m, a, inc, asc, lam = pl[:, i, 0], pl[:, i, 1], pl[:, i, 4], pl[:, i, 5], pl[:, i, 6]
        if not model.astro[i]:
            out.update({t + 'm sin i (Mjup) [RV-only]': m * MSUN_MJUP, t + 'a (AU)': a, t + 'period (days)': P[:, i],
                        t + 'eccentricity': e[:, i], t + 'omega (deg)': np.degrees(w[:, i]) % 360,
                        t + 'K (m/s)': K[:, i], t + 'mean longitude @2010.0 (deg)': np.degrees(lam) % 360})
            continue
        out.update({
            t + 'Msec (Mjup)': m * MSUN_MJUP, t + 'Msec (Msun)': m,
            t + 'm sin i (Mjup)': m * MSUN_MJUP * np.abs(np.sin(inc)),
            t + 'a (AU)': a, t + 'period (days)': P[:, i], t + 'period (yr)': P[:, i] / 365.25,
            t + 'eccentricity': e[:, i], t + 'omega (deg)': np.degrees(w[:, i]) % 360,
            t + 'inclination (deg)': np.degrees(inc), t + 'asc. node (deg) [Gaia NSS]': (np.degrees(asc) + 180) % 360,
            t + 'asc. node (deg) [orvara internal]': np.degrees(asc) % 360,
            t + 'mean longitude @2010.0 (deg)': np.degrees(lam) % 360,
            t + 'T_peri (JD)': JD_ORVARA_REF - P[:, i] * (((lam - w[:, i]) / (2 * np.pi)) % 1.0),
            t + 'K (m/s)': K[:, i], t + 'mass ratio': m / mint[:, i],
            t + 'reflex semi-major axis (mas)': plx * a * m / (mint[:, i] + m),
        })
    for i in range(N):
        for j in range(i + 1, N):
            if not (model.astro[i] and model.astro[j]):
                continue
            ii, jj = pl[:, i, 4], pl[:, j, 4]
            cm = np.cos(ii) * np.cos(jj) + np.sin(ii) * np.sin(jj) * np.cos(pl[:, i, 5] - pl[:, j, 5])
            out[f'mutual inclination [{i + 1}-{j + 1}] (deg)'] = np.degrees(np.arccos(np.clip(cm, -1, 1)))
    if N > 1:
        for i in range(N - 1):
            out[f'period ratio [{i + 2}/{i + 1}]'] = P[:, i + 1] / P[:, i]
    for k in model.names[model.j0 if model.j0 is not None else model.ndim:]:
        out[k] = c[k]
    for k in model.blob_names():
        if k in c and not k.startswith('hgca_model'):
            out[k] = c[k]
    return out


CIRCULAR = ('omega', 'asc. node', 'mean longitude')


def stat(x, circ=False):
    x = x[np.isfinite(x)]
    if circ:
        mu = np.degrees(np.angle(np.mean(np.exp(1j * np.radians(x))))) % 360
        y = (x - mu + 180) % 360 - 180
        lo, m, hi = np.percentile(y, [15.865, 50, 84.135])
        return (m + mu) % 360, hi - m, m - lo
    lo, m, hi = np.percentile(x, [15.865, 50, 84.135])
    return m, hi - m, m - lo


def table(model, c, lnp=None):
    d = derived(model, c)
    lines = [f'{"parameter":48s} {"median":>14s} {"+1sig":>11s} {"-1sig":>11s}']
    for k, v in d.items():
        m, u, l = stat(v, any(s in k for s in CIRCULAR))
        lines.append(f'{k:48s} {m:14.6g} {u:11.4g} {l:11.4g}')
    if lnp is not None:
        lines.append(f'{"max ln p":48s} {np.nanmax(lnp):14.6g}')
        lines.append(f'{"N samples":48s} {len(lnp):14d}')
    if getattr(model, 'nbody', False):
        lines.append(f'N-body model: orbital elements are osculating Jacobi elements at JD {model.lam_ref_jd:.1f} '
                     f'(J{2000 + (model.lam_ref_jd - 2451545.0) / 365.25:.3f}); the mean longitude is also given at 2010.0 by '
                     'linear extrapolation, which is only a label for the osculating phase.')
    lines.append('Companions are ordered by period (enforced in the prior). omega is the argument of periastron of the stellar orbit (the omega of RV = K[cos(nu+omega)+e cos omega]); '
                 'Omega [Gaia NSS] = Omega [orvara internal] + 180 deg, the convention in which the same omega enters the RV curve and the '
                 'Thiele-Innes constants of the photocentre orbit (Halbwachs et al. 2023). Astrometric parameters and RV offsets are '
                 'the conditional maximum-likelihood values of the analytically marginalised parameters '
                 '(RV: data = model + offset).')
    return '\n'.join(lines), d
