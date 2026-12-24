import os
import numpy as np

CHI2_6DOF_P001 = 22.46


def sampler_info(chain_path):
    if not chain_path or not os.path.exists(chain_path):
        return {}
    from astropy.io import fits
    with fits.open(chain_path) as h:
        hdr = h[0].header
        return {'acceptance': float(hdr['ACCEPTAN'])} if 'ACCEPTAN' in hdr else {}


def run_warnings(model, chain, info=None, min_tau_ratio=50.0):
    from .analysis import convergence
    from .results import flat
    info = info or {}
    f = flat(chain)
    out = []
    if 'chi2_hgca' in f and np.isfinite(f['chi2_hgca']).any():
        x = float(np.nanmedian(f['chi2_hgca']))
        if x > CHI2_6DOF_P001:
            out.append(f'HGCA check: chi2_hgca = {x:.1f} for 6 values (p < 0.001): the orbit does not reproduce '
                       'the Hipparcos-Gaia proper motions. Possible missing or misplaced long-period companion, or a '
                       'luminous companion.')
    for key, al, lab in (('chi2_gaia', getattr(model, 'gaia', None), 'Gaia DR4'), ('chi2_hip', getattr(model, 'hip', None), 'Hipparcos')):
        if al is None or key not in f or not np.isfinite(f[key]).any():
            continue
        n = len(al)
        x = float(np.nanmedian(f[key]))
        if x > 1.5 * n and x - n > 4.0 * np.sqrt(2.0 * n):
            sub = 'gaia' if key == 'chi2_gaia' else 'hip'
            out.append(f'{lab} residuals: chi2 = {x:.0f} for {n} measurements ({x / n:.1f} per measurement): the '
                       f'per-transit errors look underestimated (common for bright stars). Extra companions may be '
                       f'fitting this noise; rerun with model.{sub}.fit_jitter: true.')
    jit_max = 0.0
    if model.rv is not None and model.j0 is not None:
        rv = model.rv
        names = model.names[model.j0:model.j0 + model.njit_rv]
        for j, n in enumerate(names):
            jit = float(np.nanmedian(f[n]))
            jit_max = max(jit_max, jit)
            sel = np.ones(len(rv), bool) if model.njit_rv == 1 else rv.inst == j
            err = float(np.median(rv.err[sel]))
            if jit > 3.0 * err and jit > 3.0:
                lab = 'all RVs' if model.njit_rv == 1 else f'instrument {rv.names[j]}'
                out.append(f'RV jitter of {lab}: {jit:.1f} m/s, {jit / err:.0f} x its median error ({err:.1f} m/s). '
                           'A coherent signal may be absorbed by the jitter (check that instrument\'s residuals).')
    acc = info.get('acceptance')
    if acc is not None and acc < 0.1:
        out.append(f'Sampler: acceptance fraction {acc:.2f} < 0.1; the chain may not have converged '
                   '(try more steps, ptemcee, or a better starting point).')
    try:
        tau = convergence(chain, [n for n in model.names if n in chain])
        nst = next(iter(chain.values())).shape[1]
        bad = [n for n, t in tau.items() if np.isfinite(t) and nst / t < min_tau_ratio]
        if bad:
            out.append(f'Sampler: chain shorter than {min_tau_ratio:g} autocorrelation times for ' + ', '.join(bad[:8])
                       + (' ...' if len(bad) > 8 else '') + '.')
    except Exception:
        pass
    ps_e, ps_k, ps_p = [], [], []
    for s in np.linspace(0, len(f['lnp']) - 1, min(len(f['lnp']), 2000)).astype(int):
        th = np.array([f[n][s] for n in model.names])
        ps = model.planets(th)
        ps_e.append(ps.e); ps_k.append(ps.K); ps_p.append(ps.per_d)
    ps_e, ps_k, ps_p = map(np.array, (ps_e, ps_k, ps_p))
    for i in range(model.N):
        e, k = np.median(ps_e[:, i]), np.median(ps_k[:, i])
        if e > 0.7 and jit_max > 0 and k < 2.0 * jit_max:
            out.append(f'Companion {i + 1}: e = {e:.2f} with K = {k:.1f} m/s < 2 x the largest jitter: likely a '
                       'Keplerian fitting a few points rather than a real companion; treat as a candidate at most.')
        lo, hi = np.percentile(ps_p[:, i], [2.5, 97.5])
        if hi > 2.0 * lo:
            out.append(f'Companion {i + 1}: period 95% interval {lo:.0f}-{hi:.0f} d spans more than a factor of 2 '
                       '(poorly constrained or multimodal posterior).')
    return out


def format_warnings(ws):
    if not ws:
        return 'Diagnostics: no warnings.'
    return 'Diagnostics:\n' + '\n'.join(f'  WARNING: {w}' for w in ws)
