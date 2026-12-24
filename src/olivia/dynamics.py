import numpy as np
from .nbody import NBody
from .constants import JULIAN_YEAR_D

GAP_DEG = 20.0


def nearest_resonance(ratio, max_q=2, max_p=6):
    best = None
    for q in range(1, max_q + 1):
        for p in range(1, max_p + 1):
            r = (p + q) / p
            d = abs(ratio / r - 1)
            if best is None or d < best[0] - 1e-12:
                best = (d, p + q, p)
    return best[1], best[2], best[0]


def angle_state(phi):
    x = np.sort(np.mod(phi[np.isfinite(phi)], 2 * np.pi))
    if len(x) < 10:
        return False, np.nan, np.nan
    gaps = np.diff(np.r_[x, x[0] + 2 * np.pi])
    j = int(np.argmax(gaps))
    gap = gaps[j]
    if np.degrees(gap) < GAP_DEG:
        return False, np.nan, 180.0
    lo = x[(j + 1) % len(x)]
    arc = 2 * np.pi - gap
    centre = (lo + arc / 2) % (2 * np.pi)
    c = np.degrees(centre)
    return True, (c + 180) % 360 - 180, np.degrees(arc / 2)


def _angles(el, i, j, p, q):
    lo, li = el['lam'][:, j], el['lam'][:, i]
    phi_in = (p + q) * lo - p * li - q * el['pomega'][:, i]
    phi_out = (p + q) * lo - p * li - q * el['pomega'][:, j]
    dpom = el['pomega'][:, i] - el['pomega'][:, j]
    w = lambda a: (a + np.pi) % (2 * np.pi) - np.pi
    return w(phi_in), w(phi_out), w(dpom)


def analyse_draw(model, theta, res=None, orbits=2000, megno_orbits=100000, npts=3000, dt_frac=0.02, megno=True):
    ps = model.planets(theta)
    order = np.argsort(ps.per_d)
    P = ps.per_d[order]
    t0 = model.lam_ref_jd
    nb = NBody(ps, t0)
    times = t0 + np.linspace(0, orbits * P[-1], npts)
    el = nb.elements(times, dt_frac=dt_frac)
    out = {'stable_run': nb.stable, 'times': times, 'el': el, 'pairs': []}
    for i in range(ps.n - 1):
        j = i + 1
        if res is not None:
            pq = (int(res[0]), int(res[1]))
        else:
            pq = nearest_resonance(P[j] / P[i])[:2]
        p, q = pq[1], pq[0] - pq[1]
        a1, a2, a3 = _angles(el, i, j, p, q)
        pr = el['P'][:, j] / el['P'][:, i]
        out['pairs'].append(dict(pair=(i, j), res=pq, phi_in=a1, phi_out=a2, dpomega=a3,
                                 state_in=angle_state(a1), state_out=angle_state(a2), state_dpom=angle_state(a3),
                                 ratio_mean=float(np.nanmean(pr)), ratio_osc=float(P[j] / P[i]),
                                 emax=float(np.nanmax(el['e'])), ))
    out['megno'] = NBody(ps, t0).megno(megno_orbits * P[0], dt_frac=dt_frac) if megno else np.nan
    return out


def analyse(model, c, ndraw=200, orbits=2000, megno_orbits=100000, res=None, seed=7, log=print):
    rng = np.random.default_rng(seed)
    names = model.names
    best = int(np.nanargmax(c['lnp']))
    th = lambda k: np.array([c[n][k] for n in names])
    m = analyse_draw(model, th(best), res, orbits, megno_orbits)
    idx = rng.choice(len(c['lnp']), size=min(ndraw, len(c['lnp'])), replace=False)
    rows = []
    for n, k in enumerate(idx):
        d = analyse_draw(model, th(k), res, orbits, megno_orbits, npts=1500)
        row = dict(index=int(k), stable_run=d['stable_run'], megno=d['megno'])
        for pr in d['pairs']:
            tag = f'{pr["pair"][0] + 1}-{pr["pair"][1] + 1}'
            row[f'res_{tag}'] = f'{pr["res"][0]}:{pr["res"][1]}'
            for key in ('in', 'out', 'dpom'):
                lib, cen, amp = pr[f'state_{key}']
                row[f'lib_{key}_{tag}'] = bool(lib) and d['stable_run']
                row[f'amp_{key}_{tag}'] = amp if lib and d['stable_run'] else np.nan
                row[f'cen_{key}_{tag}'] = cen if lib and d['stable_run'] else np.nan
            row[f'ratio_{tag}'] = pr['ratio_osc']
        rows.append(row)
        if (n + 1) % max(1, len(idx) // 5) == 0:
            log(f'  dynamics: {n + 1}/{len(idx)} draws')
    return m, rows, idx


def conditioned(model, c, rows, megno_limit=2.5):
    from .results import derived, stat, CIRCULAR
    idx = np.array([r['index'] for r in rows])
    meg = np.array([r['megno'] for r in rows], float)
    reg = np.isfinite(meg) & (meg < megno_limit)
    sub = {k: v[idx] for k, v in c.items()}
    d = derived(model, sub)
    keep = [k for k in d if any(s in k for s in ('Msec (Mjup)', 'period (days)', 'eccentricity', 'inclination', 'mutual', 'ratio [', 'Mpri'))]
    L = [f'Posterior conditioned on stability (MEGNO < {megno_limit}): {reg.sum()} of {len(reg)} analysed draws',
         f'{"parameter":40s} {"all analysed draws":>26s} {"regular draws":>26s}']
    for k in keep:
        circ = any(s in k for s in CIRCULAR)
        a = stat(d[k], circ)
        b = stat(d[k][reg], circ) if reg.sum() > 5 else (np.nan,) * 3
        L.append(f'{k:40s} {a[0]:12.4g} +{a[1]:<5.3g} -{a[2]:<5.3g} {b[0]:12.4g} +{b[1]:<5.3g} -{b[2]:<5.3g}')
    return '\n'.join(L)


def summary(model, m, rows, megno_limit=2.5, megno_orbits=None):
    L = []
    L.append(f'{model.cfg["target"]["name"]}: resonance and stability of the posterior '
             f'(osculating epoch JD {model.lam_ref_jd:.1f}; MEGNO limit {megno_limit})')
    L.append(f'MAP: MEGNO = {m["megno"]:.3f} (over {megno_orbits or 0:.0f} inner orbits), survives the integration: {m["stable_run"]}')
    for pr in m['pairs']:
        t = f'{pr["pair"][0] + 1}-{pr["pair"][1] + 1}'
        L.append(f'  pair {t}: osculating period ratio {pr["ratio_osc"]:.4f} (mean over run {pr["ratio_mean"]:.4f}), '
                 f'nearest commensurability {pr["res"][0]}:{pr["res"][1]}, max e over run {pr["emax"]:.3f}')
        for key, lab in (('in', 'phi_inner'), ('out', 'phi_outer'), ('dpom', 'dpomega')):
            lib, cen, amp = pr[f'state_{key}']
            L.append(f'    {lab:10s}: ' + (f'librates about {cen:7.1f} deg, semi-amplitude {amp:6.1f} deg' if lib else 'circulates'))
    n = len(rows)
    meg = np.array([r['megno'] for r in rows], float)
    stab = np.array([r['stable_run'] for r in rows])
    reg = stab & np.isfinite(meg) & (meg < megno_limit)
    L.append(f'Posterior draws: {n}; survive the run: {stab.mean():.3f}; MEGNO < {megno_limit} (regular): {reg.mean():.3f}; '
             f'median MEGNO {np.nanmedian(np.where(np.isfinite(meg), meg, np.nan)):.2f}')
    keys = sorted({k[4:] for r in rows for k in r if k.startswith('lib_')})
    for k in keys:
        lib = np.array([r[f'lib_{k}'] for r in rows])
        amp = np.array([r[f'amp_{k}'] for r in rows], float)
        q = np.nanpercentile(amp, [16, 50, 84]) if np.isfinite(amp).any() else [np.nan] * 3
        L.append(f'  {k:12s}: librating in {lib.mean():.3f} of draws ({(lib & reg).mean():.3f} librating and regular); '
                 f'semi-amplitude {q[1]:.1f} (+{q[2] - q[1]:.1f} -{q[1] - q[0]:.1f}) deg')
    return '\n'.join(L)


def write_table(rows, path):
    keys = list(rows[0].keys())
    with open(path, 'w') as fh:
        fh.write(' '.join(keys) + '\n')
        for r in rows:
            fh.write(' '.join(str(r[k]) if not isinstance(r[k], float) else f'{r[k]:.5g}' for k in keys) + '\n')


def figure(model, c, m, rows, idx, path, nshow=25, seed=8):
    import matplotlib.pyplot as plt
    from .plotting import style, CMAP, AA_TWO, _save
    style()
    cmap = plt.get_cmap(CMAP)
    if not m['pairs']:
        return None
    pr = m['pairs'][0]
    i, j = pr['pair']
    yrs = (m['times'] - m['times'][0]) / JULIAN_YEAR_D
    fig, axes = plt.subplots(2, 2, figsize=(AA_TWO, AA_TWO * 0.66), gridspec_kw=dict(hspace=0.3, wspace=0.28))
    rng = np.random.default_rng(seed)
    names = model.names
    show = rng.choice(len(idx), size=min(nshow, len(idx)), replace=False)
    meg = np.array([rows[k]['megno'] for k in show], float)
    norm = plt.Normalize(2.0, 5.0)
    p, q = pr['res'][1], pr['res'][0] - pr['res'][1]
    for k in show:
        th = np.array([c[n][idx[k]] for n in names])
        d = analyse_draw(model, th, (pr['res'][0], pr['res'][1]), npts=1200, megno=False)
        if not d['pairs']:
            continue
        dp = d['pairs'][0]
        col = cmap(norm(rows[k]['megno'] if np.isfinite(rows[k]['megno']) else 5.0))
        yy = (d['times'] - d['times'][0]) / JULIAN_YEAR_D
        kw = dict(ls='none', marker='.', ms=0.8, color=col, alpha=0.35, rasterized=True)
        axes[0, 0].plot(yy, np.degrees(dp['phi_in']), **kw)
        axes[0, 1].plot(yy, np.degrees(dp['phi_out']), **kw)
        axes[1, 0].plot(yy, np.degrees(dp['dpomega']), **kw)
    kw = dict(ls='none', marker='.', ms=1.4, color='k', rasterized=True)
    axes[0, 0].plot(yrs, np.degrees(pr['phi_in']), **kw)
    axes[0, 1].plot(yrs, np.degrees(pr['phi_out']), **kw)
    axes[1, 0].plot(yrs, np.degrees(pr['dpomega']), **kw)
    tag = f'{i + 1}-{j + 1}'
    amp = np.array([r[f'amp_in_{tag}'] for r in rows], float)
    megs = np.array([r['megno'] for r in rows], float)
    reg = np.isfinite(megs) & (megs < 2.5)
    bins = np.linspace(0, 180, 37)
    ax4 = axes[1, 1]
    ax4.hist(amp[np.isfinite(amp) & reg], bins, color=cmap(0.15), alpha=0.8, label=r'Regular (MEGNO $<$ 2.5)')
    ax4.hist(amp[np.isfinite(amp) & ~reg], bins, color=cmap(0.85), alpha=0.8, label='Chaotic', histtype='stepfilled')
    lib_in, _, amp_map = pr['state_in']
    if lib_in:
        ax4.axvline(amp_map, color='k', lw=1.2, label='MAP')
    ax4.set_xlim(0, 180); ax4.set_xticks([0, 45, 90, 135, 180])
    ax4.legend(fontsize=7, loc='upper right')
    rr = f'{pr["res"][0]}' + r'\lambda_\mathrm{out}' + (f' - {p}' if p > 1 else ' -') + r'\lambda_\mathrm{in}'
    qs = '' if q == 1 else f'{q}'
    labs = [rf'$\phi_\mathrm{{in}} = {rr} - {qs}\varpi_\mathrm{{in}}$ (deg)', rf'$\phi_\mathrm{{out}} = {rr} - {qs}\varpi_\mathrm{{out}}$ (deg)',
            r'$\Delta\varpi = \varpi_\mathrm{in} - \varpi_\mathrm{out}$ (deg)', 'Number of Posterior Draws']
    for ax, lab, key in zip(axes.flat, labs, ('in', 'out', 'dpom', None)):
        ax.set_ylabel(lab, fontsize=8.5)
        if key:
            ax.set_ylim(-180, 180); ax.set_yticks([-180, -90, 0, 90, 180])
            lib, cen, amp = pr[f'state_{key}']
            frac = np.mean([r[f'lib_{key}_{i + 1}-{j + 1}'] for r in rows])
            txt = (f'MAP: Librates, $\\pm${amp:.0f}° About {round(cen) + 0:.0f}°' if lib else 'MAP: Circulates') + f'\nLibrating in {frac:.0%} of Draws'
            ax.text(0.02, 0.97, txt, transform=ax.transAxes, va='top', fontsize=7.5,
                    bbox=dict(facecolor='white', edgecolor='0.8', alpha=0.85, boxstyle='round,pad=0.25'))
    axes[1, 0].set_xlabel('Time Since Osculating Epoch (yr)')
    axes[1, 1].set_xlabel(r'Semi-Amplitude of $\phi_\mathrm{in}$ (deg)')
    axes[0, 1].tick_params(labelbottom=True)
    sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
    cb = fig.colorbar(sm, ax=axes, pad=0.02, fraction=0.04)
    cb.set_label(r'MEGNO $\langle Y \rangle$ of Draw (Capped at 5)'); cb.ax.minorticks_off()
    fig.suptitle(f'{model.cfg["target"]["name"]}: {pr["res"][0]}:{pr["res"][1]} Resonance, Companions {i + 1} and {j + 1}'
                 f' (MAP in Black)', x=0.12, y=0.95, ha='left', fontsize=10)
    return _save(fig, path)


def run(model, c, outdir, tag, log=print):
    nc = model.cfg.get('nbody') or {}
    m, rows, idx = analyse(model, c, ndraw=int(nc.get('dynamics_draws', 200)), orbits=int(nc.get('dynamics_orbits', 2000)),
                           megno_orbits=int(nc.get('megno_orbits', 100000)), res=nc.get('resonance'), log=log)
    np.save(f'{outdir}/{tag}_dynamics.npy', dict(m=m, rows=rows, idx=idx), allow_pickle=True)
    txt = summary(model, m, rows, megno_orbits=int(nc.get('megno_orbits', 100000))) + '\n' + conditioned(model, c, rows)
    with open(f'{outdir}/{tag}_dynamics.txt', 'w') as fh:
        fh.write(txt + '\n')
    write_table(rows, f'{outdir}/{tag}_dynamics_draws.txt')
    log(txt)
    f = figure(model, c, m, rows, idx, f'{outdir}/{tag}_resonance')
    return txt, f
