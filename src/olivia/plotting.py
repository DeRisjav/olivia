import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.collections import LineCollection
from .orbit import PlanetSet
from .constants import MSUN_MJUP, jd_to_jyear, jyear_to_jd, JD_DR3_START, JD_DR3_END, JD_HIP, JULIAN_YEAR_D
from .astrometry import project

PALETTE = ['#0072B2', '#D55E00', '#009E73', '#CC79A7', '#E69F00', '#56B4E9']
MARKERS = ['o', 's', 'D', '^', 'v', 'P']
GAIA_C, HIP_C = '#D55E00', '#0072B2'
CMAP = 'plasma'
AA_ONE, AA_TWO = 88 / 25.4, 180 / 25.4


def style():
    fams = {f.name for f in font_manager.fontManager.ttflist}
    font = next((f for f in ('TeX Gyre Heros', 'Helvetica', 'Arial', 'Liberation Sans', 'Nimbus Sans') if f in fams), 'DejaVu Sans')
    plt.rcParams.update({
        'font.family': 'sans-serif', 'font.sans-serif': [font, 'DejaVu Sans'], 'font.size': 10,
        'axes.labelsize': 10, 'axes.titlesize': 10, 'legend.fontsize': 8.5, 'xtick.labelsize': 9, 'ytick.labelsize': 9,
        'axes.linewidth': 1.0, 'axes.edgecolor': '#222222', 'axes.grid': True, 'grid.color': '#e6e6e6', 'grid.linewidth': 0.6,
        'xtick.direction': 'in', 'ytick.direction': 'in', 'xtick.top': True, 'ytick.right': True,
        'xtick.minor.visible': True, 'ytick.minor.visible': True, 'xtick.major.size': 5, 'ytick.major.size': 5,
        'xtick.minor.size': 2.5, 'ytick.minor.size': 2.5, 'legend.frameon': False, 'savefig.dpi': 300,
        'pdf.fonttype': 42, 'ps.fonttype': 42, 'figure.dpi': 110, 'lines.linewidth': 1.4,
        'axes.prop_cycle': matplotlib.cycler(color=PALETTE)})


def _theta(model, c, i):
    return np.array([c[n][i] for n in model.names])


def _g(model, c, i):
    if 'ast_plx_mas' in c:
        return np.array([c[k][i] for k in ('ast_dra_mas', 'ast_ddec_mas', 'ast_plx_mas', 'ast_pmra_masyr', 'ast_pmdec_masyr')])
    return model.g_ref


def _offsets_mas(model, th, t, plx):
    ps = model.planets(th)
    dra, ddec = model._offsets(ps, np.asarray(t, float))
    return dra * plx, ddec * plx


def _color_comp(model):
    ks = [k for k in range(model.N) if model.astro[k]]
    return ks[-1] if ks else model.N - 1


def _mass(model, c, idx):
    k = _color_comp(model)
    return np.array([model.planets(_theta(model, c, i)).msec[k] for i in idx]) * MSUN_MJUP


def _mass_label(model):
    k = _color_comp(model)
    lab = r'$M_\mathrm{sec}$' if model.astro[k] else r'$M\sin i$'
    return lab + r' ($M_\mathrm{Jup}$)' + ('' if model.N == 1 else f', Companion {k + 1}')


def _draws(c, n, rng):
    return rng.choice(len(c['lnp']), size=min(n, len(c['lnp'])), replace=False)


def _save(fig, path):
    fig.savefig(path + '.pdf', bbox_inches='tight'); fig.savefig(path + '.png', dpi=250, bbox_inches='tight'); plt.close(fig)
    return path + '.png'


def sky_colormap(model):
    pc = model.cfg.get('plot') or {}
    lo, hi = pc.get('sky_cmap_range') or [0.0, 1.0]
    base = plt.get_cmap(pc.get('sky_cmap') or 'magma')
    return matplotlib.colors.ListedColormap(base(np.linspace(float(lo), float(hi), 256)), name=f'{base.name}_sky')


def _colorbar(fig, ax, vals, label, cmap=None):
    sm = plt.cm.ScalarMappable(cmap=cmap or CMAP, norm=plt.Normalize(np.min(vals), np.max(vals)))
    cb = fig.colorbar(sm, ax=ax, pad=0.02, fraction=0.05)
    cb.set_label(label); cb.ax.minorticks_off()
    return sm


def bin2d(t, r, dx, dy, sig, window):
    order = np.argsort(t); t, r, dx, dy, sig = t[order], r[order], dx[order], dy[order], sig[order]
    out = []
    i = 0
    while i < len(t):
        j = i
        while j < len(t) and t[j] - t[i] <= window:
            j += 1
        A = np.c_[dx[i:j], dy[i:j]] / sig[i:j, None]
        Nm = A.T @ A
        ev = np.linalg.eigvalsh(Nm)
        if j - i >= 2 and ev[0] > 0.05 * ev[1]:
            C = np.linalg.inv(Nm)
            x = C @ (A.T @ (r[i:j] / sig[i:j]))
            out.append((np.average(t[i:j], weights=sig[i:j] ** -2), x[0], x[1], np.sqrt(C[0, 0]), np.sqrt(C[1, 1])))
        i = j
    return np.array(out).reshape(-1, 5)


def sky_orbit(model, c, best, path, ndraw=60, seed=1, draws=None):
    rng = np.random.default_rng(seed)
    gcol = (model.cfg.get('plot') or {}).get('sky_gaia_color') or 'teal'
    if draws is None:
        draws = bool((model.cfg.get('plot') or {}).get('sky_draws', True))
    fig, ax = plt.subplots(figsize=(AA_ONE * 1.25, AA_ONE * 1.15))
    th_b = _theta(model, c, best); g_b = _g(model, c, best); plx = g_b[2]
    ps_b = model.planets(th_b)
    gi = [i for i, al in enumerate(model.sets) if al.key == 'gaia']
    te = model.a_temit[np.isin(model.a_set, gi)] if gi else model.a_temit
    t0 = te.min()
    tt = np.linspace(t0, t0 + ps_b.per_d.max(), 1500) if model.N == 1 else np.linspace(te.min() - 200, te.max() + 200, 3000)
    if draws:
        idx = _draws(c, ndraw, rng)
        mass = _mass(model, c, idx)
        sm = _colorbar(fig, ax, mass, _mass_label(model), cmap=sky_colormap(model))
        for k, i in enumerate(idx):
            x, y = _offsets_mas(model, _theta(model, c, i), tt, _g(model, c, i)[2])
            ax.plot(x, y, color=sm.to_rgba(mass[k]), lw=0.7, alpha=0.45, zorder=1)
    x, y = _offsets_mas(model, th_b, tt, plx)
    pc = model.cfg.get('plot') or {}
    ax.plot(x, y, color='k', lw=1.6, zorder=4, label=pc.get('sky_orbit_label', 'MAP Orbit'))
    ll, b = model.log_like(th_b, blobs=True)
    dg = b[:5] - model.g_ref
    o_ra, o_de = _offsets_mas(model, th_b, model.a_temit, model.plx_ref)
    o_al = model.a_cx * o_ra + model.a_cy * o_de
    r = model.a_w - model.a_m0 - model.a_J @ dg - o_al
    sig = model._sigmas(th_b)
    pts_all = []
    for i, al in enumerate(model.sets):
        m = model.a_set == i
        if al.key == 'gaia':
            nrm = np.hypot(model.a_cx[m], model.a_cy[m])
            ux, uy = model.a_cx[m] / nrm, model.a_cy[m] / nrm
            px, py = o_ra[m] + r[m] / nrm * ux, o_de[m] + r[m] / nrm * uy
            e = sig[m] / nrm
            ax.add_collection(LineCollection(np.stack([np.c_[px - e * ux, py - e * uy], np.c_[px + e * ux, py + e * uy]], 1),
                                             colors=gcol, lw=0.8, alpha=0.6, zorder=3))
            ax.scatter(px, py, s=10, color=gcol, edgecolor='white', linewidths=0.3, zorder=3,
                       label=f'Gaia DR4 ({m.sum()} Transits, Along Scan)')
        pts_all.append(np.c_[px, py]) if al.key == 'gaia' else None
    ax.plot(0, 0, marker='+', color='k', ms=8, mew=1.2, zorder=5, ls='none',
            label='Barycenter' if pc.get('sky_barycenter_in_legend', True) else None)
    allx = np.concatenate([np.ravel(x)] + [p[:, 0] for p in pts_all])
    ally = np.concatenate([np.ravel(y)] + [p[:, 1] for p in pts_all])
    ext = 0.55 * max(np.ptp(allx), np.ptp(ally))
    cx, cy = 0.5 * (allx.max() + allx.min()), 0.5 * (ally.max() + ally.min())
    ax.set_xlim(cx + ext, cx - ext); ax.set_ylim(cy - ext, cy + ext); ax.set_aspect('equal')
    ax.set_xlabel(r'$\Delta\alpha^*$ (mas)'); ax.set_ylabel(r'$\Delta\delta$ (mas)')
    ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.13), ncol=2, fontsize=7.5, handlelength=1.2)
    ax.set_title(model.cfg['target']['name'], loc='left', fontsize=10)
    return _save(fig, path)


def rv_timeseries(model, c, best, path, ndraw=50, seed=2):
    rng = np.random.default_rng(seed)
    rv = model.rv
    th_b = _theta(model, c, best)
    ll, b = model.log_like(th_b, blobs=True)
    names = model.blob_names()
    gam = np.array([b[names.index(f'rv_offset_{n}')] for n in rv.names])
    fig, (ax, axr) = plt.subplots(2, 1, figsize=(AA_TWO, AA_TWO * 0.52), sharex=True,
                                  gridspec_kw=dict(height_ratios=[3, 1], hspace=0.05))
    tt = np.linspace(rv.t.min() - 0.03 * np.ptp(rv.t), rv.t.max() + 0.03 * np.ptp(rv.t), 3000)
    tau = (tt - model.t_trend) / JULIAN_YEAR_D
    idx = _draws(c, ndraw, rng)

    def curve(th):
        v = model.rv_orbit(th, tt)
        if 'rv_dvdt' in model.idx:
            v += th[model.idx['rv_dvdt']] * tau
        if 'rv_d2vdt2' in model.idx:
            v += 0.5 * th[model.idx['rv_d2vdt2']] * tau ** 2
        return v
    yr = jd_to_jyear(tt)
    for k, i in enumerate(idx):
        ax.plot(yr, curve(_theta(model, c, i)), color='0.6', lw=0.6, alpha=0.35, zorder=1,
                label='Posterior Draws' if k == 0 else None)
    vb = curve(th_b)
    ax.plot(yr, vb, color='k', lw=1.2, zorder=3, label='MAP Model')
    jit = th_b[model.j0:model.j0 + model.njit_rv]
    jit_k = jit[0] if model.njit_rv == 1 else jit[rv.inst]
    err = np.hypot(rv.err, jit_k)
    vd = rv.rv - gam[rv.inst] - model.sa_term
    res = vd - np.interp(rv.t, tt, vb)
    for j, nm in enumerate(rv.names):
        m = rv.inst == j
        kw = dict(fmt=MARKERS[j % 6], ms=4, color=PALETTE[j % 6], mec='white', mew=0.4, elinewidth=0.8, capsize=0, zorder=4)
        ax.errorbar(jd_to_jyear(rv.t[m]), vd[m], err[m], label=nm, **kw)
        axr.errorbar(jd_to_jyear(rv.t[m]), res[m], err[m], **kw)
    axr.axhline(0, color='k', lw=0.8)
    ax.set_ylabel('RV (m s$^{-1}$)'); axr.set_ylabel('O-C (m s$^{-1}$)'); axr.set_xlabel('Epoch (yr)')
    ax.legend(ncol=rv.ninst + 1, loc='lower left', bbox_to_anchor=(0.0, 1.07), fontsize=8, borderaxespad=0)
    ax.set_title(model.cfg['target']['name'] + f'   RMS (O-C) = {np.std(res):.2f} m s$^{{-1}}$', loc='right', fontsize=9)
    return _save(fig, path)


def rv_phased(model, c, best, path, only=None):
    rv = model.rv
    th_b = _theta(model, c, best)
    ll, b = model.log_like(th_b, blobs=True)
    names = model.blob_names()
    gam = np.array([b[names.index(f'rv_offset_{n}')] for n in rv.names])
    ps = model.planets(th_b)
    order = np.argsort(ps.sau)
    if only is not None:
        order = order[[only]]
    ncol = len(order)
    fig, axes = plt.subplots(2, ncol, figsize=(AA_ONE * 1.1 * max(ncol, 1.3), AA_ONE * 1.0), squeeze=False, sharex=True,
                             gridspec_kw=dict(height_ratios=[3, 1], hspace=0.05))
    tau = model._tau_rv
    parts = [ps.offsets_rv(i, rv.t, need_ast=False)['rv'] for i in range(ps.n)]
    total = model.rv_orbit(th_b, rv.t)
    trend = (th_b[model.idx['rv_dvdt']] * tau if 'rv_dvdt' in model.idx else 0) + \
        (0.5 * th_b[model.idx['rv_d2vdt2']] * tau ** 2 if 'rv_d2vdt2' in model.idx else 0)
    jit = th_b[model.j0:model.j0 + model.njit_rv]
    err = np.hypot(rv.err, jit[0] if model.njit_rv == 1 else jit[rv.inst])
    vd = rv.rv - gam[rv.inst] - model.sa_term - trend
    for col, i in enumerate(order):
        num = (only if only is not None else col) + 1
        ax, axr = axes[0, col], axes[1, col]
        P = ps.per_d[i]
        tp = 2455197.5 - P * (((ps.lam[i] - ps.omega[i]) / (2 * np.pi)) % 1.0)
        ph = ((rv.t - tp) / P) % 1.0
        y = vd - (total - parts[i])
        tt = tp + np.linspace(0, P, 800)
        mod = ps.offsets_rv(i, tt, need_ast=False)['rv']
        ax.plot(np.linspace(0, 1, 800), mod, color='k', lw=1.3, zorder=3)
        for j, nm in enumerate(rv.names):
            m = rv.inst == j
            kw = dict(fmt=MARKERS[j % 6], ms=3.5, color=PALETTE[j % 6], mec='white', mew=0.3, elinewidth=0.7, alpha=0.9, zorder=4)
            ax.errorbar(ph[m], y[m], err[m], label=nm if col == 0 else None, **kw)
            axr.errorbar(ph[m], y[m] - parts[i][m], err[m], **kw)
        axr.axhline(0, color='k', lw=0.8)
        ax.set_title(f'Companion {num}:  $P$ = {P:.1f} d,  $K$ = {ps.K[i]:.2f} m s$^{{-1}}$', loc='left', fontsize=9)
        axr.set_xlabel('Orbital Phase (from Periastron)')
        if col == 0:
            ax.set_ylabel('RV (m s$^{-1}$)'); axr.set_ylabel('O-C (m s$^{-1}$)')
            ax.legend(fontsize=7.5, loc='lower left', bbox_to_anchor=(0.0, 1.1), ncol=rv.ninst, borderaxespad=0)
    if model.nbody:
        fig.text(0.99, 0.995, f'N-Body Fit: Osculating Elements at JD {model.lam_ref_jd:.1f}; Residuals From the Full N-Body Model',
                 ha='right', va='bottom', fontsize=7.5, color='0.3')
    return _save(fig, path)


def interaction_signal(model, c, best, path, ndraw=40, seed=4):
    from .fit import keplerian_twin
    rng = np.random.default_rng(seed)
    rv = model.rv
    twin = keplerian_twin(model)
    th_b = _theta(model, c, best)
    tt = np.linspace(rv.t.min() - 0.03 * np.ptp(rv.t), rv.t.max() + 0.03 * np.ptp(rv.t), 2500)
    yr = jd_to_jyear(tt)
    fig, ax = plt.subplots(figsize=(AA_TWO, AA_TWO * 0.36))
    idx = _draws(c, ndraw, rng)
    mass = _mass(model, c, idx)
    sm = _colorbar(fig, ax, mass, _mass_label(model))
    for k, i in enumerate(idx):
        th = _theta(model, c, i)
        ax.plot(yr, model.rv_orbit(th, tt) - twin.rv_orbit(th, tt), color=sm.to_rgba(mass[k]), lw=0.6, alpha=0.45)
    d = model.rv_orbit(th_b, tt) - twin.rv_orbit(th_b, tt)
    ax.plot(yr, d, color='k', lw=1.3, label='MAP: N-Body $-$ Keplerian')
    ax.axhline(0, color='k', lw=0.6)
    ax.plot(jd_to_jyear(rv.t), np.interp(rv.t, tt, d), '|', color='0.35', ms=6, label='RV Epochs')
    t0 = jd_to_jyear(model.lam_ref_jd)
    ax.axvline(t0, color=PALETTE[1], lw=0.9, ls='--', label='Osculating Epoch')
    ax.set_xlabel('Epoch (yr)'); ax.set_ylabel(r'$\Delta$RV (m s$^{-1}$)')
    ax.set_title(f'{model.cfg["target"]["name"]}: Interaction Signal (Same Elements, N-Body $-$ Keplerian)', loc='left', fontsize=9)
    ax.legend(fontsize=7.5, loc='upper left', ncol=3)
    return _save(fig, path)


def along_scan(model, c, best, path):
    th_b = _theta(model, c, best)
    ll, b = model.log_like(th_b, blobs=True)
    dg = b[:5] - model.g_ref
    o_ra, o_de = _offsets_mas(model, th_b, model.a_temit, model.plx_ref)
    o_al = model.a_cx * o_ra + model.a_cy * o_de
    sig = model._sigmas(th_b)
    sig_lin = model.a_w - model.a_m0 - model.a_J @ dg
    ns = len(model.sets)
    fig, axes = plt.subplots(2, ns, figsize=(AA_TWO, AA_TWO * 0.5), squeeze=False,
                             gridspec_kw=dict(height_ratios=[3, 1], hspace=0.05, wspace=0.28))
    for k, al in enumerate(model.sets):
        m = model.a_set == k
        col = GAIA_C if al.key == 'gaia' else HIP_C
        yr = jd_to_jyear(al.t)
        ax, axr = axes[0, k], axes[1, k]
        kw = dict(fmt='o' if al.key == 'gaia' else 's', ms=4.5, color=col, mec='white', mew=0.4, elinewidth=0.7, alpha=0.85)
        ax.errorbar(yr, sig_lin[m], sig[m], label='Data: 5-Parameter Model', **kw)
        ax.plot(yr, o_al[m], 'o', color='k', ms=1.8, label='Orbit Model', zorder=5)
        r = (sig_lin[m] - o_al[m])
        axr.errorbar(yr, r, sig[m], **kw); axr.axhline(0, color='k', lw=0.8)
        chi2 = float(np.sum((r / sig[m]) ** 2))
        ax.set_title(f'{al.name}:  $\\chi^2$ = {chi2:.1f}, $N$ = {m.sum()}', loc='left', fontsize=9)
        ax.set_xticklabels([]); axr.set_xlabel('Epoch (yr)')
        if k == 0:
            ax.set_ylabel('Along-Scan Offset (mas)'); axr.set_ylabel('O-C (mas)')
            ax.legend(fontsize=7.5, loc='lower left', bbox_to_anchor=(0.0, 1.1), ncol=2, borderaxespad=0)
    return _save(fig, path)


def hgca_pm(model, c, best, path, ndraw=50, seed=3):
    if model.hgca is None:
        return None
    rng = np.random.default_rng(seed)
    h = model.hgca
    tt = np.linspace(jyear_to_jd(1988.5), jyear_to_jd(2021.0), 1200)

    def pm_curve(th, g):
        u, _, te = model.sky.path(g, tt)
        xi, eta = project(u, model.sky.tr)
        ora, ode = _offsets_mas(model, th, te, g[2])
        x, y = xi + ora, eta + ode
        return np.gradient(x, tt) * JULIAN_YEAR_D, np.gradient(y, tt) * JULIAN_YEAR_D
    fig, axes = plt.subplots(1, 2, figsize=(AA_TWO, AA_TWO * 0.38), gridspec_kw=dict(wspace=0.45))
    idx = _draws(c, ndraw, rng)
    mass = _mass(model, c, idx)
    sm = _colorbar(fig, list(axes), mass, _mass_label(model))
    yr = jd_to_jyear(tt)
    curves = [pm_curve(_theta(model, c, i), _g(model, c, i)) for i in idx]
    best_c = pm_curve(_theta(model, c, best), _g(model, c, best))
    spans = {'hip': (jd_to_jyear(h.hip.t.min()), jd_to_jyear(h.hip.t.max())),
             'gaia': (jd_to_jyear(JD_DR3_START), jd_to_jyear(JD_DR3_END))}
    spans['hg'] = (np.mean(spans['hip']), np.mean(spans['gaia']))
    cols = {'hip': HIP_C, 'hg': '#009E73', 'gaia': GAIA_C}
    labs = {'hip': 'Hipparcos', 'hg': 'Hipparcos$-$Gaia', 'gaia': 'Gaia EDR3'}
    pred = None
    if 'hgca_model_pmra_hip' in c:
        pred = np.array([c[f'hgca_model_{l}'][best] for l in ('pmra_hip', 'pmdec_hip', 'pmra_hg', 'pmdec_hg', 'pmra_gaia', 'pmdec_gaia')])
    for d, ax in enumerate(axes):
        for k, cv in enumerate(curves):
            ax.plot(yr, cv[d], color=sm.to_rgba(mass[k]), lw=0.6, alpha=0.4)
        ax.plot(yr, best_c[d], color='k', lw=1.2, label='Instantaneous Model')
        for j, (lab, era, edec, mu, C) in enumerate(h.meas):
            s0, s1 = spans[lab]
            ax.errorbar(0.5 * (s0 + s1), mu[d], yerr=np.sqrt(C[d, d]), xerr=0.5 * (s1 - s0), fmt='os^'[j], ms=5,
                        color=cols[lab], mec='white', mew=0.5, capsize=0, elinewidth=1.2, zorder=5, label=labs[lab])
            if pred is not None:
                ax.plot(0.5 * (s0 + s1), pred[2 * j + d], marker='x', color='k', ms=6, mew=1.3, zorder=6,
                        ls='none', label='Model (Catalog-Equivalent)' if j == 0 else None)
        ax.set_xlabel('Epoch (yr)')
        ax.set_ylabel(r'$\mu_{\alpha*}$ (mas yr$^{-1}$)' if d == 0 else r'$\mu_\delta$ (mas yr$^{-1}$)')
    axes[0].legend(fontsize=7.5, loc='upper center', bbox_to_anchor=(1.1, -0.2), ncol=5)
    chi2 = c['chi2_hgca'][best] if 'chi2_hgca' in c else np.nan
    axes[0].set_title(f'HGCA ({model.hgca_mode.title()}):  $\\chi^2$ = {chi2:.1f} for 6 Values', loc='left', fontsize=9)
    return _save(fig, path)


def corner_colors(model):
    cm = sky_colormap(model)
    dens = matplotlib.colors.LinearSegmentedColormap.from_list(
        'corner', ['#ffffff', cm(1.0), cm(0.7), cm(0.4), cm(0.1)])
    return dens, matplotlib.colors.to_hex(cm(0.45))


SIGMA_LEVELS = 1.0 - np.exp(-0.5 * np.array([0.5, 1.0, 1.5, 2.0]) ** 2)


def _corner_density_contours(fig, X, nb, sigma, cmap):
    from scipy.ndimage import gaussian_filter
    K = X.shape[1]
    axes = np.array(fig.axes).reshape(K, K)
    for k in range(K):
        lo, md, hi = np.percentile(X[:, k], [15.865, 50, 84.135])
        dig = max(0, int(np.ceil(-np.log10(max(min(hi - md, md - lo), 1e-12)))) + 1)
        axes[k, k].set_title(f'${md:.{dig}f}^{{+{hi - md:.{dig}f}}}_{{-{md - lo:.{dig}f}}}$', fontsize=10)
    for i in range(1, K):
        for j in range(i):
            ax = axes[i, j]
            xl, yl = ax.get_xlim(), ax.get_ylim()
            H, xe, ye = np.histogram2d(X[:, j], X[:, i], bins=nb, range=[sorted(xl), sorted(yl)])
            Hs = gaussian_filter(H, sigma) if sigma else H
            flat = np.sort(Hs.ravel())[::-1]
            cum = np.cumsum(flat) / flat.sum()
            lev = np.unique([flat[min(np.searchsorted(cum, q), len(flat) - 1)] for q in SIGMA_LEVELS[::-1]])
            show = np.ma.masked_where((H.T == 0) | (Hs.T < lev[0]), H.T)
            ax.pcolormesh(xe, ye, show, cmap=cmap, shading='flat', zorder=2)
            xc, yc = 0.5 * (xe[1:] + xe[:-1]), 0.5 * (ye[1:] + ye[:-1])
            if len(lev) > 1 or (len(lev) == 1 and lev[0] > 0):
                ax.contour(xc, yc, Hs.T, levels=lev, colors='k', linewidths=0.8, zorder=3)
            ax.set_xlim(xl); ax.set_ylim(yl)


def corner_plots(model, c, path):
    import corner
    from .results import derived
    d = derived(model, c)
    outs = []
    for i in range(model.N):
        if not model.astro[i]:
            continue
        t = f'[{i + 1}] ' if model.N > 1 else ''
        keys = ['Mpri (Msun)', t + 'Msec (Mjup)', t + 'a (AU)', t + 'period (yr)', t + 'eccentricity', t + 'omega (deg)',
                t + 'inclination (deg)', t + 'asc. node (deg) [Gaia NSS]']
        labels = [r'$M_\mathrm{pri}$ ($M_\odot$)', r'$M_\mathrm{sec}$ ($M_\mathrm{Jup}$)', r'$a$ (AU)', r'$P$ (yr)', r'$e$',
                  r'$\omega$ (deg)', r'$i$ (deg)', r'$\Omega$ (deg)']
        X = np.c_[[d[k] for k in keys]].T
        for j in (5, 7):
            mu = np.degrees(np.angle(np.mean(np.exp(1j * np.radians(X[:, j]))))) % 360
            X[:, j] = mu + (X[:, j] - mu + 180) % 360 - 180
        pc = model.cfg.get('plot') or {}
        nb = int(pc.get('corner_bins', 40))
        dens, line = corner_colors(model)
        fig = corner.corner(X, labels=labels, color=line, quantiles=[0.15865, 0.5, 0.84135], show_titles=False, max_n_ticks=3,
                            bins=nb, smooth=None, smooth1d=None, plot_density=False, plot_contours=False,
                            plot_datapoints=False,
                            hist_kwargs=dict(color=line, lw=1.2, histtype='step'),
                            fig=plt.figure(figsize=(max(AA_TWO, 1.45 * X.shape[1]),) * 2), labelpad=0.2,
                            title_kwargs=dict(fontsize=10), label_kwargs=dict(fontsize=11))
        npt = int(pc.get('corner_max_points', 15000))
        Xs = X if len(X) <= npt else X[np.random.default_rng(0).choice(len(X), npt, replace=False)]
        axs = np.array(fig.axes).reshape(X.shape[1], X.shape[1])
        for a in range(1, X.shape[1]):
            for b in range(a):
                ax = axs[a, b]
                xl, yl = ax.get_xlim(), ax.get_ylim()
                ax.plot(Xs[:, b], Xs[:, a], 'o', ms=1.0, mew=0, alpha=0.12, color=line, rasterized=True, zorder=1)
                ax.set_xlim(xl); ax.set_ylim(yl)
        _corner_density_contours(fig, X, nb, pc.get('corner_contour_smooth', 1.5), dens)
        for ax in fig.axes:
            ax.grid(False); ax.minorticks_off()
        if model.N > 1:
            fig.suptitle(f'Companion {i + 1}', x=0.75, y=0.92, fontsize=11)
        outs.append(_save(fig, f'{path}_companion{i + 1}' if model.N > 1 else path))
    return outs


def all_figures(model, c, outdir, tag):
    style()
    best = int(np.nanargmax(c['lnp']))
    files = []
    if model.has_ast:
        files.append(sky_orbit(model, c, best, f'{outdir}/{tag}_sky_orbit'))
        files.append(along_scan(model, c, best, f'{outdir}/{tag}_along_scan'))
    if model.rv is not None:
        files.append(rv_timeseries(model, c, best, f'{outdir}/{tag}_rv'))
        files.append(rv_phased(model, c, best, f'{outdir}/{tag}_rv_phased'))
        if model.N > 1:
            for k in range(model.N):
                files.append(rv_phased(model, c, best, f'{outdir}/{tag}_rv_phased_companion{k + 1}', only=k))
        if model.nbody and model.N > 1:
            files.append(interaction_signal(model, c, best, f'{outdir}/{tag}_interaction'))
    if model.hgca is not None:
        files.append(hgca_pm(model, c, best, f'{outdir}/{tag}_hgca'))
    files += corner_plots(model, c, f'{outdir}/{tag}_corner')
    return files
