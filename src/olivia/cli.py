USAGE = """Command line:  olivia init | fit | summary | plot | check

  olivia fetch --gaia-dr4-id 3537576785745979904 [--hip 54060 --hip-zip ResRec_JavaTool_2014.zip]
  olivia settings --hip-iad-dir 'C:\\Users\\me\\Downloads\\Hipparcos\\IAD' --gaia-epochs-dir 'C:\\Users\\me\\Downloads\\GaiaDR4' \
                --hgca /mnt/c/Users/me/Downloads/HGCA_vEDR3.fits
  olivia init --name "GJ 676 A" --gaia-dr4-id 5925209583053212800 --hip 85647 \
            --gaia-epochs gaia_dr4_epochs_5925209583053212800.csv --rv GJ676A_RV.dat \
            [--hip-iad H085647.d] [--hgca HGCA_vEDR3.fits] [--mpri 0.703 0.024] [--vr -39.04] \
            [--nplanets 2 --planet 1053,125,0.32 --planet 11800,100,0.18] [--rv-trend linear]
  olivia fit config.yaml [--label name]     (every fit: new folder out/<date_time>_<label>/)
  olivia fit config.yaml --stage mcmc [--run <folder>]
  olivia runs config.yaml                   (list runs; summary/plot/check/dynamics use the latest, or --run <folder>)
  olivia dynamics config.yaml [--ndraw 200] [--orbits 2000] [--resonance 2:1]
  olivia compare run1/config.yaml run2/config.yaml ...
  olivia summary config.yaml      (posterior table, warnings and the results CSV)
  olivia table config.yaml [--names b,c] [--no-benchmark]   (only the results CSV: one row per companion)
  olivia plot config.yaml         (figures)
  olivia check config.yaml        (data diagnostics, size of perspective acceleration / SA, linearisation)
"""
import argparse
import os
import sys
import warnings
import numpy as np
from . import config as cfgmod
from .constants import JD_HIP, JD_DR4, JULIAN_YEAR_D, A_V, MAS2RAD


def _abs(p):
    return os.path.abspath(os.path.expanduser(p)) if p else None


def cmd_settings(a):
    from .paths import write_settings, load_settings, SETTINGS, native_path
    if any(v is not None for v in (a.hip_iad_dir, a.gaia_epochs_dir, a.hgca, a.rv_dir)):
        p = write_settings(dict(hip_iad_dir=a.hip_iad_dir, gaia_epochs_dir=a.gaia_epochs_dir, hgca=a.hgca, rv_dir=a.rv_dir))
        print('wrote', p)
    s = load_settings().get('paths', {})
    print(f'settings file: {SETTINGS}')
    for k, v in s.items():
        n = native_path(v)
        print(f'  {k:16s} {v}' + (f'  ->  {n}' if n != v else '') + ('' if n is None or os.path.exists(n) else '   (NOT FOUND)'))


def cmd_fetch(a):
    from . import fetch
    if a.gaia_dr4_id:
        for sid, p in fetch.fetch_gaia_dr4_epochs(a.gaia_dr4_id, a.outdir, retrieval_type=a.retrieval_type).items():
            print('Gaia DR4 epochs:', p)
    if a.gaia_xml:
        for sid, p in fetch.epochs_from_xml(a.gaia_xml, a.outdir, ids=a.gaia_dr4_id).items():
            print('Gaia DR4 epochs:', p)
    if a.hip:
        print('Hipparcos-2 IAD:', fetch.hip2_iad(a.hip, a.hip_zip, a.outdir, download=a.download_hip_zip))


def cmd_init(a):
    from .io import read_gaia_dr4_csv, read_hip2_iad, read_rv, read_hgca
    from .astrometry import linear_5p
    from . import fetch
    if not a.gaia_epochs:
        if not a.gaia_dr4_id:
            sys.exit('give --gaia-epochs or --gaia-dr4-id (to fetch the DR4 epoch astrometry)')
        a.gaia_epochs = fetch.fetch_gaia_dr4_epochs(a.gaia_dr4_id, a.data_dir)[int(a.gaia_dr4_id)]
        print('fetched', a.gaia_epochs)
    if not a.hip_iad and a.hip and (a.hip_zip or a.download_hip_zip):
        a.hip_iad = fetch.hip2_iad(a.hip, a.hip_zip, a.data_dir, download=a.download_hip_zip)
        print('Hipparcos-2 IAD:', a.hip_iad)
    cfg = cfgmod.merge(cfgmod.DEFAULTS, {})
    cfg['target'].update(name=a.name, gaia_dr4_id=a.gaia_dr4_id, hip_id=a.hip)
    cfg['data'].update(gaia_epochs=_abs(a.gaia_epochs), rv=_abs(a.rv), hip_iad=_abs(a.hip_iad), hgca=_abs(a.hgca))
    rv = read_rv(cfg['data']['rv'])
    if a.instruments:
        cfg['data']['rv_instruments'] = a.instruments.split(',')
    cfg['data']['rv_sa_corrected'] = [True] * rv.ninst
    g = read_gaia_dr4_csv(cfg['data']['gaia_epochs'])
    x, chi2 = linear_5p(g, JD_DR4)
    print(f"Gaia DR4: {len(g)} transits, source_id {g.meta.get('source_id')}, comparison point "
          f"({g.tangent[0]:.6f}, {g.tangent[1]:.6f}); linear 5p: plx = {x[2]:.4f} mas, pm = ({x[3]:.3f}, {x[4]:.3f}) mas/yr, "
          f"chi2/dof = {chi2 / (len(g) - 5):.2f}")
    if a.gaia_dr4_id and str(g.meta.get('source_id')) != str(a.gaia_dr4_id):
        warnings.warn(f"--gaia-dr4-id {a.gaia_dr4_id} differs from the source_id in the epoch file ({g.meta.get('source_id')})")
    vr = a.vr
    if cfg['data']['hip_iad']:
        h = read_hip2_iad(cfg['data']['hip_iad'])
        s = h.meta['solution']
        print(f"Hipparcos IAD: {len(h)} abscissae ({h.meta['n_rejected']} rejected records dropped), solution type "
              f"{h.meta['isol_n']}, catalogue plx = {s['Plx']:.2f} mas, error inflation u = {h.meta['inflation']:.3f}")
    if cfg['data']['hgca'] and a.hip:
        row = read_hgca(cfg['data']['hgca'], hip_id=a.hip)
        if row is None:
            print('HIP not found in the HGCA')
        elif vr is None and row.get('radial_velocity') is not None and np.isfinite(row['radial_velocity']):
            vr = float(row['radial_velocity'])
            print(f'systemic RV from the HGCA (Gaia): {vr:.3f} km/s')
    if vr is None:
        vr = 0.0
        warnings.warn('no systemic radial velocity given (--vr): perspective acceleration is set to zero')
    cfg['star']['radial_velocity_kms'] = float(vr)
    cfg['star']['mpri'] = [a.mpri[0], a.mpri[1] if len(a.mpri) > 1 else None]
    mu = np.hypot(x[3], x[4])
    dt = (JD_DR4 - JD_HIP) / JULIAN_YEAR_D
    persp = 2 * mu * vr * x[2] / A_V * MAS2RAD * dt ** 2 / 2
    sa = 1e3 * A_V * mu / x[2] * mu * MAS2RAD
    print(f'expected perspective-acceleration shift between J2017.5 and J1991.25: ~{abs(persp):.2f} mas; '
          f'RV secular acceleration: {sa:.3f} m/s/yr (set data.rv_sa_corrected per instrument)')
    cfg['model']['nplanets'] = a.nplanets
    cfg['model']['rv_trend'] = a.rv_trend
    cfg['planets'] = []
    for p in a.planet or []:
        t = p.split(',')
        g = dict(P_days=float(t[0]), K_ms=float(t[1]), e=float(t[2]) if len(t) > 2 and t[2] else 0.1,
                 astrometry={'rv': False, 'ast': True}.get(t[3] if len(t) > 3 else 'auto', 'auto'))
        if a.prange:
            g['P_range_days'] = [g['P_days'] / a.prange, g['P_days'] * a.prange]
        cfg['planets'].append(g)
    if len(cfg['planets']) != a.nplanets:
        print(f'NOTE: give {a.nplanets} --planet P,K,e guesses (or a start_file) before fitting')
    out = a.output or 'config.yaml'
    cfgmod.dump(cfg, out)
    print('wrote', out)


def _load(path, run=None):
    from .fit import build_model, load_chain
    from .paths import find_run_dir
    if os.path.isdir(path):
        out = os.path.abspath(path)
        base = os.path.dirname(os.path.dirname(out))
        ri = os.path.join(out, 'run_info.yaml')
        if os.path.isfile(ri):
            import yaml
            base = (yaml.safe_load(open(ri)) or {}).get('base_dir', base)
        if not os.path.isfile(os.path.join(out, 'config_used.yaml')):
            sys.exit(f'{path}: not a run folder (no config_used.yaml)')
    else:
        cfg0 = cfgmod.load(path)
        base = os.path.dirname(os.path.abspath(path))
        out = find_run_dir(os.path.join(base, cfg0.get('output_dir', 'out')), run)
        if out is None:
            sys.exit(f'no run yet for {path}: run "olivia fit {path}" first')
    print(f'run folder: {out}')
    cfg = cfgmod.load(os.path.join(out, 'config_used.yaml'))
    tag = cfg['target']['name'].replace(' ', '_')
    model = build_model(cfg, base)
    mp = os.path.join(out, f'{tag}_map.txt')
    if os.path.exists(mp):
        model.relinearize(np.loadtxt(mp))
    ch = os.path.join(out, f'{tag}_chain.fits')
    c = load_chain(ch, cfg['sampler'].get('burn_frac', 0.5)) if os.path.exists(ch) else None
    return cfg, model, c, out, tag


def cmd_fit(a):
    from .fit import run
    run(a.config, stage=a.stage, run_name=a.run, label=a.label)


def cmd_runs(a):
    from .paths import list_runs, find_run_dir
    cfg = cfgmod.load(a.config)
    root = os.path.join(os.path.dirname(os.path.abspath(a.config)), cfg.get('output_dir', 'out'))
    latest = find_run_dir(root)
    print(f'{"run folder":45s} {"model":9s} {"N":>2s} {"MAP ln p":>10s}  chain')
    for d in list_runs(root):
        p = os.path.join(root, d)
        c = cfgmod.load(os.path.join(p, 'config_used.yaml'))
        tag = c['target']['name'].replace(' ', '_')
        lp = ''
        mp = os.path.join(p, f'{tag}_map.txt')
        if os.path.exists(mp):
            h = open(mp).readline()
            lp = h.split('lnp=')[1].split()[0] if 'lnp=' in h else ''
        kind = 'N-body' if str(c['model'].get('interactions')).lower() == 'nbody' else 'Keplerian'
        print(f'{d:45s} {kind:9s} {str(c["model"]["nplanets"]):>2s} {lp:>10s}  '
              f'{"yes" if os.path.exists(os.path.join(p, f"{tag}_chain.fits")) else "no"}'
              f'{"   <- latest" if latest and os.path.abspath(p) == os.path.abspath(latest) else ""}')


def cmd_summary(a):
    from .results import table, flat
    cfg, model, c, out, tag = _load(a.config, a.run)
    if c is None:
        sys.exit('no chain yet: run olivia fit')
    from .diagnostics import run_warnings, sampler_info, format_warnings
    f = flat(c)
    txt, _ = table(model, f, f['lnp'])
    ws = run_warnings(model, c, sampler_info(os.path.join(out, f'{tag}_chain.fits')))
    txt += '\n\n' + format_warnings(ws)
    print(txt)
    p = os.path.join(out, f'{tag}_posterior.txt')
    open(p, 'w').write(txt + '\n')
    print('wrote', p)
    _write_table(model, c, out, tag, ws, names=None, bench=True, path=None)


def _write_table(model, c, out, tag, ws, names, bench, path):
    from .tables import system_rows, write_csv
    rows = system_rows(model, c, out, tag, names=names, warnings=ws, bench=bench)
    p = write_csv(rows, path or os.path.join(out, f'{tag}_results.csv'))
    print('wrote', p, f'({len(rows)} companion row(s))')
    return p


def cmd_table(a):
    from .diagnostics import run_warnings, sampler_info
    cfg, model, c, out, tag = _load(a.config, a.run)
    if c is None:
        sys.exit('no chain yet: run olivia fit')
    ws = run_warnings(model, c, sampler_info(os.path.join(out, f'{tag}_chain.fits')))
    names = [x.strip() for x in a.names.split(',')] if a.names else None
    _write_table(model, c, out, tag, ws, names, not a.no_benchmark, a.output)


def cmd_table_columns(a):
    from .tables import COLUMNS
    for n, u, d in COLUMNS:
        print(f'{n:36s} {u:12s} {d}')


def cmd_plot(a):
    from .plotting import all_figures
    from .results import flat
    cfg, model, c, out, tag = _load(a.config, a.run)
    if c is None:
        sys.exit('no chain yet: run olivia fit')
    for f in all_figures(model, flat(c), out, tag):
        print('wrote', f)


def cmd_dynamics(a):
    from .results import flat
    from . import dynamics
    cfg, model, c, out, tag = _load(a.config, a.run)
    if c is None:
        sys.exit('no chain yet: run olivia fit')
    if a.ndraw is not None:
        model.cfg['nbody']['dynamics_draws'] = a.ndraw
    if a.orbits is not None:
        model.cfg['nbody']['dynamics_orbits'] = a.orbits
    if a.megno_orbits is not None:
        model.cfg['nbody']['megno_orbits'] = a.megno_orbits
    if a.resonance:
        model.cfg['nbody']['resonance'] = [int(x) for x in a.resonance.split(':')]
    txt, f = dynamics.run(model, flat(c), out, tag)
    print('wrote', f)


def cmd_compare(a):
    from .fit import build_model
    print(f'{"run":60s} {"model":10s} {"k":>3s} {"ln L":>10s} {"BIC":>10s}')
    for cpath in a.configs:
        cfg, model, c, out, tag = _load(cpath)
        name = f'{cfg["target"]["name"]} [{os.path.basename(out)}]'
        n = (len(model.rv) if model.rv is not None else 0) + int(len(model.a_w) if model.has_ast else 0)
        th = np.loadtxt(os.path.join(out, f'{tag}_map.txt'))
        if model.has_ast:
            model.relinearize(th)
        ll = model.log_like(th)
        print(f'{name:60s} {"N-body" if model.nbody else "Keplerian":10s} {model.ndim:3d} {ll:10.3f} '
              f'{-2 * ll + model.ndim * np.log(n):10.3f}')


def _data_report(cfg, model):
    d = cfg['data']
    print(f"target: {cfg['target']['name']}  (Gaia DR4 {cfg['target'].get('gaia_dr4_id')}, HIP {cfg['target'].get('hip_id')})")
    if model.rv is not None:
        per = ', '.join(f'{n}: {int((model.rv.inst == k).sum())}' for k, n in enumerate(model.rv.names))
        print(f"RVs:        {len(model.rv)} points ({per})  <- {d.get('rv')}")
    else:
        print('RVs:        none')
    for al in model.sets:
        src = d.get('gaia_epochs') if al.key == 'gaia' else d.get('hip_iad')
        print(f'{al.name + ":":11s} {len(al.t)} along-scan measurements  <- {src}')
    if not any(al.key == 'gaia' for al in model.sets):
        print('Gaia DR4:   not used')
    if not any(al.key == 'hip' for al in model.sets):
        print('Hipparcos:  not used')
    mode = (cfg['model'].get('hgca') or {}).get('mode', 'check')
    print(f"HGCA:       {'mode ' + mode if model.hgca is not None else 'not used'}  <- {d.get('hgca')}")
    if model.has_ast:
        print(f'systemic RV for perspective acceleration: {model.sky.vr:.3f} km/s')
    for k in range(model.N):
        print(f'companion {k + 1}: {"astrometric orbit" if model.astro[k] else "RV-only"} ({model.astro_reason[k]})')
    print(f'{model.ndim} sampled parameters: {", ".join(model.names)}')


def cmd_check(a):
    from .fit import build_model
    from .paths import find_run_dir
    if not os.path.isdir(a.config):
        cfg = cfgmod.load(a.config)
        base = os.path.dirname(os.path.abspath(a.config))
        if a.run is None and find_run_dir(os.path.join(base, cfg.get('output_dir', 'out')), None) is None:
            N = cfg['model'].get('nplanets', 'auto')
            guesses = sorted(cfg.get('planets') or [], key=lambda g: -g.get('K_ms', 0))
            note = None
            if N in (None, 'auto'):
                cfg['model']['nplanets'], cfg['planets'] = 0, []
                note = ('nplanets: auto -> the number of companions is chosen by olivia fit (BIC + periodogram); '
                        'data checked without companions')
            elif not cfg.get('start_file'):
                n = min(int(N), len(guesses))
                cfg['model']['nplanets'], cfg['planets'] = n, guesses[:n]
                if n < int(N):
                    note = (f'nplanets: {N} but {len(guesses)} guesses -> olivia fit takes the others from the residual '
                            f'periodogram; data checked with {n} companion(s)')
            model = build_model(cfg, base, verbose=False)
            if note:
                print(note)
            _data_report(cfg, model)
            if model.has_ast:
                print(f'reference astrometric solution (J{cfg["model"]["reference_epoch_jyear"]}): {model.g_ref}')
            print('all data read; next: olivia fit', a.config)
            return
    cfg, model, c, out, tag = _load(a.config, a.run)
    _data_report(cfg, model)
    if model.has_ast:
        print(f'reference astrometric solution (J{cfg["model"]["reference_epoch_jyear"]}): {model.g_ref}')
    print(f'secular acceleration of the RVs: {getattr(model, "sa_rate", 0):.4f} m/s/yr')
    if c is not None:
        from .results import flat
        f = flat(c)
        th = np.array([f[n][np.nanargmax(f['lnp'])] for n in model.names])
        print(f'linearisation error at the best sample: {model.linearization_error(th) * 1e3:.4f} uas')


def cmd_campaign(a):
    os.environ.setdefault('OMP_NUM_THREADS', '1')
    from . import campaign
    if a.action == 'run':
        campaign.run(a.file, workers=a.workers, only=a.only, dry_run=a.dry_run, variants=a.variant)
    elif a.action == 'status':
        campaign.status(a.file)
    elif a.action == 'bench':
        campaign.bench(a.file)
    else:
        from .analysis import analyse
        analyse(a.file, figures=('sky' if (a.figures and a.sky_only) else a.figures), dr4_rv=a.dr4_rv, workers=a.workers or 1,
                hosts=a.only)


def main(argv=None):
    ap = argparse.ArgumentParser(prog='olivia', description=USAGE, formatter_class=argparse.RawDescriptionHelpFormatter)
    from . import __version__
    ap.add_argument('--version', action='version', version=f'olivia {__version__}')
    sp = ap.add_subparsers(dest='cmd', required=True)
    s = sp.add_parser('init')
    s.add_argument('--name', required=True); s.add_argument('--gaia-dr4-id'); s.add_argument('--hip', type=int)
    s.add_argument('--gaia-epochs', help='DR4 epoch CSV; if omitted it is fetched with --gaia-dr4-id')
    s.add_argument('--rv', required=True); s.add_argument('--data-dir', default='.')
    s.add_argument('--hip-zip', help='ResRec_JavaTool_2014.zip (Hipparcos-2 IAD archive)')
    s.add_argument('--download-hip-zip', action='store_true', help='download the 350 MB archive once into the cache')
    s.add_argument('--prange', type=float, help='restrict each period to [P/f, P*f] around the guess')
    s.add_argument('--hip-iad'); s.add_argument('--hgca'); s.add_argument('--instruments', help='comma-separated names')
    s.add_argument('--mpri', type=float, nargs='+', default=[1.0]); s.add_argument('--vr', type=float)
    s.add_argument('--nplanets', type=int, default=1); s.add_argument('--planet', action='append', help='P_days,K_ms[,e[,rv|ast]]  (rv: RV-only companion)')
    s.add_argument('--rv-trend', default='none', choices=['none', 'linear', 'quadratic']); s.add_argument('-o', '--output')
    s.set_defaults(f=cmd_init)
    s = sp.add_parser('settings', help='store data folders once (~/.config/olivia/settings.yaml)')
    s.add_argument('--hip-iad-dir'); s.add_argument('--gaia-epochs-dir'); s.add_argument('--hgca'); s.add_argument('--rv-dir')
    s.set_defaults(f=cmd_settings)
    s = sp.add_parser('fetch', help='download DR4 epoch astrometry / extract Hip-2 IAD')
    s.add_argument('--gaia-dr4-id', nargs='*'); s.add_argument('--gaia-xml'); s.add_argument('--hip', type=int)
    s.add_argument('--hip-zip'); s.add_argument('--download-hip-zip', action='store_true')
    s.add_argument('--retrieval-type', default='EPOCH_ASTROMETRY'); s.add_argument('--outdir', default='.')
    s.set_defaults(f=cmd_fetch)
    s = sp.add_parser('fit', help='new run folder <output_dir>/<date_time>_<label>/ (stage mcmc: continue the latest or --run)')
    s.add_argument('config'); s.add_argument('--stage', default='all', choices=['all', 'map', 'mcmc'])
    s.add_argument('--label', help='suffix of the run folder name (default: e.g. nbody_2p, or run_label in the config)')
    s.add_argument('--run', help='run folder to continue with --stage mcmc (default: latest)')
    s.set_defaults(f=cmd_fit)
    for name, fn in (('summary', cmd_summary), ('plot', cmd_plot), ('check', cmd_check)):
        s = sp.add_parser(name); s.add_argument('config', help='config file, or a run folder')
        s.add_argument('--run', help='run folder name (or part of it); default: the latest run'); s.set_defaults(f=fn)
    s = sp.add_parser('table', help='results CSV of a run: one row per companion, the same columns for every run')
    s.add_argument('config', help='config file, or a run folder')
    s.add_argument('--run', help='run folder name (or part of it); default: the latest run')
    s.add_argument('--names', help='companion labels, innermost first, e.g. c,b,d (default: target.companion_names)')
    s.add_argument('--no-benchmark', action='store_true', help='skip the timing of the likelihood')
    s.add_argument('-o', '--output', help='output file (default: <run folder>/<tag>_results.csv)')
    s.set_defaults(f=cmd_table)
    s = sp.add_parser('table-columns', help='list the columns of the results CSV with units and meaning')
    s.set_defaults(f=cmd_table_columns)
    s = sp.add_parser('runs', help='list the run folders of a config'); s.add_argument('config'); s.set_defaults(f=cmd_runs)
    s = sp.add_parser('dynamics', help='resonant angles + MEGNO stability of the posterior (N-body systems)')
    s.add_argument('config'); s.add_argument('--run'); s.add_argument('--ndraw', type=int); s.add_argument('--orbits', type=int)
    s.add_argument('--megno-orbits', type=int, help='MEGNO integration length in inner orbits (default 1e5)')
    s.add_argument('--resonance', help='p:q to analyse, e.g. 2:1 (default: nearest low-order ratio)')
    s.set_defaults(f=cmd_dynamics)
    s = sp.add_parser('compare', help='ln L and BIC of several runs (their MAP files)')
    s.add_argument('configs', nargs='+', help='config files (latest run of each) or run folders'); s.set_defaults(f=cmd_compare)
    s = sp.add_parser('campaign', help='many systems from one manifest: run / status / bench / analyse')
    s.add_argument('action', choices=['run', 'status', 'bench', 'analyse', 'analyze'])
    s.add_argument('file', help='campaign manifest (campaign.yaml)')
    s.add_argument('--workers', type=int, help='run: parallel jobs (default: campaign.workers)')
    s.add_argument('--only', nargs='+', help='run: only these hosts (e.g. "HD 111232" HD125612)')
    s.add_argument('--dry-run', action='store_true', help='run: list the jobs without running them')
    s.add_argument('--variant', nargs='+', help='run: only these variants (e.g. dr3_prior)')
    s.add_argument('--figures', action='store_true', help='analyse: also make the figure set of every adopted run')
    s.add_argument('--sky-only', action='store_true', help='analyse: with --figures, only the sky-orbit figures')
    s.add_argument('--dr4-rv', action='store_true', help='analyse: DR4 + RV version (no Hipparcos/HGCA) -> analysis_dr4_rv/')
    s.set_defaults(f=cmd_campaign)
    a = ap.parse_args(argv)
    try:
        a.f(a)
    except cfgmod.ConfigError as e:
        sys.exit(f'configuration error: {e}')


if __name__ == '__main__':
    main()
