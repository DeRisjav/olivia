import copy
import hashlib
import json
import os
import re
import sys
import time
import traceback
import numpy as np
import yaml
from . import config as cfgmod

CAMPAIGN_DEFAULTS = {
    'campaign': {
        'root': 'runs',
        'rv_pattern': 'rv/{slug}.dat',
        'gaia_pattern': 'gaia/{gaia_dr4_id}.csv',
        'workers': 10,
        'seed': 1,
        'procedure': 'software',
        'parallax_prior': False,
        'figures': False,
    },
    'settings': {
        'model': {'hip': {'use': False}, 'hgca': {'mode': 'off'}},
        'sampler': {'kind': 'emcee', 'nwalkers': 64, 'nsteps': 30000, 'thin': 20, 'burn_frac': 0.5},
    },
    'start': {'all_companions_astrometric': False},
    'analysis': {'detection_dchi2': 25.0, 'report_true_mass': 'sig_i_up < 20 and sig_i_lo < 20',
                 'dof': 'n_al - 5 - 7 * n_companions', 'interval': 68, 'injection_interval': 95},
}

PAPER_PRESET = {
    'campaign': {'parallax_prior': True},
    'settings': {
        'model': {'rv_jitter': 'shared', 'hip': {'use': False}, 'hgca': {'mode': 'off'},
                  'parallax_prior': 'gaussian', 'orbit_parallax': 'fixed', 'interactions': 'keplerian'},
        'priors': {'rv_jitter_ms': [1e-5, 1e3], 'inclination': 'sin', 'mass_prior': 'orvara'},
        'sampler': {'kind': 'ptemcee', 'ntemps': 10, 'nwalkers': 100, 'nsteps': 100000, 'thin': 50, 'burn_frac': 0.5},
    },
    'start': {'rv_only': 'mcmc', 'rv_only_sampler': {}, 'rv_only_nstart': 24, 'scan_inc_step_deg': 1.0,
              'scan_node_step_deg': 10.0, 'scan_rounds': 2, 'refine': True, 'all_companions_astrometric': True},
    'adoption': {'rule': 'max_lnp_post_burn'},
}

ADOPTION_RULE_TEXT = ('Both runs are compared by the highest log-posterior reached by their cold chains after burn-in '
                      '(the lowest total chi^2 = -2 ln p, up to a constant). The run with the higher value is adopted. '
                      'If one run failed, the other is adopted. The prior on i is symmetric about 90 deg, so the '
                      'comparison is driven by the likelihood.')


def slug(host):
    return re.sub(r'[^A-Za-z0-9+-]+', '', host.replace(' ', ''))


def load_manifest(path):
    with open(path) as fh:
        man = cfgmod._numbers(yaml.safe_load(fh) or {})
    user = {k: v for k, v in man.items() if k not in ('targets', 'simulations')}
    base = CAMPAIGN_DEFAULTS
    if str((user.get('campaign') or {}).get('procedure', 'software')).lower() == 'paper':
        base = cfgmod.merge(cfgmod.merge(CAMPAIGN_DEFAULTS, {'settings': {'sampler': {}}}), PAPER_PRESET)
    out = cfgmod.merge(base, user)
    out['targets'] = man.get('targets') or []
    out['simulations'] = man.get('simulations') or []
    out['_path'] = os.path.abspath(path)
    out['_base'] = os.path.dirname(os.path.abspath(path))
    root = os.path.expanduser(out['campaign']['root'])
    out['_root'] = root if os.path.isabs(root) else os.path.join(out['_base'], root)
    return out


def _abs(man, p):
    if p is None:
        return None
    p = os.path.expanduser(str(p))
    return p if os.path.isabs(p) else os.path.join(man['_base'], p)


def target_config(man, tgt, planets=None, overrides=None, sampler=None):
    s = copy.deepcopy(man['settings'])
    pls = copy.deepcopy(planets if planets is not None else tgt['planets'])
    if man['start'].get('all_companions_astrometric', False):
        for p in pls:
            p.setdefault('astrometry', True)
    rv = tgt.get('rv') or man['campaign']['rv_pattern'].format(slug=slug(tgt['host']), host=tgt['host'])
    rv = [_abs(man, r) for r in rv] if isinstance(rv, list) else _abs(man, rv)
    ge = tgt.get('gaia_epochs')
    if not ge and tgt.get('gaia_dr4_id'):
        pats = [man['campaign']['gaia_pattern'], 'gaia/gaia_dr4_epochs_{gaia_dr4_id}.csv', 'gaia/{slug}.csv']
        cands = [_abs(man, q.format(gaia_dr4_id=tgt['gaia_dr4_id'], slug=slug(tgt['host']))) for q in pats]
        ge = next((c for c in cands if os.path.exists(c)), None)
    names = tgt.get('rv_instruments')
    if names in (None, 'auto'):
        names = auto_instrument_names(rv)
    cfg = {
        'target': {'name': tgt.get('name', tgt['host']), 'gaia_dr4_id': tgt.get('gaia_dr4_id'),
                   'hip_id': tgt.get('hip_id')},
        'data': {'rv': rv, 'rv_instruments': names, 'rv_sa_corrected': tgt.get('rv_sa_corrected'),
                 'gaia_epochs': _abs(man, ge)},
        'star': {'mpri': tgt['mpri'],
                 'parallax_mas': tgt.get('parallax_mas') if man['campaign'].get('parallax_prior') else None,
                 'radial_velocity_kms': tgt.get('radial_velocity_kms', None if tgt.get('hip_id') else 0.0)},
        'model': {'nplanets': len(pls)},
        'planets': pls,
    }
    cfg = cfgmod.merge(s, cfg)
    for extra in (tgt.get('settings'), overrides):
        if extra:
            cfg = cfgmod.merge(cfg, extra)
    if sampler:
        cfg['sampler'] = cfgmod.merge(cfg['sampler'], sampler)
    cfg['sampler'].setdefault('seed', man['campaign']['seed'])
    full = cfgmod.merge(cfgmod.DEFAULTS, __import__("olivia.paths", fromlist=["x"]).load_settings())
    full = cfgmod.merge(full, cfg)
    cfgmod.check(full)
    return full


def auto_instrument_names(rv):
    files = rv if isinstance(rv, list) else [rv]
    n = 0
    for f in files:
        if not f or not os.path.exists(f):
            return None
        a = np.atleast_2d(np.loadtxt(f, comments='#', usecols=None))
        n += int(a[:, 3].max()) + 1 if a.shape[1] >= 4 else 1
    return [f'Inst-{i + 1}' for i in range(n)]


def merge_rv_files(rvs, out_path):
    if not isinstance(rvs, list):
        return rvs
    rows, off = [], 0
    for p in rvs:
        a = np.atleast_2d(np.loadtxt(p))
        a[:, 3] += off
        off = int(a[:, 3].max()) + 1
        rows.append(a)
    np.savetxt(out_path, np.vstack(rows), fmt=['%.7f', '%.6f', '%.6f', '%d'])
    return out_path


def sha256(path):
    if not path or not os.path.exists(path):
        return None
    h = hashlib.sha256()
    with open(path, 'rb') as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


def settings_hash(obj):
    return hashlib.sha256(json.dumps(obj, sort_keys=True, default=str).encode()).hexdigest()[:16]


def versions():
    import importlib
    out = {'python': sys.version.split()[0]}
    for m in ('olivia', 'numpy', 'scipy', 'astropy', 'ptemcee', 'emcee', 'astroquery'):
        try:
            out[m] = importlib.import_module(m).__version__
        except Exception:
            out[m] = None
    return out


class Job:
    def __init__(self, kind, host, variant, outdir, deps=(), **kw):
        self.kind, self.host, self.variant, self.outdir = kind, host, variant, outdir
        self.deps = list(deps)
        self.kw = kw
        self.name = f'{kind}:{host}:{variant}' + (f':{kw["hemi"]}' if kw.get('hemi') else '')

    def done(self):
        return os.path.exists(os.path.join(self.outdir, 'DONE.json'))


def variant_dir(man, host, variant):
    d = os.path.join(man['_root'], slug(host))
    return d if variant == 'main' else os.path.join(d, variant)


def build_jobs(man, only=None):
    if str(man['campaign'].get('procedure', 'software')).lower() != 'paper':
        return build_jobs_software(man, only)
    jobs = []

    def add_two_hemisphere(host, variant, spec):
        vd = variant_dir(man, host, variant)
        js = Job('start', host, variant, os.path.join(vd, 'start'), spec=spec)
        jl = Job('mcmc', host, variant, os.path.join(vd, 'run_lo'), [js.name], hemi='lo', spec=spec)
        jh = Job('mcmc', host, variant, os.path.join(vd, 'run_hi'), [js.name], hemi='hi', spec=spec)
        ja = Job('adopt', host, variant, vd, [jl.name, jh.name], spec=spec)
        jobs.extend([js, jl, jh, ja])
        return ja

    for tgt in man['targets']:
        host = tgt['host']
        if only and host not in only and slug(host) not in only:
            continue
        ja = add_two_hemisphere(host, 'main', dict(target=tgt, planets=tgt['planets']))
        for name, v in (tgt.get('variants') or {}).items():
            add_two_hemisphere(host, name, dict(target=tgt, planets=v.get('planets', tgt['planets']),
                                                overrides=v.get('settings')))
        if tgt.get('flat_parallax'):
            vd = variant_dir(man, host, 'flat_parallax')
            jobs.append(Job('flatplx', host, 'flat_parallax', vd, [ja.name],
                            spec=dict(target=tgt, planets=tgt['planets'],
                                      overrides={'model': {'parallax_prior': 'flat'}})))
        if tgt.get('rv_only'):
            ro = tgt['rv_only'] if isinstance(tgt['rv_only'], dict) else {}
            vd = variant_dir(man, host, 'rv_only')
            jobs.append(Job('rvonly', host, 'rv_only', vd, [],
                            spec=dict(target=tgt, planets=ro.get('planets', tgt['planets']),
                                      overrides={'model': {'gaia': {'use': False}}})))
    for sim in man['simulations']:
        host = sim['host']
        name = slug(sim['run'])
        if only and host not in only and slug(host) not in only and sim['run'] not in only:
            continue
        tgt = {**sim}
        add_two_hemisphere(host, f'sim_{name}', dict(target=tgt, planets=sim['planets'], overrides=sim.get('settings'),
                                                     sampler=sim.get('sampler'), simulation=True))
    by = {j.name: j for j in jobs}
    for j in jobs:
        j.deps = [d for d in j.deps if d in by]
    return jobs


HIP_HGCA = {'model': {'hip': {'use': True}, 'hgca': {'mode': 'likelihood'}}}
DR4_RV = {'model': {'hip': {'use': False}, 'hgca': {'mode': 'off'}}, 'target': {'hip_id': None},
          'star': {'radial_velocity_kms': 0.0}}


def _with_forced_astrometry(planets, names, letters):
    out = copy.deepcopy(planets)
    for lt in letters:
        out[names.index(lt)]['astrometry'] = True
    return out


def build_jobs_software(man, only=None):
    jobs = []
    sel = lambda *names: not only or any(n in only or slug(n) in only for n in names)
    for tgt in man['targets']:
        host = tgt['host']
        if not sel(host):
            continue
        base = HIP_HGCA if tgt.get('hip_id') else None
        names = tgt.get('planet_names') or list('bcdefgh')[:len(tgt['planets'])]
        jobs.append(Job('fit', host, 'main', variant_dir(man, host, 'main'),
                        spec=dict(target=tgt, planets=tgt['planets'], overrides=base)))
        if tgt.get('hip_id'):
            jobs.append(Job('fit', host, 'dr4_rv', variant_dir(man, host, 'dr4_rv'),
                            spec=dict(target=tgt, planets=tgt['planets'], overrides=DR4_RV)))
        if tgt.get('astrometry_forced'):
            fp = _with_forced_astrometry(tgt['planets'], names, tgt['astrometry_forced'])
            jobs.append(Job('fit', host, 'astrometry_forced', variant_dir(man, host, 'astrometry_forced'),
                            spec=dict(target=tgt, overrides=base, forced=list(tgt['astrometry_forced']), planets=fp)))
            if tgt.get('hip_id'):
                jobs.append(Job('fit', host, 'astrometry_forced_dr4_rv', variant_dir(man, host, 'astrometry_forced_dr4_rv'),
                                spec=dict(target=tgt, overrides=DR4_RV, forced=list(tgt['astrometry_forced']), planets=fp)))
        for name, v in (tgt.get('variants') or {}).items():
            ov = cfgmod.merge(base or {}, v.get('settings') or {})
            jobs.append(Job('fit', host, name, variant_dir(man, host, name),
                            spec=dict(target=tgt, planets=v.get('planets', tgt['planets']), overrides=ov)))
            if tgt.get('hip_id'):
                jobs.append(Job('fit', host, f'{name}_dr4_rv', variant_dir(man, host, f'{name}_dr4_rv'),
                                spec=dict(target=tgt, planets=v.get('planets', tgt['planets']),
                                          overrides=cfgmod.merge(DR4_RV, v.get('settings') or {}))))
        if tgt.get('flat_parallax') and man['campaign'].get('parallax_prior'):
            jobs.append(Job('fit', host, 'flat_parallax', variant_dir(man, host, 'flat_parallax'),
                            spec=dict(target=tgt, planets=tgt['planets'],
                                      overrides=cfgmod.merge(base or {}, {'star': {'parallax_mas': None}}))))
        if tgt.get('flat_parallax') and not man['campaign'].get('parallax_prior') and tgt.get('parallax_mas'):
            vn = 'dr3_prior_dr4_rv' if tgt.get('hip_id') else 'dr3_prior'
            ov = cfgmod.merge(DR4_RV if tgt.get('hip_id') else {},
                              {'star': {'parallax_mas': list(tgt['parallax_mas'])}, 'model': {'parallax_prior': 'gaussian'}})
            jobs.append(Job('fit', host, vn, variant_dir(man, host, vn),
                            spec=dict(target=tgt, planets=tgt['planets'], overrides=ov)))
        if tgt.get('rv_only'):
            ro = tgt['rv_only'] if isinstance(tgt['rv_only'], dict) else {}
            jobs.append(Job('fit', host, 'rv_only', variant_dir(man, host, 'rv_only'),
                            spec=dict(target=tgt, planets=ro.get('planets', tgt['planets']),
                                      overrides={'model': {'gaia': {'use': False}, 'hip': {'use': False},
                                                           'hgca': {'mode': 'off'}}})))
    for sim in man['simulations']:
        if not sel(sim['host'], sim['run']):
            continue
        jobs.append(Job('fit', sim['host'], f'sim_{slug(sim["run"])}',
                        variant_dir(man, sim['host'], f'sim_{slug(sim["run"])}'),
                        spec=dict(target={**sim, 'hip_id': None}, planets=sim['planets'], overrides=sim.get('settings'),
                                  sampler=sim.get('sampler'))))
    return jobs


def uses_hip(job):
    spec = job.kw.get('spec') or {}
    ov = spec.get('overrides') or {}
    return bool(spec.get('target', {}).get('hip_id')) and bool(((ov.get('model') or {}).get('hip') or {}).get('use'))


def _can_resume(out, cfg):
    if os.path.exists(os.path.join(out, 'DONE.json')):
        return False
    tag = cfg['target']['name'].replace(' ', '_')
    need = [os.path.join(out, f) for f in ('config.yaml', 'config_used.yaml', f'{tag}_map.txt', f'{tag}_chain.fits')]
    if not all(os.path.exists(f) for f in need):
        return False
    try:
        old = cfgmod.load(need[0])
        tmp = need[0] + '.new'
        cfgmod.dump(cfg, tmp)
        new = cfgmod.load(tmp)
        os.remove(tmp)
        if old != new:
            return False
        from astropy.io import fits
        with fits.open(need[3]) as h:
            n = h[1].data['lnp'].shape
        nw = int(cfg['sampler'].get('nwalkers', 64))
        ns = int(cfg['sampler'].get('nsteps', 0)) // max(int(cfg['sampler'].get('thin', 1)), 1)
        return n[0] == nw and n[1] >= ns
    except Exception:
        return False


def job_fit(man, job):
    from .fit import _run_in, load_chain
    from .results import table, flat
    spec = job.kw['spec']
    out = job.outdir
    os.makedirs(out, exist_ok=True)
    log, fh = _logger(os.path.join(out, 'log.txt'))
    cfg = target_config(man, spec['target'], spec['planets'], spec.get('overrides'), spec.get('sampler'))
    if isinstance(cfg['data']['rv'], list):
        cfg['data']['rv'] = merge_rv_files(cfg['data']['rv'], os.path.join(out, 'rv_merged.dat'))
    cfg['target']['name'] = spec['target'].get('name', spec['target']['host'])
    stage = 'all'
    if _can_resume(out, cfg):
        stage = 'post'
        log('resuming: identical configuration with a complete chain on disk; redoing only the post-processing')
    else:
        for f in os.listdir(out):
            if f.endswith(('_chain.fits', '.png', '.pdf')) or f in ('FAILED.txt',):
                os.remove(os.path.join(out, f))
    if job.variant.startswith('sim_'):
        ge = cfg['data'].get('gaia_epochs')
        if not ge or not os.path.exists(ge):
            raise FileNotFoundError(f'simulated DR4 epoch file not found: {ge} (a simulation never falls back to '
                                    f'the real DR4 data of the host)')
        cfg['paths'] = dict(cfg.get('paths') or {}, gaia_epochs_dir=None)
    cfg_path = os.path.join(out, 'config.yaml')
    if stage == 'all':
        cfgmod.dump(cfg, cfg_path)
    t0 = time.time()
    if cfg['target'].get('hip_id') and cfg['model']['hip'].get('use'):
        from .paths import resolve_inputs
        chk = resolve_inputs(copy.deepcopy(cfg), out, fetch_missing=False, log=log)
        if not chk['data'].get('hip_iad') or not chk['data'].get('hgca'):
            raise FileNotFoundError(f"HIP {cfg['target']['hip_id']}: Hipparcos IAD ({chk['data'].get('hip_iad')}) or "
                                    f"HGCA ({chk['data'].get('hgca')}) not found; check paths.hip_iad_dir and paths.hgca "
                                    f"in the settings file")
    model, th_map = _run_in(cfg_path, cfg, out, out, stage, log)
    if stage == 'post' and model.has_ast:
        from astropy.io import fits
        tag0 = cfg['target']['name'].replace(' ', '_')
        with fits.open(os.path.join(out, f'{tag0}_chain.fits')) as h:
            gref = str(h[0].header.get('GREF', '')).split()
        if len(gref) == 5:
            model.g_ref = np.array([float(x) for x in gref])
            model._setup_astrometry()
            model._setup_rv()
    if cfg['target'].get('hip_id') and cfg['model']['hip'].get('use') and (model.hip is None or model.hgca is None):
        raise RuntimeError('Hipparcos / HGCA requested but not loaded')
    tag = cfg['target']['name'].replace(' ', '_')
    chain_path = os.path.join(out, f'{tag}_chain.fits')
    from astropy.io import fits
    with fits.open(chain_path) as h:
        hdr = dict(h[0].header)
    cfg_used = cfgmod.load(os.path.join(out, 'config_used.yaml'))
    ri = _run_info(man, cfg_used, model, job, {
        'procedure': 'software (olivia fit pipeline)', 'chain_file': os.path.basename(chain_path),
        'data_sets': (['Hipparcos IAD'] if model.hip is not None else []) + (['HGCA'] if model.hgca is not None else [])
                     + (['Gaia DR4'] if model.gaia is not None else []) + (['RV'] if model.rv is not None else []),
        'hip_id': cfg['target'].get('hip_id'),
        'forced_astrometry': spec.get('forced'),
        'g_ref': model.g_ref.tolist() if model.has_ast else None, 'map_theta': np.asarray(th_map).tolist(),
        'acceptance': hdr.get('ACCEPTAN'), 'wall_seconds': time.time() - t0,
        'chi2_al_null': model.chi2_al_null(jit_theta=th_map) if model.has_ast else None,
        'vectorised_likelihood': bool(cfg_used['sampler'].get('vectorize', True)),
    })
    with open(os.path.join(out, 'run_info.json'), 'w') as f:
        json.dump(ri, f, indent=1, default=float)
    c = load_chain(chain_path, float(cfg_used['sampler'].get('burn_frac', 0.5)))
    txt, _ = table(model, flat(c), flat(c)['lnp'])
    with open(os.path.join(out, f'{tag}_posterior.txt'), 'w') as f:
        f.write(txt + '\n')
    if man['campaign'].get('figures', True):
        from .plotting import all_figures
        try:
            all_figures(model, flat(c), out, tag)
        except Exception:
            log('figures failed:\n' + traceback.format_exc())
    _done(job, {'kind': 'fit', 'seconds': time.time() - t0})
    log(f'finished in {(time.time() - t0) / 60:.1f} min')
    fh.close()


def _logger(path):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    fh = open(path, 'a', buffering=1)

    def log(*a):
        msg = ' '.join(str(x) for x in a)
        fh.write(time.strftime('%Y-%m-%d %H:%M:%S ') + msg + '\n')
    return log, fh


def _model(man, spec, run_dir, log, start_info=None, overrides=None):
    from .fit import build_model
    tgt = spec['target']
    ov = cfgmod.merge(spec.get('overrides') or {}, overrides or {})
    cfg = target_config(man, tgt, spec['planets'], ov, spec.get('sampler'))
    if isinstance(cfg['data']['rv'], list):
        cfg['data']['rv'] = merge_rv_files(cfg['data']['rv'], os.path.join(run_dir, 'rv_merged.dat'))
    model = build_model(cfg, man['_base'], verbose=False, log=log)
    if start_info is not None and model.has_ast and start_info.get('g_ref') is not None:
        model.g_ref = np.array(start_info['g_ref'], float)
        model._setup_astrometry(); model._setup_rv()
    return cfg, model


def _expected_signatures(model, theta):
    ps = model.planets(theta)
    plx = model.plx_ref if model.has_ast else 1.0
    return ps.msec / (ps.mint + ps.msec) * ps.sau * plx


def orientation_scan(model, theta, start, log=print):
    from .batch import BatchEvaluator
    ev = BatchEvaluator(model)
    ks = [k for k in range(model.N) if f'inc{k}' in model.idx]
    if not ks or not model.has_ast:
        return None
    sig = _expected_signatures(model, theta)
    order = sorted(ks, key=lambda k: -sig[k])
    k0 = order[0]
    di, dn = float(start.get('scan_inc_step_deg', 1.0)), float(start.get('scan_node_step_deg', 10.0))
    inc_lo = np.radians(np.r_[np.arange(di, 90.0, di), 90.0])
    inc_hi = np.radians(np.r_[90.0, 180.0 - np.arange(di, 90.0, di)[::-1]])
    nodes = np.radians(np.arange(0.0, 360.0, dn))

    def chi2_q(T):
        ll, lp = ev(T)
        out = np.full(len(T), np.inf)
        ok = np.isfinite(lp)
        if ok.any():
            out[ok] = ev.chi2_ast(T[ok])
        return out

    def scan_one(th, k, incs):
        ii, ia = model.idx[f'inc{k}'], model.idx[f'asc{k}']
        I, N = np.meshgrid(incs, nodes, indexing='ij')
        T = np.repeat(th[None, :], I.size, 0)
        T[:, ii] = I.ravel(); T[:, ia] = N.ravel()
        c = chi2_q(T)
        j = int(np.argmin(c))
        return T[j].copy(), float(c[j]), c.reshape(I.shape)

    out = {'order': [int(k) for k in order], 'signature_mas': [float(sig[k]) for k in range(model.N)], 'grid': {}}
    both = np.unique(np.r_[inc_lo, inc_hi])
    for h, incs0 in (('lo', inc_lo), ('hi', inc_hi)):
        th = theta.copy()
        c = np.inf
        for rnd in range(int(start.get('scan_rounds', 2))):
            for k in order:
                th, c, grid = scan_one(th, k, incs0 if k == k0 else both)
                out['grid'][f'{h}_round{rnd}_companion{k}'] = grid
        out[h] = (th, c)
        log(f'orientation scan, companion {k0 + 1} with i {"<" if h == "lo" else ">"} 90: chi2_AL+prior = {c:.3f} '
            f'(i = {np.degrees(th[model.idx[f"inc{k0}"]]):.0f}, Omega_int = {np.degrees(th[model.idx[f"asc{k0}"]]):.0f} deg)')
    out['primary'] = int(k0)
    out['inc_grid_lo_deg'] = np.degrees(inc_lo); out['inc_grid_hi_deg'] = np.degrees(inc_hi)
    out['node_grid_deg'] = np.degrees(nodes)
    return out


def rv_only_mcmc(man, cfg, model, m_rv, th_full, outdir, log, info):
    from .fit import run_ptemcee, save_chain
    sc = cfgmod.merge(cfg['sampler'], man['start'].get('rv_only_sampler') or {})
    t = np.array([th_full[model.idx[n]] for n in m_rv.names])
    chain, lnp, blobs, ri, lnl = run_ptemcee(m_rv, t, sc, log)
    save_chain(os.path.join(outdir, 'rv_only_chain.fits'), m_rv, chain, lnp, blobs,
               {k: v for k, v in ri.items() if np.isscalar(v)}, cfg)
    i0 = int(float(sc.get('burn_frac', 0.5)) * lnp.shape[1])
    w, s_ = np.unravel_index(np.nanargmax(lnp[:, i0:]), lnp[:, i0:].shape)
    best = chain[w, i0 + s_]
    th = th_full.copy()
    for n in m_rv.names:
        th[model.idx[n]] = best[m_rv.idx[n]]
    info['rv_only'] = {'method': 'highest-posterior post-burn sample of a ptemcee run of the RV-only posterior '
                                 '(started at the RV-only MAP)',
                       'theta': th.tolist(), 'names': model.names, 'lnp_rv_only': float(lnp[w, i0 + s_]),
                       'sampler': {k: sc.get(k) for k in ('ntemps', 'nwalkers', 'nsteps', 'thin', 'seed', 'burn_frac')},
                       'acceptance_cold': ri.get('acceptance')}
    log(f'RV-only ptemcee: best post-burn ln p = {lnp[w, i0 + s_]:.3f}')
    return th


def job_start(man, job):
    from .fit import rv_only_start, theta_from_guesses, optimize
    spec = job.kw['spec']
    os.makedirs(job.outdir, exist_ok=True)
    log, fh = _logger(os.path.join(job.outdir, 'log.txt'))
    cfg, model = _model(man, spec, job.outdir, log)
    start = man['start']
    th0 = theta_from_guesses(model, cfg['planets'])
    th_rv, m_rv = rv_only_start(model, th0, nstart=int(start.get('rv_only_nstart', 24)), log=log)
    info = {'host': job.host, 'variant': job.variant, 'names': model.names,
            'rv_only': {'method': 'MAP from multi-start optimisation of the RV-only posterior',
                        'theta': th_rv.tolist(), 'names': model.names}}
    if str(start.get('rv_only', 'mcmc')).lower() == 'mcmc':
        th_rv = rv_only_mcmc(man, cfg, model, m_rv, th_rv, job.outdir, log, info)
    lp_rv = model.log_prob(th_rv)
    res = {'lo': None, 'hi': None}
    if model.has_ast:
        sc = orientation_scan(model, th_rv, start, log)
        np.savez_compressed(os.path.join(job.outdir, 'scan_grids.npz'),
                            **{k: v for k, v in sc['grid'].items()},
                            inc_lo_deg=sc['inc_grid_lo_deg'], inc_hi_deg=sc['inc_grid_hi_deg'],
                            node_deg=sc['node_grid_deg'])
        k0 = sc['primary']
        info['scan'] = {'primary_companion': k0 + 1, 'order': [k + 1 for k in sc['order']],
                        'expected_signature_mas': sc['signature_mas'],
                        'lo': {'theta': sc['lo'][0].tolist(), 'chi2_al_plus_prior': sc['lo'][1]},
                        'hi': {'theta': sc['hi'][0].tolist(), 'chi2_al_plus_prior': sc['hi'][1]},
                        'definition': 'grid i (1..90 / 90..179, step %g deg) x Omega (step %g deg), P, K, e, omega, '
                                      'lambda fixed' % (start.get('scan_inc_step_deg', 1.0),
                                                        start.get('scan_node_step_deg', 10.0))}
        best_h = 'lo' if sc['lo'][1] <= sc['hi'][1] else 'hi'
        model.relinearize(sc[best_h][0])
        info['g_ref'] = model.g_ref.tolist()
        for h in ('lo', 'hi'):
            th = sc[h][0]
            if start.get('refine', True):
                m2 = copy.copy(model)
                ii = model.idx[f'inc{k0}']
                lo, hi = (0.0, np.pi / 2) if h == 'lo' else (np.pi / 2, np.pi)
                m2.restrict_inclination(k0, lo + 1e-6, hi - 1e-6)
                th2 = th.copy(); th2[ii] = np.clip(th2[ii], lo + 1e-3, hi - 1e-3)
                th, lp = optimize(m2, th2, rounds=2)
                log(f'refined start, i {"<" if h == "lo" else ">"} 90: ln p = {lp:.3f}')
            res[h] = th
            info[f'start_{h}'] = {'theta': th.tolist(), 'lnp': float(model.log_prob(th)),
                                  'refined': bool(start.get('refine', True))}
    else:
        res['lo'] = res['hi'] = th_rv
        info['start_lo'] = info['start_hi'] = {'theta': th_rv.tolist(), 'lnp': float(lp_rv), 'refined': False}
    cfgmod.dump(cfg, os.path.join(job.outdir, 'config_used.yaml'))
    with open(os.path.join(job.outdir, 'start.json'), 'w') as f:
        json.dump(info, f, indent=1)
    _done(job, {'kind': 'start'})
    fh.close()


def _run_info(man, cfg, model, job, extra):
    d = cfg['data']
    files = {'rv': d['rv'], 'gaia_epochs': d.get('gaia_epochs')}
    return {
        'host': job.host, 'variant': job.variant, 'hemisphere_start': job.kw.get('hemi'),
        'sampler': {k: cfg['sampler'].get(k) for k in (('kind', 'ntemps', 'nwalkers', 'nsteps', 'thin', 'seed',
                                                          'burn_frac', 'tmax') if cfg['sampler'].get('kind') == 'ptemcee'
                                                         else ('kind', 'nwalkers', 'nsteps', 'thin', 'seed', 'burn_frac'))},
        'stored_steps_per_walker': int(cfg['sampler']['nsteps']) // int(cfg['sampler'].get('thin', 1)),
        'model': {'n_companions': model.N, 'parameters': model.names, 'rv_jitter': cfg['model']['rv_jitter'],
                  'parallax_prior': cfg['model'].get('parallax_prior'), 'orbit_parallax': cfg['model'].get('orbit_parallax'),
                  'parallax_mas': cfg['star'].get('parallax_mas'), 'mpri_prior': cfg['star']['mpri'],
                  'radial_velocity_kms': cfg['star'].get('radial_velocity_kms'),
                  'hipparcos': bool(model.hip is not None), 'hgca': cfg['model']['hgca'].get('mode'),
                  'rv_instruments': list(model.rv.names) if model.rv is not None else None,
                  'n_rv': int(len(model.rv)) if model.rv is not None else 0,
                  'n_al': int(len(model.a_w)) if model.has_ast else 0,
                  'priors': cfg['priors']},
        'files': {k: {'path': v, 'sha256': sha256(v)} for k, v in files.items() if v},
        'versions': versions(),
        **extra,
    }


def _done(job, payload):
    payload = dict(payload, finished=time.strftime('%Y-%m-%d %H:%M:%S'))
    with open(os.path.join(job.outdir, 'DONE.json'), 'w') as f:
        json.dump(payload, f, indent=1)


def job_mcmc(man, job, theta_start=None, overrides=None, start_info=None):
    from .fit import run_ptemcee, run_emcee, save_chain
    spec = job.kw['spec']
    os.makedirs(job.outdir, exist_ok=True)
    log, fh = _logger(os.path.join(job.outdir, 'log.txt'))
    if start_info is None:
        with open(os.path.join(os.path.dirname(job.outdir), 'start', 'start.json')) as f:
            start_info = json.load(f)
    cfg, model = _model(man, spec, job.outdir, log, start_info, overrides)
    if theta_start is None:
        theta_start = np.array(start_info[f'start_{job.kw["hemi"]}']['theta'], float)
    sc = cfg['sampler']
    t0 = time.time()
    if sc['kind'] == 'ptemcee':
        chain, lnp, blobs, info, lnl = run_ptemcee(model, theta_start, sc, log)
    else:
        chain, lnp, blobs, info = run_emcee(model, theta_start, sc, log)
        lnl = None
    info_s = {k: v for k, v in info.items() if np.isscalar(v)}
    save_chain(os.path.join(job.outdir, 'chain.fits'), model, chain, lnp, blobs, info_s, cfg)
    if lnl is not None:
        np.save(os.path.join(job.outdir, 'lnlike_cold.npy'), lnl)
    cfgmod.dump(cfg, os.path.join(job.outdir, 'config_used.yaml'))
    ri = _run_info(man, cfg, model, job, {
        'start_theta': np.asarray(theta_start).tolist(),
        'g_ref': model.g_ref.tolist() if model.has_ast else None,
        'acceptance_cold': info.get('acceptance'),
        'acceptance_per_temperature': info.get('acceptance_per_temperature'),
        'tswap_acceptance': info.get('tswap_acceptance'), 'betas': info.get('betas'),
        'wall_seconds': time.time() - t0,
        'chi2_al_null': model.chi2_al_null(jit_theta=theta_start) if model.has_ast else None,
    })
    with open(os.path.join(job.outdir, 'run_info.json'), 'w') as f:
        json.dump(ri, f, indent=1, default=float)
    _done(job, {'kind': job.kind, 'seconds': time.time() - t0})
    fh.close()


def job_adopt(man, job):
    from .fit import load_chain
    burn = float(man['settings']['sampler'].get('burn_frac', 0.5))
    res = {}
    for h in ('lo', 'hi'):
        p = os.path.join(job.outdir, f'run_{h}', 'chain.fits')
        if not os.path.exists(p):
            res[h] = None
            continue
        c = load_chain(p, burn)
        with open(os.path.join(job.outdir, f'run_{h}', 'run_info.json')) as f:
            ri = json.load(f)
        lnp = c['lnp']
        k = np.unravel_index(np.nanargmax(lnp), lnp.shape)
        incs = {n: c[n] for n in c if n.startswith('inc')}
        res[h] = {'max_lnp_post_burn': float(lnp[k]), 'chi2_total_min': float(-2 * lnp[k]),
                  'best_sample_walker_step': [int(k[0]), int(k[1])],
                  'fraction_i_above_90': {n: float(np.mean(v > np.pi / 2)) for n, v in incs.items()},
                  'acceptance_cold': ri.get('acceptance_cold')}
    ok = [h for h in ('lo', 'hi') if res[h] is not None]
    if not ok:
        raise RuntimeError('no completed run to adopt')
    best = max(ok, key=lambda h: res[h]['max_lnp_post_burn'])
    other = [h for h in ok if h != best]
    d = (res[best]['max_lnp_post_burn'] - res[other[0]]['max_lnp_post_burn']) if other else None
    adopted = {'host': job.host, 'variant': job.variant, 'adopted': f'run_{best}',
               'rule': ADOPTION_RULE_TEXT, 'burn_frac': burn,
               'delta_chi2_total': None if d is None else float(2 * d),
               'reason': (f'run_{best} reaches the lower total chi^2 (by {2 * d:.3f})' if d is not None
                          else f'run_{best} is the only completed run'),
               'runs': res}
    with open(os.path.join(job.outdir, 'adopted.json'), 'w') as f:
        json.dump(adopted, f, indent=1)
    _done(job, {'kind': 'adopt', 'adopted': f'run_{best}'})


def job_flatplx(man, job):
    main = variant_dir(man, job.host, 'main')
    with open(os.path.join(main, 'adopted.json')) as f:
        ad = json.load(f)
    with open(os.path.join(main, 'start', 'start.json')) as f:
        st = json.load(f)
    h = ad['adopted'].split('_')[1]
    job.outdir = os.path.join(job.outdir)
    os.makedirs(job.outdir, exist_ok=True)
    job.kw['hemi'] = h
    job_mcmc(man, job, theta_start=np.array(st[f'start_{h}']['theta']), start_info=st)


def job_rvonly(man, job):
    from .fit import rv_only_start, theta_from_guesses
    spec = job.kw['spec']
    os.makedirs(job.outdir, exist_ok=True)
    log, fh = _logger(os.path.join(job.outdir, 'log.txt'))
    cfg, model = _model(man, spec, job.outdir, log)
    th0 = theta_from_guesses(model, cfg['planets'])
    th, _ = rv_only_start(model, th0, nstart=int(man['start'].get('rv_only_nstart', 24)), log=log)
    fh.close()
    job.kw['hemi'] = None
    job_mcmc(man, job, theta_start=th, start_info={'g_ref': None})


JOB_FUNCS = {'fit': job_fit, 'start': job_start, 'mcmc': job_mcmc, 'adopt': job_adopt, 'flatplx': job_flatplx, 'rvonly': job_rvonly}


def _execute(man_path, job_name, only):
    os.environ.setdefault('OMP_NUM_THREADS', '1')
    man = load_manifest(man_path)
    jobs = {j.name: j for j in build_jobs(man, only)}
    job = jobs[job_name]
    t0 = time.time()
    try:
        JOB_FUNCS[job.kind](man, job)
        return job_name, True, time.time() - t0, ''
    except Exception:
        os.makedirs(job.outdir, exist_ok=True)
        tb = traceback.format_exc()
        with open(os.path.join(job.outdir, 'FAILED.txt'), 'w') as f:
            f.write(tb)
        return job_name, False, time.time() - t0, tb


def run(man_path, workers=None, only=None, dry_run=False, log=print, variants=None):
    import concurrent.futures as cf
    import multiprocessing as mp
    for v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS',
              'VECLIB_MAXIMUM_THREADS', 'BLIS_NUM_THREADS'):
        os.environ[v] = '1'
    man = load_manifest(man_path)
    workers = int(workers or man['campaign']['workers'])
    jobs = build_jobs(man, only)
    if variants:
        jobs = [j for j in jobs if any(j.variant == v or j.variant.startswith(v + '_') for v in variants)]
    by = {j.name: j for j in jobs}
    todo = [j for j in jobs if not j.done()]
    log(f'{len(jobs)} jobs, {len(jobs) - len(todo)} already done, {len(todo)} to run, {workers} workers')
    if dry_run:
        for j in todo:
            log(f'  {j.name:60s} -> {j.outdir}' + (f'  after {", ".join(j.deps)}' if j.deps else ''))
        return
    done = {j.name for j in jobs if j.done()}
    failed = set()
    running = {}
    ctx = mp.get_context('spawn')
    with cf.ProcessPoolExecutor(max_workers=workers, mp_context=ctx) as ex:
        while True:
            ready = [j for j in todo if j.name not in done and j.name not in failed and j.name not in running
                     and all(d in done for d in j.deps) and not any(d in failed for d in j.deps)]
            ready.sort(key=lambda j: (uses_hip(j), {'fit': 0, 'mcmc': 0, 'flatplx': 0, 'rvonly': 1, 'start': 2,
                                                     'adopt': 3}[j.kind]))
            while ready and len(running) < workers:
                j = ready.pop(0)
                running[j.name] = ex.submit(_execute, man['_path'], j.name, only)
                log(time.strftime('%H:%M:%S ') + f'started  {j.name}')
            if not running:
                break
            fin, _ = cf.wait(list(running.values()), return_when=cf.FIRST_COMPLETED)
            for f in fin:
                name, ok, dt, tb = f.result()
                running.pop(name)
                (done if ok else failed).add(name)
                log(time.strftime('%H:%M:%S ') + f'{"finished" if ok else "FAILED  "} {name} ({dt / 60:.1f} min)'
                    + ('' if ok else f'\n{tb}'))
    blocked = [j.name for j in todo if j.name not in done and j.name not in failed]
    log(f'done: {len(done)}, failed: {len(failed)}, blocked by failures: {len(blocked)}')
    for n in sorted(failed):
        log(f'  FAILED {n}: see {by[n].outdir}/FAILED.txt')


def status(man_path, log=print):
    man = load_manifest(man_path)
    jobs = build_jobs(man)
    from collections import Counter
    st = Counter()
    for j in jobs:
        s = 'done' if j.done() else ('failed' if os.path.exists(os.path.join(j.outdir, 'FAILED.txt')) else 'pending')
        st[(j.kind, s)] += 1
    for (k, s), n in sorted(st.items()):
        log(f'{k:8s} {s:8s} {n}')


def bench(man_path, log=print):
    from .batch import BatchEvaluator
    from .fit import theta_from_guesses, init_walkers
    man = load_manifest(man_path)
    jobs = [j for j in build_jobs(man) if j.kind in ('mcmc', 'flatplx', 'rvonly', 'fit') and not j.done()]
    cache, total = {}, 0.0
    for j in jobs:
        spec = j.kw['spec']
        key = (j.host, j.variant.split('_')[0] if j.kind == 'flatplx' else j.variant)
        if key not in cache:
            try:
                cfg, model = _model(man, spec, '/tmp', lambda *a: None,
                                    overrides={'model': {'gaia': {'use': False}}} if j.kind == 'rvonly' else None)
                sc = cfg['sampler']
                nt = int(sc.get('ntemps', 10)) if sc.get('kind') == 'ptemcee' else 1
                nst = nt * int(sc['nwalkers'])
                th = theta_from_guesses(model, cfg['planets'])
                T = init_walkers(model, th, nst, np.random.default_rng(0), scale=0.1)
                ev = BatchEvaluator(model)
                ev(T)
                t0 = time.time()
                for _ in range(5):
                    ev(T)
                dt = (time.time() - t0) / 5 * 1.15
                cache[key] = dt * int(sc['nsteps']) + (90.0 if j.kind == 'fit' else 0.0)
            except Exception as e:
                log(f'{j.name}: could not time ({e})')
                cache[key] = np.nan
        total += np.nan_to_num(cache[key])
        log(f'{j.name:55s} {cache[key] / 3600:6.2f} h')
    w = int(man['campaign']['workers'])
    log(f'{len(jobs)} chains, {total / 3600:.1f} core-hours; with {w} workers about {total / 3600 / w * 1.1:.1f} h wall time '
        f'(fit jobs include ~1.5 min for the start/MAP stage; figures add ~0.5 min each)')
