import os
import re
import sys
import warnings
import yaml

_NEW = os.path.expanduser('~/.config/olivia/settings.yaml')
_OLD = os.path.expanduser('~/.config/orvara_dr4/settings.yaml')
SETTINGS = (os.environ.get('OLIVIA_SETTINGS') or os.environ.get('ORVARA_DR4_SETTINGS')
            or (_OLD if (os.path.exists(_OLD) and not os.path.exists(_NEW)) else _NEW))


def native_path(p):
    if p in (None, '', 'None'):
        return None
    p = os.path.expandvars(os.path.expanduser(str(p)))
    if os.name != 'nt':
        m = re.match(r'^([A-Za-z]):[\\/](.*)$', p)
        if m:
            p = f'/mnt/{m.group(1).lower()}/' + m.group(2).replace('\\', '/')
    else:
        m = re.match(r'^/mnt/([a-z])/(.*)$', p)
        if m:
            p = f'{m.group(1).upper()}:\\' + m.group(2).replace('/', '\\')
    return os.path.normpath(p)


def load_settings():
    if os.path.exists(SETTINGS):
        with open(SETTINGS) as fh:
            return yaml.safe_load(fh) or {}
    return {}


def write_settings(paths, path=SETTINGS):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    cur = load_settings() if os.path.exists(path) else {}
    cur.setdefault('paths', {}).update({k: v for k, v in paths.items() if v is not None})
    with open(path, 'w') as fh:
        yaml.safe_dump(cur, fh, sort_keys=False)
    return path


def _resolve(p, base):
    p = native_path(p)
    if p is None:
        return None
    return p if os.path.isabs(p) else os.path.normpath(os.path.join(base, p))


def hip_iad_file(hip_id, hip_dir):
    hip_dir = native_path(hip_dir)
    if not hip_id or not hip_dir:
        return None
    hip = int(hip_id)
    for cand in (os.path.join(hip_dir, f'H{hip // 1000:03d}', f'H{hip:06d}.d'), os.path.join(hip_dir, f'H{hip:06d}.d'),
                 os.path.join(hip_dir, f'HIP{hip}.d'), os.path.join(hip_dir, f'{hip}.d')):
        if os.path.exists(cand):
            return cand
    return None


def gaia_epochs_file(source_id, gaia_dir):
    gaia_dir = native_path(gaia_dir)
    if not source_id or not gaia_dir:
        return None
    for name in (f'{source_id}.csv', f'gaia_dr4_epochs_{source_id}.csv'):
        cand = os.path.join(gaia_dir, name)
        if os.path.exists(cand):
            return cand
    return None


def resolve_inputs(cfg, base_dir='.', fetch_missing=True, log=print):
    d, P, t = cfg['data'], cfg.get('paths') or {}, cfg['target']
    g = _resolve(d.get('gaia_epochs'), base_dir)
    if g is None or not os.path.exists(g):
        g = gaia_epochs_file(t.get('gaia_dr4_id'), P.get('gaia_epochs_dir'))
    if g is None and t.get('gaia_dr4_id') and fetch_missing and cfg['model']['gaia'].get('use', True):
        from .fetch import fetch_gaia_dr4_epochs
        outdir = native_path(P.get('gaia_epochs_dir')) or base_dir
        log(f"Gaia DR4 epochs of {t['gaia_dr4_id']} not found locally: querying the Gaia archive -> {outdir}")
        g = fetch_gaia_dr4_epochs(t['gaia_dr4_id'], outdir, filename='{sid}.csv')[int(t['gaia_dr4_id'])]
    d['gaia_epochs'] = g
    hg = _resolve(d.get('hgca') or P.get('hgca'), base_dir)
    if hg is not None and not os.path.exists(hg):
        warnings.warn(f'HGCA file {hg} not found: HGCA not used')
        hg = None
    d['hgca'] = hg
    if not t.get('hip_id') and hg is not None and t.get('gaia_dr4_id'):
        from .io import read_hgca
        row = read_hgca(hg, gaia_source_id=t['gaia_dr4_id'])
        if row is not None and row.get('hip_id'):
            t['hip_id'] = int(row['hip_id'])
            log(f"target.hip_id not set: HIP {t['hip_id']} found in the HGCA for Gaia source {t['gaia_dr4_id']}")
    h = _resolve(d.get('hip_iad'), base_dir)
    if h is None or not os.path.exists(h):
        h = hip_iad_file(t.get('hip_id'), P.get('hip_iad_dir'))
        if h is None and t.get('hip_id') and cfg['model']['hip'].get('use', True):
            warnings.warn(f"Hipparcos IAD of HIP {t['hip_id']} not found (paths.hip_iad_dir = {P.get('hip_iad_dir')}): "
                          'fitting without Hipparcos')
    d['hip_iad'] = h
    r = d.get('rv')
    if r:
        rr = _resolve(r, base_dir)
        if not os.path.exists(rr) and P.get('rv_dir'):
            rr = _resolve(os.path.join(native_path(P['rv_dir']), r), base_dir)
        d['rv'] = rr
    return cfg


import re as _re
import time as _time

LATEST = 'LATEST'


def _slug(s):
    return _re.sub(r'[^A-Za-z0-9._-]+', '_', str(s)).strip('_')


def default_label(cfg):
    m = cfg.get('model') or {}
    kind = 'nbody' if str(m.get('interactions', 'keplerian')).lower() in ('nbody', 'n-body', 'interacting') else 'kepler'
    n = m.get('nplanets', 'auto')
    return f'{kind}_{n}p' if n not in (None, 'auto') else f'{kind}_auto'


def new_run_dir(root, label=None):
    os.makedirs(root, exist_ok=True)
    name = _time.strftime('%Y-%m-%d_%H%M%S') + (f'_{_slug(label)}' if label else '')
    path, k = os.path.join(root, name), 1
    while os.path.exists(path):
        k += 1
        path = os.path.join(root, f'{name}_{k}')
    os.makedirs(path)
    with open(os.path.join(root, LATEST), 'w') as fh:
        fh.write(os.path.basename(path) + '\n')
    return path


def list_runs(root):
    if not os.path.isdir(root):
        return []
    return sorted(d for d in os.listdir(root) if os.path.isfile(os.path.join(root, d, 'config_used.yaml')))


def find_run_dir(root, run=None):
    if run:
        for p in (run, os.path.join(root, run)):
            if os.path.isfile(os.path.join(p, 'config_used.yaml')):
                return os.path.abspath(p)
        cand = [d for d in list_runs(root) if run in d]
        if len(cand) == 1:
            return os.path.join(root, cand[0])
        raise FileNotFoundError(f'run {run!r} not found in {root}' + (f' (matches: {cand})' if cand else ''))
    lf = os.path.join(root, LATEST)
    if os.path.isfile(lf):
        p = os.path.join(root, open(lf).read().strip())
        if os.path.isfile(os.path.join(p, 'config_used.yaml')):
            return p
    runs = list_runs(root)
    if runs:
        return os.path.join(root, runs[-1])
    if os.path.isfile(os.path.join(root, 'config_used.yaml')):
        return root
    return None
