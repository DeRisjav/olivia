import copy
import yaml

DEFAULTS = {
    'target': {'name': 'target', 'gaia_dr4_id': None, 'hip_id': None, 'companion_names': None},
    'paths': {
        'hip_iad_dir': None,
        'gaia_epochs_dir': None,
        'hgca': None,
        'rv_dir': None,
    },
    'data': {
        'gaia_epochs': None,
        'hip_iad': None,
        'rv': None,
        'hgca': None,
        'rv_instruments': None,
        'rv_sa_corrected': None,
    },
    'star': {
        'mpri': [1.0, None],
        'radial_velocity_kms': None,
        'parallax_mas': None,
        'parallax_prior_mas': None,
    },
    'model': {
        'nplanets': 'auto',
        'start_period_window': 2.0,
        'max_planets': 4,
        'auto_min_dbic': 10.0,
        'auto_max_fap': 0.01,
        'auto_period_days': [1.5, None],
        'auto_long_periods': [2.0],
        'auto_workers': 'auto',
        'auto_long_period_max_days': None,
        'auto_jackknife': True,
        'reference_epoch_jyear': 2017.5,
        'light_time': True,
        'rv_jitter': 'shared',
        'rv_trend': 'none',
        'rv_trend_ref_jd': None,
        'gaia': {'use': True, 'err_scale': 1.0, 'jitter_mas': 0.0, 'fit_jitter': False},
        'hip': {'use': True, 'error_inflation': True, 'err_scale': 1.0, 'jitter_mas': 0.0, 'fit_jitter': False,
                'frame_rotation': {'eps0_mas': [-0.401, -1.138, 0.335], 'omega_mas_yr': [-0.072, 0.215, 0.077],
                                   'epoch_jyear': 1991.25}},
        'hgca': {'mode': 'check'},
        'interactions': 'keplerian',
        'parallax_prior': 'gaussian',
        'orbit_parallax': 'fixed',
        'inclination_range_deg': [0, 180],
        'astro_auto_threshold': 0.25,
        'lambda_ref_jd': None,
    },
    'nbody': {
        'integrator': 'whfast',
        'dt_frac': 0.005,
        'epsilon': 1.0e-9,
        'geometry': 'auto',
        'unbound_check': True,
        'resonance': None,
        'dynamics_draws': 200,
        'dynamics_orbits': 2000,
        'megno_orbits': 100000,
    },
    'priors': {
        'msec_msun': [1e-6, 1.0],
        'sau_au': [1e-3, 1e4],
        'ecc_max': 0.99,
        'rv_jitter_ms': [1e-3, 1e3],
        'ast_jitter_mas': [1e-4, 10.0],
        'rv_trend': [-1e3, 1e3],
        'rv_curv': [-1e2, 1e2],
        'period_days': None,
        'inclination': 'sin',
        'mass_prior': 'orvara',
        'period_days_bounds': [0.1, 1e7],
        'K_ms_bounds': [1e-3, 1e5],
    },
    'planets': [],
    'start_file': None,
    'sampler': {'kind': 'emcee', 'nwalkers': 64, 'nsteps': 20000, 'thin': 20, 'burn_frac': 0.5,
                'ntemps': 5, 'tmax': None, 'nthreads': 1, 'seed': 1, 'dynesty_nlive': 1000, 'dynesty_dlogz': 0.1,
                'dynesty_sample': 'rslice', 'dynesty_dynamic': False},
    'plot': {'sky_draws': True,
             'sky_orbit_label': 'MAP Orbit',
             'sky_barycenter_in_legend': True,
             'sky_cmap': 'magma',
             'sky_gaia_color': 'teal',
             'sky_cmap_range': [0.15, 0.9],
             'corner_bins': 40,
             'corner_contour_smooth': 1.5},
    'output_dir': 'out',
}


def merge(base, new):
    out = copy.deepcopy(base)
    for k, v in (new or {}).items():
        if isinstance(v, dict) and isinstance(out.get(k), dict):
            out[k] = merge(out[k], v)
        else:
            out[k] = v
    return out


import re as _re
_NUM = _re.compile(r'^[-+]?(\d+\.?\d*|\.\d+)([eE][-+]?\d+)$')


def _numbers(x):
    if isinstance(x, dict):
        return {k: _numbers(v) for k, v in x.items()}
    if isinstance(x, list):
        return [_numbers(v) for v in x]
    if isinstance(x, str) and _NUM.match(x.strip()):
        return float(x)
    return x


class ConfigError(ValueError):
    pass


def read_yaml(path):
    with open(path) as fh:
        lines = fh.read().split('\n')
    for n, line in enumerate(lines):
        body = line.lstrip(' ')
        rest = body.lstrip(' \t')
        if not rest or rest.startswith('#'):
            lines[n] = line.expandtabs(4)
            continue
        if body.startswith('\t'):
            raise ConfigError(f'{path}, line {n + 1}: indented with a tab; YAML needs spaces for indentation '
                             '(replace the tabs at the start of the line with spaces)')
        lines[n] = line[:len(line) - len(body)] + body.expandtabs(4)
    try:
        return yaml.safe_load('\n'.join(lines)) or {}
    except yaml.YAMLError as e:
        mark = getattr(e, 'problem_mark', None)
        where = f', line {mark.line + 1}, column {mark.column + 1}' if mark is not None else ''
        raise ConfigError(f'{path}{where}: not valid YAML ({getattr(e, "problem", None) or e}). Check the indentation '
                         '(spaces only, the same depth for keys of one section) and that text values containing # or : '
                         'are quoted') from None


def load(path):
    from .paths import load_settings
    user = _numbers(read_yaml(path))
    if isinstance(user.get('paths'), dict):
        user['paths'] = {k: v for k, v in user['paths'].items() if v is not None}
    cfg = merge(merge(DEFAULTS, load_settings()), user)
    check(cfg, path)
    return cfg


def check(cfg, path='config'):
    def pair(sec, key, allow_none_second=True):
        v = cfg.get(sec, {}).get(key)
        if v is None:
            return
        if isinstance(v, list) and len(v) == 1 and isinstance(v[0], str) and len(v[0].split()) == 2:
            raise ConfigError(f'{path}: {sec}.{key} = [{v[0]}] has no comma; write [{", ".join(v[0].split())}]')
        if not (isinstance(v, list) and len(v) == 2):
            raise ConfigError(f'{path}: {sec}.{key} must be a list of two values [a, b], got {v!r}')
        for x in v:
            if not (x is None and allow_none_second) and not isinstance(x, (int, float)):
                raise ConfigError(f'{path}: {sec}.{key} = {v!r}: {x!r} is not a number')
    pair('star', 'mpri')
    pair('star', 'parallax_prior_mas')
    pair('model', 'inclination_range_deg', False)
    for k in ('msec_msun', 'sau_au', 'period_days_bounds', 'K_ms_bounds', 'rv_jitter_ms', 'rv_trend', 'rv_curv'):
        pair('priors', k, False)


def dump(cfg, path):
    with open(path, 'w') as fh:
        yaml.safe_dump(cfg, fh, sort_keys=False, default_flow_style=None, width=110)
