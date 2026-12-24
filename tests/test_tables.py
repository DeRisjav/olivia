import sys, os, csv, warnings
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
warnings.simplefilter('ignore')
from truth_systems import gj676a_like
from olivia.simulate import make_system
from olivia.io import read_gaia_dr4_csv, read_hip2_iad, read_rv, read_hgca
from olivia import config
from olivia.model import JointModel
from olivia.tables import system_rows, write_csv, COLUMN_NAMES

T = gj676a_like()
D = '/tmp/odr4_test_tables'


def _model(astro):
    f = make_system(D, T, seed=5, rv_sets=(('A', 2453000, 2457000, 40, 1.0, True), ('B', 2457500, 2461000, 25, 2.0, True)))
    over = {'model': {'nplanets': 2, 'hgca': {'mode': 'check'}}, 'star': {'mpri': [0.703, 0.024], 'radial_velocity_kms': T['vr']},
            'data': {'rv': f['rv'], 'rv_instruments': ['HARPS', 'ESPRESSO']},
            'target': {'name': 'Table Test', 'gaia_dr4_id': T['source_id'], 'hip_id': T['hip_id']}}
    if astro:
        over['planets'] = [{'P_days': 1053, 'K_ms': 125, 'e': 0.3, 'astrometry': False}, {'P_days': 11800, 'K_ms': 100, 'e': 0.2}]
        cfg = config.merge(config.DEFAULTS, over)
        m = JointModel(cfg, read_rv(f['rv'], names=['HARPS', 'ESPRESSO']), read_gaia_dr4_csv(f['gaia']), read_hip2_iad(f['hip']),
                       read_hgca(f['hgca'], hip_id=T['hip_id']), verbose=False)
    else:
        over['model'].update(gaia={'use': False}, hip={'use': False}, hgca={'mode': 'off'})
        cfg = config.merge(config.DEFAULTS, over)
        m = JointModel(cfg, read_rv(f['rv'], names=['HARPS', 'ESPRESSO']), None, None, None, verbose=False)
    return m


def _chain(m, nw=4, ns=30):
    rng = np.random.default_rng(1)
    th0 = m.theta_from_orvara(T['mpri'], T['planets'], jit=2.0)
    if m.has_ast:
        m.relinearize(th0)
    lp0 = m.log_prob(th0)
    out = {n: np.zeros((nw, ns)) for n in m.names + ['lnp'] + m.blob_names()}
    for w in range(nw):
        for s in range(ns):
            th = th0 * (1 + 1e-5 * rng.standard_normal(len(th0)))
            lp, b = m(th)
            if not np.isfinite(lp):
                th, (lp, b) = th0, m(th0)
            for k, n in enumerate(m.names):
                out[n][w, s] = th[k]
            out['lnp'][w, s] = lp
            for k, n in enumerate(m.blob_names()):
                out[n][w, s] = b[k]
    assert np.isfinite(lp0)
    return out


def _rows(astro, names=None):
    m = _model(astro)
    out = os.path.join(D, 'run_ast' if astro else 'run_rv')
    os.makedirs(out, exist_ok=True)
    rows = system_rows(m, _chain(m), out, 'Table_Test', names=names, bench=False)
    p = write_csv(rows, os.path.join(out, 'Table_Test_results.csv'))
    with open(p, newline='') as fh:
        r = list(csv.reader(fh))
    return r[0], [dict(zip(r[0], x)) for x in r[1:]]


def test_same_columns_for_rv_only_and_astrometric_runs():
    h1, rows_ast = _rows(True, names=['b', 'c'])
    h2, rows_rv = _rows(False)
    assert h1 == h2 == COLUMN_NAMES
    assert len(set(COLUMN_NAMES)) == len(COLUMN_NAMES)
    assert [r['companion'] for r in rows_ast] == ['1', '2']
    assert [r['fit_type'] for r in rows_ast] == ['RV-only', 'RV+astrometry']
    assert [r['astrometry_data'] for r in rows_ast] == ['none', 'DR4+HIP']
    assert [r['designation'] for r in rows_ast] == ['Table Test b', 'Table Test c']
    assert rows_ast[0]['mass_mjup_med'] == '' and rows_ast[0]['msini_mjup_med'] != ''
    assert rows_ast[1]['mass_mjup_med'] != '' and rows_ast[1]['inc_deg_med'] != ''
    assert all(r['fit_type'] == 'RV-only' and r['astrometry_data'] == 'none' for r in rows_rv)
    assert rows_rv[0]['gaia_used'] == 'no' and rows_ast[0]['gaia_used'] == 'yes'


def test_rv_data_columns_are_read_from_the_rv_file():
    _, rows = _rows(False)
    r = rows[0]
    assert r['rv_instruments'] == 'HARPS;ESPRESSO'
    assert r['rv_n_per_instrument'] == '40;25' and r['rv_n_total'] == '65'
    assert abs(float(r['rv_baseline_d']) - (float(r['rv_last_bjd']) - float(r['rv_first_bjd']))) < 1e-6
    assert float(r['rv_baseline_d']) > 7000
    assert len(r['rv_baseline_per_instrument_d'].split(';')) == 2


def test_period_ratio_and_mutual_inclination_columns():
    _, rows = _rows(True)
    assert abs(float(rows[0]['period_ratio_next_med']) - 11817.0 / 1053.43) < 0.05
    assert rows[1]['period_ratio_next_med'] == ''
    assert rows[0]['mutual_inc_next_deg_med'] == ''


def test_hgca_likelihood_counts_six_values():
    m = _model(True)
    out = os.path.join(D, 'run_hgca')
    os.makedirs(out, exist_ok=True)
    c = _chain(m, nw=2, ns=10)
    n0 = system_rows(m, c, out, 'Table_Test', bench=False)[0]['n_data']
    m.hgca_mode = 'likelihood'
    assert system_rows(m, c, out, 'Table_Test', bench=False)[0]['n_data'] == n0 + 6
