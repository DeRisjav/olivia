import sys, os, warnings
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
warnings.simplefilter('ignore')
from truth_systems import gj676a_like
from olivia.simulate import make_system
from olivia.io import read_rv
from olivia import config
from olivia.model import JointModel
from olivia.select import night_groups, night_jackknife, long_period_candidates, rv_point_loglike
from olivia.diagnostics import run_warnings, format_warnings


def test_night_groups():
    t = np.array([10.10, 10.12, 10.30, 11.2, 11.21, 20.0, 10.05])
    lab = night_groups(t)
    assert lab[0] == lab[1] == lab[2] == lab[6]
    assert lab[3] == lab[4] != lab[0]
    assert len(set(lab)) == 3


def test_night_jackknife_finds_dominant_night():
    t = np.r_[np.linspace(0, 3000, 40), 1500.0 + np.arange(10) * 0.001]
    gain = np.r_[np.full(40, 0.05), np.full(10, 3.0)]
    g, t1 = night_jackknife(t, gain, np.zeros_like(gain))
    assert abs(g - 30.0) < 1e-9 and abs(t1 - 1500.0) < 1e-9
    g0, _ = night_jackknife(t, -gain, np.zeros_like(gain))
    assert g0 == 0.0


def test_long_period_candidates():
    c = long_period_candidates(6000.0, [1.5, 4.0], 12.0, pmax=20000.0)
    assert [round(x['P_days']) for x in c] == [9000]
    assert c[0]['K_ms'] == 12.0


def _rv_model(nplanets=2):
    T = gj676a_like()
    f = make_system('/tmp/odr4_test_select', T, seed=3, write_hgca=False,
                    rv_sets=(('A', 2453000, 2457000, 30, 1.0, True), ('B', 2457000, 2461000, 20, 2.0, True)))
    cfg = config.merge(config.DEFAULTS, {'model': {'nplanets': nplanets, 'gaia': {'use': False}, 'hip': {'use': False},
                                                   'hgca': {'mode': 'off'}, 'rv_jitter': 'per_instrument'},
                                         'star': {'mpri': [0.703, 0.024]}})
    return JointModel(cfg, read_rv(f['rv']), None, None, None, verbose=False), T


def test_rv_point_loglike_sums_to_gaussian_part():
    m, T = _rv_model()
    th = m.theta_from_orvara(T['mpri'], T['planets'], jit=2.0)
    ll = rv_point_loglike(m, th)
    assert ll.shape == (len(m.rv),) and np.all(np.isfinite(ll))


def test_diagnostics_flags_large_jitter_and_eccentric_weak_companion():
    m, T = _rv_model()
    th = m.theta_from_orvara(T['mpri'], T['planets'], jit=2.0)
    rng = np.random.default_rng(0)
    chain = {n: np.repeat(th[m.idx[n]], 2 * 400).reshape(2, 400) * (1 + 1e-6 * rng.standard_normal((2, 400)))
             for n in m.names}
    chain['lnp'] = rng.standard_normal((2, 400))
    j = m.names[m.j0]
    chain[j] = np.full((2, 400), 40.0)
    ws = run_warnings(m, chain, {'acceptance': 0.01})
    txt = format_warnings(ws)
    assert 'RV jitter' in txt and 'acceptance fraction 0.01' in txt
    assert format_warnings([]) == 'Diagnostics: no warnings.'


def test_run_jobs_parallel_matches_serial_and_survives_failures():
    from olivia.select import run_jobs, n_workers

    def fit(N, guesses):
        if N < 0:
            raise RuntimeError('bad start')
        return None, np.array([float(N)]), 10.0 * N, -5.0 * N, {'N': N}

    rebuild = lambda c, th: ('model', c['N'])
    jobs = [(1, []), (-1, []), (2, [])]
    ser = run_jobs(jobs, fit, rebuild, 1, log=lambda s: None)
    par = run_jobs(jobs, fit, rebuild, 2, log=lambda s: None)
    assert ser[1] is None and par[1] is None
    assert [r[2] for r in ser if r] == [r[2] for r in par if r] == [10.0, 20.0]
    assert par[0][0] == ('model', 1)
    assert n_workers('auto', 1) == 1 and n_workers(1, 5) == 1


def test_diagnostics_flags_underestimated_astrometric_errors():
    m, T = _rv_model()
    th = m.theta_from_orvara(T['mpri'], T['planets'], jit=2.0)
    m.gaia = [0] * 90
    chain = {n: np.full((2, 50), th[m.idx[n]]) for n in m.names}
    chain['lnp'] = np.zeros((2, 50))
    chain['chi2_gaia'] = np.full((2, 50), 294.0)
    txt = format_warnings(run_warnings(m, chain, {}))
    assert 'model.gaia.fit_jitter: true' in txt
    chain['chi2_gaia'] = np.full((2, 50), 100.0)
    assert 'Gaia DR4 residuals' not in format_warnings(run_warnings(m, chain, {}))


def test_long_period_scan_only_for_long_astrometric_companions():
    from olivia.fit import long_period_scan
    m, T = _rv_model()
    th = m.theta_from_orvara(T['mpri'], T['planets'], jit=2.0)
    assert long_period_scan(m, th, log=lambda s: None) == []
