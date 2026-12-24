import sys, os, warnings
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
warnings.simplefilter('ignore')
from test_likelihood import _model
from olivia.batch import BatchEvaluator, kepler_batch
from olivia.fit import init_walkers


def _states(m, n=300, seed=3):
    rng = np.random.default_rng(seed)
    th = m.theta_from_truth() if hasattr(m, 'theta_from_truth') else None
    if th is None:
        from olivia.fit import theta_from_guesses
        th = theta_from_guesses(m, [dict(P_days=4400, K_ms=180, e=0.3), dict(P_days=1050, K_ms=120, e=0.3)])
    T = init_walkers(m, th, n, rng, scale=3.0)
    T[:10, m.idx['esino0']] = 0.95 ** 0.5 * 0.7; T[:10, m.idx['ecoso0']] = 0.95 ** 0.5 * 0.7
    return T


def test_kepler_batch():
    rng = np.random.default_rng(0)
    M = rng.uniform(-10, 10, 20000); e = rng.uniform(0, 0.99, 20000)
    s, c = kepler_batch(M, e)
    E = np.arctan2(s, c)
    assert np.max(np.abs((E - e * np.sin(E) - M + np.pi) % (2 * np.pi) - np.pi)) < 1e-8


def test_batch_equals_scalar():
    m, _ = _model(hgca='off', hip={'use': False}, rv_jitter='shared', parallax_prior='gaussian')
    if m.plx_prior is None:
        m.plx_prior = (float(m.g_ref[2]), 0.05)
    ev = BatchEvaluator(m)
    assert ev.ok
    T = _states(m)
    ll, lp = ev(T)
    for k in range(len(T)):
        lps = m.log_prior(T[k])
        if not np.isfinite(lps):
            assert not np.isfinite(lp[k])
            continue
        assert abs(lps - lp[k]) < 1e-9
        assert abs(m.log_like(T[k]) - ll[k]) < 1e-5


def test_batch_blobs_equal_scalar():
    m, _ = _model(hgca='off', hip={'use': False}, rv_jitter='shared')
    ev = BatchEvaluator(m)
    T = _states(m, 60)
    B = ev.blobs(T)
    for k in range(len(T)):
        lp, b = m(T[k])
        if np.isfinite(lp):
            assert np.allclose(B[k], b, rtol=1e-6, atol=1e-6)


def test_batch_hip_hgca_likelihood():
    m, _ = _model(hgca='likelihood', rv_jitter='shared')
    ev = BatchEvaluator(m)
    assert ev.ok and m.hip is not None and m.hgca_mode == 'likelihood'
    T = _states(m, 120)
    ll, lp = ev(T)
    B = ev.blobs(T)
    n = 0
    for k in range(len(T)):
        if not np.isfinite(lp[k]):
            continue
        assert abs(m.log_like(T[k]) - ll[k]) < 1e-5
        assert np.allclose(B[k], m(T[k])[1], rtol=1e-6, atol=1e-6)
        n += 1
    assert n > 50
