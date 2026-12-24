import sys, os, warnings
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
warnings.simplefilter('ignore')
from truth_systems import gj676a_like
from olivia.simulate import make_system
from olivia.io import read_gaia_dr4_csv, read_hip2_iad, read_rv, read_hgca
from olivia import config
from olivia.model import JointModel
from olivia.astrometry import al_exact

T = gj676a_like()
D = '/tmp/odr4_test_lik'


def _model(hgca='check', **kw):
    f = make_system(D, T, seed=11, rv_sets=(('A', 2453000, 2457000, 60, 1.0, True), ('B', 2457000, 2461000, 40, 2.0, True)))
    cfg = config.merge(config.DEFAULTS, {'model': {'nplanets': 2, 'hgca': {'mode': hgca}, **kw},
                                         'star': {'mpri': [0.703, 0.024], 'radial_velocity_kms': T['vr']}})
    m = JointModel(cfg, read_rv(f['rv']), read_gaia_dr4_csv(f['gaia']), read_hip2_iad(f['hip']),
                   read_hgca(f['hgca'], hip_id=T['hip_id']))
    return m, f


def test_iad_roundtrip():
    m, f = _model()
    err = np.max(np.abs(m.hip.w - f['hip_abscissae']))
    print(f'Hipparcos absolute abscissae rebuilt from the IAD file: max error {err * 1e3:.1f} uas (file rounding)')
    assert err < 0.06


def test_rv_offset_marginalisation():
    cfg = config.merge(config.DEFAULTS, {'model': {'nplanets': 2, 'gaia': {'use': False}, 'hip': {'use': False},
                                                   'hgca': {'mode': 'off'}}, 'star': {'mpri': [0.703, 0.024]}})
    f = make_system(D, T, seed=11, write_hgca=False, rv_sets=(('A', 2453000, 2457000, 30, 1.0, True), ('B', 2457000, 2461000, 20, 2.0, True)))
    rv = read_rv(f['rv'])
    m = JointModel(cfg, rv, None, None, None)
    th = m.theta_from_orvara(T['mpri'], T['planets'], jit=2.5)
    ll = m.log_like(th)
    ps = m.planets(th)
    from olivia.orbit import star_rv
    r = rv.rv - star_rv(ps, rv.t)
    s2 = rv.err ** 2 + 2.5 ** 2
    tot = 0.0
    for j in range(rv.ninst):
        k = rv.inst == j
        g = np.linspace(-200, 200, 400001)
        lg = np.array([-0.5 * np.sum((r[k] - x) ** 2 / s2[k] + np.log(2 * np.pi * s2[k])) for x in g[::400]])
        x0 = g[::400][np.argmax(lg)]
        gf = np.linspace(x0 - 5, x0 + 5, 20001)
        lf = np.array([-0.5 * np.sum((r[k] - x) ** 2 / s2[k] + np.log(2 * np.pi * s2[k])) for x in gf])
        mx = lf.max()
        tot += mx + np.log(np.trapezoid(np.exp(lf - mx), gf))
    print(f'RV offsets: analytic {ll:.6f}  numerical {tot:.6f}')
    assert abs(ll - tot) < 1e-4


def test_astrometric_marginalisation():
    m, f = _model(hgca='off')
    th = m.theta_from_orvara(T['mpri'], T['planets'], jit=2.5)
    m.relinearize(th)
    ll, b = m.log_like(th, blobs=True)
    g = b[:5]
    ps = m.planets(th)
    lnl_ast = 0.0
    sig = m._sigmas(th)
    off = 0
    for al in m.sets:
        n = len(al)
        dra, ddec = m._offsets(ps, m.a_temit[off:off + n])
        r = (al.w - al_exact(m.sky, g, al, m.rot, (dra * g[2], ddec * g[2]))) / sig[off:off + n]
        lnl_ast += -0.5 * r @ r - np.sum(np.log(sig[off:off + n])) - 0.5 * n * np.log(2 * np.pi)
        off += n
    A = m.a_J / sig[:, None]
    lnl_marg = lnl_ast + 2.5 * np.log(2 * np.pi) - 0.5 * np.linalg.slogdet(A.T @ A)[1]
    cfg2 = config.merge(m.cfg, {'model': {'gaia': {'use': False}, 'hip': {'use': False}, 'hgca': {'mode': 'off'}}})
    m_rv = JointModel(cfg2, m.rv, None, None, None)
    total = lnl_marg + m_rv.log_like(m_rv.theta_from_orvara(T['mpri'], T['planets'], jit=2.5))
    print(f'astrometric marginalisation: model {ll:.6f}  exact-model Gaussian integral {total:.6f}')
    assert abs(ll - total) < 1e-2


def test_linearisation():
    m, f = _model()
    th = m.theta_from_orvara(T['mpri'], T['planets'], jit=2.5)
    e0 = m.linearization_error(th)
    m.relinearize(th)
    e1 = m.linearization_error(th)
    print(f'linearisation error: before relinearising {e0 * 1e3:.2f} uas, after {e1 * 1e3:.4f} uas')
    assert e1 < 1e-3


if __name__ == '__main__':
    for t in (test_iad_roundtrip, test_rv_offset_marginalisation, test_astrometric_marginalisation, test_linearisation):
        t()
    print('ok')


def test_prior_equivalence():
    m, f = _model()
    th = m.theta_from_orvara(T['mpri'], T['planets'], jit=2.5)
    worst = 0
    for k in range(m.N):
        iP, iK = m.pidx[k][0], m.pidx[k][1]
        def lnam(t):
            _, pl, _ = m.orvara(t)
            return np.log(pl[k, 1]), np.log(pl[k, 0])
        J = np.zeros((2, 2))
        for j, i in enumerate((iP, iK)):
            h = 1e-6
            tp, tm = th.copy(), th.copy(); tp[i] *= np.exp(h); tm[i] *= np.exp(-h)
            J[:, j] = (np.array(lnam(tp)) - np.array(lnam(tm))) / (2 * h)
        q = m.orvara(th)[2][k]
        worst = max(worst, abs(abs(np.linalg.det(J)) - 1 / (1.5 - q)))
    print(f'Jacobian |d(ln a, ln m)/d(ln P, ln K)| vs 1/(1.5 - q): max difference {worst:.1e}')
    assert worst < 1e-6
