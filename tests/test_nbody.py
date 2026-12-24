import numpy as np
import pytest
pytest.importorskip('rebound')
from olivia.orbit import PlanetSet, star_rv, star_offsets
from olivia.nbody import NBody, barycentric_state
from olivia.dynamics import angle_state, nearest_resonance

T = np.sort(np.random.default_rng(3).uniform(2450000, 2459500, 250))


@pytest.mark.parametrize('integ', ['ias15', 'whfast'])
def test_single_companion_equals_kepler(integ):
    ps = PlanetSet(0.9, np.array([[4e-3, 1.9, 0.35, -0.25, 1.1, 2.3, 0.4]]))
    x, y, rv = NBody(ps, 2455500.0, integrator=integ, dt_frac=0.002).evolve(T)
    dx, dy = star_offsets(ps, T)
    tol = 1e-7 if integ == 'ias15' else 2e-4
    assert np.max(np.abs(rv - star_rv(ps, T))) < tol * 60
    assert np.max(np.abs(x - dx)) < tol * np.max(np.abs(dx)) and np.max(np.abs(y - dy)) < tol * np.max(np.abs(dy))


@pytest.mark.parametrize('scale', [1e-5, 1e-4])
def test_weak_coupling_converges_to_kepler(scale):
    pl = np.array([[1.5e-3, 1.1, 0.3, 0.2, 1.0, 2.0, 0.7], [3e-3, 1.75, -0.2, 0.3, 1.2, 1.7, 3.0], [2e-3, 4.0, 0.1, 0.1, 0.9, 1.5, 1.0]])
    pl[:, 0] *= scale
    ps = PlanetSet(0.85, pl)
    x, y, rv = NBody(ps, 2455000.0, integrator='ias15').evolve(T)
    rk = star_rv(ps, T)
    rel = np.max(np.abs(rv - rk)) / np.max(np.abs(rk))
    assert rel < 300 * scale


def test_barycentre_and_momentum():
    ps = PlanetSet(1.0, np.array([[2e-3, 1.0, 0.3, 0.1, 0.8, 1.0, 0.2], [5e-3, 2.5, 0.2, -0.3, 1.3, 2.0, 1.2]]))
    order, m, x, u = barycentric_state(ps, 2455000.0)
    assert np.allclose(m @ x, 0, atol=1e-15) and np.allclose(m @ u, 0, atol=1e-17)


def test_angle_state():
    t = np.linspace(0, 50, 4000)
    lib = np.radians(40) * np.sin(t) + np.radians(10)
    ok, c, a = angle_state(lib)
    assert ok and abs(c - 10) < 1 and abs(a - 40) < 1
    ok, c, a = angle_state(t * 3.0)
    assert not ok
    ok, c, a = angle_state(np.pi + np.radians(30) * np.sin(t))
    assert ok and abs(abs(c) - 180) < 1 and abs(a - 30) < 1
    assert nearest_resonance(2.03)[:2] == (2, 1) and nearest_resonance(1.49)[:2] == (3, 2)


def test_model_level_equivalence_one_companion():
    import os, sys, warnings
    warnings.simplefilter('ignore')
    sys.path.insert(0, os.path.dirname(__file__))
    from truth_systems import gj676a_like
    from olivia.simulate import make_system
    from olivia.io import read_gaia_dr4_csv, read_hip2_iad, read_rv
    from olivia import config
    from olivia.model import JointModel
    from olivia.fit import keplerian_twin
    T = gj676a_like()
    f = make_system('/tmp/odr4_test_nb', T, seed=5, write_hgca=False)
    data = (read_rv(f['rv']), read_gaia_dr4_csv(f['gaia']), read_hip2_iad(f['hip']))
    base = {'model': {'nplanets': 1, 'hgca': {'mode': 'off'}}, 'star': {'mpri': [0.703, 0.024], 'radial_velocity_kms': T['vr']},
            'nbody': {'integrator': 'ias15'}}
    mk = JointModel(config.merge(config.DEFAULTS, base), *data, None, verbose=False)
    mn = JointModel(config.merge(config.DEFAULTS, config.merge(base, {'model': {'interactions': 'nbody'}})), *data, None,
                    verbose=False)
    mpri = T['mpri']
    pl = np.atleast_2d(T['planets'])[:1]
    th = mk.theta_from_orvara(mpri, pl)
    assert mn.names == mk.names
    assert abs(mn.log_like(th) - mk.log_like(th)) < 1e-4
    tw = keplerian_twin(mn)
    assert tw.names == mn.names and not tw.nbody
