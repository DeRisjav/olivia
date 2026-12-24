import numpy as np
import pytest
from olivia.orbit import PlanetSet, star_rv, star_offsets
from olivia.constants import AU_PER_DAY_MS

orbit = pytest.importorskip('orvara.orbit')


def orvara_model(theta, nplanets, t):
    data = orbit.Data(0, 'none', 'none', 'none', verbose=False)
    data.custom_epochs(t)
    model = orbit.Model(data)
    for i in range(nplanets):
        par = orbit.Params(theta, i, nplanets, 1, 1)
        orbit.calc_EA_RPP(data, par, model)
        orbit.calc_RV(data, par, model)
        orbit.calc_offsets(data, par, model, i)
        par.free()
    rv = np.array(model.return_RVs())
    dra, ddec = [np.array(x) for x in model.return_dRA_dDec()[:2]]
    model.free()
    return rv, dra, ddec


def test_against_orvara():
    rng = np.random.default_rng(3)
    mpri = 0.71
    pl = np.array([[0.0049, 1.806, 0.5643*np.sin(1.49), 0.5643*np.cos(1.49), 1.975, 1.45, 3.1],
                   [0.0098, 8.97, 0.43*np.sin(4.58), 0.43*np.cos(4.58), 2.08, 1.46, 5.2],
                   [0.00002, 0.08, 0.3*np.sin(0.3), 0.3*np.cos(0.3), 0.8, 4.0, -0.7]])
    theta = np.r_[mpri, pl.ravel(), 2 * np.log10(3.0)]
    t = np.sort(rng.uniform(2447000, 2462000, 400))
    rv_o, dra_o, ddec_o = orvara_model(theta, 3, t)
    ps = PlanetSet(mpri, pl)
    rv = star_rv(ps, t) * 1731458.33 / AU_PER_DAY_MS
    dra, ddec = star_offsets(ps, t)
    e_rv = np.max(np.abs(rv - rv_o)); e_ast = max(np.max(np.abs(dra - dra_o)), np.max(np.abs(ddec - ddec_o)))
    print(f"max |RV - orvara| = {e_rv:.2e} m/s (K up to {ps.K.max():.1f} m/s); "
          f"max |offset - orvara| = {e_ast:.2e} AU (amplitude {np.max(np.abs(dra_o)):.2e} AU)")
    assert e_rv < 1e-8 and e_ast < 1e-12


if __name__ == '__main__':
    test_against_orvara(); print('ok')
