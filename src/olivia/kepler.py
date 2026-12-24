import numpy as np


def solve_kepler(M, e, tol=1e-14, maxiter=40):
    M = np.asarray(M, dtype=float)
    M = np.remainder(M + np.pi, 2.0 * np.pi) - np.pi
    if e == 0.0:
        return M, np.sin(M), np.cos(M)
    E = M + 0.85 * e * np.where(np.sin(M) >= 0.0, 1.0, -1.0)
    for _ in range(maxiter):
        sE, cE = np.sin(E), np.cos(E)
        f = E - e * sE - M
        fp = 1.0 - e * cE
        fpp = e * sE
        dE = -f / (fp - 0.5 * f * fpp / fp)
        E = E + dE
        if np.max(np.abs(dE)) < tol:
            break
    return E, np.sin(E), np.cos(E)
