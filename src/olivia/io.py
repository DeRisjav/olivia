import re
import warnings
import numpy as np
from .astrometry import ALSet
from .constants import JD_HIP, JULIAN_YEAR_D


def read_gaia_dr4_csv(path):
    with open(path) as fh:
        hdr = fh.readline()
    kv = dict(x.rstrip(',').split('=', 1) for x in hdr.lstrip('#').split() if '=' in x)
    d = np.genfromtxt(path, delimiter=',', skip_header=2, ndmin=2)
    good = np.isfinite(d[:, :5]).all(axis=1) & (d[:, 4] > 0)
    if (~good).any():
        warnings.warn(f'{path}: dropping {(~good).sum()} rows with non-finite values or sigma <= 0')
    d = d[good]
    th = np.radians(d[:, 1])
    meta = {k: (float(v) if re.fullmatch(r'[-+0-9.eE]+', v) and k != 'source_id' else v) for k, v in kv.items()}
    meta['n_ccd'] = d[:, 5] if d.shape[1] > 5 else None
    al = ALSet('Gaia DR4', d[:, 0], np.sin(th), np.cos(th), d[:, 2], d[:, 3], d[:, 4],
               (float(kv['ra0_deg']), float(kv['dec0_deg'])), frame='gaia', meta=meta)
    return al


def _hdr_block(lines, key):
    for i, ln in enumerate(lines):
        if ln.startswith('#') and key in ln.split():
            names = ln.lstrip('#').split()
            vals = lines[i + 1].lstrip('#').split()
            out = {}
            for n, v in zip(names, vals):
                try:
                    out[n] = float(v)
                except ValueError:
                    out[n] = None
            return out
    return None


def michalik_inflation(nres, nparam, f2):
    nu = nres - nparam
    Q = nu * (np.sqrt(2.0 / (9.0 * nu)) * f2 + 1.0 - 2.0 / (9.0 * nu)) ** 3
    return float(np.sqrt(Q / nu))


def _refit_z2(d):
    t, parf, cpsi, spsi, res, sres = d[:, 1], d[:, 2], d[:, 3], d[:, 4], d[:, 5], d[:, 6]
    A = np.c_[cpsi, spsi, parf, cpsi * t, spsi * t] / sres[:, None]
    x, *_ = np.linalg.lstsq(A, res / sres, rcond=None)
    C = np.linalg.inv(A.T @ A)
    return float(x @ np.linalg.solve(C, x))


def _drop_corrupted(d, k):
    import itertools
    n = len(d)
    if k <= 0 or k >= n - 6:
        return d, []
    if k <= 2:
        best = min(itertools.combinations(range(n), k),
                   key=lambda c: _refit_z2(np.delete(d, list(c), axis=0)))
        drop = list(best)
    else:
        drop, keep = [], d
        idx = list(range(n))
        for _ in range(k):
            j = min(range(len(keep)), key=lambda i: _refit_z2(np.delete(keep, i, axis=0)))
            drop.append(idx.pop(j)); keep = np.delete(keep, j, axis=0)
    return np.delete(d, drop, axis=0), sorted(float(d[i, 1]) for i in drop)


def read_hip2_iad(path, error_inflation=True, catalog=None, fix_corrupted=True):
    with open(path) as fh:
        lines = fh.read().splitlines()
    sol = _hdr_block(lines, 'RAdeg') or {}
    if catalog:
        sol.update(catalog)
    head = _hdr_block(lines, 'isol_n') or {}
    aux = _hdr_block(lines, 'NOB') or {}
    rows = []
    for ln in lines:
        s = ln.strip()
        if not s or s.startswith('#'):
            continue
        p = s.split()
        if len(p) < 7:
            continue
        try:
            rows.append([float(x) for x in p[:7]])
        except ValueError:
            continue
    d = np.array(rows)
    if d.size == 0:
        raise ValueError(f'{path}: no IAD records found')
    for k in ('RAdeg', 'DEdeg', 'Plx', 'pm_RA', 'pm_DE'):
        if sol.get(k) is None:
            raise ValueError(f'{path}: catalogue value {k} missing from the header; pass catalog={{...}}')
    n_all = len(d)
    rej = d[:, 6] <= 0
    d = d[~rej]
    fixed = []
    nob, nres = aux.get('NOB'), head.get('NRES')
    if fix_corrupted and nob is not None and nres is not None and int(nres) > int(nob):
        d, fixed = _drop_corrupted(d, int(nres) - int(nob))
        warnings.warn(f"{path}: NOB = {int(nob)} < NRES = {int(nres)} (IAD corruption, Brandt et al. 2021, Sect. 4): removed "
                      f"{len(fixed)} record(s) at epochs {', '.join(f'{x:+.4f}' for x in fixed)} yr, chosen as those whose "
                      "removal makes the 5-parameter refit agree best with the catalogue solution (as in htof).")
    iorb, t, parf, cpsi, spsi, res, sres = d.T
    isol = int(head.get('isol_n') or 5)
    stype = isol % 10
    nparam = {5: 5, 7: 7, 9: 9}.get(stype, 5)
    meta = dict(header=head, aux=aux, solution=sol, isol_n=isol, n_records=n_all, n_rejected=int(rej.sum()), nparam=nparam,
                corrupted_removed_epochs=fixed)
    v = res + cpsi * sol['pm_RA'] * t + spsi * sol['pm_DE'] * t + parf * sol['Plx']
    if stype in (7, 9):
        g_a, g_d = sol.get('dpmRA') or 0.0, sol.get('dpmDE') or 0.0
        v += 0.5 * t ** 2 * (cpsi * g_a + spsi * g_d)
        warnings.warn(f'{path}: {stype}-parameter (acceleration) solution: the residuals are relative to the full solution '
                      '(IAD README), so the acceleration terms were added back as 1/2 t^2 dpm (and 1/6 t^3 ddpm); the 1/2 and 1/6 '
                      'factors follow the usual Taylor convention and should be checked against van Leeuwen (2007).')
    if stype == 9:
        h_a, h_d = sol.get('ddpmRA') or 0.0, sol.get('ddpmDE') or 0.0
        v += (1.0 / 6.0) * t ** 3 * (cpsi * h_a + spsi * h_d)
    if not fixed and aux.get('NOB') is not None and head.get('NRES') is not None and int(aux['NOB']) != int(head['NRES']):
        warnings.warn(f"{path}: NOB = {int(aux['NOB'])} differs from NRES = {int(head['NRES'])}: the residual records of this "
                      "star are affected by the data corruption of Brandt et al. (2021, Sect. 4); use the htof-corrected IAD.")
    if aux.get('NR') is not None and int(aux['NR']) != int(rej.sum()):
        warnings.warn(f"{path}: NR = {int(aux['NR'])} rejected observations in the header but {int(rej.sum())} records with "
                      "SRES <= 0 (one of the 89 inconsistent sources of the IAD README): treat with care.")
    if stype == 3:
        warnings.warn(f'{path}: VIM solution: the residuals are relative to the VIM model, which is not added back.')
    if stype not in (5, 7, 9):
        warnings.warn(f'{path}: solution type isol_n = {isol} (stochastic / VIM / orbital). The residuals are taken '
                      'relative to a 5-parameter model; results for such stars need care.')
    u = 1.0
    f2 = head.get('F2')
    if error_inflation and f2 is not None and len(d) > nparam + 1:
        u = michalik_inflation(len(d), nparam, f2)
        u = max(u, 1.0)
    meta['inflation'] = u
    A = np.c_[cpsi, spsi, parf, cpsi * t, spsi * t] / sres[:, None]
    x, *_ = np.linalg.lstsq(A, res / sres, rcond=None)
    C = np.linalg.inv(A.T @ A)
    zx = x / np.sqrt(np.diag(C))
    meta['refit_corrections'] = x
    meta['refit_sigma'] = np.sqrt(np.diag(C))
    if np.max(np.abs(zx)) > 0.5:
        warnings.warn(f'{path}: a 5-parameter refit of the residuals deviates from the catalogue solution by '
                      f'{np.max(np.abs(zx)):.1f} sigma: the file may contain unflagged rejected or corrupted records '
                      '(Brandt et al. 2021, Sect. 4). Consider the htof-recalibrated IAD for this star.')
    al = ALSet('Hipparcos', JD_HIP + t * JULIAN_YEAR_D, cpsi, spsi, parf, v, sres * u,
               (sol['RAdeg'], sol['DEdeg']), frame='hip', meta=meta)
    return al


def write_hip2_iad(path, hip_id, sol, t, parf, cpsi, spsi, res, sres, isol_n=5, f2=0.0, iorb=None):
    n = len(t)
    iorb = np.arange(n) if iorb is None else iorb
    with open(path, 'w') as fh:
        fh.write('# This file contains residual records, extracted from the Hipparcos 2\n')
        fh.write('# HIP    MCE    NRES NC isol_n SCE  F2     F1\n')
        fh.write(f'# {hip_id} {hip_id} {n} 1 {isol_n} 0 {f2:.2f} 0\n')
        fh.write('# Hp      B-V    VarAnn NOB NR\n# 8.0 1.0 0 {} 0\n'.format(n))
        fh.write('# RAdeg        DEdeg        Plx     pm_RA   pm_DE   e_RA   e_DE   e_Plx  e_pmRA e_pmDE '
                 'dpmRA  dpmDE  e_dpmRA  e_dpmDE  ddpmRA  ddpmDE  e_ddpmRA  e_ddpmDE  upsRA   upsDE   e_upsRA  e_upsDE  var\n')
        fmt = lambda k: '---' if sol.get(k) is None else repr(float(sol[k]))
        keys = ['RAdeg', 'DEdeg', 'Plx', 'pm_RA', 'pm_DE', 'e_RA', 'e_DE', 'e_Plx', 'e_pmRA', 'e_pmDE',
                'dpmRA', 'dpmDE', 'e_dpmRA', 'e_dpmDE', 'ddpmRA', 'ddpmDE', 'e_ddpmRA', 'e_ddpmDE',
                'upsRA', 'upsDE', 'e_upsRA', 'e_upsDE', 'var']
        fh.write('# ' + ' '.join(fmt(k) for k in keys) + '\n')
        fh.write('# Residual records\n#   IORB  EPOCH    PARF    CPSI    SPSI     RES   SRES\n')
        for i in range(n):
            fh.write(f'{int(iorb[i]):6d} {t[i]:8.4f} {parf[i]:8.4f} {cpsi[i]:8.4f} {spsi[i]:8.4f} {res[i]:8.3f} {sres[i]:7.3f}\n')


class RVData:
    def __init__(self, t, rv, err, inst, names=None, sa_corrected=None):
        self.t, self.rv, self.err = (np.asarray(x, float) for x in (t, rv, err))
        self.inst = np.asarray(inst, int)
        self.ninst = int(self.inst.max()) + 1 if len(self.inst) else 0
        self.names = list(names) if names else [f'inst{i}' for i in range(self.ninst)]
        if len(self.names) < self.ninst:
            self.names += [f'inst{i}' for i in range(len(self.names), self.ninst)]
        sa = [True] * self.ninst if sa_corrected is None else list(sa_corrected)
        self.sa_corrected = np.array((sa + [True] * self.ninst)[:self.ninst], bool)

    def __len__(self):
        return len(self.t)


def read_rv(path, names=None, sa_corrected=None):
    rows = []
    for ln in open(path):
        p = ln.split()
        if not p or p[0].startswith('#'):
            continue
        try:
            rows.append([float(x) for x in p[:4]])
        except ValueError:
            continue
    d = np.array(rows)
    if d.shape[1] < 3:
        raise ValueError(f'{path}: need at least 3 columns (BJD, RV, error)')
    inst = d[:, 3].astype(int) if d.shape[1] >= 4 else np.zeros(len(d), int)
    if d.shape[1] >= 4 and not np.allclose(d[:, 3], inst):
        raise ValueError(f'{path}: 4th column (instrument index) must be integer')
    if not (2.4e6 < d[:, 0].min() < 2.5e6):
        raise ValueError(f'{path}: epochs must be full BJD (e.g. 2457000.x)')
    if np.median(d[:, 2]) < 0.05:
        warnings.warn(f'{path}: RV errors < 0.05: are the RVs in km/s? m/s are required')
    o = np.argsort(d[:, 0], kind='stable')
    return RVData(d[o, 0], d[o, 1], d[o, 2], inst[o], names, sa_corrected)


def read_hgca(path, hip_id=None, gaia_source_id=None):
    from astropy.io import fits
    with fits.open(path) as h:
        T = h[1].data
        names = [n.lower() for n in T.columns.names]
        if hip_id:
            m = np.asarray(T['hip_id']) == int(hip_id)
        elif gaia_source_id is None:
            return None
        else:
            m = np.asarray(T['gaia_source_id']) == int(gaia_source_id)
        if not m.any():
            return None
        r = T[m][0]
        return {n: (r[n] if not hasattr(r[n], 'item') else r[n].item()) for n in names}


def hgca_measurements(row):
    out = []
    for lab in ('hip', 'hg', 'gaia'):
        mu = np.array([row[f'pmra_{lab}'], row[f'pmdec_{lab}']], float)
        sa, sd = row[f'pmra_{lab}_error'], row[f'pmdec_{lab}_error']
        rho = row.get(f'pmra_pmdec_{lab}', 0.0) or 0.0
        C = np.array([[sa * sa, rho * sa * sd], [rho * sa * sd, sd * sd]])
        if lab == 'hg':
            ep = (0.5 * (row['epoch_ra_hip'] + row['epoch_ra_gaia']), 0.5 * (row['epoch_dec_hip'] + row['epoch_dec_gaia']))
        else:
            ep = (row[f'epoch_ra_{lab}'], row[f'epoch_dec_{lab}'])
        out.append((lab, ep[0], ep[1], mu, C))
    return out
