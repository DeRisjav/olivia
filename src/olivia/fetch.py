import collections
import json
import os
import re
import struct
import base64
import zipfile
import urllib.request
import numpy as np

HIP2_ZIP_URL = ('https://www.cosmos.esa.int/documents/532822/6470227/ResRec_JavaTool_2014.zip/'
                'a58ad12e-cffb-f959-0ed5-2ae26899f61a?t=1631109433177&download=true')
CACHE = os.path.expanduser(os.environ.get('OLIVIA_CACHE') or os.environ.get('ORVARA_DR4_CACHE') or '~/.olivia')
JD_REF = 2455197.5
NS_DAY = 86400e9

COLS = {
    'source_id': ('source_id',),
    't': ('obs_time_tcb',),
    'bary': ('obs_time_bary_corr',),
    'w': ('centroid_pos_al',),
    'e': ('centroid_pos_error_al',),
    'psi': ('scan_pos_angle',),
    'f': ('parallax_factor_al',),
    'used': ('used_by_agis_al', 'used_by_agis'),
    'ra0': ('ra0', 'ra_comparison'),
    'dec0': ('dec0', 'dec_comparison'),
    'g': ('g_mag', 'phot_g_mean_mag'),
    'aen': ('agis_source_excess_noise', 'astrometric_excess_noise'),
    'transit': ('transit_id',),
}


def _read_votable_binary2(fn):
    FMT = {'long': ('q', 8), 'double': ('d', 8), 'float': ('f', 4), 'short': ('h', 2), 'int': ('i', 4),
           'boolean': ('B', 1), 'char': ('c', 1), 'unsignedByte': ('B', 1)}
    s = open(fn).read()
    fields = [dict(re.findall(r'(\w+)="([^"]*)"', a)) for a in re.findall(r'<FIELD([^>]*)>', s)]
    raw = base64.b64decode(re.search(r"<STREAM encoding=['\"]base64['\"]>(.*?)</STREAM>", s, re.S).group(1))
    nb, pos, rows = (len(fields) + 7) // 8, 0, []
    while pos < len(raw):
        mask = raw[pos:pos + nb]; pos += nb
        row = {}
        for i, f in enumerate(fields):
            null = (mask[i // 8] >> (7 - i % 8)) & 1
            c, sz = FMT[f['datatype']]; arr = f.get('arraysize')
            if arr == '*':
                n = struct.unpack('>i', raw[pos:pos + 4])[0]; pos += 4
            else:
                n = int(arr) if arr else 1
            vals = struct.unpack('>' + c * n, raw[pos:pos + sz * n]) if n else ()
            pos += sz * n
            row[f['name']] = None if null else (vals if arr else vals[0])
        rows.append(row)
    return rows


def _rows_from_table(tab):
    names = tab.colnames
    out = []
    for r in tab:
        out.append({n: r[n] for n in names})
    return out


def _get(row, key):
    for k in COLS[key]:
        if k in row:
            return row[k]
    low = {str(n).lower(): n for n in row}
    for k in COLS[key]:
        if k.lower() in low:
            return row[low[k.lower()]]
    raise KeyError(f'column for {key!r} not found; available: {sorted(row)}')


def _used(v):
    a = np.asarray(v)
    if a.dtype.kind == 'f':
        return np.nan_to_num(a, nan=0.0) != 0 if not np.any(a == 84) else (a == 84)
    if a.dtype.kind in 'SU':
        return np.char.strip(a.astype(str)) == 'T'
    if a.dtype.kind == 'b':
        return a
    return (a == 84) | (a == 1)


def per_transit(r):
    used = _used(_get(r, 'used'))
    if not used.any():
        return None
    t = (np.asarray(_get(r, 't'), float) + float(_get(r, 'bary'))) / NS_DAY + JD_REF
    w = np.asarray(_get(r, 'w'), float); e = np.asarray(_get(r, 'e'), float)
    psi = np.asarray(_get(r, 'psi'), float)
    ok = used & np.isfinite(w) & np.isfinite(e) & (e > 0)
    if not ok.any():
        return None
    iv = 1 / e[ok] ** 2
    return dict(jd_tcb=np.sum(t[ok] * iv) / iv.sum(),
                scan_angle_deg=np.degrees(np.angle(np.sum(iv * np.exp(1j * np.radians(psi[ok]))))),
                plx_factor_al=float(_get(r, 'f')), w_mas=np.sum(w[ok] * iv) / iv.sum(),
                sigma_mas=iv.sum() ** -0.5, n_ccd=int(ok.sum()))


def epochs_from_rows(rows, outdir, filename='gaia_dr4_epochs_{sid}.csv'):
    os.makedirs(outdir, exist_ok=True)
    by = collections.defaultdict(list)
    for r in rows:
        by[int(_get(r, 'source_id'))].append(r)
    paths = {}
    for sid, rs in by.items():
        pts = sorted([p for p in map(per_transit, rs) if p], key=lambda p: p['jd_tcb'])
        r0 = rs[0]
        path = os.path.join(outdir, filename.format(sid=sid))
        with open(path, 'w') as f:
            f.write(f"# source_id={sid} ra0_deg={float(_get(r0, 'ra0')):.10f} dec0_deg={float(_get(r0, 'dec0')):.10f} "
                    f"G={float(_get(r0, 'g')):.3f} agis_excess_noise_mas={float(_get(r0, 'aen')):.4f}\n")
            f.write('jd_tcb,scan_angle_deg,plx_factor_al,w_mas,sigma_mas,n_ccd\n')
            for p in pts:
                f.write(f"{p['jd_tcb']:.6f},{p['scan_angle_deg']:.6f},{p['plx_factor_al']:.6f},"
                        f"{p['w_mas']:.6f},{p['sigma_mas']:.6f},{p['n_ccd']}\n")
        paths[sid] = path
    return paths


def epochs_from_xml(xml_path, outdir, filename='gaia_dr4_epochs_{sid}.csv', ids=None, data_release='Gaia DR4',
                    log=print):
    try:
        from astropy.io.votable import parse
        tabs = [tab.to_table() for res in parse(xml_path).resources for tab in res.tables]
        tabs = [t for t in tabs if len(t)]
        if not tabs:
            raise ValueError('empty')
    except Exception:
        return epochs_from_rows(_read_votable_binary2(xml_path), outdir, filename)
    t0 = tabs[0]
    if all(_find(t0, k) is not None for k in ('source_id', 'ra0', 'dec0')) and np.ndim(t0[_find(t0, 't').name][0]) > 0:
        rows = []
        for t in tabs:
            rows += _rows_from_table(t)
        return epochs_from_rows(rows, outdir, filename)
    return epochs_from_tables([(os.path.basename(xml_path), t) for t in tabs], outdir, filename, ids, data_release,
                              log=log)


MAS_PER = {'mas': 1.0, 'arcsec': 1e3, 'deg': 3.6e6, 'rad': 180 / np.pi * 3.6e6}
SOURCE_TABLES = ('gaiadr4.gaia_source', 'gaiadr4.all_source_astrometry')


def _unit(col):
    u = getattr(col, 'unit', None)
    return '' if u is None else str(u).strip().lower()


def _find(tab, key):
    low = {n.lower(): n for n in tab.colnames}
    for k in COLS[key]:
        if k in tab.colnames:
            return tab[k]
        if k.lower() in low:
            return tab[low[k.lower()]]
    return None


def _days(v, unit, kind):
    v = np.asarray(v, float)
    if 'ns' in unit:
        return v / NS_DAY
    if unit in ('s', 'second', 'seconds'):
        return v / 86400.0
    if unit in ('d', 'day', 'days', 'jd'):
        return v
    a = np.nanmax(np.abs(v)) if v.size else 0.0
    if kind == 't':
        return v / NS_DAY if a > 1e10 else v
    return v / NS_DAY if a > 1e6 else (v / 86400.0 if a > 1e-2 else v)


def _plain(x):
    if x is np.ma.masked:
        return np.array([np.nan])
    m = np.ma.asarray(x)
    k = m.dtype.kind
    if k in 'iuf':
        a = m.astype(float).filled(np.nan)
    elif k == 'b':
        a = m.filled(False)
    elif k in 'SU':
        a = m.filled('')
    elif k == 'O':
        a = np.concatenate([_plain(v) for v in np.atleast_1d(m.filled(np.nan) if np.ma.isMaskedArray(m) else m)]) \
            if m.size else np.zeros(0)
    else:
        a = np.asarray(m)
    return np.atleast_1d(a)


def _flat(col):
    vals, idx = [], []
    for i, x in enumerate(col):
        a = _plain(x)
        vals.append(a); idx.append(np.full(a.size, i))
    return (np.concatenate(vals) if vals else np.zeros(0)), (np.concatenate(idx) if idx else np.zeros(0, int))


def ccd_measurements(tab):
    need = {k: _find(tab, k) for k in ('t', 'bary', 'w', 'e', 'psi', 'f', 'used')}
    miss = [k for k, v in need.items() if v is None]
    if miss:
        raise KeyError(f'epoch astrometry columns missing for {miss}; available: {sorted(tab.colnames)}')
    t, row = _flat(need['t'])
    n = len(t)

    def per_ccd(col):
        v, r = _flat(col)
        if len(v) == n:
            return v
        return np.asarray(v)[np.searchsorted(np.unique(r), row)] if len(v) == len(tab) else np.resize(v, n)
    tu, bu = _unit(need['t']), _unit(need['bary'])
    jd = _days(t, tu, 't') + _days(per_ccd(need['bary']), bu, 'b')
    jd = jd + (0.0 if np.nanmedian(jd) > 2e6 else JD_REF)
    w = per_ccd(need['w']) * MAS_PER.get(_unit(need['w']) or 'mas', 1.0)
    e = per_ccd(need['e']) * MAS_PER.get(_unit(need['e']) or 'mas', 1.0)
    psi = per_ccd(need['psi']).astype(float)
    pu = _unit(need['psi'])
    if pu == 'rad' or (pu == '' and np.nanmax(np.abs(psi)) <= 2 * np.pi + 1e-6 and n > 5):
        psi = np.degrees(psi)
    used = _used(per_ccd(need['used']))
    tid = _find(tab, 'transit')
    if len(np.unique(row)) > 1 and len(np.unique(row)) < n:
        grp = row
    elif tid is not None:
        grp = np.asarray(per_ccd(tid))
    else:
        o = np.argsort(jd)
        brk = np.r_[0, np.cumsum(np.diff(jd[o]) > 0.02)]
        grp = np.empty(n, int); grp[o] = brk
    return dict(jd=jd, w=w, e=e, psi=psi, f=per_ccd(need['f']).astype(float), used=used, transit=grp)


def transits_from_ccd(m):
    pts = []
    for g in np.unique(m['transit']):
        k = ((m['transit'] == g) & m['used'] & np.isfinite(m['w']) & np.isfinite(m['e']) & (m['e'] > 0)
             & np.isfinite(m['jd']) & np.isfinite(m['psi']) & np.isfinite(m['f']))
        if not k.any():
            continue
        iv = 1 / m['e'][k] ** 2
        pts.append(dict(jd_tcb=np.sum(m['jd'][k] * iv) / iv.sum(),
                        scan_angle_deg=np.degrees(np.angle(np.sum(iv * np.exp(1j * np.radians(m['psi'][k]))))),
                        plx_factor_al=float(np.sum(m['f'][k] * iv) / iv.sum()),
                        w_mas=np.sum(m['w'][k] * iv) / iv.sum(), sigma_mas=iv.sum() ** -0.5, n_ccd=int(k.sum())))
    return sorted(pts, key=lambda p: p['jd_tcb'])


def reference_positions(ids, data_release='Gaia DR4', log=print):
    from astroquery.gaia import Gaia
    ids = [int(i) for i in ids]
    errs = []
    for tab in SOURCE_TABLES:
        try:
            q = f"SELECT source_id, ra, dec FROM {tab} WHERE source_id IN ({', '.join(map(str, ids))})"
            r = Gaia.launch_job(q).get_results()
            low = {c.lower(): c for c in r.colnames}
            out = {int(x[low['source_id']]): (float(x[low['ra']]), float(x[low['dec']])) for x in r}
            if all(i in out for i in ids):
                return out
            errs.append(f'{tab}: not all sources found')
        except Exception as err:
            errs.append(f'{tab}: {str(err).strip().splitlines()[0][:200] if str(err).strip() else err!r}')
    raise RuntimeError('reference position (alpha, delta at J2017.5) not found:\n  ' + '\n  '.join(errs))


def _sid_from_name(name, ids):
    for m in re.findall(r'\d{15,20}', str(name)):
        if int(m) in ids:
            return int(m)
    return ids[0] if len(ids) == 1 else None


def write_epoch_csv(path, sid, ra0, dec0, g, aen, pts):
    with open(path, 'w') as f:
        f.write(f"# source_id={sid} ra0_deg={ra0:.10f} dec0_deg={dec0:.10f} G={g:.3f} agis_excess_noise_mas={aen:.4f}\n")
        f.write('jd_tcb,scan_angle_deg,plx_factor_al,w_mas,sigma_mas,n_ccd\n')
        for p in pts:
            f.write(f"{p['jd_tcb']:.6f},{p['scan_angle_deg']:.6f},{p['plx_factor_al']:.6f},"
                    f"{p['w_mas']:.6f},{p['sigma_mas']:.6f},{p['n_ccd']}\n")
    return path


def epochs_from_tables(items, outdir, filename='gaia_dr4_epochs_{sid}.csv', ids=None, data_release='Gaia DR4',
                       radec=None, log=print):
    from astropy.table import vstack
    ids = [int(i) for i in (ids or [])]
    per = collections.defaultdict(list)
    for name, t in items:
        sc = _find(t, 'source_id')
        if sc is not None:
            for sid in np.unique(np.asarray(sc, dtype=np.int64)):
                per[int(sid)].append(t[np.asarray(sc, dtype=np.int64) == sid])
        else:
            sid = _sid_from_name(name, ids)
            if sid is None:
                raise ValueError(f'cannot tell which source {name!r} belongs to; give the Gaia DR4 id')
            per[sid].append(t)
    radec = dict(radec or {})
    lack = [sid for sid, ts in per.items() if _find(ts[0], 'ra0') is None and sid not in radec]
    if lack:
        log(f'comparison point (DR4 alpha, delta at J2017.5) from the archive source table for {lack}')
        radec.update(reference_positions(lack, data_release, log))
    os.makedirs(outdir, exist_ok=True)
    paths = {}
    for sid, ts in per.items():
        t = ts[0] if len(ts) == 1 else vstack(ts, metadata_conflicts='silent')
        r0 = t[0]
        if sid in radec:
            ra0, dec0 = radec[sid]
        else:
            ra0, dec0 = float(_find(t, 'ra0')[0]), float(_find(t, 'dec0')[0])
        gc, ac = _find(t, 'g'), _find(t, 'aen')
        g = float(np.nanmedian(np.asarray(gc, float))) if gc is not None else np.nan
        aen = float(np.nanmedian(np.asarray(ac, float))) if ac is not None else 0.0
        pts = transits_from_ccd(ccd_measurements(t))
        if not pts:
            raise RuntimeError(f'{sid}: no AGIS-used measurements')
        paths[sid] = write_epoch_csv(os.path.join(outdir, filename.format(sid=sid)), sid, ra0, dec0, g, aen, pts)
        log(f'  {sid}: {len(pts)} transits, {sum(p["n_ccd"] for p in pts)} CCD measurements -> {paths[sid]}')
    return paths


def fetch_gaia_dr4_epochs(source_ids, outdir='.', retrieval_type='EPOCH_ASTROMETRY', data_release='Gaia DR4',
                          keep_xml=True, overwrite=False, filename='gaia_dr4_epochs_{sid}.csv', log=print):
    ids = [int(s) for s in np.atleast_1d(source_ids)]
    out = {}
    todo = []
    for sid in ids:
        p = os.path.join(outdir, filename.format(sid=sid))
        if os.path.exists(p) and not overwrite:
            out[sid] = p
        else:
            todo.append(sid)
    if not todo:
        return out
    from astroquery.gaia import Gaia
    os.makedirs(outdir, exist_ok=True)
    rawdir = os.path.join(outdir, 'raw_archive_files')
    res, errors = None, []
    for ds in ('DATAMODEL_STANDARD', 'INDIVIDUAL'):
        for fmt in ('votable', 'ecsv'):
            try:
                res = Gaia.load_data(ids=todo, data_release=data_release, retrieval_type=retrieval_type, format=fmt,
                                     data_structure=ds, verbose=False)
                break
            except Exception as err:
                errors.append(f'{ds}/{fmt}: {str(err).strip().splitlines()[0][:200] if str(err).strip() else err!r}')
        if res is not None:
            break
    if res is None:
        raise RuntimeError('Gaia archive query failed:\n  ' + '\n  '.join(errors) +
                           '\nDownload the epoch astrometry manually and convert it with  olivia fetch --gaia-xml <file>')
    if isinstance(res, tuple):
        res = res[0]
    items = []
    for key, tabs in res.items():
        for tab in (tabs if isinstance(tabs, list) else [tabs]):
            t = tab.to_table() if hasattr(tab, 'to_table') else tab
            if len(t):
                items.append((str(key), t))
            if keep_xml:
                try:
                    os.makedirs(rawdir, exist_ok=True)
                    t.write(os.path.join(rawdir, os.path.splitext(os.path.basename(str(key)))[0] + '.xml'),
                            format='votable', overwrite=True)
                except Exception as err:
                    log(f'  (raw archive file not saved: {err})')
    if not items:
        raise RuntimeError(f'no {retrieval_type} data returned for {todo} ({data_release})')
    out.update(epochs_from_tables(items, outdir, filename, ids=todo, data_release=data_release, log=log))
    return out


def download_hip2_zip(dest=None, url=HIP2_ZIP_URL):
    dest = dest or os.path.join(CACHE, 'ResRec_JavaTool_2014.zip')
    if os.path.exists(dest):
        return dest
    os.makedirs(os.path.dirname(dest), exist_ok=True)
    tmp = dest + '.part'
    with urllib.request.urlopen(url) as r, open(tmp, 'wb') as fh:
        while True:
            chunk = r.read(1 << 20)
            if not chunk:
                break
            fh.write(chunk)
    os.replace(tmp, dest)
    return dest


def _zip_index(zip_path):
    idx_path = os.path.join(CACHE, 'hip2_index_' + re.sub(r'\W', '_', os.path.abspath(zip_path))[-80:] + '.json')
    st = os.stat(zip_path)
    if os.path.exists(idx_path):
        d = json.load(open(idx_path))
        if d.get('size') == st.st_size:
            return {int(k): v for k, v in d['index'].items()}
    index = {}
    with zipfile.ZipFile(zip_path) as z:
        for n in z.namelist():
            m = re.search(r'H?(\d{1,6})\.d$', os.path.basename(n))
            if m:
                index[int(m.group(1))] = n
    os.makedirs(CACHE, exist_ok=True)
    json.dump({'size': st.st_size, 'index': index}, open(idx_path, 'w'))
    return index


def hip2_iad(hip_id, zip_path=None, outdir=None, download=False):
    hip_id = int(hip_id)
    outdir = outdir or os.path.join(CACHE, 'hip2')
    out = os.path.join(outdir, f'H{hip_id:06d}.d')
    if os.path.exists(out):
        return out
    if zip_path is None:
        zip_path = os.path.join(CACHE, 'ResRec_JavaTool_2014.zip')
        if not os.path.exists(zip_path):
            if not download:
                raise FileNotFoundError('give zip_path (ResRec_JavaTool_2014.zip) or download=True')
            download_hip2_zip(zip_path)
    index = _zip_index(zip_path)
    if hip_id not in index:
        raise KeyError(f'HIP {hip_id} not in {zip_path}')
    os.makedirs(outdir, exist_ok=True)
    with zipfile.ZipFile(zip_path) as z, open(out, 'wb') as fh:
        fh.write(z.read(index[hip_id]))
    return out
