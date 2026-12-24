import os, sys, struct, base64, subprocess, zipfile, glob
import numpy as np
from olivia import fetch
from olivia.io import read_gaia_dr4_csv, read_hip2_iad

HERE = os.path.dirname(__file__)
FIELDS = [('source_id', 'long', None), ('ra0', 'double', None), ('dec0', 'double', None), ('g_mag', 'double', None),
          ('agis_source_excess_noise', 'double', None), ('obs_time_tcb', 'long', '*'),
          ('obs_time_bary_corr', 'double', None), ('centroid_pos_al', 'double', '*'),
          ('centroid_pos_error_al', 'double', '*'), ('scan_pos_angle', 'double', '*'),
          ('parallax_factor_al', 'double', None), ('used_by_agis_al', 'boolean', '*')]
CODE = {'long': 'q', 'double': 'd', 'boolean': 'B'}


def write_votable(path, rows):
    buf = b''
    nb = (len(FIELDS) + 7) // 8
    for r in rows:
        buf += bytes(nb)
        for name, dt, arr in FIELDS:
            v = r[name]
            if arr == '*':
                buf += struct.pack('>i', len(v)) + struct.pack('>' + CODE[dt] * len(v), *v)
            else:
                buf += struct.pack('>' + CODE[dt], v)
    with open(path, 'w') as f:
        f.write('<?xml version="1.0"?>\n<VOTABLE version="1.4"><RESOURCE><TABLE>\n')
        for name, dt, arr in FIELDS:
            f.write(f'<FIELD name="{name}" datatype="{dt}"' + (f' arraysize="{arr}"' if arr else '') + '/>\n')
        f.write("<DATA><BINARY2><STREAM encoding='base64'>" + base64.b64encode(buf).decode() +
                '</STREAM></BINARY2></DATA></TABLE></RESOURCE></VOTABLE>\n')


def test_gaia_reduction_matches_reference(tmp_path=None):
    d = str(tmp_path or '/tmp/odr4_fetch'); os.makedirs(d, exist_ok=True)
    rng = np.random.default_rng(0)
    rows = []
    for sid in (3537576785745979904, 43802039287826432):
        for k in range(40):
            n = 9
            t0 = int((2457000 + 30 * k - 2455197.5) * 86400e9)
            used = [84] * n
            used[rng.integers(n)] = 70
            rows.append(dict(source_id=sid, ra0=165.8657, dec0=-22.0944, g_mag=9.658, agis_source_excess_noise=0.08,
                             obs_time_tcb=[t0 + int(4.85e9 * j) for j in range(n)], obs_time_bary_corr=1.7e11 * np.sin(k),
                             centroid_pos_al=list(rng.normal(100 * np.sin(k), 0.1, n)),
                             centroid_pos_error_al=list(rng.uniform(0.08, 0.15, n)),
                             scan_pos_angle=list(30.0 * k % 360 - 180 + rng.normal(0, 0.01, n)),
                             parallax_factor_al=float(np.cos(k)), used_by_agis_al=used))
    xml = os.path.join(d, 'EPOCH_ASTROMETRY.xml')
    write_votable(xml, rows)
    ref = os.path.join(d, 'ref'); mine = os.path.join(d, 'mine')
    subprocess.run([sys.executable, os.path.join(HERE, 'reference_gaia_dr4_extract_epochs.py'), xml, ref],
                   check=True, capture_output=True)
    paths = fetch.epochs_from_xml(xml, mine)
    for sid, p in paths.items():
        a = np.genfromtxt(p, delimiter=',', skip_header=2)
        b = np.genfromtxt(os.path.join(ref, f'gaia_dr4_epochs_{sid}.csv'), delimiter=',', skip_header=2)
        assert open(p).readline() == open(os.path.join(ref, f'gaia_dr4_epochs_{sid}.csv')).readline()
        assert np.allclose(a, b, atol=1e-9, rtol=0), np.max(np.abs(a - b))
        read_gaia_dr4_csv(p)
    print(f'DataLink XML -> per-transit CSV: identical to gaia_dr4_extract_epochs.py for {len(paths)} sources')


def test_hip2_zip(tmp_path=None):
    d = str(tmp_path or '/tmp/odr4_fetch'); os.makedirs(d, exist_ok=True)
    os.environ['ORVARA_DR4_CACHE'] = os.path.join(d, 'cache')
    from importlib import reload; reload(fetch)
    from olivia.io import write_hip2_iad
    zp = os.path.join(d, 'ResRec_JavaTool_2014.zip')
    with zipfile.ZipFile(zp, 'w') as z:
        for hip in (17960, 54060, 88617, 1):
            p = os.path.join(d, f'H{hip:06d}.d')
            t = np.linspace(-1.2, 1.8, 30)
            write_hip2_iad(p, hip, dict(RAdeg=57.6, DEdeg=17.47, Plx=21.4, pm_RA=10.0, pm_DE=-5.0), t, np.cos(t),
                           np.cos(3 * t), np.sin(3 * t), np.zeros(30), np.full(30, 1.5))
            z.write(p, f'ResRec_JavaTool_2014/H{hip // 1000:03d}/H{hip:06d}.d')
    p = fetch.hip2_iad(17960, zip_path=zp)
    al = read_hip2_iad(p)
    assert al.meta['solution']['Plx'] == 21.4 and len(al) == 30
    print(f'Hipparcos-2 IAD read from zip member -> {p}')


if __name__ == '__main__':
    test_gaia_reduction_matches_reference(); test_hip2_zip(); print('ok')


def _released_layout_arrays(rows):
    from astropy.table import Table
    def cell(v, dt):
        a = np.ma.masked_array(np.r_[np.asarray(v, dt), np.zeros(2, dt)], mask=np.r_[np.zeros(len(v), bool), [True, True]])
        return a
    t = Table()
    t['transit_id'] = np.arange(len(rows)) + 1000
    for k, dt in (('obs_time_tcb', np.int64), ('centroid_pos_al', float), ('centroid_pos_error_al', float),
                  ('scan_pos_angle', float), ('used_by_agis_al', bool)):
        col = np.empty(len(rows), object)
        for i, r in enumerate(rows):
            v = r[k] if k != 'used_by_agis_al' else [u == 84 for u in r[k]]
            col[i] = cell(v, dt)
        t[k] = col
    for k in ('obs_time_bary_corr', 'parallax_factor_al', 'g_mag', 'agis_source_excess_noise'):
        t[k] = [r[k] for r in rows]
    return t


def _released_layout(rows, units):
    from astropy.table import Table
    cols = {k: [] for k in ('transit_id', 'obs_time_tcb', 'obs_time_bary_corr', 'centroid_pos_al', 'centroid_pos_error_al',
                            'scan_pos_angle', 'parallax_factor_al', 'used_by_agis_al', 'g_mag', 'agis_source_excess_noise')}
    for it, r in enumerate(rows):
        for j in range(len(r['obs_time_tcb'])):
            cols['transit_id'].append(1000 + it)
            cols['obs_time_tcb'].append(r['obs_time_tcb'][j]); cols['obs_time_bary_corr'].append(r['obs_time_bary_corr'])
            cols['centroid_pos_al'].append(r['centroid_pos_al'][j]); cols['centroid_pos_error_al'].append(r['centroid_pos_error_al'][j])
            cols['scan_pos_angle'].append(r['scan_pos_angle'][j]); cols['parallax_factor_al'].append(r['parallax_factor_al'])
            cols['used_by_agis_al'].append(r['used_by_agis_al'][j] == 84)
            cols['g_mag'].append(r['g_mag']); cols['agis_source_excess_noise'].append(r['agis_source_excess_noise'])
    t = Table(cols)
    if units:
        t['obs_time_tcb'].unit = 'ns'; t['obs_time_bary_corr'].unit = 'ns'
        t['scan_pos_angle'] = np.radians(t['scan_pos_angle']); t['scan_pos_angle'].unit = 'rad'
        t['centroid_pos_al'].unit = 'mas'; t['centroid_pos_error_al'].unit = 'mas'
    return t


def test_archive_query_released_datamodel(tmp_path=None):
    import types
    d = str(tmp_path or '/tmp/odr4_fetch_new'); os.makedirs(d, exist_ok=True)
    test_gaia_reduction_matches_reference(d)
    rows = fetch._read_votable_binary2(os.path.join(d, 'EPOCH_ASTROMETRY.xml'))
    sid = int(rows[0]['source_id'])
    rows = [r for r in rows if int(r['source_id']) == sid]
    ref = os.path.join(d, 'mine', f'gaia_dr4_epochs_{sid}.csv')
    for units in (True, False, 'arrays'):
        tab = _released_layout_arrays(rows) if units == 'arrays' else _released_layout(rows, units)
        calls = []

        def load_data(ids, data_release, retrieval_type, format, data_structure, verbose):
            calls.append(data_structure)
            if data_structure != 'DATAMODEL_STANDARD':
                raise RuntimeError("Error 500: The 'INDIVIDUAL' data structure has been deprecated")
            return {f'EPOCH_ASTROMETRY-Gaia DR4 {sid}.xml': [tab]}, None

        class Job:
            def get_results(self):
                from astropy.table import Table
                return Table({'SOURCE_ID': [sid], 'ra': [rows[0]['ra0']], 'dec': [rows[0]['dec0']]})
        import astroquery.gaia as ag
        old = ag.Gaia
        ag.Gaia = types.SimpleNamespace(load_data=load_data, launch_job=lambda q: Job())
        try:
            out = fetch.fetch_gaia_dr4_epochs(sid, os.path.join(d, f'new{units}'), filename='{sid}.csv', keep_xml=False,
                                              overwrite=True, log=lambda *a: None)
        finally:
            ag.Gaia = old
        assert calls[0] == 'DATAMODEL_STANDARD'
        assert open(out[sid]).readline() == open(ref).readline()
        a = np.genfromtxt(out[sid], delimiter=',', skip_header=2)
        b = np.genfromtxt(ref, delimiter=',', skip_header=2)
        assert np.allclose(a, b, atol=1e-6, rtol=0), np.max(np.abs(a - b))
