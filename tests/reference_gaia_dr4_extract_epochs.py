#!/usr/bin/env python3
import re, sys, base64, struct, os, collections
import numpy as np

FMT = {'long': ('q', 8), 'double': ('d', 8), 'float': ('f', 4), 'short': ('h', 2),
       'int': ('i', 4), 'boolean': ('B', 1), 'char': ('c', 1)}
JD_REF = 2455197.5
NS_DAY = 86400e9


def read_votable_binary2(fn):
    s = open(fn).read()
    fields = [dict(re.findall(r'(\w+)="([^"]*)"', a)) for a in re.findall(r'<FIELD([^>]*)>', s)]
    raw = base64.b64decode(re.search(r"<STREAM encoding='base64'>(.*?)</STREAM>", s, re.S).group(1))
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


def per_transit(r):
    used = np.array([v == 84 for v in r['used_by_agis_al']])
    if not used.any():
        return None
    t = (np.array(r['obs_time_tcb'], float) + r['obs_time_bary_corr']) / NS_DAY + JD_REF
    w = np.array(r['centroid_pos_al']); e = np.array(r['centroid_pos_error_al'])
    psi = np.array(r['scan_pos_angle'])
    ok = used & np.isfinite(w) & np.isfinite(e) & (e > 0)
    if not ok.any():
        return None
    iv = 1 / e[ok] ** 2
    return dict(jd_tcb=np.sum(t[ok] * iv) / iv.sum(),
                scan_angle_deg=np.degrees(np.angle(np.sum(iv * np.exp(1j * np.radians(psi[ok]))))),
                plx_factor_al=r['parallax_factor_al'],
                w_mas=np.sum(w[ok] * iv) / iv.sum(),
                sigma_mas=iv.sum() ** -0.5, n_ccd=int(ok.sum()))


if __name__ == '__main__':
    fn, out = sys.argv[1], sys.argv[2]
    os.makedirs(out, exist_ok=True)
    by = collections.defaultdict(list)
    for r in read_votable_binary2(fn):
        by[r['source_id']].append(r)
    for sid, rs in by.items():
        pts = [p for p in map(per_transit, rs) if p]
        pts.sort(key=lambda p: p['jd_tcb'])
        with open(f'{out}/gaia_dr4_epochs_{sid}.csv', 'w') as f:
            f.write(f"# source_id={sid} ra0_deg={rs[0]['ra0']:.10f} dec0_deg={rs[0]['dec0']:.10f} "
                    f"G={rs[0]['g_mag']:.3f} agis_excess_noise_mas={rs[0]['agis_source_excess_noise']:.4f}\n")
            f.write('jd_tcb,scan_angle_deg,plx_factor_al,w_mas,sigma_mas,n_ccd\n')
            for p in pts:
                f.write(f"{p['jd_tcb']:.6f},{p['scan_angle_deg']:.6f},{p['plx_factor_al']:.6f},"
                        f"{p['w_mas']:.6f},{p['sigma_mas']:.6f},{p['n_ccd']}\n")
        print(sid, len(rs), 'transits ->', len(pts), 'usable')
