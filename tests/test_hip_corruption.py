import sys, os, warnings
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
warnings.simplefilter('ignore')
from truth_systems import gj676a_like
from olivia.simulate import make_system
from olivia.io import read_hip2_iad


def test_corrupted_record_removed():
    f = make_system('/tmp/odr4_hipc', gj676a_like(), seed=3, write_hgca=False)
    L = open(f['hip']).read().splitlines()
    idx = [i for i, l in enumerate(L) if not l.startswith('#') and l.strip()]
    i = idx[40]
    p = L[i].split()
    p[5] = f'{float(p[5]) + 3.0:.2f}'
    p[1] = f'{float(p[1]) + 0.0021:.4f}'
    L.insert(i + 1, ' '.join(p))
    for j, l in enumerate(L):
        if l.startswith('# 85647'):
            L[j] = l.replace(' 110 ', ' 111 ', 1)
            break
    out = '/tmp/odr4_hipc/H085647_corrupt.d'
    open(out, 'w').write('\n'.join(L) + '\n')
    a = read_hip2_iad(out)
    assert len(a.t) == 110 and a.meta['corrupted_removed_epochs'] == [float(p[1])]
