import os, shutil
from olivia.paths import native_path, hip_iad_file, gaia_epochs_file, resolve_inputs
from olivia import config

HERE = os.path.dirname(__file__)


def test_native_path():
    if os.name != 'nt':
        assert native_path(r'C:\Users\RISHAV\Downloads\Hipparcos\IAD') == '/mnt/c/Users/RISHAV/Downloads/Hipparcos/IAD'
        assert native_path('/mnt/c/Users/RISHAV/Downloads/HGCA_vEDR3.fits') == '/mnt/c/Users/RISHAV/Downloads/HGCA_vEDR3.fits'


def test_layout(tmp_path=None):
    d = str(tmp_path or '/tmp/odr4_paths'); shutil.rmtree(d, ignore_errors=True)
    os.makedirs(os.path.join(d, 'IAD', 'H017')); os.makedirs(os.path.join(d, 'GaiaDR4'))
    open(os.path.join(d, 'IAD', 'H017', 'H017960.d'), 'w').write('x')
    open(os.path.join(d, 'GaiaDR4', '43802039287826432.csv'), 'w').write('x')
    open(os.path.join(d, 'rv.dat'), 'w').write('x')
    assert hip_iad_file(17960, os.path.join(d, 'IAD')).endswith(os.path.join('H017', 'H017960.d'))
    assert gaia_epochs_file(43802039287826432, os.path.join(d, 'GaiaDR4')).endswith('43802039287826432.csv')
    cfg = config.merge(config.DEFAULTS, {'target': {'gaia_dr4_id': 43802039287826432, 'hip_id': 17960},
                                         'paths': {'hip_iad_dir': os.path.join(d, 'IAD'), 'gaia_epochs_dir': os.path.join(d, 'GaiaDR4')},
                                         'data': {'rv': 'rv.dat'}})
    resolve_inputs(cfg, d, fetch_missing=False)
    assert cfg['data']['hip_iad'].endswith('H017960.d') and cfg['data']['gaia_epochs'].endswith('43802039287826432.csv')
    assert cfg['data']['rv'] == os.path.join(d, 'rv.dat')
    print('folder lookup ok:', cfg['data']['hip_iad'], cfg['data']['gaia_epochs'])


def test_config_template_parses():
    import os
    from olivia import config
    p = os.path.join(os.path.dirname(__file__), '..', 'examples', 'config_template.yaml')
    c = config.load(p)
    assert c['priors']['period_days_bounds'][1] == 1e7 and isinstance(c['priors']['sau_au'][1], float)
    known = set(config.DEFAULTS) | {'run_label'}
    assert set(c) <= known, set(c) - known
    for sec in ('model', 'nbody', 'sampler', 'star', 'data', 'plot', 'priors'):
        extra = set(c[sec]) - set(config.DEFAULTS[sec])
        assert not extra, (sec, extra)


def test_example_configs_parse():
    import glob
    import os
    from olivia import config
    files = sorted(glob.glob(os.path.join(os.path.dirname(__file__), '..', 'examples', '*', 'config.yaml')))
    assert len(files) == 2
    for p in files:
        c = config.load(p)
        assert set(c) <= set(config.DEFAULTS) | {'run_label'}
        for sec in ('model', 'nbody', 'sampler', 'star', 'data', 'plot', 'priors'):
            assert not set(c[sec]) - set(config.DEFAULTS[sec]), (p, sec)
        assert c['data']['rv'] and len(c['planets']) == c['model']['nplanets']


def test_hip_id_from_hgca(tmp_path):
    import numpy as np
    from astropy.io import fits
    from olivia import config as cfgmod
    from olivia.paths import resolve_inputs
    hg = tmp_path / 'hgca.fits'
    cols = [fits.Column(name='hip_id', format='K', array=np.array([1, 85647])),
            fits.Column(name='gaia_source_id', format='K', array=np.array([7, 5925209583053212800]))]
    fits.BinTableHDU.from_columns(cols).writeto(hg)
    (tmp_path / 'iad' / 'H085').mkdir(parents=True)
    (tmp_path / 'iad' / 'H085' / 'H085647.d').write_text('x')
    cfg = cfgmod.merge(cfgmod.DEFAULTS, {'target': {'name': 't', 'gaia_dr4_id': 5925209583053212800},
                                          'paths': {'hgca': str(hg), 'hip_iad_dir': str(tmp_path / 'iad'),
                                                    'gaia_epochs_dir': str(tmp_path)},
                                          'model': {'gaia': {'use': False}}})
    resolve_inputs(cfg, str(tmp_path), fetch_missing=False, log=lambda *a: None)
    assert cfg['target']['hip_id'] == 85647
    assert cfg['data']['hip_iad'].endswith('H085647.d')


def test_yaml_tabs(tmp_path):
    import pytest
    from olivia import config as cfgmod
    ok = tmp_path / 'ok.yaml'
    ok.write_text('target:\n  name: HD 111232 \t\t# name\n      \t\t# continued comment\n\t# tab-indented comment\n  gaia_dr4_id: 1\t# id\ndata:\n  rv: a.dat\n')
    assert cfgmod.read_yaml(ok)['target'] == {'name': 'HD 111232', 'gaia_dr4_id': 1}
    bad = tmp_path / 'bad.yaml'
    bad.write_text('target:\n\tname: x\n')
    with pytest.raises(cfgmod.ConfigError, match='line 2'):
        cfgmod.read_yaml(bad)
