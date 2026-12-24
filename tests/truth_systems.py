import numpy as np
from olivia.orbit import elements_from_rv

def gj676a_like():
    mpri = 0.703
    b = elements_from_rv(mpri, 1053.43, 125.3, 0.318, np.radians(85.6), np.radians(40.0), np.radians(113.2), np.radians(83.2))
    c = elements_from_rv(mpri, 11817.0, 101.6, 0.183, np.radians(262.7), np.radians(200.0), np.radians(119.1), np.radians(83.9),
                         mint_extra=b[0])
    return dict(name='GJ 676 A sim', ra0=262.5465, dec0=-51.6369, plx=62.5436, pmra=-260.1, pmdec=-184.6, vr=-39.04,
                mpri=mpri, planets=np.array([b, c]), hip_id=85647, source_id=5925209583053212800)

def nearby_fast():
    mpri = 0.30
    b = elements_from_rv(mpri, 4200.0, 40.0, 0.25, np.radians(120.0), np.radians(10.0), np.radians(60.0), np.radians(30.0))
    return dict(name='Fast star sim', ra0=150.0, dec0=40.0, plx=180.0, pmra=1500.0, pmdec=-2600.0, vr=95.0,
                mpri=mpri, planets=np.array([b]), hip_id=99999, source_id=1234567890123456789)
