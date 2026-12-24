# Worked examples

This page walks through two real systems fitted with OLIVIA. Each one shows a different situation you will run
into:

| system | companions | what it shows |
|---|---|---|
| [HD 111232](#hd-111232-a-planet-and-a-brown-dwarf) | 2 | a well-sampled inner planet plus an outer brown dwarf seen only as a long RV trend and a curved Gaia track. |
| [HD 125612](#hd-125612-three-planets-one-of-them-rv-only) | 3 | a three-planet system with a hot Neptune that is far too small for astrometry, so it is fitted as an RV-only companion. |

For each system you get the configuration file, the figures that `olivia plot` makes, and a short explanation of
what each figure tells you. The configuration files are in [`examples/`](../examples) in the repository: copy one
next to your RV file and you have a working starting point for a similar star.

> **About the figures.** These are the figures of the original runs, made with OLIVIA 3.0.0. In current versions,
> corner plots use warm shades from the `magma` color map (the same map as the sky orbit) instead of the blue
> shades shown here. Everything else looks the same.

## Before you start

Both examples assume that the data folders of your machine are stored in the settings file, so that the
configurations do not need to contain machine-specific paths:

```bash
olivia settings --hip-iad-dir /path/to/Hipparcos/IAD \
                --gaia-epochs-dir ~/olivia_data/gaia_dr4 \
                --hgca /path/to/HGCA_vEDR3.fits
```

Then for each star:

```bash
mkdir -p ~/olivia_runs/HD111232 && cd ~/olivia_runs/HD111232
cp ~/code/olivia/examples/HD111232/config.yaml .
cp /wherever/your/data/is/HD111232_RV.dat .
olivia check config.yaml      # reads all data; downloads the Gaia DR4 epochs if they are missing
olivia fit config.yaml        # starting points, MAP fit, sampling
olivia summary config.yaml    # posterior table and diagnostic warnings
olivia plot config.yaml       # all figures
```

The RV files themselves are not part of the repository. Use your own compilation of the published RVs, in the
format described in [data-formats.md](data-formats.md#radial-velocities): one line per measurement with
`BJD  RV[m/s]  error[m/s]  instrument_index`.

### About the configuration files

The files in `examples/` are the `config_used.yaml` files of the runs shown here, with two changes:

1. Machine-specific paths were removed (`paths:` is all `null`, so the settings file is used) and `data.rv` is a
   file name relative to the config.
2. The keys added since those runs are included with their current defaults: `auto_max_fap: 0.01`,
   `auto_long_periods`, `auto_workers`, `auto_long_period_max_days` and `auto_jackknife` (see
   [configuration.md](configuration.md#model)). They only matter when `nplanets: auto`.

A `config_used.yaml` lists every key, including the defaults. That makes it long, but it also means nothing is
hidden: what you see is exactly what the fit used. You do not need to write files this long yourself. A minimal
configuration only needs the target, the RV file, the host mass and (optionally) guesses for the companions; every
other key falls back to its default.

The `planets:` block in a `config_used.yaml` holds the MAP solution of that run. Used as starting guesses, it
makes a new fit start right next to the answer, so the starting-point search is quick.

---

## HD 111232: a planet and a brown dwarf

HD 111232 is a G dwarf (0.83 M_sun) with a 3.2 yr giant planet and an outer brown dwarf on a 70 yr orbit. The RVs
come from HARPS before and after its 2015 fiber upgrade, which are treated as two instruments (`HARPS03`,
`HARPS15`).

### Configuration

From [`examples/HD111232/config.yaml`](../examples/HD111232/config.yaml):

```yaml
target: {name: HD 111232, gaia_dr4_id: 5855730584310531200, hip_id: 62534}
data: {rv: HD111232_RV.dat, rv_instruments: [HARPS03, HARPS15]}
star:
  mpri: [0.83, 0.03]
model:
  nplanets: 2
  rv_jitter: per_instrument
  hgca: {mode: check}
planets:
- {P_days: 1168.7, K_ms: 160.5, e: 0.208, omega_deg: 94.36, M0_deg: 153.3, astrometry: true, inc_deg: 105.1,
   asc_deg: 221.2}
- {P_days: 23912.2, K_ms: 145.6, e: 0.3829, omega_deg: 7.253, M0_deg: 290.4, astrometry: true, inc_deg: 108.1,
   asc_deg: 221.1}
```

Both companions get `astrometry: true`. Leaving `astrometry` out lets OLIVIA decide for each companion: it gets an
astrometric orbit if its expected signal is larger than `astro_auto_threshold` (0.25) times the typical DR4 error.

This system is also a good test of `nplanets: auto`. Run on the RVs alone, the selection finds the inner planet
in the periodogram, then the outer companion through the long-period candidate (twice the RV baseline), and stops
at two companions because a third one does not reduce the BIC by more than `auto_min_dbic` (10).

`rv_instruments` names the RV instruments in the order of the instrument index. Without it, they are called `inst0`,
`inst1`, ... in the figures.

<details>
<summary>Full configuration file</summary>

```yaml
target: {name: HD 111232, gaia_dr4_id: 5855730584310531200, hip_id: 62534}
paths: {hip_iad_dir: null, gaia_epochs_dir: null, hgca: null, rv_dir: null}
data: {gaia_epochs: null, hip_iad: null, rv: HD111232_RV.dat, hgca: null, rv_instruments: [HARPS03, HARPS15], rv_sa_corrected: null}
star:
  mpri: [0.83, 0.03]
  radial_velocity_kms: null
  parallax_mas: null
  parallax_prior_mas: null
model:
  nplanets: 2
  start_period_window: 2.0
  max_planets: 4
  auto_min_dbic: 10.0
  auto_max_fap: 0.01
  auto_period_days: [1.5, null]
  auto_long_periods: [2.0]
  auto_workers: auto
  auto_long_period_max_days: null
  auto_jackknife: true
  reference_epoch_jyear: 2017.5
  light_time: true
  rv_jitter: per_instrument
  rv_trend: none
  rv_trend_ref_jd: null
  gaia: {use: true, err_scale: 1.0, jitter_mas: 0.0, fit_jitter: false}
  hip:
    use: true
    error_inflation: true
    err_scale: 1.0
    jitter_mas: 0.0
    fit_jitter: false
    frame_rotation:
      eps0_mas: [-0.401, -1.138, 0.335]
      omega_mas_yr: [-0.072, 0.215, 0.077]
      epoch_jyear: 1991.25
  hgca: {mode: check}
  interactions: keplerian
  parallax_prior: gaussian
  orbit_parallax: fixed
  inclination_range_deg: [0, 180]
  astro_auto_threshold: 0.25
  lambda_ref_jd: null
nbody: {integrator: whfast, dt_frac: 0.005, epsilon: 1.0e-09, geometry: auto, unbound_check: true, resonance: null, dynamics_draws: 200,
  dynamics_orbits: 2000, megno_orbits: 100000}
priors:
  msec_msun: [1.0e-06, 1.0]
  sau_au: [0.001, 10000.0]
  ecc_max: 0.99
  rv_jitter_ms: [0.001, 1000.0]
  ast_jitter_mas: [0.0001, 10.0]
  rv_trend: [-1000.0, 1000.0]
  rv_curv: [-100.0, 100.0]
  period_days: null
  inclination: sin
  mass_prior: orvara
  period_days_bounds: [0.1, 10000000.0]
  K_ms_bounds: [0.001, 100000.0]
planets:
- {P_days: 1168.7, K_ms: 160.5, e: 0.208, omega_deg: 94.36, M0_deg: 153.3, astrometry: true, inc_deg: 105.1, asc_deg: 221.2}
- {P_days: 23912.2, K_ms: 145.6, e: 0.3829, omega_deg: 7.253, M0_deg: 290.4, astrometry: true, inc_deg: 108.1, asc_deg: 221.1}
start_file: null
sampler:
  kind: emcee
  nwalkers: 100
  nsteps: 50000
  thin: 20
  burn_frac: 0.5
  ntemps: 5
  tmax: null
  nthreads: 1
  seed: 1
  dynesty_nlive: 1000
  dynesty_dlogz: 0.1
  dynesty_sample: rslice
  dynesty_dynamic: false
plot:
  sky_draws: true
  sky_orbit_label: MAP Orbit
  sky_barycenter_in_legend: true
  sky_cmap: magma
  sky_gaia_color: teal
  sky_cmap_range: [0.15, 0.9]
  corner_bins: 40
  corner_contour_smooth: 1.5
output_dir: out
```

</details>

### Radial velocities

![HD 111232 RV time series](images/examples/HD111232_rv.png)

`<tag>_rv`: the RVs of all instruments with the MAP model (black) and 50 posterior draws (gray). The panel below
shows the residuals (O-C), and their RMS is in the title. The 3.2 yr planet is the obvious oscillation, and the brown dwarf shows up as the long rise underneath
it. The RVs cover only a small part of the 70 yr orbit, so on their own they constrain the outer companion poorly.

![HD 111232 phased RVs](images/examples/HD111232_rv_phased.png)

`<tag>_rv_phased`: the RVs folded on the orbital period, with the phase counted from periastron. There is one panel
per companion, each with the signal of the other companion removed (each panel is
also saved on its own as `<tag>_rv_phased_companion<k>`).
The inner planet (left) is sampled at every phase. For the outer companion (right), the data only cover phases
0.7 to 1.0: the rest of the curve is an extrapolation of the model. The title of each panel gives the MAP period
and semi-amplitude.

This figure is the fastest way to see which parts of an orbit are measured and which are inferred.

### Astrometry

![HD 111232 sky orbit](images/examples/HD111232_sky_orbit.png)

`<tag>_sky_orbit`: the reflex motion of the star (strictly, of its photocenter) on the sky, in mas relative to the
barycenter (+). Colored curves are posterior draws, the black curve is the MAP orbit, and the teal points are the
Gaia DR4 transits. Each transit measures the position only along the scan direction, so the points are drawn at the
model position of their epoch, moved along the scan by their residual.

With two companions, the curves cover the DR4 window (plus 200 days on each side) rather than a
full period. The track is the sum of the two orbits: the loops come from the 3.2 yr planet and the overall drift
from the brown dwarf. The color bar shows the mass of companion 2 (the brown dwarf): with several companions, the
draws are colored by the mass of the outermost companion that has an astrometric orbit.

The draws fan out away from the DR4 window. This is the brown dwarf's 70 yr orbit: Gaia measures its curvature
over five years, which constrains the orbit, but not well enough to fix where the star goes decades later.

![HD 111232 along-scan residuals](images/examples/HD111232_along_scan.png)

`<tag>_along_scan`: the along-scan data of each mission after subtracting the best 5-parameter (position, parallax,
proper motion) model. Orange points are the Gaia DR4 data, blue squares the Hipparcos data, and black dots the orbit
model at each epoch. The lower panels show the residuals after subtracting the orbit as well. The χ² and the number
of measurements are in the titles.

The Gaia signal is about ±5 mas, far above the 0.05 mas residuals. In the Hipparcos panel the
orbit signal (about ±15 mas) is clearly visible above the noise, so for this star Hipparcos also contributes: it
measures the position of the star 25 years before Gaia, which helps constrain the long orbit.

### Posterior

The corner plots show the posterior of the host mass, the companion mass and the orbital elements. Dashed lines mark
the 16th, 50th and 84th percentiles, and the numbers above each column are the median and the 1σ interval.

![HD 111232 b corner plot](images/examples/HD111232_corner_b.png)

`<tag>_corner_companion1` (HD 111232 b): M = 7.48 ± 0.19 M_Jup, P = 3.1998 ± 0.0010 yr, e = 0.208 ± 0.003,
i = 105.1 ± 0.9°. Everything is measured precisely, and the mass is correlated only with the host mass.

![HD 111232 c corner plot](images/examples/HD111232_corner_c.png)

`<tag>_corner_companion2` (HD 111232 c): M = 18.6 (+1.5/-1.2) M_Jup, P = 71 (+20/-11) yr, e = 0.40 (+0.05/-0.03),
i = 108.1 ± 0.8°. The period has a long tail to high values, and P, a, e and the mass are strongly correlated: a
longer orbit needs a higher eccentricity and a higher mass to produce the same short arc. This is typical when an
orbit is only partly covered. The inclination and the node, by contrast, are measured well, because they come
from the direction and curvature of the Gaia track.

---

## HD 125612: three planets, one of them RV-only

HD 125612 is a G dwarf (1.19 M_sun) with three planets: a 4.2 d hot Neptune (c), a 1.5 yr giant (b) and a 7.7 yr
giant (d). The RVs come from three instruments.

### Configuration

From [`examples/HD125612/config.yaml`](../examples/HD125612/config.yaml):

```yaml
target: {name: HD 125612, gaia_dr4_id: 6296703260330865536, hip_id: 70123}
data: {rv: HD125612_RV.dat, rv_instruments: null}
star:
  mpri: [1.19, 0.07]
model:
  nplanets: 3
  max_planets: 3
  rv_jitter: per_instrument
  hgca: {mode: check}
planets:
- {P_days: 4.15499, K_ms: 6.841, e: 0.1252, omega_deg: 128.0, M0_deg: 2.099, astrometry: false}
- {P_days: 556.23, K_ms: 78.85, e: 0.4393, omega_deg: 44.18, M0_deg: 195.6, astrometry: true,
   inc_deg: 59.23, asc_deg: 55.11}
- {P_days: 2821.75, K_ms: 99.08, e: 0.1102, omega_deg: 307.1, M0_deg: 93.5, astrometry: true,
   inc_deg: 80.98, asc_deg: 69.36}
```

The key line is `astrometry: false` for the 4.2 d planet. Its astrometric signal is well below 0.1 µas, far below
anything Gaia can measure, so it gets no inclination or node: it is fitted with the RV parameters only
(P, K, e, ω, M0) and reported with its minimum mass. This keeps two meaningless parameters out of the sampler. If
you leave `astrometry` out, OLIVIA makes the same choice on its own.

In the output, companions are numbered by period, shortest first. That is not the order of their discovery letters: here companion 1 = c,
companion 2 = b and companion 3 = d.

<details>
<summary>Full configuration file</summary>

```yaml
target: {name: HD 125612, gaia_dr4_id: 6296703260330865536, hip_id: 70123}
paths: {hip_iad_dir: null, gaia_epochs_dir: null, hgca: null, rv_dir: null}
data: {gaia_epochs: null, hip_iad: null, rv: HD125612_RV.dat, hgca: null, rv_instruments: null, rv_sa_corrected: null}
star:
  mpri: [1.19, 0.07]
  radial_velocity_kms: null
  parallax_mas: null
  parallax_prior_mas: null
model:
  nplanets: 3
  start_period_window: 2.0
  max_planets: 3
  auto_min_dbic: 10.0
  auto_max_fap: 0.01
  auto_period_days: [1.5, null]
  auto_long_periods: [2.0]
  auto_workers: auto
  auto_long_period_max_days: null
  auto_jackknife: true
  reference_epoch_jyear: 2017.5
  light_time: true
  rv_jitter: per_instrument
  rv_trend: none
  rv_trend_ref_jd: null
  gaia: {use: true, err_scale: 1.0, jitter_mas: 0.0, fit_jitter: false}
  hip:
    use: true
    error_inflation: true
    err_scale: 1.0
    jitter_mas: 0.0
    fit_jitter: false
    frame_rotation:
      eps0_mas: [-0.401, -1.138, 0.335]
      omega_mas_yr: [-0.072, 0.215, 0.077]
      epoch_jyear: 1991.25
  hgca: {mode: check}
  interactions: keplerian
  parallax_prior: gaussian
  orbit_parallax: fixed
  inclination_range_deg: [0, 180]
  astro_auto_threshold: 0.25
  lambda_ref_jd: null
nbody: {integrator: whfast, dt_frac: 0.005, epsilon: 1.0e-09, geometry: auto, unbound_check: true, resonance: null, dynamics_draws: 200,
  dynamics_orbits: 2000, megno_orbits: 100000}
priors:
  msec_msun: [1.0e-06, 1.0]
  sau_au: [0.001, 10000.0]
  ecc_max: 0.99
  rv_jitter_ms: [0.001, 1000.0]
  ast_jitter_mas: [0.0001, 10.0]
  rv_trend: [-1000.0, 1000.0]
  rv_curv: [-100.0, 100.0]
  period_days: null
  inclination: sin
  mass_prior: orvara
  period_days_bounds: [0.1, 10000000.0]
  K_ms_bounds: [0.001, 100000.0]
planets:
- {P_days: 4.15499, K_ms: 6.841, e: 0.1252, omega_deg: 128.0, M0_deg: 2.099, astrometry: false}
- {P_days: 556.23, K_ms: 78.85, e: 0.4393, omega_deg: 44.18, M0_deg: 195.6, astrometry: true, inc_deg: 59.23, asc_deg: 55.11}
- {P_days: 2821.75, K_ms: 99.08, e: 0.1102, omega_deg: 307.1, M0_deg: 93.5, astrometry: true, inc_deg: 80.98, asc_deg: 69.36}
start_file: null
sampler:
  kind: emcee
  nwalkers: 100
  nsteps: 50000
  thin: 20
  burn_frac: 0.5
  ntemps: 5
  tmax: null
  nthreads: 1
  seed: 1
  dynesty_nlive: 1000
  dynesty_dlogz: 0.1
  dynesty_sample: rslice
  dynesty_dynamic: false
plot:
  sky_draws: true
  sky_orbit_label: MAP Orbit
  sky_barycenter_in_legend: true
  sky_cmap: magma
  sky_gaia_color: teal
  sky_cmap_range: [0.15, 0.9]
  corner_bins: 40
  corner_contour_smooth: 1.5
output_dir: out
```

</details>

### Radial velocities

![HD 125612 RV time series](images/examples/HD125612_rv.png)

`<tag>_rv`: the sum of all three signals. With three companions the time series is hard to read by eye, which is
why the phased figure below is the one to look at.

![HD 125612 phased RVs](images/examples/HD125612_rv_phased.png)

`<tag>_rv_phased`: each companion with the other two removed. The 4.2 d signal (left) has a
semi-amplitude of 7 m/s, comparable to the errors, but it is sampled densely enough at all phases to be detected
clearly. The two giants are sampled well at every phase.

### Astrometry

![HD 125612 sky orbit](images/examples/HD125612_sky_orbit.png)

`<tag>_sky_orbit`: the combined reflex motion of the two outer planets during the DR4 window. The signal is only
about ±0.4 mas, much smaller than in the other two examples, and the individual Gaia transits (with their ±1σ
along-scan error bars) scatter visibly around the MAP orbit. The track still traces more than one full turn of
the 556 d orbit, which is what fixes the inclinations.

![HD 125612 along-scan residuals](images/examples/HD125612_along_scan.png)

`<tag>_along_scan`: the Gaia orbit signal (±0.4 mas) is well above the 0.05 mas errors, and χ² = 98.5 for
N = 69 is close to the expected value. For Hipparcos, the orbit signal is invisible below the 5 to 10 mas errors:
here Hipparcos contributes only to the proper motion, not to the orbit.

### Posterior

![HD 125612 b corner plot](images/examples/HD125612_corner_b.png)

`<tag>_corner_companion2` (HD 125612 b): M = 3.64 (+0.36/-0.29) M_Jup, P = 1.5227 ± 0.0019 yr,
e = 0.439 ± 0.009, i = 62 (+11/-8)°. The inclination has a tail toward 90° and beyond, and mass and inclination
are anticorrelated: an orbit seen closer to edge-on needs a smaller true mass for the same RV amplitude. This is
the typical shape of the posterior for a companion whose astrometric signal is detected, but only at moderate
signal-to-noise.

![HD 125612 d corner plot](images/examples/HD125612_corner_d.png)

`<tag>_corner_companion3` (HD 125612 d): M = 7.84 ± 0.32 M_Jup, P = 7.73 ± 0.04 yr, e = 0.111 ± 0.008,
i = 81 ± 4°. The larger astrometric signal gives a much tighter inclination than for b.

The 4.2 d planet (companion 1) is RV-only, so it gets no corner plot: its inclination is unknown and the corner
plot would show the prior. Its parameters, including the minimum mass M sin i, are in the posterior table written
by `olivia summary`.

---

## What to take away

* **Look at the phased RVs first.** They show at once which parts of each orbit are covered by data.
* **Check the along-scan χ².** A χ² much larger than N for Gaia means either a missing companion or
  underestimated errors. Try `model.gaia.fit_jitter: true`, and see [troubleshooting.md](troubleshooting.md).
* **Read correlations in the corner plots.** A tight mass-host mass correlation means the host mass limits the
  planet mass. Correlations among P, a, e and M mean the orbit is only partly covered. A mass-inclination
  anticorrelation means the inclination is the limiting factor.
* **Run `olivia summary`.** It prints warnings for the common problems (poor convergence, χ² too high, weak and
  very eccentric signals, poorly constrained periods), so you do not have to spot them by eye.
