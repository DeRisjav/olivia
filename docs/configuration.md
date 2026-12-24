# Configuration reference

A fit is described by one YAML file (usually `config.yaml`). Only `target.name` and `data.rv` (or another data set)
are required; every other key falls back to a default. The defaults live in one place,
[`src/olivia/config.py`](../src/olivia/config.py) (`DEFAULTS`), and `examples/config_template.yaml` lists every key
with a comment. The configurations of the worked examples ([examples.md](examples.md)) are in `examples/<star>/`. `olivia init` writes a complete file for a target.

## How a configuration is assembled

`config.load(path)` builds the configuration in three layers; a later layer overrides an earlier one key by key
(nested dictionaries are merged, lists and scalars are replaced):

1. `config.DEFAULTS` (package defaults);
2. the **settings file** of the machine (`~/.config/olivia/settings.yaml`, see [below](#settings-file)), normally
   only the `paths:` block;
3. the target's `config.yaml`. A `paths:` entry that is `null` in the config means "use the settings file".

Then `config.check` catches common typos (for example `mpri: [0.9 0.05]` without a comma) with a clear message,
and numbers written as `1e4` (which YAML 1.1 reads as text) are converted to floats.

Every run writes the fully resolved configuration to `config_used.yaml` in its run folder (including the companions
chosen by `nplanets: auto` and every default), so a run can always be reproduced from that file alone.

---

## `target`

| key | default | meaning |
|---|---|---|
| `name` | `target` | star name; used for file names (spaces become `_`) and figure titles |
| `gaia_dr4_id` | `null` | Gaia DR4 `source_id`; used to find or download the DR4 epoch file and, without a HIP number, the HGCA row |
| `companion_names` | `null` | labels of the companions for the results table, innermost first (e.g. `[c, b, d]`); see [results-table.md](results-table.md) |
| `hip_id` | `null` | Hipparcos number; used to find the IAD file (`hip_iad_dir/H<NNN>/H<NNNNNN>.d`) and the HGCA row; `null` with an HGCA file and `gaia_dr4_id` set: looked up in the HGCA |

## `paths` (data folders; normally set once in the settings file)

| key | meaning |
|---|---|
| `hip_iad_dir` | Hipparcos-2 IAD in the Java-tool layout `H<NNN>/H<NNNNNN>.d` (`NNN = HIP // 1000`); flat folders also work. Never downloaded. |
| `gaia_epochs_dir` | DR4 epoch files `<source_id>.csv` or `gaia_dr4_epochs_<source_id>.csv`; a missing file is downloaded into this folder |
| `hgca` | the HGCA FITS file (EDR3 edition) |
| `rv_dir` | folder searched for a relative `data.rv` |

## `data` (explicit files; override the folders)

| key | default | meaning |
|---|---|---|
| `gaia_epochs` | `null` | DR4 per-transit CSV ([format](data-formats.md#gaia-dr4-epoch-astrometry)) |
| `hip_iad` | `null` | Hipparcos IAD file ([format](data-formats.md#hipparcos-iad)) |
| `rv` | `null` | RV file ([format](data-formats.md#radial-velocities)) |
| `hgca` | `null` | HGCA FITS file |
| `rv_instruments` | `null` | instrument names in the order of the index column (default `0, 1, ...`; campaigns use `Inst-1, Inst-2, ...`) |
| `rv_sa_corrected` | all `true` | per instrument: are the RVs already corrected for secular acceleration? `false` adds the secular-acceleration term ([model.md](model.md#6-rv-model-and-likelihood)) |

Relative paths are relative to the folder of the config file.

## `star`

| key | default | meaning |
|---|---|---|
| `mpri` | `[1.0, null]` | host mass [M_sun] as `[mean, sigma]` → Gaussian prior; `sigma: null` → log-flat prior (1/M), as in orvara |
| `radial_velocity_kms` | `null` | systemic RV [km/s] for perspective acceleration. `null`: the Gaia RV of the HGCA row if available, else 0 (a warning is printed) |
| `parallax_mas` | `null` | `[value, sigma]`, e.g. Gaia DR3. With it, `model.parallax_prior` and `model.orbit_parallax` decide how it is used |
| `parallax_prior_mas` | `null` | legacy key: Gaussian prior on the fitted parallax, orbit projected with the fitted parallax |

## `model`

| key | default | meaning |
|---|---|---|
| `nplanets` | `auto` | number of companions; `auto` = model selection by BIC ([pipeline.md](pipeline.md#2-choosing-the-number-of-companions)). An integer with fewer guesses than companions: the missing ones come from the residual periodogram |
| `max_planets` | `4` | upper limit for `auto` |
| `start_period_window` | `2.0` | during the starting-point / MAP search each period stays within [P/f, P·f] of its guess (for guesses longer than the RV baseline T the lower limit extends to T/f, and there is no upper limit once P·f > T/2; companions with `P_range_days` use that instead); `null` = no limit. The sampler is not limited |
| `auto_min_dbic` | `10.0` | a companion is kept only if the BIC drops by more than this |
| `auto_max_fap` | `0.01` | a residual-periodogram peak shorter than half the RV baseline is tried only if its false-alarm probability is below this (`null` = no gate) |
| `auto_long_periods` | `[2.0]` | at every step of `auto`, also fit a companion with these multiples of the RV baseline as starting period; its period may move anywhere above half the baseline (`[]` = off) |
| `auto_workers` | `auto` | processes used to fit the candidates of one `auto` step in parallel: `auto` = CPU cores − 1, or a number; `1` fits them one after the other. Inside a campaign job it is always 1 |
| `auto_long_period_max_days` | `null` | skip long-period candidates whose starting period exceeds this |
| `auto_jackknife` | `true` | the BIC gain of a new companion must exceed `auto_min_dbic` also after removing the night (RVs closer than 0.3 d) that contributes most to it |
| `auto_period_days` | `[1.5, null]` | period range searched by `auto` (`null` upper limit: 5 × the RV baseline) |
| `reference_epoch_jyear` | `2017.5` | epoch of the five global astrometric parameters (DR4: J2017.5) |
| `light_time` | `true` | include the light-time factor f_T in the propagation |
| `rv_jitter` | `shared` | `shared`: one RV jitter for all instruments (orvara); `per_instrument`: one per instrument |
| `rv_trend` | `none` | `linear` (dv/dt) or `quadratic` (dv/dt, d²v/dt²) trend, sampled |
| `rv_trend_ref_jd` | `null` | reference epoch of the trend (default: median RV epoch) |
| `gaia.use` | `true` | use the DR4 epochs |
| `gaia.err_scale` | `1.0` | multiply the DR4 per-transit uncertainties by this factor |
| `gaia.jitter_mas` | `0.0` | fixed extra noise added in quadrature [mas] |
| `gaia.fit_jitter` | `false` | sample an astrometric jitter `jit_gaia` instead (log-flat prior `priors.ast_jitter_mas`) |
| `hip.use` | `true` | use the Hipparcos IAD |
| `hip.error_inflation` | `true` | apply the Michalik et al. (2014) error inflation from the F2 statistic |
| `hip.err_scale`, `hip.jitter_mas`, `hip.fit_jitter` | `1.0`, `0.0`, `false` | as for Gaia |
| `hip.frame_rotation` | Gaia Collab. values | `eps0_mas`, `omega_mas_yr`, `epoch_jyear`: orientation and spin of the Hipparcos frame relative to Gaia |
| `hgca.mode` | `check` | `off`; `check`: posterior-predictive comparison only (χ² and figure); `likelihood`: add the three HGCA proper motions to the likelihood (counts Hipparcos/Gaia information twice when the IAD and the DR4 epochs are also used) |
| `interactions` | `keplerian` | `keplerian`: sum of Keplerians (orvara); `nbody`: mutual interactions with REBOUND |
| `parallax_prior` | `gaussian` | with `star.parallax_mas`: `gaussian` prior on the fitted parallax, or `flat` |
| `orbit_parallax` | `fixed` | with `star.parallax_mas`: project the orbit with that fixed value (`fixed`) or with the fitted reference parallax (`fitted`). Without `star.parallax_mas` the parallax is free and the orbit uses the reference solution |
| `inclination_range_deg` | `[0, 180]` | allowed inclination of all astrometric companions; `[0, 90]` or `[90, 180]` restricts to one hemisphere |
| `astro_auto_threshold` | `0.25` | a companion gets an astrometric orbit (`astrometry: auto`) only if its minimum-mass signature α_min exceeds this × the median per-transit error of the most precise astrometric data set |
| `lambda_ref_jd` | `null` | epoch of the sampled mean longitude (default: median RV epoch) |

## `nbody` (only with `model.interactions: nbody`)

| key | default | meaning |
|---|---|---|
| `integrator` | `whfast` | `whfast` (fast, symplectic) or `ias15` (adaptive, machine precision) |
| `dt_frac` | `0.005` | WHFast step as a fraction of the innermost period |
| `epsilon` | `1e-9` | IAS15 accuracy parameter |
| `geometry` | `auto` | `auto`: astrometric companions get their own orientation, the others are coplanar with the first; `coplanar`: one shared orientation; `free`: all independent |
| `unbound_check` | `true` | reject parameter vectors in which a companion is ejected during the data span |
| `resonance` | `null` | `[p+q, p]` to analyze in `olivia dynamics`; `null` = nearest low-order ratio |
| `dynamics_draws` | `200` | posterior draws for the resonance / stability analysis |
| `dynamics_orbits` | `2000` | integration length (outer orbits) for the resonant angles |
| `megno_orbits` | `100000` | integration length (inner orbits) for MEGNO |

## `priors`

| key | default | meaning |
|---|---|---|
| `msec_msun` | `[1e-6, 1.0]` | allowed companion mass range [M_sun] (with `mass_prior: orvara`: log-flat inside) |
| `sau_au` | `[1e-3, 1e4]` | semi-major-axis range [AU] |
| `ecc_max` | `0.99` | maximum eccentricity (per companion: `planets[k].e_max`) |
| `rv_jitter_ms` | `[1e-3, 1e3]` | log-flat RV jitter prior [m/s] |
| `ast_jitter_mas` | `[1e-4, 10]` | log-flat astrometric jitter prior [mas] (only with `fit_jitter`) |
| `rv_trend`, `rv_curv` | `[-1e3, 1e3]`, `[-1e2, 1e2]` | uniform priors on the trend [m/s/yr] and curvature [m/s/yr²] |
| `period_days` | `null` | optional Gaussian period priors, one `[mean, sigma]` (or `null`) per companion |
| `inclination` | `sin` | `sin`: isotropic orientations; `uniform`: flat in i |
| `mass_prior` | `orvara` | `orvara`: log-flat in mass and semi-major axis (through a Jacobian, [model.md](model.md#3-priors-jointmodellog_prior)); `none`: log-flat in P and K |
| `period_days_bounds` | `[0.1, 1e7]` | hard limits on P [d] (per companion: `planets[k].P_range_days`) |
| `K_ms_bounds` | `[1e-3, 1e5]` | hard limits on K [m/s] |

## `planets` (starting guesses, one entry per companion)

```yaml
planets:
  - {P_days: 1053, K_ms: 125, e: 0.32}                     # minimal
  - {P_days: 11800, K_ms: 100, e: 0.2, omega_deg: 90, M0_deg: 0, astrometry: auto,
     P_range_days: [9000, 16000], e_max: 0.9, inc_range_deg: [90, 180], inc_deg: 120, asc_deg: 40}
```

| key | meaning |
|---|---|
| `P_days`, `K_ms` | period [d] and RV semi-amplitude [m/s] (required) |
| `e`, `omega_deg` | eccentricity (default 0.1) and argument of periastron [deg] (default 90) |
| `M0_deg` or `Tp_jd` | mean anomaly at 2010.0 [deg], or time of periastron [JD] |
| `astrometry` | `auto` (default; see `model.astro_auto_threshold`), `true` (always fit an orbit), `false` (RVs only, m sin i) |
| `P_range_days` | hard period window `[min, max]` for this companion (`olivia init --prange f` writes `[P/f, P×f]`) |
| `e_max` | maximum eccentricity for this companion |
| `inc_range_deg` | allowed inclination range for this companion |
| `inc_deg`, `asc_deg` | starting orientation (normally found by the inclination scan) |

Companions are always re-ordered by period. `start_file:` (an orvara-format start file) replaces the automatic
starting-point search.

## `sampler`

| key | default | meaning |
|---|---|---|
| `kind` | `emcee` | `emcee` (affine-invariant ensemble with differential-evolution moves), `ptemcee` (parallel tempering), `dynesty` (nested sampling) |
| `nwalkers` | `64` | walkers (emcee, ptemcee) |
| `nsteps` | `20000` | steps per walker |
| `thin` | `20` | keep every `thin`-th step in the chain file |
| `burn_frac` | `0.5` | fraction of the stored chain discarded as burn-in by `summary`, `plot` and the campaign analysis (the full chain is always saved) |
| `ntemps`, `tmax` | `5`, `null` | ptemcee temperatures and maximum temperature |
| `nthreads` | `1` | processes for the per-walker emcee path (the vectorized path does not need them) |
| `vectorize` | `true` | evaluate all walkers of a step in one vectorized call (`batch.py`) when the model is supported |
| `seed` | `1` | random seed (walker initialization and moves) |
| `dynesty_nlive`, `dynesty_dlogz`, `dynesty_sample`, `dynesty_dynamic` | `1000`, `0.1`, `rslice`, `false` | dynesty settings |

## `plot`

| key | default | meaning |
|---|---|---|
| `sky_draws` | `true` | posterior draws with a mass color bar on the sky-orbit figure |
| `sky_orbit_label` | `MAP Orbit` | legend label of the best orbit |
| `sky_barycenter_in_legend` | `true` | list the barycenter in the legend |
| `sky_cmap` | `magma` | color map of the posterior draws (colored by companion mass) on the sky-orbit figure; any matplotlib name. The corner plots take their colors from the same map ([plotting.md](plotting.md#corner-plots)) |
| `sky_gaia_color` | `teal` | color of the Gaia DR4 epochs (points and error bars) on the sky-orbit figure |
| `sky_cmap_range` | `[0.15, 0.9]` | part of the color map used; drops the near-black start (confusable with the black MAP orbit) and near-white end of `magma` |
| `corner_bins` | `40` | bins of the corner histograms |
| `corner_contour_smooth` | `1.5` | Gaussian smoothing (in bins) of the corner contours only; `0` = raw |
| `corner_max_points` | `15000` | maximum number of samples drawn as points in the corner plots (all samples enter the histograms) |

## Other top-level keys

| key | default | meaning |
|---|---|---|
| `output_dir` | `out` | folder (relative to the config) that holds the run folders |
| `run_label` | `null` | suffix of new run folders (`--label` overrides it) |
| `start_file` | `null` | orvara start file (value column; jitter row(s), `mpri`, then 7 rows per companion) |

---

## Settings file

`~/.config/olivia/settings.yaml` (or the file named by `$OLIVIA_SETTINGS`) holds what is specific to a machine:

```yaml
paths:
  hip_iad_dir: C:\Users\RISHAV\Downloads\Hipparcos\IAD
  gaia_epochs_dir: /home/rishav/gaia_dr4/epochs
  hgca: /mnt/c/Users/RISHAV/Downloads/HGCA_vEDR3.fits
```

It is merged into every configuration (layer 2 above), so target configs only need IDs. Lookup order for each data
set (`paths.resolve_inputs`): an explicit `data:` entry, then the folders (`hip_iad_dir/H<NNN>/H<NNNNNN>.d`;
`gaia_epochs_dir/<source_id>.csv` or `gaia_dr4_epochs_<source_id>.csv`). A missing Gaia file is downloaded from the
Gaia archive and saved in `gaia_epochs_dir`; a missing Hipparcos file is an error (it is never downloaded).

Windows paths are translated automatically under WSL (`C:\x\y` ↔ `/mnt/c/x/y`, `paths.native_path`).

## Campaign manifests

Campaigns (many systems from one file) use a different, higher-level file, `campaign.yaml`, whose `settings:` block
is merged into each run's configuration. See [campaigns.md](campaigns.md#the-manifest).
