# Results table

Every finished run can write one CSV file with **one row per companion**. The file has the same columns, in the
same order, for every run: one companion or several, RV+astrometry or RV-only, Gaia DR4 and Hipparcos or Gaia DR4
only. Quantities that do not apply to a companion (for example the inclination of an RV-only companion) are left
empty. Because the columns never change, you can build the master table of a paper by copying the rows of each
system into one file.

## Making the table

```bash
olivia summary config.yaml                    # posterior table, warnings, and the results CSV
olivia table config.yaml                      # only the results CSV
olivia table config.yaml --names c,b,d        # with planet letters, innermost first
olivia table config.yaml --run 2026-12-20     # for an older run (default: the latest)
olivia table config.yaml -o HD125612.csv      # somewhere else
olivia table-columns                          # list the columns with units and meaning
```

The file is written to the run folder as `<tag>_results.csv` (`<tag>` is the target name with spaces replaced by
underscores). Labels for the `designation` column can also be stored in the configuration, so you do not have to
pass `--names` every time:

```yaml
target: {name: HD 125612, gaia_dr4_id: 6296703260330865536, hip_id: 70123, companion_names: [c, b, d]}
```

The labels are given innermost first, in the order of the `companion` column. If their number does not match the
number of companions (for example after `nplanets: auto` found a different number), they are ignored with a warning.

## Combining systems

Every file has a header line and then one line per companion. To build one table from all your systems:

```bash
head -n 1 HD111232_results.csv > all_systems.csv
for f in */out/*/*_results.csv; do tail -n +2 "$f" >> all_systems.csv; done
```

or in Python:

```python
import glob, pandas as pd
t = pd.concat([pd.read_csv(f) for f in glob.glob('*/out/*/*_results.csv')], ignore_index=True)
t.to_csv('all_systems.csv', index=False)
```

With several runs of one system, pick the run you want (for example with `olivia runs config.yaml`) rather than
taking every file.

## How the numbers are defined

**Posterior summaries.** Each fitted or derived quantity has up to six columns:

| suffix | meaning |
|---|---|
| `_med` | posterior median |
| `_errp` | 84.135th percentile minus the median (the +1σ error) |
| `_errm` | median minus the 15.865th percentile (the -1σ error) |
| `_lo95`, `_hi95` | 2.5th and 97.5th percentiles (the 95% interval, for limits) |
| `_map` | the value at the maximum a posteriori solution (`<tag>_map.txt`) |

Angles (ω, Ω, mean longitude) are summarized around their circular mean, so an interval that crosses 0°/360° is
correct. The burn-in (`sampler.burn_frac`) is removed first, as in `olivia summary`.

**Masses.** `mass_mjup` is the true mass and is filled only for companions with an astrometric orbit.
`msini_mjup` is filled for every companion, so it is the column to use when you compare with RV-only literature
values. For an RV-only companion, the fitted mass parameter is the minimum mass, so `msini_mjup` is that parameter
and `mass_mjup` is empty. `mass_snr` uses the true mass when it exists, otherwise m sin i.

**Which data constrain a companion.** `fit_type` is `RV+astrometry` or `RV-only`. `astrometry_data` is `DR4+HIP`,
`DR4` or `HIP` for an astrometric companion and `none` for an RV-only one. `astrometry_reason` gives the reason
OLIVIA chose (or was told) to give the companion an astrometric orbit. The `gaia_*` and `hip_*` columns describe the
astrometric data of the system.

**RV data.** The instrument names, the number of points per instrument, the baselines and the median errors are
computed from the RV file as it is read (after `data.rv_instruments` names the instruments). Lists have one entry
per instrument, separated by semicolons, in the order of the instrument index. `rv_baseline_d` is the combined
baseline: last minus first epoch over all instruments.

**Model comparison.** `n_data` counts every measurement in the likelihood. `n_params_total` counts the sampled
parameters plus the parameters marginalized analytically (one RV offset per instrument and, with astrometry, the
five astrometric parameters). BIC and AIC are evaluated at the MAP. They compare models fitted to the same data
(for example 2 or 3 companions of one system), not different systems.

**Convergence.** `tau_max` is the largest integrated autocorrelation time of the sampled parameters, in stored
steps (after thinning), and `n_over_tau_min` is the chain length after burn-in divided by it (aim for at least 50).
`ess_min` is the effective number of independent samples for that parameter. `rhat_max` is the split Gelman-Rubin
statistic computed over walkers. Ensemble walkers are not independent chains, so read it as a check for walkers
stuck in different modes (values well above 1.1) rather than as a formal test. For the nodes and mean longitudes,
τ and R-hat are computed on their sine and cosine.

**Timing and benchmarks.**

* `time_select_s`, `time_map_s` and `time_sample_s` are the wall times of the three stages of `olivia fit`, written
  to `<tag>_timing.yaml` during the fit. Runs made before this file existed have only `time_sample_s` (from the
  chain header) or nothing.
* `sampler_evaluations` is the number of posterior evaluations during sampling (walkers × steps for emcee,
  × temperatures for ptemcee, the number of likelihood calls for dynesty).
* `time_logprob_single_us` and `time_logprob_batch_us` are measured when the table is written: the time of one
  posterior evaluation with the scalar model, and per evaluation with the vectorized model in batches of 1000
  posterior samples. `batch_speedup` is their ratio. The `cpu_*`, `platform`, `python_version` and
  `numpy_version` columns record the machine that measured them. Use `--no-benchmark` to skip the timing.

## All columns

| column | unit | meaning |
|---|---|---|
| `system` |  | target name (target.name) |
| `companion` |  | companion number, by period (1 = innermost) |
| `designation` |  | system name plus the label from target.companion_names or --names (empty if not given) |
| `hip_id` |  | Hipparcos number |
| `gaia_dr4_id` |  | Gaia DR4 source_id |
| `fit_type` |  | RV+astrometry (the companion has an astrometric orbit) or RV-only |
| `astrometry_data` |  | astrometric data constraining this companion: DR4+HIP, DR4, HIP, or none (RV-only) |
| `astrometry_reason` |  | why the companion got (or did not get) an astrometric orbit |
| `n_companions` |  | number of companions in the fit |
| `n_astrometric_companions` |  | number of companions with an astrometric orbit |
| `nplanets_mode` |  | auto (number of companions chosen by OLIVIA) or fixed |
| `selection_bic` |  | auto mode: BIC of each tested number of companions, as N:BIC separated by semicolons |
| `selection_preferred` |  | auto mode: number of companions chosen |
| `interactions` |  | keplerian or nbody |
| `hgca_mode` |  | use of the HGCA: off, check (comparison only) or likelihood (added to the likelihood) |
| `inclination_prior` |  | prior on the inclination (priors.inclination) |
| `mass_prior` |  | prior on the companion mass (priors.mass_prior) |
| `ecc_max` |  | upper limit of the eccentricity prior |
| `mpri_prior_msun` | M_sun | mean of the Gaussian prior on the host mass |
| `mpri_prior_err_msun` | M_sun | standard deviation of the Gaussian prior on the host mass |
| `mpri_msun_med` | M_sun | host mass: posterior median |
| `mpri_msun_errp` | M_sun | host mass: 84th percentile minus median |
| `mpri_msun_errm` | M_sun | host mass: median minus 16th percentile |
| `mpri_msun_lo95` | M_sun | host mass: 2.5th percentile |
| `mpri_msun_hi95` | M_sun | host mass: 97.5th percentile |
| `mpri_msun_map` | M_sun | host mass: value at the maximum a posteriori (MAP) solution |
| `parallax_mas_med` | mas | parallax: posterior median (fixed value if the parallax is not fitted) |
| `parallax_mas_errp` | mas | parallax: 84th percentile minus median (fixed value if the parallax is not fitted) |
| `parallax_mas_errm` | mas | parallax: median minus 16th percentile (fixed value if the parallax is not fitted) |
| `distance_pc_med` | pc | distance (1000 / parallax): posterior median |
| `distance_pc_errp` | pc | distance (1000 / parallax): 84th percentile minus median |
| `distance_pc_errm` | pc | distance (1000 / parallax): median minus 16th percentile |
| `pmra_masyr_med` | mas/yr | proper motion in RA (barycentric, at the reference epoch): posterior median |
| `pmra_masyr_errp` | mas/yr | proper motion in RA (barycentric, at the reference epoch): 84th percentile minus median |
| `pmra_masyr_errm` | mas/yr | proper motion in RA (barycentric, at the reference epoch): median minus 16th percentile |
| `pmdec_masyr_med` | mas/yr | proper motion in Dec (barycentric, at the reference epoch): posterior median |
| `pmdec_masyr_errp` | mas/yr | proper motion in Dec (barycentric, at the reference epoch): 84th percentile minus median |
| `pmdec_masyr_errm` | mas/yr | proper motion in Dec (barycentric, at the reference epoch): median minus 16th percentile |
| `systemic_rv_kms` | km/s | systemic RV used for the perspective acceleration |
| `systemic_rv_source` |  | where the systemic RV came from |
| `rv_file` |  | RV data file |
| `rv_n_instruments` |  | number of RV instruments |
| `rv_instruments` |  | instrument names, separated by semicolons (in the order of the instrument index) |
| `rv_n_per_instrument` |  | number of RVs of each instrument, separated by semicolons |
| `rv_n_total` |  | total number of RVs |
| `rv_first_bjd` | BJD | epoch of the first RV |
| `rv_last_bjd` | BJD | epoch of the last RV |
| `rv_baseline_d` | d | combined RV baseline (last minus first epoch, all instruments) |
| `rv_baseline_yr` | yr | combined RV baseline |
| `rv_baseline_per_instrument_d` | d | baseline of each instrument, separated by semicolons |
| `rv_span_per_instrument_bjd` | BJD | first-last epoch of each instrument, separated by semicolons |
| `rv_median_err_per_instrument_ms` | m/s | median RV error of each instrument, separated by semicolons |
| `rv_jitter_mode` |  | per_instrument or shared |
| `rv_jitter_med_ms` | m/s | RV jitter: posterior median of each jitter term, separated by semicolons |
| `rv_jitter_errp_ms` | m/s | RV jitter: +1 sigma of each jitter term, separated by semicolons |
| `rv_jitter_errm_ms` | m/s | RV jitter: -1 sigma of each jitter term, separated by semicolons |
| `rv_offset_med_ms` | m/s | RV offset of each instrument: posterior median, separated by semicolons |
| `rv_offset_errp_ms` | m/s | RV offset of each instrument: +1 sigma, separated by semicolons |
| `rv_offset_errm_ms` | m/s | RV offset of each instrument: -1 sigma, separated by semicolons |
| `rv_rms_map_ms` | m/s | RMS of the RV residuals at the MAP solution, all instruments |
| `rv_rms_map_per_instrument_ms` | m/s | RMS of the RV residuals at the MAP solution, per instrument, separated by semicolons |
| `rv_trend` |  | RV trend model: none, linear or quadratic |
| `rv_dvdt_msyr_med` | m/s/yr | linear RV trend: posterior median |
| `rv_dvdt_msyr_errp` | m/s/yr | linear RV trend: 84th percentile minus median |
| `rv_dvdt_msyr_errm` | m/s/yr | linear RV trend: median minus 16th percentile |
| `rv_d2vdt2_msyr2_med` | m/s/yr^2 | quadratic RV trend: posterior median |
| `rv_d2vdt2_msyr2_errp` | m/s/yr^2 | quadratic RV trend: 84th percentile minus median |
| `rv_d2vdt2_msyr2_errm` | m/s/yr^2 | quadratic RV trend: median minus 16th percentile |
| `gaia_used` |  | whether Gaia DR4 epoch astrometry is in the likelihood |
| `gaia_n_epochs` |  | number of Gaia DR4 along-scan measurements |
| `gaia_baseline_yr` | yr | time span of the Gaia DR4 measurements |
| `gaia_median_sigma_mas` | mas | median along-scan error of Gaia DR4 used in the likelihood at the MAP (with error inflation, err_scale and any fitted jitter) |
| `gaia_err_scale` |  | error scale factor applied to Gaia DR4 (model.gaia.err_scale) |
| `gaia_jitter_mas_med` | mas | fitted Gaia DR4 astrometric jitter: posterior median |
| `gaia_jitter_mas_errp` | mas | fitted Gaia DR4 astrometric jitter: 84th percentile minus median |
| `gaia_jitter_mas_errm` | mas | fitted Gaia DR4 astrometric jitter: median minus 16th percentile |
| `hip_used` |  | whether Hipparcos epoch astrometry is in the likelihood |
| `hip_n_epochs` |  | number of Hipparcos along-scan measurements |
| `hip_baseline_yr` | yr | time span of the Hipparcos measurements |
| `hip_median_sigma_mas` | mas | median along-scan error of Hipparcos used in the likelihood at the MAP (with error inflation, err_scale and any fitted jitter) |
| `hip_err_scale` |  | error scale factor applied to Hipparcos (model.hip.err_scale) |
| `hip_jitter_mas_med` | mas | fitted Hipparcos astrometric jitter: posterior median |
| `hip_jitter_mas_errp` | mas | fitted Hipparcos astrometric jitter: 84th percentile minus median |
| `hip_jitter_mas_errm` | mas | fitted Hipparcos astrometric jitter: median minus 16th percentile |
| `mass_mjup_med` | M_Jup | true mass of the companion (RV+astrometry fits only): posterior median |
| `mass_mjup_errp` | M_Jup | true mass of the companion (RV+astrometry fits only): 84th percentile minus median |
| `mass_mjup_errm` | M_Jup | true mass of the companion (RV+astrometry fits only): median minus 16th percentile |
| `mass_mjup_lo95` | M_Jup | true mass of the companion (RV+astrometry fits only): 2.5th percentile |
| `mass_mjup_hi95` | M_Jup | true mass of the companion (RV+astrometry fits only): 97.5th percentile |
| `mass_mjup_map` | M_Jup | true mass of the companion (RV+astrometry fits only): value at the maximum a posteriori (MAP) solution |
| `mass_msun_med` | M_sun | true mass of the companion (RV+astrometry fits only): posterior median |
| `mass_msun_errp` | M_sun | true mass of the companion (RV+astrometry fits only): 84th percentile minus median |
| `mass_msun_errm` | M_sun | true mass of the companion (RV+astrometry fits only): median minus 16th percentile |
| `mass_msun_lo95` | M_sun | true mass of the companion (RV+astrometry fits only): 2.5th percentile |
| `mass_msun_hi95` | M_sun | true mass of the companion (RV+astrometry fits only): 97.5th percentile |
| `mass_msun_map` | M_sun | true mass of the companion (RV+astrometry fits only): value at the maximum a posteriori (MAP) solution |
| `msini_mjup_med` | M_Jup | minimum mass m sin i (for RV-only fits: the fitted mass parameter, which is m sin i): posterior median |
| `msini_mjup_errp` | M_Jup | minimum mass m sin i (for RV-only fits: the fitted mass parameter, which is m sin i): 84th percentile minus median |
| `msini_mjup_errm` | M_Jup | minimum mass m sin i (for RV-only fits: the fitted mass parameter, which is m sin i): median minus 16th percentile |
| `msini_mjup_lo95` | M_Jup | minimum mass m sin i (for RV-only fits: the fitted mass parameter, which is m sin i): 2.5th percentile |
| `msini_mjup_hi95` | M_Jup | minimum mass m sin i (for RV-only fits: the fitted mass parameter, which is m sin i): 97.5th percentile |
| `msini_mjup_map` | M_Jup | minimum mass m sin i (for RV-only fits: the fitted mass parameter, which is m sin i): value at the maximum a posteriori (MAP) solution |
| `a_au_med` | AU | semi-major axis of the relative orbit: posterior median |
| `a_au_errp` | AU | semi-major axis of the relative orbit: 84th percentile minus median |
| `a_au_errm` | AU | semi-major axis of the relative orbit: median minus 16th percentile |
| `a_au_lo95` | AU | semi-major axis of the relative orbit: 2.5th percentile |
| `a_au_hi95` | AU | semi-major axis of the relative orbit: 97.5th percentile |
| `a_au_map` | AU | semi-major axis of the relative orbit: value at the maximum a posteriori (MAP) solution |
| `period_d_med` | d | orbital period: posterior median |
| `period_d_errp` | d | orbital period: 84th percentile minus median |
| `period_d_errm` | d | orbital period: median minus 16th percentile |
| `period_d_lo95` | d | orbital period: 2.5th percentile |
| `period_d_hi95` | d | orbital period: 97.5th percentile |
| `period_d_map` | d | orbital period: value at the maximum a posteriori (MAP) solution |
| `period_yr_med` | yr | orbital period: posterior median |
| `period_yr_errp` | yr | orbital period: 84th percentile minus median |
| `period_yr_errm` | yr | orbital period: median minus 16th percentile |
| `period_yr_lo95` | yr | orbital period: 2.5th percentile |
| `period_yr_hi95` | yr | orbital period: 97.5th percentile |
| `period_yr_map` | yr | orbital period: value at the maximum a posteriori (MAP) solution |
| `ecc_med` |  | eccentricity: posterior median |
| `ecc_errp` |  | eccentricity: 84th percentile minus median |
| `ecc_errm` |  | eccentricity: median minus 16th percentile |
| `ecc_lo95` |  | eccentricity: 2.5th percentile |
| `ecc_hi95` |  | eccentricity: 97.5th percentile |
| `ecc_map` |  | eccentricity: value at the maximum a posteriori (MAP) solution |
| `omega_deg_med` | deg | argument of periastron of the stellar orbit: posterior median |
| `omega_deg_errp` | deg | argument of periastron of the stellar orbit: 84th percentile minus median |
| `omega_deg_errm` | deg | argument of periastron of the stellar orbit: median minus 16th percentile |
| `omega_deg_lo95` | deg | argument of periastron of the stellar orbit: 2.5th percentile |
| `omega_deg_hi95` | deg | argument of periastron of the stellar orbit: 97.5th percentile |
| `omega_deg_map` | deg | argument of periastron of the stellar orbit: value at the maximum a posteriori (MAP) solution |
| `inc_deg_med` | deg | orbital inclination (RV+astrometry fits only): posterior median |
| `inc_deg_errp` | deg | orbital inclination (RV+astrometry fits only): 84th percentile minus median |
| `inc_deg_errm` | deg | orbital inclination (RV+astrometry fits only): median minus 16th percentile |
| `inc_deg_lo95` | deg | orbital inclination (RV+astrometry fits only): 2.5th percentile |
| `inc_deg_hi95` | deg | orbital inclination (RV+astrometry fits only): 97.5th percentile |
| `inc_deg_map` | deg | orbital inclination (RV+astrometry fits only): value at the maximum a posteriori (MAP) solution |
| `Omega_nss_deg_med` | deg | longitude of the ascending node, Gaia NSS convention (RV+astrometry fits only): posterior median |
| `Omega_nss_deg_errp` | deg | longitude of the ascending node, Gaia NSS convention (RV+astrometry fits only): 84th percentile minus median |
| `Omega_nss_deg_errm` | deg | longitude of the ascending node, Gaia NSS convention (RV+astrometry fits only): median minus 16th percentile |
| `Omega_nss_deg_lo95` | deg | longitude of the ascending node, Gaia NSS convention (RV+astrometry fits only): 2.5th percentile |
| `Omega_nss_deg_hi95` | deg | longitude of the ascending node, Gaia NSS convention (RV+astrometry fits only): 97.5th percentile |
| `Omega_nss_deg_map` | deg | longitude of the ascending node, Gaia NSS convention (RV+astrometry fits only): value at the maximum a posteriori (MAP) solution |
| `mean_lon_2010_deg_med` | deg | mean longitude at J2010.0: posterior median |
| `mean_lon_2010_deg_errp` | deg | mean longitude at J2010.0: 84th percentile minus median |
| `mean_lon_2010_deg_errm` | deg | mean longitude at J2010.0: median minus 16th percentile |
| `mean_lon_2010_deg_lo95` | deg | mean longitude at J2010.0: 2.5th percentile |
| `mean_lon_2010_deg_hi95` | deg | mean longitude at J2010.0: 97.5th percentile |
| `mean_lon_2010_deg_map` | deg | mean longitude at J2010.0: value at the maximum a posteriori (MAP) solution |
| `tperi_jd_med` | JD | time of periastron passage: posterior median |
| `tperi_jd_errp` | JD | time of periastron passage: 84th percentile minus median |
| `tperi_jd_errm` | JD | time of periastron passage: median minus 16th percentile |
| `tperi_jd_lo95` | JD | time of periastron passage: 2.5th percentile |
| `tperi_jd_hi95` | JD | time of periastron passage: 97.5th percentile |
| `tperi_jd_map` | JD | time of periastron passage: value at the maximum a posteriori (MAP) solution |
| `K_ms_med` | m/s | RV semi-amplitude: posterior median |
| `K_ms_errp` | m/s | RV semi-amplitude: 84th percentile minus median |
| `K_ms_errm` | m/s | RV semi-amplitude: median minus 16th percentile |
| `K_ms_lo95` | m/s | RV semi-amplitude: 2.5th percentile |
| `K_ms_hi95` | m/s | RV semi-amplitude: 97.5th percentile |
| `K_ms_map` | m/s | RV semi-amplitude: value at the maximum a posteriori (MAP) solution |
| `mass_ratio_med` |  | companion mass over the mass inside its orbit (host plus inner companions); m sin i for RV-only fits: posterior median |
| `mass_ratio_errp` |  | companion mass over the mass inside its orbit (host plus inner companions); m sin i for RV-only fits: 84th percentile minus median |
| `mass_ratio_errm` |  | companion mass over the mass inside its orbit (host plus inner companions); m sin i for RV-only fits: median minus 16th percentile |
| `mass_ratio_lo95` |  | companion mass over the mass inside its orbit (host plus inner companions); m sin i for RV-only fits: 2.5th percentile |
| `mass_ratio_hi95` |  | companion mass over the mass inside its orbit (host plus inner companions); m sin i for RV-only fits: 97.5th percentile |
| `mass_ratio_map` |  | companion mass over the mass inside its orbit (host plus inner companions); m sin i for RV-only fits: value at the maximum a posteriori (MAP) solution |
| `alpha_mas_med` | mas | semi-major axis of the reflex orbit of the star on the sky (RV+astrometry fits only): posterior median |
| `alpha_mas_errp` | mas | semi-major axis of the reflex orbit of the star on the sky (RV+astrometry fits only): 84th percentile minus median |
| `alpha_mas_errm` | mas | semi-major axis of the reflex orbit of the star on the sky (RV+astrometry fits only): median minus 16th percentile |
| `alpha_mas_lo95` | mas | semi-major axis of the reflex orbit of the star on the sky (RV+astrometry fits only): 2.5th percentile |
| `alpha_mas_hi95` | mas | semi-major axis of the reflex orbit of the star on the sky (RV+astrometry fits only): 97.5th percentile |
| `alpha_mas_map` | mas | semi-major axis of the reflex orbit of the star on the sky (RV+astrometry fits only): value at the maximum a posteriori (MAP) solution |
| `mass_snr` |  | mass significance: median over the mean of the two 1 sigma errors (true mass, or m sin i for RV-only fits) |
| `K_snr` |  | RV semi-amplitude over the mean of its two 1 sigma errors |
| `astrometric_snr` |  | alpha (median) over the median Gaia DR4 along-scan error (RV+astrometry fits with DR4 only) |
| `hemisphere_tested` |  | whether this companion was the one used for the hemisphere comparison |
| `hemisphere_dlnp` |  | ln p of the best fit with i > 90 deg minus that with i < 90 deg (the tested companion only) |
| `hemisphere_preferred` |  | i<90 or i>90 (the tested companion only) |
| `period_ratio_next_med` |  | period of the next companion outward over this one: posterior median |
| `period_ratio_next_errp` |  | period of the next companion outward over this one: 84th percentile minus median |
| `period_ratio_next_errm` |  | period of the next companion outward over this one: median minus 16th percentile |
| `mutual_inc_next_deg_med` | deg | mutual inclination with the next astrometric companion outward: posterior median |
| `mutual_inc_next_deg_errp` | deg | mutual inclination with the next astrometric companion outward: 84th percentile minus median |
| `mutual_inc_next_deg_errm` | deg | mutual inclination with the next astrometric companion outward: median minus 16th percentile |
| `mutual_inc_next_deg_lo95` | deg | mutual inclination with the next astrometric companion outward: 2.5th percentile |
| `mutual_inc_next_deg_hi95` | deg | mutual inclination with the next astrometric companion outward: 97.5th percentile |
| `chi2_rv_map` |  | chi2 of the RV data at the MAP solution |
| `chi2_rv_med` |  | chi2 of the RV data: posterior median |
| `chi2_gaia_map` |  | chi2 of the Gaia DR4 data at the MAP solution |
| `chi2_gaia_med` |  | chi2 of the Gaia DR4 data: posterior median |
| `chi2_hip_map` |  | chi2 of the Hipparcos data at the MAP solution |
| `chi2_hip_med` |  | chi2 of the Hipparcos data: posterior median |
| `chi2_hgca_map` |  | chi2 of the HGCA data at the MAP solution |
| `chi2_hgca_med` |  | chi2 of the HGCA data: posterior median |
| `hgca_pvalue` |  | probability of a chi2 at least as large as chi2_hgca_med for 6 values (approximate: the HGCA shares data with Hipparcos and Gaia) |
| `lnp_map` |  | ln posterior at the MAP solution |
| `lnL_map` |  | ln likelihood at the MAP solution |
| `lnp_max_chain` |  | largest ln posterior in the chain |
| `n_data` |  | number of measurements in the likelihood (RVs + Gaia + Hipparcos, + 6 with hgca.mode: likelihood) |
| `n_sampled_params` |  | number of parameters explored by the sampler |
| `n_marginalized_params` |  | parameters marginalized analytically (RV offsets, 5 astrometric parameters) |
| `n_params_total` |  | n_sampled_params + n_marginalized_params |
| `bic_map` |  | BIC = -2 lnL_map + n_params_total ln n_data |
| `aic_map` |  | AIC = -2 lnL_map + 2 n_params_total |
| `linearization_error_uas` | uas | largest error of the linearized astrometric model at the MAP solution |
| `sampler` |  | emcee, ptemcee or dynesty |
| `nwalkers` |  | number of walkers |
| `nsteps` |  | number of steps per walker |
| `thin` |  | thinning factor of the stored chain |
| `ntemps` |  | number of temperatures (ptemcee) |
| `burn_frac` |  | fraction of the stored chain removed as burn-in |
| `n_posterior_samples` |  | number of posterior samples after burn-in |
| `acceptance` |  | mean acceptance fraction |
| `tau_max` | stored steps | largest integrated autocorrelation time among the sampled parameters |
| `tau_max_param` |  | parameter with the largest autocorrelation time |
| `n_over_tau_min` |  | chain length (stored steps after burn-in) over tau_max |
| `ess_min` |  | smallest effective sample size: walkers x stored steps / tau_max |
| `rhat_max` |  | largest split R-hat over walkers among the sampled parameters |
| `rhat_max_param` |  | parameter with the largest R-hat |
| `logz` |  | ln evidence (dynesty) |
| `logz_err` |  | uncertainty of ln evidence (dynesty) |
| `n_warnings` |  | number of diagnostic warnings of olivia summary |
| `warnings` |  | the warnings, separated by " | " |
| `time_select_s` | s | wall time of the choice of the number of companions |
| `time_map_s` | s | wall time of the starting points, MAP fit and hemisphere comparison |
| `time_sample_s` | s | wall time of the sampling |
| `time_total_s` | s | sum of the three wall times |
| `sampler_evaluations` |  | number of posterior evaluations during sampling |
| `sampler_evaluations_per_s` | 1/s | sampler_evaluations / time_sample_s |
| `time_logprob_single_us` | us | time of one posterior evaluation (scalar model), measured by olivia table |
| `time_logprob_batch_us` | us | time per posterior evaluation of the vectorized model in batches of 1000, measured by olivia table |
| `batch_speedup` |  | time_logprob_single_us / time_logprob_batch_us |
| `cpu_count` |  | number of CPU cores of the machine that ran olivia table |
| `cpu_model` |  | CPU model of that machine |
| `platform` |  | operating system of that machine |
| `python_version` |  | Python version |
| `numpy_version` |  | NumPy version |
| `olivia_version` |  | OLIVIA version that wrote the chain |
| `run_folder` |  | run folder |
| `date_fit` |  | start of the fit (run_info.yaml) |
