# Changelog

All notable changes. Versions follow [semantic versioning](https://semver.org): MAJOR for changes to results or
configurations, MINOR for new features, PATCH for fixes.

## Unreleased

* Removed `olivia campaign init` (it read the tables of one specific manuscript). Write `campaign.yaml` by hand from
  the example in [docs/campaigns.md](docs/campaigns.md).
* OLIVIA is released under the MIT License (`LICENSE`). The README install commands use HTTPS, so they work without an
  SSH key.
* Fixed the HGCA statistics: the HGCA comparison has 6 values (three proper motions in two coordinates), not 3. The
  warning of `olivia summary` now appears above chi2 = 22.46 (was 16.27) and `hgca_pvalue` uses 6 values. In the
  results table, `n_data` (and so the BIC) now counts the HGCA with `hgca.mode: likelihood`. Fits are unchanged.
* New results table for papers: `olivia summary` and the new `olivia table` write `<tag>_results.csv`, one row per
  companion with the same 242 columns for every run (RV+astrometry or RV-only, DR4+HIP or DR4 only). It holds the
  IDs, the data used, RV instruments with their number of points and baselines (read from the RV file), every
  orbital and derived parameter (median, ±1σ, 95% interval, MAP value), fit statistics (χ² per data set, BIC, AIC),
  sampler diagnostics (acceptance, autocorrelation time, effective sample size, R-hat), the wall time of each stage
  and likelihood benchmarks. `olivia table-columns` lists the columns; they are documented in
  [docs/results-table.md](docs/results-table.md). New key `target.companion_names` for planet letters.
* `olivia fit` writes `<tag>_timing.yaml` (wall time of the companion choice, the MAP fit and the sampling, and the
  number of posterior evaluations). The chain header now records the sampling time for every sampler.
* Removed all docstrings from the code (package, tests and tools) to keep it compact; `tests/test_docs.py` now
  checks that none come back. The API reference (`docs/api-reference.md`) is now an index of modules, classes and
  function signatures with a one-line summary per module. The help text of `olivia --help` is unchanged.
* Documentation rewritten: more detail, American English, and a new page of worked examples
  ([docs/examples.md](docs/examples.md)) with the configurations and figures of HD 111232 and HD 125612.
  Their configurations are in `examples/HD111232/` and `examples/HD125612/`.
* Corner plots use warm colors taken from the sky-orbit color map (`plot.sky_cmap`, default `magma`, restricted to
  `plot.sky_cmap_range`) instead of blue shades (`plotting.corner_colors`).
* Removed the thumbnail version of the sky-orbit figure (`<tag>_sky_orbit_thumb`, the `thumbnail` argument of
  `plotting.sky_orbit`), also from `olivia campaign analyse --figures --sky-only`.
* Removed files that are not part of the package: the manuscript scripts (`tools/paper/`), the stand-alone sky-orbit
  scripts (`tools/plot_sky_orbit.py`, `tools/plot_sky_orbit_orvara.py`), the synthetic-data generator and the old
  example folders and campaign manifests in `examples/`.
* Removed the pre-3.0 compatibility names: the `orvara_dr4` import alias and the `odr4` command. Use `olivia`.
  Settings files at the old location are still read.
* Long-period scan before the joint MAP (`fit.long_period_scan`): when the outermost astrometric companion's RV-only
  period exceeds half the RV baseline, the RVs are refitted on a grid of periods (T/2 to 10 T), the orientation is
  scanned at each, and the best grid points are added as MAP starts. Before, the joint fit stayed near the RV-only
  period, which the RVs barely constrain: HD 221420 converged to 6331 d with e = 0.52 and badly fitted RVs (HARPS03
  jitter 16.5 m/s), and in `nplanets: auto` a second companion was then needed to reach the real ~10,600 d orbit.
  On a synthetic HD 221420-like system the MAP now moves from 6,113 d to 10,345 d (truth 10,600 d).
* `nplanets: auto`, fair baseline: when an existing companion's period moves by more than 10%, the smaller model is
  refitted without each companion in turn (in parallel), not only without the one judged new. For HD 221420 the
  one-companion fit stuck at 6331 d; with two companions the real ~10,600 d orbit appeared and the other one became a
  spurious 2,900 d companion, which the old rule kept.
* Starting points: guesses outside the prior (e.g. e at the `ecc_max` bound, from a previous solution) are pulled
  to e = 0.9; if a start still has no finite posterior, a clear error is raised instead of
  `TypeError: 'NoneType' object is not subscriptable` (in `nplanets: auto` that fit is then skipped).
* `olivia summary` warns when the Gaia DR4 or Hipparcos chi2 is well above the number of measurements (per-transit
  errors underestimated, common for bright stars) and suggests `fit_jitter: true`.
* `nplanets: auto` is about 4-6x faster (synthetic GJ 676 A-like system with Gaia DR4 + Hipparcos + RVs: 214 s
  instead of about 1300 s on 2 cores), with the same result:
  * the candidates of one step are fitted in parallel (`model.auto_workers`, default: CPU cores - 1); if the parallel
    run fails for any reason (no `fork`, a killed worker, inside a campaign job) they are fitted one after the
    other, and a candidate whose fit fails is skipped instead of stopping the run;
  * candidates are fitted with a quick MAP pipeline: 3 RV-only starts, no hemisphere comparison, and no joint MAP
    from a scan start that is worse than the best by more than 100 in ln p (the final fit is unchanged);
  * one long-period candidate (2 x the RV baseline, `model.auto_long_periods: [2.0]`) instead of two, and none once
    a companion longer than half the baseline is in the model;
  * the smaller model is refitted from the new solution only when an existing companion's period moved by more
    than 10%, and that refit is reported only if it improves the BIC by more than 0.5.
* Clearer log lines in `nplanets: auto` (e.g. "N = 2, starting from long period (2 x RV baseline) at P = ... d:
  BIC = ...", "companion 2 kept" / "companion 3 rejected: dBIC = ... < 10").
* `nplanets: auto` is more robust against spurious companions and finds companions longer than the RV baseline:
  * long-period candidates at 1.5 and 4 x the RV baseline are fitted at every step alongside the periodogram peak
    (`model.auto_long_periods`); before, HD 30177 got a spurious 995 d, e = 0.74 companion because the periodogram
    could not see the outer companion;
  * night jackknife (`model.auto_jackknife`): the BIC gain must survive removing the night that contributes most;
    this rejects the 3.77 d, e = 0.82 "planet" of HD 221420, which fitted the scatter of one night of 10 exposures;
  * fair baseline: the smaller model is refitted from the new solution with each companion removed, so a better
    period for an existing companion is not credited to the new one (the 1975 d companion of HD 221420);
  * `model.auto_max_fap` now defaults to 0.01 and gates periodogram peaks shorter than half the RV baseline.
* `olivia summary` appends diagnostic warnings (new module `diagnostics`): failing HGCA check, RV jitter much larger
  than an instrument's errors, low acceptance or short chains, weak highly eccentric companions, poorly constrained
  periods.
* MAP search: periods stay within [P/2, 2P] of the guesses (`model.start_period_window`); previously the RV-only
  optimizer could jump to a far-away period (HD 165155 b went to 4.5 d).
* RV-only starting points: 20,000 random phases/eccentricities screened with the vectorized likelihood, the best 6
  optimized (was 24 random starts optimized one by one): ~2x faster and a better optimum; one progress line per start.
* emcee progress every 5% with the estimated time remaining.
* Sky-orbit figure: posterior draws colored with `magma` (`plot.sky_cmap`, `plot.sky_cmap_range`) and DR4 epochs in
  teal (`plot.sky_gaia_color`); the stand-alone orvara tool too.
* `nplanets: auto`: when a `planets:` guess is available, both the guess and the strongest residual-periodogram
  peak are fitted and the lower BIC wins (a leftover or wrong guess no longer blocks a real signal).
* Period window: for guesses longer than the RV baseline T the lower limit extends down to T/2, and there is no
  upper limit once 2P exceeds T/2. Before, a long-period companion found from a periodogram peak at half its period
  was capped at twice that peak; the badly fitted one-companion model then made a spurious extra companion look
  significant in `nplanets: auto` (seen for GJ 317).
* Configuration files: tabs between values and comments are accepted; tab indentation and other YAML errors
  give a short message with the line number instead of a traceback.
* `olivia check` works with `nplanets: auto` (and with fewer guesses than `nplanets`): it checks the data and
  leaves the choice of companions to `olivia fit`.
* Joint MAP stage prints a line per optimization pass.
* Runs on Python 3.10 again (two lines used Python 3.12 syntax; this made the GitHub tests fail); `requires-python >= 3.10`.
* HGCA in check mode is skipped with a warning (instead of an error) when the Hipparcos IAD is missing.

## 3.0.0 (2026-12-20)

Renamed from `orvara_dr4` to **OLIVIA** (Orbital Likelihood Inference with Velocities and Intermediate Astrometry)
and moved to a git repository installable with pip. No change to the model or to results.

* Package `olivia`, command `olivia` (`odr4` kept as an alias); `import orvara_dr4` still works (alias of `olivia`).
* Settings in `~/.config/olivia/settings.yaml` (falls back to `~/.config/orvara_dr4/settings.yaml`); environment
  variables `OLIVIA_SETTINGS`, `OLIVIA_CACHE` (old `ORVARA_DR4_*` names still read).
* Chain header key `OLIVIAV` (version that wrote the chain).
* `olivia --version`.
* `olivia check config.yaml` before the first run: a data check (downloads the DR4 epochs if needed, lists the
  data found, fits nothing).
* `target.hip_id: null` is looked up in the HGCA from the Gaia source_id.
* `examples/HD165155/`: a complete, commented configuration with its RV file.
* src layout, `pyproject.toml` with extras `fetch`, `nbody`, `ptemcee`, `dynesty`, `test`, `all`.
* Full documentation in `docs/` (installation, configuration, data formats, model, pipeline, campaigns, figures,
  architecture, developer guide, git workflow, troubleshooting) and a generated API reference, checked by the tests.
* Continuous integration with GitHub Actions.
* Stand-alone tools moved to `tools/` (sky-orbit figures from OLIVIA or orvara chains, paper scripts).

## 2.3.0

* Campaign: `dr3_prior` variant (Gaussian DR3 parallax prior) and `--variant` filter; resume of interrupted fits
  from the chain (reference solution read from the `GREF` header).
* Free DR4 astrometric jitter supported in the χ² refits (fixes `'JointModel' object has no attribute '_sig'`).
* Analysis: parallel (`--workers`), fitted-parallax posterior (`stars.csv`), parallax-prior comparison table,
  `--sky-only` figures; sky-orbit thumbnails for the appendix.

## 2.x

* Campaign runner (software and paper procedures, job kinds, `DONE.json`, spawn pool with single-threaded BLAS).
* Vectorized emcee (DEMove/DESnooker) through `BatchEvaluator`; ptemcee via `BatchPool`; dynesty.
* N-body model (REBOUND, Jacobi elements); automatic number of companions; online Gaia DR4 download; settings file.
* Octofitter-style figures in Title Case.
