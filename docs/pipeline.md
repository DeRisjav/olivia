# The fitting pipeline (`olivia fit`)

`olivia fit config.yaml` calls `fit.run()`, which creates the run folder and calls `fit._run_in()`. This page
follows `_run_in` from top to bottom. Function names refer to `src/olivia/fit.py` unless noted.

```
fit.run
 ├─ config.load                      defaults < settings file < config.yaml
 ├─ paths.new_run_dir                out/<YYYY-MM-DD_HHMMSS>_<label>/, out/LATEST
 └─ _run_in
     ├─ choose_companions            nplanets: auto -> select.select_nplanets (BIC)
     ├─ build_model                  load_data (io.*) -> model.JointModel
     ├─ map_pipeline                 starting points and MAP
     │   ├─ theta_from_guesses / theta_from_start_file
     │   ├─ rv_only_start            RV-only multistart MAP (24 starts)
     │   ├─ inclination_scan         (i, Omega) grid per hemisphere of the strongest companion
     │   ├─ find_map                 optimise + relinearise, per start
     │   └─ hemisphere_comparison    best fit in each hemisphere, Delta ln p
     ├─ write MAP, config_used.yaml, hemispheres.txt
     └─ run_emcee | run_ptemcee | run_dynesty  ->  save_chain
```

`--stage map` stops after the MAP; `--stage mcmc` reloads `config_used.yaml` and the MAP of an existing run,
relinearizes at the MAP and samples. The campaign code uses the same `_run_in` (and a `post` stage that only
redoes the post-processing when a finished chain exists).

## 1. Loading data and building the model

`build_model(cfg, base)` → `load_data` resolves the input files (`paths.resolve_inputs`: explicit `data:` entries,
then the folders of the settings file; a missing DR4 file is fetched), reads them (`io.read_rv`,
`read_gaia_dr4_csv`, `read_hip2_iad`, `read_hgca`) and constructs `JointModel(cfg, rv, gaia, hip, hgca_row)`.
The constructor:

1. sets up the sky frame (comparison point of the DR4 file, reference epoch, systemic RV);
2. decides which companions get an astrometric orbit (`_decide_astrometry`, [model.md §8](model.md#8-which-companions-get-an-astrometric-orbit-jointmodel_decide_astrometry));
3. builds the parameter list, bounds and priors (`_build_params`);
4. fits an initial reference solution $\mathbf g_\mathrm{ref}$ to the DR4 epochs with the exact model
   (`_initial_g`) and linearizes around it (`_setup_astrometry`);
5. prepares the RV terms (trend reference epoch, secular acceleration).

The log prints the systemic RV used and its source, the sampled parameters, and for each companion whether it is
astrometric or RV-only and why.

<a id="choosing-the-number-of-companions"></a>

## 2. Choosing the number of companions

`choose_companions`: with an integer `nplanets` and enough guesses (or a start file), nothing is done. Otherwise
`select.select_nplanets` runs a forward selection: starting from no companion, the next companion is proposed by
the generalized Lomb–Scargle periodogram of the RV residuals of the current joint MAP (`select.gls`, one offset
per instrument), by a long-period candidate starting at `model.auto_long_periods` × the RV baseline T (default 2;
with a free offset per instrument a periodogram cannot see signals longer than the baseline; not tried once a
companion longer than T/2 is in the model) and, while any remain,
by the next literature guess (in order of decreasing K). Periodogram peaks shorter than T/2 are only tried if their
false-alarm probability is below `model.auto_max_fap` (0.01). The candidates of one step are fitted in parallel
(`model.auto_workers`; if the parallel run fails, they are fitted one after the other) with the quick `map_pipeline`
(3 RV-only starts, no hemisphere comparison, scan starts worse than the best by more than 100 in ln p skipped), and
the one with the lowest BIC is taken. The companion is kept if the BIC drops by more than `model.auto_min_dbic` (10)
against a fair baseline (when an existing companion's period moved by more than 10%, the smaller model is also
refitted from the new solution without each companion in turn, so improvements of the existing companions are not
credited to the new one), and still does
so after removing the night with the largest RV log-likelihood gain (`model.auto_jackknife`; nights are RVs closer
than 0.3 d). The jackknife rejects eccentric Keplerians that fit the scatter of one densely sampled night. The table is written to `<tag>_nplanets.txt`. BIC from MAP fits is a pragmatic
criterion; for publication compare competing models with evidences (`sampler.kind: dynesty`).

## 3. Starting points and MAP: `map_pipeline`

1. **Initial vector.** `theta_from_start_file` (orvara start file) or `theta_from_guesses` (`planets:` entries;
   $\omega$ defaults to 90°, $M_0$ to 0, orientation to $i = 90°$, $\Omega = 0$).
2. **RV-only multistart** (`rv_only_start`, if there are RVs). A copy of the model without astrometry is maximized
   from 24 starts (the first from the guesses, the others with random $\omega$ and phase, same $e$); the best
   periods are logged. Inclinations are then set to 90°.
3. **Inclination/node scan** (`inclination_scan`, if any companion is astrometric). With $P, K, e, \omega, \lambda$
   fixed, $(i, \Omega)$ of each astrometric companion is scanned on a grid ($i$ = 5–85° and 95–175° in 5° steps,
   $\Omega$ = 0–350° in 10° steps) using the full posterior (masses rescale with $\sin i$ automatically, because
   $K$ is the sampled parameter). Companions are processed in order of decreasing expected signature
   ($m\,a$), the strongest restricted to one hemisphere at a time, the others over both; two rounds. Result: the
   best grid point for each hemisphere of the strongest companion.
4. **Long-period scan** (`long_period_scan`, if the outermost astrometric companion's RV-only period exceeds half the
   RV baseline T). The RVs barely constrain such a period, because an instrument offset absorbs the curvature, so
   the RV-only period is close to arbitrary, and the joint optimizer cannot reach the period the astrometry needs.
   For a log grid of periods from T/2 to 10 T (7 periods, 5 in the quick pipeline of `nplanets: auto`) plus the
   RV-only value, the RVs are refitted with the period held within 3%, the orientation is scanned, and the best
   (two, or one in the quick pipeline) grid points are added as starts of the MAP. On a synthetic HD 221420-like
   system (true P = 10,600 d) the MAP moved from 6,113 d to 10,345 d and ln p improved by 117.
5. **MAP** (`find_map`). From each scan result: optimize (`optimize`: Powell followed by Nelder–Mead, in a space where every
   log-flat parameter is replaced by its logarithm, `to_u`/`from_u`), relinearize the astrometric model at the result, optimize again. The best is
   relinearized once more and polished; the log prints the MAP ln p and the linearization error.

N-body models first fit a Keplerian model with the same parameter layout (`keplerian_twin`) through this pipeline,
then optimize the N-body likelihood from there and from coplanar starts (`nbody_map`); both MAPs and their
comparison are saved.

<a id="hemisphere-comparison"></a>

## 4. Hemisphere comparison

`hemisphere_comparison` takes the strongest astrometric companion and finds the best fit with its inclination
restricted to $i<90°$ and to $i>90°$ (`JointModel.restrict_inclination` on a copy of the model; the global MAP
fills the hemisphere it lies in; the other is optimized from that hemisphere's best scan point). It writes
`<tag>_hemispheres.txt` with ln p, i, Ω_NSS and M_sec for each and
$\Delta\ln p = \ln p_{i>90} - \ln p_{i<90}$. Sampling is **not** restricted: walkers start around the global MAP
and may cross 90° if the posterior allows; the fraction of samples with $i > 90°$ should be consistent with the
sign of $\Delta\ln p$ (checked by the campaign analysis). To sample one hemisphere on purpose, set
`model.inclination_range_deg` (or `planets[k].inc_range_deg`) and fit again with a different `--label`.

## 5. Sampling

**Walker initialization** (`init_walkers`): a numerical Hessian of ln p at the MAP (`hessian_cov`, in the
transformed space) gives a covariance; walkers are drawn from a Gaussian with 0.5 × that width and accepted only
where the posterior is finite.

**emcee** (default; `run_emcee`): `emcee.EnsembleSampler` with differential-evolution moves
(80% `DEMove`, 20% `DESnookerMove`). If the model is supported by `batch.BatchEvaluator` (Keplerian model, fixed
astrometric errors, optional parallax prior, HGCA in check or likelihood mode), all walkers of a step are evaluated
in **one vectorized call** (`_run_emcee_vectorized`): identical posterior to ~10⁻⁷ in ln p, about 10× faster. The
blobs are then computed afterwards for the stored samples only. Otherwise the per-walker path is used (optionally
with `sampler.nthreads` processes).

**ptemcee** (`run_ptemcee`): parallel tempering (`ntemps`, `tmax`); all temperatures × walkers of a step are
evaluated in one vectorized call through `batch.BatchPool`. A NumPy-2 compatibility shim is applied.

**dynesty** (`run_dynesty`): nested sampling; returns equally weighted samples and the evidence ln Z.

The chain (all walkers, every `thin`-th step, **no burn-in removed**), ln p and the blobs are written by
`save_chain` ([format](data-formats.md#the-chain-file-_chainfits)).

## Convergence

The single-fit commands do not judge convergence; the campaign analysis does (`analysis.convergence`): the
integrated autocorrelation time τ of each parameter (Sokal window, c = 5, walker-averaged autocorrelation; for
$\Omega$ and $\lambda$ the larger of the values for their sine and cosine), the number of post-burn steps per τ
(N/τ, aim for ≥ 50), the effective sample size N_eff, the acceptance fraction, and the drift of the median ln p over
five blocks of the post-burn chain. Long periods that exceed the RV baseline are usually the slowest parameters;
lengthen `sampler.nsteps` for those systems.

## Where to change what

| to change ... | edit |
|---|---|
| the grid of the inclination scan | `inclination_scan` (`incs`, `ascs`) |
| the number of RV-only starts | `map_pipeline(..., nstart=24)` |
| the optimizer | `optimize`, `to_u`/`from_u` |
| the walker initialization | `init_walkers`, `hessian_cov` |
| emcee moves | `run_emcee` **and** `_run_emcee_vectorized` |
| what is written after the MAP | `_run_in` |
