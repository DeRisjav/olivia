# Campaigns: many systems from one manifest

A campaign runs every fit of a paper from one file, `campaign.yaml`, in parallel and resumably, with a fixed folder
layout, and turns the chains into every table and number of the paper. Code: `src/olivia/campaign.py` (jobs,
running), `src/olivia/analysis.py` (tables). Write the manifest by hand, starting from the example below.

```bash
olivia campaign run     campaign.yaml --dry-run      # list the jobs
olivia campaign bench   campaign.yaml                # time per run, total wall time
PYTHONUNBUFFERED=1 nohup olivia campaign run campaign.yaml --workers 10 > campaign.log 2>&1 &
olivia campaign status  campaign.yaml
olivia campaign analyse campaign.yaml --workers 2    # tables (add --dr4-rv, --figures)
```

## The manifest

```yaml
campaign:
  root: runs                          # output root, relative to the manifest
  rv_pattern: rv/{slug}.dat           # RV file of a target if not given explicitly
  gaia_pattern: gaia/{gaia_dr4_id}.csv
  workers: 10
  seed: 1
  procedure: software                 # or 'paper'
  parallax_prior: false               # true: Gaussian prior from targets[].parallax_mas in every run
  figures: false                      # true: figures in every run folder (else: analyse --figures)

settings:                             # merged into every run's OLIVIA configuration (configuration.md)
  model: {hip: {use: false}, hgca: {mode: 'off'}}
  sampler: {kind: emcee, nwalkers: 64, nsteps: 30000, thin: 20, burn_frac: 0.5}

analysis:
  detection_dchi2: 25
  report_true_mass: 'sig_i_up < 20 and sig_i_lo < 20'     # when M_p (not only m sin i) is reported
  dof: 'n_al - 5 - 7 * n_companions'
  forced_astrometry: {min_N_over_tau: 50, max_plateau_drift: 1.0, max_sigma_i_deg: 20,
                      max_width_fraction_of_prior: 0.5}

targets:
  - host: HD 125612
    gaia_dr4_id: 6296703260330865536
    hip_id: 70123                     # optional: adds Hipparcos IAD + HGCA runs
    mpri: [1.19, 0.07]                # host-mass prior
    parallax_mas: [17.290, 0.028]     # DR3 value (used only for the parallax test / parallax_prior)
    G: null                           # Gaia G magnitude (only listed in the tables)
    planets:                          # starting guesses (configuration.md#planets)
      - {P_days: 4.155, K_ms: 6.8, e: 0.13, astrometry: false}
      - {P_days: 556.2, K_ms: 78.9, e: 0.44}
      - {P_days: 2822, K_ms: 99.1, e: 0.11}
    planet_names: [c, b, d]           # in the order of planets
    rv: rv/HD125612.dat               # optional (default: rv_pattern)
    rv_instruments: auto              # Inst-1, Inst-2, ... from the index column
    radial_velocity_kms: null
    settings: {sampler: {nsteps: 100000}}          # per-target overrides
    variants:                                       # alternative companion sets
      two_planet: {planets: [{P_days: 556.2, K_ms: 78.9, e: 0.44}, {P_days: 2822, K_ms: 99.1, e: 0.11}]}
    astrometry_forced: []             # RV-only companions that also get a run with an orbit, by name
    flat_parallax: true               # parallax-treatment test (dr3_prior run)
    rv_only: true                     # also an RV-only fit
    in_fits_table: true               # include in the results table

  - host: HD 111232                   # a target only needs its IDs, host mass and starting guesses
    gaia_dr4_id: 5855730584310531200
    hip_id: 62534
    mpri: [0.83, 0.03]
    planets:
      - {P_days: 1168.7, K_ms: 160.5, e: 0.21}
      - {P_days: 23912, K_ms: 145.6, e: 0.38}
    planet_names: [b, c]

simulations:
  - {host: HD 111232, run: Injection1, gaia_epochs: sims/HD111232_Injection1.csv, planets: [...],
     truth: {...}, kind: injection}
```

`load_manifest` merges the file with `CAMPAIGN_DEFAULTS` (and with `PAPER_PRESET` for `procedure: paper`) and
resolves relative paths against the manifest's folder. Every run's configuration is built by `target_config`:
package defaults < settings file < manifest `settings` < target `settings` < run-kind overrides.

## Jobs and folders (`procedure: software`)

`build_jobs_software` creates one `Job` per run; each runs the `olivia fit` pipeline (`fit._run_in`) in a fixed
folder:

| run kind | folder | when | data |
|---|---|---|---|
| `main` | `runs/<HOST>/` | always | Hipparcos IAD + HGCA (likelihood) + DR4 + RV if `hip_id`, else DR4 + RV |
| `dr4_rv` | `runs/<HOST>/dr4_rv/` | `hip_id` | DR4 + RV twin of main |
| `astrometry_forced` (+ `_dr4_rv`) | `.../astrometry_forced/` | `astrometry_forced` | listed companions forced to have an orbit |
| `<variant>` (+ `_dr4_rv`) | `.../<variant>/` | `variants` | alternative companion set |
| `dr3_prior` (+ `_dr4_rv`) | `.../dr3_prior/` | `flat_parallax` and `parallax_mas` | same fit with a Gaussian DR3 parallax prior |
| `flat_parallax` | `.../flat_parallax/` | `flat_parallax` with `campaign.parallax_prior: true` | the opposite test |
| `rv_only` | `.../rv_only/` | `rv_only` | RVs alone |
| `sim_<run>` | `runs/<HOST>/sim_<run>/` | `simulations` | the host's configuration on a simulated DR4 file (never falls back to real data) |

`<HOST>` is the host name without spaces (`campaign.slug`). DR4 + RV jobs are scheduled before Hipparcos jobs
(`uses_hip`).

**`procedure: paper`** (the manuscript's Sect. 3.2) uses dependent jobs per system/variant: `start/` (RV-only fit,
orientation scan, refinement per hemisphere), two ptemcee runs `run_lo/` and `run_hi/`, and `adopted.json` (the
adoption rule `ADOPTION_RULE_TEXT`). Functions: `job_start`, `job_mcmc`, `job_adopt`.

## Running

`campaign.run` starts a process pool (spawn context) with `--workers` processes and sets every BLAS/OpenMP thread
count to 1 first (otherwise N workers × N BLAS threads oversubscribe the CPU and everything slows down). Each job
(`job_fit`):

1. builds the configuration and writes `config.yaml`;
2. for Hipparcos runs, checks that the IAD and HGCA are found (fails early otherwise) and afterwards that they were
   actually used;
3. runs `fit._run_in`; if an identical configuration already has a complete chain (the job failed afterwards), it
   resumes with only the post-processing (`_can_resume`);
4. writes `run_info.json`, the posterior table, optional figures, and `DONE.json`. A failed job writes `FAILED.txt`
   with the traceback and does not stop the others.

Run the same command again to resume: jobs with `DONE.json` are skipped. To redo a job, delete its `DONE.json`.

## Outputs

Each run folder: `<tag>_chain.fits` (full chain), `<tag>_map.txt`, `<tag>_hemispheres.txt`, `config.yaml`,
`config_used.yaml`, `run_info.json`, `log.txt`, `<tag>_posterior.txt`, `DONE.json`.

`run_info.json` holds: sampler settings and seed, code and package versions, every input file with its SHA-256,
the data sets used (`data_sets`), `hip_id`, forced-astrometry companions, acceptance, χ² of the DR4 epochs without
an orbit (`chi2_al_null`), the MAP vector, and the reference astrometric solution `g_ref`.

`olivia campaign analyse` (`analysis.analyse`) applies the burn-in and writes to `<root>/analysis/` (or
`analysis_dr4_rv/` with `--dr4-rv`):

| file | content |
|---|---|
| `fits.csv`, `fits_table.tex` | every companion: Δχ², χ²s, dof, σ_i, sense of motion, whether M_p is reported, P, K, e, ω, Ω, i, T_p, M_0, a, a⋆, α, m sin i, M_p, q, fraction of samples with i > 90° (values as `median;+err;-err`) |
| `stars.csv`, `stars2_table.tex` | host mass, fitted parallax (median, +/−), DR3 parallax, G |
| `adoption.csv` | per run: adopted run, hemisphere Δln p, fraction i > 90°, max ln p |
| `convergence.csv`, `convergence_params.csv` | per run: τ (stored and in steps), worst parameter, N/τ, N_eff, acceptance, ln p plateau; τ per parameter |
| `variants.csv` | alternative companion sets: max ln L, k, n, BIC, AIC, Δχ², min N/τ |
| `forced_astrometry.csv` | RV-only companions refitted with an orbit, the criteria and the decision (M_p or m sin i + M95) |
| `hip_vs_dr4.csv` | Hipparcos + HGCA + DR4 + RV against DR4 + RV per companion |
| `parallax_prior_test.csv` / `flat_parallax.csv` | parallax-treatment test: shifts of M, i, a in σ |
| `rv_only.csv`, `simulations.csv` | RV-only fits; injection-recovery and null tests |
| `numbers.tex` | `\odr{<planet>}{<quantity>}` LaTeX macros for every value used in the text |
| `figures/<HOST>/` | with `--figures` (`--sky-only`: sky orbits only) |

Definitions used in the tables (Sect. 3.3 of the manuscript): medians and 16th/84th percentiles (circular for
angles); Δχ² on the DR4 epochs alone; dof from `analysis.dof`; M_p reported when `analysis.report_true_mass` holds.

## Typical problems

| symptom | cause / fix |
|---|---|
| nothing finishes, CPU at 100% everywhere | BLAS oversubscription in an old version; current versions set one thread per worker |
| `campaign.log` does not grow | output buffering: start with `PYTHONUNBUFFERED=1` |
| `FAILED.txt` in a run folder | read the traceback; fix; delete `FAILED.txt`; run again |
| "simulated DR4 epoch file not found" | put the simulated files where `simulations[].gaia_epochs` says |
| WSL "Terminated" during `analyse --figures` | out of memory: fewer `--workers` or `--sky-only` |
| low N/τ for one system | lengthen `targets[].settings.sampler.nsteps`, delete that run's `DONE.json`, run again |
