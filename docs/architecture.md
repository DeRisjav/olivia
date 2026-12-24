# Architecture

This page explains how the code is organized: what each module is responsible for, how they depend on each other,
how data flow through a fit, and the conventions that every module relies on. Read [model.md](model.md) first for
the equations.

## Repository layout

```
olivia/
├── src/olivia/            the package (everything that `pip install` installs)
├── tests/                 pytest suite (synthetic systems, cross-checks with orvara, batch = scalar, ...)
├── examples/              the commented configuration template and the example configurations of docs/examples.md
├── tools/                 gen_api_docs.py: regenerates docs/api-reference.md (not installed)
├── docs/                  this documentation (GitHub renders the Markdown, including the equations)
├── .github/workflows/     continuous integration: the tests run on every push and pull request
├── pyproject.toml         package metadata, dependencies, extras, command-line entry points
├── README.md, CHANGELOG.md, CONTRIBUTING.md
```

The package uses the "src layout": the importable package lives in `src/olivia/`, so tests always run against the
installed package and not against stray files in the working folder.

## Modules

Listed bottom-up: a module only imports modules above it in this table (except the lazy imports noted).

| layer | module | responsibility | main objects |
|---|---|---|---|
| foundations | `constants.py` | physical constants (IAU), reference epochs, JD ↔ Julian year | `MAS2RAD`, `A_V`, `JD_DR4`, `JD_ORVARA_REF`, `MSUN_MJUP` |
| | `config.py` | defaults, loading (3 layers), typo checks, writing YAML | `DEFAULTS`, `load`, `merge`, `check`, `dump` |
| | `paths.py` | settings file, Windows↔WSL paths, locating input files, run folders | `load_settings`, `resolve_inputs`, `new_run_dir`, `find_run_dir` |
| data | `io.py` | readers for DR4 epochs, Hipparcos IAD (incl. corruption repair), RVs, HGCA | `read_gaia_dr4_csv`, `read_hip2_iad`, `read_rv`, `RVData`, `read_hgca` |
| | `fetch.py` | Gaia archive download / VOTable conversion, Hipparcos zip extraction | `fetch_gaia_dr4_epochs`, `epochs_from_xml`, `hip2_iad` |
| physics | `kepler.py` | Kepler's equation | `solve_kepler` |
| | `orbit.py` | Keplerian reflex motion with orvara conventions | `PlanetSet`, `elements_from_rv` |
| | `astrometry.py` | rigorous sky path, abscissae, linearization, exact 5-parameter fits | `SkyFrame`, `ALSet`, `FrameRotation`, `al_exact`, `linearize`, `fit_exact` |
| | `hgca.py` | HGCA proper motions predicted from the global sky path | `HGCAModel` |
| | `nbody.py` | interacting reflex motion with REBOUND | `NBody` |
| likelihood | `model.py` | the joint posterior: parameters, priors, likelihood, blobs | `JointModel` |
| | `batch.py` | the same posterior vectorized over many parameter vectors | `BatchEvaluator`, `BatchPool` |
| inference | `fit.py` | data loading, starting points, MAP, samplers, chain I/O, the `olivia fit` pipeline | `build_model`, `map_pipeline`, `run_emcee`, `save_chain`, `load_chain`, `run`, `_run_in` |
| | `select.py` | number of companions (periodogram + BIC) | `select_nplanets`, `gls` |
| results | `results.py` | derived quantities and posterior table of a single fit | `derived`, `table` |
| | `plotting.py` | all figures | `all_figures`, `sky_orbit`, `rv_timeseries`, `corner_plots` |
| | `dynamics.py` | resonances and MEGNO stability of a posterior | `run`, `analyse` |
| | `simulate.py` | synthetic data in the real file formats | `make_system` |
| campaigns | `campaign.py` | many runs from one manifest: jobs, folders, parallel execution, resume | `load_manifest`, `build_jobs_software`, `job_fit`, `run` |
| | `analysis.py` | every table and number of a paper from the campaign folders | `analyse`, `Run`, `convergence`, `delta_chi2` |
| interface | `cli.py` | the `olivia` command | `main`, `cmd_*` |

Lazy imports (inside functions, to keep start-up fast and optional dependencies optional): `paths` imports `fetch`
only when a file must be downloaded; `model` imports `nbody` (REBOUND) only for N-body models; `fit` imports
`emcee`/`ptemcee`/`dynesty` only in the sampler that needs it; `cli` imports each subsystem inside its command.

```mermaid
graph TD
  cli --> fit & campaign & analysis & plotting & results & dynamics & fetch
  campaign --> fit & plotting & results & batch & paths
  analysis --> campaign & fit & batch & plotting
  fit --> model & io & select & batch & paths & config
  select --> model
  model --> astrometry & orbit & hgca & nbody
  batch --> constants
  hgca --> astrometry & io
  io --> astrometry
  orbit --> kepler
  plotting --> fit & results & orbit & astrometry
  results --> orbit
  dynamics --> nbody & results & plotting
  config --> paths
  paths -.lazy.-> fetch
```

## Data flow of one fit

```
config.yaml ──config.load──> cfg (dict) ──paths.resolve_inputs──> absolute data paths
                                  │
             io.read_* ──> RVData, ALSet (Gaia), ALSet (Hipparcos), HGCA row
                                  │
                      model.JointModel(cfg, rv, gaia, hip, row)
                                  │   ├─ sky frame, which companions are astrometric, parameter list/bounds/priors
                                  │   ├─ g_ref (exact 5-parameter fit) -> linearised design (a_m0, a_J, a_cx, a_cy)
                                  │   └─ RV terms (trend epoch, secular acceleration)
                                  │
     fit.map_pipeline ──> θ_MAP (and model.g_ref moved to the MAP by relinearize)
                                  │
     fit.run_emcee ──> chain (walkers × steps × ndim), lnp, blobs ──fit.save_chain──> *_chain.fits
                                  │
     results.table / plotting.all_figures / analysis.*  (read the chain + rebuild the model)
```

## The central object: `JointModel`

Everything that evaluates the posterior goes through a `JointModel` instance. Its important attributes:

| attribute | meaning |
|---|---|
| `cfg` | the full configuration dictionary |
| `N` | number of companions |
| `names`, `idx`, `ndim` | sampled parameter names in order, name → index, number of parameters |
| `spec` | per parameter: name, bounds, prior kind (`logflat`, `uniform`, `sin`, `gauss`) |
| `lo`, `hi` | bounds (arrays) |
| `pidx[k]` | indices of companion k's parameters in θ |
| `astro[k]`, `astro_reason[k]` | does companion k have an astrometric orbit, and why |
| `own_geom`, `geom_src` | (N-body) which companions have their own orientation / whose they share |
| `rv` | `RVData` or `None` |
| `sets` | list of `ALSet` (Gaia first, then Hipparcos), each with `.key` = `gaia`/`hip` |
| `has_ast` | any astrometry |
| `sky` | `SkyFrame` (comparison point, t_ref, v_r) |
| `g_ref` | reference 5-parameter solution of the linearization |
| `a_w, a_m0, a_J, a_cx, a_cy, a_temit, a_sig0, a_set` | concatenated abscissae, model at g_ref, Jacobian, orbit sensitivities, emission times, errors, set index |
| `plx_ref` | parallax used to project the orbit (fixed during sampling) |
| `plx_prior` | `(value, sigma)` of a Gaussian parallax prior, or `None` |
| `_fixed_sig`, `_cho`, `_logdetN`, `_A`, `_sig` | cached normal-equation factorization (fixed errors only) |
| `hgca`, `hgca_mode` | `HGCAModel` and `off`/`check`/`likelihood` |
| `sa_term`, `sa_rate` | secular-acceleration term per RV and its rate |
| `j0`, `njit_rv` | index of the first RV jitter and their number |
| `lam_ref_jd`, `t_trend` | epochs of the sampled mean longitude and of the RV trend |

Methods you will use: `log_prob(θ)`, `log_prior(θ)`, `log_like(θ, blobs=False)`, `__call__(θ)` (→ ln p and blobs),
`planets(θ)` (→ `PlanetSet`), `orvara(θ)`, `theta_from_orvara(...)`, `blob_names()`, `relinearize(θ)`,
`linearization_error(θ)`, `chi2_set_refit(key, θ)`, `restrict_inclination(k, lo, hi)`.

**State that must stay consistent.** The linearized design (`a_m0`, `a_J`, `a_cx`, `a_cy`, `plx_ref`, the
Cholesky factor) depends on `g_ref`, and the secular acceleration depends on it too. Whenever `g_ref` changes, call
`_setup_astrometry()` and `_setup_rv()` (that is what `relinearize` does). A `BatchEvaluator` copies some of this
state when it is constructed, so construct it **after** the last relinearization. A chain is only valid together
with the `g_ref` it was sampled with, which is why `save_chain` writes it to the header (`GREF`) and campaign runs to
`run_info.json`.

## Conventions every module relies on

* **Parameter order** (`_build_params`): `mpri`; per companion (by period) `P, K, esino, ecoso, [inc, asc], lam`;
  RV jitter(s); RV trend; astrometric jitters. Code that builds θ by hand must use `model.idx`/`model.pidx`, never
  fixed positions.
* **Companion order**: by period, enforced in the prior. Companion index 0 is the innermost. Planet letters (b, c,
  ...) are assigned in this order by the campaign (`campaign._planet_names`, or `planet_names` in the manifest; `analysis.LETTERS` otherwise).
* **Blob order** (`blob_names`): five astrometric parameters, χ² per astrometric set, RV offsets, χ²_RV, then the
  HGCA quantities. `log_like(blobs=True)`, `batch.BatchEvaluator.blobs` and every reader index blobs by name.
* **Units**: M_sun, AU, days, radians internally; mas and mas/yr for astrometry; m/s for RVs; JD for epochs.
* **Angles**: ω is the companion's argument of periastron internally (orvara), reported as the star's; Ω internal is
  orvara's, reported as Ω_NSS = Ω + 180°; `asc` and `lam` may lie outside [0, 2π) in the chain (wrap them for
  reporting).
* **Signs**: RV offsets follow data = model + offset; star offsets are the negative of the companion's, scaled by
  the reflex fraction.
* **No burn-in at write time**: chains are saved in full; every reader removes `burn_frac` itself.
* **Run folders are never overwritten** by `olivia fit`; campaign folders are fixed and guarded by `DONE.json`.

## Two implementations of the posterior

`model.JointModel` evaluates one θ at a time; it is the readable reference implementation and supports
everything. `batch.BatchEvaluator` evaluates a whole batch (B × ndim) with NumPy broadcasting for the supported
cases (Keplerian, fixed astrometric errors, any parallax prior, HGCA in check or likelihood mode); emcee and
ptemcee use it automatically (`sampler.vectorize: true`). The two must agree: `tests/test_batch.py` checks ln L
to < 10⁻⁵ and the blobs to 10⁻⁶. **Any change to the likelihood, priors or blobs must be made in both files**, or
the vectorized sampler silently samples a different posterior. See
[developer-guide.md](developer-guide.md#changing-the-likelihood).

## Processes and performance

* One likelihood call costs ~0.1 ms (Keplerian, a few hundred data points); the vectorized path brings the cost per
  state to a few µs, so emcee with 64 walkers × 30,000 steps takes minutes per system.
* Campaigns run each job in its own process (spawn) with BLAS/OpenMP limited to one thread per process.
* N-body likelihoods cost ~3 ms per call and are not vectorized.
* Memory: the figure set of one system (corner plots) can need ~1 GB.
