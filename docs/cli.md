# Command-line reference

Everything is available through one command, `olivia`. `olivia <command>
--help` prints the options of a command; this page explains what each command does and which code it calls. The
command line is defined in [`src/olivia/cli.py`](../src/olivia/cli.py): `main()` builds the parser and each
command is a small `cmd_<name>` function that calls into the package.

| command | purpose | code |
|---|---|---|
| `olivia settings` | store the data folders of this machine | `paths.write_settings` |
| `olivia fetch` | download Gaia DR4 epoch astrometry / extract Hipparcos IAD | `fetch.py` |
| `olivia init` | write a complete `config.yaml` for a target | `cli.cmd_init` |
| `olivia fit` | run a fit in a new run folder | `fit.run` |
| `olivia runs` | list the run folders of a config | `paths.list_runs` |
| `olivia summary` | posterior table, warnings and results CSV | `results.table`, `tables.system_rows` |
| `olivia table` | results CSV only: one row per companion, fixed columns | `tables.system_rows` |
| `olivia table-columns` | list the columns of the results CSV | `tables.COLUMNS` |
| `olivia plot` | figures | `plotting.all_figures` |
| `olivia check` | data check before a run; reference solution and linearization error after | `cli.cmd_check` |
| `olivia dynamics` | resonant angles and MEGNO stability of the posterior | `dynamics.run` |
| `olivia compare` | ln L and BIC of several runs | `cli.cmd_compare` |
| `olivia campaign` | many systems from one manifest | `campaign.py`, `analysis.py` |

`olivia --version` prints the installed version.

## `olivia settings`

```bash
olivia settings [--hip-iad-dir DIR] [--gaia-epochs-dir DIR] [--hgca FILE] [--rv-dir DIR]
```

Writes (or updates) `~/.config/olivia/settings.yaml` ([configuration.md](configuration.md#settings-file)). Windows
paths are accepted and translated.

## `olivia fetch`

```bash
olivia fetch --gaia-dr4-id ID [ID ...] [--outdir DIR] [--retrieval-type EPOCH_ASTROMETRY|EPOCH_ASTROMETRY_BRIGHT]
olivia fetch --gaia-xml FILE.xml [--outdir DIR]
olivia fetch --hip HIP --hip-zip ResRec_JavaTool_2014.zip [--outdir DIR]
olivia fetch --hip HIP --download-hip-zip
```

Gaia: queries the Gaia archive (needs the `fetch` extra), combines the CCD measurements per transit and writes
`gaia_dr4_epochs_<id>.csv` ([format](data-formats.md#gaia-dr4-epoch-astrometry)). `--gaia-xml` converts a DataLink
file that you downloaded yourself. Hipparcos: reads one star's IAD file out of the ESA archive without unpacking it.

## `olivia init`

```bash
olivia init --name NAME --rv RVFILE (--gaia-epochs CSV | --gaia-dr4-id ID) [--hip HIP] [--hip-iad FILE]
            [--hgca FILE] [--instruments A,B,C] [--mpri M [SIGMA]] [--vr KM_S]
            [--nplanets N] [--planet P_days,K_ms[,e[,rv|ast]]] ... [--prange F]
            [--rv-trend none|linear|quadratic] [--hip-zip ZIP | --download-hip-zip] [--data-dir DIR] [-o config.yaml]
```

Reads the data and prints a quick 5-parameter solution of the DR4 epochs, the Hipparcos solution type and error
inflation, the systemic RV taken from the HGCA, the expected perspective-acceleration shift between Hipparcos and
DR4, and the secular acceleration of the RVs. Writes a configuration with every key (defaults filled in).
`--planet` is repeated once per companion; the 4th field forces an RV-only (`rv`) or astrometric (`ast`) companion.
`--prange F` restricts each period to [P/F, P×F].

## `olivia fit`

```bash
olivia fit config.yaml [--label NAME]                  # new run folder out/<date_time>_<NAME>/
olivia fit config.yaml --stage map [--label NAME]      # only the starting points and the MAP
olivia fit config.yaml --stage mcmc [--run FOLDER]     # sample, continuing an existing run (default: the latest)
```

Runs the pipeline of [pipeline.md](pipeline.md): number of companions → starting points (RV-only multistart,
inclination/node scan) → joint MAP with relinearization → hemisphere comparison → sampler. Every `all`/`map` call
creates a new folder; a run that fails before producing anything removes its empty folder.

## `olivia runs`, `summary`, `plot`, `check`

```bash
olivia runs    config.yaml
olivia summary config.yaml [--run FOLDER]      # also accepts a run folder instead of the config
olivia plot    config.yaml [--run FOLDER]
olivia check   config.yaml [--run FOLDER]
```

They work on the latest run of the config (recorded in `<output_dir>/LATEST`) or on `--run` (a folder name or a
unique part of it). `runs` lists every run with its model type, number of companions, MAP ln p and whether a chain
exists. `summary` writes `<tag>_posterior.txt` (burn-in removed), followed by diagnostic warnings (`diagnostics.run_warnings`: Gaia DR4 or Hipparcos chi2 well above the number of measurements, HGCA check failing, RV jitter much larger than an instrument's errors, low acceptance or too few autocorrelation times, weak highly eccentric companions, periods constrained to worse than a factor 2). `summary` also writes
`<tag>_results.csv`, one row per companion with every number of the run ([results-table.md](results-table.md)); `olivia table config.yaml [--names c,b,d] [--no-benchmark] [-o file]` writes only that file. `plot` writes all figures
([plotting.md](plotting.md)). `check` lists the data it found (RV points per instrument, DR4 and Hipparcos measurements with their files, HGCA,
systemic RV, which companions get an astrometric orbit, the sampled parameters). **Before the first run** it is a
data check: it reads everything (downloading the DR4 epochs if needed) without fitting. After a run it also prints
the reference astrometric solution, the secular acceleration of the RVs and the linearization error at the best
sample (should be well below 1 µas).

## `olivia dynamics`

```bash
olivia dynamics config.yaml [--run FOLDER] [--ndraw 200] [--orbits 2000] [--megno-orbits 100000] [--resonance 2:1]
```

Integrates the MAP and posterior draws with REBOUND and reports, for each adjacent pair of companions, the nearest
low-order commensurability, whether the resonant and apsidal angles librate, and the MEGNO chaos indicator; also
the posterior conditioned on stability. Writes `<tag>_dynamics.txt`, `<tag>_dynamics_draws.txt` and the
`<tag>_resonance` figure.

## `olivia compare`

```bash
olivia compare runA/config.yaml runB/config.yaml ...     # configs (their latest runs) or run folders
```

Recomputes ln L at each run's MAP and prints ln L, the number of parameters and BIC. Use it only for runs on the
same data.

## `olivia campaign`

```bash
olivia campaign run     campaign.yaml [--workers N] [--only HOST ...] [--variant NAME ...] [--dry-run]
olivia campaign status  campaign.yaml
olivia campaign bench   campaign.yaml
olivia campaign analyse campaign.yaml [--dr4-rv] [--workers N] [--figures [--sky-only]] [--only HOST ...]
```

* `run` executes every job that is not finished, `N` at a time, in separate processes; running it again resumes.
  `--only` restricts to hosts, `--variant` to run kinds (e.g. `dr3_prior` also selects `dr3_prior_dr4_rv`),
  `--dry-run` lists the jobs.
* `status` counts finished, failed and pending jobs per kind.
* `bench` times the likelihood per run and estimates the total wall time.
* `analyse` reads every finished run and writes the tables of the paper. `--dr4-rv` uses the DR4 + RV runs of
  hosts that also have Hipparcos runs and writes to `analysis_dr4_rv/`. `--figures` also makes the figure set of
  each run (`--sky-only`: only the sky orbits); with `--only` it only remakes those figures and leaves the tables
  untouched. `--workers` analyzes systems in parallel (each figure worker needs up to ~1 GB of memory).

See [campaigns.md](campaigns.md).

## Stand-alone tools (`tools/`)

The repository has one script that is not part of the installed package: `tools/gen_api_docs.py`, which regenerates
[api-reference.md](api-reference.md) from the code (`--check` fails if it is out of date; the tests use it).
See [`tools/README.md`](../tools/README.md).
