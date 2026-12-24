# Quick start

This page takes you through one complete fit of a real star, from collecting the data to reading the results. It
assumes OLIVIA is installed ([installation.md](installation.md)). For fully worked examples with every figure
explained, see [examples.md](examples.md).

The whole workflow is five commands:

```bash
olivia settings ...         # once per machine: where the data live
olivia init ...             # write a configuration for the star (or copy one from examples/)
olivia check config.yaml    # read all the data, fit nothing
olivia fit config.yaml      # find the orbit and sample the posterior
olivia summary config.yaml  # posterior table and warnings
olivia plot config.yaml     # figures
```

## 1. Collect the data

OLIVIA uses up to four data sets. Only the RVs and the Gaia DR4 epochs are needed for a typical fit. Hipparcos and
the HGCA are optional but help for long periods.

| data | where it comes from | how OLIVIA finds it |
|---|---|---|
| **RVs** | your own compilation of the published RVs | `data.rv` in the config, a text file `BJD RV[m/s] err[m/s] instrument_index` ([format](data-formats.md#radial-velocities)) |
| **Gaia DR4 epoch astrometry** | the Gaia archive | downloaded automatically into `gaia_epochs_dir` (needs the `fetch` extra and network access), or converted from a file you downloaded ([format](data-formats.md#gaia-dr4-epoch-astrometry)) |
| **Hipparcos IAD** | the ESA Hipparcos Java-tool archive | the star's file in `hip_iad_dir` ([format](data-formats.md#hipparcos-iad)) |
| **HGCA** | `HGCA_vEDR3.fits` (Brandt 2021) | the file set with `olivia settings --hgca` |

The RV file has one line per measurement. The fourth column numbers the instruments from 0, and each instrument
gets its own offset and jitter:

```
2453047.82793   104416.61   0.61   0
2453400.84268   104484.99   0.99   0
2457123.71521   104512.40   0.85   1
```

Absolute RVs (in m/s, as above) and relative RVs both work, because the offsets are fitted.

## 2. Tell OLIVIA where the data live (once per machine)

```bash
olivia settings --hip-iad-dir /path/to/Hipparcos/IAD \
                --gaia-epochs-dir ~/olivia_data/gaia_dr4 \
                --hgca /path/to/HGCA_vEDR3.fits
```

This writes `~/.config/olivia/settings.yaml`. From then on, configurations do not need any machine-specific paths.
On WSL, Windows paths such as `C:\Users\me\Downloads\IAD` are accepted and translated.

## 3. Write a configuration

You have two options.

**Option A: copy an example.** The folder `examples/` holds the configurations of the two systems in
[examples.md](examples.md) and a fully commented template. Pick the example closest to your system (two
companions, one with a period longer than the data: `HD111232`; three companions with an RV-only planet:
`HD125612`). For a single companion, copy `HD111232`, set `nplanets: 1` and keep one `planets:` entry:

```bash
mkdir -p ~/olivia_runs/MyStar && cd ~/olivia_runs/MyStar
cp ~/code/olivia/examples/HD111232/config.yaml .
nano config.yaml           # or: code config.yaml  (VS Code)
```

Then change, at least:

* `target.name`, `target.gaia_dr4_id` and `target.hip_id` (the HIP number can be `null`: it is then looked up in
  the HGCA from the Gaia source_id);
* `data.rv` (your RV file) and `data.rv_instruments` (names for the instruments, in the order of the index column);
* `star.mpri`: the host mass as `[mean, sigma]` in M_sun;
* `model.nplanets` (a number, or `auto` to let OLIVIA decide) and the `planets:` guesses.

**Option B: let `olivia init` write it.**

```bash
olivia init --name "My Star" --gaia-dr4-id <DR4_SOURCE_ID> --hip <HIP_NUMBER> \
            --rv MyStar_RV.dat --mpri 1.0 0.05 \
            --nplanets 1 --planet <P_days>,<K_ms>,<e> -o config.yaml
```

`init` reads the data and prints a quick 5-parameter solution of the DR4 epochs (parallax, proper motion, χ²/dof),
the expected perspective acceleration and the secular acceleration of the RVs. It then writes `config.yaml` with
every key, defaults included. Repeat `--planet` once per companion.

### Guesses for the companions

Each entry of `planets:` is a starting guess, not a constraint:

```yaml
planets:
- {P_days: 1170, K_ms: 160, e: 0.2}                 # an RV-detected planet: P, K and e are enough
- {P_days: 24000, K_ms: 150, e: 0.4}                # a long-period companion
- {P_days: 4.15, K_ms: 7, e: 0.1, astrometry: false} # too small for astrometry: RV-only
```

Rough values from the literature are fine. OLIVIA refines them with an RV-only multistart and then scans
inclination and node to find the astrometric orbit. With `nplanets: auto` the guesses are optional: OLIVIA finds the
companions in the RVs by itself (see [pipeline.md](pipeline.md#2-choosing-the-number-of-companions)).

## 4. Check the data

```bash
olivia check config.yaml
```

This reads everything and fits nothing. It lists the RV points per instrument, the DR4 and Hipparcos measurements
with the files they came from, the HGCA row, the systemic RV, which companions get an astrometric orbit, and the
parameters the sampler will explore. If the DR4 epoch file is missing, it is downloaded now. Fix any problem here
before you start a long run.

## 5. Fit

```bash
olivia fit config.yaml                  # everything, in a new run folder
olivia fit config.yaml --label test     # the same, with a label in the folder name
olivia fit config.yaml --stage map      # only the starting points and the MAP fit (quick)
```

`olivia fit` runs these steps ([pipeline.md](pipeline.md) has the details):

1. **Number of companions**: taken from `nplanets`, or chosen by BIC with `nplanets: auto`.
2. **Starting points**: an RV-only multistart for each companion, then a scan over inclination and node, and a
   long-period scan when an orbit is longer than half the RV baseline.
3. **MAP fit**: the joint maximum of the posterior, with the astrometric model relinearized around it.
4. **Hemisphere comparison**: the best fits with the main companion forced to i < 90° and to i > 90°.
5. **Sampling**: emcee (default), ptemcee or dynesty.

The log is printed as it goes. A fit with 100 walkers and 50,000 steps typically takes from tens of minutes to a
few hours, depending on the number of companions and data points. For a first look, shorten the chain:
`sampler: {nwalkers: 48, nsteps: 2000, thin: 10}`.

Every `olivia fit` creates a new folder `out/<date_time>_<label>/` and never overwrites an earlier run:

| file | content |
|---|---|
| `<tag>_chain.fits` | the full chain (every walker, every stored step) with ln p and the derived "blobs" |
| `<tag>_map.txt` | the maximum-a-posteriori (MAP) parameter vector |
| `<tag>_hemispheres.txt` | best fits with the strongest companion forced to i < 90° and i > 90°, and Δln p |
| `<tag>_posterior.txt` | the posterior table (after `olivia summary`) |
| `<tag>_results.csv` | one row per companion with every number of the run, the same columns for every run (after `olivia summary` or `olivia table`; see [results-table.md](results-table.md)) |
| `<tag>_timing.yaml` | wall time of each stage of the fit and the number of posterior evaluations |
| `<tag>_sky_orbit.png`, `<tag>_rv.png`, ... | figures, as PNG and PDF (after `olivia plot`) |
| `config_input.yaml` | the configuration as you wrote it |
| `config_used.yaml` | the configuration as resolved: every default and the chosen companions. A run can be reproduced from this file alone |
| `run_info.yaml` | where and when the run started |

`<tag>` is the star name with spaces replaced by underscores, for example `HD_111232`. `olivia runs config.yaml`
lists all runs of a configuration.

## 6. Read the results

```bash
olivia summary config.yaml
olivia plot config.yaml
```

`summary` writes the posterior table (medians and 1σ intervals of every parameter, after removing the burn-in) and
then prints warnings about anything that looks wrong. `plot` makes all figures ([plotting.md](plotting.md)). Both
work on the latest run, or on another one with `--run <folder>`.

Before you trust a fit, check:

1. **The warnings of `olivia summary`.** They cover the common problems: too few autocorrelation times, low
   acceptance, astrometric χ² well above the number of measurements, a failing HGCA check, RV jitter much larger
   than an instrument's errors, weak and highly eccentric signals, and periods constrained to worse than a factor
   of 2.
2. **The hemispheres file.** |Δln p| < 1 means the data do not decide the sense of the orbital motion, so the
   posterior may have two modes in inclination.
3. **The corner plots.** A posterior piled up against a prior edge (for example `P_range_days` or `K_ms_bounds`)
   means the edge, not the data, sets the result.
4. **The phased RVs and the sky orbit.** They show which parts of each orbit are measured and which are inferred.
5. **Convergence.** Run long enough that every parameter has N/τ ≥ 50 (see
   [pipeline.md](pipeline.md#convergence)).

[examples.md](examples.md) shows what good fits look like and how to read each figure.

## 7. Many stars

For a sample of stars (a paper), write one manifest and let OLIVIA run and analyze everything in parallel:
[campaigns.md](campaigns.md).
