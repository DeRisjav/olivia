# Data formats

All readers are in [`src/olivia/io.py`](../src/olivia/io.py) (Gaia, Hipparcos, RVs, HGCA) and
[`src/olivia/fetch.py`](../src/olivia/fetch.py) (download and conversion of Gaia DR4 epoch astrometry, extraction
of Hipparcos files from the ESA archive). Writers for synthetic data are in `simulate.py` and `io.write_hip2_iad`.

## Inputs

### Radial velocities

Plain text, whitespace-separated, `#` starts a comment (orvara format):

```
# BJD            RV [m/s]    err [m/s]   instrument
2453024.422387   18.6607     1.0000      0
2457210.531200  -42.1100     1.2000      1
```

* column 1: full BJD (2.4–2.5 × 10⁶; reduced dates are rejected with an error);
* columns 2–3: RV and uncertainty in **m/s** (a warning is printed if the errors look like km/s);
* column 4 (optional): integer instrument index 0, 1, 2, ... Each instrument gets its own offset, which is
  marginalized analytically. Names come from `data.rv_instruments` (campaigns: `Inst-1, Inst-2, ...`).

Rows are sorted by time when read (`io.read_rv` → `RVData`).

### Gaia DR4 epoch astrometry

One CSV file per source, one row per field-of-view transit, as written by `gaia_dr4_extract_epochs.py` and by
`olivia fetch` (the two are interchangeable; `tests/test_fetch.py` checks this):

```
# source_id=5925209583053212800 ra0_deg=262.5465000000 dec0_deg=-51.6369000000 G=8.80 agis_excess_noise_mas=0.0000
jd_tcb,scan_angle_deg,plx_factor_al,w_mas,sigma_mas,n_ccd
2456911.245995,88.233858,-1.003059,689.208898,0.058202,9
```

| column | meaning |
|---|---|
| `jd_tcb` | transit epoch (JD, TCB) |
| `scan_angle_deg` | scan angle θ; the along-scan (AL) abscissa changes by sin θ per mas in α* and cos θ per mas in δ |
| `plx_factor_al` | AL parallax factor f |
| `w_mas` | AL abscissa [mas] in the local plane of the comparison point (`ra0_deg`, `dec0_deg` in the header) |
| `sigma_mas` | formal uncertainty [mas] of the transit |
| `n_ccd` | number of CCD measurements combined (inverse-variance) into the transit |

The header line is required: the comparison point defines the tangent plane of the model. Rows with non-finite
values or `sigma_mas ≤ 0` are dropped with a warning.

**Getting the files.** `olivia fetch --gaia-dr4-id <id> [<id> ...] --outdir <folder>` queries the archive's
DataLink service (`EPOCH_ASTROMETRY`, or `EPOCH_ASTROMETRY_BRIGHT` with `--retrieval-type`), combines the
AGIS-used CCD measurements per transit and writes `gaia_dr4_epochs_<id>.csv`. `olivia fetch --gaia-xml file.xml`
converts a DataLink file that was downloaded by hand. Fits fetch missing files automatically into
`paths.gaia_epochs_dir`.

### Hipparcos IAD

The 2007 re-reduction (van Leeuwen 2007) in the ESA Java-tool format (`H<NNNNNN>.d`, from
`ResRec_JavaTool_2014.zip`). The header holds the catalog solution; the records are residuals:

```
# HIP MCE NRES NC isol_n SCE F2 F1
# Hp B-V VarAnn NOB NR
# RAdeg DEdeg Plx pm_RA pm_DE e_RA ... (7- and 9-parameter terms) ...
# IORB EPOCH PARF CPSI SPSI RES SRES
```

`io.read_hip2_iad`:

* rebuilds **absolute abscissae** in the tangent plane of the catalog position at J1991.25 by adding the
  catalog model to the residuals: v = RES + CPSI·μα*·t + SPSI·μδ·t + PARF·ϖ (+ the acceleration terms of 7- and
  9-parameter solutions), so that the global model can fit them together with Gaia;
* drops records with SRES ≤ 0 (rejected in the catalog solution);
* applies the Michalik et al. (2014) error inflation from F2 (`model.hip.error_inflation`);
* **repairs corrupted files** (NRES > NOB, Brandt et al. 2021 Sect. 4): the NRES − NOB records whose removal brings a
  5-parameter refit closest to the catalog solution are removed (exhaustive search for ≤ 2 records, greedy
  otherwise, as in htof), with a warning naming the removed epochs; a remaining > 1σ disagreement triggers a
  second warning recommending the htof-recalibrated IAD.

The IAD are never downloaded automatically: put the archive's folders in `paths.hip_iad_dir`, or extract single
stars with `olivia fetch --hip <HIP> --hip-zip ResRec_JavaTool_2014.zip` (reads the zip without unpacking it;
`--download-hip-zip` downloads the 350 MB archive once).

### HGCA

The Hipparcos-Gaia Catalog of Accelerations, EDR3 edition (`HGCA_vEDR3.fits`). `io.read_hgca` returns the row of
the target (by HIP number, else by Gaia source id) as a dictionary; `io.hgca_measurements` gives the three proper
motions (Hipparcos, Hipparcos-Gaia, Gaia) with their epochs and covariances. The Gaia RV in the row is used for
perspective acceleration when `star.radial_velocity_kms` is not set.

### Start file (optional)

orvara format: one row per parameter, first column the value (a second column, a scatter, is ignored):
the RV jitter row(s), `mpri`, then 7 rows per companion (`msec, sau, sqrt(e) sin ω, sqrt(e) cos ω, inc, asc, lam`
with angles in radians, `lam` at 2010.0). Set with `start_file:`.

---

## Outputs of `olivia fit`

Every fit creates `<output_dir>/<YYYY-MM-DD_HHMMSS>_<label>/` and records it in `<output_dir>/LATEST`.

| file | content |
|---|---|
| `config_input.yaml` | the config file as given |
| `config_used.yaml` | the resolved configuration: every default, absolute data paths, `nplanets` and the companions chosen |
| `run_info.yaml` | config path, base folder, start time |
| `<tag>_nplanets.txt` | (with `nplanets: auto`) ln L and BIC per number of companions, and the choice |
| `<tag>_map.txt` | MAP vector, one value per line; the header lists the parameter names and `lnp=` |
| `<tag>_hemispheres.txt` | best fit with the strongest astrometric companion restricted to each hemisphere: ln p, i, Ω_NSS, M_sec; and Δln p (i>90 − i<90) |
| `<tag>_map_keplerian.txt`, `<tag>_nbody_vs_keplerian.txt` | (N-body fits) the Keplerian MAP with the same parameters and the comparison (Δln L, ΔBIC) |
| `<tag>_chain.fits` | the chain (below) |
| `<tag>_posterior.txt` | (after `olivia summary`) medians and 1σ intervals of sampled and derived quantities |
| `<tag>_results.csv` | (after `olivia summary` or `olivia table`) one row per companion, fixed columns ([results-table.md](results-table.md)) |
| `<tag>_timing.yaml` | wall time of each stage (`select_seconds`, `map_seconds`, `sample_seconds`), `sampler_evaluations`, `sampler` |
| figures | (after `olivia plot`) PNG + PDF of each figure ([plotting.md](plotting.md)) |

`<tag>` is `target.name` with spaces replaced by `_`.

### The chain file (`*_chain.fits`)

* **Primary header**: `OLIVIAV` (code version; files of 2.x have `ODR4VER`), `NPLANETS`, `GREF` (the five
  reference astrometric parameters the linearized model was built around, space-separated; they are needed to
  rebuild the model exactly), and scalar sampler information (e.g. `ACCEPTAN`).
* **Extension 1**: a binary table with one column per quantity; every cell is a 2-D array (walkers × stored steps):
  * the sampled parameters, in the order of `JointModel.names`: `mpri`, then per companion `P<k>` [d], `K<k>`
    [m/s], `esino<k>`, `ecoso<k>`, `inc<k>`, `asc<k>` (radians; absent for RV-only companions), `lam<k>`, then
    `jit_rv` (or `jit_rv_<inst>`), optional `rv_dvdt`, `rv_d2vdt2`, `jit_gaia`, `jit_hip`;
  * `lnp`: log posterior;
  * blobs (`JointModel.blob_names`): `ast_dra_mas, ast_ddec_mas, ast_plx_mas, ast_pmra_masyr, ast_pmdec_masyr` (the
    conditional best five astrometric parameters for that sample), `chi2_gaia`, `chi2_hip`, `rv_offset_<inst>`,
    `chi2_rv`, and with the HGCA `chi2_hgca` and the six predicted HGCA proper-motion components.

The full chain is saved; burn-in (`sampler.burn_frac`) is removed only when the chain is read for analysis
(`fit.load_chain(path, burn_frac)`). Companion `k` is the k-th by period (0 = shortest).

Reading a chain in Python:

```python
from olivia.fit import load_chain
c = load_chain('out/2026-12-20_110903_first/GJ_676_A_sim_chain.fits', burn_frac=0.5)
c['P0'].shape            # (nwalkers, nsteps_kept)
flat = {k: v.ravel() for k, v in c.items()}
```

To rebuild the model of a run (for derived quantities or figures): `cfg = olivia.config.load('config_used.yaml')`,
`model = olivia.fit.build_model(cfg, run_folder)`, then set `model.g_ref` from the `GREF` header and call
`model._setup_astrometry(); model._setup_rv()` (`analysis.py` does this for every run of a campaign).

## Outputs of a campaign

See [campaigns.md](campaigns.md#outputs): every run folder additionally contains `config.yaml`, `run_info.json`,
`log.txt` and `DONE.json`; the analysis writes CSV and LaTeX tables to `<root>/analysis/` or
`<root>/analysis_dr4_rv/`.
