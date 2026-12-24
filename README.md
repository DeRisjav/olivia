# OLIVIA

**Orbital Likelihood Inference with radial Velocities and Intermediate Astrometry**

[![tests](https://github.com/DeRisjav/olivia/actions/workflows/tests.yml/badge.svg)](https://github.com/DeRisjav/olivia/actions/workflows/tests.yml)

OLIVIA was created to measure the true masses and full 3D orbits of Planets, Brown Dwarfs and Stellar Companions. It fits the
reflex motion of the host star using every kind of data that constrains it, all in one likelihood:

* **Radial Velocities** from any number of instruments, with analytic offsets, a jitter term per instrument (or
  shared), and optional linear or quadratic trends. RV data must be supplied to the code.
* **Gaia DR4 Epoch Astrometry**: the per-transit Along-Scan measurements, downloaded from the Gaia archive when
  needed, unless a raw epoch astrometry file is provided in the required format.
* **Hipparcos Intermediate Astrometric Data**, including automatic repair of corrupted records.
* **The Hipparcos-Gaia Catalog of Accelerations (HGCA)**, either as an independent check or as a likelihood term.

<p align="center">
  <img src="docs/images/examples/HD111232_sky_orbit.png" width="40%">
  <img src="docs/images/examples/HD111232_rv_phased.png" width="56%">
</p>
<p align="center"><em>Left: The motion of HD 111232 on the sky during Gaia DR4, caused by its two companions.
Right: The radial velocities of the same star, folded on the period of each companion.</em></p>

## Features:

* Perspective acceleration, light-time and the secular acceleration of the RVs are part of
  the model. The five astrometric parameters (position, parallax, proper motion) are marginalized analytically, so
  the sampler only explores the orbits.
* With `nplanets: auto`, OLIVIA adds companions one at a time and keeps each only if
  it lowers the BIC by a clear margin and survives a night-by-night jackknife test. Long-period companions, whose
  periods exceed the RV baseline, are searched for at every step.
* Companions too small to show up in the astrometry are fitted with their
  RV parameters only, automatically or by choice. This can be overridden and every companion can be forced to use an
  astrometry + RV fit.
* RV-only multistarts, an inclination and node scan, and a long-period scan for partly
  covered orbits put the sampler in the right place before it starts.
* Orbits can be Keplerian or fully interacting (REBOUND), with (basic) tools for resonance and
  stability analysis.
* We have made the code compatible with emcee (vectorized), ptemcee (parallel tempering) or dynesty (nested sampling).
* `olivia summary` warns about poor convergence, astrometric χ² that is too high, RV jitter far
  above the errors, and other common problems.
* There is an optional 'campaign' mode which can be used to run and analyze a whole sample of stars from one manifest file.
  This feature is however undergoing improvements (as of December 23, 2026).

## Installing the code:

OLIVIA needs Python 3.10 or newer. In a fresh conda environment (full instructions for WSL, Linux and macOS are in
[docs/installation.md](docs/installation.md)):

```bash
conda create -n olivia python=3.12 -y && conda activate olivia

# to use it:
pip install "olivia[all] @ git+https://github.com/DeRisjav/olivia.git"

# to develop it (edits take effect immediately):
git clone https://github.com/DeRisjav/olivia.git && cd olivia
pip install -e ".[all]" && pytest -q
```

## Quick start:

```bash
# once per machine: tell OLIVIA where the data live
olivia settings --hip-iad-dir /path/to/Hip2_IAD --hgca /path/to/HGCA_vEDR3.fits

# write a complete configuration for a star
olivia init --name "HD 111232" --gaia-dr4-id 5855730584310531200 --hip 62534 \
            --rv HD111232_RV.dat --mpri 0.83 0.03 \
            --planet 1168.7,160.5,0.21 --planet 23912,145.6,0.38 -o config.yaml

olivia check config.yaml      # reads the data, fits nothing
olivia fit config.yaml        # starting points, MAP fit and sampling, in a new run folder
olivia summary config.yaml    # posterior table and warnings
olivia plot config.yaml       # all figures
```

A step-by-step walkthrough is in [docs/quickstart.md](docs/quickstart.md), and two fully worked real systems
(HD 111232 and HD 125612) with their configurations and figures are in
[docs/examples.md](docs/examples.md).

## Documentation

| | |
|---|---|
| **Getting started** | [Installation](docs/installation.md) · [Quick start](docs/quickstart.md) · [Worked examples](docs/examples.md) |
| **Using OLIVIA** | [Configuration](docs/configuration.md) · [Data formats](docs/data-formats.md) · [Commands](docs/cli.md) · [Figures](docs/plotting.md) · [Campaigns](docs/campaigns.md) · [Troubleshooting](docs/troubleshooting.md) |
| **How it works** | [Model](docs/model.md) · [Fit pipeline](docs/pipeline.md) |
| **Changing it** | [Architecture](docs/architecture.md) · [Developer guide](docs/developer-guide.md) · [Git workflow](docs/git-workflow.md) · [API reference](docs/api-reference.md) |

Start at [docs/README.md](docs/README.md) for a suggested reading order.

## Repository layout

```
src/olivia/   the package               tests/      pytest suite
docs/         documentation             examples/   configuration template and example configurations
tools/        API-reference generator   .github/    continuous integration
```

## Contributing

Branch, change, test, open a pull request: see [CONTRIBUTING.md](CONTRIBUTING.md). Changes are listed in
[CHANGELOG.md](CHANGELOG.md).

## Credits

If you use OLIVIA, please cite the paper describing it (in preparation) and orvara: Brandt, G. M., Brandt, T. D.,
Dupuy, T. J., Li, Y., & Michalik, D. 2021, AJ, 162, 186. The Gaia DR4 epoch astrometry model follows Lindegren et
al. (2012, 2021) and Butkevich & Lindegren (2014). The HGCA is Brandt (2021, ApJS, 254, 42).

## License

OLIVIA is free software under the [MIT License](LICENSE): you may use, change and share it, as long as you keep the
copyright notice. The optional N-body mode uses [REBOUND](https://github.com/hannorein/rebound), a separate package
with its own license (GPL-3.0).
