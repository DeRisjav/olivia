# Installation

OLIVIA is a pure-Python package. It runs on Linux, macOS and Windows; on Windows the recommended way is WSL
(Windows Subsystem for Linux), which is what this guide assumes. Replace `DeRisjav` with the GitHub account that
holds the repository.

There are two ways to install it:

| | **User install** | **Developer install** |
|---|---|---|
| what you get | the package, installed like any pip package | a full copy (clone) of the repository, installed in *editable* mode |
| you can edit the code | no (reinstall to update) | yes: changes to `src/olivia/*.py` take effect immediately |
| you can send changes back to GitHub | no | yes (`git commit`, `git push`) |
| use it on | any machine where you only *run* fits | the machine(s) where you develop |

---

## 1. One-time preparation of a new machine

### 1.1 WSL (Windows only)

In PowerShell (as administrator):

```powershell
wsl --install -d Ubuntu
```

Restart, open "Ubuntu" from the Start menu, and choose a Linux user name and password. Everything below is typed
in this Ubuntu terminal. Your Windows drives are visible under `/mnt/c/`, `/mnt/d/`, ...

### 1.2 Miniconda (recommended) and git

```bash
sudo apt update && sudo apt install -y git build-essential
wget https://repo.anaconda.com/miniconda/Miniconda3-latest-Linux-x86_64.sh
bash Miniconda3-latest-Linux-x86_64.sh -b -p $HOME/miniconda3
$HOME/miniconda3/bin/conda init bash
exec bash                      # reload the shell so that `conda` is available
```

### 1.3 A dedicated environment

Keep OLIVIA in its own environment so that its packages never conflict with other software (for example an old
orvara installation, which needs 2021-era packages):

```bash
conda create -n olivia python=3.12 -y
conda activate olivia
```

Every time you open a new terminal, run `conda activate olivia` first (the prompt then starts with `(olivia)`).

### 1.4 Git identity (developer install only)

```bash
git config --global user.name  "Your Name"
git config --global user.email "you@example.com"
```

---

## 2. User install (from GitHub)

```bash
conda activate olivia
pip install "olivia[all] @ git+https://github.com/DeRisjav/olivia.git"
```

* `[all]` adds the optional extras (online Gaia fetch, N-body, ptemcee, dynesty, pytest). Without it you get the
  core package; extras can be chosen individually, e.g. `"olivia[fetch,nbody] @ git+..."`.
* A specific release: `pip install "olivia[all] @ git+https://github.com/DeRisjav/olivia.git@v3.0.0"`.
* To update later: the same command with `--upgrade` (or `--force-reinstall` if the version number did not change).

**Private repository.** If the repository is private, pip needs to authenticate. Either

* use SSH (after adding an SSH key to GitHub, see [git-workflow.md](git-workflow.md#ssh-keys)):
  `pip install "olivia[all] @ git+ssh://git@github.com/DeRisjav/olivia.git"`, or
* use the GitHub CLI once (`gh auth login`, see §3.1), after which HTTPS URLs work.

Never paste a personal access token into a pip command or a script that you share.

---

## 3. Developer install (clone + editable)

### 3.1 Get access to GitHub from the terminal (once per machine)

```bash
sudo apt install -y gh          # GitHub CLI
gh auth login                   # GitHub.com -> HTTPS -> "Login with a web browser"
```

### 3.2 Clone and install

```bash
mkdir -p ~/code && cd ~/code
git clone https://github.com/DeRisjav/olivia.git
cd olivia
conda activate olivia
pip install -e ".[all]"
```

`-e` (editable) means Python imports the files of this folder directly: edit `src/olivia/model.py`, save, and the
next `olivia fit` uses the new code. There is nothing to unzip or reinstall. Only changes to `pyproject.toml`
(new dependencies, new command names) need `pip install -e ".[all]"` again.

### 3.3 Check the installation

```bash
olivia --help                     # the command line
python -c "import olivia; print(olivia.__version__, olivia.__title__)"
pytest -q                         # the test suite: all tests should pass (takes < 1 min)
```

---

## 4. Tell OLIVIA where your data live (once per machine)

```bash
olivia settings --hip-iad-dir 'C:\Users\RISHAV\Downloads\Hipparcos\IAD' \
                --gaia-epochs-dir ~/gaia_dr4/epochs \
                --hgca /mnt/c/Users/RISHAV/Downloads/HGCA_vEDR3.fits
```

This writes `~/.config/olivia/settings.yaml`. Windows paths (`C:\...`) are translated to `/mnt/c/...`
automatically. See [configuration.md](configuration.md#settings-file) for the lookup rules. A settings file of the
pre-3.0 name (`~/.config/orvara_dr4/settings.yaml`) is still read if no new one exists, and the environment
variable `OLIVIA_SETTINGS` (or the old `ORVARA_DR4_SETTINGS`) can point to another file.

---

## 5. Moving from `orvara_dr4` (versions ≤ 2.3)

OLIVIA 3.0 is the same code under a new name. Your existing runs do not have to change, but scripts do:

* replace `import orvara_dr4` by `import olivia` and the command `odr4` by `olivia`. The compatibility alias
  `orvara_dr4` and the `odr4` command have been removed (see `CHANGELOG.md`);
* run folders, chains, `config_used.yaml`, campaign manifests and `DONE.json` markers written by 2.x are read
  unchanged, so a campaign started with `orvara_dr4` can be resumed and analyzed with OLIVIA;
* the settings file is found at the old location (see §4).

To switch an existing machine:

```bash
conda create -n olivia python=3.12 -y && conda activate olivia
cd ~/code && git clone https://github.com/DeRisjav/olivia.git && cd olivia && pip install -e ".[all]"
cd ~/campaign && olivia campaign status campaign.yaml        # the old campaign, read by the new package
```

The old `odr4` environment can be kept until you are confident, then removed with
`conda env remove -n odr4` (and the old `~/orvara_dr4` folder deleted).

---

## 6. Dependencies

| package | why | required |
|---|---|---|
| numpy, scipy | arrays, linear algebra, optimization | yes |
| astropy | FITS files (chains, HGCA), VOTables | yes |
| matplotlib, corner | figures | yes |
| emcee ≥ 3 | default sampler | yes |
| pyyaml | configuration files | yes |
| astroquery | `olivia fetch` / automatic download of Gaia DR4 epoch astrometry | extra `fetch` |
| rebound ≥ 4 | N-body model (`model.interactions: nbody`), `olivia dynamics` | extra `nbody` |
| ptemcee | parallel-tempering sampler (`sampler.kind: ptemcee`, the paper procedure) | extra `ptemcee` |
| dynesty | nested sampling (`sampler.kind: dynesty`) | extra `dynesty` |
| pytest | the test suite | extra `test` |

OLIVIA is tested with the latest releases of these packages (NumPy 2.x). If a new release of a dependency breaks
something, the tests will show it; see [developer-guide.md](developer-guide.md#dependencies).

## 7. Uninstall

```bash
pip uninstall olivia               # the package (the clone folder stays)
conda env remove -n olivia         # the whole environment
```
