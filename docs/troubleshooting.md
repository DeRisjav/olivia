# Troubleshooting

Problems seen in practice, with their cause and fix. If yours is not here, run with the full log
(`olivia fit config.yaml 2>&1 | tee fit.log`) and look at the first error, not the last one.

## Installation

| symptom | cause | fix |
|---|---|---|
| `olivia: command not found` | environment not active, or installed into another Python | `conda activate olivia`; `which python pip olivia` must all point into the environment |
| `pip install ... git+ssh://...` asks for a password or fails with "Permission denied (publickey)" | no SSH key on GitHub | [git-workflow.md](git-workflow.md#ssh-keys) |
| `Repository not found` | private repository and your account is not a collaborator, or a typo in the owner name | ask the owner to invite you; check the URL |
| changes to the code have no effect | installed normally instead of editable | `pip install -e ".[all]"` inside the clone; `python -c "import olivia; print(olivia.__file__)"` must print a path inside the clone |
| `ModuleNotFoundError: rebound` / `ptemcee` / `dynesty` / `astroquery` | optional extra not installed | `pip install -e ".[all]"` (or the single extra) |
| `ModuleNotFoundError: orvara_dr4` or `odr4: command not found` | the pre-3.0 names were removed | use `import olivia` and the `olivia` command |

## Configuration and data

| symptom | cause | fix |
|---|---|---|
| `... = [1 5] has no comma` / `must be a list of two values` | YAML pair written without a comma | write `[1, 5]` |
| `configuration error: ... line N: indented with a tab` / `not valid YAML` | tab used for indentation, or keys of one section indented differently | indent with spaces only (2 per level, as in the template); most editors have "convert tabs to spaces" |
| warning about an unknown key | typo in a key name | compare with `examples/config_template.yaml` |
| `could not find the Hipparcos IAD for HIP ...` | settings file does not point to the IAD folder, or wrong HIP number | `olivia settings` shows where it looks; fix `hip_iad_dir` (Hipparcos files are never downloaded) |
| DR4 download fails | no network in WSL, archive busy, or source not in DR4 | try again; or put the CSV in `gaia_dr4_dir` yourself |
| `epochs must be full BJD` | RV file with BJD − 2,450,000 | add the offset to the first column |
| Windows paths (`C:\...`) not found | path used inside WSL | OLIVIA translates them to `/mnt/c/...` in the settings file and configs; elsewhere write the WSL form |

## Fits

| symptom | cause | fix |
|---|---|---|
| MAP lands on an alias period | multimodal periodogram | narrow `planets[k].per` around the right peak, or give a start file |
| inclination stuck at 90° / poorly constrained | signal below the astrometric noise | expected; check `astro_reason` in the log: the auto rule treats such companions as RV-only |
| `log_prob = -inf` at the start | start point outside the bounds or the prior | widen the bounds or fix the start file; the log names the offending parameter |
| warnings on linearization error > 1 µas | MAP far from `g_ref` | normally fixed automatically (the MAP step relinearizes at the optimum); if it persists, check the start point or report an issue with the log |
| emcee slow | vectorized path disabled (N-body or free astrometric jitter) | expected for N-body; otherwise check `sampler.vectorize: true` |
| low N/τ (< 50) | long-period or multimodal posterior | more steps, or `resume` the chain; report the value honestly |

## Campaigns and analysis

| symptom | cause | fix |
|---|---|---|
| "Terminated" in WSL | out of memory (too many workers making figures) | fewer `--workers` (2–4), `--sky-only` for figures; give WSL more memory in `%UserProfile%\.wslconfig` (`[wsl2]` → `memory=24GB`) |
| a run is skipped | `DONE.json` exists | delete the run folder (or only `DONE.json`) to redo it |
| a run restarts from scratch after a crash | the chain had not been written yet | expected; finished sampling stages resume from the chain |
| `'JointModel' object has no attribute '_sig'` | old version (free DR4 jitter) | fixed in 2.3; update |

## Getting help

Open an issue on GitHub with: the command, the full log, `olivia --version`, the configuration file, and (if
possible) the data that show the problem.
