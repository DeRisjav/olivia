# Developer guide

How to change OLIVIA safely: set-up, the rules, step-by-step recipes for common extensions, the tests, and how to
release a new version. Read [architecture.md](architecture.md) first.

## Set-up

```bash
cd ~/code && git clone https://github.com/DeRisjav/olivia.git && cd olivia
conda activate olivia
pip install -e ".[all]"           # editable: your edits are live
pytest -q                          # everything should pass before you start
```

## The workflow for every change

1. **Branch**: `git switch -c fix-hgca-epochs` (one branch per topic; never work directly on `main`).
2. **Change** the code. Keep each change small and focused.
3. **Test**: add or update a test that would have failed before your change; run `pytest -q`.
4. **Check on data**: refit one of the worked examples ([examples.md](examples.md)) or another star whose result
   you know, and compare.
5. **Document**: update the relevant page in `docs/`, `examples/config_template.yaml` for new
   keys, and `CHANGELOG.md` (section "Unreleased"). Regenerate the API reference: `python tools/gen_api_docs.py`.
6. **Commit and push**: `git add -A && git commit -m "HGCA: use the EDR3 window epochs" && git push -u origin HEAD`.
7. **Pull request** on GitHub; the tests run automatically (GitHub Actions). Merge when they pass.

Details of the git commands: [git-workflow.md](git-workflow.md).

## Rules

0. **No comments or docstrings in the code.** Python files contain no `#` comments (only the `#!` line of scripts)
   and no docstrings; `tests/test_docs.py` checks both. Explanations go in `docs/`, and the API reference is an
   index generated from the code. YAML configuration files keep their comments.
1. **The likelihood exists twice.** `model.JointModel` (reference, one θ) and `batch.BatchEvaluator` (vectorized).
   Any change to priors, likelihood terms or blobs goes into both, and `tests/test_batch.py` must pass. If you add a
   feature you do not want to vectorize, make `BatchEvaluator.supported()` return `False` for models that use it;
   the samplers then fall back to the scalar path automatically.
2. **One source for defaults.** New configuration keys get a default in `config.DEFAULTS`, an explanatory entry
   in `examples/config_template.yaml`, and a row in [configuration.md](configuration.md). Read them with
   `cfg[...]`/`.get(...)` against the merged configuration, never with hard-coded fallbacks that differ from the
   default.
3. **Never reorder existing parameters or blobs** without reason: chains on disk are read by name, but code that
   builds θ by position (start files, orvara conversion) and old analyzes depend on the order. Add new parameters at
   the end of their block.
4. **Keep orvara compatibility** of the orbit model (`orbit.py`); `tests/test_orvara_crosscheck.py` guards it.
5. **No burn-in at write time; never overwrite a run.** Readers apply `burn_frac`.
6. **Units and angle conventions** as in [architecture.md](architecture.md#conventions-every-module-relies-on).
7. **Errors early and clearly**: check inputs where they are read (`io.py`, `config.check`) with a message that says
   what to do.
8. **Version number in one place**: `src/olivia/__init__.py` (`__version__`); `pyproject.toml` reads it.

## Recipes

### Changing the likelihood

Example: a new noise term for the RVs.

1. `model.py`, `JointModel.log_like`: implement the term.
2. `batch.py`, `BatchEvaluator.log_like` (and `blobs` if blobs change): implement the same term for arrays of shape
   (B, ...).
3. `tests/test_batch.py`: the existing comparison covers it if your test model uses the feature; otherwise add a
   case (build a model with `simulate.make_system`, draw random θ inside the prior, compare `model.log_like` with
   `BatchEvaluator.log_like`).
4. `tests/test_likelihood.py`: if the term is marginalized analytically, compare with a brute-force integral.
5. [model.md](model.md): write the equation.

### Adding a configuration key

1. `config.DEFAULTS`: add the key with its default (its meaning goes into the template and the docs, not into a code comment).
2. Use it (e.g. `self.cfg['model'].get('my_key', default)`).
3. `examples/config_template.yaml`: add it (`tests/test_paths.py::test_config_template_parses` checks that every
   key in the template is known).
4. [configuration.md](configuration.md): add a row. If it can be typed wrongly (e.g. a `[a, b]` pair), add a check to
   `config.check`.

### Adding a sampled parameter

Example: an astrometric offset between Hipparcos and Gaia.

1. `JointModel._build_params`: append a `dict(name=..., lo=..., hi=..., prior=...)` at the end of the right block.
2. `JointModel.log_like`: use `theta[self.idx['my_par']]`.
3. `batch.py`: the prior loop is generic (it uses `spec`); add the parameter to `BatchEvaluator.log_like`.
4. Starting values: `fit._fill_nuisance` (θ from guesses and start files).
5. `results.derived`: report it if it is not a companion parameter (parameters after `j0` are listed automatically).
6. Test, document ([model.md](model.md), [data-formats.md](data-formats.md#the-chain-file-_chainfits)).

### Adding a new kind of data

Example: relative astrometry of a directly imaged companion.

1. `io.py`: a reader returning a small object with arrays (epochs, values, errors) and validation.
2. `config.DEFAULTS['data']`: a key for the file; `paths.resolve_inputs`: resolve it like the others.
3. `fit.load_data`: read it; pass it to `JointModel` (new constructor argument, default `None`).
4. `JointModel`: store it; in `log_like` add its term (the companion's position is available from
   `ps.offsets_rv` / `PlanetSet`); add blobs (e.g. its χ²) in `blob_names` and `log_like(blobs=True)`.
5. `batch.py`: either implement it, or exclude it in `BatchEvaluator.supported()`.
6. `simulate.make_system`: generate it, so tests can use it; add a test that recovers a known orbit.
7. `plotting.py`: a figure; `results.py`: derived quantities if any.
8. Document everything (data format, configuration, model).

### Adding a sampler

1. `fit.py`: a function `run_mysampler(model, theta_map, sc, log)` returning `(chain, lnp, blobs, info)` with
   `chain` of shape (walkers, steps, ndim) and `blobs` of shape (walkers, steps, nblobs). Use
   `BatchEvaluator(model)` for speed if the sampler can evaluate batches.
2. `fit._run_in`: dispatch on `sc['kind']`.
3. `config.DEFAULTS['sampler']`: its settings; extras in `pyproject.toml` if it needs a package.

### Adding a figure

See [plotting.md](plotting.md#adding-a-figure).

### Adding a command

1. `cli.py`: a function `cmd_mycommand(a)` (import what you need inside it), and a sub-parser in `main()` with
   `s.set_defaults(f=cmd_mycommand)`.
2. [cli.md](cli.md): document it.

### Adding a campaign run kind or table column

* Run kind: `campaign.build_jobs_software`: append a `Job('fit', host, '<kind>', variant_dir(man, host, '<kind>'),
  spec=dict(target=tgt, planets=..., overrides={...}))` under the condition that triggers it (a new `targets[]`
  key). `overrides` is merged into the run's configuration. Add the key to [campaigns.md](campaigns.md).
* Analysis: `analysis.analyse` reads each finished run with `Run(folder, burn)` and the derived samples with
  `derived(run)`. Append a dictionary per row to one of the row lists (or a new list registered in `parts`,
  `_analyse_parallel` and `_write_outputs`); `_write_outputs` writes every list as CSV. For a new table, add it in
  all three places so the parallel analysis collects it.

## Tests

```bash
pytest -q                       # all
pytest -q tests/test_batch.py   # one file
pytest -q -k marginalisation    # by name
```

| file | what it guards |
|---|---|
| `test_orvara_crosscheck.py` | orbit model = orvara 1.1.4 (RV and sky offsets, three companions) |
| `test_propagation.py` | rigorous propagation against Cartesian motion and astropy; light-time factor |
| `test_likelihood.py` | Hipparcos IAD round trip; analytic marginalization of RV offsets and astrometric parameters against brute force; linearization accuracy; prior Jacobian |
| `test_batch.py` | vectorized = scalar posterior and blobs (Gaia + RV; Hipparcos + HGCA likelihood) |
| `test_nbody.py` | N-body → Keplerian when interactions vanish; barycenter/momentum; libration detector |
| `test_hip_corruption.py` | repair of corrupted Hipparcos files |
| `test_fetch.py` | Gaia DataLink reduction identical to the reference script; Hipparcos zip; mocked archive |
| `test_paths.py` | folder layouts, Windows↔WSL paths, the config template |
| `test_docs.py` | the API reference is up to date; one version number |

Synthetic systems for tests are defined in `tests/truth_systems.py` and written with `simulate.make_system`, which
uses the exact model and writes the real file formats. Tests that need optional packages (REBOUND, orvara) are
skipped when the package is missing.

Continuous integration (`.github/workflows/tests.yml`) runs the suite on every push and pull request on Linux with
Python 3.10 and 3.12.

## Dependencies

OLIVIA follows the latest releases of its dependencies; `pyproject.toml` only sets lower bounds. When a new release
breaks something, fix the code (do not pin an upper bound unless there is no other way), and note it in the
changelog. Compatibility shims for old packages live next to their use (e.g. the NumPy-2 alias for ptemcee in
`fit.run_ptemcee`).

## Debugging and profiling

* Evaluate the posterior directly: `m = olivia.fit.build_model(olivia.config.load('config.yaml'), '.')`, then
  `m.log_prob(theta)`, `m.log_like(theta, blobs=True)`, `m.planets(theta).per_d`.
* Check the linearization after any change to the astrometric model: `m.linearization_error(theta)` must stay
  ≪ 1 µas.
* Profile a likelihood call: `python -m cProfile -s cumtime -c "..."`, or time `BatchEvaluator(m)(T)` for a batch.
* Compare against the scalar path by setting `sampler.vectorize: false`.

## Releasing a version

OLIVIA uses semantic versioning: `MAJOR.MINOR.PATCH`. PATCH for fixes that do not change results beyond numerical
noise, MINOR for new features that keep old configurations working, MAJOR for changes that alter results or break
configurations.

1. On `main`, with all changes merged and tests passing.
2. Set `__version__` in `src/olivia/__init__.py`.
3. In `CHANGELOG.md`, rename "Unreleased" to the version and date.
4. `git commit -am "Release 3.1.0" && git tag v3.1.0 && git push && git push --tags`.
5. Optionally create a GitHub release from the tag (`gh release create v3.1.0 --notes-from-tag` or the web page).

Users then install exactly that version with `pip install "olivia @ git+https://github.com/DeRisjav/olivia.git@v3.1.0"`.
Record the version used for a paper: every chain stores it (`OLIVIAV` in the header, `run_info.json` in campaigns).
