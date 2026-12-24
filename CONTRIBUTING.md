# Contributing to OLIVIA

Thank you for improving OLIVIA. The short version:

1. `git switch main && git pull`, then `git switch -c my-change`.
2. Make the change; keep it focused on one topic.
3. Add or update a test; run `pytest -q` (all tests must pass).
4. Update the page in `docs/` that describes what you changed; for new configuration keys
   also `config.DEFAULTS` and `examples/config_template.yaml`. Run `python tools/gen_api_docs.py`.
5. Add a line to `CHANGELOG.md` under "Unreleased".
6. Commit, push, open a pull request; merge when the tests on GitHub pass.

Before changing the model, read [docs/architecture.md](docs/architecture.md) and
[docs/developer-guide.md](docs/developer-guide.md). The most important rule: **every change to the priors,
likelihood or blobs must be made in both `model.py` and `batch.py`** (`tests/test_batch.py` checks that they agree).

Style: plain NumPy/SciPy; **no comment lines (`#`) and no docstrings in the code**: explain things in `docs/`,
including what goes in and what comes out (with units). Configuration files (YAML) keep their comments. No new dependency without a good reason (add optional ones as extras in
`pyproject.toml`).

Reporting a problem: open an issue with the command, the full log, `olivia --version` and the configuration file.
