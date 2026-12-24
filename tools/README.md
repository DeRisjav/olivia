# Tools

Scripts that are not part of the installed package. Run them from a clone of the repository.

| script | purpose | needs |
|---|---|---|
| `gen_api_docs.py` | regenerate `docs/api-reference.md` from the code (an index of modules, classes and function signatures): `python tools/gen_api_docs.py`. With `--check` it only reports whether the file is out of date (the tests use this) | Python only |
