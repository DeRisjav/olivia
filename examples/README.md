# Examples

| File | Description |
|---|---|
| `config_template.yaml` | Every configuration key with its default and a one-line comment. Copy it to start a new star from scratch |
| `HD111232/config.yaml` | A giant planet plus an outer Brown Dwarf around a G Dwarf, two RV instruments |
| `HD125612/config.yaml` | Three planets around a G Dwarf, the innermost one fitted as RV-only |

The two star configurations are the `config_used.yaml` files of the fits shown in
[docs/examples.md](../docs/examples.md), with machine-specific paths removed and the newer `auto_*` keys added at
their defaults. The `planets:` entries hold the MAP solutions of those fits, so a new fit starts close to the answer.

To use one, put it in a folder together with the star's RV file (named as in `data.rv`) and run:

```bash
olivia check config.yaml
olivia fit config.yaml
```

The RV files are not included. The data folders (Hipparcos IAD, Gaia DR4 epochs, HGCA) are taken from the settings
file written by `olivia settings` (see [docs/installation.md](../docs/installation.md)).
