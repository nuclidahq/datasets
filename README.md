# Nuclida datasets

Neutron cross sections from the major nuclear data libraries, processed with
[rustjoy](https://github.com/nuclidahq/rustjoy) and ready to use.

You can plot this data at [data.nuclida.com](https://data.nuclida.com).

## Libraries

| Library | Targets | Script |
|---|---|---|
| ENDF/B-VIII.1 | 558 | [endfbviii1.py](libraries/endfbviii1.py) |
| JEFF-4.0 | 593 | [jeff40.py](libraries/jeff40.py) |

All data is pointwise at 293.6 K, with a tolerance of 0.1 %.

## Download

Get the files from the [releases page](https://github.com/nuclidahq/datasets/releases). Each library is one `.tar.gz` file:

```
endfbviii1/
  NOTICE.txt         origin, licence and citation of the data
  library.json       name, targets, source and processing details
  270590.json        all reactions of Co59, for plotting
  270590/102.json    Co59 (n,γ), all points
```

Files are named by nuclide and reaction:

- **Nuclide:** 10000 × Z + 10 × A + isomer. Co59 is `270590`, Am242m is `952421`.
- **Reaction:** the ENDF MT number. `1` is total, `2` elastic, `18` fission, `102` (n,γ).

To read a cross section in Python:

```python
import json

data = json.load(open("endfbviii1/270590/102.json"))
energy = data["e"]  # eV
sigma = data["v"]   # barns
```

Interpolate linearly between points. The cross section is zero outside the energy range of the file.

The files for plotting (`270590.json`) hold a reduced set of points for large reactions. Use the files in the folder for
calculations.

## Process a library yourself

Install [uv](https://docs.astral.sh/uv/), clone this repository, then run the script of the library:

```bash
uv run libraries/endfbviii1.py
```

This downloads the ENDF files, processes them, and writes the result to `build/endfbviii1/release/`. It takes a few minutes
on a laptop.

If you already have the ENDF archive, put it in `build/downloads/` under the name given in the script. It must be the same
file: the script checks its SHA-256.

The processing is the same for every library:

1. Reconstruct the cross sections from the resonance parameters (NJOY RECONR).
2. Broaden them to 293.6 K (NJOY BROADR).
3. Remove points that are not needed within 0.1 %.
4. Check that elastic + nonelastic equals the total within 1 %.

The script stops if any nuclide fails or is missing. The versions of rustjoy and its dependencies are fixed in `uv.lock`.

## Repository

| Folder | Contents |
|---|---|
| `libraries/` | one script per library: source, recipe and version |
| `pipeline/` | the code shared by all libraries |
| `tests/` | run with `uv run pytest` |

To publish new data, increase `version` in the script and run the
[release workflow](.github/workflows/release.yml).

## Licence

The code in this repository is under the [MIT licence](LICENSE). The data is not. It belongs to the original library:

| Library | Licence | Please cite |
|---|---|---|
| ENDF/B-VIII.1 | no licence text given by the NNDC; citation requested | [10.11578/endf/2571022](https://doi.org/10.11578/endf/2571022) |
| JEFF-4.0 | [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) | [10.82555/e9ajn-a3p20](https://doi.org/10.82555/e9ajn-a3p20) |

Each download has a `NOTICE.txt` with this information.
