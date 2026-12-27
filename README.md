# Nuclida datasets

Neutron cross sections from the major nuclear data libraries, processed with
[rustjoy](https://github.com/nuclidahq/rustjoy) and ready to use.

You can plot this data at [data.nuclida.com](https://data.nuclida.com).

## Libraries

| Library | Targets | Script |
|---|---|---|
| ENDF/B-VIII.1 | 558 | [endfbviii1.py](libraries/pointwise/endfbviii1.py) |
| JEFF-4.0 | 593 | [jeff40.py](libraries/pointwise/jeff40.py) |
| TENDL-2025 | 2850 | [tendl2025.py](libraries/pointwise/tendl2025.py) |

All data is pointwise, at 0, 293.6, 600 and 900 K, with a tolerance of 0.1 %.

## Download

Get the files from the [releases page](https://github.com/nuclidahq/datasets/releases). A release has one library, with one
file for each temperature and format:

```
<library>-pointwise-<temperature>-v<version>-<format>.tar.gz
```

| Example | Contents |
|---|---|
| `jeff40-pointwise-293K-v2-endf.tar.gz` | ENDF-6 files, one per nuclide: `Co59.endf`, `Am242m.endf` |
| `jeff40-pointwise-293K-v2-json.tar.gz` | JSON files, one per reaction, made for the plots of data.nuclida.com |
| `jeff40-pointwise-v2-report.pdf` | for every nuclide, the results of the checks and plots of all reactions |
| `jeff40-pointwise-v2-checks.json` | the results of the checks, for programs |
| `jeff40-pointwise-v2.py` | the script that made the release |

The file names have no decimals: `293K` is 293.6 K.

Use the ENDF files for calculations and with other nuclear data tools.

The version is the version of our data, not of the library. It goes up by one when anything in the files changes. A published
release never changes.

### ENDF files

These are pointwise ENDF-6 files. The cross sections are in MF=3, as calculated by rustjoy. The header (MF=1, MT=451) has
the header of the original file, the release, the rustjoy version, and the SHA-256 of the original file.

Every file is checked with [endf-parserpy](https://github.com/IAEA-NDS/endf-parserpy), the ENDF-6 parser of the IAEA, with its
strict settings. The build also compares every line of data with the output of rustjoy, and stops if a value is different.

The files have no heating, no probability tables and no thermal scattering data. For angular distributions and other data, use
the original evaluation.

### Checks

The report has the results of these [checks](CHECKS.md) for every nuclide. Some examples:

- No cross section is negative, and the total is the sum of its parts.
- Reactions start at the threshold that follows from their Q value.
- The cross sections stay within the limits of quantum mechanics.
- The Doppler broadening agrees with a separate calculation.

A failed check does not stop a release. The values come from the original library, and we do not change them. Look at the
report before you use a nuclide with a failed check.

### JSON files

```
jeff40-pointwise-293K-v2-json/
  270590.json        all reactions of Co59, with a reduced set of points
  270590/102.json    Co59 (n,γ), all points
```

- **Nuclide:** 10000 × Z + 10 × A + isomer. Co59 is `270590`, Am242m is `952421`.
- **Reaction:** the ENDF MT number. `1` is total, `2` elastic, `18` fission, `102` (n,γ).

```python
import json

data = json.load(open("jeff40-pointwise-293K-v2-json/270590/102.json"))
energy = data["e"]  # eV
sigma = data["v"]   # barns
```

Interpolate linearly between points. The cross section is zero outside the energy range of the file. Points that are not
needed within 0.1 % are removed.

## Process a library yourself

You need [uv](https://docs.astral.sh/uv/) and [Rust](https://rustup.rs). Clone this repository, then run the script of the
library:

```bash
uv run libraries/pointwise/jeff40.py
```

This downloads the original ENDF files, processes them, and writes the result to `build/pointwise/jeff40/release/`. It takes
about 10 minutes on 4 cores.

If you already have the original archive, put it in `build/downloads/` under the name given in the script.

The processing is the same for every library:

1. Reconstruct the cross sections from the resonance parameters (NJOY RECONR).
2. Broaden them to 293.6, 600 and 900 K (NJOY BROADR). The 0 K data skips this step.
3. Check that elastic + nonelastic equals the total within 1 %.
4. Write the ENDF files, and the JSON files with fewer points.
5. Check that every ENDF file is valid ENDF-6, and has the same values as the output of rustjoy.

NJOY loses the start of (n,n') for a few isomers, for example Ag118m of ENDF/B-VIII.1. In these files, MT=4 is the sum of its
levels (MT=51 to 91), and the header says so.

The script stops if any nuclide fails or is missing.

To make the report, you also need LaTeX (`pdflatex`):

```bash
uv run --group report python -m pipeline.report build/pointwise/jeff40/release
```

## Reproducibility

Everything that has an effect on the data is fixed:

- **Original files:** the script has their address and SHA-256. It stops if the file is different.
- **rustjoy:** `uv.lock` has its version and SHA-256. uv builds it from source with the `pure-libm` option, so that it gives
  the same results on Linux, macOS and Windows.
- **Settings:** they are all in the script of the library.

Each download has a `library.json` with this information, and a copy of the script. The code of a release is at the Git tag
with the same name.

To compare your files with a release, use `SHA256SUMS-tar`. It has the checksums of the `.tar` files, because the compression
can differ between systems:

```bash
gunzip -c jeff40-pointwise-293K-v2-endf.tar.gz | sha256sum
```

## Repository

| Folder | Contents |
|---|---|
| `libraries/pointwise/` | one script per library: source, recipe and version |
| `pipeline/` | the code shared by all libraries |
| `tests/` | run with `uv run --group report pytest` |

The [release workflow](.github/workflows/release.yml) can test a release: it does everything except publish, and keeps the
files for 3 days. It does this for JEFF-4.0 at each push to `main`. For the other libraries, start it by hand on the Actions
page.

To publish new data, increase `version` in the script, test the release, and push a tag with the name of the release:

```bash
git tag jeff40-pointwise-v2
git push origin jeff40-pointwise-v2
```

The same workflow then builds the library on Linux, macOS and Windows, and publishes it if
all three give the same data. A release is made only from a tag.

## Licence

The code in this repository is under the [MIT licence](LICENSE). The data is not. It belongs to the original library:

| Library | Licence | Please cite |
|---|---|---|
| ENDF/B-VIII.1 | no licence text given by the NNDC; citation requested | [10.11578/endf/2571022](https://doi.org/10.11578/endf/2571022) |
| JEFF-4.0 | [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) | [10.82555/e9ajn-a3p20](https://doi.org/10.82555/e9ajn-a3p20) |
| TENDL-2025 | no licence text found; citation requested | [10.1016/j.nds.2019.01.002](https://doi.org/10.1016/j.nds.2019.01.002) |

Each download has a `NOTICE.txt` with this information.
