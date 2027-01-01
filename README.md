# Nuclida datasets

Neutron cross sections, decay data and fission yields from the major nuclear data libraries, ready to use. The cross sections
are processed with [rustjoy](https://github.com/nuclidahq/rustjoy).

You can plot this data at [data.nuclida.com](https://data.nuclida.com).

## Libraries

Cross sections:

| Library | Targets | Scripts |
|---|---|---|
| ENDF/B-VIII.1 | 558 | [pointwise](libraries/pointwise/endfbviii1.py), [groupwise](libraries/groupwise/endfbviii1.py) |
| ENDF/B-VII.1 | 423 | [pointwise](libraries/pointwise/endfbvii1.py), [groupwise](libraries/groupwise/endfbvii1.py) |
| JEFF-4.0 | 593 | [pointwise](libraries/pointwise/jeff40.py), [groupwise](libraries/groupwise/jeff40.py) |
| JEFF-3.3 | 562 | [pointwise](libraries/pointwise/jeff33.py), [groupwise](libraries/groupwise/jeff33.py) |
| TENDL-2025 | 2850 | [pointwise](libraries/pointwise/tendl2025.py), [groupwise](libraries/groupwise/tendl2025.py) |

- **Pointwise:** the full cross sections at 0, 293.6, 600 and 900 K, with a tolerance of 0.1 %.
- **Groupwise:** averages in the 1102 energy groups of UKAEA at 293.6 K, for activation and inventory calculations with
  [NIS](https://github.com/nuclidahq/nis). It also has isomer production, gas production, heating and damage.

Decay data and fission yields:

| Library | Data | Nuclides | Script |
|---|---|---|---|
| JEFF-4.0 | decay data | 3852 | [decay](libraries/decay/jeff40.py) |
| JEFF-4.0 | yields, fission by neutrons | 19 | [nfy](libraries/nfy/jeff40.py) |
| JEFF-4.0 | yields, spontaneous fission | 3 | [sfy](libraries/sfy/jeff40.py) |
| JEFF-3.3 | decay data | 3852 | [decay](libraries/decay/jeff33.py) |
| JEFF-3.3 | yields, fission by neutrons | 19 | [nfy](libraries/nfy/jeff33.py) |
| JEFF-3.3 | yields, spontaneous fission | 3 | [sfy](libraries/sfy/jeff33.py) |

These files have the values of the library, with no processing. They are checked, and written in other formats.

JEFF-3.3 and JEFF-4.0 have almost the same data here. The differences are in the decay data of 10 nuclides (Rb93, Y96, Y96m, Y99,
Tc99, Tc103, Tc108, I138, Cs142 and Am242) and in the yields of U233, U235, Pu239 and Pu241 for thermal neutrons. The yields of spontaneous fission are the same.

## Download

Get the files from the [releases page](https://github.com/nuclidahq/datasets/releases). A release has one library and one
kind of data, with one file for each temperature and format:

```
<library>-<kind>-<temperature>-v<version>-<format>.tar.gz
```

| Example | Contents |
|---|---|
| `jeff40-pointwise-293K-v1-endf.tar.gz` | ENDF-6 files, one per nuclide: `Co59.endf`, `Am242m.endf` |
| `jeff40-pointwise-293K-v1-json.tar.gz` | JSON files, one per reaction, made for the plots of data.nuclida.com |
| `jeff40-pointwise-v1-report.pdf` | for every nuclide, the results of the checks and plots of all reactions |
| `jeff40-pointwise-v1-checks.json` | the results of the checks, for programs |
| `jeff40-pointwise-v1.py` | the script that made the release |

A groupwise release has one more file, `jeff40-groupwise-293K-v1.reac.gz`: the ENDF files of all nuclides in one file, for
NIS. Unpack it with `gunzip`, and give it to NIS as the reaction data.

Decay data and fission yields have no temperature: `jeff40-decay-v1-json.tar.gz`. Their files for NIS are
`jeff40-decay-v1.dec.gz`, `jeff40-nfy-v1.nfy.gz` and `jeff40-sfy-v1.sfy.gz`.

The file names have no decimals: `293K` is 293.6 K.

Use the ENDF files for calculations and with other nuclear data tools.

The version is the version of our data, not of the library. It goes up by one when anything in the files changes. A published
release never changes: the [list of changes](CHANGES.md) has the differences between versions.

### ENDF files

The cross sections are in MF=3, as calculated by rustjoy. The header (MF=1, MT=451) has the header of the original file, the
release, the rustjoy version, and the SHA-256 of the original file.

The groupwise files also have:

| Section | Contents |
|---|---|
| MF=3, MT=203 to 207 | production of p, d, t, He3 and α |
| MF=3, MT=301 to 443 | heating (kerma), in eV barns |
| MF=3, MT=444 to 447 | damage energy, in eV barns |
| MF=10 | production of each isomer, and of each product of (n,anything), MT=5 |
| MF=33, 40 | covariances of the original file, not in groups |

Every file is checked with [endf-parserpy](https://github.com/IAEA-NDS/endf-parserpy), the ENDF-6 parser of the IAEA, with its
strict settings. The build also compares every line of data with the output of rustjoy, and stops if a value is different.

The pointwise files have no heating. None of the files have probability tables or thermal scattering data. For angular distributions and other data, use
the original evaluation.

### Checks

The report has the results of these [checks](CHECKS.md) for every nuclide. Some examples:

- No cross section is negative, and the total is the sum of its parts.
- Reactions start at the threshold that follows from their Q value.
- The cross sections stay within the limits of quantum mechanics.
- Pointwise: the Doppler broadening agrees with a separate calculation.
- Groupwise: the isomers of a reaction together are not more than the reaction.

A failed check does not stop a release. The values come from the original library, and we do not change them. Look at the
report before you use a nuclide with a failed check.

### JSON files

Pointwise:

```
jeff40-pointwise-293K-v1-json/
  270590.json        all reactions of Co59, with a reduced set of points
  270590/102.json    Co59 (n,γ), all points
```

- **Nuclide:** 10000 × Z + 10 × A + isomer. Co59 is `270590`, Am242m is `952421`.
- **Reaction:** the ENDF MT number. `1` is total, `2` elastic, `18` fission, `102` (n,γ).

```python
import json

data = json.load(open("jeff40-pointwise-293K-v1-json/270590/102.json"))
energy = data["e"]  # eV
sigma = data["v"]   # barns
```

Interpolate linearly between points. The cross section is zero outside the energy range of the file. Points that are not
needed within 0.1 % are removed.

Groupwise, one file per nuclide:

```python
import json

groups = json.load(open("jeff40-groupwise-293K-v1-json/library.json"))["groups"]  # the 1103 bounds, eV
data = json.load(open("jeff40-groupwise-293K-v1-json/270590.json"))
capture = next(x for x in data["reactions"] if x["mt"] == 102)
energy = groups[capture["first"]]  # the lower bound of the first group in "v"
sigma = capture["v"]               # barns, one value for each group
```

`first` is the number of the first group, from 0. The groups that are not in `v` are zero. `products` has the production of
isomers and residual nuclei in the same form, with `za` (1000 × Z + A) and `state`. The state is the number of the level (0 is the
ground state), but for MT=5 it is the number of the isomer. `isomer` is always the number of the isomer.

Decay data, one file per nuclide:

```python
import json

data = json.load(open("jeff40-decay-v1-json/270600.json"))  # Co60
half_life = data["half_life"]  # s, None if it is stable
photons = data["energies"]["electromagnetic"]  # eV, the mean energy for one decay. Also "light" (electrons) and "heavy"
for mode in data["modes"]:
    print(mode["rtyp"], mode["branching"], mode["q"], mode["daughter"], mode["emitted"])
```

`rtyp` is the ENDF number of the decay mode: 1 β-, 2 β+ or electron capture, 3 isomeric transition, 4 α, 5 n, 6 spontaneous
fission, 7 p. More digits are more steps: 1.5 is β- and then n. `emitted` has the n, p and α that leave. The spectra are only in
the ENDF files.

Fission yields, one file per nuclide:

```python
import json

data = json.load(open("jeff40-nfy-v1-json/922350.json"))
data["energies"]        # eV, of the neutron
data["products"]        # the numbers of the nuclides
data["independent"][0]  # the yield of each product for one fission, at the first energy
data["cumulative"][0]
```

## Process a library yourself

You need [uv](https://docs.astral.sh/uv/) and [Rust](https://rustup.rs). Clone this repository, then run the script of the
library:

```bash
uv run libraries/pointwise/jeff40.py
```

This downloads the original ENDF files, processes them, and writes the result to `build/pointwise/jeff40/release/`. It takes
about 10 minutes on 4 cores. For the groupwise data, use the script in `libraries/groupwise/`.

If you already have the original archive, put it in `build/downloads/` under the name given in the script.

The processing is the same for every library.

Pointwise:

1. Reconstruct the cross sections from the resonance parameters (NJOY RECONR).
2. Broaden them to 293.6, 600 and 900 K (NJOY BROADR). The 0 K data skips this step.
3. Check that elastic + nonelastic equals the total within 1 %, and that every reaction has the values of the original file
   over the resonances, also within 1 %.
4. Write the ENDF files, and the JSON files with fewer points.
5. Check that every ENDF file is valid ENDF-6, and has the same values as the output of rustjoy.

NJOY loses some data for a few nuclides. It is corrected here, and the header of the file says so:

- The start of (n,n') for some isomers, for example Ag118m of ENDF/B-VIII.1. MT=4 is the sum of its levels (MT=51 to 91).
- All points over the energy where a table of the original stops too early, for example Nd142 of JEFF-4.0. The table gets the
  value 0 up to the highest energy. This is also done for the groupwise data.
- Fission at high energies, if the original has more than the sum of first, second, third and fourth-chance fission, for
  example Ra223 of JEFF-4.0. MT=18 and the total have the fission of the original.
- The total at the end of the resonances, for example Sc45 of ENDF/B-VII.1. MT=1 is the sum of its parts.
- A wrong point in a reaction that is 0 in the original, for example (n,2n2α) of Cs135 of JEFF-3.3.

Some originals have no clear end of the resonances, for example Ti48 of JEFF-3.3 at 400 keV. NJOY then has other values than the
original up to the next point. They are not changed here, and the header gives the reaction and the energies.

Groupwise, with the same steps as [NIS](https://github.com/nuclidahq/nis), which come from the processing of UKAEA for
FISPACT-II:

1. Reconstruct the cross sections, and broaden them to 293.6 K (PREPRO LINEAR, RECENT, SIGMA1).
2. Calculate the production of isomers (PREPRO SIXPAK, ACTIVATE), and of the products of MT=5 from their yields.
3. Calculate the heating, the damage and the gas production (NJOY HEATR, GASPR).
4. Average everything in 1102 groups, with the weight 1/E (PREPRO GROUPIE).
5. If the total or (n,n') of the original file is not the sum of its parts within 0.5 %, use the sum. If (n,p) to (n,α) are less
   than the sum of their levels, use that sum. The header says so.
6. Write the files, and check them in the same way. Some originals have numbers in unused fields that must be 0 in ENDF-6: these
   are 0 here, and the header says where.

Decay data and fission yields:

1. Check that every ENDF file is valid ENDF-6.
2. Write one ENDF file and one JSON file for each nuclide, with the values of the original. Two decay files have a TAB in their
   description: it is a space here, because ENDF-6 does not permit it.
3. Write the file for NIS. It is the same, but in some places NIS needs 12 numbers for a discrete line where ENDF-6 permits 8:
   the 4 new numbers are 0.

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

To compare your files with a release, use `SHA256SUMS-tar`. It has the checksums of the files without gzip, because the compression
can differ between systems:

```bash
gunzip -c jeff40-pointwise-293K-v1-endf.tar.gz | sha256sum
```

## Repository

| Folder | Contents |
|---|---|
| `libraries/<kind>/` | one script per library: source, recipe and version |
| `pipeline/` | the code shared by all libraries |
| `tests/` | run with `uv run --group report pytest` |

The [release workflow](.github/workflows/release.yml) can test a release: it does everything except publish, and keeps the
files for 3 days. It does this for the pointwise data of JEFF-4.0 at each push to `main`. For the others, start it by hand on
the Actions page.

To publish new data, increase `version` in the script, test the release, and push a tag with the name of the release:

```bash
git tag jeff40-pointwise-v1
git push origin jeff40-pointwise-v1
```

The same workflow then builds the library on Linux, macOS and Windows, and publishes it if
all three give the same data. A release is made only from a tag.

## Licence

The code in this repository is under the [MIT licence](LICENSE). The data is not. It belongs to the original library:

| Library | Licence | Please cite |
|---|---|---|
| ENDF/B-VIII.1 | no licence text given by the NNDC; citation requested | [10.11578/endf/2571022](https://doi.org/10.11578/endf/2571022) |
| ENDF/B-VII.1 | no licence text given by the NNDC; citation requested | [10.1016/j.nds.2011.11.002](https://doi.org/10.1016/j.nds.2011.11.002) |
| JEFF-3.3 | [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) | cross sections [10.82555/bh7jn-rm903](https://doi.org/10.82555/bh7jn-rm903), decay data [10.82555/qfhqd-s0y84](https://doi.org/10.82555/qfhqd-s0y84), yields [10.82555/nhfqy-hvz09](https://doi.org/10.82555/nhfqy-hvz09) |
| JEFF-4.0 | [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) | cross sections [10.82555/e9ajn-a3p20](https://doi.org/10.82555/e9ajn-a3p20), decay data [10.82555/tw0c6-t1386](https://doi.org/10.82555/tw0c6-t1386), yields [10.82555/trtwt-k2828](https://doi.org/10.82555/trtwt-k2828) and [10.82555/tccek-e9s26](https://doi.org/10.82555/tccek-e9s26) |
| TENDL-2025 | no licence text found; citation requested | [10.1016/j.nds.2019.01.002](https://doi.org/10.1016/j.nds.2019.01.002) |

Each download has a `NOTICE.txt` with this information.
