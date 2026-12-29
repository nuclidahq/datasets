"""
The report of the decay data (a table with all the nuclides) and of the fission yields (plots). report.py starts it, and has the
parts that are the same for all the reports.
"""

import json
import tarfile
import tempfile
from itertools import groupby
from pathlib import Path

import numpy as np

from .checks import check_release
from .pointwise import SYMBOLS, nuclide
from .report import (
    COLORS,
    GRID,
    PAGE,
    STYLE,
    PdfPages,
    add_sums,
    description,
    frame,
    kind_of,
    latex,
    plt,
    save_checks,
    summary,
    table_of_checks,
    tex,
)
from .tape_checks import SUITES

MODES = {1: "β-", 2: "β+/EC", 3: "IT", 4: "α", 5: "n", 6: "SF", 7: "p"}
UNITS = [("y", 365.25 * 86400), ("d", 86400), ("h", 3600), ("min", 60), ("s", 1), ("ms", 1e-3), ("μs", 1e-6), ("ns", 1e-9)]
LOWEST = 1e-6  # of the yields in a plot


def contents(path: Path):
    """(ZAI, its JSON file) of each nuclide of an archive"""
    with tarfile.open(path, "r|gz") as archive:
        for member in archive:
            zai = Path(member.name).stem
            if zai.isdigit():
                yield int(zai), json.load(archive.extractfile(member))


# ---------- decay data ----------

def time(seconds: float | None) -> str:
    if seconds is None:
        return "stable"
    name, unit = next((x for x in UNITS if seconds >= x[1]), UNITS[-1])
    return f"{seconds / unit:.5g} {name}"


def mode(rtyp: float) -> str:
    """1.5 is β- and then n"""
    first, others = f"{rtyp:.6f}".split(".")
    return " ".join(MODES.get(int(x), "γ" if x == "0" else "?") for x in [first, *others.rstrip("0")])


def decay_table(data: dict[int, dict], checks: dict) -> str:
    rows = []
    for z, group in groupby(sorted(data.items()), lambda x: x[0] // 10000):
        for k, (zai, x) in enumerate(group):
            name = nuclide(zai // 10, zai % 10)
            mark = rf"\pdfbookmark[1]{{{SYMBOLS[z]}}}{{Z{z}}}" if k == 0 else ""
            modes = ", ".join(rf"{tex(mode(m['rtyp']))} {tex(f'{100 * m['branching']:.4g} %')}"
                              + (f" ({nuclide(m['daughter'] // 10, m['daughter'] % 10)})" if m["daughter"] else "") for m in x["modes"])
            problems = [text for found in checks[name].values() for text in found or []]
            shown = rf"\bad{{{name}}}" if problems else name
            # a stable nuclide has no modes, and LaTeX does not permit a new line at the start
            modes = r"\newline ".join([modes] * bool(modes) + [rf"\bad{{{tex(text)}}}" for text in problems])
            energies = " & ".join(f"{v / 1e3:.5g}" for v in (x["energies"][k] for k in ("light", "electromagnetic", "heavy")))
            rows.append(rf"\leavevmode{mark}\hypertarget{{{name}}}{{{shown}}} & {tex(time(x['half_life']))} & {modes} & {energies} \\")
    return rf"""\clearpage\fancyhead[L]{{\large\bfseries Nuclides}}\pdfbookmark[0]{{Nuclides}}{{nuclides}}
{{\footnotesize\begin{{longtable}}{{@{{}}p{{16mm}}p{{24mm}}>{{\raggedright}}p{{76mm}}rrr@{{}}}}
& & & \multicolumn{{3}}{{c}}{{Mean energy for one decay (keV)}} \\
Nuclide & Half-life & Decay modes (daughter) & Electrons & Photons & Heavy \\ \hline\endhead
{chr(10).join(rows)}
\end{{longtable}}}}"""


# ---------- fission yields ----------

def sums(places: list[int], values: list[float]) -> tuple[np.ndarray, np.ndarray]:
    """the sum of the yields for each A or Z"""
    found = np.bincount(places, values)
    x = np.arange(len(found))
    return x, np.where(found >= LOWEST, found, np.nan)


def energy_name(e: float) -> str:
    return f"{e / 1e6:g} MeV" if e >= 1e5 else f"{e:g} eV" if e else "spontaneous fission"


def draw_yields(path: Path, data: dict[int, dict]):
    """one page for each nuclide: the yield for each mass number, and for each element"""
    with plt.rc_context(STYLE), PdfPages(path, metadata={"CreationDate": None}) as file:
        for _, x in sorted(data.items()):
            figure, axes = plt.subplots(3, 1, figsize=PAGE)
            figure.subplots_adjust(left=0.085, right=0.985, top=0.975, bottom=0.05, hspace=0.3)
            mass, charge = ([p // 10 % 1000 for p in x["products"]], [p // 10000 for p in x["products"]])
            for ax, places, scale, title, axis in zip(axes, (mass, mass, charge), ("linear", "log", "log"),
                                                      ("Yield by mass", "Yield by mass, logarithmic", "Yield by element"),
                                                      ("Mass number A", "Mass number A", "Atomic number Z")):
                # another type of line after the last colour
                styles = ((color, line) for line in ("-", "--", ":") for color in COLORS)
                for (color, line), e, values in zip(styles, x["energies"], x["independent"]):
                    ax.plot(*sums(places, values), color=color, linestyle=line, linewidth=0.9, marker=".", markersize=2.5, label=energy_name(e))
                ax.set_yscale(scale)
                ax.set_xlabel(axis)
                ax.set_ylabel("Independent yield for one fission")
                ax.set_title(title, loc="left")
                ax.grid(color=GRID, linewidth=0.4)
                ax.set_axisbelow(True)
                ax.legend(loc="upper right", frameon=False)
            file.savefig(figure)
            plt.close(figure)


def yield_pages(data: dict[int, dict], checks: dict, suite: list) -> str:
    body = []
    for page, zai in enumerate(sorted(data), 1):
        name = nuclide(zai // 10, zai % 10)
        body.append(rf"\nuclide{{{name}}}{{\hypertarget{{{name}}}{{}}\pdfbookmark[0]{{{name}}}{{N{zai}}}}}")
        body += [table_of_checks(checks[name], suite), rf"\sheet{{plots.pdf}}{{{page}}}"]
    return "\n".join(body)


ABOUT = {
    "decay": ("Radioactive decay data", r"""The report has the results of the checks, and a table with all the nuclides. A nuclide in
red has a failed check. EC is electron capture, IT an isomeric transition, and SF spontaneous fission. The mean energies are those of
the electrons, of the photons, and of the heavy particles. The spectra are only in the ENDF files."""),
    "nfy": ("Fission yields, for fission by neutrons", r"""Each nuclide has the results of the checks of its file, and plots of its
independent yields."""),
    "sfy": ("Fission yields, for spontaneous fission", r"""Each nuclide has the results of the checks of its file, and plots of its
independent yields.""")}


def make(release: Path) -> Path:
    archive, = release.glob("*-json.tar.gz")
    endf, = release.glob("*-endf.tar.gz")
    info = description(archive)
    kind = kind_of(info)
    suite = SUITES[kind]
    checks = check_release({None: endf}, suite)
    save_checks(release, info, suite, checks)
    data = dict(contents(archive))
    if sorted(data) != info["targets"]:
        raise SystemExit("some nuclides are missing")
    checks = {name: checks[name] for name in (nuclide(zai // 10, zai % 10) for zai in sorted(data))}
    output = release.resolve() / f"{info['release']}-report.pdf"
    with tempfile.TemporaryDirectory(dir=release.parent) as folder:
        folder = Path(folder)
        if kind == "decay":
            body = decay_table(data, checks)
        else:
            draw_yields(folder / "plots.pdf", data)
            body = yield_pages(data, checks, suite.checks)
        title, about = ABOUT[kind]
        latex(folder, frame(info, title, about, len(data), [], summary(checks, suite.checks), body), output)
    add_sums(release)
    return output
