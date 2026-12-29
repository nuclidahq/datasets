"""
The report of a release, as one PDF: for each nuclide the checks of its ENDF files (checks.py), and plots of all its reactions
at all the temperatures.

    uv run --group report python -m pipeline.report build/pointwise/jeff40/release

This is the same for a groupwise release, which has other checks (group_checks.py), and also plots of its gas production,
heating, damage and isomers. The reports of the decay data and the fission yields are in tape_report.py.

matplotlib draws the plots from the JSON files of the release, and LaTeX (pdflatex) makes the document. The result is
<release>-report.pdf in the folder of the release. <release>-checks.json has the results of the checks: "passed", "-" if the
check is not for the nuclide, or a list of the problems. Their checksums are added to SHA256SUMS.
"""

import json
import os
import subprocess
import sys
import tarfile
import tempfile
from concurrent.futures import ProcessPoolExecutor
from dataclasses import dataclass
from itertools import accumulate, batched, groupby
from pathlib import Path

import matplotlib
import numpy as np

from . import tape_checks
from .build import write_sums
from .checks import CHECKS, POINTWISE, Suite, check_release
from .download import sha256
from .group_checks import GROUPWISE
from .groupwise import ANYTHING_MT, GROUPS
from .pointwise import LEVELS, PRODUCTS, REACTIONS, SYMBOLS, dump, nuclide, overview, value_at

matplotlib.use("pdf")
from matplotlib import pyplot as plt  # noqa: E402
from matplotlib.backends.backend_pdf import PdfPages  # noqa: E402
from matplotlib.ticker import LogLocator, NullFormatter  # noqa: E402

PAGE = 7.1, 9.3  # inches
ROWS, COLUMNS = 3, 2
CURVES = 8  # in one plot
# groupwise: the gas production, the heating (kerma), the heating of some reactions, and the damage
PRODUCTION, KERMA, KERMA_PARTS, DAMAGE = set(range(203, 208)), {301, 302, 303, 442, 443}, {304, 318, 401, 403, 407}, set(range(444, 448))
INTERVALS = 350  # of the energy: enough for the width of one plot in print
LOW = 1e3  # eV. A reaction that starts below it is on a logarithmic energy axis
DECADES = {"log": 12, "linear": 7}  # of the cross section in a plot, for each type of energy axis
SAME = 0.01  # two temperatures have one plot if the largest difference is not more than this part of the highest value
BATCH = 20  # nuclides in one file of plots
PROBLEMS = 3  # of one check, in the PDF: the file with the checks has all of them

INK, MUTED, GRID = "#191919", "#666666", "#e3e3e3"
COLORS = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
# the same colour for these reactions in all the plots
FIXED = {1: INK, 2: COLORS[0], 3: COLORS[6], 18: COLORS[7], 102: COLORS[5]}
FREE = [color for color in COLORS if color not in FIXED.values()] + ["#8c6239", "#7a8b99", "#00a3c4", "#b5179e"]

SUITES = {"pointwise": POINTWISE, "groupwise": GROUPWISE}
NAMES = {1: "total", 2: "elastic", 3: "nonelastic", 4: "(n,n')", 18: "fission", 19: "(n,f)", 20: "(n,nf)", 21: "(n,2nf)",
         38: "(n,3nf)", 5: "(n,anything)", 203: "p", 204: "d", 205: "t", 206: "h", 207: "α",
         301: "total", 302: "elastic", 303: "nonelastic", 304: "(n,n')", 318: "fission", 401: "(n,γ) to (n,α), MT=102 to 120",
         403: "(n,p)", 407: "(n,α)", 442: "photons", 443: "kinematic limit", 444: "total", 445: "elastic", 446: "(n,n')",
         447: "MT=102 to 120", **{mt: f"(n,{x})" for mt, x in PRODUCTS.items()}}


# ---------- read the release ----------

@dataclass
class Plot:
    title: str
    axis: str  # of the energy: log or linear
    curves: dict  # {MT: (energies, values)}
    top: float = 0  # the highest and the lowest value, the same for the plots of all the temperatures
    bottom: float = 0
    unit: str = "Cross section (b)"


def targets(path: Path):
    """(ZAI, {MT: (energies, values)}) of each target in an archive with JSON files, one by one. For the levels of (n,n')
    all the points, and for the other reactions the overview"""
    with tarfile.open(path, "r|gz") as archive:
        members = ((member.name.split("/")[1:], member) for member in archive)
        for zai, group in groupby(members, lambda x: x[0][0].removesuffix(".json")):
            if not zai.isdigit():
                continue
            curves = {}
            for name, member in group:
                if len(name) == 1:
                    listing = json.load(archive.extractfile(member))
                    curves = {int(mt): (np.array(x["e"]), np.array(x["v"])) for mt, x in listing.items() if "e" in x}
                elif int(name[1].removesuffix(".json")) in LEVELS:
                    x = json.load(archive.extractfile(member))
                    curves[int(name[1].removesuffix(".json"))] = np.array(x["e"]), np.array(x["v"])
            yield int(zai), dict(sorted(curves.items()))


def description(path: Path) -> dict:
    """library.json of an archive"""
    with tarfile.open(path, "r|gz") as archive:
        return next(json.load(archive.extractfile(x)) for x in archive if x.name.endswith("/library.json"))


def kind_of(info: dict) -> str:
    """pointwise or groupwise, from the name of the release"""
    return info["release"].split("-")[-2]


def steps(first: int, values: list, bounds: list[float]):
    """(energies, values) of the line of a histogram"""
    return np.repeat(bounds[first:first + len(values) + 1], 2)[1:-1], np.repeat(np.array(values, float), 2)


def group_targets(path: Path, bounds: list[float]):
    """(ZAI, {MT: (energies, values)}) of each target in a groupwise archive, one by one. The production of an isomer has its
    name in place of MT. Not the products of MT=5: there are too many"""
    with tarfile.open(path, "r|gz") as archive:
        for member in archive:
            zai = Path(member.name).stem
            if not zai.isdigit():
                continue
            found = json.load(archive.extractfile(member))
            curves = {x["mt"]: steps(x["first"], x["v"], bounds) for x in found["reactions"]}
            for x in found["products"]:
                if x["mt"] != ANYTHING_MT:
                    curves[f"{NAMES.get(x['mt'], x['mt'])} {nuclide(x['za'], 0)}, level {x['state']}"] = steps(x["first"], x["v"], bounds)
            yield int(zai), curves


# ---------- the plots of one nuclide ----------

def look_the_same(one: dict, two: dict) -> bool:
    """if one cannot see a difference between the curves of two temperatures"""
    if one.keys() != two.keys():
        return False
    for mt, (e, v) in one.items():
        x = np.union1d(e, two[mt][0])
        if np.abs(value_at(x, e, v) - value_at(x, *two[mt])).max() > SAME * v.max():
            return False
    return True


def plots(data: dict) -> list[Plot]:
    """the plots of {temperature: {MT: (energies, values)}}"""
    found = []
    for name, wanted in (
            ("Reactions at all energies", lambda mt, low: mt not in LEVELS and low),
            ("Threshold reactions", lambda mt, low: mt not in LEVELS and not low),
            ("Levels of (n,n')", lambda mt, low: mt in LEVELS)):
        parts = {t: {mt: x for mt, x in curves.items() if wanted(mt, x[0][0] < LOW)} for t, curves in data.items()}
        size = len(LEVELS) if name.startswith("Levels") else CURVES
        names = sorted(set().union(*parts.values()))
        for some in batched(names, size):
            same = []  # [temperatures, curves]
            for t, curves in parts.items():
                curves = {mt: curves[mt] for mt in some if mt in curves}
                for temperatures, others in same:
                    if look_the_same(curves, others):
                        temperatures.append(t)
                        break
                else:
                    same.append(([t], curves))
            values = [v[v > 0] for _, curves in same for _, v in curves.values()]
            axis = "log" if min(e[0] for _, curves in same for e, _ in curves.values()) < LOW else "linear"
            top = max(v.max() for v in values)
            bottom = max(min(v.min() for v in values), top / 10.0 ** DECADES[axis])
            found += [Plot(f"{name}, {', '.join(f'{t:g}' for t in temperatures)} K", axis, curves, top, bottom)
                      for temperatures, curves in same if curves]
    return found


def group_plots(data: dict) -> list[Plot]:
    """the plots of a groupwise release: {temperature: {MT or name: (energies, values)}} with one temperature"""
    ((t, curves),) = data.items()
    found = plots({t: {mt: x for mt, x in curves.items() if mt in REACTIONS | {ANYTHING_MT}}})
    for title, unit, wanted in (
            ("Gas production", "Cross section (b)", lambda mt: mt in PRODUCTION),
            ("Heating (kerma)", "Heating (eV b)", lambda mt: mt in KERMA),
            ("Heating (kerma) of some reactions", "Heating (eV b)", lambda mt: mt in KERMA_PARTS),
            ("Damage", "Damage energy (eV b)", lambda mt: mt in DAMAGE),
            ("Production of isomers", "Cross section (b)", lambda mt: isinstance(mt, str))):
        # a negative heating has no place on a logarithmic axis
        names = [mt for mt in curves if wanted(mt) and (curves[mt][1] > 0).any()]
        for some in batched(names, 6 if title == "Production of isomers" else CURVES):  # these have long names
            part = {mt: curves[mt] for mt in some}
            values = [v[v > 0] for _, v in part.values()]
            axis = "log" if min(e[0] for e, _ in part.values()) < LOW else "linear"
            top = max(v.max() for v in values)
            bottom = max(min(v.min() for v in values), top / 10.0 ** DECADES[axis])
            found.append(Plot(f"{title}, {t:g} K", axis, part, top, bottom, unit))
    return found


def reduce(e, v):
    """only the points that one can see"""
    if len(e) <= 2 * INTERVALS:
        return e, v
    keep = overview(e, v, INTERVALS)
    return e[keep], v[keep]


def draw(axes, plot: Plot, reduced=True):
    levels = LEVELS >= plot.curves.keys()
    log = plot.axis == "log"
    free = iter(FREE)
    for k, (mt, (e, v)) in enumerate(plot.curves.items()):
        e, v = reduce(e, v) if reduced else (e, v)
        style = dict(linewidth=0.45 if log else 0.8, linestyle="-")
        if levels:
            shade = 0.25 + 0.75 * (90 - mt) / 39
            style |= dict(color=(COLORS[1] if mt == 91 else plt.cm.Blues(shade)), linewidth=0.5 if mt < 91 else 0.9)
        else:
            style |= dict(color=FIXED.get(mt) or next(free), linestyle="--" if mt == 3 else "-",
                          label=NAMES.get(mt, mt if isinstance(mt, str) else f"MT={mt}"))
        axes.plot(e if log else e / 1e6, np.where(v > 0, v, np.nan), **style)
    if levels:
        count = len(plot.curves.keys() - {91})
        if count:
            axes.plot([], [], color=plt.cm.Blues(0.75), linewidth=0.7, label=f"MT={min(plot.curves)} to "
                      f"{max(plot.curves.keys() - {91})} (dark: low levels)")
        if 91 in plot.curves:
            axes.plot([], [], color=COLORS[1], linewidth=0.9, label="continuum (MT=91)")
    axes.set_yscale("log")
    axes.set_ylim(plot.bottom / 2, plot.top * 2)
    if log:
        axes.set_xscale("log")
        axes.xaxis.set_major_locator(LogLocator(numticks=8))
    axes.set_xlabel("Energy (eV)" if log else "Energy (MeV)")
    axes.set_ylabel(plot.unit)
    axes.set_title(plot.title, loc="left")
    axes.grid(color=GRID, linewidth=0.4)
    axes.xaxis.set_minor_formatter(NullFormatter())
    axes.yaxis.set_minor_formatter(NullFormatter())
    axes.set_axisbelow(True)
    axes.legend(loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=2 if any(isinstance(mt, str) for mt in plot.curves) else 4, frameon=False, handlelength=1.6, columnspacing=1.2,
                borderaxespad=0)


STYLE = {
    "font.family": "STIXGeneral", "mathtext.fontset": "stix", "font.size": 7.5, "axes.titlesize": 8, "axes.labelsize": 7.5,
    "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 6.5, "axes.linewidth": 0.5, "axes.edgecolor": INK,
    "text.color": INK, "axes.labelcolor": INK, "xtick.direction": "in", "ytick.direction": "in", "xtick.top": True,
    "ytick.right": True, "xtick.major.width": 0.5, "ytick.major.width": 0.5, "xtick.minor.width": 0.3,
    "ytick.minor.width": 0.3, "xtick.major.size": 3, "ytick.major.size": 3, "xtick.minor.size": 1.5, "ytick.minor.size": 1.5,
    "pdf.fonttype": 42, "path.simplify": True, "path.simplify_threshold": 0.2}


def draw_batch(path: Path, batch: list, kind: str = "pointwise") -> list[tuple[int, int]]:
    """the plots of some nuclides, as the pages of one PDF file: (ZAI, number of pages) of each nuclide"""
    pages = []
    with plt.rc_context(STYLE), PdfPages(path, metadata={"CreationDate": None}) as file:
        for zai, data in batch:
            sheets = list(batched(group_plots(data) if kind == "groupwise" else plots(data), ROWS * COLUMNS))
            for sheet in sheets:
                figure, axes = plt.subplots(ROWS, COLUMNS, figsize=PAGE)
                figure.subplots_adjust(left=0.075, right=0.985, top=0.975, bottom=0.075, wspace=0.2, hspace=0.5)
                for ax, plot in zip(axes.flat, sheet):
                    draw(ax, plot, reduced=kind == "pointwise")
                for ax in axes.flat[len(sheet):]:
                    ax.remove()
                file.savefig(figure)
                plt.close(figure)
            pages.append((zai, len(sheets)))
    return pages


# ---------- the document ----------

def tex(text) -> str:
    """text for LaTeX"""
    special = {"\\": r"\textbackslash{}", "~": r"\textasciitilde{}", "^": r"\textasciicircum{}", "π": r"$\pi$", "ƛ": r"$\bar\lambda$",
               "α": r"$\alpha$", "β": r"$\beta$", "μ": r"$\mu$", "γ": r"$\gamma$", "²": r"\textsuperscript{2}"}
    return "".join(special.get(c, f"\\{c}" if c in "&%$#_{}" else c) for c in str(text))


def link(name: str) -> str:
    return rf"\hyperlink{{{name}}}{{{name}}}"


def summary(checks: dict[str, dict], suite=CHECKS) -> str:
    """what the checks are, with the number of nuclides that passed and failed, and the nuclides that failed"""
    rows, failed = [], []
    for group, members in groupby(suite, lambda check: check.group):
        rows.append(rf"\multicolumn{{5}}{{@{{}}l}}{{\rule{{0pt}}{{12pt}}\bfseries {group}}} \\*")
        for check in members:
            results = [found[check.id] for found in checks.values()]
            bad = [name for name, found in checks.items() if found[check.id]]
            rows.append(rf"{tex(check.name)} & {tex(check.text)} & {sum(x == [] for x in results)} & "
                        rf"{rf'\bad{{{len(bad)}}}' if bad else 0} & {sum(x is None for x in results)} \\")
            if bad:
                failed.append(rf"\textbf{{{tex(check.name)}}} ({len(bad)}): {', '.join(map(link, bad))}\par\vspace{{4pt}}")
    return rf"""\clearpage\fancyhead[L]{{\large\bfseries Checks}}\pdfbookmark[0]{{Checks}}{{checks}}
Each nuclide has these checks of its ENDF files. The data comes from the original library: a failed
check usually shows a problem of the original evaluation, and the data is not changed. A check with a limit is a warning
to look at the data, and not a proof of an error.\par\vspace{{2mm}}
{{\footnotesize\begin{{longtable}}{{@{{}}>{{\raggedright}}p{{38mm}}>{{\raggedright}}p{{95mm}}rrr@{{}}}}
& & Passed & Failed & Not used \\ \hline\endhead
{chr(10).join(rows)}
\end{{longtable}}}}
\clearpage\fancyhead[L]{{\large\bfseries Failed checks}}\pdfbookmark[0]{{Failed checks}}{{failed}}
{sum(not any(found.values()) for found in checks.values())} of {len(checks)} nuclides have no failed check.\par\vspace{{3mm}}
{{\small\raggedright {chr(10).join(failed)}\par}}"""


def table_of_checks(found: dict, suite=CHECKS) -> str:
    """the results of the checks of one nuclide"""
    rows = []
    for group, members in groupby(suite, lambda check: check.group):
        rows.append(rf"\multicolumn{{3}}{{@{{}}l}}{{\rule{{0pt}}{{12pt}}\bfseries {group}}} \\")
        for check in members:
            problems = found[check.id]
            result = "not used" if problems is None else r"\bad{failed}" if problems else r"\good{passed}"
            more = [f"and {len(problems) - PROBLEMS} more"] if problems and len(problems) > PROBLEMS else []
            text = r"\newline ".join(tex(x if len(x) < 150 else x[:150] + "...") for x in [*(problems or [])[:PROBLEMS], *more])
            rows.append(rf"{tex(check.name)} & {result} & {text} \\")
    return "\n".join([r"\footnotesize\begin{tabular}{@{}p{48mm}p{16mm}>{\raggedright\arraybackslash}p{108mm}@{}}", *rows,
                      r"\end{tabular}\par\normalsize"])


def document(info: dict, temperatures: list[float], files: list[tuple[str, list[tuple[int, int]]]], checks: dict) -> str:
    """the LaTeX document for cross sections: a title page, the summary of the checks, an index of the nuclides, and for each
    nuclide its checks and plots"""
    suite = SUITES[kind_of(info)].checks
    pages = []  # (ZAI, file, first page, number of pages)
    for file, found in files:
        starts = accumulate((count for _, count in found), initial=1)
        pages += [(zai, file, start, count) for (zai, count), start in zip(found, starts)]
    pages.sort()
    zais = [zai for zai, *_ in pages]
    index = "\n".join(
        rf"\item[{SYMBOLS[z]}] " + " ".join(rf"\hyperlink{{{name}}}{{{name[len(SYMBOLS[z]):]}}}" for name in (nuclide(zai // 10, zai % 10) for zai in group))
        for z, group in groupby(zais, lambda zai: zai // 10000))
    body, element = [], None
    for zai, file, start, count in pages:
        name, marks = nuclide(zai // 10, zai % 10), ""
        if zai // 10000 != element:
            element = zai // 10000
            marks = rf"\pdfbookmark[0]{{{SYMBOLS[element]}}}{{Z{element}}}"
        marks += rf"\hypertarget{{{name}}}{{}}\pdfbookmark[1]{{{name}}}{{N{zai}}}"
        body.append(rf"\nuclide{{{name}}}{{{marks}}}" + "\n" + table_of_checks(checks[name], suite))
        body += [rf"\sheet{{{file}}}{{{page}}}" for page in range(start, start + count)]
    title, about = {
        "pointwise": ("Pointwise neutron cross sections", r"""Temperatures have one plot together if the difference is less than 1\,\% of the
highest value. A plot has a reduced set of points, and very small values are not shown: for calculations, use the ENDF files."""),
        "groupwise": (f"Neutron cross sections in {GROUPS} groups", r"""There are also plots of the heating (kerma), the damage, the gas
production and the isomers. The products of (n,anything), MT=5, have no plot. Very small values are not shown: for calculations, use
the ENDF files. The number of a level is 0 for the ground state.""")}[kind_of(info)]
    checks = {nuclide(zai // 10, zai % 10): checks[nuclide(zai // 10, zai % 10)] for zai in zais}  # in the order of the pages
    about = f"""Each nuclide has the results of the checks of its files, and plots of all its reactions. {about}
In the names of the reactions, h is a \\textsuperscript{{3}}He nucleus."""
    return frame(info, title, about, len(zais), temperatures, summary(checks, suite), rf"""\clearpage\fancyhead[L]{{\large\bfseries Nuclides}}
\pdfbookmark[0]{{Nuclides}}{{index}}
\begin{{multicols}}{{2}}\small\raggedright
\begin{{list}}{{}}{{\setlength{{\labelwidth}}{{6mm}}\setlength{{\leftmargin}}{{8mm}}\setlength{{\itemsep}}{{1pt}}\setlength{{\parsep}}{{0pt}}\renewcommand{{\makelabel}}[1]{{\bfseries #1\hfil}}}}
{index}
\end{{list}}
\end{{multicols}}
{chr(10).join(body)}""")


def frame(info: dict, title: str, about: str, count: int, temperatures: list[float], checks: str, body: str) -> str:
    """a LaTeX document: a title page, the summary of the checks, and the body"""
    kelvin = ", ".join(f"{t:g}" for t in temperatures)
    tools = info.get("rustjoy")  # not if there is no processing
    facts = {
        "Release": rf"\url{{https://github.com/nuclidahq/datasets/releases/tag/{info['release']}}}",
        "Nuclides": count, **({"Temperatures": f"{kelvin} K"} if kelvin else {}),
        "Original files": rf"\url{{{info['source']['url']}}}", "SHA-256": rf"\path{{{info['source']['sha256']}}}",
        **({"Processing": f"rustjoy {tools['version']} ({', '.join(tools['features'])})",
            "SHA-256 of rustjoy": rf"\path{{{tools['sha256']}}}"} if tools else {}),
        "Citation": tex(info["citation"]), "Licence of the original data": tex(info["licence"])}
    table = "\n".join(rf"{key} & {value} \\[4pt]" for key, value in facts.items())
    return rf"""\documentclass[10pt,a4paper]{{article}}
\usepackage[T1]{{fontenc}}
\usepackage[utf8]{{inputenc}}
\usepackage{{mathptmx}}\renewcommand{{\ttdefault}}{{lmtt}}
\usepackage[a4paper,left=15mm,right=15mm,top=22mm,bottom=15mm,headsep=5mm,footskip=8mm]{{geometry}}
\usepackage{{graphicx,fancyhdr,multicol,array,longtable,xcolor}}
\usepackage[hyphens]{{url}}
\usepackage[hidelinks,bookmarksopen=false,pdftitle={{{tex(info['label'])}: report}}]{{hyperref}}
\pagestyle{{fancy}}\fancyhf{{}}\fancyhead[R]{{\small {tex(info['label'])}}}\fancyfoot[C]{{\small\thepage}}
\renewcommand{{\headrulewidth}}{{0.3pt}}\setlength{{\parindent}}{{0pt}}\setlength{{\headheight}}{{16pt}}
\definecolor{{good}}{{HTML}}{{007a14}}\definecolor{{bad}}{{HTML}}{{c8102e}}
\newcommand{{\good}}[1]{{\textcolor{{good}}{{#1}}}}\newcommand{{\bad}}[1]{{\textcolor{{bad}}{{\bfseries #1}}}}
\newcommand{{\nuclide}}[2]{{\clearpage\fancyhead[L]{{\large\bfseries #1}}#2}}
\newcommand{{\sheet}}[2]{{\clearpage{{\centering\includegraphics[page=#2]{{#1}}\par}}}}
\begin{{document}}
\thispagestyle{{empty}}
\vspace*{{30mm}}
{{\LARGE\bfseries {tex(info['label'])}\par}}\vspace{{3mm}}
{{\Large {title}\par}}\vspace{{12mm}}
\begin{{tabular}}{{@{{}}p{{38mm}}p{{130mm}}@{{}}}}
{table}
\end{{tabular}}\par\vspace{{8mm}}
{about}\par\vspace{{4mm}}
This is not an official document of the publisher of the library.
{checks}
{body}
\end{{document}}
"""


def save_checks(release: Path, info: dict, suite: Suite, checks: dict):
    (release / f"{info['release']}-checks.json").write_bytes(dump({
        "release": info["release"], "checks": {x.id: {"group": x.group, "name": x.name, "text": x.text} for x in suite.checks},
        "nuclides": {name: {id: "-" if x is None else x or "passed" for id, x in found.items()}
                     for name, found in sorted(checks.items())}}))


def latex(folder: Path, text: str, output: Path):
    """the PDF file of a document"""
    (folder / "report.tex").write_text(text, encoding="utf-8")
    for _ in range(2):  # the second time for the links
        result = subprocess.run(["pdflatex", "-interaction=nonstopmode", "-halt-on-error", "report.tex"], cwd=folder,
                                stdout=subprocess.PIPE, text=True, errors="replace")
        if result.returncode:
            raise SystemExit(result.stdout[-3000:])
    (folder / "report.pdf").replace(output)


def add_sums(release: Path):
    write_sums(release / "SHA256SUMS", {path.name: sha256(path) for path in release.iterdir() if path.name != "SHA256SUMS"})


def make(release: Path) -> Path:
    if any(path for kind in tape_checks.SUITES for path in release.glob(f"*-{kind}-v*")):
        from . import tape_report  # it uses the functions of this file

        return tape_report.make(release)

    def files_of(form: str) -> list[Path]:
        return sorted(release.glob(f"*-{form}.tar.gz"), key=lambda path: int(path.name.split("-")[2].removesuffix("K")))

    archives = files_of("json")
    if not archives:
        raise SystemExit(f"there is no release in {release}")
    with ProcessPoolExecutor() as pool:
        infos = list(pool.map(description, archives))
    temperatures = [info["temperature"] for info in infos]
    kind = kind_of(infos[0])
    suite = SUITES[kind]
    checks = check_release(dict(zip(temperatures, files_of("endf"), strict=True)), suite)
    save_checks(release, infos[0], suite, checks)
    output = release.resolve() / f"{infos[0]['release']}-report.pdf"
    with tempfile.TemporaryDirectory(dir=release.parent) as folder, ProcessPoolExecutor() as pool:
        folder = Path(folder)
        tasks = []

        def nuclides():
            for group in zip(*(group_targets(path, info["groups"]) if kind == "groupwise" else targets(path)
                               for path, info in zip(archives, infos)), strict=True):
                if len({zai for zai, _ in group}) != 1:
                    raise SystemExit("the archives do not have the same nuclides in the same order")
                yield group[0][0], {t: curves for t, (_, curves) in zip(temperatures, group)}

        for number, batch in enumerate(batched(nuclides(), BATCH)):
            tasks.append((f"plots{number}.pdf", pool.submit(draw_batch, folder / f"plots{number}.pdf", list(batch), kind)))
            while sum(not task.done() for _, task in tasks) > os.cpu_count():
                next(task for _, task in tasks if not task.done()).result()
        files = [(name, task.result()) for name, task in tasks]
        if sum(len(pages) for _, pages in files) != len(infos[0]["targets"]):
            raise SystemExit("some nuclides have no plots")
        latex(folder, document(infos[0], temperatures, files, checks), output)
    add_sums(release)
    return output


if __name__ == "__main__":
    print(make(Path(sys.argv[1])))
