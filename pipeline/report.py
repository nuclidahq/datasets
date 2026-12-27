"""
The plots of all the data of a release, as one PDF: for each nuclide all its reactions, at all the temperatures.

    uv run --group report python -m pipeline.report build/pointwise/jeff40/release

matplotlib draws the plots from the JSON files of the release, and LaTeX (pdflatex) makes the document. The result is
<release>-plots.pdf in the folder of the release, and its checksum is added to SHA256SUMS.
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

from .build import write_sums
from .download import sha256
from .pointwise import LEVELS, SYMBOLS, nuclide, overview, value_at

matplotlib.use("pdf")
from matplotlib import pyplot as plt  # noqa: E402
from matplotlib.backends.backend_pdf import PdfPages  # noqa: E402
from matplotlib.ticker import LogLocator, NullFormatter  # noqa: E402

PAGE = 7.1, 9.3  # inches
ROWS, COLUMNS = 3, 2
CURVES = 8  # in one plot
INTERVALS = 350  # of the energy: enough for the width of one plot in print
LOW = 1e3  # eV. A reaction that starts below it is on a logarithmic energy axis
DECADES = {"log": 12, "linear": 7}  # of the cross section in a plot, for each type of energy axis
SAME = 0.01  # two temperatures have one plot if the largest difference is not more than this part of the highest value
BATCH = 20  # nuclides in one file of plots

INK, MUTED, GRID = "#191919", "#666666", "#e3e3e3"
COLORS = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
# the same colour for these reactions in all the plots
FIXED = {1: INK, 2: COLORS[0], 3: COLORS[6], 18: COLORS[7], 102: COLORS[5]}
FREE = [color for color in COLORS if color not in FIXED.values()] + ["#8c6239", "#7a8b99", "#00a3c4", "#b5179e"]

PRODUCTS = {
    11: "2nd", 16: "2n", 17: "3n", 22: "nα", 23: "n3α", 24: "2nα", 25: "3nα", 28: "np", 29: "n2α", 30: "2n2α", 32: "nd", 33: "nt",
    34: "nh", 35: "nd2α", 36: "nt2α", 37: "4n", 41: "2np", 42: "3np", 44: "n2p", 45: "npα", 102: "γ", 103: "p", 104: "d",
    105: "t", 106: "h", 107: "α", 108: "2α", 109: "3α", 111: "2p", 112: "pα", 113: "t2α", 114: "d2α", 115: "pd", 116: "pt",
    117: "dα", 152: "5n", 153: "6n", 154: "2nt", 155: "tα", 156: "4np", 157: "3nd", 158: "ndα", 159: "2npα", 160: "7n",
    161: "8n", 162: "5np", 163: "6np", 164: "7np", 165: "4nα", 166: "5nα", 167: "6nα", 168: "7nα", 169: "4nd", 170: "5nd",
    171: "6nd", 172: "3nt", 173: "4nt", 174: "5nt", 175: "6nt", 176: "2nh", 177: "3nh", 178: "4nh", 179: "3n2p",
    180: "3n2α", 181: "3npα", 182: "dt", 183: "npd", 184: "npt", 185: "ndt", 186: "nph", 187: "ndh", 188: "nth",
    189: "ntα", 190: "2n2p", 191: "ph", 192: "dh", 193: "hα", 194: "4n2p", 195: "4n2α", 196: "4npα", 197: "3p",
    198: "n3p", 199: "3n2pα", 200: "5n2p"}
NAMES = {1: "total", 2: "elastic", 3: "nonelastic", 4: "(n,n')", 18: "fission", 19: "(n,f)", 20: "(n,nf)", 21: "(n,2nf)",
         38: "(n,3nf)", **{mt: f"(n,{x})" for mt, x in PRODUCTS.items()}}


# ---------- read the release ----------

@dataclass
class Plot:
    title: str
    axis: str  # of the energy: log or linear
    curves: dict  # {MT: (energies, values)}
    top: float = 0  # the highest and the lowest value, the same for the plots of all the temperatures
    bottom: float = 0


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


def reduce(e, v):
    """only the points that one can see"""
    if len(e) <= 2 * INTERVALS:
        return e, v
    keep = overview(e, v, INTERVALS)
    return e[keep], v[keep]


def draw(axes, plot: Plot):
    levels = LEVELS >= plot.curves.keys()
    log = plot.axis == "log"
    free = iter(FREE)
    for k, (mt, (e, v)) in enumerate(plot.curves.items()):
        e, v = reduce(e, v)
        style = dict(linewidth=0.45 if log else 0.8, linestyle="-")
        if levels:
            shade = 0.25 + 0.75 * (90 - mt) / 39
            style |= dict(color=(COLORS[1] if mt == 91 else plt.cm.Blues(shade)), linewidth=0.5 if mt < 91 else 0.9)
        else:
            style |= dict(color=FIXED.get(mt) or next(free), linestyle="--" if mt == 3 else "-",
                          label=NAMES.get(mt, f"MT={mt}"))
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
    axes.set_ylabel("Cross section (b)")
    axes.set_title(plot.title, loc="left")
    axes.grid(color=GRID, linewidth=0.4)
    axes.xaxis.set_minor_formatter(NullFormatter())
    axes.yaxis.set_minor_formatter(NullFormatter())
    axes.set_axisbelow(True)
    axes.legend(loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=4, frameon=False, handlelength=1.6, columnspacing=1.2,
                borderaxespad=0)


STYLE = {
    "font.family": "STIXGeneral", "mathtext.fontset": "stix", "font.size": 7.5, "axes.titlesize": 8, "axes.labelsize": 7.5,
    "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 6.5, "axes.linewidth": 0.5, "axes.edgecolor": INK,
    "text.color": INK, "axes.labelcolor": INK, "xtick.direction": "in", "ytick.direction": "in", "xtick.top": True,
    "ytick.right": True, "xtick.major.width": 0.5, "ytick.major.width": 0.5, "xtick.minor.width": 0.3,
    "ytick.minor.width": 0.3, "xtick.major.size": 3, "ytick.major.size": 3, "xtick.minor.size": 1.5, "ytick.minor.size": 1.5,
    "pdf.fonttype": 42, "path.simplify": True, "path.simplify_threshold": 0.2}


def draw_batch(path: Path, batch: list) -> list[tuple[int, int]]:
    """the plots of some nuclides, as the pages of one PDF file: (ZAI, number of pages) of each nuclide"""
    pages = []
    with plt.rc_context(STYLE), PdfPages(path, metadata={"CreationDate": None}) as file:
        for zai, data in batch:
            sheets = list(batched(plots(data), ROWS * COLUMNS))
            for sheet in sheets:
                figure, axes = plt.subplots(ROWS, COLUMNS, figsize=PAGE)
                figure.subplots_adjust(left=0.075, right=0.985, top=0.975, bottom=0.075, wspace=0.2, hspace=0.5)
                for ax, plot in zip(axes.flat, sheet):
                    draw(ax, plot)
                for ax in axes.flat[len(sheet):]:
                    ax.remove()
                file.savefig(figure)
                plt.close(figure)
            pages.append((zai, len(sheets)))
    return pages


# ---------- the document ----------

def tex(text) -> str:
    """text for LaTeX"""
    special = {"\\": r"\textbackslash{}", "~": r"\textasciitilde{}", "^": r"\textasciicircum{}"}
    return "".join(special.get(c, f"\\{c}" if c in "&%$#_{}" else c) for c in str(text))


def document(info: dict, temperatures: list[float], files: list[tuple[str, list[tuple[int, int]]]]) -> str:
    """the LaTeX document: a title page, an index of the nuclides, and the pages of plots"""
    kelvin = ", ".join(f"{t:g}" for t in temperatures)
    pages = []  # (ZAI, file, first page, number of pages)
    for file, found in files:
        starts = accumulate((count for _, count in found), initial=1)
        pages += [(zai, file, start, count) for (zai, count), start in zip(found, starts)]
    pages.sort()
    zais = [zai for zai, *_ in pages]
    facts = {
        "Release": rf"\url{{https://github.com/nuclidahq/datasets/releases/tag/{info['release']}}}",
        "Nuclides": len(zais), "Temperatures": f"{kelvin} K",
        "Original files": rf"\url{{{info['source']['url']}}}", "SHA-256": rf"\path{{{info['source']['sha256']}}}",
        "Processing": f"rustjoy {info['rustjoy']['version']} ({', '.join(info['rustjoy']['features'])})",
        "SHA-256 of rustjoy": rf"\path{{{info['rustjoy']['sha256']}}}",
        "Citation": tex(info["citation"]), "Licence of the original data": tex(info["licence"])}
    table = "\n".join(rf"{key} & {value} \\[4pt]" for key, value in facts.items())
    index = "\n".join(
        rf"\item[{SYMBOLS[z]}] " + " ".join(rf"\hyperlink{{{zai}}}{{{nuclide(zai // 10, zai % 10)[len(SYMBOLS[z]):]}}}" for zai in group)
        for z, group in groupby(zais, lambda zai: zai // 10000))
    body, element = [], None
    for zai, file, start, count in pages:
        name, marks = nuclide(zai // 10, zai % 10), ""
        if zai // 10000 != element:
            element = zai // 10000
            marks = rf"\pdfbookmark[0]{{{SYMBOLS[element]}}}{{Z{element}}}"
        marks += rf"\hypertarget{{{zai}}}{{}}\pdfbookmark[1]{{{name}}}{{N{zai}}}"
        for page in range(start, start + count):
            body.append(rf"\sheet{{{name}}}{{{marks if page == start else ''}}}{{{file}}}{{{page}}}")
    return rf"""\documentclass[10pt,a4paper]{{article}}
\usepackage[T1]{{fontenc}}
\usepackage[utf8]{{inputenc}}
\usepackage{{mathptmx}}\renewcommand{{\ttdefault}}{{lmtt}}
\usepackage[a4paper,left=15mm,right=15mm,top=22mm,bottom=15mm,headsep=5mm,footskip=8mm]{{geometry}}
\usepackage{{graphicx,fancyhdr,multicol}}
\usepackage[hyphens]{{url}}
\usepackage[hidelinks,bookmarksopen=false,pdftitle={{{tex(info['label'])}: plots}}]{{hyperref}}
\pagestyle{{fancy}}\fancyhf{{}}\fancyhead[R]{{\small {tex(info['label'])}}}\fancyfoot[C]{{\small\thepage}}
\renewcommand{{\headrulewidth}}{{0.3pt}}\setlength{{\parindent}}{{0pt}}\setlength{{\headheight}}{{16pt}}
\newcommand{{\sheet}}[4]{{\clearpage\fancyhead[L]{{\large\bfseries #1}}#2\centering\includegraphics[page=#4]{{#3}}\par}}
\begin{{document}}
\thispagestyle{{empty}}
\vspace*{{30mm}}
{{\LARGE\bfseries {tex(info['label'])}\par}}\vspace{{3mm}}
{{\Large Pointwise neutron cross sections\par}}\vspace{{12mm}}
\begin{{tabular}}{{@{{}}p{{38mm}}p{{130mm}}@{{}}}}
{table}
\end{{tabular}}\par\vspace{{8mm}}
Each nuclide has plots of all its reactions. Temperatures have one plot together if the difference is less than 1\,\% of the
highest value. A plot has a reduced set of points, and very small values are not shown: for calculations, use the ENDF files.
In the names of the reactions, h is a \textsuperscript{{3}}He nucleus.\par\vspace{{4mm}}
This is not an official document of the publisher of the library.
\clearpage\fancyhead[L]{{\large\bfseries Nuclides}}
\pdfbookmark[0]{{Nuclides}}{{index}}
\begin{{multicols}}{{2}}\small\raggedright
\begin{{list}}{{}}{{\setlength{{\labelwidth}}{{6mm}}\setlength{{\leftmargin}}{{8mm}}\setlength{{\itemsep}}{{1pt}}\setlength{{\parsep}}{{0pt}}\renewcommand{{\makelabel}}[1]{{\bfseries #1\hfil}}}}
{index}
\end{{list}}
\end{{multicols}}
{chr(10).join(body)}
\end{{document}}
"""


def make(release: Path) -> Path:
    archives = sorted(release.glob("*-json.tar.gz"), key=lambda path: int(path.name.split("-")[2].removesuffix("K")))
    with ProcessPoolExecutor() as pool:
        infos = list(pool.map(description, archives))
    temperatures = [info["temperature"] for info in infos]
    output = release.resolve() / f"{infos[0]['release']}-plots.pdf"
    with tempfile.TemporaryDirectory(dir=release.parent) as folder, ProcessPoolExecutor() as pool:
        folder = Path(folder)
        tasks = []

        def nuclides():
            for group in zip(*(targets(path) for path in archives), strict=True):
                if len({zai for zai, _ in group}) != 1:
                    raise SystemExit("the archives do not have the same nuclides in the same order")
                yield group[0][0], {t: curves for t, (_, curves) in zip(temperatures, group)}

        for number, batch in enumerate(batched(nuclides(), BATCH)):
            tasks.append((f"plots{number}.pdf", pool.submit(draw_batch, folder / f"plots{number}.pdf", list(batch))))
            while sum(not task.done() for _, task in tasks) > os.cpu_count():
                next(task for _, task in tasks if not task.done()).result()
        files = [(name, task.result()) for name, task in tasks]
        if sum(len(pages) for _, pages in files) != len(infos[0]["targets"]):
            raise SystemExit("some nuclides have no plots")
        (folder / "plots.tex").write_text(document(infos[0], temperatures, files), encoding="utf-8")
        for _ in range(2):  # the second time for the links
            result = subprocess.run(["pdflatex", "-interaction=nonstopmode", "-halt-on-error", "plots.tex"], cwd=folder,
                                    stdout=subprocess.PIPE, text=True, errors="replace")
            if result.returncode:
                raise SystemExit(result.stdout[-3000:])
        (folder / "plots.pdf").replace(output)
    sums = {path.name: sha256(path) for path in release.iterdir() if path.name != "SHA256SUMS"}
    write_sums(release / "SHA256SUMS", sums)
    return output


if __name__ == "__main__":
    print(make(Path(sys.argv[1])))
