"""The decay data and the fission yields, from the tape of a library to its release."""

import gzip
import json
import shutil
import tarfile

import pytest
from endf import field
from small import SCRIPT

from pipeline import Library, Source, build, tape_checks
from pipeline.build import TITLES
from pipeline.checks import check_release
from pipeline.decay import products
from pipeline.download import sha256
from pipeline.groupwise import tape_start
from pipeline.tape import for_nis

DECAY = {
    # (MAT, ZA, isomer): (stable, the lines of MF=8, MT=457 after the first one)
    (1, 27060, 0): [[1.663e8, 1e4, 0, 0, 6, 0], [96410.0, 0, 2503840.0, 0, 0, 0], [5.0, 1.0, 0, 0, 6, 1], [1.0, 0.0, 2822810.0, 0, 1.0, 0]],
    (2, 28059, 0): None,
    (3, 28060, 0): None,
    (4, 28060, 1): [[2.0, 0.1, 0, 0, 6, 0], [1e6, 0, 0, 0, 0, 0], [0.0, 1.0, 0, 0, 12, 2],
                    [3.0, 0.0, 2e6, 0, 0.4, 0], [1.5, 0.0, 5e6, 0, 0.5, 0]],
}


def material(mat, za, isomer, sublibrary, sections):
    """the lines of a nuclide. sections: {MT of MF=8: its records}"""
    lines = []

    def section(mf, mt, records):
        rows = [r if isinstance(r, str) else "".join(field(v) for v in r) for r in records]
        lines.extend(f"{row:66s}{mat:4d}{mf:2d}{mt:3d}{k:5d}" for k, row in enumerate(rows, 1))
        lines.append(f"{field(0.0) * 2}{field(0) * 4}{mat:4d}{mf:2d}  099999")

    awr = za % 1000 / 1.00866492
    listing = [(1, 451, 4 + 5 + 1 + len(sections)), *((8, mt, len(x)) for mt, x in sections.items())]
    section(1, 451, [[za * 1.0, awr, -1, 0, 0, 0], [0.0, 1.0, 0, isomer, 0, 6], [0.0, 0.0, 4, 0, sublibrary, 40],
                     [0.0, 0.0, 0, 0, 5, len(listing)], *["a test"] * 5,
                     *[" " * 22 + "".join(field(v) for v in (*x, 0)) for x in listing]])
    lines.append(f"{field(0.0) * 2}{field(0) * 4}{mat:4d} 0  0    0")
    for mt, records in sections.items():
        section(8, mt, records)
    lines.append(f"{field(0.0) * 2}{field(0) * 4}{mat:4d} 0  0    0")
    lines.append(f"{field(0.0) * 2}{field(0) * 4}{0:4d} 0  0    0")
    return lines


def decay_tape(tab=False):
    lines = [f"{'a test tape':66s}{1:4d} 0  0    0"]
    for (mat, za, isomer), records in DECAY.items():
        head = [za * 1.0, za % 1000 / 1.00866492, 0, isomer, int(records is None), 0]
        records = records or [[0.0, 0.0, 0, 0, 6, 0], [0.0] * 6, [0.0, 1.0, 0, 0, 6, 0], [0.0] * 6]
        lines += material(mat, za, isomer, 4, {457: [head, *records]})
    if tab:
        lines[5] = lines[5].replace("a test", "a\ttest")
    return "".join(f"{line}\n" for line in [*lines, f"{'':66s}{-1:4d} 0  0    0"])


def yields_tape(sublibrary, energies, u235=0.5):
    """fission of U235 to Kr92 and Ba141, or to Sr95 and Xe139"""
    found = [(36092, 0.0, 1 - u235), (38095, 0.0, u235), (54139, 0.0, u235), (56141, 0.0, 1 - u235)]
    sections = {}
    for mt, factor in ((454, 1), (459, 1.1)):
        numbers = [x for za, state, y in found for x in (za * 1.0, state, y * factor, 0.0)]
        rows = [numbers[k:k + 6] for k in range(0, len(numbers), 6)]
        records = [[92235.0, 233.02, len(energies), 0, 0, 0]]
        for k, e in enumerate(energies):
            records += [[e, 0.0, 0 if k else len(energies) - 1, 0, len(numbers), len(found)], *rows]
        sections[mt] = records
    lines = [f"{'a test tape':66s}{1:4d} 0  0    0", *material(9228, 92235, 0, sublibrary, sections), f"{'':66s}{-1:4d} 0  0    0"]
    return "".join(f"{line}\n" for line in lines)


def make(root, kind, text, targets, monkeypatch):
    """the folder of the release, and its unpacked files"""
    tape = root / f"{kind}.txt"
    tape.write_bytes(text.encode())
    monkeypatch.chdir(root)
    build(Library(id="test1", label="TEST-1", version=1, source=Source(tape.as_uri(), tape.name, sha256(tape)), licence="CC BY 4.0",
                  citation="A. Author, 2026", kind=kind, targets=targets), SCRIPT)
    release = root / f"build/{kind}/test1/release"
    for file in release.glob("*.tar.gz"):
        with tarfile.open(file) as archive:
            archive.extractall(root / "unpacked", filter="data")
    return release, root / "unpacked"


def test_decay_data(tmp_path, monkeypatch):
    release, files = make(tmp_path, "decay", decay_tape(tab=True), 4, monkeypatch)
    assert {x.name for x in release.iterdir()} == {
        "test1-decay-v1-endf.tar.gz", "test1-decay-v1-json.tar.gz", "test1-decay-v1.dec.gz", "test1-decay-v1.py", "SHA256SUMS",
        "SHA256SUMS-tar"}
    assert {x.name for x in (files / "test1-decay-v1-endf").glob("*.endf")} == {"Co60.endf", "Ni59.endf", "Ni60.endf", "Ni60m.endf"}
    folder = files / "test1-decay-v1-json"
    cobalt, nickel, isomer = (json.loads((folder / f"{zai}.json").read_text()) for zai in (270600, 280600, 280601))
    assert cobalt == {"half_life": 1.663e8, "energies": {"light": 96410.0, "electromagnetic": 2503840.0, "heavy": 0.0},
                      "modes": [{"rtyp": 1.0, "branching": 1.0, "q": 2822810.0, "daughter": 280600, "emitted": []}]}
    assert (nickel["half_life"], nickel["modes"]) == (None, [])
    assert [(x["daughter"], x["emitted"]) for x in isomer["modes"]] == [(280600, []), (290590, [10])]
    info = json.loads((folder / "library.json").read_text())
    assert info["targets"] == [270600, 280590, 280600, 280601]
    assert not {"temperature", "recipe", "rustjoy"} & info.keys()
    notice = (folder / "NOTICE.txt").read_text()
    assert notice.startswith("TEST-1: radioactive decay data\n") and "with the same values" in notice
    # the lines of the original, but for the title, the TAB, and the end of the tape
    lines = gzip.decompress((release / "test1-decay-v1.dec.gz").read_bytes()).decode().splitlines()
    original = decay_tape().splitlines()
    assert lines[0].startswith("TEST-1, radioactive decay data, test1-decay-v1")
    assert [x for x in lines[1:-1] if x[66:70] != "   0"] == [x for x in original[1:-1] if x[66:70] != "   0"]


def test_the_checks_of_decay_data(tmp_path, monkeypatch):
    release, _ = make(tmp_path, "decay", decay_tape(), 4, monkeypatch)
    found = check_release({None: release / "test1-decay-v1-endf.tar.gz"}, tape_checks.SUITES["decay"])
    assert all(x.keys() == {check.id for check in tape_checks.DECAY_CHECKS} for x in found.values())
    assert {(name, id): x for name, checks in found.items() for id, x in checks.items() if x} == {
        ("Ni60m", "branching"): ["the sum of the branching ratios is 0.9"],
        ("Ni60m", "daughters"): ["Cu59 is not in the library"]}
    assert found["Ni60"]["branching"] is None and found["Co60"]["branching"] == []


@pytest.mark.parametrize("kind, sublibrary, energies", [("nfy", 11, [0.0253, 1.4e7]), ("sfy", 5, [0.0])])
def test_fission_yields(tmp_path, monkeypatch, kind, sublibrary, energies):
    release, files = make(tmp_path, kind, yields_tape(sublibrary, energies, u235=0.25), 1, monkeypatch)
    assert (release / f"test1-{kind}-v1.{kind}.gz").exists()
    data = json.loads((files / f"test1-{kind}-v1-json/922350.json").read_text())
    assert data == {"energies": energies, "products": [360920, 380950, 541390, 561410],
                    "independent": [[0.75, 0.25, 0.25, 0.75]] * len(energies),
                    "cumulative": [[0.825, 0.275, 0.275, 0.825]] * len(energies)}
    found = check_release({None: release / f"test1-{kind}-v1-endf.tar.gz"}, tape_checks.SUITES[kind])["U235"]
    # without the neutron that starts the fission: 0.75 x 2 + 0.25 x 1 neutrons
    assert not any(found.values())


def test_the_checks_of_fission_yields():
    data = {"energies": [0.0253], "products": [360920, 561410], "independent": [[1.1, 1.0]], "cumulative": [[1.0, -1.0]]}
    files = {None: tape_checks.File("U235", 92235, 0, 233.02, data)}
    found = {check.id: check.run(files) for check in tape_checks.YIELD_CHECKS[2:]}
    assert found == {
        "yields_not_negative": ["0.0253 eV: 1 products"], "cumulative_yields": ["0.0253 eV: 2 products"],
        "two_fragments": ["0.0253 eV: the sum is 2.1"], "protons": ["0.0253 eV: the products have 95.6 protons, and not 92"],
        "fission_neutrons": ["0.0253 eV: -6.2 neutrons"]}


def test_the_checks_of_energies():
    data = {"half_life": 1.0, "energies": {"light": 2e6, "electromagnetic": 0, "heavy": 0},
            "modes": [{"rtyp": 1.0, "branching": 1.0, "q": 1e6, "daughter": 280600}]}
    files = {None: tape_checks.File("Co60", 27060, 0, 59.4, data)}
    assert tape_checks.mean_energies(files) == ["the mean energies are 2000 keV, but the mean Q value is 1000 keV"]
    data["modes"][0]["q"] = -1e6
    assert tape_checks.decay_energy(files) == ["RTYP=1: Q = -1000 keV"]


def test_two_modes_with_the_same_daughter():
    found = tape_checks.compare({"Co60": [280600, 280600, 270590], "Co59": []})
    assert found == {"Co60": {"daughters": ["Ni60 is not in the library"]}, "Co59": {"daughters": None}}


def test_a_tape_of_another_kind_gives_no_release(tmp_path, monkeypatch):
    with pytest.raises(SystemExit, match="0 targets, but TEST-1 has 1"):
        make(tmp_path, "nfy", yields_tape(5, [0.0]), 1, monkeypatch)


def test_the_steps_of_a_decay():
    assert products(270600, 1.0, 0) == (280600, [])
    assert products(531370, 1.5, 0) == (541360, [10])
    assert products(922380, 4.0, 1) == (902341, [20040])
    assert products(521100, 2.7, 0) == (501090, [10010])
    assert products(100160, 7.7, 0) == (80140, [10010, 10010])
    assert products(982520, 6.0, 0) == (None, [])
    assert products(952420, 2.6, 0) == (None, [])


def test_a_discrete_line_with_8_numbers():
    def line(*values, mt=457):
        return f"{''.join(x if isinstance(x, str) else field(x) for x in values):66s}{1:4d} 8{mt}{1:5d}\n"

    short = line(1e5, 0.0, 0, 0, 8, 0) + line(1.0, 0.0, 0.5, 0.0, 0.0, 0.0) + line(1.0, 2.0)
    long = line(1e5, 0.0, 0, 0, 12, 0) + line(1.0, 0.0, 0.5, 0.0, 0.0, 0.0) + line(1.0, 2.0, 0.0, 0.0, 0.0, 0.0)
    assert for_nis(short.encode()).decode() == long
    assert for_nis(long.encode()).decode() == long
    with pytest.raises(ValueError, match="not a list of 8 numbers"):
        for_nis(short.splitlines()[0].encode())


def test_the_title_of_a_tape():
    """the line has 80 characters for each library and kind, also with a version of two digits"""
    for label in ("JEFF-4.0", "ENDF/B-VIII.1", "TENDL-2025"):
        for kind, title in TITLES.items():
            line = tape_start(f"{label}, {title}, {label.lower().replace('/', '').replace('-', '').replace('.', '')}-{kind}-v10")
            assert len(line) == 81 and line[66:75] == b"   1 0  0"
    with pytest.raises(ValueError, match="66 characters, not 67"):
        tape_start("x" * 67)


@pytest.mark.skipif(not shutil.which("pdflatex"), reason="LaTeX is not installed")
@pytest.mark.parametrize("kind", ["decay", "nfy"])
def test_the_report(tmp_path, monkeypatch, kind):
    report = pytest.importorskip("pipeline.report")
    text, targets = (decay_tape(), 4) if kind == "decay" else (yields_tape(11, [0.0253, 1.4e7]), 1)
    release, _ = make(tmp_path, kind, text, targets, monkeypatch)
    output = report.make(release)
    assert output.name == f"test1-{kind}-v1-report.pdf" and output.read_bytes().startswith(b"%PDF")
    assert f"{sha256(output)}  {output.name}\n" in (release / "SHA256SUMS").read_text()
    results = json.loads((release / f"test1-{kind}-v1-checks.json").read_text())
    assert len(results["nuclides"]) == targets


@pytest.mark.skipif(not shutil.which("pdflatex"), reason="LaTeX is not installed")
def test_a_stable_nuclide_with_a_failed_check(tmp_path):
    report, tape_report = pytest.importorskip("pipeline.report"), pytest.importorskip("pipeline.tape_report")
    data = {280600: {"half_life": None, "energies": {"heavy": 3e3, "electromagnetic": 2e3, "light": 1e3}, "modes": []}}
    table = tape_report.decay_table(data, {"Ni60": {"identity": ["the mass is wrong"]}})
    assert r"& stable & \bad{the mass is wrong} & 1 & 2 & 3 \\" in table
    info = {"release": "test1-decay-v1", "source": {"url": "x", "sha256": "0"}, "citation": "x", "licence": "x", "label": "x"}
    report.latex(tmp_path, report.frame(info, "x", "x", 1, [], "", table), tmp_path / "out.pdf")
    assert (tmp_path / "out.pdf").exists()


def test_each_energy_is_in_the_plot(tmp_path, monkeypatch):
    tape_report = pytest.importorskip("pipeline.tape_report")
    figures = []
    monkeypatch.setattr(tape_report.plt, "close", figures.append)
    energies = [float(k) for k in range(1, 11)]
    tape_report.draw_yields(tmp_path / "plots.pdf", {922350: {
        "energies": energies, "products": [360920, 561410], "independent": [[1.0, 1.0]] * 10}})
    lines = figures[0].axes[0].get_lines()
    assert len({(line.get_color(), line.get_linestyle()) for line in lines}) == len(energies)
