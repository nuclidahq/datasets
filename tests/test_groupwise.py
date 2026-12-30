"""The groupwise files: the recipe of NIS, the ENDF file, the values, the build, the checks and the report."""

import gzip
import hashlib
import json
import math
import shutil
import tarfile

import numpy as np
import pytest
import rustjoy
from endf import MAT, endf, short_table
from small import SCRIPT, library

from pipeline import build, group_checks, groupwise, mt5
from pipeline.checks import check_nuclide, check_release
from pipeline.group_checks import GROUPWISE, HIGH, LOW, MIDDLE
from pipeline.groupwise import BOUNDS, GROUPS
from pipeline.pointwise import sections as pointwise_sections
from pipeline.pointwise import temperatures, value_at

RELEASE = "test1-groupwise-v3"
NAME = "test1-groupwise-293K-v3"
MN55 = endf(25055, neutrons=True)
GOOD = {"n/Mn056m.endf": endf(25056, isomer=1, neutrons=True), "n/Mn055.endf": MN55, "p/protons.endf": endf(25055, sublibrary=10010)}


@pytest.fixture(scope="module")
def built(tmp_path_factory):
    """a full build: (its folder with the release, the folder with the unpacked archives)"""
    root = tmp_path_factory.mktemp("groups")
    with pytest.MonkeyPatch.context() as patch:
        patch.chdir(root)
        build(library(root, GOOD, kind="groupwise", temperatures=[293.6], recipe=groupwise.recipe(293.6)), SCRIPT)
    release = root / "build/groupwise/test1/release"
    for file in release.glob("*.tar.gz"):
        with tarfile.open(file, "r|gz") as archive:
            archive.extractall(root / "unpacked", filter="data")
    return release, root / "unpacked"


@pytest.fixture(scope="module")
def mn55(built):
    return group_checks.read("Mn55", (built[1] / f"{NAME}-endf/Mn55.endf").read_bytes())


def average(e, v):
    """the average of a pointwise cross section in each group, with the weight 1/E: exact for straight lines"""
    x = np.unique(np.concatenate([BOUNDS, e]))
    low, high = x[:-1], x[1:]
    start, end = value_at(np.nextafter(low, np.inf), e, v), value_at(np.nextafter(high, 0), e, v)
    slope = (end - start) / (high - low)
    parts = (start - slope * low) * np.log(high / low) + slope * (high - low)
    sums = np.concatenate([[0], np.cumsum(parts)])[np.searchsorted(x, BOUNDS)]
    return np.diff(sums) / np.log(HIGH / LOW)


# ---------- the build ----------

def test_the_release(built):
    release, unpacked = built
    names = [f"{NAME}-endf.tar", f"{NAME}-json.tar", f"{NAME}.reac"]
    assert {path.name for path in release.iterdir()} == {
        *(f"{name}.gz" for name in names), f"{RELEASE}.py", "SHA256SUMS", "SHA256SUMS-tar"}
    sums = {name: hashlib.sha256(gzip.decompress((release / f"{name}.gz").read_bytes())).hexdigest() for name in names}
    assert (release / "SHA256SUMS-tar").read_text() == "".join(f"{sums[name]}  {name}\n" for name in sorted(names))
    assert not list(release.parent.glob("*.part"))
    info = json.loads((unpacked / f"{NAME}-json/library.json").read_text())
    assert (info["release"], info["temperature"], info["targets"]) == (RELEASE, 293.6, [250550, 250561])
    assert info["groups"] == BOUNDS and len(BOUNDS) == 1103
    assert "groupwise neutron cross sections at 293.6 K" in (unpacked / f"{NAME}-endf/NOTICE.txt").read_text()


def test_the_data_is_the_same_on_each_system(built):
    """CI runs this on Linux, macOS and Windows"""
    files = sorted(path for path in built[1].rglob("*") if path.suffix in (".endf", ".json") and path.name != "library.json")
    assert [path.name for path in files] == ["Mn55.endf", "Mn56m.endf", "250550.json", "250561.json"]
    assert hashlib.sha256(b"".join(path.read_bytes() for path in files)).hexdigest() == "847c1824a9dca915609acd58023e84484d3e65e1bc6006de3c73f1fb4d0da4b0"


def test_the_tape_has_all_the_files(built):
    tape = gzip.decompress((built[0] / f"{NAME}.reac.gz").read_bytes()).splitlines()
    files = [(built[1] / f"{NAME}-endf/{name}.endf").read_bytes().splitlines() for name in ("Mn55", "Mn56m")]
    assert tape == [groupwise.tape_start(f"TEST-1, 1102 groups, {RELEASE}").rstrip(b"\n"), *files[0][1:-1], *files[1][1:-1],
                    groupwise.TAPE_END.rstrip(b"\n")]


def test_the_error_of_a_step(tmp_path, monkeypatch):
    """the heating needs the angles of the neutrons"""
    monkeypatch.chdir(tmp_path)
    files = {"a.endf": MN55, "b.endf": endf(25056, isomer=1)}
    with pytest.raises(SystemExit, match=r"1 files failed:\nlibrary/b.endf: NjoyError: .*heatr"):
        build(library(tmp_path, files, kind="groupwise", temperatures=[293.6], recipe=groupwise.recipe(293.6)), SCRIPT)


def test_a_field_that_must_be_zero():
    """some originals have another number there: this is made 0, but not in the cross sections"""
    def with_number(place, line, column):
        lines = MN55.splitlines(True)
        k = next(k for k, text in enumerate(lines) if text[70:75] == place) + line
        lines[k] = f"{lines[k][:column]}{7:11d}{lines[k][column + 11:]}"
        return "".join(lines).encode()

    def files(data):
        (target,) = groupwise.process(data, groupwise.recipe(293.6), RELEASE).values()
        return target.endf["Mn55.endf"].decode().splitlines(), target.json

    (good, values), (fixed, same) = files(MN55.encode()), files(with_number(" 2151", 3, 22))
    assert same == values
    assert any("MF=2, MT=151 of the original: fields that must be 0 are 0 here" in line for line in fixed)
    assert [x for x in good if x[70:75] != " 1451"][1:] == [x for x in fixed if x[70:75] != " 1451"][1:]

    # a wrong field in a cross section is an error of the processing
    def wrong(found, changed):
        file = "\n".join(good) + "\n"
        place = next(line for line in good if line[70:75] == " 3102")
        return file.replace(place, f"{place[:22]}{7:11d}{place[33:]}").encode()

    with pytest.raises(RuntimeError, match="contain the value 0"):
        groupwise.empty_fields(wrong, [])


def test_the_tape_is_in_the_order_of_the_nuclides(tmp_path):
    tape = build.__globals__["Tape"](tmp_path, tmp_path / "x.reac.gz", "title")
    for zai, text in ((922350, b"U"), (10010, b"H"), (471101, b"m"), (471100, b"g")):
        tape.add(zai, build.__globals__["compress"](text))
    tape.close()
    assert gzip.decompress((tmp_path / "x.reac.gz").read_bytes()).splitlines()[1].startswith(b"HgmU")


# ---------- the values ----------

@pytest.mark.parametrize("mt", [1, 2, 4, 16, 51, 102, 103])
def test_the_values_are_the_averages_of_the_pointwise_data(mn55, mt):
    """NJOY makes the pointwise data, and PREPRO the groupwise data: two separate calculations"""
    from rustjoy.operations import Broaden, Reconstruct

    recipe = Reconstruct(tolerance=0.001) | Broaden(temperatures=[293.6], tolerance=0.001)
    (lines,) = temperatures(recipe.run(rustjoy.Evaluation.from_bytes(MN55.encode())).to_bytes()).values()
    wanted = average(*pointwise_sections(lines, {mt})[mt])
    assert wanted.max() > 0.01
    assert np.abs(mn55.xs[mt] - wanted).max() < 0.005 * wanted.max()
    large = wanted > 1e-3
    assert np.abs(mn55.xs[mt] / np.where(large, wanted, 1) - 1)[large].max() < 0.01


def test_the_json_file(built, mn55):
    found = json.loads((built[1] / f"{NAME}-json/250550.json").read_text())
    reactions = {x["mt"]: x for x in found["reactions"]}
    assert {1, 2, 3, 4, 16, 51, 102, 103, 203, 301, 444} <= reactions.keys()
    # the nonelastic cross section is only in the JSON file
    xs = mn55.xs | {3: mn55.xs[1] - mn55.xs[2]}
    for mt, x in reactions.items():
        v = np.zeros(GROUPS)
        v[x["first"]:x["first"] + len(x["v"])] = x["v"]
        assert v == pytest.approx(xs[mt], rel=2e-3, abs=2e-3 if mt == 3 else 0)
        assert x["v"][0] and x["v"][-1]
    # the first group of (n,2n) has its threshold
    first = reactions[16]["first"]
    assert BOUNDS[first] <= 1.02e7 < BOUNDS[first + 1]


def section(mf, mt, tables):
    """a section of a groupwise file. tables: [(the 4 whole numbers of the line with the Q values, first group, values)]"""
    texts = [f"{'':44s}{len(tables):11d}"]
    for whole, first, v in tables:
        flat = [x for point in zip(BOUNDS[first:first + len(v) + 1], [*v, 0.0]) for x in point]
        texts += [f"{'':22s}{whole[0]:11d}{whole[1]:11d}{1:11d}{len(v) + 1:11d}", f"{len(v) + 1:11d}{1:11d}",
                  *("".join(mt5.endf_number(x) for x in flat[k:k + 6]) for k in range(0, len(flat), 6))]
    return f"{MAT:4d}{mf:2d}{mt:3d}", texts


def test_reactions_that_are_only_in_the_levels():
    """Li6: some levels of (n,n') break up to (n,nd), LR=32. The levels with LR=0 do not"""
    ones = [1.0] * GROUPS
    found = groupwise.cross_sections([
        section(3, 1, [((0, 0), 0, ones)]), section(3, 2, [((0, 0), 0, [0.5] * GROUPS)]),
        section(3, 4, [((0, 0), 10, [0.4, 0.5])]),
        section(3, 51, [((0, 32), 10, [0.1, 0.2])]), section(3, 52, [((0, 0), 10, [0.2, 0.2])]),
        section(3, 91, [((0, 32), 11, [0.1])]), section(3, 102, [((0, 0), 0, [0.25])])])
    reactions = {x["mt"]: (x["first"], x["v"]) for x in found["reactions"]}
    assert reactions[32] == (10, [0.1, 0.3])
    assert reactions[3] == (0, [0.25, *[0] * 9, 0.4, 0.5])  # not two times the levels
    assert found["products"] == []


def test_the_number_of_an_isomer():
    """MF=10 has the number of the level: the first level in the library that is not the ground state is isomer 1. MT=5 has the
    number of the isomer"""
    found = groupwise.cross_sections([
        section(3, 1, [((0, 0), 0, [1.0] * GROUPS)]),
        section(10, 5, [((47110, 2), 900, [0.1])]),
        section(10, 16, [((47108, 0), 900, [0.1]), ((47108, 6), 900, [0.1])]),
        section(10, 102, [((47110, 3), 0, [0.1])]),
        section(10, 103, [((47110, 0), 0, [0.1]), ((47110, 1), 0, [0.1])])])
    assert [(x["mt"], x["za"], x["state"], x["isomer"]) for x in found["products"]] == [
        (5, 47110, 2, 2), (16, 47108, 0, 0), (16, 47108, 6, 1), (102, 47110, 3, 2), (103, 47110, 0, 0), (103, 47110, 1, 1)]


def test_heating_and_gas(mn55):
    place = int(np.searchsorted(HIGH, 1.4e7))
    # (n,p) is the only reaction with a proton
    assert mn55.xs[203][place] == pytest.approx(mn55.xs[103][place], rel=1e-3)
    assert mn55.xs[301] == pytest.approx(mn55.xs[302] + mn55.xs[303], rel=1e-3)
    # slow neutrons: capture gives its Q value of 7 MeV (local_photons: the photons give their energy here)
    assert mn55.xs[301][0] / mn55.xs[102][0] == pytest.approx(7e6, rel=0.02)


def test_a_table_with_other_bounds_or_laws():
    def texts(e, law=1):
        flat = [x for point in zip(e, [2.0] * len(e)) for x in point]
        return [f"{'':44s}{1:11d}{len(e):11d}", f"{len(e):11d}{law:11d}",
                *("".join(mt5.endf_number(x) for x in flat[k:k + 6]) for k in range(0, len(flat), 6))]

    first, v = groupwise.table(texts(BOUNDS[7:12]))
    assert first == 7 and v.tolist() == [2, 2, 2, 2]
    with pytest.raises(ValueError, match="bounds of the groups"):
        groupwise.table(texts([BOUNDS[7], BOUNDS[9]]))
    with pytest.raises(ValueError, match="bounds of the groups"):
        groupwise.table(texts([1.23456, 2.0]))
    with pytest.raises(ValueError, match="not a histogram"):
        groupwise.table(texts(BOUNDS[7:12], law=2))


def sums(xs):
    """complete_sums for {MT: values of all the groups}: ({MT: values}, changed)"""
    found = []
    for mt, v in xs.items():
        data = groupwise.histogram(v)
        found.append((f"{MAT} 3{mt:3d}", [" " * 66, f"{'':44s}{1:11d}{int(data[0][:11]):11d}", *data]))
    result, changed = groupwise.complete_sums(found)
    new = {}
    for place, texts in result:
        first, v = groupwise.table(texts[1:])
        new[int(place[6:])] = np.pad(v, (first, GROUPS - first - len(v)))
    return new, changed


def test_a_wrong_total_is_the_sum_of_its_parts():
    """as in Hf178 of JEFF-4.0"""
    flat, fast = np.ones(GROUPS), np.where(LOW > 1e6, 0.5, 0)
    good = {1: 5 * flat + fast, 2: 4 * flat, 4: fast, 51: fast, 102: flat}
    assert sums(good)[1] == []
    new, changed = sums(good | {1: 2 * flat})
    assert changed == [1] and new[1] == pytest.approx(good[1]) and new[102] == pytest.approx(flat)
    # (n,n') first, then the total with the new (n,n')
    new, changed = sums(good | {4: np.where(LOW > 2e6, 0.5, 0)})
    assert changed == [4] and new[4] == pytest.approx(fast)
    # a small difference stays
    assert sums(good | {1: good[1] * 1.003})[1] == []


def test_a_reaction_is_not_less_than_its_levels():
    """as (n,p) of Cl35 and (n,α) of O16 in JEFF-4.0: the resonances are only in the levels"""
    flat, fast = np.ones(GROUPS), np.where(LOW > 1e6, 0.5, 0)
    good = {1: 5 * flat + 3 * fast, 2: 4 * flat, 103: flat + 3 * fast, 600: flat + fast, 601: fast}
    # there can be more in the reaction than in its levels
    assert sums(good)[1] == []
    new, changed = sums(good | {1: 4 * flat + 3 * fast, 103: 3 * fast})
    assert changed == [1, 103]
    assert new[103] == pytest.approx(np.maximum(3 * fast, flat + 2 * fast))
    assert new[1] == pytest.approx(new[2] + new[103])


def test_the_build_finds_a_changed_value(built):
    data = (built[1] / f"{NAME}-endf/Mn55.endf").read_bytes()
    found = groupwise.sections(data.decode())
    groupwise.check_data(data, found)
    k = next(k for k, (place, _) in enumerate(found) if place[4:] == " 3102")
    line = found[k][1][3]
    found[k][1][3] = line[:12] + ("1" if line[12] != "1" else "2") + line[13:]
    with pytest.raises(ValueError, match="not the data of rustjoy"):
        groupwise.check_data(data, found)
    groupwise.check_data(data, found, [102])
    # a number of the original can be 0, but not another number
    groupwise.check_data(data, sections := groupwise.sections(data.decode()))
    k = next(k for k, (place, _) in enumerate(sections) if place[4:] == " 2151")
    line = sections[k][1][3]
    sections[k][1][3] = f"{line[:22]}{7:11d}{line[33:]}"
    with pytest.raises(ValueError, match="not the data of rustjoy"):
        groupwise.check_data(data, sections)
    groupwise.check_data(data, sections, emptied=[sections[k][0]])
    sections[k][1][3] = f"{line[:11]}{7:11d}{line[22:]}"
    with pytest.raises(ValueError, match="not the data of rustjoy"):
        groupwise.check_data(data, sections, emptied=[sections[k][0]])


# ---------- the corrections of the original (test_original.py) ----------

def test_a_corrected_file_goes_through_the_processing():
    (target,) = groupwise.process(short_table(MN55, 0.05).encode(), groupwise.recipe(293.6), RELEASE).values()
    f = group_checks.read("Mn55", target.endf["Mn55.endf"])
    assert f.xs[103][HIGH < 1.4e7].max() > 0 and not f.xs[103][LOW > 1.5e7].any()
    assert b"MF=3, MT=103 ends too early in the original: it is 0 from there on" in target.endf["Mn55.endf"]


# ---------- the products of MT=5 ----------

def with_products(laws=(0,)):
    """an ENDF file with MT=5, and in MF=6 a product with the yield 0 to 2, for each law"""
    lines = endf(25055).splitlines()
    head = f"{mt5.endf_number(25055.0)}{mt5.endf_number(54.4661)}"

    def table(first, points):
        flat = "".join(mt5.endf_number(float(x)) for point in points for x in point)
        return [f"{first}{1:11d}{len(points):11d}", f"{len(points):11d}{2:11d}", *(flat[k:k + 66] for k in range(0, len(flat), 66))]

    zero = mt5.endf_number(0)
    data = {4: [], 1: [f"{zero}{zero}{1:11d}{2:11d}{1:11d}{1:11d}", f"{1:11d}{2:11d}",
                       f"{zero}{mt5.endf_number(1e7)}{0:11d}{0:11d}{2:11d}{1:11d}", f"{zero}{mt5.endf_number(1.0)}"]}
    xs = [f"{head}{0:11d}{0:11d}{0:11d}{0:11d}", *table(f"{zero}{zero}{0:11d}{0:11d}", [(1e7, 0), (1.5e7, 1), (1.5e7, 2), (2e7, 2)])]
    products = [f"{head}{0:11d}{1:11d}{len(laws):11d}{0:11d}"]
    for n, law in enumerate(laws):
        products += table(f"{mt5.endf_number(24054.0 + n)}{mt5.endf_number(54.0)}{n:11d}{law:11d}", [(1e7, 0), (2e7, 2)])
        products += data.get(law, [])
    end = next(k for k, line in enumerate(lines) if line[70:75] == " 3102")
    rows = [f"{text:66s}{MAT} 3  5" for text in xs] + [f"{'':66s}{MAT} 3  0"]
    lines[end:end] = rows
    last = max(k for k, line in enumerate(lines) if line[70:72] == " 3")
    lines[last + 2:last + 2] = [f"{text:66s}{MAT} 6  5" for text in products] + [f"{'':66s}{MAT} 6  0", f"{'':66s}{MAT} 0  0"]
    return "\n".join(lines) + "\n"


def products_of(file):
    lines = [line for line in file.splitlines() if line[70:75] == "10  5"]
    reader = mt5.Reader(lines)
    return [(table[0][2:4], table[1], table[2]) for table in (reader.table() for _ in range(reader.cont()[4]))]


def test_a_product_is_the_cross_section_times_the_yield():
    found = products_of(mt5.add_products(with_products()))
    assert found == [([24054, 0], [1e7, 1.5e7, 1.5e7, 2e7], [0, 1, 2, 4])]


def test_two_products_with_other_laws():
    found = products_of(mt5.add_products(with_products([1, 4])))
    assert [name for name, *_ in found] == [[24054, 0], [24055, 1]]
    assert found[0][1:] == found[1][1:]
    with pytest.raises(ValueError, match="unknown LAW=9"):
        mt5.add_products(with_products([9]))


def test_products_that_are_there_already_stay():
    once = mt5.add_products(with_products())
    assert mt5.add_products(once) == once
    assert mt5.add_products(endf(25055)) == endf(25055)
    # MF=10 is after MF=6, and before the end of the material
    order = [line[70:72] for line in once.splitlines()]
    assert order.index("10") > max(k for k, mf in enumerate(order) if mf == " 6")


@pytest.mark.parametrize("text, value", [("1.8037+4", 18037), ("1.8037E+4", 18037), ("-1.5-3", -0.0015), ("18037.0", 18037), ("  ", 0),
                                         ("-2.5D+1", -25)])
def test_numbers(text, value):
    assert mt5.number(text) == pytest.approx(value)
    assert mt5.number(mt5.endf_number(value)) == pytest.approx(value)


# ---------- the checks ----------

def failed(f):
    return {check.id for check in GROUPWISE.checks if check.run({293.6: f})}


def change(f, mt, function):
    from dataclasses import replace

    return replace(f, xs=f.xs | {mt: function(f.xs[mt])})


def test_the_checks_of_a_good_file(built):
    data = (built[1] / f"{NAME}-endf/Mn55.endf").read_bytes()
    _, found, _ = check_nuclide("Mn55", {293.6: data}, GROUPWISE)
    # this nuclide is not real: no potential scattering, and one resonance only
    assert {name for name, problems in found.items() if problems} <= {"fast_total", "fast_reactions", "fast_capture"}
    assert found["thresholds"] == found["gas_production"] == found["heating_sum"] == found["endf_format"] == []
    assert found["isomers"] is found["fission_energy"] is None


@pytest.mark.parametrize("mt, function, check", [
    (102, lambda v: -v, "not_negative"),
    (2, lambda v: 0 * v, "total_positive"),
    (103, lambda v: v + 100, "parts_of_total"),
    (1, lambda v: 1.02 * v, "balance"),
    (51, lambda v: 0.9 * v, "levels"),
    (16, lambda v: v + 0.01 * (MIDDLE > 8e6), "thresholds"),
    (203, lambda v: 0.9 * v, "gas_production"),
    (301, lambda v: 1.1 * v, "heating_sum"),
    (444, lambda v: -v, "heating_positive"),
    (102, lambda v: v * MIDDLE ** 0.1, "one_over_v"),
    (1, lambda v: v + 1e9, "reaction_limit"),
    (103, lambda v: v + (LOW > 3e7), "highest_energy"),
])
def test_a_mistake_is_found(mn55, mt, function, check):
    assert check not in failed(mn55)
    assert check in failed(change(mn55, mt, function))


def test_too_many_isomers(mn55):
    from dataclasses import replace

    half = replace(mn55, products={(102, 25056, k): mn55.xs[102] / 2 for k in (0, 1)})
    assert "isomers" not in failed(half)
    more = replace(mn55, products={(102, 25056, k): mn55.xs[102] * 0.6 for k in (0, 1)})
    assert "isomers" in failed(more)


def test_the_particles_of_a_reaction():
    assert [group_checks.particles(mt, "α") for mt in (107, 108, 35, 16)] == [1, 2, 2, 0]
    assert group_checks.particles(44, "p") == 2


def test_the_checks_of_a_release(built):
    found = check_release({293.6: built[0] / f"{NAME}-endf.tar.gz"}, GROUPWISE)
    assert found.keys() == {"Mn55", "Mn56m"}
    assert found["Mn55"].keys() == {check.id for check in GROUPWISE.checks}


# ---------- the report ----------

def test_the_plots(built):
    pytest.importorskip("matplotlib")
    from pipeline import report

    found = dict(report.group_targets(built[0] / f"{NAME}-json.tar.gz", BOUNDS))
    e, v = found[250550][102]
    assert len(e) == len(v) == 2 * np.count_nonzero(e[::2]) and e[1] == e[2] and v[0] == v[1]
    plots = report.group_plots({293.6: found[250550] | {"(n,γ) Mn56, level 1": found[250550][102]}})
    assert [plot.title.removesuffix(", 293.6 K") for plot in plots] == [
        "Reactions at all energies", "Threshold reactions", "Levels of (n,n')", "Gas production", "Heating (kerma)",
        "Heating (kerma) of some reactions", "Damage", "Production of isomers"]
    shown = [mt for plot in plots for mt in plot.curves]
    assert len(shown) == len(set(shown)) and {1, 2, 16, 51, 102, 103, 203, 301, 444} <= set(shown)


@pytest.mark.skipif(not shutil.which("pdflatex"), reason="LaTeX is not installed")
def test_the_document(built, tmp_path):
    pytest.importorskip("matplotlib")
    from pipeline import report

    release = tmp_path / "release"
    shutil.copytree(built[0], release)
    output = report.make(release)
    assert output.name == f"{RELEASE}-report.pdf" and output.read_bytes().startswith(b"%PDF")
    checks = json.loads((release / f"{RELEASE}-checks.json").read_text())
    assert checks["nuclides"]["Mn55"]["heating_sum"] == "passed"
    assert math.isfinite(output.stat().st_size)


# ---------- the errors of older libraries ----------

@pytest.mark.parametrize("message, note, mass", [
    ("heatr: ***error in sixbar***awp is zero for for mt 29 particle  2005", groupwise.NO_MASS, 1),
    ("unresr: ***error in rdunf2***energy dependent data undefined", groupwise.NO_TABLE, 0)])
def test_a_known_error_runs_again(monkeypatch, message, note, mass):
    """one time without the cause of the error. If the error is still there, it stops"""
    runs, masses, error = [], [], type("Error", (Exception,), {})
    monkeypatch.setattr(groupwise.rustjoy, "FlowError", error)
    monkeypatch.setattr(groupwise, "add_masses", lambda text: masses.append(text) or text)

    class Steps:
        def __init__(self, good):
            self.good = good

        def replace(self, name, new):
            assert name in groupwise.recipe(293.6).paths and not new.paths
            return self

        def run(self, evaluation, threads):
            runs.append(1)
            if len(runs) < self.good:
                raise error(message)
            return "result"

    evaluation = groupwise.rustjoy.Evaluation.from_bytes(MN55.encode())
    assert groupwise.run(Steps(2), evaluation, MN55) == ("result", [note])
    assert len(masses) == mass
    runs.clear()
    with pytest.raises(ValueError, match="Error: "):
        groupwise.run(Steps(9), evaluation, MN55)
    assert len(runs) == 2
