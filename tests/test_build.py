"""A full build, from the archive of a small library to its release file."""

import dataclasses
import gzip
import hashlib
import json
import math
from pathlib import Path

import numpy as np
import pytest
import rustjoy
from endf import AWR, RESONANCE, WIDTH_G, WIDTH_N, endf
from rustjoy.operations import Broaden, Keep, Reconstruct
from small import GOOD, SCRIPT, library, recipe

from pipeline import build
from pipeline.download import sha256
from pipeline.pointwise import value_at


def sha256_of(data):
    return hashlib.sha256(data).hexdigest()


def points(built, zai, mt, temperature="293K"):
    data = json.loads((built[2] / f"test1-pointwise-{temperature}-v3-json/{zai}/{mt}.json").read_text())
    return np.array(data["e"]), np.array(data["v"])


def test_the_release(built):
    work, first, _ = built
    names = [f"test1-pointwise-{t}-v3-{form}.tar" for t in ("0K", "293K", "900K") for form in ("endf", "json")]
    files = ["SHA256SUMS-tar", *[f"{name}.gz" for name in names], "test1-pointwise-v3.py"]
    # a second build gives the same bytes
    sums = (work / "release/SHA256SUMS").read_text()
    assert sums == first == "".join(f"{sha256(work / 'release' / file)}  {file}\n" for file in files)
    tars = [sha256_of(gzip.decompress((work / "release" / f"{name}.gz").read_bytes())) for name in names]
    assert (work / "release/SHA256SUMS-tar").read_text() == "".join(f"{x}  {name}\n" for x, name in zip(tars, names))
    assert (work / "release/test1-pointwise-v3.py").read_bytes() == Path(SCRIPT).read_bytes()
    assert (work / "tag").read_text() == "test1-pointwise-v3"


def test_the_data_is_the_same_on_each_system(built):
    """CI runs this on Linux, macOS and Windows"""
    files = {path.relative_to(built[2]).as_posix(): path.read_bytes() for path in built[2].rglob("*")
             if path.suffix in (".endf", ".json") and path.name != "library.json"}
    found = sha256_of(b"".join(name.encode() + data for name, data in sorted(files.items())))
    assert len(files) == 60
    assert found == "1951a2333d2f97f04f3d36cedbbc8dfd80e81e83dc15c45866c96402cfa94a3c"


@pytest.mark.parametrize("form, names", [
    ("endf", {"Mn55.endf", "Mn56m.endf"}),
    ("json", {"250550", "250550.json", "250561", "250561.json"}),
])
@pytest.mark.parametrize("temperature, changes", [
    (0, "from the resonance parameters, and"),
    (293.6, "from the resonance parameters, broadened to 293.6 K, and"),
])
def test_an_archive(built, form, names, temperature, changes):
    folder = built[2] / f"test1-pointwise-{int(temperature)}K-v3-{form}"
    assert {path.name for path in folder.iterdir()} == names | {"NOTICE.txt", "library.json", "small.py"}
    info = json.loads((folder / "library.json").read_text())
    assert (info["id"], info["label"], info["release"], info["targets"]) == ("test1", "TEST-1", "test1-pointwise-v3", [250550, 250561])
    assert info["temperature"] == temperature
    assert info["rustjoy"] == {"version": "0.8.0", "features": ["pure-libm"],
                               "sha256": "e304c87bc7855c0b5d95758c5c6270c1fac6ac7d109f95cfc63cccb752961d6d"}
    assert (info["script"], len(info["source"]["sha256"])) == ("small.py", 64)
    notice = (folder / "NOTICE.txt").read_text()
    assert changes in notice
    assert "Cite: A. Author, 2026\nLicence of the original data: CC BY 4.0\n" in notice


def test_the_number_of_points(built):
    folder = built[2] / "test1-pointwise-293K-v3-json"
    listing = [json.loads((folder / f"{zai}.json").read_text()) for zai in (250550, 250561)]
    assert [int(mt) for mt in listing[0]] == [1, 2, 3, 4, 16, 51, 102, 103]
    points = sum(x["n"] for target in listing for x in target.values())
    assert json.loads((folder / "library.json").read_text())["points"] == points


@pytest.mark.parametrize("temperature", [0, 293.6, 900])
def test_the_endf_file_has_the_cross_sections_of_rustjoy(built, temperature):
    one = Reconstruct(tolerance=0.001) | (Broaden(temperatures=[temperature], tolerance=0.001) if temperature else Keep())
    original = endf(25055).encode()
    wanted = one.run(rustjoy.Evaluation.from_bytes(original)).to_bytes()
    data = (built[2] / f"test1-pointwise-{int(temperature)}K-v3-endf/Mn55.endf").read_bytes()
    # MF=3: the same, but for the number 99 of NJOY in the first lines
    ours, njoy = ([line for line in x.splitlines() if line[70:72] == b" 3"] for x in (data, wanted))
    assert [line.replace(b"         99", b"          0") for line in njoy] == ours
    assert rustjoy.Pointwise.from_bytes(data).to_bytes().splitlines()[1:] == data.splitlines()[1:]
    header = data.decode().splitlines()[1:20]
    assert float(header[3][:9] + "e" + header[3][9:11]) == pytest.approx(temperature)
    assert [line[:66].strip() for line in header[4:14]] == ["a test"] * 5 + [
        f"Pointwise cross sections at {temperature:g} K", "Release test1-pointwise-v3 of github.com/nuclidahq/datasets",
        f"Made with rustjoy 0.8.0 (NJOY2016), RECONR{' and BROADR' if temperature else ''}",
        "Not an official file of the library. SHA-256 of the original:", sha256_of(original)]


def test_the_resonance_is_made_and_broadened(built):
    e, v = points(built, 250550, 102)
    near = (e > 80) & (e < 120)
    # the area of a Breit-Wigner resonance: (pi / 2) s0 Wg, with s0 = 4 pi / k2 g Wn / W (g = 1: J = 1/2 and I = 0).
    # The temperature does not change it
    peak = 2.6039e6 / RESONANCE * ((AWR + 1) / AWR) ** 2 * WIDTH_N / (WIDTH_N + WIDTH_G)
    assert np.trapezoid(v[near], e[near]) == pytest.approx(math.pi / 2 * peak * WIDTH_G, rel=0.01)
    # but the peak is much lower than at 0 K (s0 Wg / W)
    assert v[near].max() < 0.5 * peak * WIDTH_G / (WIDTH_N + WIDTH_G)
    assert e[v.argmax()] == pytest.approx(RESONANCE, abs=0.05)


def test_the_peak_is_lower_at_a_higher_temperature(built):
    peak = 2.6039e6 / RESONANCE * ((AWR + 1) / AWR) ** 2 * WIDTH_N * WIDTH_G / (WIDTH_N + WIDTH_G) ** 2
    cold, room, hot = (points(built, 250550, 102, t)[1].max() for t in ("0K", "293K", "900K"))
    assert cold == pytest.approx(peak, rel=0.01)
    # a Doppler width much larger than the resonance: the peak goes with 1 / sqrt(T)
    assert room / hot == pytest.approx(math.sqrt(900 / 293.6), rel=0.1)


def test_the_parts_give_the_total(built):
    e, total = points(built, 250550, 1)
    parts = sum(value_at(e, *points(built, 250550, mt)) for mt in (2, 3))
    inside = np.append(True, np.diff(e) > 0) & np.append(np.diff(e) > 0, True)  # not at a step
    assert np.abs(parts / total - 1)[inside].max() < 5e-3
    # MT=3 is not in the file: the sum of (n,n'), (n,2n), capture and (n,p)
    at = {mt: np.interp(1.4e7, *points(built, 250550, mt)) for mt in (3, 4, 16, 102, 103)}
    assert at[3] == pytest.approx(at[4] + at[16] + at[102] + at[103], abs=2e-3)


def test_n2n_is_the_sum_of_its_levels(built):
    one, two = (np.interp(1.3e7, *points(built, zai, 16)) for zai in (250550, 250561))
    assert two / one == pytest.approx(2, abs=5e-3)


def test_no_zeros_out_of_the_reaction(built):
    e, v = points(built, 250550, 16)
    assert (e[0], v[0], v[-1]) == (1.02e7, 0, 0.4)
    assert e[-1] == pytest.approx(1.5e7, rel=1e-5)
    assert points(built, 250550, 103)[0][0] >= 1e6


@pytest.mark.parametrize("files, message", [
    ({"a.endf": endf(25055), "b.endf": endf(26056)[:4000]}, "1 files failed:\nlibrary/b.endf"),
    ({"a.endf": endf(25055), "b.endf": endf(25055)}, "1 files failed"),  # two files of one target
    ({"a.endf": endf(25055)}, "1 targets, but TEST-1 has 2"),
])
def test_an_incomplete_library_gives_no_release(tmp_path, monkeypatch, files, message):
    monkeypatch.chdir(tmp_path)
    with pytest.raises(SystemExit, match=message):
        build(library(tmp_path, files), SCRIPT)
    assert not (tmp_path / "build/pointwise/test1/release/SHA256SUMS").exists()


def test_a_recipe_with_other_temperatures_gives_no_release(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    with pytest.raises(SystemExit, match=r"the temperatures are \[0.0, 600.0\] K, not \[0, 293.6, 900\] K"):
        build(library(tmp_path, GOOD, recipe=recipe([600])), SCRIPT)


def test_another_source_file_stops_the_build(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    good = library(tmp_path, GOOD)
    changed = dataclasses.replace(good, source=dataclasses.replace(good.source, sha256="0" * 64))
    with pytest.raises(SystemExit, match="is not the file of this release"):
        build(changed, SCRIPT)
    assert not (tmp_path / "build/pointwise/test1").exists()


def test_a_download_that_fails(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    good = library(tmp_path, GOOD)
    missing = dataclasses.replace(good.source, url=(tmp_path / "no.tar.gz").as_uri())
    with pytest.raises(SystemExit, match="put it in build/downloads/library.tar.gz"):
        build(dataclasses.replace(good, source=missing), SCRIPT)


def test_a_rustjoy_that_depends_on_the_system_stops_the_build(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(rustjoy, "PURE_LIBM", False)
    with pytest.raises(SystemExit, match="does not give the same results on each system"):
        build(library(tmp_path, GOOD), SCRIPT)
