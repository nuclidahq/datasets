"""A full build, from the archive of a small library to its release file."""

import dataclasses
import json
import math
import tarfile

import numpy as np
import pytest
from endf import AWR, RESONANCE, WIDTH_G, WIDTH_N, endf
from rustjoy.operations import Broaden, Reconstruct

from pipeline import Library, Source, build
from pipeline.download import sha256
from pipeline.pointwise import value_at


def library(root, files, **changes):
    """a library of these files: {name: text}"""
    folder = root / "original"
    for name, text in files.items():
        (folder / name).parent.mkdir(parents=True, exist_ok=True)
        (folder / name).write_text(text)
    archive = root / "library.tar.gz"
    with tarfile.open(archive, "w:gz") as out:
        out.add(folder, "library")
    values = dict(
        id="test1", label="TEST-1", version=3, source=Source(archive.as_uri(), archive.name, sha256(archive)), licence="CC BY 4.0", citation="A. Author, 2026",
        temperature=293.6, recipe=Reconstruct(tolerance=0.001) | Broaden(temperatures=[293.6], tolerance=0.001), targets=2)
    return Library(**{**values, **changes})


GOOD = {
    "n/Mn055.endf": endf(25055),
    "n/Mn056m.endf": endf(25056, isomer=1, n2n=(875, 876)),
    "CHANGELOG.txt": "not an evaluation\nof a nuclide\n",
    "p/protons.endf": endf(25055, sublibrary=10010),
}


@pytest.fixture(scope="module")
def built(tmp_path_factory):
    root = tmp_path_factory.mktemp("good")
    with pytest.MonkeyPatch.context() as patch:
        patch.chdir(root)
        small = library(root, GOOD)
        build(small)
        first = sha256(root / "build/test1/release/test1-pointwise.tar.gz")
        build(small)
    return root / "build/test1", first


def points(built, zai, mt):
    data = json.loads((built[0] / f"test1/{zai}/{mt}.json").read_text())
    return np.array(data["e"]), np.array(data["v"])


def test_the_release(built):
    work, first = built
    file = work / "release/test1-pointwise.tar.gz"
    # a second build gives the same bytes
    assert sha256(file) == first
    assert (work / "release/SHA256SUMS").read_text() == f"{first}  test1-pointwise.tar.gz\n"
    with tarfile.open(file) as archive:
        names = archive.getnames()
        info = json.load(archive.extractfile("test1/library.json"))
        notice = archive.extractfile("test1/NOTICE.txt").read().decode()
    assert {"test1/250550.json", "test1/250550/102.json", "test1/250561.json"} <= set(names)
    assert (info["id"], info["label"], info["release"], info["targets"]) == ("test1", "TEST-1", "test1-v3", [250550, 250561])
    assert "Cite: A. Author, 2026\nLicence of the original data: CC BY 4.0\n" in notice
    listing = [json.loads((work / f"test1/{zai}.json").read_text()) for zai in (250550, 250561)]
    assert [int(mt) for mt in listing[0]] == [1, 2, 3, 4, 16, 51, 102, 103]
    assert info["points"] == sum(x["n"] for target in listing for x in target.values())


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
        build(library(tmp_path, files))
    assert list((tmp_path / "build/test1/release").iterdir()) == []


def test_another_source_file_stops_the_build(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    good = library(tmp_path, GOOD)
    changed = dataclasses.replace(good, source=dataclasses.replace(good.source, sha256="0" * 64))
    with pytest.raises(SystemExit, match="is not the file of this release"):
        build(changed)
    assert not (tmp_path / "build/test1").exists()


def test_a_download_that_fails(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    good = library(tmp_path, GOOD)
    missing = dataclasses.replace(good.source, url=(tmp_path / "no.tar.gz").as_uri())
    with pytest.raises(SystemExit, match="put it in build/downloads/library.tar.gz"):
        build(dataclasses.replace(good, source=missing))
