"""The steps from an ENDF file to the cross sections, one by one."""

import json

import numpy as np
import pytest

from pipeline import pointwise as tool


def test_numbers():
    row = " 1.234567-5" "-1.234567+1" " 253.600001" " 9.99999999" " 1.00000+10" "          3"
    lines = np.frombuffer(row.ljust(81).encode(), np.uint8).reshape(1, 81)
    assert tool.numbers(lines).tolist() == [1.234567e-5, -12.34567, 253.600001, 9.99999999, 1e10, 3]


def test_thin():
    e = np.concatenate([np.geomspace(1, 1e4, 20000), [1e4, 2e4]])  # with a step at 1e4
    v = np.concatenate([1 / np.sqrt(e[:20000]) + 5 * np.exp(-((e[:20000] - 300) / 2) ** 2), [7, 8]])
    x, y = tool.thin(e, v, 1e-3)
    assert len(x) < 1000
    assert (x[0], x[-1], list(y[-3:])) == (e[0], e[-1], [v[-3], 7, 8])
    assert np.abs(tool.value_at(e, x, y) / v - 1).max() < 1.001e-3


def test_value_at_a_step():
    e, v = np.array([1.0, 2, 2, 3]), np.array([1.0, 1, 5, 5])
    assert tool.value_at(np.array([0.5, 1.5, 2, 2, 3, 4]), e, v).tolist() == [0, 1, 1, 5, 5, 0]


@pytest.mark.parametrize("e, v, wanted", [
    ([1, 2, 3, 4], [0, 0, 1, 1], [2, 3, 4]),
    ([1, 2, 3, 3, 4], [1, 1, 1, 0, 0], [1, 2, 3]),
    ([1, 2, 3, 4], [1, 1, 0, 0], [1, 2, 3]),
    ([1, 1, 2], [0, 5, 5], [1, 2]),
])
def test_trim(e, v, wanted):
    assert tool.trim(np.array(e, float), np.array(v, float))[0].tolist() == wanted


def test_the_sums():
    e = np.geomspace(1e-5, 2e7, 50)
    levels, others = {51: 3.0, 91: 4.0}, {104: 1.0, 117: 2.0, 152: 5.0, 200: 6.0, 875: 7.0}
    found = {mt: (e, np.full(50, v)) for mt, v in {1: 38.0, 2: 10.0, **levels, **others}.items()}
    found[4] = (e[20:], np.full(30, 7.0))  # BROADR can lose the start of MT=4 of an isomer
    tool.add_sums(found)
    assert {mt: set(found[mt][1].tolist()) for mt in (4, 16, 3)} == {4: {7}, 16: {7}, 3: {28}}
    # a part that is not there, or a part two times
    found[1] = (e, np.where(e > 1e6, 40.0, 38.0))
    with pytest.raises(ValueError, match="is not the total: 5.0%"):
        tool.add_sums(found)


def test_overview_keeps_the_peaks():
    e = np.geomspace(1e-5, 2e7, 100000)
    v = np.ones_like(e)
    v[[12345, 77777]] = 1000, 0.001
    keep = tool.overview(e, v)
    assert len(keep) <= 4 * tool.INTERVALS
    assert {0, 12345, 77777, 99999} <= set(keep)
    assert keep == sorted(keep)


def test_the_files_of_a_target(tmp_path):
    e = np.geomspace(1e-5, 2e7, 20000)
    v = np.ones_like(e)
    v[12345] = 1000
    assert tool.write({51: (e[:9], v[:9]), 102: (e, v), 103: (e[:9], v[:9])}, tmp_path, 250550) == 20018
    listing = json.loads((tmp_path / "250550.json").read_text())
    files = {p.stem: json.loads(p.read_text()) for p in (tmp_path / "250550").iterdir()}
    assert {mt: x["n"] for mt, x in listing.items()} == {"51": 9, "102": 20000, "103": 9}
    assert {mt: len(x["e"]) for mt, x in files.items()} == {"51": 9, "102": 20000, "103": 9}
    # a large reaction: an overview with its peak. A small one: all its points. A level: only in its own file
    assert len(listing["102"]["e"]) <= 4 * tool.INTERVALS
    assert max(listing["102"]["v"]) == 1000
    assert {k: listing["103"][k] for k in "ev"} == files["103"]
    assert listing["51"] == {"n": 9}
