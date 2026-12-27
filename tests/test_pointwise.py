"""The steps from an ENDF file to the cross sections, one by one."""

import json

import numpy as np
import pytest
import rustjoy
from endf import endf
from rustjoy.operations import Broaden, Keep, Reconstruct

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


def test_value_at_is_the_interpolation_of_numpy():
    e = np.sort(np.random.default_rng(1).uniform(1, 9, 50))
    v = np.random.default_rng(2).uniform(0, 5, 50)
    x = np.sort(np.append(np.linspace(0, 10, 999), e))
    assert tool.value_at(x, e, v) == pytest.approx(np.interp(x, e, v, left=0, right=0), rel=1e-13)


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


def test_the_names_of_nuclides():
    assert [tool.nuclide(*x) for x in ((27059, 0), (95242, 1), (72178, 2), (1, 0), (115290, 0))] == [
        "Co59", "Am242m", "Hf178n", "n1", "Mc290"]


def test_the_json_files_of_a_target():
    e = np.geomspace(1e-5, 2e7, 20000)
    v = np.ones_like(e)
    v[12345] = 1000
    written, points = tool.json_files({51: (e[:9], v[:9]), 102: (e, v), 103: (e[:9], v[:9])}, 250550)
    assert points == 20018
    listing = json.loads(written.pop("250550.json"))
    files = {name.removeprefix("250550/").removesuffix(".json"): json.loads(data) for name, data in written.items()}
    assert {mt: x["n"] for mt, x in listing.items()} == {"51": 9, "102": 20000, "103": 9}
    assert {mt: len(x["e"]) for mt, x in files.items()} == {"51": 9, "102": 20000, "103": 9}
    # a large reaction: an overview with its peak. A small one: all its points. A level: only in its own file
    assert len(listing["102"]["e"]) <= 4 * tool.INTERVALS
    assert max(listing["102"]["v"]) == 1000
    assert {k: listing["103"][k] for k in "ev"} == files["103"]
    assert listing["51"] == {"n": 9}


@pytest.fixture(scope="module")
def endf_file():
    recipe = Reconstruct(tolerance=0.001) | (Keep() & Broaden(temperatures=[293.6], tolerance=0.001))
    (data,) = tool.process(endf(25055).encode(), recipe, "test1-pointwise-v1")[293.6].endf.values()
    return data


@pytest.mark.parametrize("x, text", [
    (1e-5, " 1.000000-5"), (27275.3406, " 27275.3406"), (2e7, " 2.000000+7"), (1.234567e-10, "1.23457-10"),
    (0, " 0.000000+0"), (204.874632, " 204.874632")])
def test_an_endf_number(x, text):
    assert tool.number(x) == text.rjust(11)


def test_a_lost_part_of_the_inelastic_reaction_comes_from_the_levels():
    recipe = Reconstruct(tolerance=0.001) | (Keep() & Broaden(temperatures=[293.6], tolerance=0.001))
    lines = tool.temperatures(recipe.run(rustjoy.Evaluation.from_bytes(endf(25055).encode()))[1].to_bytes())[293.6]
    assert tool.complete_inelastic(lines) == (lines, False)
    broken = lines.copy()
    place = np.flatnonzero((lines[:, 70:75] == np.frombuffer(b" 3  4", np.uint8)).all(axis=1))
    broken[place[4], 11:22] = np.frombuffer(b" 0.000000+0", np.uint8)
    fixed, changed = tool.complete_inelastic(broken)
    assert changed
    (e, v), (x, y) = (tool.sections(part, {4})[4] for part in (lines, fixed))
    assert tool.value_at(e, x, y) == pytest.approx(v, rel=1e-3, abs=1e-6)
    assert x[-1] == tool.sections(lines, {1})[1][0][-1]  # to the highest energy
    # only this reaction is different
    others = [part[(part[:, 70:75] != np.frombuffer(b" 3  4", np.uint8)).any(axis=1)] for part in (lines, fixed)]
    assert np.array_equal(*others)
    tool.check_endf(tool.endf_file(fixed, endf(25055).encode(), ["a note"]))


def test_a_correct_endf_file(endf_file):
    tool.check_endf(endf_file)


@pytest.mark.parametrize("old, new", [
    (b"5.446610+1", b"5.4466x0+1"),  # not a number
    (b" 2.936000+2 0.000000+0", b" 2.936000+2 1.000000-3"),  # the tolerance of NJOY
    (b"1        451", b"1        452"),  # a wrong list of the sections
    (b"2525 3102    2", b"2525 3103    2"),  # a line of another reaction
    (b"2525 3102    2", b"2525 3102    3"),  # a wrong line number
])
def test_a_wrong_endf_file_is_an_error(endf_file, old, new):
    assert old in endf_file
    with pytest.raises(Exception):
        tool.check_endf(endf_file.replace(old, new, 1))


def test_an_endf_file_that_is_not_complete_is_an_error(endf_file):
    lines = endf_file.splitlines(keepends=True)
    for wrong in (lines[:-1], lines[:100] + lines[101:]):
        with pytest.raises(Exception):
            tool.check_endf(b"".join(wrong))


def test_a_section_with_more_than_99999_lines():
    """the line numbers start again at 1, and no value changes"""
    recipe = Reconstruct(tolerance=0.001) | (Keep() & Broaden(temperatures=[293.6], tolerance=0.001))
    lines = tool.temperatures(recipe.run(rustjoy.Evaluation.from_bytes(endf(25055).encode()))[1].to_bytes())[293.6]
    place = np.flatnonzero((lines[:, 70:75] == np.frombuffer(b" 3102", np.uint8)).all(axis=1))
    head, table = (lines[k].tobytes().decode() for k in place[:2])
    n = 300_003
    e, v = np.linspace(1, 9e6, n), np.linspace(1, 2, n)
    values = "".join(tool.number(x) for pair in zip(e.tolist(), v.tolist()) for x in pair)
    long = tool.rows([head[:66], f"{table[:55]}{n:11d}", f"{n:11d}{2:11d}",
                      *(values[k:k + 66] for k in range(0, len(values), 66))], head[66:75])
    long = np.frombuffer(long, np.uint8).reshape(-1, tool.WIDTH)
    assert len(long) > 100_000 and long[99_999].tobytes().endswith(b"    1\n")
    file = tool.endf_file(np.concatenate([lines[:place[0]], long, lines[place[-1] + 1:]]), endf(25055).encode(), ["a note"])
    tool.check_endf(file)
    x, y = tool.sections(np.frombuffer(file, np.uint8).reshape(-1, tool.WIDTH), {102})[102]
    assert np.allclose(x, e, rtol=1e-6, atol=0) and np.allclose(y, v, rtol=1e-6, atol=0)


def test_the_data_of_the_endf_file_is_the_data_of_rustjoy():
    recipe = Reconstruct(tolerance=0.001) | (Keep() & Broaden(temperatures=[293.6], tolerance=0.001))
    original = endf(25055).encode()
    lines = tool.temperatures(recipe.run(rustjoy.Evaluation.from_bytes(original))[1].to_bytes())[293.6]
    file = tool.endf_file(lines, original, ["a note"])
    tool.check_data(file, lines, False)

    written = np.frombuffer(file, np.uint8).reshape(-1, tool.WIDTH)
    place = np.flatnonzero((written[:, 70:75] == np.frombuffer(b" 3102", np.uint8)).all(axis=1))
    # one value set to 0 in the middle: this is valid ENDF-6
    wrong = written.copy()
    wrong[place[9], 33:44] = np.frombuffer(b" 0.000000+0", np.uint8)
    tool.check_endf(wrong.tobytes())
    with pytest.raises(ValueError, match="not the data of rustjoy"):
        tool.check_data(wrong.tobytes(), lines, False)
    # a line that is not there
    with pytest.raises(ValueError, match="lines of data"):
        tool.check_data(np.delete(written, place[9], axis=0).tobytes(), lines, False)
    # (n,n') is not the sum of its levels
    wrong = written.copy()
    place = np.flatnonzero((written[:, 70:75] == np.frombuffer(b" 3  4", np.uint8)).all(axis=1))
    wrong[place[4], 11:22] = np.frombuffer(b" 0.000000+0", np.uint8)
    with pytest.raises(ValueError, match="sum of its levels"):
        tool.check_data(wrong.tobytes(), lines, True)
