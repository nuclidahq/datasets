"""The corrections of the original files, and the comparison of the result with them."""

import numpy as np
import pytest
from endf import endf, short_table
from small import recipe

from pipeline import mt5, original
from pipeline import pointwise as tool

MN55 = endf(25055)
RELEASE = "test1-pointwise-v1"


def lines_of(file, place):
    return [line for line in file.splitlines() if line[70:75] == place]


# ---------- the tables that stop too early ----------

@pytest.mark.parametrize("value, more", [(0.05, 2), (0, 1)])
def test_a_table_that_stops_too_early(value, more):
    file = short_table(MN55, value)
    new, changed = original.extend_tables(file)
    assert changed == ["MF=3, MT=103"]
    ((_, (_, x, y, _, _)),), ((_, (_, e, v, ends, laws)),) = (original.tables(lines_of(text, " 3103")) for text in (file, new))
    assert (e[:len(x)], v[:len(y)]) == (x, y)
    assert (e[len(x):], v[len(y):]) == ([1.5e7, 2e7][-more:], [0, 0][-more:])
    assert ends == [len(x), len(e)] and laws[1] == 2
    # the list of the sections has the new number of lines
    (listed,) = [line for line in lines_of(new, " 1451") if line[22:44].split() == ["3", "103"]]
    assert int(listed[44:55]) == len(lines_of(new, " 3103"))
    # nothing else is different, and there is nothing more to do
    assert [x for x in file.splitlines() if x[70:75] not in (" 1451", " 3103")] == [
        x for x in new.splitlines() if x[70:75] not in (" 1451", " 3103")]
    assert original.extend_tables(new) == (new, []) and original.extend_tables(MN55) == (MN55, [])


def test_one_of_two_products_stops_too_early():
    """as in Al27 of ENDF/B-VIII.1"""
    def table(last):
        points = [(1e7, 0), (1.2e7, 1), (last, 2)]
        return [f"{'':44s}{1:11d}{3:11d}", f"{3:11d}{2:11d}", "".join(mt5.endf_number(float(x)) for point in points for x in point)]

    head = f"{'':44s}{2:11d}{0:11d}"
    texts = [head, *table(1.5e7), *table(2e7)]
    new = [f"{text:66s}256510  5{k:5d}" for k, text in enumerate(texts, 1)] + [f"{'':66s}256510  099999", f"{'':66s}2565 0  0    0"]
    file = MN55.splitlines()
    end = next(k for k, line in enumerate(file) if line[66:70] == "   0")
    file = "\n".join(file[:end] + [line.replace("2565", file[1][66:70]) for line in new] + file[end:]) + "\n"
    fixed, changed = original.extend_tables(file)
    assert changed == ["MF=10, MT=5"]
    one, two = (table[1:3] for _, table in original.tables(lines_of(fixed, "10  5")))
    assert one == ([1e7, 1.2e7, 1.5e7, 1.5e7, 2e7], [0, 1, 2, 0, 0])
    assert two == ([1e7, 1.2e7, 2e7], [0, 1, 2])


def test_no_points_are_lost():
    """NJOY would lose the points of all the reactions over 15 MeV"""
    found = tool.process(short_table(MN55, 0.05).encode(), recipe([293.6]), RELEASE)
    for target in found.values():
        data = target.endf["Mn55.endf"]
        assert b"MF=3, MT=103 ends too early in the original: it is 0 from there on" in data
        e, v = tool.sections(np.frombuffer(data, np.uint8).reshape(-1, tool.WIDTH), {16})[16]
        x, y, _ = original.cross_sections(MN55)[16]
        assert set(x[x > 1.5e7]) <= set(e)
        # in the middle between two points: NJOY moves the energies of a step
        assert tool.value_at((x[1:] + x[:-1]) / 2, e, v)[np.diff(x) > 0] == pytest.approx(((y[1:] + y[:-1]) / 2)[np.diff(x) > 0], rel=1e-3)


# ---------- the comparison with the original ----------

@pytest.fixture(scope="module")
def cold():
    """the lines of the pointwise data at 0 K"""
    data = tool.process(MN55.encode(), recipe([293.6]), RELEASE)[0].endf["Mn55.endf"]
    return np.frombuffer(data, np.uint8).reshape(-1, tool.WIDTH)


def test_the_highest_resonance():
    assert 0 < original.highest_resonance(MN55) < 1e6
    assert original.highest_resonance("\n".join(x for x in MN55.splitlines() if x[70:75] != " 2151")) == 0


def test_a_difference_from_the_original(cold):
    wanted, start = original.cross_sections(MN55), original.highest_resonance(MN55)
    tool.check_original(cold, wanted, start)
    e, v = tool.sections(cold, {103})[103]
    # some points less, or another value
    few = np.isin(np.arange(len(e)), [0, len(e) - 1])
    for wrong in (tool.new_table(cold, 103, e[few], v[few]), tool.new_table(cold, 103, e, 1.1 * v)):
        with pytest.raises(ValueError, match="MT=103 is .* b in the original"):
            tool.check_original(wrong, wanted, start)
    tool.check_original(tool.new_table(cold, 103, e, 1.005 * v), wanted, start)


# ---------- the lost part of the fission ----------

def with_fission(cold, lost):
    """the lines with MT=103 as fission, and the original: MT=18 has more than MT=19 from 12 MeV"""
    lines = cold.copy()
    place = (lines[:, 70:75] == np.frombuffer(b" 3103", np.uint8)).all(axis=1)
    lines[place, 72:75] = np.frombuffer(b" 18", np.uint8)
    e, v = tool.sections(lines, {18})[18]
    laws = np.full(len(e) - 1, 2)
    return lines, {18: (e, v + np.where(e >= 1.2e7, lost, 0), laws), 19: (e, v, laws)}


def test_all_the_fission_is_in_the_file(cold):
    """as in Ra223 of JEFF-4.0: RECONR makes the sum of the parts, but the original has more fission"""
    lines, wanted = with_fission(cold, 0.5)
    with pytest.raises(ValueError, match="MT=18 is .* b in the original"):
        tool.check_original(lines, wanted, 1e6)
    fixed, changed = tool.complete_fission(lines, wanted)
    assert changed
    tool.check_original(fixed, wanted, 1e6)
    old, new = (tool.sections(x, {1, 2, 18}) for x in (lines, fixed))
    assert new[18][1] == pytest.approx(wanted[18][1], rel=1e-6)
    # the total has the same part, and the other reactions do not change
    e, v = new[1]
    assert v - old[1][1] == pytest.approx(tool.value_at(e, *new[18]) - tool.value_at(e, *old[18]), abs=1e-6)
    assert (v - old[1][1])[e > 1.3e7] == pytest.approx(0.5, abs=1e-6)
    assert np.array_equal(new[2][1], old[2][1])


def test_the_file_says_what_was_corrected(monkeypatch):
    """all the notes in one file: the lines of the header have a fixed length"""
    monkeypatch.setattr(tool, "complete_fission", lambda lines, wanted: (lines, True))
    monkeypatch.setattr(tool, "complete_inelastic", lambda lines: (lines, True))
    (target,) = [x for t, x in tool.process(short_table(MN55, 0.05).encode(), recipe([293.6]), RELEASE).items() if t]
    header = [line[:66].strip() for line in target.endf["Mn55.endf"].decode().splitlines() if line[70:75] == " 1451"]
    assert {"MT=4 is the sum of its levels: BROADR lost a part of it", "MT=1 and 18 have all the fission: RECONR lost a part of it",
            "MF=3, MT=103 ends too early in the original: it is 0 from there on"} <= set(header)


def test_the_same_fission_does_not_change(cold):
    lines, wanted = with_fission(cold, 0)
    assert tool.complete_fission(lines, wanted) == (lines, False)
    # less than the parts: the sum of RECONR stays
    lines, wanted = with_fission(cold, -0.01)
    assert tool.complete_fission(lines, wanted) == (lines, False)
    tool.check_original(lines, wanted, 1e6)
    del wanted[19]
    assert tool.complete_fission(lines, wanted) == (lines, False)


# ---------- the corrections for older libraries ----------

def test_the_end_of_the_resonances(cold):
    """as in Ti48 of JEFF-3.3: another value is only permitted from the end of the resonances to the next point"""
    wanted = original.cross_sections(MN55)
    x, y, laws = wanted[103]
    k = len(x) // 2
    e, v = tool.sections(cold, {103})[103]
    other = np.where((e >= x[k]) & (e < x[k + 1]), 2 * v, v)
    wrong = tool.new_table(cold, 103, e, other)
    assert tool.check_original(cold, wanted, x[k]) == {}
    assert tool.check_original(wrong, wanted, x[k]) == {103: x[k + 1]}
    for start in (x[k - 1], x[0]):
        with pytest.raises(ValueError, match="MT=103 is .* b in the original"):
            tool.check_original(wrong, wanted, start)


def test_a_reaction_that_is_zero(cold):
    """as in Cs135 of JEFF-3.3. But not if the values come from the resonances"""
    wanted = original.cross_sections(MN55)
    x, y, laws = wanted[103]
    zero = {103: (x, np.zeros_like(y), laws)}
    lines, changed = tool.remove_wrong_points(cold, zero, 0.99 * x[0])
    assert changed == [103]
    assert not tool.sections(lines, {103})[103][1].any()
    assert np.array_equal(tool.sections(lines, {2})[2][1], tool.sections(cold, {2})[2][1])
    assert tool.remove_wrong_points(cold, zero, x[-1]) == (cold, [])
    same, changed = tool.remove_wrong_points(cold, wanted, original.highest_resonance(MN55))
    assert same is cold and changed == []


def test_the_total_is_the_sum_of_its_parts(cold):
    """as in Sc45 of ENDF/B-VII.1"""
    e, v = tool.sections(cold, {1})[1]
    lines, changed = tool.complete_total(tool.new_table(cold, 1, e, np.where(e > 1e6, 1.2 * v, v)))
    assert changed
    assert tool.sections(lines, {1})[1][1] == pytest.approx(v, rel=1e-3)
    assert tool.complete_total(cold) == (cold, False)


def test_the_mass_of_he5():
    lines = [f"{' 2.005000+3 0.000000+0          0          1          1          2':66s} 628 6 29    7",
             f"{' 2.004000+3 0.000000+0          0          1          1          2':66s} 628 6 29    8",
             f"{' 2.005000+3 0.000000+0 1.000000+0 2.000000+0 3.000000+0 4.000000+0':66s} 628 6 29    9",
             f"{' 2.005000+3 0.000000+0          0          1          1          2':66s} 628 3 29    1"]
    new = original.add_masses("\n".join(lines)).splitlines()
    assert new[0] == lines[0].replace("0.000000+0", "4.969001+0")
    assert new[1:] == lines[1:]
