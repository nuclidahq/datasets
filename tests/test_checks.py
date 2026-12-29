"""The physics checks: a nuclide with correct physics passes all of them, and each mistake is found."""

import math
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

from pipeline import checks, group_checks, tape_checks
from pipeline.checks import BOLTZMANN, CHECKS, File

AWR = 58.4269
Q = {1: (0, 0), 2: (0, 0), 4: (0, -1.1e6), 16: (-10.45e6, -10.45e6), 17: (-19e6, -19e6), 28: (-7.36e6, -7.36e6), 51: (0, -1.1e6),
     52: (0, -1.2e6), 102: (7.49e6, 7.49e6), 104: (-7.36e6 + 2.224566e6, -7.36e6 + 2.224566e6)}
RESONANCE = 132.0  # eV


def gas(e, temperature):
    """a constant cross section of 1 b, for a gas of nuclei (the formula of the textbooks)"""
    if not temperature:
        return np.ones_like(e)
    x = np.sqrt(AWR * e / (BOLTZMANN * temperature))
    erf = np.array([math.erf(y) for y in x])
    return (1 + 0.5 / x ** 2) * erf + np.exp(-x * x) / (x * math.sqrt(math.pi))


def nuclide(temperature):
    """something like Co59: potential scattering, a 1/v absorber with one resonance, and four threshold reactions"""
    near = RESONANCE * (1 + np.sinh(np.linspace(-9, 9, 1001)) * 1e-5)
    e = np.unique(np.concatenate([np.geomspace(1e-5, 2e7, 4001), np.linspace(1e6, 2e7, 400), near[near > 0]]))
    e[0], e[-1] = 1e-5, 2e7
    fast = 1 / (1 + (e / 3e6) ** 2)
    xs = {2: (e, 5.5 * gas(e, temperature) * (0.25 + 0.75 * fast))}
    cold = 5.9 / np.sqrt(e) + 30 / (1 + ((e - RESONANCE) / 0.5) ** 2) * (e < 1e4)
    if temperature:
        part = abs(e - RESONANCE) < 30  # 1/v does not change
        cold[part] = [checks.broaden(x, *nuclide(0).xs[102], AWR, temperature) for x in e[part].tolist()]
    xs[102] = e, cold
    for mt, top in ((51, 0.7), (52, 0.4), (16, 0.2), (17, 0.01), (28, 0.05), (104, 0.01)):
        low = -Q[mt][1] * (AWR + 1) / AWR
        x = np.concatenate([[low], e[e > low * 1.00001]])
        xs[mt] = x, top * (1 - np.exp(-(x - low) / 1e6))
    xs[4] = xs[51][0], checks.total_of(xs, {51, 52}, xs[51][0])
    xs[1] = e, checks.total_of(xs, {2, 4, 16, 17, 28, 102, 104}, e)
    return File("Co59", temperature, 27059, 0, AWR, 2e7, 1e5, dict(Q), dict(sorted(xs.items())))


@pytest.fixture(scope="module")
def good():
    return {t: nuclide(t) for t in (0, 293.6, 900)}


def failed(files):
    return {check.id for check in CHECKS if check.run(files)}


def change(files, mt, function, at=(0, 293.6, 900)):
    """the files with another cross section, function(energies, values), at some temperatures"""
    files = {t: replace(f, xs=dict(f.xs), q=dict(f.q)) for t, f in files.items()}
    for t in at:
        e, v = files[t].xs[mt]
        files[t].xs[mt] = function(e.copy(), v.copy())
    return files


def set_at(energy, value):
    def function(e, v):
        v[np.searchsorted(e, energy)] = value
        return e, v
    return function


def test_correct_physics_has_no_problems(good):
    assert {check.name: check.run(good) for check in CHECKS if check.run(good)} == {}


@pytest.mark.parametrize("name, mt, function, temperatures", [
    ("not_negative", 104, set_at(1e7, -0.001), (0,)),
    ("total_positive", 2, set_at(1e3, 0), (0,)),
    ("energies", 102, lambda e, v: (np.concatenate([e[:9], e[8:9], e[8:]]), np.concatenate([v[:9], v[8:9], v[8:]])), (0,)),
    ("energy_range", 1, lambda e, v: (e[:-300], v[:-300]), (0,)),
    ("parts_of_total", 102, set_at(1e4, 50), (0,)),
    ("balance", 2, lambda e, v: (e, v * 1.02), (293.6,)),
    ("levels", 52, lambda e, v: (e, v * 1.1), (900,)),
    ("thresholds", 16, lambda e, v: (np.append(9e6, e), np.append(0.01, v)), (0,)),
    ("reaction_limit", 1, set_at(0.1, 1e7), (0,)),
    ("elastic_limit", 1, set_at(3e6, 400), (0,)),
    ("one_over_v", 102, lambda e, v: (e, v * (1 + e / 1e-4)), (0,)),
    ("slow_elastic", 2, lambda e, v: (e, v * (1 + e / 1e-4)), (0,)),
    ("doppler", 102, lambda e, v: (e, np.where(abs(e - RESONANCE) < 1, v * 1.05, v)), (293.6,)),
    ("doppler", 2, lambda e, v: (e, np.full_like(e, 5.5)), (900,)),  # no broadening
    ("resonance_integral", 102, lambda e, v: (e, np.where(e > 1, v * 1.1, v)), (900,)),
    ("peaks_fall", 102, lambda e, v: (e, np.where(abs(e - RESONANCE) < 5, v * 2, v)), (900,)),
    ("fast_same", 28, lambda e, v: (e, v * 1.02), (293.6,)),
    ("fast_total", 1, lambda e, v: (e, v * 1.5), (0,)),
    ("fast_reactions", 2, lambda e, v: (e, v * 0.2), (0,)),
    ("fast_capture", 102, lambda e, v: (e, np.where(e > 1e6, 0.1, v)), (0,)),
])
def test_a_mistake_in_a_cross_section(good, name, mt, function, temperatures):
    assert name in failed(change(good, mt, function, temperatures))


@pytest.mark.parametrize("name, mt, q", [
    ("level_order", 52, (0, -1.0e6)), ("light_particles", 104, (-5.0e6, -5.0e6)), ("neutrons_out", 17, (-9e6, -9e6)),
    ("fission_energy", 18, (20e6, 20e6))])
def test_a_wrong_q_value(good, name, mt, q):
    files = change(good, 1, lambda e, v: (e, v))
    for f in files.values():
        f.q[mt] = q
    assert name in failed(files)


def test_a_reaction_that_is_not_at_all_the_temperatures(good):
    files = change(good, 1, lambda e, v: (e, v))
    del files[900].xs[28]
    assert "same_reactions" in failed(files)


def test_a_count_of_particles_can_be_more_than_the_total(good):
    files = {t: replace(f, xs={**f.xs, 207: (f.xs[1][0], 2 * f.xs[1][1])}, q={**f.q, 207: (0, 0)}) for t, f in good.items()}
    assert checks.parts_of_total(files) == []


def test_a_wrong_nuclide_or_mass(good):
    assert "identity" in failed({0: replace(good[0], isomer=1)})
    assert "identity" in failed({0: replace(good[0], awr=60.0)})


def test_the_broadening_is_the_formula_of_the_textbooks():
    e = np.geomspace(1e-6, 1e6, 2000)
    for x in (1e-3, 0.0253, 1.0, 100.0):
        # a constant cross section, and 1/v, which does not change
        assert checks.broaden(x, e, np.ones_like(e), AWR, 600) == pytest.approx(gas(np.array([x]), 600)[0], rel=1e-4)
        assert checks.broaden(x, e, 1 / np.sqrt(e), AWR, 600) == pytest.approx(1 / math.sqrt(x), rel=1e-3)


def test_the_integral_of_a_table_that_ends_before_the_limit():
    e, v = np.array([1.0, 2.0, 3.0]), np.array([1.0, 1.0, 1.0])
    assert checks.integral(e, v, 0.5, 10) == pytest.approx(2)
    assert checks.integral(e, v, 1.5, 2.5) == pytest.approx(1)


def test_the_valley_is_not_in_a_resonance():
    e = np.geomspace(1e-5, 1e3, 20001)
    assert 0.55 < checks.valley(e, 1 / np.sqrt(e) + 1e3 / (1 + ((e - 0.46) / 0.05) ** 2) * (e < 0.6)) <= 5


def test_the_q_value_of_a_sum_is_that_of_its_first_level(built):
    data = next(built[2].glob("*-0K-*-endf/Mn55.endf")).read_bytes()
    f = checks.read("Mn55", data)
    assert f.q[4][1] == max(f.q[mt][1] for mt in checks.LEVELS & f.q.keys()) < 0


def test_a_resonance_over_the_end_of_the_range(good):
    """the range ends at 0.8 of the resolved resonances: here on the side of the only resonance"""
    files = {t: replace(f, resonances=(RESONANCE - 0.3) / 0.8) for t, f in good.items()}
    assert checks.peaks_fall(files) is None
    assert checks.peaks_fall(good) == []


def test_neighbours():
    energy = {"Co59": (27059, 0, {102: 7.492e6}), "Co60": (27060, 0, {16: -7.492e6, 102: 9.3e6}), "Co61": (27061, 0, {16: -8e6}),
              "Co58m": (27058, 1, {102: 1e6}), "Fe56": (26056, 0, {102: 7.6e6})}
    found = checks.compare_neighbours(energy)
    assert found["Co59"] == [] and found["Co58m"] is None and found["Fe56"] is None
    assert found["Co60"] == found["Co61"] == ["Co60 + n gives 9.300 MeV, but Co61 needs 8.000 MeV for (n,2n)"]


def test_the_files_of_a_release(built):
    """the format, with a correct file and a file with an error"""
    path = next(built[2].glob("*-0K-*-endf/Mn55.endf"))
    data = path.read_bytes()
    name, found, (za, isomer, q) = checks.check_nuclide("Mn55", {0: data})
    assert (name, za, isomer) == ("Mn55", 25055, 0) and q[102] > 0
    assert len(found) == len(CHECKS) and found["endf_format"] == [] and found["identity"] == []
    place = data.index(b" 3102    9") - 70
    broken = data[:place] + b" 1.x00000+0" + data[place + 11:]
    with pytest.raises(ValueError):
        checks.check_nuclide("Mn55", {0: broken})
    broken = data[:place + 79] + b"7" + data[place + 80:]
    assert checks.check_nuclide("Mn55", {0: broken})[1]["endf_format"]
    assert checks.check_nuclide("Fe55", {0: data})[1]["identity"] == ["the header has the nuclide Mn55"]


def test_the_list_of_the_checks():
    text = (Path(checks.__file__).parent.parent / "CHECKS.md").read_text(encoding="utf-8")
    assert text == checks.markdown(group_checks.CHECKS, tape_checks.DECAY_CHECKS, tape_checks.YIELD_CHECKS), "run: uv run python -m pipeline.checks"
