"""
Checks of the ENDF files of the decay data and the fission yields. The rules for all the checks are in checks.py.
"""

from dataclasses import dataclass
from functools import partial

from endf_parserpy import EndfParserFactory

from . import decay, yields
from .checks import ENERGY, FORMAT, SUM, VALUES, Check, Suite, endf_format, identity
from .pointwise import nuclide

LIGHT = 4  # A of the largest particle of ternary fission in the sum of the two fragments: it is not one of them


@dataclass
class File:
    name: str
    za: int
    isomer: int
    awr: float
    data: dict  # as in the JSON file
    temperature: None = None


def read(name: str, data: bytes, values) -> File:
    found = EndfParserFactory.create().parse(data.decode("ascii").splitlines())
    head = found[1][451]
    za = round(head["ZA"])
    return File(name, za, head["LISO"], head["AWR"], values(za * 10 + head["LISO"], found[8])[0])


read_decay, read_yields = partial(read, values=decay.values), partial(read, values=yields.values)


# ---------- decay data ----------

def half_life(files):
    data = files[None].data
    if data["half_life"] is None:
        return None
    return [] if data["half_life"] > 0 and data["modes"] else ["it is not stable, but has no half-life or no decay mode"]


def branching(files):
    modes = files[None].data["modes"]
    if not modes:
        return None
    total = sum(x["branching"] for x in modes)
    return [] if abs(total - 1) <= 1e-3 else [f"the sum of the branching ratios is {total:.6g}"]


def decay_energy(files):
    modes = files[None].data["modes"]
    if not modes:
        return None
    return [f"RTYP={x['rtyp']:g}: Q = {x['q'] / 1e3:.6g} keV" for x in modes if x["q"] < 0]


def mean_energies(files):
    data = files[None].data
    if not data["modes"]:
        return None
    # keV
    mean, q = sum(data["energies"].values()) / 1e3, sum(x["branching"] * x["q"] for x in data["modes"]) / 1e3
    return [] if mean <= 1.05 * q + 1 else [f"the mean energies are {mean:.5g} keV, but the mean Q value is {q:.5g} keV"]


def daughters(files):
    """filled in by compare, which has all the nuclides"""


def daughters_of(f: File) -> list[int]:
    return [x["daughter"] for x in f.data["modes"] if x["daughter"] is not None]


def compare(facts: dict[str, list[int]]) -> dict[str, dict]:
    names = facts.keys()
    return {name: {daughters.__name__: [f"{x} is not in the library" for x in dict.fromkeys(nuclide(y // 10, y % 10) for y in found)
                                        if x not in names] if found else None} for name, found in facts.items()}


# ---------- fission yields ----------

def each_energy(f: File):
    """(the energy in eV, its text, [(Z, A, independent, cumulative)])"""
    data = f.data
    for e, one, two in zip(data["energies"], data["independent"], data["cumulative"]):
        yield e, f"{e:.4g} eV", [(p // 10000, p // 10 % 1000, x, y) for p, x, y in zip(data["products"], one, two)]


def yields_not_negative(files):
    return [f"{e}: {sum(min(x, y) < 0 for *_, x, y in found)} products" for _, e, found in each_energy(files[None])
            if any(min(x, y) < 0 for *_, x, y in found)]


def cumulative_yields(files):
    return [f"{e}: {less} products" for _, e, found in each_energy(files[None])
            if (less := sum(y < x * (1 - 1e-3) for *_, x, y in found))]


def two_fragments(files):
    sums = ((e, sum(x for _, a, x, _ in found if a > LIGHT)) for _, e, found in each_energy(files[None]))
    return [f"{e}: the sum is {total:.6g}" for e, total in sums if abs(total - 2) > 2e-3]


def protons(files):
    f = files[None]
    sums = ((e, sum(z * x for z, _, x, _ in found)) for _, e, found in each_energy(f))
    return [f"{e}: the products have {total:.5g} protons, and not {f.za // 1000}" for e, total in sums if abs(total - f.za // 1000) > 0.1]


def fission_neutrons(files):
    f = files[None]
    problems = []
    for energy, e, found in each_energy(f):
        # the neutron that starts the fission has an energy: 0 is for spontaneous fission
        free = f.za % 1000 + (energy > 0) - sum(a * x for _, a, x, _ in found)
        if not 1.5 <= free <= 5.5:
            problems.append(f"{e}: {free:.4g} neutrons")
    return problems


COMMON = [
    Check(FORMAT, "ENDF-6 format", "endf-parserpy (IAEA) can read the file with its strict settings, and the line numbers and the "
          "list of sections are correct", endf_format),
    Check(FORMAT, "Nuclide, mass", "The header has the nuclide of the file, and the mass agrees with the mass number within 0.25 u",
          identity)]
DECAY_CHECKS = [
    *COMMON,
    Check(VALUES, "Half-life", "A nuclide that is not stable has a half-life and a decay mode", half_life),
    Check(VALUES, "Daughters", "All the daughters are in the library", daughters),
    Check(SUM, "Branching ratios", "The sum of the branching ratios is 1 (0.001)", branching),
    Check(ENERGY, "Q values", "No Q value is negative", decay_energy),
    Check(ENERGY, "Mean energies", "The mean energies of the radiation are together not more than the mean Q value (5 % and 1 keV)",
          mean_energies)]
YIELD_CHECKS = [
    *COMMON,
    Check(VALUES, "No negative values", "No yield is less than zero", yields_not_negative),
    Check(VALUES, "Cumulative yields", "No cumulative yield is less than the independent yield (0.1 %)", cumulative_yields),
    Check(SUM, "Two fragments", "The sum of the independent yields is 2 (0.002), without the products up to A = 4", two_fragments),
    Check(SUM, "Protons", "The products together have the protons of the nucleus (0.1)", protons),
    Check(SUM, "Neutrons", "The neutrons that are not in the products are from 1.5 to 5.5 for one fission", fission_neutrons)]

SUITES = {"decay": Suite(DECAY_CHECKS, read_decay, daughters_of, compare),
          "nfy": Suite(YIELD_CHECKS, read_yields, None, None), "sfy": Suite(YIELD_CHECKS, read_yields, None, None)}
