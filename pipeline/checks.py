"""
Checks of the ENDF files of a release: the format, and the physics.

The checks read the finished files, and do not use the code that calculated them. A failed check does not stop a release: the
values come from the original library, and are not changed here. It shows the user where to be careful.

CHECKS.md lists them: "uv run python -m pipeline.checks" writes it again after a change.

Units: eV, barns and K. AWR is the mass of the target divided by the mass of the neutron.
"""

import math
import os
import tarfile
from collections.abc import Callable
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from .pointwise import (
    BALANCE_MIN,
    LEVELS,
    NONELASTIC,
    SUMS,
    WIDTH,
    check_endf,
    nuclide,
    numbers,
    sections,
    value_at,
)

BOLTZMANN = 8.617333e-5  # eV/K
NEUTRON = 1.00866492  # mass in u
WAVE = 4.5508e-10  # cm: the reduced wave length of a neutron of 1 eV, for a target that does not move
CM2 = 1e24  # barns
LIGHTEST = 1e-5  # eV: the lowest energy of a file
FAST = 14e6  # eV

# two reactions with the same product nucleus: the second has the light particle in two parts, and needs its binding energy
BINDING = [(104, 28, 2.224566e6), (105, 32, 6.257233e6), (105, 41, 8.481798e6), (106, 44, 7.718043e6), (106, 115, 5.493478e6),
           (107, 116, 19.813864e6), (107, 34, 20.577620e6), (33, 42, 8.481798e6)]


@dataclass
class File:
    """an ENDF file, at one temperature"""
    name: str  # of the file: Co59
    temperature: float  # in the header
    za: int
    isomer: int
    awr: float
    highest: float  # the highest energy
    resonances: float  # the end of the resolved resonances (LIGHTEST if there are none)
    q: dict  # {MT: (QM, QI)}
    xs: dict  # {MT: (energies, values)}, or {MT: the values of all the groups} for a groupwise file
    products: dict = field(default_factory=dict)  # {(MT, ZA, state): the values of all the groups}, only groupwise

    @property
    def radius(self) -> float:
        """of the nucleus and the force around it, in cm: a large estimate"""
        return (1.35 * max(self.awr, 1) ** (1 / 3) + 1.8) * 1e-13

    def threshold(self, mt: int) -> float:
        """the lowest energy of the neutron for the reaction, from the conservation of energy and momentum"""
        return max(0.0, -self.q[mt][1] * (self.awr + 1) / self.awr)

    def quantum(self, e):
        """pi (R + wave length)^2: the largest possible reaction cross section of a nucleus with the radius R. A resonance can
        also have a neutron with 1 or 2 units of angular momentum from farther away (p and d waves): this makes the wave length
        3 times larger here, but not for slow neutrons"""
        e = np.asarray(e, float)
        wave = np.where(e < 1, 1, 3) * WAVE / np.sqrt(e) * (self.awr + 1) / self.awr
        return math.pi * (self.radius + wave) ** 2 * CM2


@dataclass
class Check:
    group: str
    name: str
    text: str  # what is correct
    run: Callable  # ({temperature: File}) -> the problems, an empty list if there are none, None if it is not for this nuclide

    @property
    def id(self) -> str:
        return self.run.__name__


def read(name: str, data: bytes) -> File:
    lines = np.frombuffer(data, np.uint8).reshape(-1, WIDTH)
    place = lines[:, 70:75]
    # the lines of the header, without the line of the tape before it
    one, two, three, four = (numbers(lines[k:k + 1]) for k in range(1, 5))
    resonance = np.flatnonzero((place == np.frombuffer(b" 2151", np.uint8)).all(axis=1))
    first = np.append(True, (place[1:] != place[:-1]).any(axis=1)) & (lines[:, 71] == ord("3")) & (lines[:, 70] == ord(" "))
    first &= (lines[:, 72:75] != np.frombuffer(b"  0", np.uint8)).any(axis=1)
    q = {int(lines[k, 72:75].tobytes()): tuple(numbers(lines[k + 1:k + 2])[:2].tolist()) for k in np.flatnonzero(first)}
    for mt, parts in SUMS.items():  # NJOY writes 0 for the sums that it makes
        if mt in q and parts & q.keys():
            q[mt] = tuple(q[mt][k] or max(q[part][k] for part in parts & q.keys()) for k in (0, 1))
    return File(name, float(four[0]), round(one[0]), int(two[3]), float(one[1]), float(three[1]),
                float(numbers(lines[resonance[2:3]])[1]) if len(resonance) > 2 else LIGHTEST, q, sections(lines, set(range(1, 1000))))


# ---------- tools ----------

def at(e) -> str:
    return f"{e / 1e6:.4g} MeV" if e >= 1e5 else f"{e:.4g} eV"


def total_of(xs: dict, parts, e):
    """the sum of some reactions at the energies e"""
    return sum((value_at(e, *xs[mt]) for mt in sorted(parts & xs.keys())), np.zeros_like(e))


def grid(*tables):
    """all the energies of the tables. Not the points at a step: NJOY moves one of its two energies"""
    e = np.unique(np.concatenate([e for e, _ in tables]))
    far = np.diff(e) > 2e-6 * e[1:]
    return e[np.append(True, far) & np.append(far, True)]


def worst(e, value, wanted, limit):
    """the largest relative difference of value and wanted, and its energy: None if it is not over the limit. Differences under
    1 mb are rounding"""
    if not len(e):
        return None
    error = np.abs(value - wanted)
    error = np.where(error > BALANCE_MIN, error / np.maximum(np.abs(wanted), 1e-30), 0)
    k = int(np.argmax(error))
    return (float(error[k]), float(e[k])) if error[k] > limit else None


def integral(e, v, low, high, power=0):
    """the integral of v E^power from low to high"""
    ends = [x for x in (np.nextafter(e[0], 0), np.nextafter(e[-1], np.inf)) if low < x < high]  # zero from here
    x = np.unique(np.concatenate([[low], e[(e > low) & (e < high)], ends, [high]]))
    y = value_at(x, e, v)
    middle = (x[1:] * x[:-1]) ** (power / 2) if power else 1
    return float(((y[1:] + y[:-1]) / 2 * np.diff(x) * middle).sum())


NODES, WEIGHTS = np.polynomial.legendre.leggauss(4)


def broaden(e0, e, v, awr, temperature):
    """the cross section at the energy e0 of a gas of nuclei with a temperature, from the cross section at 0 K. This is the exact
    integral over the speeds of the nuclei"""
    alpha = awr / (BOLTZMANN * temperature)
    y = math.sqrt(alpha * e0)
    low, high = max(y - 6, 0), y + 6
    x = np.sqrt(alpha * e[(e > low * low / alpha) & (e < high * high / alpha)])
    x = np.unique(np.concatenate([x, np.linspace(low, high, 241)]))
    middle, half = (x[1:] + x[:-1]) / 2, np.diff(x) / 2
    x = (middle[:, None] + half[:, None] * NODES).ravel()
    weight = (half[:, None] * WEIGHTS).ravel()
    sigma = np.interp(x * x / alpha, e, v)
    kernel = np.exp(-(x - y) ** 2) - np.exp(-(x + y) ** 2)
    return float((weight * x * x * sigma * kernel).sum() / (y * y * math.sqrt(math.pi)))


def doppler_range(file: File) -> float:
    """BROADR changes the cross sections up to the first threshold, the end of the resolved resonances, or 1 MeV"""
    limits = [1e6] + [file.xs[mt][0][0] for mt in file.xs if file.xs[mt][0][0] > 1]
    if file.resonances > 2 * LIGHTEST:
        limits.append(file.resonances)
    return 0.8 * min(limits)


def valley(e, v) -> float:
    """the energy from 0.1 to 5 eV where the cross section is the lowest, compared with 1/v: not in a resonance"""
    x = np.concatenate([[0.1], e[(e > 0.1) & (e < 5)], [5]])
    return float(x[np.argmin(value_at(x, e, v) * np.sqrt(x))])


def slope(e, v, low, high):
    """n, if the cross section is proportional to E^n between two energies"""
    a, b = value_at(np.array([low, high]), e, v)
    return math.log(b / a) / math.log(high / low) if a > 0 and b > 0 else None


# ---------- the format ----------

def endf_format(files):
    """filled in by check_nuclide, which has the text of the files"""


def identity(files):
    problems = []
    for t, f in files.items():
        if nuclide(f.za, f.isomer) != f.name:
            problems.append(f"the header has the nuclide {nuclide(f.za, f.isomer)}")
        if abs(f.awr * NEUTRON - f.za % 1000) > 0.25:
            problems.append(f"the mass is {f.awr * NEUTRON:.4f} u, but A is {f.za % 1000}")
    return list(dict.fromkeys(problems))


# ---------- the values ----------

def energies(files):
    problems = []
    for t, f in files.items():
        for mt, (e, _) in f.xs.items():
            step = np.diff(e)
            if (step < 0).any() or ((step[1:] == 0) & (step[:-1] == 0)).any():
                problems.append(f"MT={mt}, {t:g} K")
    return problems


def energy_range(files):
    problems = []
    for t, f in files.items():
        e = f.xs[1][0]
        if e[0] > LIGHTEST * 1.001 or abs(e[-1] / f.highest - 1) > 1e-3:
            problems.append(f"{t:g} K: the total is from {at(e[0])} to {at(e[-1])}, the header has {at(f.highest)}")
        problems += [f"MT={mt}, {t:g} K: more than {at(f.highest)}" for mt, (x, _) in f.xs.items() if x[-1] > f.highest * 1.001]
    return problems


def not_negative(files):
    problems = []
    for t, f in files.items():
        for mt, (e, v) in f.xs.items():
            k = int(np.argmin(v))
            if v[k] < 0:
                problems.append(f"MT={mt}, {t:g} K: {v[k]:.3g} b at {at(e[k])}")
    return problems


def total_positive(files):
    problems = []
    for t, f in files.items():
        for mt, name in ((1, "total"), (2, "elastic")):
            e, v = f.xs[mt]
            zero = np.flatnonzero(v[:-1] <= 0)
            if len(zero):
                problems.append(f"{name}, {t:g} K: {v[zero[0]]:.3g} b at {at(e[zero[0]])}")
    return problems


def same_reactions(files):
    names = [set(f.xs) for f in files.values()]
    return [f"MT={mt} is not at all the temperatures" for mt in sorted(set.union(*names) - set.intersection(*names))]


# ---------- the sums ----------

def balance(files):
    problems = []
    for t, f in files.items():
        parts = {2} | (NONELASTIC & f.xs.keys())
        for mt in (4, 16):  # only the levels are in the file
            if mt not in f.xs:
                parts |= SUMS[mt]
        e = grid(f.xs[1])
        if bad := worst(e, total_of(f.xs, parts, e), value_at(e, *f.xs[1]), 0.005):
            problems.append(f"{t:g} K: {bad[0]:.2%} at {at(bad[1])}")
    return problems


def levels(files):
    problems, found = [], False
    for t, f in files.items():
        for mt, parts in SUMS.items():
            if mt in f.xs and parts & f.xs.keys():
                found = True
                e = grid(f.xs[mt])
                if bad := worst(e, total_of(f.xs, parts, e), value_at(e, *f.xs[mt]), 0.005):
                    problems.append(f"MT={mt}, {t:g} K: {bad[0]:.2%} at {at(bad[1])}")
    return problems if found else None


PRODUCTION = set(range(201, 208))  # the number of particles: one reaction can give more than one


def parts_of_total(files):
    problems = []
    for t, f in files.items():
        for mt in sorted(f.xs.keys() - {1} - PRODUCTION):
            e = grid(f.xs[mt])
            total, v = value_at(e, *f.xs[1]), value_at(e, *f.xs[mt])
            over = np.where(v - total > BALANCE_MIN, v / np.maximum(total, 1e-30) - 1, 0)
            if len(e) and over.max() > 0.005:
                problems.append(f"MT={mt}, {t:g} K: {over.max():.2%} more at {at(e[np.argmax(over)])}")
    return problems


# ---------- the conservation of energy ----------

def thresholds(files):
    problems, found = [], False
    for t, f in files.items():
        for mt, (e, v) in f.xs.items():
            if mt in (1, 2, 3, 5) or f.q[mt][1] >= 0:
                continue
            found = True
            low = f.threshold(mt)
            place = np.flatnonzero((e < low * (1 - 1e-3)) & (v > 1e-9))
            if len(place):
                problems.append(f"MT={mt}, {t:g} K: {v[place[-1]]:.2g} b at {at(e[place[-1]])}, but the threshold is {at(low)}")
    return problems if found else None


def level_order(files):
    f = files[min(files)]
    q = [(mt, f.q[mt][1]) for mt in sorted(LEVELS - {91}) if mt in f.q]
    if len(q) < 2:
        return None
    return [f"MT={b}: {at(-y)}, but MT={a}: {at(-x)}" for (a, x), (b, y) in zip(q, q[1:]) if y > x + 1]


def light_particles(files):
    q, problems, found = files[min(files)].q, [], False
    for one, two, energy in BINDING:
        if one in q and two in q:
            found = True
            error = q[one][0] - q[two][0] - energy
            if abs(error) > 5e4:
                problems.append(f"MT={one} and MT={two}: {error / 1e6:+.3f} MeV")
    return problems if found else None


def neutrons_out(files):
    q = files[min(files)].q
    chain = [(mt, q[mt][0]) for mt in (102, 16, 17, 37, 152, 153, 160, 161) if mt in q]
    if len(chain) < 2:
        return None
    return [f"Q of MT={b} is {y / 1e6:.3f} MeV, and of MT={a} {x / 1e6:.3f} MeV" for (a, x), (b, y) in zip(chain, chain[1:]) if y >= x]


def fission_energy(files):
    f = files[min(files)]
    if 18 not in f.q:
        return None
    q = f.q[18][0] / 1e6
    return [] if 140 < q < 240 else [f"Q is {q:.4g} MeV"]


# ---------- the limits of quantum mechanics ----------

def reaction_limit(files):
    f = files[0]
    e = grid(f.xs[1])
    part = (value_at(e, *f.xs[1]) - value_at(e, *f.xs[2])) / f.quantum(e)
    k = int(np.argmax(part))
    return [f"{part[k]:.2f} times the limit at {at(e[k])}"] if part[k] > 1 else []


def elastic_limit(files):
    f = files[0]
    e = grid(f.xs[1])
    total, elastic = value_at(e, *f.xs[1]), value_at(e, *f.xs[2])
    low = total ** 2 / (4 * f.quantum(e))
    part = np.where(low - elastic > BALANCE_MIN, elastic / np.maximum(low, 1e-30), 1)
    k = int(np.argmin(part))
    return [f"{part[k]:.2f} of the minimum at {at(e[k])}"] if part[k] < 0.99 else []


# ---------- slow neutrons ----------

def one_over_v(files):
    f, problems, found = files[0], [], False
    for mt, (e, v) in f.xs.items():
        if mt in (1, 2, 3, 5) or e[0] > LIGHTEST * 1.001 or f.q[mt][1] <= 0 or value_at(np.array([1e-4]), e, v)[0] < 1e-9:
            continue
        found = True
        n = slope(e, v, 1e-5, 1e-4)
        if n is None or abs(n + 0.5) > 0.02:
            problems.append(f"MT={mt}: E^{n:.3f}" if n is not None else f"MT={mt}: zero")
    return problems if found else None


def slow_elastic(files):
    n = slope(*files[0].xs[2], 1e-5, 1e-4)
    return [] if n is not None and abs(n) < 0.02 else [f"E^{n:.3f}" if n is not None else "zero"]


# ---------- the temperature ----------

def doppler(files):
    cold, problems = files[0], []
    top = doppler_range(cold)
    e, v = cold.xs[1]
    inside = np.flatnonzero((e[1:-1] < top) & (e[1:-1] > 0.1) & (v[1:-1] > v[2:]) & (v[1:-1] >= v[:-2])) + 1
    peaks = e[inside[np.argsort(v[inside])[-12:]]]
    points = np.sort(np.concatenate([np.geomspace(2e-5, top, 36), peaks]))
    for t, f in files.items():
        if not t:
            continue
        for mt in (2, 18, 102):
            if mt not in f.xs or cold.xs[mt][0][0] > LIGHTEST * 1.001:
                continue
            wanted = np.array([broaden(x, *cold.xs[mt], cold.awr, t) for x in points.tolist()])
            value = value_at(points, *f.xs[mt])
            error = np.where(np.abs(value - wanted) > BALANCE_MIN, np.abs(value - wanted) / np.maximum(wanted, 1e-30), 0)
            k = int(np.argmax(error))
            if error[k] > 0.02:
                problems.append(f"MT={mt}, {t:g} K: {error[k]:.1%} at {at(points[k])}")
    return problems


def resonance_integral(files):
    problems, found = [], False
    high = min(1e5, files[0].highest)
    for mt in (18, 102):
        if mt not in files[0].xs or files[0].xs[mt][0][0] > LIGHTEST * 1.001:
            continue
        low = valley(*files[0].xs[mt])
        cold = integral(*files[0].xs[mt], low, high, -1)
        if cold < BALANCE_MIN:
            continue
        found = True
        for t, f in files.items():
            warm = integral(*f.xs[mt], low, high, -1)
            if abs(warm / cold - 1) > 0.02:
                problems.append(f"MT={mt}, {t:g} K: {warm / cold - 1:+.1%}")
    return problems if found else None


def peaks_fall(files):
    """follows the highest resonance at 0 K"""
    cold, before, problems = files[0], None, []
    if cold.resonances <= 10 or 102 not in cold.xs:
        return None
    e, v = cold.xs[102]
    low = valley(e, v)
    top = doppler_range(cold)
    # complete resonances only: not the side of one that is over the end of the range
    inside = np.flatnonzero((e[1:-1] > 1.5 * low) & (e[1:-1] < top) & (v[1:-1] > v[2:]) & (v[1:-1] >= v[:-2])) + 1
    if not len(inside):
        return None
    peak = inside[np.argmax(v[inside])]
    # a resonance: much more than 1/v
    if v[peak] * math.sqrt(e[peak]) < 5 * value_at(np.array([low]), e, v)[0] * math.sqrt(low):
        return None
    width = math.sqrt(4 * e[peak] * BOLTZMANN * max(files) / cold.awr)  # of the broadening
    near = e[peak] - 2 * width, min(e[peak] + 2 * width, top)
    for t, f in files.items():
        x, y = f.xs[102]
        highest = y[(x > near[0]) & (x < near[1])].max(initial=0)
        if before is not None and highest > before[1] * 1.005:
            problems.append(f"{highest:.4g} b at {t:g} K, but {before[1]:.4g} b at {before[0]:g} K, near {at(e[peak])}")
        before = t, highest
    return problems


def fast_same(files):
    problems = []
    for mt in files[0].xs:
        cold = integral(*files[0].xs[mt], 1e6, files[0].highest)
        if cold < 1e3:  # 1 mb over 1 MeV
            continue
        for t, f in files.items():
            if t and mt in f.xs and abs(integral(*f.xs[mt], 1e6, f.highest) / cold - 1) > 0.005:
                problems.append(f"MT={mt}, {t:g} K: {integral(*f.xs[mt], 1e6, f.highest) / cold - 1:+.2%}")
    return problems


# ---------- fast neutrons ----------

def black(f: File, value: float, discs: int) -> list[str]:
    """compare a cross section at 14 MeV with a black disc of the size of the nucleus"""
    radius = 1.4e-13 * f.awr ** (1 / 3) + WAVE / math.sqrt(FAST) * (f.awr + 1) / f.awr
    wanted = discs * math.pi * radius ** 2 * CM2
    return [f"{value:.3g} b, not {wanted:.3g} b"] if abs(value / wanted - 1) > 0.3 else []


def fast_total(files):
    f = files[0]
    if f.awr < 20 or f.highest < FAST:
        return None
    return black(f, float(value_at(np.array([FAST]), *f.xs[1])[0]), 2)


def fast_reactions(files):
    f = files[0]
    if f.awr < 20 or f.highest < FAST:
        return None
    x = np.array([FAST])
    return black(f, float((value_at(x, *f.xs[1]) - value_at(x, *f.xs[2]))[0]), 1)


def fast_capture(files):
    f = files[0]
    if 102 not in f.xs or f.awr < 20 or f.highest < FAST:
        return None
    value = float(value_at(np.array([FAST]), *f.xs[102])[0]) * 1000
    return [f"{value:.3g} mb"] if not 0.05 < value < 10 else []


# ---------- the other nuclides ----------

def neighbours(files):
    """filled in by check_release, which has all the nuclides"""


def compare_neighbours(energy: dict[str, dict]) -> dict[str, list[str] | None]:
    """the energy that nucleus A gives when it takes a neutron is the energy to take it out of nucleus A + 1"""
    ground = {za: name for name, (za, isomer, _) in energy.items() if not isomer}
    found = {name: None for name in energy}
    for za, name in ground.items():
        other = ground.get(za + 1)
        one, two = energy[name][2].get(102), other and energy[other][2].get(16)
        if one is None or two is None:
            continue
        for x in (name, other):
            found[x] = found[x] or []
        if abs(one + two) > 2e5:
            text = f"{name} + n gives {one / 1e6:.3f} MeV, but {other} needs {-two / 1e6:.3f} MeV for (n,2n)"
            found[name].append(text)
            found[other].append(text)
    return found


# ---------- all the checks ----------

FORMAT, VALUES, SUM, ENERGY, QUANTUM, SLOW, HEAT, FAST_GROUP = (
    "Format", "Values", "Sums", "Conservation of energy", "Limits of quantum mechanics", "Slow neutrons", "Temperature",
    "Fast neutrons")
CHECKS = [
    Check(FORMAT, "ENDF-6 format", "endf-parserpy (IAEA) can read the file with its strict settings, and the line numbers and the "
          "list of reactions are correct", endf_format),
    Check(FORMAT, "Nuclide, mass, temperature", "The header has the nuclide and the temperature of the file, and the mass agrees "
          "with the mass number within 0.25 u", identity),
    Check(FORMAT, "Order of the energies", "The energies increase, with at most two equal energies (a step)", energies),
    Check(FORMAT, "Energy range", "The total is from 0.00001 eV to the highest energy in the header, and no reaction goes over "
          "it", energy_range),
    Check(FORMAT, "Same reactions", "The files of all the temperatures have the same reactions", same_reactions),
    Check(VALUES, "No negative values", "No cross section is less than zero", not_negative),
    Check(VALUES, "Total and elastic more than zero", "The total and the elastic cross section are more than zero at all the "
          "energies", total_positive),
    Check(VALUES, "No part more than the total", "No reaction is more than the total (0.5 %). Not for MT=201 to 207, which count particles", parts_of_total),
    Check(SUM, "Total", "The total is the sum of all the reactions (0.5 %)", balance),
    Check(SUM, "Levels", "(n,n'), (n,2n), fission, (n,p), (n,d), (n,t), (n,h) and (n,α) are the sums of their levels (0.5 %)",
          levels),
    Check(ENERGY, "Thresholds", "A reaction that needs energy is zero below its threshold, which is calculated from its Q value "
          "and the mass (0.1 %)", thresholds),
    Check(ENERGY, "Order of the levels", "Each level of (n,n') needs more energy than the level before it", level_order),
    Check(ENERGY, "Light particles", "The Q values of reactions with the same product nucleus, for example (n,d) and (n,np), "
          "differ by the binding energy of the light particle (0.05 MeV)", light_particles),
    Check(ENERGY, "Neutrons out", "(n,γ), (n,2n), (n,3n), ... each need more energy than the one before", neutrons_out),
    Check(ENERGY, "Energy of fission", "The Q value of fission is from 140 to 240 MeV", fission_energy),
    Check(ENERGY, "Neighbour nuclides", "The Q value of (n,γ) of a nuclide agrees with (n,2n) of the nuclide with one more "
          "neutron (0.2 MeV)", neighbours),
    Check(QUANTUM, "Largest reaction cross section", "Total without elastic is not more than π(R + ƛ)², with R the radius of the "
          "nucleus and ƛ the wave length of the neutron. From 1 eV, with 3ƛ for the resonances of p and d waves (0 K)", reaction_limit),
    Check(QUANTUM, "Smallest elastic cross section", "Elastic is not less than total² / 4π(R + ƛ)²: a nucleus that absorbs also "
          "scatters (0 K)", elastic_limit),
    Check(SLOW, "1/v law", "Reactions that give energy are proportional to 1/v below 0.0001 eV (0 K)", one_over_v),
    Check(SLOW, "Elastic below 0.0001 eV", "The elastic cross section is constant below 0.0001 eV (0 K)", slow_elastic),
    Check(HEAT, "Doppler broadening", "Elastic, fission and (n,γ) agree with a separate calculation of the broadening from the "
          "data at 0 K, at 36 energies and the 12 highest resonances (2 %)", doppler),
    Check(HEAT, "Resonance integral", "The resonance integral of fission and (n,γ), from the lowest point between 0.1 and 5 eV "
          "to 0.1 MeV, does not change with the temperature (2 %)", resonance_integral),
    Check(HEAT, "Resonance peaks", "The highest resonance of (n,γ) does not increase with the temperature (0.5 %)", peaks_fall),
    Check(HEAT, "Integral over 1 MeV", "The integral of each reaction over 1 MeV does not change with the temperature (0.5 %)",
          fast_same),
    Check(FAST_GROUP, "Total at 14 MeV", "The total agrees with a black disc of the size of the nucleus, 2π(R + ƛ)² with "
          "R = 1.4 A^(1/3) fm (30 %, from A = 20)", fast_total),
    Check(FAST_GROUP, "Reactions at 14 MeV", "Total without elastic agrees with the same disc, π(R + ƛ)² (30 %, from A = 20)",
          fast_reactions),
    Check(FAST_GROUP, "(n,γ) at 14 MeV", "(n,γ) is from 0.05 to 10 mb (from A = 20)", fast_capture),
]


def reaction_energies(f: File) -> tuple[int, int, dict]:
    return f.za, f.isomer, {mt: q for mt, (q, _) in f.q.items()}


def neighbour_checks(facts: dict[str, tuple]) -> dict[str, dict]:
    return {name: {neighbours.__name__: found} for name, found in compare_neighbours(facts).items()}


@dataclass
class Suite:
    """the checks for one kind of release"""
    checks: list[Check]
    read: Callable  # (name, ENDF file) -> File
    # for the checks that need all the nuclides
    facts: Callable | None = reaction_energies  # (File) -> what "compare" needs of a nuclide
    compare: Callable | None = neighbour_checks  # ({name: its facts}) -> {name: {check: its problems, or None}}


POINTWISE = Suite(CHECKS, read)


def check_nuclide(name: str, data: dict[float, bytes], suite: Suite = POINTWISE):
    """(name, {check: its problems, or None if it is not for this nuclide}, its facts for the comparison with the others) for the
    files of a nuclide at all the temperatures"""
    broken = []
    for t, content in data.items():
        try:
            check_endf(content)
        except Exception as error:
            broken.append(("" if t is None else f"{t:g} K: ") + str(error).splitlines()[0])
    files = {t: suite.read(name, content) for t, content in data.items()}
    found = {check.id: check.run(files) for check in suite.checks} | {endf_format.__name__: broken}
    found[identity.__name__] += [f"the header has {f.temperature:g} K, not {t:g} K" for t, f in files.items() if f.temperature != t]
    return name, found, suite.facts(files[min(files)]) if suite.facts else None


def nuclides(archives: dict[float, Path]):
    """(name, {temperature: its ENDF file}) of each nuclide of a release, one by one"""
    streams = [tarfile.open(path, "r|gz") for path in archives.values()]
    for members in zip(*streams, strict=True):
        names = {Path(member.name).name for member in members}
        if len(names) != 1:
            raise SystemExit("the archives do not have the same files in the same order")
        name = names.pop()
        if name.endswith(".endf"):
            yield name.removesuffix(".endf"), {t: stream.extractfile(member).read()
                                               for t, stream, member in zip(archives, streams, members)}


def check_release(archives: dict[float, Path], suite: Suite = POINTWISE) -> dict[str, dict]:
    """{nuclide: {check: its problems, or None}} for the archives with the ENDF files at each temperature"""
    results, tasks = [], set()
    with ProcessPoolExecutor() as pool:
        for name, data in nuclides(archives):
            tasks.add(pool.submit(check_nuclide, name, data, suite))
            if len(tasks) > 2 * os.cpu_count():
                done, tasks = wait(tasks, return_when=FIRST_COMPLETED)
                results += [task.result() for task in done]
        results += [task.result() for task in tasks]
    others = suite.compare({name: facts for name, _, facts in results}) if suite.compare else {}
    return {name: found | others.get(name, {}) for name, found, _ in results}


def markdown(groupwise: list[Check], decay: list[Check], yields: list[Check]) -> str:
    """the list of the checks, for CHECKS.md"""
    def table(checks):
        return ["| Group | Check | What is correct | ID |", "|---|---|---|---|",
                *(f"| {x.group} | {x.name} | {x.text} | `{x.id}` |" for x in checks)]

    return "\n".join([
        "# Checks", "",
        "Every nuclide of a release has these checks of its ENDF files. The results are in the report",
        "(`<release>-report.pdf`), and in `<release>-checks.json` for programs, with the ID of the check.", "",
        "- **passed:** the data agrees with the check.",
        "- **failed:** it does not. The report says where. Usually this is a problem of the original evaluation. We do not change",
        "  the data, and it does not stop a release.",
        "- **not used:** the check is not for this nuclide. For example, it has no fission.", "",
        "The number in brackets is the limit. A check with a limit is a warning to look at the data, and not a proof of an error.",
        "R is the radius of the nucleus, and ƛ the wave length of the neutron divided by 2π.", "",
        "The build of the cross sections also compares every line of data with the output of rustjoy. A difference there, or a file",
        "that is not valid ENDF-6, stops the release.", "",
        "## Pointwise", "", *table(CHECKS), "",
        "## Groupwise", "", *table(groupwise), "",
        "## Decay data", "", *table(decay), "",
        "## Fission yields", "", *table(yields), ""])


if __name__ == "__main__":
    from .group_checks import CHECKS as GROUPWISE
    from .tape_checks import DECAY_CHECKS, YIELD_CHECKS

    (Path(__file__).parent.parent / "CHECKS.md").write_bytes(markdown(GROUPWISE, DECAY_CHECKS, YIELD_CHECKS).encode())
