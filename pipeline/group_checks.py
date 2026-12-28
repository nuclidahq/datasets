"""
Checks of the groupwise ENDF files of a release: the format, and the physics. The others, and the rules for all of them, are in
checks.py.

A groupwise release has one temperature. Here, the values of a reaction are an array with a number for each group.
"""

import math
import re

import numpy as np

from .checks import (
    BALANCE_MIN,
    CM2,
    ENERGY,
    FAST,
    FAST_GROUP,
    FORMAT,
    PRODUCTION,
    QUANTUM,
    SLOW,
    SUM,
    SUMS,
    VALUES,
    WAVE,
    Check,
    File,
    Suite,
    at,
    endf_format,
    fission_energy,
    identity,
    level_order,
    light_particles,
    neighbours,
    neutrons_out,
)
from .groupwise import BOUNDS, GROUPS, sections, table, tables
from .mt5 import number
from .pointwise import N2N_LEVELS, NONELASTIC, PRODUCTS

LOW, HIGH = np.array(BOUNDS[:-1]), np.array(BOUNDS[1:])
MIDDLE = np.array([math.sqrt(a * b) for a, b in zip(BOUNDS, BOUNDS[1:])])
HEATING = set(range(301, 450))  # eV barns
OTHER = PRODUCTION | HEATING  # not cross sections of one reaction
GAS = {203: "p", 204: "d", 205: "t", 206: "h", 207: "α"}
FAST_PLACE = int(np.flatnonzero((LOW <= FAST) & (HIGH > FAST))[0])


def read(name: str, data: bytes) -> File:
    found = sections(data.decode("ascii"))
    head, q, xs, products = found[0][1], {}, {}, {}

    def values(texts):
        first, v = table(texts)
        all_groups = np.zeros(GROUPS)
        all_groups[first:first + len(v)] = v
        return all_groups

    for place, texts in found:
        mf, mt = int(place[4:6]), int(place[6:])
        if mf == 3:
            q[mt] = number(texts[1][:11]), number(texts[1][11:22])
            xs[mt] = values(texts[1:])
        elif mf == 10:
            for part in tables(texts):
                products[mt, int(part[0][22:33]), int(part[0][33:44])] = values(part)
    for mt, parts in SUMS.items():  # NJOY writes 0 for the sums that it makes
        if mt in q and parts & q.keys():
            q[mt] = tuple(q[mt][k] or max(q[part][k] for part in parts & q.keys()) for k in (0, 1))
    return File(name, number(head[3][:11]), round(number(head[0][:11])), int(head[1][33:44]), number(head[0][11:22]),
                number(head[2][11:22]), 0, q, xs, products)


# ---------- tools ----------

def one(files) -> File:
    (f,) = files.values()
    return f


def total_of(values: dict, names):
    return sum((values[name] for name in sorted(names & values.keys())), np.zeros(GROUPS))


def worst(value, wanted, limit, smallest=BALANCE_MIN) -> str | None:
    """the largest relative difference of value and wanted: None if it is not over the limit"""
    error = np.abs(value - wanted)
    error = np.where(error > smallest, error / np.maximum(np.abs(wanted), 1e-30), 0)
    k = int(np.argmax(error))
    return f"{value[k]:.4g}, not {wanted[k]:.4g} at {at(MIDDLE[k])}" if error[k] > limit else None


# ---------- the values ----------

def highest_energy(files):
    f = one(files)
    over = LOW >= f.highest * 1.001
    return [f"MT={mt}: {v[over].max():.3g} b over {at(f.highest)}" for mt, v in f.xs.items() if v[over].any()]


def not_negative(files):
    f = one(files)
    found = [(f"MT={mt}", v) for mt, v in f.xs.items() if mt not in HEATING]
    found += [(f"MT={mt} to {za}, state {state}", v) for (mt, za, state), v in f.products.items()]
    return [f"{name}: {v.min():.3g} b at {at(MIDDLE[v.argmin()])}" for name, v in found if v.min() < 0]


def total_positive(files):
    f, problems = one(files), []
    inside = HIGH <= f.highest * 1.001
    for mt, name in ((1, "total"), (2, "elastic")):
        zero = np.flatnonzero(inside & (f.xs[mt] <= 0))
        if len(zero):
            problems.append(f"{name}: {f.xs[mt][zero[0]]:.3g} b at {at(MIDDLE[zero[0]])}")
    return problems


def parts_of_total(files):
    f, problems = one(files), []
    for mt in sorted(f.xs.keys() - {1} - OTHER):
        over = np.where(f.xs[mt] - f.xs[1] > BALANCE_MIN, f.xs[mt] / np.maximum(f.xs[1], 1e-30) - 1, 0)
        if over.max() > 0.005:
            problems.append(f"MT={mt}: {over.max():.2%} more at {at(MIDDLE[over.argmax()])}")
    return problems


# ---------- the sums ----------

def balance(files):
    f = one(files)
    parts = {2} | (NONELASTIC & f.xs.keys())
    for mt in (4, 16):  # only the levels are in the file
        if mt not in f.xs:
            parts |= SUMS[mt]
    bad = worst(total_of(f.xs, parts), f.xs[1], 0.005)
    return [bad] if bad else []


def levels(files):
    f = one(files)
    found = [(mt, worst(total_of(f.xs, parts), f.xs[mt], 0.005)) for mt, parts in SUMS.items() if mt in f.xs and parts & f.xs.keys()]
    return [f"MT={mt}: {bad}" for mt, bad in found if bad] if found else None


def isomers(files):
    f, problems = one(files), []
    mts = sorted({mt for mt, *_ in f.products} - {5})
    for mt in mts:
        reaction = f.xs[mt] if mt in f.xs else total_of(f.xs, SUMS.get(mt, set()))
        states = total_of(f.products, {name for name in f.products if name[0] == mt})
        if bad := worst(np.maximum(states, reaction), reaction, 0.01):
            problems.append(f"MT={mt}: {bad}")
    return problems if mts else None


def particles(mt: int, particle: str) -> int:
    """how many of a particle a reaction makes: 2 α for (n,nd2α)"""
    return sum(int(count or 1) for count, name in re.findall(r"(\d*)([npdthα])", PRODUCTS.get(mt, "")) if name == particle)


def gas_production(files):
    f, problems, found = one(files), [], False
    for mt, particle in GAS.items():
        parts = {part: particles(part, particle) for part in f.xs.keys() & (NONELASTIC | N2N_LEVELS)}
        wanted = sum((count * f.xs[part] for part, count in sorted(parts.items()) if count), np.zeros(GROUPS))
        if not wanted.any():
            continue
        found = True
        made = f.xs.get(mt, np.zeros(GROUPS))
        if bad := worst(np.minimum(made, wanted), wanted, 0.01):
            problems.append(f"MT={mt}: {bad}")
    return problems if found else None


def heating_sum(files):
    f = one(files)
    if not {301, 302, 303} <= f.xs.keys():
        return None
    bad = worst(f.xs[302] + f.xs[303], f.xs[301], 0.01, 1e3)
    return [bad] if bad else []


def heating_positive(files):
    f = one(files)
    names = {301: "heating", 443: "kinematic limit", 444: "damage"}
    if not names.keys() & f.xs.keys():
        return None
    return [f"{name} (MT={mt}): {f.xs[mt].min():.3g} eV b at {at(MIDDLE[f.xs[mt].argmin()])}" for mt, name in names.items()
            if mt in f.xs and f.xs[mt].min() < 0]


# ---------- the conservation of energy ----------

def thresholds(files):
    f, problems, found = one(files), [], False
    for mt, v in f.xs.items():
        if mt in (1, 2, 5) or mt in OTHER or f.q[mt][1] >= 0:
            continue
        found = True
        low = f.threshold(mt)
        place = np.flatnonzero((HIGH < low * (1 - 1e-3)) & (v > 1e-9))
        if len(place):
            problems.append(f"MT={mt}: {v[place[-1]]:.2g} b at {at(MIDDLE[place[-1]])}, but the threshold is {at(low)}")
    return problems if found else None


# ---------- the limits of quantum mechanics, slow and fast neutrons ----------

def reaction_limit(files):
    f = one(files)
    part = (f.xs[1] - f.xs[2]) / f.quantum(LOW)
    k = int(part.argmax())
    return [f"{part[k]:.2f} times the limit at {at(MIDDLE[k])}"] if part[k] > 1 else []


def one_over_v(files):
    f, problems, found = one(files), [], False
    last = int(np.flatnonzero(HIGH <= 1.001e-4)[-1])
    for mt, v in f.xs.items():
        if mt in (1, 2, 5) or mt in OTHER or f.q[mt][1] <= 0 or v[0] <= 0 or v[last] < 1e-9:
            continue
        found = True
        n = math.log(v[last] / v[0]) / math.log(MIDDLE[last] / MIDDLE[0])
        if abs(n + 0.5) > 0.02:
            problems.append(f"MT={mt}: E^{n:.3f}")
    return problems if found else None


def black(files, function, discs: int):
    """compare a cross section at 14 MeV with a black disc of the size of the nucleus"""
    f = one(files)
    if f.awr < 20 or f.highest < HIGH[FAST_PLACE]:
        return None
    radius = 1.4e-13 * f.awr ** (1 / 3) + WAVE / math.sqrt(FAST) * (f.awr + 1) / f.awr
    value, wanted = function(f), discs * math.pi * radius ** 2 * CM2
    return [f"{value:.3g} b, not {wanted:.3g} b"] if abs(value / wanted - 1) > 0.3 else []


def fast_total(files):
    return black(files, lambda f: f.xs[1][FAST_PLACE], 2)


def fast_reactions(files):
    return black(files, lambda f: (f.xs[1] - f.xs[2])[FAST_PLACE], 1)


def fast_capture(files):
    f = one(files)
    if 102 not in f.xs or f.awr < 20 or f.highest < HIGH[FAST_PLACE]:
        return None
    value = f.xs[102][FAST_PLACE] * 1000
    return [f"{value:.3g} mb"] if not 0.05 < value < 10 else []


# ---------- all the checks ----------

HEAT_GAS = "Heating, damage and gas"
CHECKS = [
    Check(FORMAT, "ENDF-6 format", "endf-parserpy (IAEA) can read the file with its strict settings, and the line numbers and the "
          "list of reactions are correct", endf_format),
    Check(FORMAT, "Nuclide, mass, temperature", "The header has the nuclide and the temperature of the file, and the mass agrees "
          "with the mass number within 0.15 u", identity),
    Check(FORMAT, "Energy range", "No reaction goes over the highest energy in the header", highest_energy),
    Check(VALUES, "No negative values", "No cross section is less than zero", not_negative),
    Check(VALUES, "Total and elastic more than zero", "The total and the elastic cross section are more than zero in all the "
          "groups", total_positive),
    Check(VALUES, "No part more than the total", "No reaction is more than the total (0.5 %)", parts_of_total),
    Check(SUM, "Total", "The total is the sum of all the reactions (0.5 %)", balance),
    Check(SUM, "Levels", "(n,n'), (n,2n), fission, (n,p), (n,d), (n,t), (n,h) and (n,α) are the sums of their levels (0.5 %)",
          levels),
    Check(SUM, "Isomers", "The production of all the states of a product (MF=10) is not more than the reaction (1 %)", isomers),
    Check(ENERGY, "Thresholds", "A reaction that needs energy is zero in the groups below its threshold, which is calculated from "
          "its Q value and the mass (0.1 %)", thresholds),
    Check(ENERGY, "Order of the levels", "Each level of (n,n') needs more energy than the level before it", level_order),
    Check(ENERGY, "Light particles", "The Q values of reactions with the same product nucleus, for example (n,d) and (n,np), "
          "differ by the binding energy of the light particle (0.05 MeV)", light_particles),
    Check(ENERGY, "Neutrons out", "(n,γ), (n,2n), (n,3n), ... each need more energy than the one before", neutrons_out),
    Check(ENERGY, "Energy of fission", "The Q value of fission is from 140 to 240 MeV", fission_energy),
    Check(ENERGY, "Neighbour nuclides", "The Q value of (n,γ) of a nuclide agrees with (n,2n) of the nuclide with one more "
          "neutron (0.2 MeV)", neighbours),
    Check(HEAT_GAS, "Gas production", "The production of p, d, t, h and α (MT=203 to 207) is not less than the sum of the "
          "reactions that make them (1 %)", gas_production),
    Check(HEAT_GAS, "Sum of the heating", "The heating (MT=301) is the sum of elastic (302) and nonelastic (303) (1 %)", heating_sum),
    Check(HEAT_GAS, "Heating and damage not negative", "The heating (MT=301), its kinematic limit (443) and the damage (444) are not "
          "less than zero", heating_positive),
    Check(QUANTUM, "Largest reaction cross section", "Total without elastic is not more than π(R + ƛ)², with R the radius of the "
          "nucleus and ƛ the wave length of the neutron. From 1 eV, with 3ƛ for the resonances of p and d waves", reaction_limit),
    Check(SLOW, "1/v law", "Reactions that give energy are proportional to 1/v below 0.0001 eV", one_over_v),
    Check(FAST_GROUP, "Total at 14 MeV", "The total agrees with a black disc of the size of the nucleus, 2π(R + ƛ)² with "
          "R = 1.4 A^(1/3) fm (30 %, from A = 20)", fast_total),
    Check(FAST_GROUP, "Reactions at 14 MeV", "Total without elastic agrees with the same disc, π(R + ƛ)² (30 %, from A = 20)",
          fast_reactions),
    Check(FAST_GROUP, "(n,γ) at 14 MeV", "(n,γ) is from 0.05 to 10 mb (from A = 20)", fast_capture),
]
GROUPWISE = Suite(CHECKS, read)
