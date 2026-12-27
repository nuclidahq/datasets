"""
The pointwise cross sections of one target: from its ENDF-6 file to its JSON files.

rustjoy (NJOY2016 in Rust) makes the cross sections with the recipe of the library. Between two points the cross section
is a straight line. The tolerance of NJOY has its default limits: up to 1 % where the cross section is so small between two
resonances that it does not change the resonance integral. Then thin takes out the points that are not necessary (0.1 %).

    <zai>.json       all the reactions of one target: {MT: {"n": the number of points, "e": eV, "v": barns}}. Fewer points
                     than "n": an overview, the first, last, lowest and highest point of each of 1200 intervals of the
                     energy (log), so that no resonance is lost in a plot. No points: a level of (n,n'), only in the
                     next file
    <zai>/<mt>.json  all the points of one reaction: "e" and "v"

The ZAI is 10000 Z + 10 A + the number of the isomer (Co59: 270590, Am242m: 952421). MT is the ENDF number of a reaction.

The nonelastic cross section (MT=3) is often not in a file: it is the sum of its parts here. Also (n,2n), if the file has
only its levels (Be9 of JEFF-4.0: MT=875 to 890), and (n,n') from its levels: BROADR can lose the start of MT=4 of an
isomer that gives energy to the neutron (Ag118m of ENDF/B-VIII.0).
"""

import json
import re
from pathlib import Path

import numpy as np
import rustjoy

THIN = 0.001
STEP = 1e-5
WIDTH = 81  # an ENDF line, with its end

TOTAL_MT, ELASTIC_MT, NONELASTIC_MT, INELASTIC_MT, N2N_MT = 1, 2, 3, 4, 16
# the parts of the nonelastic cross section, with no part two times (NJOY makes the sums 4, 18 and 103 to 107)
LEVELS, N2N_LEVELS = set(range(51, 92)), set(range(875, 892))
NONELASTIC = {4, 5, 11, 16, 17, 18, *range(22, 27), *range(28, 38), 41, 42, 44, 45, *range(102, 118), *range(152, 201)}
# the reactions in the files: also the chances of fission and the levels of (n,n'). Not MT=5, (n,anything): it is only useful
# with its products
REACTIONS = (NONELASTIC | {TOTAL_MT, ELASTIC_MT, NONELASTIC_MT, 19, 20, 21, 38} | LEVELS) - {5}

ENERGY_DIGITS, DIGITS = 7, 4
# the file of a target has all the points of a reaction if they are not more than SMALL, else an overview: at most 4 points
# in each interval, with less digits (enough for a pixel)
SMALL = 1500
INTERVALS = 1200
OVERVIEW_DIGITS = 5, 3
# the largest difference of elastic + nonelastic from the total: a part of it, and never less than 1 mb (rounding)
BALANCE, BALANCE_MIN = 0.01, 0.001


# ---------- from an ENDF file to the cross sections ----------

def numbers(lines):
    """the 6 numbers of each ENDF line (an array of bytes, one line in each row), as one array"""
    fields = lines[:, :66].reshape(-1, 11)
    # 1.234567-5 has no E: put one before the sign of the exponent
    sign = (fields[:, 1:] == ord("+")) | (fields[:, 1:] == ord("-"))
    place = np.where(sign.any(axis=1), sign.argmax(axis=1) + 1, 0)
    text = np.zeros((len(fields), 12), np.uint8)
    for k in np.unique(place):
        rows = place == k
        if k == 0:
            text[rows, :11] = fields[rows]
        else:
            text[rows, :k] = fields[rows, :k]
            text[rows, k] = ord("e")
            text[rows, k + 1:] = fields[rows, k:]
    text[(fields == ord(" ")).all(axis=1), 0] = ord("0")
    return np.frombuffer(text.tobytes(), "S12").astype(float)


def sections(pendf: bytes, wanted):
    """{MT: (energies, values)} of the cross sections (MF=3) of a pointwise ENDF file"""
    if len(pendf) % WIDTH:
        raise ValueError("not an ENDF file with lines of 80 characters")
    lines = np.frombuffer(pendf, np.uint8).reshape(-1, WIDTH)
    lines = lines[(lines[:, 70] == ord(" ")) & (lines[:, 71] == ord("3"))]
    digits = lines[:, 72:75].astype(int) - ord("0")
    mts = (np.where(digits < 0, 0, digits) * [100, 10, 1]).sum(axis=1)
    starts = np.flatnonzero(np.diff(mts, prepend=0))
    found = {}
    for start, end in zip(starts, [*starts[1:], len(mts)]):
        mt = int(mts[start])
        if mt not in wanted:
            continue
        *_, ranges, count = numbers(lines[start + 1:start + 2]).astype(int)
        law = numbers(lines[start + 2:start + 3])[:2].astype(int)
        if ranges != 1 or law[0] != count or law[1] != 2:
            raise ValueError(f"MT={mt} is not one table with straight lines between the points")
        data = numbers(lines[start + 3:end])[:2 * count]
        found[mt] = (data[::2], data[1::2])
    return found


def value_at(energies, e, v):
    """the values at energies (in order) of the line through the points (e, v); 0 out of its range. Two equal energies
    are a step: the first gets the value before the step, and the second the value after it"""
    x = energies.copy()
    twice = np.flatnonzero(np.diff(energies) == 0)
    x[twice] = np.nextafter(x[twice], -np.inf)
    x[twice + 1] = np.nextafter(x[twice + 1], np.inf)
    return np.interp(x, e, v, left=0, right=0)


def sum_of(found, parts):
    """the sum of the reactions in parts, at the energies of the total cross section"""
    e = found[TOTAL_MT][0]
    total = np.zeros_like(e)
    for mt, (x, v) in found.items():
        if mt in parts:
            total += value_at(e, x, v)
    return e, total


def balance(found):
    """the largest difference of elastic + nonelastic from the total (relative, if it is more than BALANCE_MIN), and its
    energy"""
    e, total = found[TOTAL_MT]
    parts = value_at(e, *found[ELASTIC_MT]) + found[NONELASTIC_MT][1]
    # not at the steps: NJOY moves one of the two energies of a step
    smooth = np.append(True, e[1:] > e[:-1] * (1 + STEP)) & np.append(e[1:] > e[:-1] * (1 + STEP), True)
    error = np.abs(parts - total)
    error = np.where(smooth & (error > BALANCE_MIN), error / np.where(total > 0, total, 1), 0)
    return float(error.max()), float(e[error.argmax()])


def add_sums(found):
    """add (n,2n), (n,n') and the nonelastic cross section, from their parts, and check them with the total"""
    if N2N_MT not in found:
        found[N2N_MT] = sum_of(found, N2N_LEVELS)
    if LEVELS & found.keys():
        found[INELASTIC_MT] = sum_of(found, LEVELS)
    found[NONELASTIC_MT] = sum_of(found, NONELASTIC)
    if ELASTIC_MT in found:
        error, energy = balance(found)
        if error > BALANCE:
            raise ValueError(f"elastic + nonelastic is not the total: {error:.1%} at {energy:.6g} eV")


def thin(e, v, tolerance):
    """the points that are necessary: the lines between them are in the tolerance (relative) of all the points"""
    keep = np.zeros(len(e), bool)
    keep[[0, -1]] = True
    steps = np.flatnonzero(np.diff(e) == 0)
    keep[steps] = keep[steps + 1] = True
    # start with few points, then add the worst point of each interval, until there is no point out of the tolerance
    while True:
        kept = np.flatnonzero(keep)
        if len(kept) == len(e):
            break
        part = np.cumsum(keep) - 1
        low = kept[np.minimum(part, len(kept) - 2)]
        high = kept[np.minimum(part, len(kept) - 2) + 1]
        width = np.where(e[high] > e[low], e[high] - e[low], 1)
        error = np.abs(v[low] + (v[high] - v[low]) * (e - e[low]) / width - v) - tolerance * np.abs(v)
        error[keep] = 0
        worst = np.maximum.reduceat(error, kept)[part]
        add = (error > 0) & (error == worst)
        if not add.any():
            break
        keep |= add
    return e[keep], v[keep]


def trim(e, v):
    """no zeros before the threshold and after the end of the evaluation (many reactions are zero over 20 MeV): only
    the one zero that a line comes from or goes to"""
    first, last = np.flatnonzero(v)[[0, -1]]
    # not the zero of a step (NJOY moves one of its two energies by 1e-6)
    first -= first > 0 and e[first - 1] < e[first] * (1 - STEP)
    last += last < len(e) - 1 and e[last + 1] > e[last] * (1 + STEP)
    return e[first:last + 1], v[first:last + 1]


def is_endf(data: bytes) -> bool:
    """an ENDF file: the second line is the start of MF=1, MT=451"""
    lines = data[:400].splitlines()
    return len(lines) > 1 and re.fullmatch(rb"[ \d]{4} 1451", lines[1][66:75]) is not None


def cross_sections(evaluation: rustjoy.Evaluation, recipe):
    """{MT: (energies, values)} of the reactions of one evaluation, checked: the parts give the total"""
    found = sections(recipe.run(evaluation, threads=1).to_bytes(), REACTIONS | NONELASTIC | N2N_LEVELS)
    if TOTAL_MT in found:
        add_sums(found)
    return {mt: thin(*trim(e, v), THIN) for mt, (e, v) in sorted(found.items()) if mt in REACTIONS and v.any()}


# ---------- the JSON files ----------

def digits(values, n):
    """the numbers with n significant digits, as short as possible in JSON"""
    return [int(x) if x.is_integer() and abs(x) < 1e15 else x for x in (float(f"{v:.{n - 1}e}") for v in values.tolist())]


def overview(e, v):
    """the index of the first, last, lowest and highest point of each interval of the energy"""
    x = np.log(e)
    part = np.minimum(((x - x[0]) / (x[-1] - x[0]) * INTERVALS).astype(int), INTERVALS - 1)
    starts = np.flatnonzero(np.diff(part, prepend=-1))
    ends = np.append(starts[1:], len(e))
    keep = set(starts.tolist()) | set((ends - 1).tolist())
    for a, b in zip(starts.tolist(), ends.tolist()):
        keep.add(a + int(v[a:b].argmin()))
        keep.add(a + int(v[a:b].argmax()))
    return sorted(keep)


def dump(path: Path, obj):
    path.write_text(json.dumps(obj, separators=(",", ":"), allow_nan=False))


def write(found, out: Path, zai: int) -> int:
    """the files of one target; returns its number of points"""
    folder = out / str(zai)
    folder.mkdir()  # an error if there is a second evaluation of a target
    listing = {}
    for mt, (e, v) in found.items():
        points = {"e": digits(e, ENERGY_DIGITS), "v": digits(v, DIGITS)}
        dump(folder / f"{mt}.json", points)
        if mt in LEVELS:
            points = {}
        elif len(e) > SMALL:
            keep = overview(e, v)
            points = {key: digits(x[keep], n) for key, x, n in zip("ev", (e, v), OVERVIEW_DIGITS)}
        listing[mt] = {"n": len(e), **points}
    dump(out / f"{zai}.json", listing)
    return sum(x["n"] for x in listing.values())


def process(data: bytes, recipe, out: Path):
    """write the files of the target of an ENDF file: (its ZAI, its number of points), or None if it is not a neutron
    evaluation"""
    if not is_endf(data):
        return None
    evaluation = rustjoy.Evaluation.from_bytes(data)
    if evaluation.kind != "neutron":
        return None
    zai = round(evaluation.za) * 10 + evaluation.isomer
    return zai, write(cross_sections(evaluation, recipe), out, zai)
