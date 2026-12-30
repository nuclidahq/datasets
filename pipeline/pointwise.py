"""
The pointwise cross sections of one target, at each temperature: from its ENDF-6 file to its pointwise ENDF-6 file and
its JSON files.

rustjoy (NJOY2016 in Rust) makes the cross sections with the recipe of the library. Between two points the cross section
is a straight line. The tolerance of NJOY has its default limits: up to 1 % where the cross section is so small between two
resonances that it does not change the resonance integral.

The ENDF file has the cross sections of rustjoy, with no change (but see complete_inelastic). For the JSON files, thin takes out the points that are not
necessary (0.1 %):

    <zai>.json       all the reactions of one target: {MT: {"n": the number of points, "e": eV, "v": barns}}. Fewer points
                     than "n": an overview, the first, last, lowest and highest point of each of 1200 intervals of the
                     energy (log), so that no resonance is lost in a plot. No points: a level of (n,n'), only in the
                     next file
    <zai>/<mt>.json  all the points of one reaction: "e" and "v"

The results must have the same bytes on Linux, macOS and Windows. So there are no functions of numpy here that can round
in another way on another system (np.log, np.interp), or their results are rounded.

The ZAI is 10000 Z + 10 A + the number of the isomer (Co59: 270590, Am242m: 952421). MT is the ENDF number of a reaction.

The nonelastic cross section (MT=3) is often not in a file: it is the sum of its parts here. Also (n,2n), if the file has
only its levels (Be9 of JEFF-4.0: MT=875 to 890), and (n,n') from its levels: BROADR can lose the start of MT=4 of an
isomer that gives energy to the neutron (Ag118m of ENDF/B-VIII.0).
"""

import hashlib
import json
import re
from collections import Counter
from dataclasses import dataclass

import numpy as np
import rustjoy
from endf_parserpy import EndfParserFactory

from .original import cross_sections as original_cross_sections
from .original import extend_tables, highest_resonance

THIN = 0.001
STEP = 1e-5
WIDTH = 81  # an ENDF line, with its end
SYMBOLS = """n H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr
Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl
Pb Bi Po At Rn Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr Rf Db Sg Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og""".split()

TOTAL_MT, ELASTIC_MT, NONELASTIC_MT, INELASTIC_MT, N2N_MT, FISSION_MT = 1, 2, 3, 4, 16, 18
# the parts of the nonelastic cross section, with no part two times (NJOY makes the sums 4, 18 and 103 to 107)
LEVELS, N2N_LEVELS, FISSION_PARTS = set(range(51, 92)), set(range(875, 892)), {19, 20, 21, 38}
# the sums, and their parts (the levels)
SUMS = {4: LEVELS, 16: N2N_LEVELS, 18: FISSION_PARTS, 103: set(range(600, 650)), 104: set(range(650, 700)),
        105: set(range(700, 750)), 106: set(range(750, 800)), 107: set(range(800, 850))}
NONELASTIC = {4, 5, 11, 16, 17, 18, *range(22, 27), *range(28, 38), 41, 42, 44, 45, *range(102, 118), *range(152, 201)}
# the reactions in the files: also the chances of fission and the levels of (n,n'). Not MT=5, (n,anything): it is only useful
# with its products
REACTIONS = (NONELASTIC | {TOTAL_MT, ELASTIC_MT, NONELASTIC_MT} | FISSION_PARTS | LEVELS) - {5}

# the particles that leave the nucleus. h is He3
PRODUCTS = {
    11: "2nd", 16: "2n", 17: "3n", 22: "nα", 23: "n3α", 24: "2nα", 25: "3nα", 28: "np", 29: "n2α", 30: "2n2α", 32: "nd", 33: "nt",
    34: "nh", 35: "nd2α", 36: "nt2α", 37: "4n", 41: "2np", 42: "3np", 44: "n2p", 45: "npα", 102: "γ", 103: "p", 104: "d",
    105: "t", 106: "h", 107: "α", 108: "2α", 109: "3α", 111: "2p", 112: "pα", 113: "t2α", 114: "d2α", 115: "pd", 116: "pt",
    117: "dα", 152: "5n", 153: "6n", 154: "2nt", 155: "tα", 156: "4np", 157: "3nd", 158: "ndα", 159: "2npα", 160: "7n",
    161: "8n", 162: "5np", 163: "6np", 164: "7np", 165: "4nα", 166: "5nα", 167: "6nα", 168: "7nα", 169: "4nd", 170: "5nd",
    171: "6nd", 172: "3nt", 173: "4nt", 174: "5nt", 175: "6nt", 176: "2nh", 177: "3nh", 178: "4nh", 179: "3n2p",
    180: "3n2α", 181: "3npα", 182: "dt", 183: "npd", 184: "npt", 185: "ndt", 186: "nph", 187: "ndh", 188: "nth",
    189: "ntα", 190: "2n2p", 191: "ph", 192: "dh", 193: "hα", 194: "4n2p", 195: "4n2α", 196: "4npα", 197: "3p",
    198: "n3p", 199: "3n2pα", 200: "5n2p"}
ENERGY_DIGITS, DIGITS = 7, 4
# the file of a target has all the points of a reaction if they are not more than SMALL, else an overview: at most 4 points
# in each interval, with less digits (enough for a pixel)
SMALL = 1500
INTERVALS = 1200
OVERVIEW_DIGITS = 5, 3
# the largest difference of elastic + nonelastic from the total: a part of it, and never less than 1 mb (rounding)
BALANCE, BALANCE_MIN = 0.01, 0.001
LOST = 0.001  # a part of the fission: smaller differences are the rounding of the original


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


def temperatures(pendf: bytes):
    """{temperature in K: its lines, an array of bytes with one line in each row} of a pointwise ENDF file. It has one part
    for each temperature, which starts with MF=1, MT=451"""
    if len(pendf) % WIDTH:
        raise ValueError("not an ENDF file with lines of 80 characters")
    lines = np.frombuffer(pendf, np.uint8).reshape(-1, WIDTH)
    header = (lines[:, 70:75] == np.frombuffer(b" 1451", np.uint8)).all(axis=1)
    starts = np.flatnonzero(header & ~np.append(False, header[:-1]))
    # the last line is the end of the file
    return {float(numbers(lines[start + 3:start + 4])[0]): lines[start:end]
            for start, end in zip(starts, [*starts[1:], len(lines) - 1])}


def sections(lines, wanted):
    """{MT: (energies, values)} of the cross sections (MF=3) in the lines of one temperature"""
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
    k = np.clip(np.searchsorted(e, x, side="right") - 1, 0, len(e) - 2)
    width = np.where(e[k + 1] > e[k], e[k + 1] - e[k], 1)
    y = (v[k + 1] - v[k]) / width * (x - e[k]) + v[k]
    y = np.where(x == e[k], v[k], np.where(x == e[-1], v[-1], y))
    return np.where((x < e[0]) | (x > e[-1]), 0, y)


def sum_of(found, parts):
    """the sum of the reactions in parts, at the energies of the total cross section"""
    e = found[TOTAL_MT][0]
    total = np.zeros_like(e)
    for mt, (x, v) in found.items():
        if mt in parts:
            total += value_at(e, x, v)
    return e, total


def largest_error(e, values, wanted):
    """the largest difference (relative, if it is more than BALANCE_MIN) of the values from the wanted ones, and its energy"""
    # not at the steps: NJOY moves one of the two energies of a step
    smooth = np.append(True, e[1:] > e[:-1] * (1 + STEP)) & np.append(e[1:] > e[:-1] * (1 + STEP), True)
    error = np.abs(values - wanted)
    error = np.where(smooth & (error > BALANCE_MIN), error / np.where(wanted > 0, wanted, 1), 0)
    return float(error.max()), float(e[error.argmax()])


def add_parts(found):
    """add (n,2n), (n,n') and the nonelastic cross section, from their parts"""
    if N2N_MT not in found:
        found[N2N_MT] = sum_of(found, N2N_LEVELS)
    if LEVELS & found.keys():
        found[INELASTIC_MT] = sum_of(found, LEVELS)
    found[NONELASTIC_MT] = sum_of(found, NONELASTIC)


def add_sums(found):
    """add_parts, and check them with the total"""
    add_parts(found)
    if ELASTIC_MT in found:
        e, total = found[TOTAL_MT]
        error, energy = largest_error(e, value_at(e, *found[ELASTIC_MT]) + found[NONELASTIC_MT][1], total)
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


def cross_sections(lines):
    """{MT: (energies, values)} of the reactions at one temperature, checked: the parts give the total"""
    found = sections(lines, REACTIONS | NONELASTIC | N2N_LEVELS)
    if TOTAL_MT in found:
        add_sums(found)
    return {mt: thin(*trim(e, v), THIN) for mt, (e, v) in sorted(found.items()) if mt in REACTIONS and v.any()}


# ---------- the ENDF file ----------

def line_number(n: int) -> int:
    """the number of the n-th line of a section: it has 5 characters, so it starts again at 1 after 99999"""
    return (n - 1) % 99999 + 1


def rows(texts: list[str], place: str) -> bytes:
    """the ENDF lines of one section, with their numbers. place is its MAT, MF and MT (9 characters)"""
    return "".join(f"{text:66s}{place}{line_number(n):5d}\n" for n, text in enumerate(texts, 1)).encode("ascii")


def number(x: float) -> str:
    """a number in the 11 characters of ENDF-6: 7 digits, or 9 digits if it needs them"""
    mantissa, exponent = f"{x:.6e}".split("e")
    if float(f"{x:.6e}") != x and 1 <= x < 1e8:
        return f"{x:.9g}".rjust(11)
    if abs(int(exponent)) > 9:
        mantissa, exponent = f"{x:.5e}".split("e")
    return f"{mantissa}{int(exponent):+d}".rjust(11)


def new_table(lines, mt: int, e, v):
    """the lines with another table (straight lines between the points) for this reaction"""
    place = np.flatnonzero((lines[:, 70:75] == np.frombuffer(b" 3%3d" % mt, np.uint8)).all(axis=1))
    head, table = (lines[k].tobytes().decode("ascii") for k in place[:2])
    values = "".join(number(x) for pair in zip(e.tolist(), v.tolist()) for x in pair)
    texts = [head[:66], f"{table[:55]}{len(e):11d}", f"{len(e):11d}{2:11d}",
             *(values[k:k + 66] for k in range(0, len(values), 66))]
    new = np.frombuffer(rows(texts, head[66:75]), np.uint8).reshape(-1, WIDTH)
    return np.concatenate([lines[:place[0]], new, lines[place[-1] + 1:]])


def complete_fission(lines, wanted):
    """(the lines, True) with the full fission cross section and total, if RECONR lost a part of them. Else (the same lines,
    False). wanted has the cross sections of the original file.

    RECONR makes fission (MT=18) as the sum of MT=19, 20, 21 and 38. Some files have more fission than this sum at high
    energies: in Ra223 of JEFF-4.0, the sum is 0.05 b at 195 MeV, but MT=18 is 0.92 b"""
    parts = FISSION_PARTS & wanted.keys()
    if FISSION_MT not in wanted or not parts:
        return lines, False
    # at the points of MT=18: between them, the parts can have more points, and small differences
    x, y, _ = wanted[FISSION_MT]
    more = y - sum(value_at(x, *wanted[mt][:2]) for mt in parts)
    lost = np.where((more > BALANCE_MIN) & (more > LOST * y), more, 0)
    if not lost.any():
        return lines, False
    for mt, (e, v) in sections(lines, {TOTAL_MT, FISSION_MT}).items():
        lines = new_table(lines, mt, e, v + value_at(e, x, lost))
    return lines, True


def complete_inelastic(lines):
    """(the lines, True) with (n,n') as the sum of its levels, if BROADR lost a part of it. This is so for some isomers that
    give energy to the neutron (Ag118m of ENDF/B-VIII.1). Else (the same lines, False)"""
    found = sections(lines, LEVELS | {TOTAL_MT, INELASTIC_MT})
    if INELASTIC_MT not in found or not LEVELS & found.keys():
        return lines, False
    e, wanted = sum_of(found, LEVELS)
    if largest_error(e, value_at(e, *found[INELASTIC_MT]), wanted)[0] <= BALANCE:
        return lines, False
    start = np.flatnonzero(e == trim(e, wanted)[0][0])[0]  # to the highest energy, also if it is zero there
    e, wanted = e[start:], wanted[start:]
    return new_table(lines, INELASTIC_MT, e, wanted), True


def complete_total(lines):
    """(the lines, True) with the total as the sum of its parts, if BROADR did not broaden a part of it. In Sc45 of
    ENDF/B-VII.1, the total has some points at the end of the resonances with the value at 0 K. Else (the same lines, False)"""
    found = sections(lines, REACTIONS | NONELASTIC | N2N_LEVELS)
    if not {TOTAL_MT, ELASTIC_MT} <= found.keys():
        return lines, False
    add_parts(found)
    e, total = found[TOTAL_MT]
    wanted = value_at(e, *found[ELASTIC_MT]) + found[NONELASTIC_MT][1]
    if largest_error(e, wanted, total)[0] <= BALANCE:
        return lines, False
    return new_table(lines, TOTAL_MT, e, wanted), True


def remove_wrong_points(lines, wanted, start: float):
    """(the lines, the changed MT) with the value 0 for each reaction that is 0 in the original file and starts over the
    resonances (the energy start). RECONR can write one point there, with the value of the elastic cross section: (n,2n2α) of
    Cs135 in JEFF-3.3"""
    empty = {mt for mt, (x, y, _) in wanted.items() if x[0] > start and not y.any()}
    changed = [mt for mt, (_, v) in sections(lines, empty).items() if v.any()] if empty else []
    for mt in changed:
        e, v = sections(lines, {mt})[mt]
        lines = new_table(lines, mt, e, np.zeros_like(v))
    return lines, sorted(changed)


def original_header(data: bytes) -> list[str]:
    """the first 5 text lines of an evaluation, which have a fixed form: the nuclide, laboratory, date, authors, ..."""
    lines = [line[:66].decode("ascii", "replace").replace("\ufffd", "?") for line in data.splitlines()[5:10]]
    return [f"{line:66s}" for line in lines]


def endf_file(lines, original: bytes, notes: list[str]) -> bytes:
    """an ENDF-6 file with the lines of one temperature. NJOY makes a PENDF file, which has some differences from ENDF-6:
      - its description (MF=1, MT=451): written again here, with the text lines of the original file and notes
      - MF=2, MT=152, which is only for NJOY: left out
      - the last 4 numbers in the first line of each cross section (MF=3): they must be 0. NJOY has a 99 there, and the
        original file of O17 of ENDF/B-VIII.1 a 1"""
    only_njoy = (lines[:, 70:75] == np.frombuffer(b" 2152", np.uint8)).all(axis=1)
    lines = lines[~(only_njoy | np.append(False, only_njoy[:-1]))]  # with the line that ends the section
    # not from the line number: it starts again at 1 after 99999 lines
    first = np.append(True, (lines[1:, 70:75] != lines[:-1, 70:75]).any(axis=1))
    first &= (lines[:, 70:72] == np.frombuffer(b" 3", np.uint8)).all(axis=1)
    first &= (lines[:, 72:75] != np.frombuffer(b"  0", np.uint8)).any(axis=1)
    lines[first, 22:66] = np.frombuffer(b"          0" * 4, np.uint8)
    end = int(np.argmin((lines[:, 70:75] == np.frombuffer(b" 1451", np.uint8)).all(axis=1)))
    old = [line.tobytes().decode("ascii") for line in lines[:end]]
    texts, sections = int(old[3][44:55]), int(old[3][55:66])
    # the number of lines of each section: BROADR does not always write the correct number
    count = Counter(line.tobytes() for line in lines[end:, 70:75])
    listing = [f"{line[:44]}{count[line[31:33].encode() + line[41:44].encode()]:11d}{line[55:66]}"
               for line in old[4 + texts:4 + texts + sections] if line[22:44].split() not in (["1", "451"], ["2", "152"])]
    text = original_header(original) + notes
    size = 4 + len(text) + 1 + len(listing)
    new = [line[:66] for line in old[:3]] + [
        # the temperature. The second number must be 0: NJOY has its tolerance there
        f"{old[3][:11]} 0.000000+0{old[3][22:44]}{len(text):11d}{1 + len(listing):11d}",
        *text, f"{'':22s}{1:11d}{451:11d}{size:11d}{0:11d}", *listing]
    return (f"{notes[0]:66s}   1 0  0    0\n".encode("ascii") + rows(new, old[0][66:75]) + lines[end:].tobytes()
            + f"{'':66s}  -1 0  0    0\n".encode())


def check_endf(file: bytes) -> dict:
    """the contents of the file, as {MF: {MT: ...}}. An error if this is not a correct ENDF-6 file. endf-parserpy (IAEA) reads each number of it, with its strict rules. It
    does not check the line numbers, and the list of the sections in MF=1, MT=451: this is done here"""
    contents = EndfParserFactory.create(
        select="cpp", endf_format="endf6", ignore_number_mismatch=False, ignore_zero_mismatch=False,
        ignore_varspec_mismatch=False, accept_spaces=False, ignore_blank_lines=False, ignore_send_records=False,
        ignore_missing_tpid=False, accept_nan_inf=False, accept_d_exponent=False, accept_non_ascii=False,
        validate_control_records=True).parse(file.decode("ascii").splitlines())

    lines = file.decode("ascii").splitlines()
    if any(len(line) != WIDTH - 1 for line in lines):
        raise ValueError("a line does not have 80 characters")
    count = {}
    for line in lines[1:-1]:
        section = int(line[70:72]), int(line[72:75])
        if section[1]:
            count[section] = count.get(section, 0) + 1
        if int(line[75:]) != (line_number(count[section]) if section[1] else 99999 if section[0] else 0):
            raise ValueError(f"a wrong line number: {line}")
    texts, sections = int(lines[4][44:55]), int(lines[4][55:66])
    listing = [tuple(int(line[k:k + 11]) for k in (22, 33, 44)) for line in lines[5 + texts:5 + texts + sections]]
    if listing != [(*section, n) for section, n in count.items()]:
        raise ValueError("the list of the sections in MF=1, MT=451 is not correct")
    return contents


# ---------- the JSON files ----------

def check_original(lines, wanted, start: float):
    """an error if a cross section at 0 K is not the same as in the original file, over the resonances (the energy start). Not the
    total and the other sums, which RECONR makes from their parts.

    Returns the reactions with another value only between the end of the resonances and the next point of the original: {MT: the
    energy of that point}. In some originals, the end of the resonances is not a point with two values, as ENDF-6 wants. NJOY
    then goes straight from the last value of the resonances to the next point (elastic scattering of Ti48 in JEFF-3.3)"""
    after = {}
    sums = {TOTAL_MT, NONELASTIC_MT, INELASTIC_MT, *(mt for mt, parts in SUMS.items() if parts & wanted.keys())} - {FISSION_MT}
    found = sections(lines, wanted.keys() - sums)
    for mt, (e, v) in found.items():
        x, y, laws = wanted[mt]
        wide = (x[:-1] >= start) & (x[1:] > x[:-1] * (1 + STEP))
        if mt == FISSION_MT and FISSION_PARTS & wanted.keys():
            # at the points of the original, but not at the steps: between them, the parts can have more points
            good = np.append(False, wide) & np.append(wide, False)
            place, value = x[good], y[good]
        else:
            # in the middle between two points. Not the first ones: NJOY calculates the threshold from the Q value
            good = wide & (laws == 2) & ((np.arange(len(x) - 1) > 0) | (y[:-1] > 0))
            place, value = (x[1:] + x[:-1])[good] / 2, (y[1:] + y[:-1])[good] / 2
        result = value_at(place, e, v)
        error = np.abs(result - value)
        wrong = np.flatnonzero((error > BALANCE_MIN) & (error > BALANCE * value))
        # some files have more in the parts of fission than in MT=18: RECONR takes the parts
        if mt == FISSION_MT:
            wrong = wrong[result[wrong] < value[wrong]]
        if mt != FISSION_MT and len(wrong):
            first = np.flatnonzero(good)[wrong]
            if (x[first] <= start * (1 + STEP)).all():
                after[mt] = float(x[first[-1] + 1])
                continue
        if len(wrong):
            k = wrong[0]
            raise ValueError(f"MT={mt} is {result[k]:.4g} b at {place[k]:.6g} eV, but {value[k]:.4g} b in the original")
    return after


def check_data(file: bytes, lines, changed: list[int]):
    """an error if the ENDF file does not have each line of rustjoy, with no change. The differences that endf_file makes are
    permitted, and the changed reactions. If (n,n') is changed, it must be the sum of its levels"""
    def data(part):
        part = part[(part[:, 72:75] != np.frombuffer(b"  0", np.uint8)).any(axis=1), :75].copy()
        for section in [b" 1451", b" 2152", *(b" 3%3d" % mt for mt in changed)]:
            part = part[(part[:, 70:] != np.frombuffer(section, np.uint8)).any(axis=1)]
        first = np.append(True, (part[1:, 70:] != part[:-1, 70:]).any(axis=1)) & (part[:, 71] == ord("3"))
        part[first, 22:66] = ord(" ")
        return part

    written = np.frombuffer(file, np.uint8).reshape(-1, WIDTH)
    one, two = data(written), data(lines)
    if one.shape != two.shape:
        raise ValueError(f"{len(one)} lines of data, but rustjoy gives {len(two)}")
    wrong = np.flatnonzero((one != two).any(axis=1))
    if len(wrong):
        raise ValueError(f"not the data of rustjoy: {one[wrong[0]].tobytes().decode('ascii')}")
    if INELASTIC_MT in changed:
        found = sections(written, LEVELS | {TOTAL_MT, INELASTIC_MT})
        e, wanted = sum_of(found, LEVELS)
        error, energy = largest_error(e, value_at(e, *found[INELASTIC_MT]), wanted)
        if error > BALANCE:
            raise ValueError(f"MT=4 is not the sum of its levels at {energy:g} eV")


def digits(values, n):
    """the numbers with n significant digits, as short as possible in JSON"""
    return [int(x) if x.is_integer() and abs(x) < 1e15 else x for x in (float(f"{v:.{n - 1}e}") for v in values.tolist())]


def overview(e, v, intervals=INTERVALS):
    """the index of the first, last, lowest and highest point of each interval of the energy"""
    edges = digits(np.geomspace(e[0], e[-1], intervals + 1)[1:-1], OVERVIEW_DIGITS[0])
    part = np.searchsorted(edges, e, side="right")
    starts = np.flatnonzero(np.diff(part, prepend=-1))
    ends = np.append(starts[1:], len(e))
    keep = set(starts.tolist()) | set((ends - 1).tolist())
    for a, b in zip(starts.tolist(), ends.tolist()):
        keep.add(a + int(v[a:b].argmin()))
        keep.add(a + int(v[a:b].argmax()))
    return sorted(keep)


def dump(obj) -> bytes:
    return json.dumps(obj, separators=(",", ":"), allow_nan=False).encode()


def json_files(found, zai: int):
    """({name: contents} of the JSON files of one target, its number of points)"""
    files, listing = {}, {}
    for mt, (e, v) in found.items():
        points = {"e": digits(e, ENERGY_DIGITS), "v": digits(v, DIGITS)}
        files[f"{zai}/{mt}.json"] = dump(points)
        if mt in LEVELS:
            points = {}
        elif len(e) > SMALL:
            keep = overview(e, v)
            points = {key: digits(x[keep], n) for key, x, n in zip("ev", (e, v), OVERVIEW_DIGITS)}
        listing[mt] = {"n": len(e), **points}
    return {f"{zai}.json": dump(listing), **files}, sum(x["n"] for x in listing.values())


# ---------- all the files of a target ----------

@dataclass(frozen=True)
class Target:
    """The files of one target at one temperature: {name: contents}"""
    zai: int
    points: int
    endf: dict[str, bytes]
    json: dict[str, bytes]
    tape: bytes = b""  # the part of a tape with all the nuclides (only groupwise)


def nuclide(za: int, isomer: int) -> str:
    """Co59, Am242m"""
    return f"{SYMBOLS[za // 1000]}{za % 1000}{' mnopq'[isomer].strip()}"


def process(data: bytes, recipe, release: str) -> dict[float, Target]:
    """{temperature in K: the files of the target} of an ENDF file; empty if it is not a neutron evaluation"""
    if not is_endf(data):
        return {}
    text, extended = extend_tables(data.decode("latin-1"))
    evaluation = rustjoy.Evaluation.from_bytes(text.encode("latin-1") if extended else data)
    if evaluation.kind != "neutron":
        return {}
    za = round(evaluation.za)
    zai = za * 10 + evaluation.isomer
    wanted, resonances = original_cross_sections(text), highest_resonance(text)
    targets, after = {}, {}
    # the recipe gives the data at 0 K, and the data at all the other temperatures
    for result in recipe.run(evaluation, threads=1):
        for temperature, lines in temperatures(result.to_bytes()).items():
            complete, fission = complete_fission(lines, wanted)
            complete, empty = remove_wrong_points(complete, wanted, resonances)
            complete, total = complete_total(complete) if temperature else (complete, False)
            files, points = json_files(cross_sections(complete), zai)
            complete, inelastic = complete_inelastic(complete)
            if not temperature:
                after = check_original(complete, wanted, resonances)
            endf = endf_file(complete, data, [
                f"Pointwise cross sections at {temperature:g} K", f"Release {release} of github.com/nuclidahq/datasets",
                f"Made with rustjoy {rustjoy.__version__} (NJOY2016), RECONR{' and BROADR' if temperature else ''}",
                "Not an official file of the library. SHA-256 of the original:", hashlib.sha256(data).hexdigest(),
                *["MT=4 is the sum of its levels: BROADR lost a part of it"] * inelastic,
                *["MT=1 and 18 have all the fission: RECONR lost a part of it"] * fission,
                *["MT=1 is the sum of its parts: BROADR lost a part of it"] * total,
                *(f"MT={mt} is 0, as in the original: RECONR has a wrong point" for mt in empty),
                *(f"MT={mt} is not as the original from {resonances:.7g} to {end:.7g} eV" for mt, end in after.items()),
                *(f"{place} ends too early in the original: it is 0 from there on" for place in extended)])
            check_endf(endf)
            check_data(endf, lines, [INELASTIC_MT] * inelastic + [TOTAL_MT, FISSION_MT] * fission + [TOTAL_MT] * total + empty)
            targets[temperature] = Target(zai, points, {f"{nuclide(za, evaluation.isomer)}.endf": endf}, files)
    return targets
