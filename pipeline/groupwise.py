"""
The groupwise cross sections of one target, for the inventory code NIS and for plots: from its ENDF-6 file to its groupwise
ENDF-6 file and its JSON file.

The groups are the 1102 groups of UKAEA (ukaea1102.txt), and the recipe is the one of NIS (https://github.com/nuclidahq/nis),
which has the steps of UKAEA for FISPACT-II. The value of a group is the average of the cross section, with the weight 1/E.

The ENDF file has the cross sections (MF=3), also the gas production (MT=203 to 207), and the heating and damage (MT=301 to
447, in eV barns). MF=10 has the production of each isomer, and of each product of MT=5. MF=33 and 40 are the covariances of
the original file, not in groups. The total and (n,n') are the sums of their parts if the original file has other values
(complete_sums): NJOY always does this, but PREPRO does not. The JSON file has the same cross sections, with 4 digits:

    <zai>.json    {"reactions": [{"mt", "first", "v"}], "products": [{"mt", "za", "state", "isomer", "first", "v"}]}

"v" has the values (barns) of the groups from the number "first" (the lowest energy is group 0). All the other groups are zero.
The bounds of the groups are in library.json. A product is the nucleus 1000 Z + A. Its state is LFS of ENDF-6: the number of the
level (0 is the ground state), and for MT=5 the number of the isomer. The reactions also have the nonelastic cross section
(MT=3), and the reactions that are only in the levels of (n,n').
"""

import hashlib
import re
from itertools import groupby
from pathlib import Path

import numpy as np
import rustjoy
from rustjoy.operations import (
    ALL,
    Activate,
    Broaden,
    Dictin,
    Fixup,
    GasProduction,
    Groupie,
    Heating,
    Keep,
    Linear,
    Merger,
    Operation,
    Recent,
    Reconstruct,
    Select,
    Sigma1,
    Sixpak,
    Unresolved,
)
from rustjoy.pipeline import Pipeline

from . import mt5
from .original import add_masses, extend_tables
from .pointwise import (
    BALANCE_MIN,
    ELASTIC_MT,
    INELASTIC_MT,
    LEVELS,
    N2N_LEVELS,
    N2N_MT,
    NONELASTIC,
    NONELASTIC_MT,
    PRODUCTS,
    TOTAL_MT,
    Target,
    check_endf,
    digits,
    dump,
    is_endf,
    nuclide,
    number,
    original_header,
    rows,
)

BOUNDS = [float(x) for x in Path(__file__).with_name("ukaea1102.txt").read_text().split()]  # eV
GROUPS = len(BOUNDS) - 1
ANYTHING_MT = 5
# the notes of run
NO_MASS = "The mass of He5 and He6 was missing in the original"
NO_TABLE = "The unresolved resonances of the original end too early: no UNRESR"
DIGITS = 4
HISTOGRAM = 1  # the interpolation law: a constant value in each group
# (n,p), (n,d), (n,t), (n,h) and (n,α), and their levels
PARTICLE_LEVELS = {103 + k: set(range(600 + 50 * k, 650 + 50 * k)) for k in range(5)}
SUM_LIMIT = 0.005  # the largest difference of the total or (n,n') from the sum of its parts


# ---------- the recipe ----------

def add_products(data: rustjoy.Pointwise) -> rustjoy.Pointwise:
    return rustjoy.Pointwise.from_bytes(mt5.add_products(data.to_bytes().decode("ascii")).encode("ascii"))


def recipe(temperature: float):
    """the recipe of NIS. PREPRO makes the cross sections, and NJOY the heating, the damage and the gas production"""
    smallest = 1e-10  # b
    # (eV, tolerance): 0.01 % up to 1 eV, and 0.1 % from 2 eV
    tolerances = [(0.0, 1e-4), (1.0, 1e-4), (2.0, 1e-3), (2e8, 1e-3)]
    tape = dict(label="", tape_number=0)
    everything = (0, 1, 1, 0, 99, 999)  # from (MAT, MF, MT) to (MAT, MF, MT). MAT=0 is each material

    prepro = (
        Linear(tolerance=1e-4, minimum_cross_section=smallest)
        | Recent(tolerance_table=tolerances, minimum_cross_section=smallest, ranges=ALL)
        | Sigma1(temperature=temperature, tolerance_table=tolerances, minimum_cross_section=smallest)
        # the production of isomers: SIXPAK gets it from MF=6, and ACTIVATE makes MF=10
        | (Keep() & Sixpak(tolerance=1e-2, minimum_cross_section=smallest))
        | Merger([everything, everything], **tape)
        | Activate()
        | Operation(add_products, name="mt5"))
    njoy = (
        Reconstruct(tolerance=0.001)
        | Broaden(temperatures=[temperature], tolerance=0.001)
        | Unresolved(temperatures=[temperature], sigma_zeros=[1e10])
        # MT=301 to 304, 318, 401, 403 and 407, then MT=442 to 447
        | Heating(kerma=["elastic", "nonelastic", "inelastic", "fission", "disappearance", "proton", "alpha"],
                  local_photons=True, listing="checks")
        | Heating(kerma=["photon", "kinematic", "damage", "elastic-damage", "inelastic-damage", "disappearance-damage"],
                  local_photons=True, listing="checks")
        | GasProduction()
        | Select([(1, 1, 1, 9999, 99, 220), (1, 1, 222, 9999, 99, 999)], **tape))
    return (
        (prepro & njoy)
        # all of PREPRO, and MT=203 to 447 of NJOY
        | Merger([everything, (0, 3, 203, 0, 3, 447)], **tape)
        # not MT=3, the nonelastic cross section
        | Select([(1, 1, 1, 9999, 2, 999), (1, 3, 1, 9999, 3, 2), (1, 3, 4, 9999, 3, 999), (1, 4, 1, 9999, 99, 999)], **tape)
        # MF=1, 2, 3, 8, 10, 33 and 40
        | Select([(0, 1, 1, 0, 3, 999), *((0, mf, 1, 0, mf, 999) for mf in (8, 10, 33, 40))], **tape)
        | Fixup(reconstruct_mode=1, delete_out_of_order=False, delete_duplicates=False, create_missing=False)
        | Dictin()
        # the weight -1 is 1/E
        | Groupie(group_bounds=BOUNDS, band_method=0, weight_spectrum=-1, extend_low=True, library_id="UKAEA 1102 groups",
                  ranges=[(1, 1, 1, 9999, 99, 999)]))


# ---------- the ENDF file ----------

def sections(tape: str) -> list[tuple[str, list[str]]]:
    """[(MAT, MF and MT, 9 characters; the texts of its lines, 66 characters)] of the sections of an ENDF file"""
    return [(place, [f"{line[:66]:66s}" for line in group])
            for place, group in groupby(tape.splitlines()[1:], lambda line: line[66:75]) if int(place[6:])]


def endf_file(found: list[tuple[str, list[str]]], original: bytes, notes: list[str]) -> bytes:
    """an ENDF-6 file with these sections. GROUPIE has some differences from ENDF-6:
      - its description (MF=1, MT=451): written again here, with the text lines of the original file and notes
      - MF=2, MT=152, which is only for NJOY: left out
      - the last 4 numbers in the first line of each cross section (MF=3): they must be 0
      - the 4th number in the third line of the file: it must be 0, but it is 5 in some originals
      - no line numbers"""
    (place, head), *data = found
    data = [(section, texts) for section, texts in data if section[4:] != " 2152"]
    mat, empty = place[:4], f"{'':66s}"
    text = original_header(original) + notes
    size = 4 + len(text) + 1 + len(data)
    # the 4th number of the third line must be 0
    head = [*head[:2], f"{head[2][:33]}{0:11d}{head[2][44:]}", f"{head[3][:11]} 0.000000+0{head[3][22:44]}{len(text):11d}{1 + len(data):11d}", *text,
            *(f"{'':22s}{int(section[4:6]):11d}{int(section[6:]):11d}{n:11d}{0:11d}"
              for section, n in [(place, size), *((section, len(texts)) for section, texts in data)])]
    out = [f"{notes[0]:66s}   1 0  0    0\n".encode("ascii")]
    for mf, group in groupby([(place, head), *data], lambda x: x[0][4:6]):
        for section, texts in group:
            if mf == " 3":
                texts = [f"{texts[0][:22]}{0:11d}{0:11d}{0:11d}{0:11d}", *texts[1:]]
            out += [rows(texts, section), f"{empty}{mat}{mf}  099999\n".encode()]
        out.append(f"{empty}{mat} 0  0    0\n".encode())
    return b"".join(out) + f"{empty}   0 0  0    0\n{empty}  -1 0  0    0\n".encode()


CALCULATED = " 3", "10"  # the files (MF) with the results of the processing
NOT_ZERO = re.compile(r'contain the value 0 but found.*\(field (\d), columns.*"(.{80})"', re.DOTALL)


def empty_fields(write, found: list[tuple[str, list[str]]]) -> tuple[bytes, list[str]]:
    """(the file, the changed sections) of write(sections, changed), which is then a correct ENDF-6 file. Some
    originals have a number in a field that has no meaning and must be 0. It is made 0, but only in the sections that come from
    the original without a change: not in the cross sections"""
    changed = []
    while True:
        file = write(found, changed)
        try:
            check_endf(file)
            return file, changed
        except RuntimeError as error:
            problem = NOT_ZERO.search(str(error))
            if not problem or problem[2][70:75] == " 1451" or problem[2][70:72] in CALCULATED:
                raise
        field, line = 11 * int(problem[1]), problem[2]
        section, number = line[66:75], int(line[75:])
        zero = f"{' 0.000000+0' if field <= 22 else 0:>11}"
        found = [(place, texts if place != section else [
            f"{text[:field - 11]}{zero}{text[field:]}" if n == number else text for n, text in enumerate(texts, 1)])
            for place, texts in found]
        changed = sorted({*changed, section})


def tape_of(file: bytes) -> bytes:
    """the file without its first and last line, for a tape with many nuclides"""
    return file[file.index(b"\n") + 1:file.rindex(b"\n", 0, -1) + 1]


def tape_start(title: str) -> bytes:
    if len(title) > 66:
        raise ValueError(f"the title of a tape can have 66 characters, not {len(title)}: {title}")
    return f"{title:66s}   1 0  0    0\n".encode("ascii")


TAPE_END = f"{'':66s}  -1 0  0    0\n".encode()


# ---------- the values ----------

PLACE = {bound: k for k, bound in enumerate(BOUNDS)}


def table(texts: list[str]) -> tuple[int, np.ndarray]:
    """(the first group, the values) of a table, which starts with the line of its Q values. An error if it is not a histogram
    in our groups"""
    ranges, count = int(texts[0][44:55]), int(texts[0][55:66])
    if ranges != 1 or [int(texts[1][:11]), int(texts[1][11:22])] != [count, HISTOGRAM]:
        raise ValueError("a table that is not a histogram")
    fields = [mt5.number(line[k:k + 11]) for line in texts[2:2 + (count + 2) // 3] for k in range(0, 66, 11)][:2 * count]
    first = PLACE.get(fields[0])
    if first is None or fields[::2] != BOUNDS[first:first + count]:
        raise ValueError(f"a table from {fields[0]:g} eV that does not have the bounds of the groups")
    return first, np.array(fields[1:-1:2])  # the value at the last bound has no group


def tables(texts: list[str]):
    """the tables of a section of MF=10, one by one"""
    k = 1
    for _ in range(int(texts[0][44:55])):
        size = 2 + (int(texts[k][55:66]) + 2) // 3
        yield texts[k:k + size]
        k += size


def histogram(values: np.ndarray) -> list[str]:
    """the table of the values of all the groups, from the first to the last that is not zero"""
    used = np.flatnonzero(values)
    first, end = int(used[0]), int(used[-1]) + 1
    if first == 0:
        end = GROUPS  # as GROUPIE: a reaction with no threshold has all the groups
    points = zip(BOUNDS[first:end + 1], [*values[first:end].tolist(), 0.0])
    data = "".join(number(x) for point in points for x in point)
    return [f"{end - first + 1:11d}{HISTOGRAM:11d}", *(data[k:k + 66] for k in range(0, len(data), 66))]


def nonelastic_parts(mts) -> set[int]:
    """the parts of the nonelastic cross section that are in a file with these reactions"""
    # (n,2n) can have only its levels
    return (NONELASTIC | (set() if N2N_MT in mts else N2N_LEVELS)) & set(mts)


def complete_sums(found: list[tuple[str, list[str]]]) -> tuple[list[tuple[str, list[str]]], list[int]]:
    """(the sections, the changed MT): the total and (n,n') are the sums of their parts, if the values of the original file are
    not. In Hf178 of JEFF-4.0, the total is only a third of the elastic cross section at 3 keV.

    And (n,p) to (n,α) are not less than the sum of their levels. For some files, PREPRO calculates the resonances only for the
    levels: (n,p) of Cl35 and (n,α) of O16 in JEFF-4.0 are then 0"""
    xs = {}
    for place, texts in found:
        if place[4:6] == " 3":
            first, v = table(texts[1:])
            xs[int(place[6:])] = np.concatenate([np.zeros(first), v, np.zeros(GROUPS - first - len(v))])
    new = {}
    for mt, levels in PARTICLE_LEVELS.items():
        parts = sorted(levels & xs.keys())
        if mt in xs and parts:
            wanted = sum(xs[part] for part in parts)
            more = wanted - xs[mt]
            if ((more > BALANCE_MIN) & (more > SUM_LIMIT * wanted)).any():
                new[mt] = xs[mt] = np.maximum(xs[mt], wanted)
    for mt, parts in ((INELASTIC_MT, LEVELS), (TOTAL_MT, {ELASTIC_MT} | nonelastic_parts(xs))):
        parts = sorted(parts & xs.keys())
        if mt not in xs or not parts:
            continue
        wanted = sum(xs[part] for part in parts)
        error = np.abs(xs[mt] - wanted)
        if ((error > BALANCE_MIN) & (error > SUM_LIMIT * wanted)).any():
            new[mt] = xs[mt] = wanted
    result = []
    for place, texts in found:
        if place[4:6] == " 3" and int(place[6:]) in new:
            data = histogram(new[int(place[6:])])
            texts = [texts[0], f"{texts[1][:55]}{int(data[0][:11]):11d}", f"{data[0]:66s}", *(f"{line:66s}" for line in data[1:])]
        result.append((place, texts))
    return result, sorted(new)


def cross_sections(found: list[tuple[str, list[str]]]) -> dict[str, list[dict]]:
    """the contents of the JSON file: all the reactions and products that are not zero. Two kinds of reactions are not in the ENDF
    file as one section: (n,x) of a light nucleus that is only in the levels of (n,n') that break up (LR), for example (n,nd) of
    Li6, and the nonelastic cross section"""
    xs, breakup, products = {}, {}, []
    for place, texts in found:
        mf, mt = int(place[4:6]), int(place[6:])
        if mf == 3:
            first, v = table(texts[1:])
            if mt == TOTAL_MT and len(v) != GROUPS:
                raise ValueError(f"the total cross section does not have {GROUPS} groups")
            xs[mt] = np.concatenate([np.zeros(first), v, np.zeros(GROUPS - first - len(v))])
            into = int(texts[1][33:44])
            if mt in LEVELS and into in PRODUCTS:
                breakup[into] = breakup.get(into, 0) + xs[mt]
        elif mf == 10:
            products += [(mt, int(x[0][22:33]), int(x[0][33:44]), *table(x)) for x in tables(texts)]
    if TOTAL_MT not in xs:
        raise ValueError("no total cross section")
    # (n,n') has the levels that break up
    xs[NONELASTIC_MT] = sum((xs[mt] for mt in sorted(nonelastic_parts(xs))), np.zeros(GROUPS))
    for mt, v in breakup.items():
        xs[mt] = xs.get(mt, 0) + v
    states = {}  # the levels of each nucleus
    for mt, za, state, *_ in products:
        if mt != ANYTHING_MT:  # its state is the number of the isomer
            states.setdefault(za, {0}).add(state)

    def not_zero(items):
        for name, first, v in items:
            used = np.flatnonzero(v)
            if len(used):
                yield {**name, "first": int(first + used[0]), "v": digits(v[used[0]:used[-1] + 1], DIGITS)}

    return {"reactions": list(not_zero(({"mt": mt}, 0, v) for mt, v in sorted(xs.items()))),
            "products": list(not_zero(({"mt": mt, "za": za, "state": state, "isomer": state if mt == ANYTHING_MT else
                                        sorted(states[za]).index(state)}, first, v) for mt, za, state, first, v in products))}


def check_data(file: bytes, found: list[tuple[str, list[str]]], changed: list[int] = (), emptied: list[str] = ()):
    """an error if the ENDF file does not have each line of rustjoy. The differences that endf_file, complete_sums and
    empty_fields make are permitted"""
    without = {" 1451", " 2152", *(f" 3{mt:3d}" for mt in changed)}

    def data(all_sections):
        return [(place, [texts[0][:22 if place[4:6] == " 3" else 66], *texts[1:]]) for place, texts in all_sections
                if place[4:] not in without]

    def same(new: list[str], old: list[str]) -> bool:
        """the same numbers, but a new number can be 0"""
        return len(new) == len(old) and all(
            a[k:k + 11] == b[k:k + 11] or mt5.number(a[k:k + 11]) == 0
            for a, b in zip(new, old, strict=True) if a != b for k in range(0, 66, 11))

    new, old = data(sections(file.decode("ascii"))), data(found)
    if [place for place, _ in new] != [place for place, _ in old] or not all(
            a == b or (place in emptied and same(a, b)) for (place, a), (_, b) in zip(new, old, strict=True)):
        raise ValueError("not the data of rustjoy")


# ---------- all the files of a target ----------

def run(steps, evaluation: rustjoy.Evaluation, text: str):
    """(the result of the steps, the notes for the header). If NJOY stops because of one of two known errors in the original file,
    it runs again without the error:
      - no mass of He5 or He6: they get their mass
      - the table of the unresolved resonances ends too early: without UNRESR. It gives no other result, because the
        cross sections have no self-shielding here"""
    notes = []
    while True:
        try:
            return steps.run(evaluation, threads=1), notes
        except rustjoy.FlowError as error:  # it has a tape, which cannot go to another process
            if "awp is zero" in str(error) and NO_MASS not in notes:
                evaluation = rustjoy.Evaluation.from_bytes(add_masses(text).encode("latin-1"))
                notes.append(NO_MASS)
            elif "error in rdunf2" in str(error) and NO_TABLE not in notes:
                steps = steps.replace("branch 2 / Unresolved", Pipeline(()))
                notes.append(NO_TABLE)
            else:
                raise ValueError(f"{type(error).__name__}: {error}") from None


def process(data: bytes, steps, release: str) -> dict[float, Target]:
    """{temperature in K: the files of the target} of an ENDF file; empty if it is not a neutron evaluation"""
    if not is_endf(data):
        return {}
    text, extended = extend_tables(data.decode("latin-1"))
    evaluation = rustjoy.Evaluation.from_bytes(text.encode("latin-1") if extended else data)
    if evaluation.kind != "neutron":
        return {}
    za = round(evaluation.za)
    zai = za * 10 + evaluation.isomer
    result, repaired = run(steps, evaluation, text)
    found = sections(result.to_bytes().decode("ascii"))
    temperature = mt5.number(found[0][1][3][:11])
    complete, changed = complete_sums(found)
    values = cross_sections(complete)
    endf, emptied = empty_fields(lambda now, emptied: endf_file(now, data, [
        f"Cross sections in the UKAEA {GROUPS} groups at {temperature:g} K", f"Release {release} of github.com/nuclidahq/datasets",
        f"Made with rustjoy {rustjoy.__version__} (PREPRO, NJOY2016), GROUPIE, weight 1/E",
        "Not an official file of the library. SHA-256 of the original:", hashlib.sha256(data).hexdigest(), *repaired,
        *(f"MT={mt} is the sum of its parts: the original has other values" for mt in changed),
        *(f"{place} ends too early in the original: it is 0 from there on" for place in extended),
        *(f"MF={int(x[4:6])}, MT={int(x[6:])} of the original: fields that must be 0 are 0 here" for x in emptied)]), complete)
    check_data(endf, found, changed, emptied)
    count = sum(len(x["v"]) for items in values.values() for x in items)
    return {temperature: Target(zai, count, {f"{nuclide(za, evaluation.isomer)}.endf": endf}, {f"{zai}.json": dump(values)},
                                tape_of(endf))}
