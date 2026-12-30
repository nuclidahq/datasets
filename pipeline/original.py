"""
The original ENDF file: a correction of its tables before the processing, and its cross sections, to compare them with the result.

ENDF-6 wants each cross section up to the highest energy of the file. In some files, a table stops before it: (n,γ) of Nd142 in
JEFF-4.0 stops at 30 MeV, but the file goes to 200 MeV. NJOY then loses the points of all the reactions over 30 MeV. Here, these
tables get the value 0 up to the highest energy, as in the other files.

NJOY calculates no heating if a product has no mass: He5 and He6 in C13 and O17 of JEFF-3.3. add_masses gives them their mass.
"""

import re
import warnings
from collections.abc import Iterator

import numpy as np
from endf_parserpy import EndfParserFactory

from . import mt5

STRAIGHT = 2  # the interpolation law: straight lines between the points
TOTAL = " 3  1"


MASSES = {2005: 4.969001, 2006: 5.967181}  # {ZA: the mass divided by the mass of the neutron} of the nuclei with no mass


def add_masses(file: str) -> str:
    """the ENDF file with the mass of He5 and He6 in the products of MF=6 that have the mass 0"""
    product = re.compile(r" 2\.00[56]000?\+3 0\.0+\+0(?: *\d+){4}")
    return "\n".join(
        f"{line[:11]}{mt5.endf_number(MASSES[round(mt5.number(line[:11]))])}{line[22:]}"
        if line[70:72] == " 6" and product.fullmatch(line[:66]) else line for line in file.splitlines()) + "\n"


def sections(lines: list[str], files: tuple[str, ...]) -> dict[str, list[str]]:
    """{MF and MT, 5 characters: its lines} of these files (MF)"""
    found = {}
    for line in lines:
        if line[70:72] in files and line[72:75] != "  0":
            found.setdefault(line[70:75], []).append(line)
    return found


def tables(lines: list[str]) -> Iterator[tuple[list[str], tuple]]:
    """(the lines of the table, the table) for each table in a section of MF=3 or 10"""
    reader = mt5.Reader(lines)
    head = reader.cont()
    for _ in range(head[4] if lines[0][70:72] == "10" else 1):
        start = reader.k
        table = reader.table()
        yield lines[start:reader.k], table


def longer(lines: list[str], table: tuple, top: float) -> list[str]:
    """the texts of a table, with the value 0 from its end to the energy top. The other numbers do not change"""
    _, x, y, ends, _ = table
    more = [(x[-1], 0.0), (top, 0.0)] if y[-1] else [(top, 0.0)]
    n, first = len(x) + len(more), 1 + (len(ends) + 2) // 3
    laws = "".join(line[:66] for line in lines[1:first])[:22 * len(ends)] + f"{n:11d}{STRAIGHT:11d}"
    data = "".join(line[:66] for line in lines[first:])[:22 * len(x)] + "".join(mt5.endf_number(v) for point in more for v in point)
    return [f"{lines[0][:44]}{len(ends) + 1:11d}{n:11d}",
            *(text[k:k + 66] for text in (laws, data) for k in range(0, len(text), 66))]


def extend_tables(file: str) -> tuple[str, list[str]]:
    """(the ENDF file with its cross sections up to the energy of the total, the names of the changed sections)"""
    lines = file.splitlines()
    found = sections(lines, (" 3", "10"))
    if TOTAL not in found:
        return file, []
    ((_, total),) = tables(found[TOTAL])
    top = total[1][-1]
    changed = {}
    for place, old in found.items():
        parts = list(tables(old))
        if any(table[1][-1] < top for _, table in parts):
            texts = [old[0][:66]]
            for part, table in parts:
                texts += longer(part, table, top) if table[1][-1] < top else [line[:66] for line in part]
            changed[place] = [f"{text:66s}{old[0][66:75]}{k % 100000:5d}" for k, text in enumerate(texts, 1)]
    if not changed:
        return file, []

    new, written = [], set()
    for line in lines:
        place = line[70:75]
        if place in changed:
            # all the new lines in the place of the first old line
            new += [] if place in written else changed[place]
            written.add(place)
        elif place == " 1451" and (section := f"{line[31:33]}{line[41:44]}") in changed and not line[:22].strip():
            new.append(f"{line[:44]}{len(changed[section]):11d}{line[55:]}")  # the list of the sections
        else:
            new.append(line)
    return "\n".join(new) + "\n", [f"MF={int(place[:2])}, MT={int(place[2:])}" for place in changed]


def cross_sections(file: str) -> dict[int, tuple[np.ndarray, np.ndarray, np.ndarray]]:
    """{MT: (energies, values, the interpolation law of each interval)} of MF=3"""
    found = {}
    for place, lines in sections(file.splitlines(), (" 3",)).items():
        ((_, (_, x, y, ends, laws)),) = tables(lines)
        found[int(place[2:])] = np.array(x), np.array(y), np.repeat(laws, np.diff([1, *ends]))
    return found


def highest_resonance(file: str) -> float:
    """the highest energy of the resonances (MF=2, MT=151). Over it, MF=3 has the cross sections"""
    if not any(line[70:75] == " 2151" for line in file.splitlines()):
        return 0.0
    # the originals are not always strict ENDF-6: the parser accepts it here
    parser = EndfParserFactory.create(select="cpp", ignore_number_mismatch=True, ignore_zero_mismatch=True, ignore_varspec_mismatch=True,
                                      accept_spaces=True, ignore_blank_lines=True, ignore_send_records=True, ignore_missing_tpid=True)
    with warnings.catch_warnings(action="ignore"):
        isotopes = parser.parse(file.splitlines(), include=[(2, 151)])[2][151]["isotope"]
    # LRU=0 is a range with no resonances
    return max((part["EH"] for isotope in isotopes.values() for part in isotope["range"].values() if part["LRU"]), default=0.0)
