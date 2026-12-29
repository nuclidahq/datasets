"""
Decay data and fission yields: the original files, checked and in other formats. There is no processing: all the values are those
of the library.

The ENDF file of a nuclide has the lines of the original, with no change, between the first and the last line of a tape. (But a TAB
in the description, which ENDF-6 does not permit, is a space.)

The tape with all the nuclides is for NIS. Its reader (ENDFtk) does not know a discrete spectrum with 8 numbers for each line
(NT=8, permitted by ENDF-6): there, a line has 12 numbers, and the 4 new ones are 0. NIS does not use them.
"""

from endf_parserpy import EndfParserFactory

from .groupwise import tape_of
from .pointwise import Target, check_endf, dump, is_endf, nuclide

SUBLIBRARIES = {"decay": 4, "sfy": 5, "nfy": 11}


def for_nis(tape: bytes) -> bytes:
    lines = tape.decode("ascii").splitlines()
    for k, line in enumerate(lines):
        # the first line of a discrete line: its energy, 0, 0, NT and 0
        if line[70:75] == " 8457" and [line[a:a + 11].strip() for a in (22, 33, 44, 55)] == ["0", "0", "8", "0"]:
            if lines[k + 2][22:66].strip():
                raise ValueError(f"{line}: not a list of 8 numbers")
            lines[k] = f"{line[:44]}{12:11d}{line[55:]}"
            lines[k + 2] = lines[k + 2][:22] + 4 * " 0.000000+0" + lines[k + 2][66:]
    return "".join(f"{line}\n" for line in lines).encode("ascii")


def process(data: bytes, kind: str, values) -> dict[None, Target]:
    """the files of a nuclide. values is a function: (ZAI, the sections of MF=8) -> (contents of the JSON file, how many values).
    Empty if it is not a file of this kind"""
    if not is_endf(data):
        return {}
    data = data.replace(b"\t", b" ")
    check_endf(data)
    found = EndfParserFactory.create().parse(data.decode("ascii").splitlines())
    head = found[1][451]
    if head["NSUB"] != SUBLIBRARIES[kind]:
        return {}
    za = round(head["ZA"])
    zai = za * 10 + head["LISO"]
    contents, count = values(zai, found[8])
    return {None: Target(zai, count, {f"{nuclide(za, head['LISO'])}.endf": data}, {f"{zai}.json": dump(contents)},
                         for_nis(tape_of(data)))}
