"""
Corrections of an original ENDF file before the processing.

ENDF-6 wants each cross section up to the highest energy of the file. In some files, a table stops before it: (n,γ) of Nd142 in
JEFF-4.0 stops at 30 MeV, but the file goes to 200 MeV. NJOY then loses the points of all the reactions over 30 MeV. Here, these
tables get the value 0 up to the highest energy, as in the other files.
"""

from . import mt5

STRAIGHT = 2  # the interpolation law: straight lines between the points
TOTAL = " 3  1"


def extend_tables(file: str) -> tuple[str, list[int]]:
    """(the ENDF file with all its cross sections up to the energy of the total, the changed MT)"""
    lines = file.splitlines()
    starts = {}
    for k, line in enumerate(lines):
        if line[70:72] == " 3" and line[72:75] != "  0":
            starts.setdefault(line[70:75], []).append(k)
    if TOTAL not in starts:
        return file, []

    def points(numbers):
        """(the number of interpolation ranges, the number of points, the first line of the points)"""
        ranges, count = (int(lines[numbers[1]][k:k + 11]) for k in (44, 55))
        return ranges, count, 2 + (ranges + 2) // 3

    def last(numbers):
        """the last energy, and its value"""
        _, count, first = points(numbers)
        text = "".join(lines[k][:66] for k in numbers[first:])
        return mt5.number(text[22 * count - 22:22 * count - 11]), mt5.number(text[22 * count - 11:22 * count])

    top, _ = last(starts[TOTAL])
    changed = {}
    for place, numbers in starts.items():
        end, value = last(numbers)
        if end >= top:
            continue
        ranges, count, first = points(numbers)
        more = [(end, 0.0), (top, 0.0)] if value else [(top, 0.0)]
        n = count + len(more)
        laws = "".join(lines[k][:66] for k in numbers[2:first])[:22 * ranges] + f"{n:11d}{STRAIGHT:11d}"
        data = "".join(lines[k][:66] for k in numbers[first:])[:22 * count] + "".join(
            mt5.endf_number(x) for point in more for x in point)
        texts = [lines[numbers[0]][:66], f"{lines[numbers[1]][:44]}{ranges + 1:11d}{n:11d}",
                 *(text[k:k + 66] for text in (laws, data) for k in range(0, len(text), 66))]
        changed[place] = [f"{text:66s}{lines[numbers[0]][66:75]}{k:5d}" for k, text in enumerate(texts, 1)]
    if not changed:
        return file, []

    new = []
    for k, line in enumerate(lines):
        place = line[70:75]
        if place in changed:
            # all the new lines in the place of the first old line
            new += changed[place] if k == starts[place][0] else []
        elif place == " 1451" and (section := f"{line[31:33]}{line[41:44]}") in changed and not line[:22].strip():
            new.append(f"{line[:44]}{len(changed[section]):11d}{line[55:]}")  # the list of the sections
        else:
            new.append(line)
    return "\n".join(new) + "\n", [int(place[2:]) for place in changed]
