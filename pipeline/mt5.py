"""
The products of MT=5, (n,anything), of one ENDF file.

Many evaluations have the products of MT=5 only in MF=6: the cross section is in MF=3, and MF=6 has the yield of each product.
Here each product gets its own cross section in MF=10, MT=5: the cross section times the yield. The number of its final state
(LFS) is the number of the isomer.

This is the same step as in NIS (https://github.com/nuclidahq/nis), and it gives the same lines.
"""

import bisect

MT = 5


def number(text: str) -> float:
    """an ENDF number: 1.8037+4, 1.8037E+4 or 18037.0"""
    text = text.strip().replace("D", "E")
    place = max(text.rfind("+"), text.rfind("-"))
    if place > 0 and text[place - 1] not in "eE":
        text = f"{text[:place]}e{text[place:]}"
    return float(text or 0)


def endf_number(x: float) -> str:
    """a number in 11 characters, with as many digits as there is space for"""
    if abs(x) < 1e-99:
        return " 0.000000+0"
    for digits in (6, 5, 4, 3):
        mantissa, exponent = f"{x:.{digits}e}".split("e")
        text = f"{mantissa}{int(exponent):+d}"
        if len(text) <= 11:
            return text.rjust(11)
    raise ValueError(f"{x} does not fit in 11 characters")


class Reader:
    """reads the records of one section"""

    def __init__(self, lines: list[str]):
        self.lines, self.k = lines, 0

    def cont(self) -> list:
        """the first two numbers, and the four integers"""
        line = self.lines[self.k]
        self.k += 1
        return [number(line[:11]), number(line[11:22]), *(int(line[k:k + 11].strip() or 0) for k in (22, 33, 44, 55))]

    def numbers(self, n: int) -> list[float]:
        lines = self.lines[self.k:self.k + (n + 5) // 6]
        self.k += len(lines)
        return [number(line[k:k + 11]) for line in lines for k in range(0, 66, 11)][:n]

    def skip(self, n: int):
        self.k += (n + 5) // 6

    def table(self) -> tuple:
        """(the first line, x, y, the last point of each range, the interpolation law of each range)"""
        head = self.cont()
        ranges, xy = self.numbers(2 * head[4]), self.numbers(2 * head[5])
        return head, xy[::2], xy[1::2], [int(x) for x in ranges[::2]], [int(x) for x in ranges[1::2]]

    def skip_law(self, law: int):
        """the energies and angles of a product: not used here"""
        if law in (1, 2, 5):
            self.skip_lists()
        elif law == 6:
            self.cont()
        elif law == 7:
            for _ in range(self.skip_ranges()):
                for _ in range(self.skip_ranges()):
                    self.table()
        elif law not in (0, 3, 4):
            raise ValueError(f"MF=6, MT=5 has the unknown LAW={law}")

    def skip_ranges(self) -> int:
        """the number of records after a TAB2 record"""
        head = self.cont()
        self.skip(2 * head[4])
        return head[5]

    def skip_lists(self):
        for _ in range(self.skip_ranges()):
            self.skip(self.cont()[4])


def value(table: tuple, e: float, below: bool) -> float:
    """the value of a table at the energy e: 0 out of its range. At a step, the value below or above it"""
    _, x, y, breaks, laws = table
    if not x or e < x[0] or e > x[-1] or (below and e == x[0]):
        return 0.0
    if below:
        k = bisect.bisect_left(x, e) - 1
    else:
        k = bisect.bisect_right(x, e) - 1
        if k >= len(x) - 1:
            return y[-1]
    if laws and laws[bisect.bisect_left(breaks, k + 2)] == 1:  # a histogram
        return y[k]
    if x[k + 1] == x[k]:
        return y[k + 1]
    return y[k] + (y[k + 1] - y[k]) * (e - x[k]) / (x[k + 1] - x[k])


def product(xs: tuple, yields: tuple) -> tuple[list, list]:
    """the cross section times the yield, at all the energies of both. A step stays a step"""
    grid, values = [], []
    first, last = yields[1][0], yields[1][-1]
    for e in sorted({e for e in xs[1] + yields[1] if first <= e <= last}):
        # not less than zero: rounding in the data can give a small negative value
        below, above = (max(value(xs, e, side) * value(yields, e, side), 0.0) for side in (True, False))
        if grid and below != above:
            grid.append(e)
            values.append(below)
        grid.append(e)
        values.append(above)
    return grid, values


def section(lines: list[str]) -> list[str]:
    """the texts (66 characters) of MF=10, MT=5, from the lines of an ENDF file. Empty if there are no products"""
    xs, products = ([line for line in lines if line[70:75] == place] for place in (" 3  5", " 6  5"))
    if not xs or not products:
        return []
    reader = Reader(xs)
    za, awr, *_ = reader.cont()
    xs = reader.table()
    reader, found = Reader(products), []
    for _ in range(reader.cont()[4]):
        yields = reader.table()
        zap, state, law = round(yields[0][0]), yields[0][2], yields[0][3]
        reader.skip_law(law)
        grid, values = product(xs, yields)
        if any(values):
            found.append((zap, state, grid, values))
    if not found:
        return []
    zero = endf_number(0)
    texts = [f"{endf_number(za)}{endf_number(awr)}{0:11d}{0:11d}{len(found):11d}{0:11d}"]
    for zap, state, grid, values in found:
        numbers = "".join(endf_number(x) for point in zip(grid, values) for x in point)
        texts += [f"{zero}{zero}{zap:11d}{state:11d}{1:11d}{len(grid):11d}", f"{len(grid):11d}{2:11d}",
                  *(numbers[k:k + 66] for k in range(0, len(numbers), 66))]
    return texts


def add_products(file: str) -> str:
    """the ENDF file with the products of MT=5 in MF=10, if it does not have them. (PREPRO ACTIVATE makes them for most files)"""
    lines = file.splitlines(keepends=True)
    places = [line[70:75] for line in lines]
    texts = [] if "10  5" in places else section(lines)
    if not texts:
        return file
    mat = next(line[66:70] for line in lines if line[70:75] == " 3  5")
    new = [f"{text:66s}{mat}10  5{k % 100000:5d}\n" for k, text in enumerate(texts, 1)] + [f"{'':66s}{mat}10  099999\n"]
    # before the first section of MF=10, or before the next file, or before the end of the material
    material = [k for k, line in enumerate(lines) if line[66:70] == mat]
    products = [k for k in material if places[k][:2] == "10"]
    if products:
        place = next(k for k in [*products, products[-1] + 1] if k > products[-1] or int(places[k][2:]) > MT)
    else:
        place = next((k for k in material if int(places[k][:2]) > 10), material[-1] + 1)
        new.append(f"{'':66s}{mat} 0  0    0\n")
    return "".join(lines[:place] + new + lines[place:])
