"""A small ENDF-6 file for the tests: one resonance, a threshold reaction and a level of (n,n')."""

from pipeline.mt5 import number

MAT, AWR = 2525, 54.4661
RESONANCE, WIDTH_N, WIDTH_G = 100.0, 0.1, 0.1


def field(v):
    if isinstance(v, int):
        return f"{v:11d}"
    mantissa, exponent = f"{v:.6e}".split("e")
    return f"{mantissa}{int(exponent):+d}".rjust(11)


def endf(za, isomer=0, sublibrary=10, n2n=(16,), neutrons=False):
    """an ENDF-6 file: capture and elastic scattering from one resonance, MT=51 and 103, and (n,2n) in the reactions n2n.
    neutrons: also the angles (MF=4) and energies (MF=5) of the neutrons that go out, which the heating needs"""
    lines = [f"{'a test file':66s}   1 0  0"]

    def section(mf, mt, records):
        rows = [r if isinstance(r, str) else "".join(field(v) for v in r) for r in records]
        lines.extend(f"{row:66s}{MAT:4d}{mf:2d}{mt:3d}" for row in rows)
        lines.append(f"{'':66s}{MAT:4d}{mf:2d}  0")

    def table(q, points):
        flat = [x for point in points for x in point]
        return [[za * 1.0, AWR, 0, 0, 0, 0], [q, q, 0, 0, 1, len(points)], [len(points), 2],
                *[flat[k:k + 6] for k in range(0, len(flat), 6)]]

    end = 2e7
    zero = [(1e-5, 0.0), (1e3, 0.0), (end, 0.0)]
    tables = {
        # over the resonances: about the elastic cross section at their end, as in a real evaluation
        **{mt: table(0.0, [*zero[:2], (1e3, 3.17), (end, 3.17)]) for mt in (1, 2)},
        # (n,2n) has a step to zero at 15 MeV: the zeros after it are not kept
        51: table(-1.0e6, [(1.02e6, 0.0), (2e6, 1.0), (end, 0.1)]),
        102: table(7.0e6, zero),
        103: table(5.0e5, [(1e-5, 0.0), (1e6, 0.0), (2e6, 0.02), (end, 0.03)]),
        **{mt: table(-1.0e7, [(1.02e7, 0.0), (1.4e7, 0.5), (1.5e7, 0.4), (1.5e7, 0.0), (end, 0.0)]) for mt in n2n},
    }
    tables = dict(sorted(tables.items()))
    head = [za * 1.0, AWR, 0]
    # the same in all directions, and an evaporation spectrum of 0.5 MeV
    angles = {mt: [[*head, 0, 0, 0], [0.0, AWR, 1, 2, 0, 0]] for mt in tables if mt not in (1, 102, 103)}
    spectra = {mt: [[*head, 0, 1, 0], [1.02e7, 0.0, 0, 9, 1, 2], [2, 2], [1.02e7, 1.0, end, 1.0],
                    [0.0, 0.0, 0, 0, 1, 2], [2, 2], [1.02e7, 5e5, end, 5e5]] for mt in n2n}
    files = {3: tables, **({4: angles, 5: spectra} if neutrons else {})}
    sections = [(1, 451, 0), (2, 151, 6), *[(mf, mt, len(t)) for mf, found in files.items() for mt, t in found.items()]]
    section(1, 451, [
        [za * 1.0, AWR, 1, 0, 0, 0], [0.0, 0.0, isomer, isomer, 0, 6], [1.0, end, 8, 0, sublibrary, 8],
        [0.0, 0.0, 0, 0, 5, len(sections)], *["a test"] * 5,
        *[" " * 22 + "".join(field(v) for v in (*s, 0)) for s in sections]])
    lines.append(f"{'':66s}{MAT:4d} 0  0")
    section(2, 151, [
        [za * 1.0, AWR, 0, 0, 1, 0], [za * 1.0, 1.0, 0, 0, 1, 0], [1e-5, 1e3, 1, 1, 0, 0], [0.0, 0.5, 0, 0, 1, 0],
        [AWR, 0.0, 0, 0, 6, 1], [RESONANCE, 0.5, WIDTH_N + WIDTH_G, WIDTH_N, WIDTH_G, 0.0]])
    lines.append(f"{'':66s}{MAT:4d} 0  0")
    for mf, found in files.items():
        for mt, records in found.items():
            section(mf, mt, records)
        lines.append(f"{'':66s}{MAT:4d} 0  0")
    lines += [f"{'':66s}   0 0  0", f"{'':66s}  -1 0  0"]
    return "\n".join(lines) + "\n"


def short_table(file, value):
    """the ENDF file with (n,p) only up to 15 MeV, where it has this value"""
    lines = file.splitlines()
    place = [k for k, line in enumerate(lines) if line[70:75] == " 3103"]
    data = "".join(lines[k][:66] for k in place[3:])
    points = [data[k:k + 22] for k in range(0, len(data), 22) if data[k:k + 11].strip() and number(data[k:k + 11]) < 1.5e7]
    text, n, law = "".join(points) + f"{' 1.500000+7':11s}{value:11.6f}", len(points) + 1, lines[place[2]][11:22]
    new = [lines[place[0]][:66], f"{lines[place[1]][:44]}{1:11d}{n:11d}", f"{n:11d}{law}",
           *(text[k:k + 66] for k in range(0, len(text), 66))]
    lines[place[0]:place[-1] + 1] = [f"{x:66s}{MAT} 3103{k:5d}" for k, x in enumerate(new, 1)]
    return "\n".join(lines) + "\n"
