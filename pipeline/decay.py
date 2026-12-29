"""
The decay data of one nuclide.

    <zai>.json    {"half_life", "energies": {"light", "electromagnetic", "heavy"},
                   "modes": [{"rtyp", "branching", "q", "daughter", "emitted"}]}

The half-life is in seconds (null: stable), and the energies in eV: the mean energy of the electrons, of the photons, and of the
heavy particles of a decay. RTYP is the ENDF number of a mode: 1 β-, 2 β+ and electron capture, 3 isomeric transition, 4 α, 5 n,
6 spontaneous fission, 7 p, and 1.5 is β- and then n. The daughter is null for spontaneous fission, and if the mode is not known.
"""

from . import tape

# the change of (Z, A), and the particle that leaves
CHANGES = {0: (0, 0, None), 1: (1, 0, None), 2: (-1, 0, None), 3: (0, 0, None), 4: (-2, -4, 20040), 5: (0, -1, 10), 7: (-1, -1, 10010)}


def products(zai: int, rtyp: float, state: int) -> tuple[int | None, list[int]]:
    """(the daughter, the particles) of a mode"""
    first, others = f"{rtyp:.6f}".split(".")
    z, a, emitted = zai // 10000, zai // 10 % 1000, []
    for step in [first, *others.rstrip("0")]:
        if int(step) not in CHANGES:
            return None, []
        dz, da, particle = CHANGES[int(step)]
        z, a = z + dz, a + da
        emitted += [particle] if particle else []
    return z * 10000 + a * 10 + state, emitted


def values(zai: int, sections: dict) -> tuple[dict, int]:
    data = sections[457]
    stable = data["NST"] == 1
    modes = []
    for k in sorted(data.get("RTYP", {})) if not stable else []:
        daughter, emitted = products(zai, data["RTYP"][k], round(data["RFS"][k]))
        modes.append({"rtyp": data["RTYP"][k], "branching": data["BR"][k], "q": data["Q"][k], "daughter": daughter, "emitted": emitted})
    found = data.get("Ebar_x") or {1: 0.0, 2: 0.0, 3: 0.0}  # a stable nuclide has none
    energies = {name: found[k] for k, name in enumerate(("light", "electromagnetic", "heavy"), 1)}
    return {"half_life": None if stable else data["Thalf"], "energies": energies, "modes": modes}, max(len(modes), 1)


def process(data: bytes, recipe, release: str):
    return tape.process(data, "decay", values)
