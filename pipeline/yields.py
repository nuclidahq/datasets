"""
The fission yields of one nuclide, for fission by neutrons (nfy) or spontaneous fission (sfy).

    <zai>.json    {"energies", "products", "independent", "cumulative"}

The energies are those of the neutron (eV): for spontaneous fission there is only 0. "independent" and "cumulative" have a list
for each energy, with the yield of each product for one fission.
"""

from . import tape


def table(section: dict) -> list[tuple[float, dict[int, float]]]:
    """[(energy, {ZAI of the product: yield})]"""
    found = section.get("YI") or section["YC"]
    return [(section["E"][k], {round(section["ZAFP"][k][n]) * 10 + round(section["FPS"][k][n]): found[k][n]
                               for n in section["ZAFP"][k]}) for k in sorted(section["E"])]


def values(zai: int, sections: dict) -> tuple[dict, int]:
    independent, cumulative = table(sections[454]), table(sections[459])
    energies = [e for e, _ in independent]
    if energies != [e for e, _ in cumulative]:
        raise ValueError("the independent and the cumulative yields do not have the same energies")
    products = sorted({p for _, found in independent + cumulative for p in found})
    return {"energies": energies, "products": products,
            "independent": [[found.get(p, 0) for p in products] for _, found in independent],
            "cumulative": [[found.get(p, 0) for p in products] for _, found in cumulative]}, len(products) * len(energies)


def neutron(data: bytes, recipe, release: str):
    return tape.process(data, "nfy", values)


def spontaneous(data: bytes, recipe, release: str):
    return tape.process(data, "sfy", values)
