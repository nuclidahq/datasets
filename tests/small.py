"""A small library for the tests."""

import tarfile

from endf import endf
from rustjoy.operations import Broaden, Keep, Reconstruct

from pipeline import Library, Source
from pipeline.download import sha256

SCRIPT = __file__


def recipe(temperatures):
    return Reconstruct(tolerance=0.001) | (Keep() & Broaden(temperatures=temperatures, tolerance=0.001))


def library(root, files, **changes):
    """a library of these files: {name: text}"""
    folder = root / "original"
    for name, text in files.items():
        (folder / name).parent.mkdir(parents=True, exist_ok=True)
        (folder / name).write_bytes(text.encode())
    archive = root / "library.tar.gz"
    with tarfile.open(archive, "w:gz") as out:
        out.add(folder, "library")
    values = dict(
        id="test1", label="TEST-1", version=3, source=Source(archive.as_uri(), archive.name, sha256(archive)),
        licence="CC BY 4.0", citation="A. Author, 2026", temperatures=[0, 293.6, 900], recipe=recipe([293.6, 900]), targets=2)
    return Library(**{**values, **changes})


GOOD = {
    "n/Mn055.endf": endf(25055),
    "n/Mn056m.endf": endf(25056, isomer=1, n2n=(875, 876)),
    "CHANGELOG.txt": "not an evaluation\nof a nuclide\n",
    "p/protons.endf": endf(25055, sublibrary=10010),
}
