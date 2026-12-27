"""
JEFF-4.0 (OECD NEA, 2025): the pointwise neutron cross sections of all targets
at 0, 293.6, 600 and 900 K.

    uv run libraries/pointwise/jeff40.py

It needs 5 GB of disk and about 10 minutes. The result is in build/pointwise/jeff40/release/.
"""

from rustjoy.operations import Broaden, Keep, Reconstruct

from pipeline import Library, Source, build

TEMPERATURES = [0, 293.6, 600, 900]  # K

LIBRARY = Library(
    id="jeff40",
    label="JEFF-4.0",
    version=1,  # of this data, not of the library: one higher for each new release
    source=Source(
        url="https://data.oecd-nea.org/api/records/e9ajn-a3p20/files/JEFF40-Evaluations-Neutron-593.zip/content",
        name="JEFF40-Evaluations-Neutron-593.zip",
        sha256="202c43e8bbea9ed530b6368cc7ef9fc919776e87bc79db5d4bbde937a999472f",
    ),
    licence="CC BY 4.0, https://creativecommons.org/licenses/by/4.0/",
    citation="JEFF-4.0 Evaluated Data: neutron data, Joint Evaluated Fission and Fusion Project, OECD NEA, 2025, "
             "https://doi.org/10.82555/e9ajn-a3p20",
    temperatures=TEMPERATURES,
    # RECONR makes the cross sections from the resonance parameters: this is the data at 0 K, which Keep keeps. BROADR
    # broadens it to each of the other temperatures. The tolerance is 0.1 %
    recipe=Reconstruct(tolerance=0.001) | (Keep() & Broaden(temperatures=TEMPERATURES[1:], tolerance=0.001)),
    targets=593,
)

if __name__ == "__main__":
    build(LIBRARY, __file__)
