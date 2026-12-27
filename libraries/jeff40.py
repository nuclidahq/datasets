"""
JEFF-4.0 (OECD NEA, 2025): the pointwise neutron cross sections of all targets at 293.6 K.

    uv run libraries/jeff40.py

It needs 2 GB of disk and some minutes. The result is in build/jeff40/release/.
"""

from rustjoy.operations import Broaden, Reconstruct

from pipeline import Library, Source, build

TEMPERATURE = 293.6  # K

LIBRARY = Library(
    id="jeff40",
    label="JEFF-4.0",
    version=1,  # one higher for each new release of this data
    source=Source(
        url="https://data.oecd-nea.org/api/records/e9ajn-a3p20/files/JEFF40-Evaluations-Neutron-593.zip/content",
        name="JEFF40-Evaluations-Neutron-593.zip",
        sha256="202c43e8bbea9ed530b6368cc7ef9fc919776e87bc79db5d4bbde937a999472f",
    ),
    licence="CC BY 4.0, https://creativecommons.org/licenses/by/4.0/",
    citation="JEFF-4.0 Evaluated Data: neutron data, Joint Evaluated Fission and Fusion Project, OECD NEA, 2025, "
             "https://doi.org/10.82555/e9ajn-a3p20",
    temperature=TEMPERATURE,
    # the cross sections from the resonance parameters (RECONR), then the temperature (BROADR). The tolerance is 0.1 %
    recipe=Reconstruct(tolerance=0.001) | Broaden(temperatures=[TEMPERATURE], tolerance=0.001),
    targets=593,
)

if __name__ == "__main__":
    build(LIBRARY)
