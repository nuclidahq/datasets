"""
JEFF-4.0 (OECD NEA, 2025): the neutron cross sections of all targets
in 1102 groups at 293.6 K, for NIS and for plots.

    uv run libraries/groupwise/jeff40.py

It needs 5 GB of disk and about 10 minutes. The result is in build/groupwise/jeff40/release/.
"""

from pipeline import Library, Source, build
from pipeline.groupwise import recipe

TEMPERATURE = 293.6  # K

LIBRARY = Library(
    id="jeff40",
    label="JEFF-4.0",
    version=2,  # of this data, not of the library: one higher for each new release
    source=Source(
        url="https://data.oecd-nea.org/api/records/e9ajn-a3p20/files/JEFF40-Evaluations-Neutron-593.zip/content",
        name="JEFF40-Evaluations-Neutron-593.zip",
        sha256="202c43e8bbea9ed530b6368cc7ef9fc919776e87bc79db5d4bbde937a999472f",
    ),
    licence="CC BY 4.0, https://creativecommons.org/licenses/by/4.0/",
    citation="JEFF-4.0 Evaluated Data: neutron data, Joint Evaluated Fission and Fusion Project, OECD NEA, 2025, "
             "https://doi.org/10.82555/e9ajn-a3p20",
    kind="groupwise",
    temperatures=[TEMPERATURE],
    # the recipe of NIS, the same for all the libraries
    recipe=recipe(TEMPERATURE),
    targets=593,
)

if __name__ == "__main__":
    build(LIBRARY, __file__)
