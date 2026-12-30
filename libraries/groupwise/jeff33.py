"""
JEFF-3.3 (OECD NEA, 2017): the neutron cross sections of all targets
in 1102 groups at 293.6 K, for NIS and for plots.

    uv run libraries/groupwise/jeff33.py

It needs 5 GB of disk and about 10 minutes. The result is in build/groupwise/jeff33/release/.
"""

from pipeline import Library, Source, build
from pipeline.groupwise import recipe

TEMPERATURE = 293.6  # K

LIBRARY = Library(
    id="jeff33",
    label="JEFF-3.3",
    version=1,  # of this data, not of the library: one higher for each new release
    source=Source(
        url="https://data.oecd-nea.org/api/records/bh7jn-rm903/files/JEFF33-n.tgz/content",
        name="JEFF33-n.tgz",
        sha256="7294ea5679bb99417344ce2eaa724463ec67bc085a99bcfb5a0901fe99d9d194",
    ),
    licence="CC BY 4.0, https://creativecommons.org/licenses/by/4.0/",
    citation="JEFF-3.3 Evaluated Data: neutron data, Joint Evaluated Fission and Fusion Project, OECD NEA, 2017, "
             "https://doi.org/10.82555/bh7jn-rm903",
    kind="groupwise",
    temperatures=[TEMPERATURE],
    # the recipe of NIS, the same for all the libraries
    recipe=recipe(TEMPERATURE),
    targets=562,
)

if __name__ == "__main__":
    build(LIBRARY, __file__)
