"""
JEFF-3.3 (OECD NEA, 2017): the radioactive decay data of all nuclides: half-lives, modes and mean energies.

    uv run libraries/decay/jeff33.py

It takes less than a minute. The result is in build/decay/jeff33/release/. There is no processing: the values are those of the library.
"""

from pipeline import Library, Source, build

LIBRARY = Library(
    id="jeff33",
    label="JEFF-3.3",
    version=1,  # of this data, not of the library: one higher for each new release
    source=Source(
        url="https://data.oecd-nea.org/api/records/qfhqd-s0y84/files/JEFF33-rdd_all.asc/content",
        name="JEFF33-rdd_all.asc",
        sha256="defc9c0e07129e4bcfe789186ddffab487efde863739c989e5a67dc46ac883ba",
    ),
    licence="CC BY 4.0, https://creativecommons.org/licenses/by/4.0/",
    citation="JEFF-3.3 Evaluated Data: radioactive decay data, Joint Evaluated Fission and Fusion Project, OECD NEA, 2017, "
             "https://doi.org/10.82555/qfhqd-s0y84",
    kind="decay",
    targets=3852,
)

if __name__ == "__main__":
    build(LIBRARY, __file__)
