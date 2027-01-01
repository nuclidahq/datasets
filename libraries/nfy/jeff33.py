"""
JEFF-3.3 (OECD NEA, 2017): the fission yields for fission by neutrons.

    uv run libraries/nfy/jeff33.py

It takes less than a minute. The result is in build/nfy/jeff33/release/. There is no processing: the values are those of the library.
"""

from pipeline import Library, Source, build

LIBRARY = Library(
    id="jeff33",
    label="JEFF-3.3",
    version=1,  # of this data, not of the library: one higher for each new release
    source=Source(
        url="https://data.oecd-nea.org/api/records/nhfqy-hvz09/files/JEFF33-nfy.asc/content",
        name="JEFF33-nfy.asc",
        sha256="19ba45db933acb07bd68e2b32c579bd58c1eec04c2a0e18e914ec63cbc209bb5",
    ),
    licence="CC BY 4.0, https://creativecommons.org/licenses/by/4.0/",
    citation="JEFF-3.3 Evaluated Data: fission product yields data, Joint Evaluated Fission and Fusion Project, OECD NEA, 2017, "
             "https://doi.org/10.82555/nhfqy-hvz09",
    kind="nfy",
    targets=19,
)

if __name__ == "__main__":
    build(LIBRARY, __file__)
