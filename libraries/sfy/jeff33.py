"""
JEFF-3.3 (OECD NEA, 2017): the fission yields for spontaneous fission.

    uv run libraries/sfy/jeff33.py

It takes less than a minute. The result is in build/sfy/jeff33/release/. There is no processing: the values are those of the library.
"""

from pipeline import Library, Source, build

LIBRARY = Library(
    id="jeff33",
    label="JEFF-3.3",
    version=1,  # of this data, not of the library: one higher for each new release
    source=Source(
        url="https://data.oecd-nea.org/api/records/nhfqy-hvz09/files/JEFF33-sfy.asc/content",
        name="JEFF33-sfy.asc",
        sha256="1484f0ea3fd91c1d60faec07d341b9acfe68482988e98648ceb25c2f1bc0c40a",
    ),
    licence="CC BY 4.0, https://creativecommons.org/licenses/by/4.0/",
    citation="JEFF-3.3 Evaluated Data: fission product yields data, Joint Evaluated Fission and Fusion Project, OECD NEA, 2017, "
             "https://doi.org/10.82555/nhfqy-hvz09",
    kind="sfy",
    targets=3,
)

if __name__ == "__main__":
    build(LIBRARY, __file__)
