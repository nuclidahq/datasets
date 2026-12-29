"""
JEFF-4.0 (OECD NEA, 2025): the fission yields for fission by neutrons.

    uv run libraries/nfy/jeff40.py

It takes less than a minute. The result is in build/nfy/jeff40/release/. There is no processing: the values are those of the library.
"""

from pipeline import Library, Source, build

LIBRARY = Library(
    id="jeff40",
    label="JEFF-4.0",
    version=1,  # of this data, not of the library: one higher for each new release
    source=Source(
        url="https://data.oecd-nea.org/api/records/trtwt-k2828/files/nf_Fission_Yields_JEFF-40.txt/content",
        name="nf_Fission_Yields_JEFF-40.txt",
        sha256="bf0687d2e480ff67267dbaa9c988599306af8cfdb4ca9e3fa878fb2d55fd3aa8",
    ),
    licence="CC BY 4.0, https://creativecommons.org/licenses/by/4.0/",
    citation="JEFF-4.0 Evaluated Data: neutron induced fission products yields, Joint Evaluated Fission and Fusion Project, OECD NEA, 2025, "
             "https://doi.org/10.82555/trtwt-k2828",
    kind="nfy",
    targets=19,
)

if __name__ == "__main__":
    build(LIBRARY, __file__)
