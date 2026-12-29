"""
JEFF-4.0 (OECD NEA, 2025): the fission yields for spontaneous fission.

    uv run libraries/sfy/jeff40.py

It takes less than a minute. The result is in build/sfy/jeff40/release/. There is no processing: the values are those of the library.
"""

from pipeline import Library, Source, build

LIBRARY = Library(
    id="jeff40",
    label="JEFF-4.0",
    version=1,  # of this data, not of the library: one higher for each new release
    source=Source(
        url="https://data.oecd-nea.org/api/records/tccek-e9s26/files/sf_Fission_Yields_JEFF-40.txt/content",
        name="sf_Fission_Yields_JEFF-40.txt",
        sha256="7c8898bac5ca68232d29b29aa491bee00212837a3af0923cfab8464901b0b90b",
    ),
    licence="CC BY 4.0, https://creativecommons.org/licenses/by/4.0/",
    citation="JEFF-4.0 Evaluated Data: spontaneous fission products yields, Joint Evaluated Fission and Fusion Project, OECD NEA, 2025, "
             "https://doi.org/10.82555/tccek-e9s26",
    kind="sfy",
    targets=3,
)

if __name__ == "__main__":
    build(LIBRARY, __file__)
