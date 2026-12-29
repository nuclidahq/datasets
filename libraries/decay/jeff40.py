"""
JEFF-4.0 (OECD NEA, 2025): the radioactive decay data of all nuclides: half-lives, modes and mean energies.

    uv run libraries/decay/jeff40.py

It takes less than a minute. The result is in build/decay/jeff40/release/. There is no processing: the values are those of the library.
"""

from pipeline import Library, Source, build

LIBRARY = Library(
    id="jeff40",
    label="JEFF-4.0",
    version=1,  # of this data, not of the library: one higher for each new release
    source=Source(
        url="https://data.oecd-nea.org/api/records/tw0c6-t1386/files/Radioactive_Decay_Data_JEFF-40.txt/content",
        name="Radioactive_Decay_Data_JEFF-40.txt",
        sha256="551f94f28c655aadf938a238103006698cbaa75c695e1b31b1c6c146d4f416e0",
    ),
    licence="CC BY 4.0, https://creativecommons.org/licenses/by/4.0/",
    citation="JEFF-4.0 Evaluated Data: radioactive decay data, Joint Evaluated Fission and Fusion Project, OECD NEA, 2025, "
             "https://doi.org/10.82555/tw0c6-t1386",
    kind="decay",
    targets=3852,
)

if __name__ == "__main__":
    build(LIBRARY, __file__)
