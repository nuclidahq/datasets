"""
TENDL-2025 (A.J. Koning, D. Rochman et al., 2025): the neutron cross sections of all targets
in 1102 groups at 293.6 K, for NIS and for plots.

    uv run libraries/groupwise/tendl2025.py

It downloads 3.5 GB. The result is in build/groupwise/tendl2025/release/.
"""

from pipeline import Library, Source, build
from pipeline.groupwise import recipe

TEMPERATURE = 293.6  # K

LIBRARY = Library(
    id="tendl2025",
    label="TENDL-2025",
    version=1,  # of this data, not of the library: one higher for each new release
    source=Source(
        url="https://tendl.imperial.ac.uk/tendl_2025/tar_files/TENDL-n.tgz",
        name="TENDL-2025-n.tgz",
        sha256="e547527688506cbe09813364dcefa2aed11f474139bfa129d7cd4ca24fae21fa",
    ),
    licence="No licence text is given by the publisher",
    citation="A.J. Koning et al., Nuclear Data Sheets 155 (2019) 1, https://doi.org/10.1016/j.nds.2019.01.002",
    kind="groupwise",
    temperatures=[TEMPERATURE],
    # the recipe of NIS, the same for all the libraries
    recipe=recipe(TEMPERATURE),
    targets=2850,
)

if __name__ == "__main__":
    build(LIBRARY, __file__)
