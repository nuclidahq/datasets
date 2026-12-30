"""
ENDF/B-VII.1 (CSEWG, 2011): the neutron cross sections of all targets
in 1102 groups at 293.6 K, for NIS and for plots.

    uv run libraries/groupwise/endfbvii1.py

It needs 5 GB of disk and about 10 minutes. The result is in build/groupwise/endfbvii1/release/.
"""

from pipeline import Library, Source, build
from pipeline.groupwise import recipe

TEMPERATURE = 293.6  # K

LIBRARY = Library(
    id="endfbvii1",
    label="ENDF/B-VII.1",
    version=1,  # of this data, not of the library: one higher for each new release
    source=Source(
        url="https://www.nndc.bnl.gov/endf-b7.1/zips/ENDF-B-VII.1-neutrons.zip",
        name="ENDF-B-VII.1-neutrons.zip",
        sha256="ed106bfddb537cf46ac944536baec3b03b08d92a8efd97ff4e782531a82f99f3",
    ),
    licence="Published by the National Nuclear Data Center (NNDC) with a request to cite it. No licence text is given",
    citation="M.B. Chadwick et al., Nuclear Data Sheets 112 (2011) 2887, https://doi.org/10.1016/j.nds.2011.11.002",
    kind="groupwise",
    temperatures=[TEMPERATURE],
    # the recipe of NIS, the same for all the libraries
    recipe=recipe(TEMPERATURE),
    targets=423,
)

if __name__ == "__main__":
    build(LIBRARY, __file__)
