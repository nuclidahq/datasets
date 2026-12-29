"""
ENDF/B-VIII.1 (CSEWG, 2024): the neutron cross sections of all targets
in 1102 groups at 293.6 K, for NIS and for plots.

    uv run libraries/groupwise/endfbviii1.py

It needs 5 GB of disk and about 10 minutes. The result is in build/groupwise/endfbviii1/release/.
"""

from pipeline import Library, Source, build
from pipeline.groupwise import recipe

TEMPERATURE = 293.6  # K

LIBRARY = Library(
    id="endfbviii1",
    label="ENDF/B-VIII.1",
    version=3,  # of this data, not of the library: one higher for each new release
    source=Source(
        url="https://www.nndc.bnl.gov/endf-releases/releases/B-VIII.1/neutrons/neutrons-version.VIII.1.tar.gz",
        name="neutrons-version.VIII.1.tar.gz",
        sha256="decff90016bfb5c25c8d4c7fb8d81f94ff2f104853165f0fe6a21bf61c4164e4",
    ),
    licence="Published by the National Nuclear Data Center (NNDC) with a request to cite it. No licence text is given",
    citation="ENDF/B-VIII.1, CSEWG, 2024, https://doi.org/10.11578/endf/2571022",
    kind="groupwise",
    temperatures=[TEMPERATURE],
    # the recipe of NIS, the same for all the libraries
    recipe=recipe(TEMPERATURE),
    targets=558,
)

if __name__ == "__main__":
    build(LIBRARY, __file__)
