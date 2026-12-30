"""
ENDF/B-VII.1 (CSEWG, 2011): the pointwise neutron cross sections of all targets
at 0, 293.6, 600 and 900 K.

    uv run libraries/pointwise/endfbvii1.py

It needs 5 GB of disk and about 10 minutes. The result is in build/pointwise/endfbvii1/release/.
"""

from rustjoy.operations import Broaden, Keep, Reconstruct

from pipeline import Library, Source, build

TEMPERATURES = [0, 293.6, 600, 900]  # K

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
    temperatures=TEMPERATURES,
    # RECONR makes the cross sections from the resonance parameters: this is the data at 0 K, which Keep keeps. BROADR
    # broadens it to each of the other temperatures. The tolerance is 0.1 %
    recipe=Reconstruct(tolerance=0.001) | (Keep() & Broaden(temperatures=TEMPERATURES[1:], tolerance=0.001)),
    targets=423,
)

if __name__ == "__main__":
    build(LIBRARY, __file__)
