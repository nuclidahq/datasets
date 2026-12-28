"""
ENDF/B-VIII.1 (CSEWG, 2024): the pointwise neutron cross sections of all targets
at 0, 293.6, 600 and 900 K.

    uv run libraries/pointwise/endfbviii1.py

It needs 5 GB of disk and about 10 minutes. The result is in build/pointwise/endfbviii1/release/.
"""

from rustjoy.operations import Broaden, Keep, Reconstruct

from pipeline import Library, Source, build

TEMPERATURES = [0, 293.6, 600, 900]  # K

LIBRARY = Library(
    id="endfbviii1",
    label="ENDF/B-VIII.1",
    version=2,  # of this data, not of the library: one higher for each new release
    source=Source(
        url="https://www.nndc.bnl.gov/endf-releases/releases/B-VIII.1/neutrons/neutrons-version.VIII.1.tar.gz",
        name="neutrons-version.VIII.1.tar.gz",
        sha256="decff90016bfb5c25c8d4c7fb8d81f94ff2f104853165f0fe6a21bf61c4164e4",
    ),
    licence="Published by the National Nuclear Data Center (NNDC) with a request to cite it. No licence text is given",
    citation="ENDF/B-VIII.1, CSEWG, 2024, https://doi.org/10.11578/endf/2571022",
    temperatures=TEMPERATURES,
    # RECONR makes the cross sections from the resonance parameters: this is the data at 0 K, which Keep keeps. BROADR
    # broadens it to each of the other temperatures. The tolerance is 0.1 %
    recipe=Reconstruct(tolerance=0.001) | (Keep() & Broaden(temperatures=TEMPERATURES[1:], tolerance=0.001)),
    targets=558,
)

if __name__ == "__main__":
    build(LIBRARY, __file__)
