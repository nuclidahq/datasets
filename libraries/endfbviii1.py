"""
ENDF/B-VIII.1 (CSEWG, 2024): the pointwise neutron cross sections of all targets at 293.6 K.

    uv run libraries/endfbviii1.py

It needs 2 GB of disk and some minutes. The result is in build/endfbviii1/release/.
"""

from rustjoy.operations import Broaden, Reconstruct

from pipeline import Library, Source, build

TEMPERATURE = 293.6  # K

LIBRARY = Library(
    id="endfbviii1",
    label="ENDF/B-VIII.1",
    version=1,  # one higher for each new release of this data
    source=Source(
        url="https://www.nndc.bnl.gov/endf-releases/releases/B-VIII.1/neutrons/neutrons-version.VIII.1.tar.gz",
        name="neutrons-version.VIII.1.tar.gz",
        sha256="decff90016bfb5c25c8d4c7fb8d81f94ff2f104853165f0fe6a21bf61c4164e4",
    ),
    licence="Published by the National Nuclear Data Center (NNDC) with a request to cite it. No licence text is given",
    citation="ENDF/B-VIII.1, CSEWG, 2024, https://doi.org/10.11578/endf/2571022",
    temperature=TEMPERATURE,
    # the cross sections from the resonance parameters (RECONR), then the temperature (BROADR). The tolerance is 0.1 %
    recipe=Reconstruct(tolerance=0.001) | Broaden(temperatures=[TEMPERATURE], tolerance=0.001),
    targets=558,
)

if __name__ == "__main__":
    build(LIBRARY)
