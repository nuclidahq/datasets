"""
TENDL-2025 (A.J. Koning, D. Rochman et al., 2025): the pointwise neutron cross sections of all targets
at 0, 293.6, 600 and 900 K.

    uv run libraries/pointwise/tendl2025.py

It downloads 3.5 GB. The result is in build/pointwise/tendl2025/release/.
"""

from rustjoy.operations import Broaden, Keep, Reconstruct

from pipeline import Library, Source, build

TEMPERATURES = [0, 293.6, 600, 900]  # K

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
    temperatures=TEMPERATURES,
    # RECONR makes the cross sections from the resonance parameters: this is the data at 0 K, which Keep keeps. BROADR
    # broadens it to each of the other temperatures. The tolerance is 0.1 %
    recipe=Reconstruct(tolerance=0.001) | (Keep() & Broaden(temperatures=TEMPERATURES[1:], tolerance=0.001)),
    targets=2850,
)

if __name__ == "__main__":
    build(LIBRARY, __file__)
