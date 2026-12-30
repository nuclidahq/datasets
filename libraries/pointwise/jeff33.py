"""
JEFF-3.3 (OECD NEA, 2017): the pointwise neutron cross sections of all targets
at 0, 293.6, 600 and 900 K.

    uv run libraries/pointwise/jeff33.py

It needs 5 GB of disk and about 10 minutes. The result is in build/pointwise/jeff33/release/.
"""

from rustjoy.operations import Broaden, Keep, Reconstruct

from pipeline import Library, Source, build

TEMPERATURES = [0, 293.6, 600, 900]  # K

LIBRARY = Library(
    id="jeff33",
    label="JEFF-3.3",
    version=1,  # of this data, not of the library: one higher for each new release
    source=Source(
        url="https://data.oecd-nea.org/api/records/bh7jn-rm903/files/JEFF33-n.tgz/content",
        name="JEFF33-n.tgz",
        sha256="7294ea5679bb99417344ce2eaa724463ec67bc085a99bcfb5a0901fe99d9d194",
    ),
    licence="CC BY 4.0, https://creativecommons.org/licenses/by/4.0/",
    citation="JEFF-3.3 Evaluated Data: neutron data, Joint Evaluated Fission and Fusion Project, OECD NEA, 2017, "
             "https://doi.org/10.82555/bh7jn-rm903",
    temperatures=TEMPERATURES,
    # RECONR makes the cross sections from the resonance parameters: this is the data at 0 K, which Keep keeps. BROADR
    # broadens it to each of the other temperatures. The tolerance is 0.1 %
    recipe=Reconstruct(tolerance=0.001) | (Keep() & Broaden(temperatures=TEMPERATURES[1:], tolerance=0.001)),
    targets=562,
)

if __name__ == "__main__":
    build(LIBRARY, __file__)
