"""The PDF with the plots."""

import shutil

import numpy as np
import pytest

pytest.importorskip("matplotlib")  # in the group "report"

from pipeline import report  # noqa: E402
from pipeline.pointwise import LEVELS, REACTIONS  # noqa: E402

E = np.geomspace(1e-5, 2e7, 100)
HIGH = np.linspace(1e6, 2e7, 50)


def curves(peak, more=()):
    return {2: (E, np.full(100, 3.0)), 102: (E, peak / np.sqrt(E)), 51: (HIGH, np.full(50, 0.1)),
            **{mt: (HIGH, np.linspace(0, 1, 50)) for mt in more}}


def test_each_reaction_has_a_name():
    assert REACTIONS - LEVELS - report.NAMES.keys() == {26, 31, 110}  # ENDF-6 has no reactions with these numbers


def test_one_plot_for_temperatures_that_look_the_same():
    found = report.plots({0: curves(1.0, [16]), 293.6: curves(1.001, [16]), 600: curves(2.0, [16])})
    assert [(plot.title, plot.axis, list(plot.curves)) for plot in found] == [
        ("Reactions at all energies, 0, 293.6 K", "log", [2, 102]),
        ("Reactions at all energies, 600 K", "log", [2, 102]),
        ("Threshold reactions, 0, 293.6, 600 K", "linear", [16]),
        ("Levels of (n,n'), 0, 293.6, 600 K", "linear", [51])]
    # the plots of all the temperatures have the same limits
    assert (found[0].top, found[0].bottom) == (found[1].top, found[1].bottom)
    assert found[1].top == pytest.approx(2 / np.sqrt(1e-5))


def test_each_reaction_is_in_a_plot():
    more = [16, 17, 22, 28, 103, 104, 105, 106, 107, 111]
    found = report.plots({0: curves(1.0, more), 600: curves(9.0, more)})
    assert all(len(plot.curves) <= report.CURVES for plot in found)
    for t in ("0", "600"):
        shown = [mt for plot in found if f" {t}" in plot.title for mt in plot.curves]
        assert sorted(shown) == sorted([2, 51, 102, *more])


def test_text_for_latex():
    assert report.tex("50 % of A_1 & B") == r"50 \% of A\_1 \& B"


@pytest.mark.skipif(not shutil.which("pdflatex"), reason="LaTeX is not installed")
def test_the_document(built, tmp_path):
    release = tmp_path / "release"
    shutil.copytree(built[0] / "release", release)
    before = (release / "SHA256SUMS").read_text().splitlines()
    output = report.make(release)
    assert output.name == "test1-pointwise-v3-plots.pdf"
    data = output.read_bytes()
    assert data.startswith(b"%PDF") and data.rstrip().endswith(b"%%EOF")
    assert [line for line in (release / "SHA256SUMS").read_text().splitlines() if line not in before] == [
        f"{report.sha256(output)}  {output.name}"]
