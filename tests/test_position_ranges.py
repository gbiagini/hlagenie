"""Tests for the amino-acid position-ranges feature.

This is a Python port of ``hla_aa_position_ranges.R``, which uses the HLAtools R
package to report, per classical locus, the IMGT protein-alignment position
range (min/max) and column count.

The ``HLATOOLS_3610`` reference values below were produced by running that R
script against HLAtools 1.6.3 / IMGT-HLA 3.61.0. To regenerate them::

    conda create -n hlatools -c conda-forge r-base r-dplyr r-stringr r-tibble \\
        r-rvest r-desctools r-fmsb r-xfun
    conda run -n hlatools Rscript -e \\
        'install.packages("HLAtools", repos="https://cloud.r-project.org", dependencies=FALSE)'
    conda run -n hlatools Rscript hla_aa_position_ranges.R

Parity notes:
  * ``min_position``/``max_position`` are derived from the reference sequence and
    are version-independent, so they must match HLAtools for every locus.
  * ``num_positions`` counts alignment columns and grows with the allele set
    (version-dependent). hlagenie also uses its own ``DRB1`` and ``DRB345``
    alignments, whereas HLAtools aligns all DRB genes against one combined
    template, so the four DRB loci report narrower native widths here.
"""

import sqlite3

import pytest

from hlagenie import data_repository as dr
from hlagenie.genie import PositionRange

pytestmark = pytest.mark.network

# Output of hla_aa_position_ranges.R with HLAtools 1.6.3 (IMGT/HLA 3.61.0).
HLATOOLS_3610 = {
    "A": (-24, 341, 398),
    "B": (-24, 338, 405),
    "C": (-24, 342, 446),
    "DRA": (-25, 229, 254),
    "DPA1": (-31, 229, 288),
    "DPB1": (-29, 229, 273),
    "DQA1": (-23, 232, 256),
    "DQB1": (-32, 229, 276),
    "DRB1": (-29, 237, 291),
    "DRB3": (-29, 237, 291),
    "DRB4": (-29, 237, 291),
    "DRB5": (-29, 237, 291),
}

# hlagenie's native num_positions for the DRB loci at 3610 (separate DRB1/DRB345
# alignments rather than HLAtools' combined DRB template).
HLAGENIE_NATIVE_DRB_3610 = {"DRB1": 288, "DRB3": 269, "DRB4": 269, "DRB5": 269}


@pytest.fixture(scope="module")
def ranges_3610():
    """Position ranges generated at HLAtools' IMGT version (3.61.0).

    Uses an in-memory database and generates just the position ranges (no full
    build) so it can be compared directly against the R output.
    """
    conn = sqlite3.connect(":memory:")
    try:
        yield dr.generate_position_ranges(conn, "3610")
    finally:
        conn.close()


class TestPositionRangesShape:
    def test_named_tuple_per_locus(self, genie):
        ranges = genie.positionRanges()
        # every locus hlagenie knows about is covered
        assert set(ranges) == set(genie.ards)
        a = genie.positionRange("A")
        assert isinstance(a, PositionRange)
        assert a.min_position < 0 < a.max_position <= a.num_positions


class TestMinMaxMatchHLAtools:
    """min/max are reference-derived and version-independent -> assert at the
    suite's pinned version against the HLAtools table."""

    def test_min_max_all_loci(self, genie):
        ranges = genie.positionRanges()
        for locus, (mn, mx, _num) in HLATOOLS_3610.items():
            r = ranges[locus]
            assert (r.min_position, r.max_position) == (mn, mx), locus


class TestHLAtoolsParityAt3610:
    """Full parity against HLAtools' own IMGT version (3.61.0)."""

    def test_non_drb_loci_match_exactly(self, ranges_3610):
        for locus, expected in HLATOOLS_3610.items():
            if locus in HLAGENIE_NATIVE_DRB_3610:
                continue
            assert ranges_3610[locus] == expected, locus

    def test_drb_min_max_match_num_is_native(self, ranges_3610):
        for locus, native_num in HLAGENIE_NATIVE_DRB_3610.items():
            mn, mx, num = ranges_3610[locus]
            hla_mn, hla_mx, hla_num = HLATOOLS_3610[locus]
            # min/max match HLAtools
            assert (mn, mx) == (hla_mn, hla_mx), locus
            # num is hlagenie's native (narrower) width
            assert num == native_num, locus
            assert num < hla_num, locus
