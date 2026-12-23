from pathlib import Path
import sys
import math

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src/gate3"))
from overlap import overlap_stats


def test_membership_and_alignment_have_different_denominators():
    s = overlap_stats(
        range(8), [1, 2, 3, 4, 9], [1, 2, 3, 6, 9], {1: 1, 2: -1, 3: 1}, {1: 1, 2: 1}, 7
    )
    assert s["responsive_n"] == 4 and s["overlap_pct"] == 75
    assert s["sign_evaluable_n"] == 2 and s["sign_concordance_pct"] == 50


def test_empty_overlap_is_not_zero_alignment():
    s = overlap_stats(range(8), [1], [2], {2: 1}, {1: 1}, 7)
    assert s["overlap_pct"] == 0 and math.isnan(s["sign_concordance_pct"])
