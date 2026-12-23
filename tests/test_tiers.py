import importlib.util
import sys
from pathlib import Path
import pytest

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture(scope="module")
def classifier():
    previous = sys.modules.pop("common", None)
    sys.path.insert(0, str(ROOT / "src/gate1b"))
    spec = importlib.util.spec_from_file_location(
        "gate1b_stratify", ROOT / "src/gate1b/stratify.py"
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    sys.path.pop(0)
    sys.modules.pop("common", None)
    if previous is not None:
        sys.modules["common"] = previous
    return module


def signal(row, label, value, consistent=True):
    row[label + "_log2FC"] = value
    row[label + "_consistency"] = (
        ("UP_ALL_PAIRS" if value > 0 else "DOWN_ALL_PAIRS")
        if consistent
        else "INCONSISTENT"
    )
    row[label + "_n_control"], row[label + "_n_wound"] = 2, 2


def test_amended_boundary_priority_and_unconfirmed_multicohort_cases(classifier):
    row = {}
    for label in ["human", "macaque", "mouse", "mechanical_macaque_D1"]:
        signal(row, label, 0.5)
    assert classifier.classify(row, 0.5)[0] == "Tier_1B"
    assert classifier.classify(row, 1)[0] == "Tier_4"
    row["human_log2FC"] = 0.49
    assert classifier.classify(row, 0.5)[0] == "Tier_1A"
    row.pop("mechanical_macaque_D1_log2FC")
    tier, reason, _ = classifier.classify(row, 0.5)
    assert tier == "Tier_4" and "MECHANICAL_UNCONFIRMED" in reason
    row = {}
    signal(row, "human", 1)
    signal(row, "mechanical_macaque_D1", 1)
    signal(row, "mouse", -1)
    assert classifier.classify(row, 0.5)[0] == "Tier_2B"
    signal(row, "mechanical_mouse", 1)
    assert (
        classifier.classify(row, 0.5)[0] == "Tier_2A"
    )  # same-sign mouse comparator blocks non-mouse claim
    row = {}
    signal(row, "mechanical_macaque_D1", 1)
    signal(row, "mechanical_macaque_D3", 1)
    assert classifier.classify(row, 0.5)[0] == "Tier_3"
    signal(row, "mechanical_mouse", 1)
    assert classifier.classify(row, 0.5)[0] == "Tier_4"


def test_n1_pool_is_descriptive_and_cannot_replace_replicated_core(classifier):
    row = {}
    for label in ["macaque", "mouse"]:
        signal(row, label, 1)
    row.update(
        mechanical_mouse_log2FC=1,
        mechanical_mouse_consistency="NOT_ESTIMABLE_N1",
        mechanical_mouse_n_control=1,
        mechanical_mouse_n_wound=1,
    )
    assert classifier.classify(row, 0.5)[0] == "Tier_1A"
    row.update(
        macaque_consistency="NOT_ESTIMABLE_N1", macaque_n_control=1, macaque_n_wound=1
    )
    assert classifier.classify(row, 0.5)[0] != "Tier_1A"


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()
