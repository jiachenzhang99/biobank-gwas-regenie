import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parents[1] / "scripts"))
from build_cohort import prune_related  # noqa: E402


def test_control_related_to_case_is_removed():
    assert prune_related({"a"}, {"b", "c"}, [("a", "b")]) == {"a", "c"}


def test_hub_control_is_removed_before_its_relatives():
    assert prune_related(set(), {"a", "b", "c"}, [("a", "b"), ("b", "c")]) == {"a", "c"}


def test_person_is_restored_when_no_relative_remains():
    # c is dropped for being related to case b, but b is then dropped in favour of a and d.
    kept = prune_related({"a", "b", "d"}, {"c"}, [("a", "b"), ("b", "d"), ("b", "c")])
    assert kept == {"a", "c", "d"}


def test_pairs_outside_the_cohort_are_ignored():
    assert prune_related({"a"}, {"b"}, [("a", "z"), ("y", "b")]) == {"a", "b"}
