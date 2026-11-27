import unittest

from replay_testability_fallback import choose_motif


def coordinate_row(motif, coverage, start=1, mode="full_architecture"):
    return {
        "motif_id": motif,
        "mapping_status": "dbd_exploratory",
        "domain_mode": mode,
        "domain_count": "1",
        "family": "MYB",
        "_qs": start,
        "_qe": start + 20,
        "_rank": (float(mode == "full_architecture"), coverage, 90.0, 100.0),
    }


class TestabilityFallbackTests(unittest.TestCase):
    def setUp(self):
        self.selection = ("original", "exploratory", "coordinate_rerun")
        self.rows = [
            coordinate_row("original", 1),
            coordinate_row("unavailable", 0.99),
            coordinate_row("other_domain", 0.98, start=100),
            coordinate_row("other_architecture", 0.97, mode="single_domain"),
            coordinate_row("replacement", 0.9),
            coordinate_row("lower_rank", 0.8),
        ]
        self.testability = {
            "original": "threshold_unattainable",
            "other_domain": "attainable",
            "other_architecture": "attainable",
            "replacement": "attainable",
            "lower_rank": "attainable",
        }

    def test_selects_highest_ranked_attainable_motif_from_original_group(self):
        self.assertEqual(choose_motif(self.selection, self.rows, {}, self.testability),
                         ("replacement", "selected_alternative"))

    def test_leaves_motif_with_no_hits_or_missing_testability_unchanged(self):
        for status in ("attainable", "not_scanned"):
            with self.subTest(status=status):
                self.assertEqual(choose_motif(self.selection, self.rows, {}, {"original": status}),
                                 ("original", "unchanged"))
        self.assertEqual(choose_motif(self.selection, self.rows, {}, {}),
                         ("original", "unchanged"))

    def test_leaves_fixed_and_base_map_selections_unchanged(self):
        for role, source in (("fixed", "coordinate_rerun"), ("exploratory", "base_map")):
            with self.subTest(role=role, source=source):
                self.assertEqual(choose_motif(("original", role, source), self.rows, {}, self.testability),
                                 ("original", "no_coordinate_selection"))

    def test_requires_unambiguous_group_and_frozen_top_rank(self):
        rows_with_duplicate = self.rows + [coordinate_row("original", 1, start=100)]
        self.assertEqual(choose_motif(self.selection, rows_with_duplicate, {}, self.testability),
                         ("original", "coordinate_group_unresolved"))
        different_top = self.rows + [coordinate_row("higher_rank", 1.1)]
        self.assertEqual(choose_motif(self.selection, different_top, {}, self.testability),
                         ("original", "frozen_ranking_unreproduced"))

    def test_leaves_unattainable_motif_without_replacement_in_group(self):
        testability = {"original": "threshold_unattainable", "other_domain": "attainable"}
        self.assertEqual(choose_motif(self.selection, self.rows, {}, testability),
                         ("original", "no_attainable_alternative"))


if __name__ == "__main__":
    unittest.main()
