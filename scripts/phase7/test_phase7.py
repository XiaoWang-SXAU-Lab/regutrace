#!/usr/bin/env python3
"""Small unit tests for Phase 7 audit helpers and null-shuffle support."""
import collections
import sys
import tempfile
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "phase5"))
import t7_benchmark as t7
import null_shuffle


class Phase7Tests(unittest.TestCase):
    def test_independent_count_uses_closed_intervals_and_threshold(self):
        records = [(1, 10, 1e-5), (2, 9, 1e-5), (11, 20, 1e-5), (21, 30, 1e-2)]
        # (2,9) and (11,20) are non-overlapping; the last interval is over threshold.
        self.assertEqual(t7.independent_count(records, 1e-4), 2)
        self.assertEqual(t7.independent_count(records, 1e-2), 3)

    def test_qsummary(self):
        s = t7.qsummary([0.0, 1.0, 2.0, 3.0, 4.0])
        self.assertEqual(s["min"], 0.0)
        self.assertEqual(s["median"], 2.0)
        self.assertEqual(s["max"], 4.0)
        self.assertEqual(s["zero_count"], 1)

    def test_load_orthologs_with_explicit_candidate_blast_path(self):
        with tempfile.TemporaryDirectory() as td:
            base = Path(td)
            val = base / "val"
            other = base / "other"
            val.mkdir()
            other.mkdir()
            (val / "alias2gene.tsv").write_text(
                "P1\tG1\nP2\tG2\nP3\tG3\n", encoding="utf-8")
            # Accepted-table BLAST has only AT1; candidate-table BLAST has AT1 and AT2.
            (val / "ath_vs_darmor.tsv").write_text(
                "AT1\tP1\t80\t300\t90\t300\t1e-20\n", encoding="utf-8")
            blast = other / "atrm_candidates_vs_darmor.tsv"
            blast.write_text(
                "AT1\tP1\t80\t300\t90\t300\t1e-20\n"
                "AT2\tP2\t70\t300\t90\t300\t1e-10\n", encoding="utf-8")
            accepted = t7.load_orthologs(val, "ath_vs_darmor.tsv")
            candidates = t7.load_orthologs(val, str(blast))
            self.assertEqual(accepted["AT1"], {"G1"})
            self.assertNotIn("AT2", accepted)
            self.assertEqual(candidates["AT2"], {"G2"})

    def test_dinuc_shuffle_preserves_counts_for_short_and_truncated(self):
        seq = "AACA"
        for seed in range(10):
            import random
            out = null_shuffle.dinuc_shuffle(seq, random.Random(seed))
            self.assertEqual(len(out), len(seq))
            self.assertEqual(
                collections.Counter(seq[i:i+2] for i in range(len(seq)-1)),
                collections.Counter(out[i:i+2] for i in range(len(out)-1)),
            )

    def test_classify_case_reasons(self):
        orth = {"TF": {"g1"}, "TARGET": {"t1"}}
        th = {"M": (1e-4, 2, "decoy", 0.01)}
        row = {"tf_agi": "TF", "target_agi": "TARGET"}
        self.assertEqual(
            t7.classify_case(row, orth, {}, th, {}, set())[0],
            "no mapping/policy excluded")
        self.assertEqual(
            t7.classify_case(row, orth, {"g1": {"M"}}, th, {}, set())[0],
            "no raw site on target")
        raw = {("M", "t1"): [(1, 10, 1e-5)]}
        self.assertEqual(
            t7.classify_case(row, orth, {"g1": {"M"}}, th, raw, set())[0],
            "k only")
        raw2 = {("M", "t1"): [(1, 10, 1e-5), (11, 20, 1e-5)]}
        self.assertEqual(
            t7.classify_case(row, orth, {"g1": {"M"}}, th, raw2, set())[0],
            "pass")
        raw3 = {("M", "t1"): [(1, 10, 1e-3)]}
        self.assertEqual(
            t7.classify_case(row, orth, {"g1": {"M"}}, th, raw3, set())[0],
            "raw site but fails calibrated t")


if __name__ == "__main__":
    unittest.main()
