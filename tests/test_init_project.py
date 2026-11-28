import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "workflow" / "scripts"))

from init_project import counts_problem, format_ranges, parse_picks  # noqa: E402


class ParsePicksTests(unittest.TestCase):
    def test_numbers_and_ranges(self):
        self.assertEqual(parse_picks("1-3,7", 8), [0, 1, 2, 6])
        self.assertEqual(parse_picks("2 1, 2", 3), [1, 0])

    def test_rejects_out_of_range_reversed_or_text(self):
        for answer in ["", "9", "0", "3-1", "1-", "a", "1-x"]:
            self.assertIsNone(parse_picks(answer, 8), answer)


class FormatRangesTests(unittest.TestCase):
    def test_compacts_consecutive_runs(self):
        self.assertEqual(format_ranges([3, 4, 5, 8]), "4-6,9")
        self.assertEqual(format_ranges([0]), "1")

    def test_round_trips_with_parse_picks(self):
        indices = [0, 1, 2, 5, 7, 8]
        self.assertEqual(parse_picks(format_ranges(indices), 9), indices)


class CountsProblemTests(unittest.TestCase):
    def test_accepts_nfcore_header(self):
        self.assertIsNone(counts_problem(["gene_id", "gene_name", "S1", "S2"]))

    def test_rejects_bad_headers(self):
        self.assertIn("gene_id", counts_problem(["id", "name", "S1"]))
        self.assertIn("no sample", counts_problem(["gene_id", "gene_name"]))
        self.assertIn("duplicate", counts_problem(["gene_id", "gene_name", "S1", "S1"]))
        self.assertIn("must match", counts_problem(["gene_id", "gene_name", "S 1"]))


if __name__ == "__main__":
    unittest.main()
