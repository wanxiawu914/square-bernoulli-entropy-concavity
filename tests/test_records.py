"""Exercise the merge checker against the saved certificates and altered copies."""

import re
import unittest
from pathlib import Path
from unittest.mock import patch

import verify


class RecordTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.log = verify.saved_records()

    def reject_change(self, key, pattern, replacement):
        original = self.log[key]
        changed, count = re.subn(pattern, replacement, original, flags=re.MULTILINE)
        self.assertEqual(count, 1, key)
        self.assertNotEqual(changed, original)
        with self.assertRaises(ValueError):
            verify.evaluate({**self.log, key: changed})

    def test_complete_certificate(self):
        summary = verify.evaluate(self.log)
        self.assertIn("583/19200", summary)
        self.assertIn("3/100", summary)

    def test_missing_job_or_duplicate_result(self):
        partial = self.log.copy()
        del partial["algebra"]
        with self.assertRaises(ValueError):
            verify.evaluate(partial)
        self.reject_change("bounds", r"^PASS analytic budgets$", r"\g<0>\n\g<0>")

    def test_gaps_in_coverage(self):
        for key, row in (
            ("finite", r"^n= *171 cells=.*$"),
            ("band", r"^r bin 3 /8, .*$"),
            ("saddle", r"^1/2 3/4 .*$"),
            ("conditional", r"^PASS n 401 grid .*$"),
        ):
            with self.subTest(key=key):
                self.reject_change(key, row, "")

    def test_strict_margins(self):
        # The finite verifier subtracts 0.001 and divides by four.
        # (281/5000 - 0.001)/4 is exactly 0.0138.
        for key, pattern, bound in (
            ("finite", r"Fraction\(\d+, \d+\)", "Fraction(281, 5000)"),
            ("sparse", r"(?<=in billionths: )\d+", "10000000"),
            ("low", r"(?<=lower bound on F )\d+", "17650000"),
            ("band", r"(?<=lower millionths )\d+", "70560"),
        ):
            with self.subTest(key=key):
                self.reject_change(key, pattern, bound)

    def test_disagreement_between_density_checks(self):
        self.reject_change(
            "discs", r"^(PASS interpolation / total upper in 1e-12: \d+ )\d+$", r"\g<1>260292"
        )

    def test_recompute_margins_despite_passing_summaries(self):
        self.reject_change("saddle", r"^(1/2 3/4 +)\d+", r"\g<1>60000")
        self.reject_change("band", r"^(r bin 0 /8, raw floor in millionths )\d+", r"\g<1>4000")
        self.reject_change("integer_points", r"^(1 1/2 F in units 1e-12: )\d+", r"\g<1>0")

    def test_changed_source_or_record_fails_manifest(self):
        # Simulate a file edit in memory, leaving the repository untouched.
        read = Path.read_text
        for target in (verify.ROOT / "certificate" / "saddle.py", verify.RECORDS / "low.txt"):
            def edited(path, *args, target=target, **kwargs):
                return read(path, *args, **kwargs) + ("\n" if path == target else "")

            with self.subTest(file=target.name), patch.object(Path, "read_text", edited):
                with self.assertRaises(ValueError):
                    verify.saved_records()
