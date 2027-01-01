"""Run with PYTHONPATH=animations python3 -m unittest discover -s animations/tests."""
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from p9_manim import acts, ledger


class ComparisonTests(unittest.TestCase):
    def entry(self, **result):
        return {"result": {"reproduced": 0.4, "published": 0.5, **result}}

    def test_exported_bounds_override_both_tolerances(self):
        for kind in ("upper_limit", "lower_limit", "range", "interval"):
            for within in (True, False):
                e = self.entry(tolerance=100, tolerance_absolute=100,
                               comparison={"kind": kind, "within": within, "note": "bound"})
                self.assertEqual(ledger.agreement(e), (None, within))
                self.assertEqual(acts.status(e), acts.WITHIN if within else acts.OUTSIDE)

    def test_card_heading_follows_the_verdict(self):
        self.assertEqual(ledger.value_heading(self.entry(reproduced=0.5)), "reproduced here")
        self.assertEqual(ledger.value_heading(self.entry()), "recomputed here")
        self.assertEqual(ledger.value_heading(self.entry(published=None)), "computed here")
        # A context-only comparison never claims a reproduction, even when the
        # two numbers happen to be equal.
        context = self.entry(reproduced=0.5, comparison={
            "kind": "context_only", "within": None, "note": "calibrated"})
        self.assertEqual(ledger.value_heading(context), "computed here")
        for within, heading in ((True, "reproduced here"), (False, "recomputed here")):
            bound = self.entry(comparison={"kind": "upper_limit", "within": within, "note": "b"})
            self.assertEqual(ledger.value_heading(bound), heading)

    def test_context_is_neutral_even_when_scalar_values_match(self):
        e = self.entry(reproduced=0.5, comparison={
            "kind": "context_only", "within": None, "note": "different run lengths"})
        self.assertIsNone(ledger.agreement(e))
        self.assertEqual(acts.status(e), acts.UNCOMPARED)
        counts = acts.tally([e, self.entry(reproduced=0.5), self.entry()])
        self.assertEqual(counts, {acts.WITHIN: 1, acts.OUTSIDE: 1, acts.UNCOMPARED: 1})

    def test_absolute_precedence_and_zero_reference(self):
        self.assertEqual(ledger.agreement(self.entry(tolerance=1, tolerance_absolute=0.01)),
                         (0.8, False))
        self.assertEqual(ledger.agreement(self.entry(reproduced=0.001, published=0,
                                                    tolerance_absolute=0.002)), (None, True))
        self.assertIsNone(ledger.agreement(self.entry(published=0)))
        self.assertIsNone(ledger.agreement(self.entry(published=None)))

    def test_relative_default_and_explicit_override(self):
        self.assertTrue(ledger.agreement(self.entry(reproduced=0.52))[1])
        self.assertFalse(ledger.agreement(self.entry(reproduced=0.53))[1])
        self.assertTrue(ledger.agreement(self.entry(reproduced=0.53, tolerance=0.1))[1])

    def test_sigma_compares_absolutely_by_default(self):
        self.assertTrue(ledger.agreement(self.entry(reproduced=3.9, published=3.8, fmt="sigma"))[1])
        self.assertFalse(ledger.agreement(self.entry(reproduced=2.5, published=2.9, fmt="sigma"))[1])
        self.assertTrue(ledger.agreement(self.entry(reproduced=2.5, published=2.9, fmt="sigma",
                                                    tolerance=0.2))[1])

    def test_high_percentages_compare_on_the_complement(self):
        self.assertFalse(ledger.agreement(self.entry(reproduced=0.987, published=0.996, fmt="pct1"))[1])
        self.assertTrue(ledger.agreement(self.entry(reproduced=0.9961, published=0.996, fmt="pct1"))[1])
        self.assertFalse(ledger.agreement(self.entry(reproduced=0.004, published=0.05, fmt="pct1"))[1])

    def test_comparison_reference_resolves_from_export(self):
        comparison = {"kind": "upper_limit", "within": True, "note": "below upper limit"}
        with tempfile.TemporaryDirectory() as directory:
            Path(directory, "test.yaml").write_text(
                "crate: test\ndate: 2026-01\nresult:\n  key: chance\n"
                "  published: 0.05\n  comparison: '@comparison'\n")
            with patch.object(ledger, "_LEDGER_DIR", directory), \
                 patch.object(ledger, "_CACHE", {}), \
                 patch.object(ledger.dataio, "paper", return_value={
                     "chance": 0.004, "comparison": comparison}):
                e = ledger.entries()[0]
                self.assertEqual(e["result"]["comparison"], comparison)
                self.assertEqual(ledger.agreement(e), (None, True))


if __name__ == "__main__":
    unittest.main()
