import os
import sys
import unittest

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)
import check


class TestFCGOLUL3(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.dataset, cls.sha = check.load_dataset()

    def test_sha_and_counts(self):
        self.assertEqual(self.sha, check.EXPECTED_DATA_SHA256)
        n_ca = sum(len(s["ca_calibration"]) for s in self.dataset["series"].values())
        n_ol = sum(sum(1 for t in s["va_tests"] if t["kind"] == "OL") for s in self.dataset["series"].values())
        n_ul = sum(sum(1 for t in s["va_tests"] if t["kind"] == "OLUL") for s in self.dataset["series"].values())
        self.assertEqual((n_ca, n_ol, n_ul), (9, 36, 25))

    def test_selftest(self):
        check._selftest(self.dataset, self.sha)

    def test_pinned_mod_willenborg_baseline(self):
        mod = check.load_solver(os.path.join(REPO, "submissions", "baseline_mod_willenborg.py"))
        res = check.evaluate_solver(mod.predict_series, self.dataset, self.sha)
        self.assertTrue(res["all_gates_pass"])
        self.assertAlmostEqual(res["metrics"]["ALL"]["rmse"], 0.5649, places=3)
        self.assertFalse(res["milestones_met"]["A_first_contribution"])

    def test_pinned_willenborg_baseline(self):
        mod = check.load_solver(os.path.join(REPO, "submissions", "baseline_willenborg.py"))
        res = check.evaluate_solver(mod.predict_series, self.dataset, self.sha)
        self.assertTrue(res["all_gates_pass"])
        self.assertAlmostEqual(res["metrics"]["ALL"]["rmse"], 0.5733, places=3)

    def test_pinned_paris_baseline(self):
        mod = check.load_solver(os.path.join(REPO, "submissions", "baseline_paris.py"))
        res = check.evaluate_solver(mod.predict_series, self.dataset, self.sha)
        self.assertTrue(res["all_gates_pass"])
        self.assertAlmostEqual(res["metrics"]["ALL"]["rmse"], 1.1425, places=3)


if __name__ == "__main__":
    unittest.main()
