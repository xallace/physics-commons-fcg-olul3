import os
import sys
import tempfile
import unittest

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, REPO)
import check


class TestFCGOLUL3(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.dataset, cls.sha = check.load_dataset()

    def test_sha_and_counts(self):
        self.assertEqual(self.dataset["schema_version"], "fcg-olul-v2")
        self.assertEqual(self.sha, check.EXPECTED_DATA_SHA256)
        n_ca = sum(len(s["ca_calibration"]) for s in self.dataset["series"].values())
        n_ol = sum(sum(1 for t in s["va_tests"] if t["kind"] == "OL") for s in self.dataset["series"].values())
        n_ul = sum(sum(1 for t in s["va_tests"] if t["kind"] == "OLUL") for s in self.dataset["series"].values())
        self.assertEqual((n_ca, n_ol, n_ul), (9, 36, 25))
        for sname, sdata in self.dataset["series"].items():
            self.assertIn("parameter_provenance", sdata, sname)
            for key in ("YS_ksi", "UTS_ksi", "Kc_ksi_sqrt_in", "m_paris", "dK_th_ksi_sqrt_in"):
                self.assertIn(key, sdata["parameter_provenance"], f"{sname}:{key}")

    def test_crlf_normalized_sha256(self):
        with tempfile.TemporaryDirectory() as td:
            p_lf = os.path.join(td, "a.txt")
            p_crlf = os.path.join(td, "b.txt")
            with open(p_lf, "wb") as fp:
                fp.write(b"line1\nline2\n")
            with open(p_crlf, "wb") as fp:
                fp.write(b"line1\r\nline2\r\n")
            self.assertEqual(check.sha256_file(p_lf), check.sha256_file(p_crlf))

    def test_selftest(self):
        check._selftest(self.dataset, self.sha)

    def test_pinned_wheeler_baseline(self):
        path = os.path.join(REPO, "submissions", "baseline_wheeler.py")
        mod = check.load_solver(path)
        res = check.evaluate_solver(mod.predict_series, self.dataset, self.sha, solver_sha256=check.sha256_file(path))
        self.assertTrue(res["all_gates_pass"])
        self.assertEqual(res["evaluation_mode"], "retrospective_public_nasa_tables")
        self.assertIsNotNone(res["solver_sha256"])
        self.assertAlmostEqual(res["metrics"]["ALL"]["rmse"], 0.5793, places=3)
        self.assertFalse(res["milestones_met"]["A_first_contribution"])

    def test_pinned_mod_willenborg_baseline(self):
        path = os.path.join(REPO, "submissions", "baseline_mod_willenborg.py")
        mod = check.load_solver(path)
        res = check.evaluate_solver(mod.predict_series, self.dataset, self.sha, solver_sha256=check.sha256_file(path))
        self.assertTrue(res["all_gates_pass"])
        self.assertAlmostEqual(res["metrics"]["ALL"]["rmse"], 0.5858, places=3)
        self.assertFalse(res["milestones_met"]["A_first_contribution"])

    def test_pinned_willenborg_baseline(self):
        path = os.path.join(REPO, "submissions", "baseline_willenborg.py")
        mod = check.load_solver(path)
        res = check.evaluate_solver(mod.predict_series, self.dataset, self.sha, solver_sha256=check.sha256_file(path))
        self.assertTrue(res["all_gates_pass"])
        self.assertAlmostEqual(res["metrics"]["ALL"]["rmse"], 0.6207, places=3)

    def test_pinned_paris_baseline(self):
        path = os.path.join(REPO, "submissions", "baseline_paris.py")
        mod = check.load_solver(path)
        res = check.evaluate_solver(mod.predict_series, self.dataset, self.sha, solver_sha256=check.sha256_file(path))
        self.assertTrue(res["all_gates_pass"])
        self.assertAlmostEqual(res["metrics"]["ALL"]["rmse"], 1.1463, places=3)


if __name__ == "__main__":
    unittest.main()
