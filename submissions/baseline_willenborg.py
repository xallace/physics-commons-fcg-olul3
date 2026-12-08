"""Baseline 3 for FCG-OLUL-3: Generalized Willenborg (S_so = 2.5), CA-calibrated."""
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _fcg_common import calibrate_paris_C, simulate_va


def predict_series(series_meta, ca_records, va_tests):
    C = calibrate_paris_C(series_meta, ca_records)
    return [
        math.log10(simulate_va(series_meta, C, t["a0_in"], t["ol_ratio"], t["ul_ratio"], model="willenborg", param=2.5, gamma_ul=0.0))
        for t in va_tests
    ]
