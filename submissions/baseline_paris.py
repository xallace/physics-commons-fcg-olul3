"""Baseline 1 for FCG-OLUL-3: Linear Paris (no load interaction), CA-calibrated."""
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _fcg_common import calibrate_paris_C, simulate_va


def predict_series(series_meta, ca_records, va_tests):
    C = calibrate_paris_C(series_meta, ca_records)
    return [
        math.log10(simulate_va(series_meta, C, t["a0_in"], t["ol_ratio"], t["ul_ratio"], model="paris"))
        for t in va_tests
    ]
