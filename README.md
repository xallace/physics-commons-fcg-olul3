# FCG-OLUL-3: Variable-Amplitude Fatigue Crack Growth Under Periodic Overloads and Compressive Underloads Without Spectrum Refitting

Deterministic open-data benchmark and pure-stdlib verifier (`check.py`) for variable-amplitude fatigue crack propagation across two aerospace sheet alloys (**Al 2024-T3** and **Ti-62222-STA** at RT and 350 °F), calibrated strictly from constant-amplitude (CA) data only.

## Dataset (100% U.S. Government Public Domain)

All 70 experimental M(T) specimens (`9` CA calibration + `36` periodic overload + `25` periodic overload/underload = `61` held-out VA tests) are transcribed directly from:
- **Dawicke (1997)**, `NASA-CR-201668` (NTRS [`19970015461`](https://ntrs.nasa.gov/citations/19970015461)) — Al 2024-T3 RT (`6` CA, `18` OL, `17` OL+UL).
- **Phillips (1999)**, `NASA/TM-1999-208995` (NTRS [`19990025560`](https://ntrs.nasa.gov/citations/19990025560)) — Ti-62222-STA RT (`2` CA, `12` OL, `4` OL+UL) & 350 °F (`1` CA, `6` OL, `4` OL+UL).

See [`LICENSE-DATA.md`](LICENSE-DATA.md) for full provenance and SHA-256 integrity details.

## Quick Start (Pure Python 3.10+ Stdlib — Zero Dependencies)

```bash
python check.py --selftest
python check.py submissions/baseline_paris.py
python check.py submissions/baseline_wheeler.py
python check.py submissions/baseline_willenborg.py
python check.py submissions/baseline_mod_willenborg.py
python -m unittest discover -s tests
```

## Pinned Reference Baselines (CA-Only Calibration, `n = 61` Held-Out VA Tests)

| Baseline | ALL RMSE ($\log_{10}$) | Factor-2 / Factor-3 | OL RMSE ($n=36$) | OL+UL RMSE ($n=25$) | OL+UL Bias | Al 2024-T3 | Ti RT | Ti 350 °F | Gates |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| Linear Paris (no interaction) | 1.1425 | 26.2 % / 32.8 % | 1.2164 | 1.0267 | -0.7687 | 0.9055 | 1.3052 | 1.5384 | PASS |
| Wheeler ($m_W = 1.5$) | 0.5828 | 32.8 % / 50.8 % | 0.5670 | 0.6049 | -0.0526 | 0.6245 | 0.4646 | 0.6014 | PASS |
| Generalized Willenborg ($S_{\text{so}} = 2.5$) | 0.5733 | 50.8 % / 67.2 % | 0.4500 | 0.7144 | +0.2901 | 0.7355 | 0.1864 | 0.2370 | PASS |
| Modified Willenborg ($S_{\text{so}} = 2.3, \gamma_{\text{UL}} = 0.5$) | **0.5649** | **52.5 %** / 65.6 % | **0.4073** | 0.7346 | -0.0722 | 0.6676 | 0.3288 | 0.4620 | PASS |

## Solver Interface

Implement `predict_series(series_meta: dict, ca_records: list[dict], va_tests: list[dict]) -> list[float]` returning predicted $\log_{10}(N_f)$ for each anonymized test in `va_tests`. No alloy name or temperature label is passed; `check.py` automatically enforces CA-limit consistency, static-fracture collapse, underload monotonicity, and anti-lookup property smoothness.
