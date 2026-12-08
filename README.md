# FCG-OLUL-3: Variable-Amplitude Fatigue Crack Growth Under Periodic Overloads and Compressive Underloads Without Spectrum Refitting

Deterministic open-data benchmark and pure-stdlib verifier (`check.py`) for **retrospective** evaluation of variable-amplitude fatigue crack propagation across two aerospace sheet alloys (**Al 2024-T3** and **Ti-62222-STA** at RT and 350 °F), calibrated strictly from constant-amplitude (CA) data and independent published material properties only.

## Dataset & Load Sequence (`data/nasa_ol_ul_v2.json`, 100% U.S. Government Public Domain)

All 70 experimental `M(T)` specimens (`9` CA calibration + `36` periodic overload + `25` periodic overload/underload = `61` scored VA tests) are transcribed directly from:
- **Dawicke (1997)**, `NASA-CR-201668` (NTRS [`19970015461`](https://ntrs.nasa.gov/citations/19970015461)) — Al 2024-T3 RT (`6` CA, `18` OL, `17` OL+UL; Tables 1–2, pp. 8–9).
- **Phillips (1999)**, `NASA/TM-1999-208995` (NTRS [`19990025560`](https://ntrs.nasa.gov/citations/19990025560)) — Ti-62222-STA RT (`2` CA, `12` OL, `4` OL+UL) & 350 °F (`1` CA, `6` OL, `4` OL+UL; Tables 3 & 5, pp. 9–10).

**Exact block definition** (Dawicke 1997, p. 2 & Fig. 2; Phillips 1999, p. 3 & Fig. 3): Each repeating block consists of **$n_{\mathrm{block}} = 2{,}500$ constant-amplitude baseline cycles** (maximum stress $S_{\max}$, minimum stress $S_{\min} = R S_{\max}$) followed by **one spike cycle** whose maximum is the tensile overload $S_{\mathrm{OL}} = r_{\mathrm{OL}} S_{\max}$ and whose minimum is either the baseline minimum $S_{\min} = R S_{\max}$ (`ul_ratio = None`, OL tests) or the specified compressive underload $S_{\mathrm{UL}} = r_{\mathrm{UL}} S_{\max}$ (`ul_ratio < 0`, OL+UL tests). Blocks repeat until specimen failure; $N_f$ counts every cycle including spike cycles (so failure on the first overload spike gives $N_f = 2{,}501$).

### Parameter Provenance (`fcg-olul-v2`, Independent of the 61 Scored VA Lives)

Unit conversion used throughout: $1\text{ ksi}\sqrt{\text{in}} = 1.098843425\text{ MPa}\sqrt{\text{m}}$. Every material constant is recorded in `data/nasa_ol_ul_v2.json` (`parameter_provenance`) from public-domain NASA Langley CA or static-fracture reports:

| Series | $R_{p0.2}$ / $R_m$ (ksi) | $K_c$ ($\text{ksi}\sqrt{\text{in}}$) | $m$ (—) | $\Delta K_{\mathrm{th}}$ ($\text{ksi}\sqrt{\text{in}}$) | Provenance (all VA-independent) |
| :--- | :---: | :---: | :---: | :---: | :--- |
| `Al2024T3_RT` | `52.0 / 72.0` | `56.6` | `3.38` | `2.73` | YS/UTS: Phillips 1999 Table 1 p. 7 (NASA Langley sheet stock; Dawicke 1997 omits tensile tests). $K_c$ (`62.2 MPa√m` mean of 17 tests) & Forman $m$: Hudson 1969 `NASA TN D-5390` p. 8 & Table III(b). $\Delta K_{\mathrm{th}}$ (`3.0 MPa√m` at $R=0$): Newman 1999 `NASA/TM-1999-209133` p. 13. |
| `Ti62222STA_RT` | `172.0 / 190.0` | `90.85` | `2.6` | `2.54` | YS/UTS: Phillips 1999 Table 1 p. 7. $K_c$: Phillips 1999 Table 4 p. 10 (mean of 2 CA-precracked static fracture tests: `89.4`, `92.3`). $m$: Smith & Piascik 2001 `NASA/TM-2001-210830` p. 11 & Fig. 17 (24 °C L-T/T-L). $\Delta K_{\mathrm{th}}$ (`2.79 MPa√m`, L-T $R=0.10$): Table VI p. 20. |
| `Ti62222STA_350F` | `141.0 / 168.0` | `90.85` | `2.2` | `2.83` | YS/UTS: Phillips 1999 Table 1 p. 7. $K_c$: RT CA-precracked mean carried forward as documented conservative floor (no 350 °F static tests in Phillips 1999; Brewer et al. 1996 `NTRS 20040110434` p. 3 & Smith & Piascik 2001 p. 16 show non-decreasing toughness from 24 °C to 177 °C). $m$: Smith & Piascik 2001 p. 11 & Fig. 18 (177 °C T-L). $\Delta K_{\mathrm{th}}$ (`3.11 MPa√m`, T-L $R=0.10$): Table V p. 20. |

*Revision note (`v1` → `v2`):* Release `v1` (`5eaf666`) contained unverified nominal constants (`Al Kc = 62.0`, `m = 3.3`, `dK_th = 2.0`; `Ti m = 3.4`, `dK_th = 3.0`, `Ti 350 °F Kc = 95.0`) and unreferenced baseline interaction parameters (`m_W = 1.5`, `S_so = 2.5`, `S_so = 2.3 / gamma_ul = 0.5`). In particular, `Al Kc = 62.0 ksi√in` reflected unit confusion with Hudson's `62.2 MPa√m` (`56.6 ksi√in`). Release `v2` replaces every unverified parameter with its primary NASA Langley source above (LF-normalized SHA-256 `b3bc30109824fb8aa3179df14a93d78a5e17fcf45c4cc3a29ddb609a02ba0443`; see [`LICENSE-DATA.md`](LICENSE-DATA.md)).

## Quick Start (Pure Python 3.10+ Stdlib — Zero Dependencies)

```bash
python check.py --selftest
python check.py submissions/baseline_paris.py --json-out results/verdict_paris.json
python check.py submissions/baseline_wheeler.py --json-out results/verdict_wheeler.json
python check.py submissions/baseline_willenborg.py --json-out results/verdict_willenborg.json
python check.py submissions/baseline_mod_willenborg.py --json-out results/verdict_mod_willenborg.json
python literature/compare_published.py
python -m unittest discover -s tests -v
```

## Bundled Reference Implementations (Retrospective, `n = 61` VA Tests on `fcg-olul-v2`)

Every bundled baseline calibrates only the Paris prefactor $C$ per series from `ca_records` and uses **primary-literature load-interaction constants chosen independently of the 61 VA lives**:
- `baseline_paris.py`: linear Paris with threshold (`0` interaction parameters).
- `baseline_wheeler.py`: Wheeler (1972, *J. Basic Eng.* 94(1):181–186) with published shaping exponent $m_W = 1.43$ (D6ac steel).
- `baseline_willenborg.py`: Generalized Willenborg (Gallagher 1974, `AFFDL-TM-74-28-FBR`) with published shut-off overload ratio $S_{\mathrm{so}} = 2.3$ (Johnson 1980, `NASA TM-81890`, Table 1, p. 24).
- `baseline_mod_willenborg.py`: Underload-Modified Willenborg / Johnson MPYZ (Johnson 1980, `NASA TM-81890`, Eq. 8 & Table 1, pp. 11–14, 24) with $A = 1.0$, $B = 2.3$, and underload factor $1/(1 - R_L)$ where $R_L = S_{\mathrm{UL}}/S_{\mathrm{OL}}$ (zero ad-hoc underload coefficient).

| Bundled Baseline | ALL RMSE ($\log_{10}$) | Factor-2 / Factor-3 | OL RMSE ($n=36$) | OL+UL RMSE ($n=25$) | OL+UL Bias | Al 2024-T3 | Ti RT | Ti 350 °F | Gates |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| Linear Paris (`0` params) | 1.1463 | 26.2 % / 32.8 % | 1.2200 | 1.0308 | -0.7688 | 0.8985 | 1.3149 | 1.5566 | PASS |
| Wheeler ($m_W = 1.43$) | **0.5793** | **39.3 %** / 50.8 % | 0.5687 | **0.5941** | **-0.0752** | **0.6253** | 0.4643 | 0.5776 | PASS |
| Generalized Willenborg ($S_{\mathrm{so}} = 2.3$) | 0.6207 | 36.1 % / 54.1 % | 0.4357 | 0.8165 | +0.5210 | 0.7180 | **0.4263** | **0.5053** | PASS |
| Underload-Mod. Willenborg / Johnson MPYZ ($B = 2.3$) | 0.5858 | **39.3 %** / **62.3 %** | **0.4191** | 0.7645 | -0.1360 | 0.6416 | 0.4265 | 0.6012 | PASS |

**Important:** `0.5793` (`0.5649` on legacy `v1`) is strictly the **best pooled score among the four bundled reference implementations**, **not** a literature record.

## Published Comparisons

Where published predictions match the exact specimen geometry and periodic block sequence, we digitised the vector paths directly and evaluated them with `literature/compare_published.py` (`results/published_comparison.json`):

1. **FASTRAN-II on Dawicke's 18 Al 2024-T3 periodic-overload tests (`S_UL = S_min`) — Newman (1997, NTRS [`20040110410`](https://ntrs.nasa.gov/citations/20040110410), Fig. 4, PDF p. 7):**
   - Vector-path digitisation (`literature/digitize_newman1997_fig4.py`) reproduces all 24 plotted Dawicke Table 1 symbols to RMS `0.0037` decades (max `0.0076` decades; note the first-spike fracture symbol is drawn at ratio `3.75` in Fig. 4 vs `3.5` in Dawicke Table 1).
   - **Matched subset (`Al2024T3_RT` OL, $n = 18$):**

| Model / Source (`n = 18` Al 2024-T3 OL) | RMSE ($\log_{10}$) | Bias | Factor-2 / Factor-3 | Max $|\text{err}|$ | Calibration / Input Differences |
| :--- | :---: | :---: | :---: | :---: | :--- |
| **FASTRAN-II, constraint loss ($\alpha: 2 \to 1$, Newman 1997 Fig. 4 solid)** | **0.3142** | **-0.0488** | **77.8 % / 83.3 %** | **0.717** | Multi-$R$ $\Delta K_{\mathrm{eff}}$–$da/dN$ curve ($R \in [-2, 0.7]$ from Hudson 1969, Phillips 1988, Dubensky 1971), spectrum-selected constraint-loss transition (Newman 1992), TPFC ($K_F = 267\text{ MPa}\sqrt{\text{m}}, m = 1$); CA-limit error `-0.092` decades. Does not cover the 17 Al OL+UL or 26 Ti VA tests. |
| FASTRAN-II, constant $\alpha = 2$ (Newman 1997 Fig. 4 dashed) | 0.7420 | -0.2703 | 27.8 % / 44.4 % | 1.222 | Same multi-$R$ calibration without constraint loss. |
| Bundled `baseline_mod_willenborg.py` (`fcg-olul-v2`) | 0.5086 | +0.1171 | 38.9 % / 55.6 % | 1.146 | Calibrated only from the 6 Dawicke CA lives + NASA `v2` scalars. |
| Bundled `baseline_willenborg.py` (`fcg-olul-v2`) | 0.5129 | +0.1090 | 38.9 % / 50.0 % | 1.146 | Same. |
| Bundled `baseline_wheeler.py` (`fcg-olul-v2`) | 0.6346 | -0.2812 | 44.4 % / 55.6 % | 1.089 | Same. |
| Bundled `baseline_paris.py` (`fcg-olul-v2`) | 1.1091 | -0.8938 | 22.2 % / 27.8 % | 1.842 | Same. |

2. **FASTRAN on other datasets / paywalled analyses:**
   - **Newman & Walker (2025, *Eng. Fract. Mech.*, SSRN 5130900):** Tests 2-spike OL/UL sequences on wider M(T) specimens ($2w = 96.5\text{ mm}$, Table 2) rather than Dawicke's 2,500-cycle periodic blocks; lives are not directly comparable.
   - **Newman & Phillips (2004/2005, *J. ASTM Int.* / ASTM STP):** Applies FASTRAN to Phillips' Ti-62222-STA tests, but the full text and curves are paywalled and not open-access; therefore no digitised Ti FASTRAN curve is included here.
3. **Improved Wheeler models (Huang, Moan & Cui 2008, *Int. J. Fatigue* 30(1):2–10; Lee & Kim 2022, *Int. J. Nav. Archit. Ocean Eng.* 14:100481):**
   - Lee & Kim (2022) cite Dawicke (1997) qualitatively only and calibrate/validate their improved Wheeler formulations (M7 and Huang–Moan–Cui) on Porter (1972) and McMillan & Pelloux (1966) rather than on Dawicke's or Phillips' 2,500-cycle periodic-block tables. No published improved-Wheeler life predictions exist on matching inputs for `FCG-OLUL-3`.

## Allowed Prior Data, Calibration Record & Retrospective Scoring Protocol

Because all 70 specimens come from public-domain NASA Langley tables (Dawicke 1997; Phillips 1999), **every score on `FCG-OLUL-3` is a retrospective evaluation** (recorded as `"evaluation_mode": "retrospective_public_nasa_tables"` in the verifier JSON). For a submission to qualify for Milestones (a)–(c):

1. **Allowed inputs and prior data:** The solver receives only anonymous `series_meta` (`W_in, B_in, S_max_ksi, R_base, n_block, YS_ksi, UTS_ksi, Kc_ksi_sqrt_in, m_paris, dK_th_ksi_sqrt_in`) and that series' `ca_records`. General continuum/fracture-mechanics constants (e.g., Dugdale flow-stress averaging, ASTM E399/Newman constraint formulas) and documented **constant-amplitude or static** literature properties cited *prior to* VA evaluation are permitted. Fitting, tuning, model selection, or lookup tables derived from the 61 scored VA lives (Dawicke Tables 1–2; Phillips Tables 3 & 5) or alloy/temperature branching are strictly disallowed.
2. **Reproducible calibration record:** Submissions must accompany the code with a machine-readable calibration record stating every fixed constant, its units, its source or derivation from CA/static data only, and how it was chosen independently of the 61 VA lives.
3. **Frozen solver & verdict binding:** The solver must be frozen prior to evaluation; `check.py` automatically records both `data_sha256` and `solver_sha256` (LF-normalized SHA-256 of the solver file) in `--json-out`. Qualifying claims must publish the frozen solver source, calibration record, exact reproduction command, and unmodified JSON verdict.

## Solver Interface & Verifier Probes (`check.py`)

Implement `predict_series(series_meta: dict, ca_records: list[dict], va_tests: list[dict]) -> list[float]` returning finite predicted $\log_{10}(N_f)$ values. For each series, `check.py` shuffles the real `va_tests` together with **8 injected physical probes** evaluated at $a_0 = \overline{a}_{0,\mathrm{CA}}$:
- `probe_ca`: `(ol_ratio=1.0, ul_ratio=None)` — CA-limit consistency ($|\hat{y} - \log_{10}\bar{N}_{\mathrm{CA}}| \le 0.15$).
- `probe_frac`: `(ol_ratio=round(1.15 * UTS * (1 - 2 a0 / W) / S_max, 4), ul_ratio=None)` — static net-section fracture collapse ($10^{\hat{y}} \le n_{\mathrm{block}} + 5$).
- `probe_ol2`: `(ol_ratio=2.0, ul_ratio in {None, -3.0})` — Al-regime underload monotonicity ($\hat{y}_{\mathrm{next}} - \hat{y}_{\mathrm{prev}} \le 0.02$).
- `probe_ol25`: `(ol_ratio=2.5, ul_ratio in {None, -1.0, -2.0, -3.0})` — Ti-regime underload monotonicity ladder at the titanium OL+UL overload ratio of `2.5` (each step $\le 0.02$).
- **Perturbed-property call:** A second call with `YS_ksi`, `UTS_ksi`, and `Kc_ksi_sqrt_in` raised by `+0.5 %` on the 4 ladder endpoints `(2.0, None), (2.0, -3.0), (2.5, None), (2.5, -3.0)`. `check.py` strictly validates output length (`4`) and finiteness (`math.isfinite`) before enforcing max jump $\le 0.12$ decades, and writes all probe predictions into the JSON verdict (`probes`).
