#!/usr/bin/env python3
"""
Deterministic Physics Commons Verifier for:
  Variable-Amplitude Fatigue Crack Growth Under Periodic Overloads and
  Compressive Underloads Without Spectrum Refitting (Benchmark ID: FCG-OLUL-3)

Pure Python stdlib — zero third-party dependencies.

Solver interface:
  A submission Python file must define:
      predict_series(series_meta: dict, ca_records: list[dict], va_tests: list[dict]) -> list[float]
  where:
    - series_meta = {
        "W_in", "B_in", "S_max_ksi", "R_base", "n_block",
        "YS_ksi", "UTS_ksi", "Kc_ksi_sqrt_in", "m_paris", "dK_th_ksi_sqrt_in"
      }  (No alloy name or temperature tag is passed.)
    - ca_records = list of {"a0_in": float, "cycles": int} (pure CA specimens only)
    - va_tests   = list of {"a0_in": float, "ol_ratio": float, "ul_ratio": float | None}
    - Returns list of predicted log10(cycles_to_failure) values (finite floats).

Load sequence (Dawicke 1997, p. 2 and Fig. 2; Phillips 1999, p. 3):
  Each block consists of n_block = 2,500 baseline cycles (maximum S_max, minimum R * S_max)
  followed by one spike cycle. The spike cycle rises to S_OL = ol_ratio * S_max and its minimum
  is either the baseline minimum R * S_max (ul_ratio = None, "OL" tests) or the specified
  compressive underload S_UL = ul_ratio * S_max (ul_ratio < 0, "OL+UL" tests). Blocks repeat
  until failure; N_f counts every cycle including the spike cycles, so failure during the first
  spike gives N_f = 2,501.

Physical probes (added to every series' query list, shuffled with the real tests; a0 = mean
initial half crack length of that series' CA records):
  probe_ca        ol_ratio = 1.0, ul_ratio = None
                  (pure CA limit; |pred - log10(mean CA cycles)| <= CA_LIMIT_TOL)
  probe_frac      ol_ratio = 1.15 * UTS * (1 - 2 a0 / W) / S_max (rounded to 4 d.p.), ul_ratio = None
                  (net-section stress of the first spike exceeds 1.15 UTS; pred cycles <= n_block + 5)
  probe_ol2       ol_ratio = 2.0, ul_ratio in (None, -3.0)
  probe_ol25      ol_ratio = 2.5, ul_ratio in (None, -1.0, -2.0, -3.0)
                  (underload ladders; each more compressive underload may raise the predicted
                  log10 life by at most UL_MONO_TOL; 2.5 is the overload ratio of all Ti OL+UL tests)
  A second call with YS, UTS and Kc raised by 0.5 % predicts the ladder end points
  (2.0, None), (2.0, -3.0), (2.5, None), (2.5, -3.0); its output must be a list of 4 finite
  floats, and each value may move by at most PERTURB_MAX_JUMP.

Retrospective scoring & frozen-solver protocol:
  All 70 specimens come from public-domain NASA Langley tables (Dawicke 1997; Phillips 1999), so
  scores on FCG-OLUL-3 are retrospective evaluations. Qualifying submissions must freeze the solver
  source (recorded via solver_sha256 in the verdict JSON), document every prior/CA constant in a
  reproducible calibration record independently of the 61 scored VA lives, and pass all four gates.
"""

import argparse
import hashlib
import importlib.util
import json
import math
import os
import random
import time

REPO_DIR = os.path.dirname(os.path.abspath(__file__))
DEFAULT_DATA = os.path.join(REPO_DIR, "data", "nasa_ol_ul_v2.json")

LOG10_2 = math.log10(2.0)
LOG10_3 = math.log10(3.0)

CA_LIMIT_TOL = 0.15
UL_MONO_TOL = 0.02
PERTURB_MAX_JUMP = 0.12

# Best pooled RMSE among the four reference implementations bundled in submissions/ on
# data/nasa_ol_ul_v2.json (not a literature record; see README "Published comparisons").
BEST_BUNDLED_ALL_RMSE = 0.5793
EXPECTED_DATA_SHA256 = "b3bc30109824fb8aa3179df14a93d78a5e17fcf45c4cc3a29ddb609a02ba0443"

MILESTONES = {
    "A_first_contribution": {
        "all_rmse_max": 0.3500,
        "ol_rmse_max": 0.3500,
        "ul_rmse_max": 0.3800,
        "f2_min": 0.6500,
        "worst_series_rmse_max": 0.4200,
    },
    "B_strong_progress": {
        "all_rmse_max": 0.2500,
        "ol_rmse_max": 0.2500,
        "ul_rmse_max": 0.2500,
        "f2_min": 0.7800,
        "f3_min": 0.9200,
        "abs_ul_bias_max": 0.0800,
        "worst_series_rmse_max": 0.3000,
    },
    "C_experimental_scatter_parity": {
        "all_rmse_max": 0.1800,
        "f2_min": 0.8800,
        "f3_min": 0.9700,
        "worst_series_rmse_max": 0.2200,
    },
}


def sha256_file(path):
    """SHA-256 of the file with CRLF normalised to LF, so that a Windows checkout with
    core.autocrlf=true hashes the same as the committed (LF) file."""
    with open(path, "rb") as fp:
        raw = fp.read()
    return hashlib.sha256(raw.replace(b"\r\n", b"\n")).hexdigest()


def load_dataset(path=DEFAULT_DATA):
    sha = sha256_file(path)
    if os.path.abspath(path) == os.path.abspath(DEFAULT_DATA) and sha != EXPECTED_DATA_SHA256:
        raise ValueError(f"Dataset SHA-256 mismatch: got {sha}, expected {EXPECTED_DATA_SHA256}")
    with open(path, "r", encoding="utf-8") as fp:
        return json.load(fp), sha


def _finite_list(values, n, what):
    if not isinstance(values, (list, tuple)) or len(values) != n:
        got = len(values) if isinstance(values, (list, tuple)) else type(values).__name__
        raise ValueError(f"{what}: expected a list of {n} predictions, got {got}")
    out = []
    for v in values:
        try:
            f = float(v)
        except (TypeError, ValueError):
            raise ValueError(f"{what}: non-numeric prediction {v!r}") from None
        if not math.isfinite(f):
            raise ValueError(f"{what}: non-finite prediction {f}")
        out.append(f)
    return out


UL_LADDERS = {"ol2": (2.0, (None, -3.0)), "ol25": (2.5, (None, -1.0, -2.0, -3.0))}
PERTURB_QUERIES = ((2.0, None), (2.0, -3.0), (2.5, None), (2.5, -3.0))


def load_solver(solver_path):
    abs_path = os.path.abspath(solver_path)
    spec = importlib.util.spec_from_file_location("pc_fcg_submission", abs_path)
    if spec is None or spec.loader is None:
        raise ImportError(f"Could not load solver from {abs_path}")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    if not hasattr(mod, "predict_series") or not callable(mod.predict_series):
        raise AttributeError("Submission module must define predict_series(series_meta, ca_records, va_tests)")
    return mod


def stats(errors):
    n = len(errors)
    if n == 0:
        return {"n": 0, "rmse": float("nan"), "mae": float("nan"), "bias": float("nan"), "f2": 0.0, "f3": 0.0}
    return {
        "n": n,
        "rmse": math.sqrt(sum(e * e for e in errors) / n),
        "mae": sum(abs(e) for e in errors) / n,
        "bias": sum(errors) / n,
        "f2": sum(1 for e in errors if abs(e) <= LOG10_2) / n,
        "f3": sum(1 for e in errors if abs(e) <= LOG10_3) / n,
    }


def evaluate_solver(predict_fn, dataset, data_sha, check_gates=True, seed=20261208, solver_sha256=None):
    t0 = time.perf_counter()
    rng = random.Random(seed)

    all_errs, ol_errs, ul_errs = [], [], []
    per_series = {}
    probe_report = {}
    gate_vals = {
        "max_ca_limit_err": 0.0,
        "max_static_fracture_excess_cycles": 0.0,
        "max_ul_monotonicity_violation": 0.0,
        "max_property_perturb_jump": 0.0,
    }

    for sname in sorted(dataset["series"].keys()):
        sdata = dataset["series"][sname]
        meta = {
            "W_in": float(sdata["W_in"]),
            "B_in": float(sdata["B_in"]),
            "S_max_ksi": float(sdata["S_max_ksi"]),
            "R_base": float(sdata["R_base"]),
            "n_block": int(sdata["n_block"]),
            "YS_ksi": float(sdata["YS_ksi"]),
            "UTS_ksi": float(sdata["UTS_ksi"]),
            "Kc_ksi_sqrt_in": float(sdata["Kc_ksi_sqrt_in"]),
            "m_paris": float(sdata["m_paris"]),
            "dK_th_ksi_sqrt_in": float(sdata["dK_th_ksi_sqrt_in"]),
        }
        ca_recs = [{"a0_in": float(r["a0_in"]), "cycles": int(r["cycles"])} for r in sdata["ca_calibration"]]
        va_list = sdata["va_tests"]

        a0_mean = sum(r["a0_in"] for r in ca_recs) / len(ca_recs)
        log_ca_mean = math.log10(sum(r["cycles"] for r in ca_recs) / len(ca_recs))

        # Assemble shuffled queries: real VA tests + physical probes (see module docstring)
        queries = [("real", i, {"a0_in": float(t["a0_in"]), "ol_ratio": float(t["ol_ratio"]), "ul_ratio": t["ul_ratio"]})
                   for i, t in enumerate(va_list)]
        probe_cases = {}
        if check_gates:
            probe_cases["probe_ca"] = (1.0, None)
            ol_frac = round(1.15 * meta["UTS_ksi"] * (1.0 - 2.0 * a0_mean / meta["W_in"]) / meta["S_max_ksi"], 4)
            probe_cases["probe_frac"] = (ol_frac, None)
            for lname, (olr, uls) in UL_LADDERS.items():
                for ul in uls:
                    probe_cases[f"probe_{lname}_ul{'none' if ul is None else ul}"] = (olr, ul)
            for tag, (olr, ul) in probe_cases.items():
                queries.append((tag, 0, {"a0_in": a0_mean, "ol_ratio": olr, "ul_ratio": ul}))

        order = list(range(len(queries)))
        rng.shuffle(order)
        shuffled = [queries[i][2] for i in order]

        preds_shuf = _finite_list(predict_fn(dict(meta), [dict(r) for r in ca_recs], shuffled),
                                  len(shuffled), f"Series {sname}")

        real_preds = [None] * len(va_list)
        probes = {}
        for pos, orig_i in enumerate(order):
            val = preds_shuf[pos]
            tag, idx, _ = queries[orig_i]
            if tag == "real":
                real_preds[idx] = val
            else:
                probes[tag] = val

        if check_gates:
            ca_err = abs(probes["probe_ca"] - log_ca_mean)
            gate_vals["max_ca_limit_err"] = max(gate_vals["max_ca_limit_err"], ca_err)

            frac_cycles = 10.0 ** probes["probe_frac"]
            excess = max(0.0, frac_cycles - (meta["n_block"] + 5))
            gate_vals["max_static_fracture_excess_cycles"] = max(gate_vals["max_static_fracture_excess_cycles"], excess)

            for lname, (olr, uls) in UL_LADDERS.items():
                ladder = [probes[f"probe_{lname}_ul{'none' if ul is None else ul}"] for ul in uls]
                for prev, nxt in zip(ladder, ladder[1:]):
                    gate_vals["max_ul_monotonicity_violation"] = max(gate_vals["max_ul_monotonicity_violation"],
                                                                     nxt - prev)

            # Property smoothness check (+0.5% YS, UTS, Kc)
            pert_meta = dict(meta)
            pert_meta["YS_ksi"] *= 1.005
            pert_meta["UTS_ksi"] *= 1.005
            pert_meta["Kc_ksi_sqrt_in"] *= 1.005
            pert_q = [{"a0_in": a0_mean, "ol_ratio": olr, "ul_ratio": ul} for olr, ul in PERTURB_QUERIES]
            pert_p = _finite_list(predict_fn(pert_meta, [dict(r) for r in ca_recs], [dict(q) for q in pert_q]),
                                  len(pert_q), f"Series {sname} (perturbed properties)")
            pert_jumps = []
            for (olr, ul), pv in zip(PERTURB_QUERIES, pert_p):
                base_tag = f"probe_{'ol2' if olr == 2.0 else 'ol25'}_ul{'none' if ul is None else ul}"
                pert_jumps.append(abs(pv - probes[base_tag]))
            gate_vals["max_property_perturb_jump"] = max(gate_vals["max_property_perturb_jump"], *pert_jumps)
            probe_report[sname] = {
                "a0_in": a0_mean,
                "cases": {tag: {"ol_ratio": olr, "ul_ratio": ul, "pred_log10_N": probes[tag]}
                          for tag, (olr, ul) in probe_cases.items()},
                "perturbed": [{"ol_ratio": olr, "ul_ratio": ul, "pred_log10_N": pv, "jump": j}
                              for (olr, ul), pv, j in zip(PERTURB_QUERIES, pert_p, pert_jumps)],
            }

        s_errs = []
        for t, y_hat in zip(va_list, real_preds):
            err = y_hat - math.log10(float(t["cycles"]))
            all_errs.append(err)
            s_errs.append(err)
            if t["kind"] == "OL":
                ol_errs.append(err)
            else:
                ul_errs.append(err)
        per_series[sname] = stats(s_errs)

    st_all = stats(all_errs)
    st_ol = stats(ol_errs)
    st_ul = stats(ul_errs)
    worst = max(per_series.items(), key=lambda kv: kv[1]["rmse"])

    gates = {
        "ca_limit_pass": gate_vals["max_ca_limit_err"] <= CA_LIMIT_TOL,
        "static_fracture_pass": gate_vals["max_static_fracture_excess_cycles"] <= 0.0,
        "ul_monotonicity_pass": gate_vals["max_ul_monotonicity_violation"] <= UL_MONO_TOL,
        "property_smoothness_pass": gate_vals["max_property_perturb_jump"] <= PERTURB_MAX_JUMP,
    }
    all_gates_pass = all(gates.values())

    milestones_met = {
        "A_first_contribution": bool(
            all_gates_pass
            and st_all["rmse"] <= MILESTONES["A_first_contribution"]["all_rmse_max"]
            and st_ol["rmse"] <= MILESTONES["A_first_contribution"]["ol_rmse_max"]
            and st_ul["rmse"] <= MILESTONES["A_first_contribution"]["ul_rmse_max"]
            and st_all["f2"] >= MILESTONES["A_first_contribution"]["f2_min"]
            and worst[1]["rmse"] <= MILESTONES["A_first_contribution"]["worst_series_rmse_max"]
        ),
        "B_strong_progress": bool(
            all_gates_pass
            and st_all["rmse"] <= MILESTONES["B_strong_progress"]["all_rmse_max"]
            and st_ol["rmse"] <= MILESTONES["B_strong_progress"]["ol_rmse_max"]
            and st_ul["rmse"] <= MILESTONES["B_strong_progress"]["ul_rmse_max"]
            and st_all["f2"] >= MILESTONES["B_strong_progress"]["f2_min"]
            and st_all["f3"] >= MILESTONES["B_strong_progress"]["f3_min"]
            and abs(st_ul["bias"]) <= MILESTONES["B_strong_progress"]["abs_ul_bias_max"]
            and worst[1]["rmse"] <= MILESTONES["B_strong_progress"]["worst_series_rmse_max"]
        ),
        "C_experimental_scatter_parity": bool(
            all_gates_pass
            and st_all["rmse"] <= MILESTONES["C_experimental_scatter_parity"]["all_rmse_max"]
            and st_all["f2"] >= MILESTONES["C_experimental_scatter_parity"]["f2_min"]
            and st_all["f3"] >= MILESTONES["C_experimental_scatter_parity"]["f3_min"]
            and worst[1]["rmse"] <= MILESTONES["C_experimental_scatter_parity"]["worst_series_rmse_max"]
        ),
    }

    return {
        "benchmark_id": "FCG-OLUL-3",
        "schema_version": dataset.get("schema_version", "fcg-olul-v2"),
        "evaluation_mode": "retrospective_public_nasa_tables",
        "data_sha256": data_sha,
        "solver_sha256": solver_sha256,
        "elapsed_s": round(time.perf_counter() - t0, 3),
        "metrics": {
            "ALL": st_all,
            "OL": st_ol,
            "OLUL": st_ul,
            "worst_series": worst[0],
            "worst_series_rmse": worst[1]["rmse"],
        },
        "gate_diagnostics": gate_vals,
        "gates": gates,
        "all_gates_pass": all_gates_pass,
        "milestones_met": milestones_met,
        "per_series": per_series,
        "probes": probe_report,
    }


def _selftest(dataset, data_sha):
    print("Running check.py --selftest ...")
    # Verify counts
    n_ca = sum(len(s["ca_calibration"]) for s in dataset["series"].values())
    n_ol = sum(sum(1 for t in s["va_tests"] if t["kind"] == "OL") for s in dataset["series"].values())
    n_ul = sum(sum(1 for t in s["va_tests"] if t["kind"] == "OLUL") for s in dataset["series"].values())
    assert (n_ca, n_ol, n_ul) == (9, 36, 25), f"Unexpected counts {(n_ca, n_ol, n_ul)}"
    print(f"  [PASS] Dataset counts verified: {n_ca} CA + {n_ol} OL + {n_ul} OL+UL = {n_ca+n_ol+n_ul} specimens")

    # Test 1: Cheat solver ignoring fracture limit must fail static_fracture_pass
    def bad_const(meta, ca, tests):
        mean_ca = math.log10(sum(r["cycles"] for r in ca) / len(ca))
        return [mean_ca for _ in tests]

    r1 = evaluate_solver(bad_const, dataset, data_sha)
    assert not r1["gates"]["static_fracture_pass"], "Constant solver should fail static_fracture_pass"
    print("  [PASS] Test 1 (static-fracture violation rejected)")

    # Test 2: Unphysical underload-increases-life solver must fail ul_monotonicity_pass
    def bad_ul(meta, ca, tests):
        mean_ca = math.log10(sum(r["cycles"] for r in ca) / len(ca))
        return [mean_ca + (0.5 if (t["ul_ratio"] is not None and t["ul_ratio"] < 0) else 0.0) for t in tests]

    r2 = evaluate_solver(bad_ul, dataset, data_sha)
    assert not r2["gates"]["ul_monotonicity_pass"], "Unphysical UL enhancement should fail ul_monotonicity_pass"
    print("  [PASS] Test 2 (unphysical underload increase rejected)")

    # Test 3: Exact-YS lookup table cheat must fail property_smoothness_pass
    def bad_lookup(meta, ca, tests):
        is_al = abs(meta["YS_ksi"] - 52.0) < 1e-6
        return [(6.0 if is_al else 4.0) for _ in tests]

    r3 = evaluate_solver(bad_lookup, dataset, data_sha)
    assert not r3["gates"]["property_smoothness_pass"], "Exact-property lookup cheat should fail property_smoothness_pass"
    print("  [PASS] Test 3 (property lookup cheat rejected)")

    # Test 4: malformed output on the perturbed-property call must be rejected (shape and finiteness)
    def frac_aware(meta, ca, tests):
        mean_ca = math.log10(sum(r["cycles"] for r in ca) / len(ca))
        lim = 1.15 * meta["UTS_ksi"] * 0.5 / meta["S_max_ksi"]
        return [math.log10(2501.0) if t["ol_ratio"] > lim else mean_ca for t in tests]

    base_ys = {s["YS_ksi"] for s in dataset["series"].values()}
    for label, bad_out in (("short", lambda n: [5.0] * (n - 1)), ("nan", lambda n: [float("nan")] * n),
                           ("inf", lambda n: [float("inf")] * n), ("scalar", lambda n: 5.0)):
        def bad_pert(meta, ca, tests, _bad_out=bad_out):
            if meta["YS_ksi"] not in base_ys:
                return _bad_out(len(tests))
            return frac_aware(meta, ca, tests)
        try:
            evaluate_solver(bad_pert, dataset, data_sha)
        except ValueError:
            pass
        else:
            raise AssertionError(f"Perturbed output '{label}' should be rejected")
    r4 = evaluate_solver(frac_aware, dataset, data_sha)
    assert r4["all_gates_pass"], "Well-formed control solver should pass all gates"
    print("  [PASS] Test 4 (malformed perturbed-property output rejected: short, nan, inf, scalar)")

    # Test 5: underload enhancement only at the titanium overload ratio 2.5 must be caught
    def bad_ul25(meta, ca, tests):
        base = frac_aware(meta, ca, tests)
        return [b + (0.3 if (t["ol_ratio"] == 2.5 and t["ul_ratio"] is not None) else 0.0)
                for b, t in zip(base, tests)]

    r5 = evaluate_solver(bad_ul25, dataset, data_sha)
    assert not r5["gates"]["ul_monotonicity_pass"], "Underload enhancement at ol_ratio 2.5 should fail"
    print("  [PASS] Test 5 (underload enhancement at overload ratio 2.5 rejected)")
    print("ALL SELFTESTS PASSED (5/5).")


def main():
    ap = argparse.ArgumentParser(description="Deterministic verifier for FCG-OLUL-3 crack growth benchmark.")
    ap.add_argument("solver", nargs="?", help="Path to solver .py file defining predict_series().")
    ap.add_argument("--data", default=DEFAULT_DATA, help="Path to nasa_ol_ul_v2.json.")
    ap.add_argument("--json-out", default=None, help="Optional path to write full JSON verdict.")
    ap.add_argument("--selftest", action="store_true", help="Run internal verifier self-tests.")
    args = ap.parse_args()

    dataset, data_sha = load_dataset(args.data)
    if args.selftest:
        _selftest(dataset, data_sha)
        return
    if not args.solver:
        ap.error("Provide a solver .py path or --selftest.")

    solver_sha = sha256_file(args.solver)
    mod = load_solver(args.solver)
    res = evaluate_solver(mod.predict_series, dataset, data_sha, check_gates=True, solver_sha256=solver_sha)
    m = res["metrics"]
    print(f"=== FCG-OLUL-3 VERIFIER REPORT ({os.path.basename(args.solver)}) ===")
    print(f"  Mode         : {res['evaluation_mode']}")
    print(f"  Data SHA-256 : {res['data_sha256']}")
    print(f"  Solver SHA   : {res['solver_sha256']}")
    print(f"  Elapsed      : {res['elapsed_s']:.2f} s")
    print(f"  ALL VA (n={m['ALL']['n']}) : RMSE={m['ALL']['rmse']:.4f} | bias={m['ALL']['bias']:+.4f} | F2={100*m['ALL']['f2']:.1f}% | F3={100*m['ALL']['f3']:.1f}%")
    print(f"  OL     (n={m['OL']['n']}) : RMSE={m['OL']['rmse']:.4f} | bias={m['OL']['bias']:+.4f} | F2={100*m['OL']['f2']:.1f}%")
    print(f"  OL+UL  (n={m['OLUL']['n']}) : RMSE={m['OLUL']['rmse']:.4f} | bias={m['OLUL']['bias']:+.4f} | F2={100*m['OLUL']['f2']:.1f}%")
    print(f"  Per-series   : " + ", ".join(f"{k}={v['rmse']:.4f}" for k, v in res["per_series"].items()))
    print(f"  Gates        : {res['gates']} (all={res['all_gates_pass']})")
    print(f"  Milestones   : A={res['milestones_met']['A_first_contribution']} | B={res['milestones_met']['B_strong_progress']} | C={res['milestones_met']['C_experimental_scatter_parity']}")

    if args.json_out:
        with open(args.json_out, "w", encoding="utf-8", newline="\n") as fp:
            json.dump(res, fp, indent=2, sort_keys=True)
            fp.write("\n")


if __name__ == "__main__":
    main()
