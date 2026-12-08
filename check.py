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
DEFAULT_DATA = os.path.join(REPO_DIR, "data", "nasa_ol_ul_v1.json")

LOG10_2 = math.log10(2.0)
LOG10_3 = math.log10(3.0)

CA_LIMIT_TOL = 0.15
UL_MONO_TOL = 0.02
PERTURB_MAX_JUMP = 0.12

PINNED_RECORD_ALL_RMSE = 0.5649
EXPECTED_DATA_SHA256 = "cfe857d723d85da43692a36f248d58cac29a555d2a55b09168acaa17d2583906"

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
    h = hashlib.sha256()
    with open(path, "rb") as fp:
        for chunk in iter(lambda: fp.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def load_dataset(path=DEFAULT_DATA):
    sha = sha256_file(path)
    if path == DEFAULT_DATA and sha != EXPECTED_DATA_SHA256:
        raise ValueError(f"Dataset SHA-256 mismatch: got {sha}, expected {EXPECTED_DATA_SHA256}")
    with open(path, "r", encoding="utf-8") as fp:
        return json.load(fp), sha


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


def evaluate_solver(predict_fn, dataset, data_sha, check_gates=True, seed=20261208):
    t0 = time.perf_counter()
    rng = random.Random(seed)

    all_errs, ol_errs, ul_errs = [], [], []
    per_series = {}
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

        # Assemble shuffled queries: real VA tests + 4 physical probes
        queries = [("real", i, {"a0_in": float(t["a0_in"]), "ol_ratio": float(t["ol_ratio"]), "ul_ratio": t["ul_ratio"]})
                   for i, t in enumerate(va_list)]
        if check_gates:
            # Probe 1: CA limit (ol_ratio=1.0, ul_ratio=None)
            queries.append(("probe_ca", 0, {"a0_in": a0_mean, "ol_ratio": 1.0, "ul_ratio": None}))
            # Probe 2: Static net-section fracture on first overload (S_ol > 1.1 * UTS * (1 - 2*a0/W))
            ol_frac = 1.15 * meta["UTS_ksi"] * (1.0 - 2.0 * a0_mean / meta["W_in"]) / meta["S_max_ksi"]
            queries.append(("probe_frac", 0, {"a0_in": a0_mean, "ol_ratio": round(ol_frac, 4), "ul_ratio": None}))
            # Probes 3 & 4: Underload monotonicity at ol_ratio=2.0 (ul=None vs ul=-3.0)
            queries.append(("probe_ol2", 0, {"a0_in": a0_mean, "ol_ratio": 2.0, "ul_ratio": None}))
            queries.append(("probe_ol2_ul3", 0, {"a0_in": a0_mean, "ol_ratio": 2.0, "ul_ratio": -3.0}))

        order = list(range(len(queries)))
        rng.shuffle(order)
        shuffled = [queries[i][2] for i in order]

        preds_shuf = predict_fn(dict(meta), [dict(r) for r in ca_recs], shuffled)
        if not isinstance(preds_shuf, (list, tuple)) or len(preds_shuf) != len(shuffled):
            raise ValueError(f"Series {sname}: expected {len(shuffled)} predictions, got {len(preds_shuf)}")

        real_preds = [None] * len(va_list)
        probes = {}
        for pos, orig_i in enumerate(order):
            val = float(preds_shuf[pos])
            if not math.isfinite(val):
                raise ValueError(f"Series {sname}: non-finite prediction {val}")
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

            mono_viol = max(0.0, probes["probe_ol2_ul3"] - probes["probe_ol2"])
            gate_vals["max_ul_monotonicity_violation"] = max(gate_vals["max_ul_monotonicity_violation"], mono_viol)

            # Property smoothness check (+0.5% YS, UTS, Kc)
            pert_meta = dict(meta)
            pert_meta["YS_ksi"] *= 1.005
            pert_meta["UTS_ksi"] *= 1.005
            pert_meta["Kc_ksi_sqrt_in"] *= 1.005
            pert_q = [{"a0_in": a0_mean, "ol_ratio": 2.0, "ul_ratio": None},
                      {"a0_in": a0_mean, "ol_ratio": 2.0, "ul_ratio": -3.0}]
            pert_p = predict_fn(pert_meta, [dict(r) for r in ca_recs], pert_q)
            j1 = abs(float(pert_p[0]) - probes["probe_ol2"])
            j2 = abs(float(pert_p[1]) - probes["probe_ol2_ul3"])
            gate_vals["max_property_perturb_jump"] = max(gate_vals["max_property_perturb_jump"], j1, j2)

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
        "data_sha256": data_sha,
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
    print("ALL SELFTESTS PASSED (3/3).")


def main():
    ap = argparse.ArgumentParser(description="Deterministic verifier for FCG-OLUL-3 crack growth benchmark.")
    ap.add_argument("solver", nargs="?", help="Path to solver .py file defining predict_series().")
    ap.add_argument("--data", default=DEFAULT_DATA, help="Path to nasa_ol_ul_v1.json.")
    ap.add_argument("--json-out", default=None, help="Optional path to write full JSON verdict.")
    ap.add_argument("--selftest", action="store_true", help="Run internal verifier self-tests.")
    args = ap.parse_args()

    dataset, data_sha = load_dataset(args.data)
    if args.selftest:
        _selftest(dataset, data_sha)
        return
    if not args.solver:
        ap.error("Provide a solver .py path or --selftest.")

    mod = load_solver(args.solver)
    res = evaluate_solver(mod.predict_series, dataset, data_sha, check_gates=True)
    m = res["metrics"]
    print(f"=== FCG-OLUL-3 VERIFIER REPORT ({os.path.basename(args.solver)}) ===")
    print(f"  Data SHA-256 : {res['data_sha256']}")
    print(f"  Elapsed      : {res['elapsed_s']:.2f} s")
    print(f"  ALL VA (n={m['ALL']['n']}) : RMSE={m['ALL']['rmse']:.4f} | bias={m['ALL']['bias']:+.4f} | F2={100*m['ALL']['f2']:.1f}% | F3={100*m['ALL']['f3']:.1f}%")
    print(f"  OL     (n={m['OL']['n']}) : RMSE={m['OL']['rmse']:.4f} | bias={m['OL']['bias']:+.4f} | F2={100*m['OL']['f2']:.1f}%")
    print(f"  OL+UL  (n={m['OLUL']['n']}) : RMSE={m['OLUL']['rmse']:.4f} | bias={m['OLUL']['bias']:+.4f} | F2={100*m['OLUL']['f2']:.1f}%")
    print(f"  Per-series   : " + ", ".join(f"{k}={v['rmse']:.4f}" for k, v in res["per_series"].items()))
    print(f"  Gates        : {res['gates']} (all={res['all_gates_pass']})")
    print(f"  Milestones   : A={res['milestones_met']['A_first_contribution']} | B={res['milestones_met']['B_strong_progress']} | C={res['milestones_met']['C_experimental_scatter_parity']}")

    if args.json_out:
        with open(args.json_out, "w", encoding="utf-8") as fp:
            json.dump(res, fp, indent=2, sort_keys=True)
            fp.write("\n")


if __name__ == "__main__":
    main()
