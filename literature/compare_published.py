#!/usr/bin/env python3
"""Compare the published FASTRAN-II predictions of Newman (1997, Fig. 4) with the bundled
reference implementations on the subset where the inputs can be matched: the 18 Al 2024-T3
periodic-overload tests (S_UL = S_min) of Dawicke (1997), NASA-CR-201668, Table 1.

Pure standard library. Reads `newman1997_fig4_fastran2.json` (made by digitize_newman1997_fig4.py)
and writes `results/published_comparison.json`.

What is and is not matched (see README, "Published comparisons"):
- same specimens, geometry, baseline loading (S_max = 10 ksi, R = 0.02), 2,500-cycle blocks,
  overload ratios and test lives;
- FASTRAN-II was NOT calibrated to the six CA lives used by this benchmark; Newman's baseline
  Delta-K_eff-rate relation comes from separate constant-amplitude crack-growth-rate tests at
  R = -2 to 0.7 (Hudson 1969, Phillips 1988, Dubensky 1971) with a constraint-loss band chosen by
  trial and error and from spectrum analyses (Newman 1992), and a two-parameter fracture criterion
  (K_F = 267 MPa sqrt(m), m = 1);
- Fig. 4 shows no overload/underload lives, so the 17 Al OL+UL tests and both titanium series
  have no FASTRAN counterpart in this source.
"""
import importlib.util
import json
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
LOG2, LOG3 = math.log10(2.0), math.log10(3.0)


def stats(errs):
    n = len(errs)
    return {"n": n, "rmse": math.sqrt(sum(e * e for e in errs) / n), "bias": sum(errs) / n,
            "max_abs": max(abs(e) for e in errs),
            "f2": sum(abs(e) <= LOG2 for e in errs) / n, "f3": sum(abs(e) <= LOG3 for e in errs) / n}


def interp(curve, x):
    for (x0, y0), (x1, y1) in zip(curve, curve[1:]):
        if x0 <= x <= x1 and x1 > x0:
            return y0 + (y1 - y0) * (x - x0) / (x1 - x0)
    raise ValueError(f"ratio {x} outside digitised curve [{curve[0][0]}, {curve[-1][0]}]")


def main():
    with open(os.path.join(REPO, "data", "nasa_ol_ul_v2.json"), encoding="utf-8") as fp:
        data = json.load(fp)
    with open(os.path.join(HERE, "newman1997_fig4_fastran2.json"), encoding="utf-8") as fp:
        fig = json.load(fp)
    s = data["series"]["Al2024T3_RT"]
    ol = [t for t in s["va_tests"] if t["kind"] == "OL"]
    ca_mean = sum(r["cycles"] for r in s["ca_calibration"]) / len(s["ca_calibration"])

    # 1) digitisation check: figure symbols against the CR-201668 Table 1 lives
    table = [(1.0, r["cycles"]) for r in s["ca_calibration"]] + [(t["ol_ratio"], t["cycles"]) for t in ol]
    ratios = sorted({r for r, _ in table})
    groups = {}
    for sym in fig["test_symbols"]:
        r = min(ratios, key=lambda q: abs(q - sym["ratio"]))
        groups.setdefault(r, []).append(sym)
    resid, notes = [], []
    for r in ratios:
        lives = sorted(math.log10(c) for q, c in table if q == r)
        syms = sorted(groups.get(r, []), key=lambda x: x["log10_N"])
        if len(syms) != len(lives):
            raise SystemExit(f"symbol count mismatch at ratio {r}: {len(syms)} vs {len(lives)}")
        for sym, lv in zip(syms, lives):
            resid.append(sym["log10_N"] - lv)
            if abs(sym["ratio"] - r) > 0.05:
                notes.append(f"figure symbol at ratio {sym['ratio']:.3f} matched to Table 1 ratio {r} "
                             f"(life {10 ** lv:.0f} cycles)")
    digit = {"n_symbols": len(resid), "rms_log10_residual": math.sqrt(sum(e * e for e in resid) / len(resid)),
             "max_abs_log10_residual": max(abs(e) for e in resid), "notes": notes}

    # 2) FASTRAN-II curves on the 18 OL tests
    out = {"subset": "Al2024T3_RT periodic overload (S_UL = S_min), n = 18, Dawicke 1997 Table 1",
           "digitisation_check": digit, "models": {}}
    for key, label in (("fastran2_constraint_loss_alpha_2_to_1", "FASTRAN-II, constraint loss alpha 2 to 1 (Newman 1997 Fig. 4, solid)"),
                       ("fastran2_constant_alpha_2", "FASTRAN-II, constant alpha = 2 (Newman 1997 Fig. 4, dashed)")):
        c = fig["curves"][key]
        errs = [interp(c, t["ol_ratio"]) - math.log10(t["cycles"]) for t in ol]
        st = stats(errs)
        if c[0][0] <= 1.0 + 1e-9:
            st["ca_limit_log10_error"] = interp(c, 1.0) - math.log10(ca_mean)
        out["models"][label] = st

    # 3) bundled reference implementations on the same 18 tests
    meta = {k: s[k] for k in ("W_in", "B_in", "S_max_ksi", "R_base", "n_block", "YS_ksi", "UTS_ksi",
                              "Kc_ksi_sqrt_in", "m_paris", "dK_th_ksi_sqrt_in")}
    ca = [{"a0_in": r["a0_in"], "cycles": r["cycles"]} for r in s["ca_calibration"]]
    q = [{"a0_in": t["a0_in"], "ol_ratio": t["ol_ratio"], "ul_ratio": t["ul_ratio"]} for t in ol]
    for name in ("paris", "wheeler", "willenborg", "mod_willenborg"):
        spec = importlib.util.spec_from_file_location(f"baseline_{name}", os.path.join(REPO, "submissions", f"baseline_{name}.py"))
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        preds = mod.predict_series(dict(meta), [dict(x) for x in ca], [dict(x) for x in q])
        out["models"][f"bundled baseline_{name}.py"] = stats([p - math.log10(t["cycles"]) for p, t in zip(preds, ol)])

    os.makedirs(os.path.join(REPO, "results"), exist_ok=True)
    with open(os.path.join(REPO, "results", "published_comparison.json"), "w", encoding="utf-8", newline="\n") as fp:
        json.dump(out, fp, indent=2, sort_keys=True)
        fp.write("\n")
    print(out["subset"])
    print(f"digitisation check: {digit['n_symbols']} symbols, RMS residual {digit['rms_log10_residual']:.4f}, "
          f"max {digit['max_abs_log10_residual']:.4f} decades")
    for n in notes:
        print("  note:", n)
    for label, st in out["models"].items():
        extra = f" | CA-limit {st['ca_limit_log10_error']:+.3f}" if "ca_limit_log10_error" in st else ""
        print(f"  {label:70s} RMSE {st['rmse']:.4f} | bias {st['bias']:+.4f} | F2 {100 * st['f2']:.1f}% | "
              f"F3 {100 * st['f3']:.1f}% | max {st['max_abs']:.3f}{extra}")


if __name__ == "__main__":
    main()
