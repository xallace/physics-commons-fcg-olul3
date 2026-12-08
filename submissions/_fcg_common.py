"""Shared pure-stdlib M(T) fracture-mechanics helpers for FCG-OLUL-3 reference baselines.

All load-interaction parameters are taken directly from primary literature independently of the
61 scored variable-amplitude (VA) lives:
  - Paris (baseline_paris.py): 0 interaction parameters (pure CA calibration).
  - Wheeler (baseline_wheeler.py): shaping exponent m_W = 1.43 from Wheeler (1972), J. Basic Eng.
    94(1):181-186 (published value for D6ac steel).
  - Generalized Willenborg (baseline_willenborg.py): shut-off overload ratio S_so = 2.3 from
    Johnson (1980), NASA TM-81890 (NTRS 19800025270), Table 1, p. 24 (Gallagher 1974 formulation).
  - Underload-Modified Willenborg / Johnson MPYZ (baseline_mod_willenborg.py): Johnson (1980),
    NASA TM-81890, Eq. (8) & Table 1 (pp. 11-14, 24), with A = 1.0, B = 2.3 and underload factor
    1 / (1 - R_L) where R_L = S_UL / S_OL (no ad-hoc underload coefficient).
"""

import math


def K_mt(S, a, W):
    if a >= 0.495 * W:
        return 1e9
    return S * math.sqrt(math.pi * a / math.cos(math.pi * a / W))


def is_failed(S_peak, a, meta):
    W = meta["W_in"]
    if a >= 0.48 * W:
        return True
    if S_peak / max(1.0 - 2.0 * a / W, 1e-6) >= meta["YS_ksi"]:
        return True
    if K_mt(S_peak, a, W) >= meta["Kc_ksi_sqrt_in"]:
        return True
    return False


def calibrate_paris_C(meta, ca_records):
    W = meta["W_in"]
    S_max = meta["S_max_ksi"]
    R = meta["R_base"]
    m = meta["m_paris"]
    dK_th = meta["dK_th_ksi_sqrt_in"]
    a0_mean = sum(r["a0_in"] for r in ca_records) / len(ca_records)
    N_target = sum(r["cycles"] for r in ca_records) / len(ca_records)

    def run_ca(C_val):
        a = a0_mean
        N = 0
        while N < 5_000_000:
            if is_failed(S_max, a, meta):
                return N
            dK = K_mt(S_max * (1.0 - R), a, W)
            da = C_val * (max(dK - dK_th, 0.0) ** m) if dK > dK_th else 0.0
            if da <= 1e-13:
                return 5_000_000
            step = min(100, max(1, int(0.002 / da)))
            if a + da * step < 0.48 * W and not is_failed(S_max, a + da * step, meta):
                a += da * step
                N += step
            else:
                a += da
                N += 1
        return N

    lo, hi = 1e-13, 1e-6
    for _ in range(45):
        mid = 0.5 * (lo + hi)
        if run_ca(mid) > N_target:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def simulate_va(meta, C_val, a_init, ol_ratio, ul_ratio, model="paris", param=1.43):
    W = meta["W_in"]
    S_max = meta["S_max_ksi"]
    S_min = meta["R_base"] * S_max
    YS = meta["YS_ksi"]
    m = meta["m_paris"]
    dK_th = meta["dK_th_ksi_sqrt_in"]
    n_block = meta["n_block"]

    S_ol = ol_ratio * S_max
    S_ul = (ul_ratio * S_max) if (ul_ratio is not None) else S_min

    a = a_init
    N = 0
    a_ol = -1.0
    rp_ol = 0.0
    K_ol_max = 0.0
    ul_denom = 1.0
    max_N = 15_000_000

    while N < max_N:
        rem = n_block
        while rem > 0:
            if is_failed(S_max, a, meta):
                return max(N, 1)
            Kmax = K_mt(S_max, a, W)
            Kmin = K_mt(S_min, a, W)
            dK = Kmax - Kmin

            if model == "paris" or a_ol < 0.0:
                da = C_val * (max(dK - dK_th, 0.0) ** m) if dK > dK_th else 0.0
            elif model == "wheeler":
                rp = (1.0 / (2.0 * math.pi)) * (Kmax / YS) ** 2
                phi = (rp / max(a_ol + rp_ol - a, 1e-9)) ** param if (a + rp < a_ol + rp_ol) else 1.0
                da = phi * C_val * (max(dK - dK_th, 0.0) ** m) if dK > dK_th else 0.0
            elif model == "willenborg":
                if a < a_ol + rp_ol:
                    K_req = K_ol_max * math.sqrt(max(1.0 - (a - a_ol) / max(rp_ol, 1e-9), 0.0))
                    phi_rw = max(1.0 - dK_th / max(dK, 1e-9), 0.0) / max(param - 1.0, 0.1)
                    K_res = max(phi_rw * (K_req - Kmax), 0.0)
                    dK_eff = max(max(Kmax - K_res, 0.0) - max(Kmin - K_res, 0.0), 0.0)
                else:
                    dK_eff = dK
                da = C_val * (max(dK_eff - dK_th, 0.0) ** m) if dK_eff > dK_th else 0.0
            elif model == "johnson_mpyz":
                # Johnson (1980), NASA TM-81890, Eq. (8):
                # phi_R = (1 - dK_th / Kmax) / ((B/A - 1) * (1 - R_L)), A = 1.0, R_L = S_UL / S_OL.
                if a < a_ol + rp_ol:
                    K_req = K_ol_max * math.sqrt(max(1.0 - (a - a_ol) / max(rp_ol, 1e-9), 0.0))
                    phi_r = max(1.0 - dK_th / max(Kmax, 1e-9), 0.0) / (max(param - 1.0, 0.1) * ul_denom)
                    K_res = max(phi_r * (K_req - Kmax), 0.0)
                    dK_eff = max(max(Kmax - K_res, 0.0) - max(Kmin - K_res, 0.0), 0.0)
                else:
                    dK_eff = dK
                da = C_val * (max(dK_eff - dK_th, 0.0) ** m) if dK_eff > dK_th else 0.0
            else:
                raise ValueError(f"Unknown model {model}")

            if da <= 1e-13:
                N += rem
                rem = 0
                break
            step = min(rem, max(1, min(250, int(0.002 / da))))
            a += da * step
            N += step
            rem -= step

        N += 1
        if is_failed(S_ol, a, meta):
            return N
        K_ol = K_mt(S_ol, a, W)
        dK_ol = K_ol - K_mt(S_min, a, W)
        da_ol = C_val * (max(dK_ol - dK_th, 0.0) ** m) if dK_ol > dK_th else 0.0
        a += da_ol
        if is_failed(S_ol, a, meta):
            return N

        if ol_ratio > 1.0 + 1e-9:
            a_ol = a
            rp_ol = (1.0 / (2.0 * math.pi)) * (K_ol / YS) ** 2
            K_ol_max = K_ol
            if model == "johnson_mpyz":
                R_L = S_ul / max(S_ol, 1e-9)
                ul_denom = max(1.0 - R_L, 0.1)
            else:
                ul_denom = 1.0
    return max_N
