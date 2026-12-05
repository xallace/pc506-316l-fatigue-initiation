"""
PC-506 Revision-4, Point 1: ASM Table 6.5 (annealed 304 SS) with ONE full-cohort survival quantile.

What changed against Revision-3 (src/pc506_revision3_v3_and_304.py):
  - Revision-3 computed the "exact" CA 0.84 % baseline as np.nanmedian(init_cycle) after stopping at
    >= 52 % crossed, i.e. the median of the crossed SUBSET (about rank 13 of 48), while the two-step
    "exact" values used the 24th ordered crossing and the extrapolated values used np.median of the
    completed 48-grain vector (mean of ranks 24 and 25). Three different quantiles were compared.
  - Here every N50 (CA 4.25 % anchor check, CA 0.84 % exact and extrap80, all 9 two-step tests exact
    and extrap60/200/500) uses the same full-cohort definition on all G = 48 grains:
        KM 50th percentile = t_(24)  (smallest t with S_KM(t) <= 0.5; all censoring is at the horizon,
                                      so S_KM after the k-th ordered crossing is (48 - k)/48)
    and additionally reports t_(25) and the midpoint (t_(24) + t_(25))/2 (= np.median of 48 values).
  - "exact" = cycle-by-cycle stepping until at least 25 grains have crossed, so ranks 24 and 25 are
    both observed events (no extrapolation). "extrapH" = stop after H level-2 cycles and complete the
    cohort by linear extrapolation of the last-cycle energy rate of every uncrossed grain (unchanged
    Revision-3 rule), then take the same ranks of the completed 48-grain vector.
  - Two-step n2 = t_(k) - n1: level-2 cycles until the k-th crossing of the whole cohort, counted from
    the start of block 2 (crossings during block 1 count as events of the cohort).

Outputs:
  results/asm304_fullcohort_rev4.json
  results/asm_table65_source_rows.csv   (the 9 comparator rows as used by the code, with citation)
Runtime: about 10-20 min on one CPU core.
"""

import csv
import json
import math
import os
import platform
import sys
import time

import numpy as np

SRC_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_DIR = os.path.dirname(SRC_DIR)
RES_DIR = os.path.join(REPO_DIR, "results")
if SRC_DIR not in sys.path:
    sys.path.insert(0, SRC_DIR)

import pc506_316l_v3_blind_validation as v3  # noqa: E402

G_GRAINS = 48
K50 = math.ceil(0.5 * G_GRAINS)      # 24
K50_NEXT = K50 + 1                    # 25
EPS1_PCT = 4.25
N1_CA_EXP = 100.0
N2_CA_EXP_084 = 15000.0
EXTRAP_HORIZONS = (60, 200, 500)
MAX_CYCLES_LEVEL2 = 8000

CITATION = ("S. S. Manson & G. R. Halford, Fatigue and Durability of Structural Materials, "
            "ASM International (2006), Ch. 6 'Cumulative Fatigue Damage', Table 6.5, p. 150, "
            "DOI 10.31399/asm.tb.fdsm.t69870123")
ENDPOINT = ("specimen failure life under total-strain control (cycles to failure); "
            "not the simulated grain-level energy crossing N_g,th")
SOURCE_CHECK = ("values as transcribed in src/pc506_316l_v3_blind_validation.py since commit 9aca944; "
                "not re-read against the printed table in Revision-4")

# (test, n1 at 4.25 %, delta_eps2 %, n2_exp to failure, N2_CA_exp at delta_eps2 or None)
TABLE65 = [
    (1, 10, 0.84, 9461, N2_CA_EXP_084),
    (2, 22, 0.84, 7812, N2_CA_EXP_084),
    (3, 25, 0.84, 14440, N2_CA_EXP_084),
    (4, 35, 0.84, 9645, N2_CA_EXP_084),
    (5, 46, 0.84, 7120, N2_CA_EXP_084),
    (6, 70, 0.87, 5481, None),
    (7, 10, 0.99, 5438, None),
    (8, 35, 1.17, 1899, None),
    (9, 70, 1.40, 576, None),
]


def ranks(vec):
    """Ranks 24 and 25 (1-indexed) of a 48-grain vector of crossing cycles; NaN = not crossed."""
    s = np.sort(vec[~np.isnan(vec)])
    t24 = float(s[K50 - 1]) if len(s) >= K50 else None
    t25 = float(s[K50_NEXT - 1]) if len(s) >= K50_NEXT else None
    mid = 0.5 * (t24 + t25) if (t24 is not None and t25 is not None) else None
    return {"t24_km50": t24, "t25": t25, "midpoint_24_25": mid}


def completed_vector(mod, dG_last):
    """Revision-3 extrapolation rule: uncrossed grains get cycle_count + remaining G / last-cycle rate."""
    ic = mod.init_cycle.copy()
    uninit = np.isnan(ic)
    if np.any(uninit):
        rem_G = np.maximum(mod.p["G_c"] - np.max(mod.G_acc[uninit], axis=1), 0.0)
        dG_u = np.maximum(np.max(dG_last[uninit], axis=1), 1e-12)
        ic[uninit] = mod.cycle_count + rem_G / dG_u
    return ic


def shift(r, n1):
    """Convert total-cycle ranks into level-2 cycles n2 = t - n1."""
    return {k: (None if v is None else v - n1) for k, v in r.items()}


def r1(x, nd=1):
    return None if x is None else round(float(x), nd)


def pct_err(a, b):
    return None if (a is None or b is None) else round(100.0 * (a - b) / b, 2)


def ratio(a, b, nd=4):
    return None if (a is None or b is None) else round(a / b, nd)


def run_ca(mod, delta_eps_pct, horizons):
    """CA run at delta_eps_pct: snapshots of the completed vector at the given horizons, then exact
    stepping until >= 25 grains crossed. Returns dict with ranks per method and the raw vectors."""
    eps_a = 0.5 * delta_eps_pct / 100.0
    mod.reset()
    mod.run_strain_transition(0.0, -eps_a, n_steps=8)
    out = {}
    c = 0
    while True:
        c += 1
        _, _, _, _, dG = mod.run_strain_cycle(eps_a, start_phase="comp", n_sub=16)
        if c in horizons:
            out[f"extrap{c}"] = ranks(completed_vector(mod, dG))
        n_cr = int(np.sum(~np.isnan(mod.init_cycle)))
        if n_cr >= K50_NEXT and c >= max(horizons):
            break
        if c >= MAX_CYCLES_LEVEL2:
            break
    out["exact"] = ranks(mod.init_cycle)
    out["exact_cycles_run"] = c
    out["exact_n_crossed_at_stop"] = int(np.sum(~np.isnan(mod.init_cycle)))
    out["init_cycle_exact"] = [None if np.isnan(x) else float(x) for x in mod.init_cycle]
    return out


def main():
    t0 = time.time()
    poly = v3.build_polycrystal(n_grains=G_GRAINS, seed=2026, E_target=195e3)
    p = v3.szlosarek_316l_params()
    p["tau_0"] = 52.0
    p["G_c"] = 1850.0

    # --- G_c calibration: identical to Revision-3 (40-cycle extrapolated np.median at 4.25 % -> 100) ---
    mod = v3.StrainControlledCP316L(poly, p)
    eps_a1 = 0.5 * EPS1_PCT / 100.0
    mod.reset()
    mod.run_strain_transition(0.0, -eps_a1, n_steps=8)
    for _ in range(40):
        _, _, _, _, dG = mod.run_strain_cycle(eps_a1, start_phase="comp", n_sub=16)
    n_cal = float(np.median(completed_vector(mod, dG)))
    p["G_c"] = p["G_c"] * (N1_CA_EXP / n_cal)
    gc_frozen = float(p["G_c"])
    mod = v3.StrainControlledCP316L(poly, p)
    print(f"G_c frozen = {gc_frozen:.4f} J/m2 (calibration median at 4.25 %: {n_cal:.3f} cycles)")

    # --- CA 4.25 % anchor check on the common definition ---
    t1 = time.time()
    ca425 = run_ca(mod, EPS1_PCT, horizons=(40,))
    print(f"CA 4.25 %: exact t24={ca425['exact']['t24_km50']} t25={ca425['exact']['t25']} | "
          f"extrap40 t24={ca425['extrap40']['t24_km50']:.1f} ({time.time()-t1:.0f}s)")

    # --- CA 0.84 % baseline: exact and extrap80, same definition ---
    t1 = time.time()
    ca084 = run_ca(mod, 0.84, horizons=(80,))
    print(f"CA 0.84 %: exact t24={ca084['exact']['t24_km50']} t25={ca084['exact']['t25']} | "
          f"extrap80 t24={ca084['extrap80']['t24_km50']:.1f} mid={ca084['extrap80']['midpoint_24_25']:.1f} "
          f"({ca084['exact_cycles_run']} cyc, {time.time()-t1:.0f}s)")

    # Revision-3 value for the record: np.nanmedian over the crossed subset at the Rev-3 stop rule
    # (Rev-3 stopped after the cycle in which >= 52 % = 25 grains had crossed and took the median of
    #  every grain crossed by then, including ties in that cycle)
    v = np.array([np.nan if x is None else x for x in ca084["init_cycle_exact"]])
    s = np.sort(v[~np.isnan(v)])
    rev3_subset_median = float(np.median(s[s <= s[K50_NEXT - 1]])) if len(s) >= K50_NEXT else None

    # --- Two-step tests ---
    tests = []
    for tid, n1, de2, n2_exp, n2_ca_exp in TABLE65:
        t1 = time.time()
        eps2_a = 0.5 * de2 / 100.0
        mod.reset()
        mod.run_strain_transition(0.0, -eps_a1, n_steps=8)
        for _ in range(n1):
            mod.run_strain_cycle(eps_a1, start_phase="comp", n_sub=16)
        n_cross_b1 = int(np.sum(~np.isnan(mod.init_cycle)))
        mod.run_strain_transition(-eps_a1, -eps2_a, n_steps=8)
        snaps = {}
        c2 = 0
        while True:
            c2 += 1
            _, _, _, _, dG2 = mod.run_strain_cycle(eps2_a, start_phase="comp", n_sub=16)
            if c2 in EXTRAP_HORIZONS:
                snaps[f"extrap{c2}"] = shift(ranks(completed_vector(mod, dG2)), n1)
            # keep stepping until ranks 24 and 25 are observed AND every extrapolation horizon is
            # reached (continuing past the 25th crossing does not change the observed ranks)
            if int(np.sum(~np.isnan(mod.init_cycle))) >= K50_NEXT and c2 >= max(EXTRAP_HORIZONS):
                break
            if c2 >= MAX_CYCLES_LEVEL2:
                break
        exact = shift(ranks(mod.init_cycle), n1)
        row = {
            "test": tid, "n1": n1, "delta_eps1_pct": EPS1_PCT, "delta_eps2_pct": de2,
            "n2_exp_failure": n2_exp, "N2_CA_exp": n2_ca_exp,
            "n_crossed_block1": n_cross_b1,
            "level2_cycles_run_exact": c2,
            "n_crossed_at_stop": int(np.sum(~np.isnan(mod.init_cycle))),
            "n2_exact": {k: r1(v) for k, v in exact.items()},
        }
        for h in EXTRAP_HORIZONS:
            key = f"extrap{h}"
            row[f"n2_{key}"] = {k: r1(v) for k, v in snaps[key].items()} if key in snaps else None
        tests.append(row)
        print(f"T{tid}: n1={n1} de2={de2} b1_cross={n_cross_b1} | exact t24={exact['t24_km50']:.0f} "
              f"t25={exact['t25']:.0f} | extrap60 t24="
              f"{snaps['extrap60']['t24_km50']:.1f} ({c2} cyc, {time.time()-t1:.0f}s)")

    # --- Errors and ratios on ONE definition (primary: t24 = KM 50th percentile; secondary: midpoint) ---
    ca_ex = ca084["exact"]
    ca_x80 = ca084["extrap80"]
    for row in tests:
        ex = row["n2_exact"]
        x60 = row["n2_extrap60"]
        row["errors_pct"] = {}
        for h in EXTRAP_HORIZONS:
            xh = row[f"n2_extrap{h}"]
            row["errors_pct"][f"extrap{h}_vs_exact"] = None if xh is None else {
                d: pct_err(xh[d], ex[d]) for d in ("t24_km50", "midpoint_24_25")}
        row["raw_ratio_pred_over_exp"] = {
            "exact": {d: ratio(ex[d], row["n2_exp_failure"]) for d in ("t24_km50", "midpoint_24_25")},
            "extrap60": {d: ratio(x60[d], row["n2_exp_failure"]) for d in ("t24_km50", "midpoint_24_25")},
        }
        if row["N2_CA_exp"] is not None:
            rem_e = row["n2_exp_failure"] / row["N2_CA_exp"]
            row["normalized_ratio_tests1_5"] = {
                "definition": "(n2_pred / N2_CA_model) / (n2_exp / N2_CA_exp), same quantile and same "
                              "method (exact/exact or extrap/extrap) in numerator and denominator",
                "exact": {d: ratio(ex[d] / ca_ex[d], rem_e) for d in ("t24_km50", "midpoint_24_25")},
                "extrap": {d: ratio(x60[d] / ca_x80[d], rem_e) for d in ("t24_km50", "midpoint_24_25")},
                "remaining_life_fraction_model_exact_t24": round(ex["t24_km50"] / ca_ex["t24_km50"], 4),
                "remaining_life_fraction_exp": round(rem_e, 4),
            }
        else:
            row["normalized_ratio_tests1_5"] = None

    out = {
        "script": "src/pc506_revision4_asm304.py",
        "environment": {"python": platform.python_version(), "numpy": np.__version__,
                        "platform": platform.platform()},
        "source": {"citation": CITATION, "endpoint": ENDPOINT, "source_check": SOURCE_CHECK,
                   "rows_csv": "results/asm_table65_source_rows.csv"},
        "quantile_definition": {
            "G": G_GRAINS,
            "primary": "t24_km50 = 24th ordered crossing of all 48 grains = Kaplan-Meier 50th percentile "
                       "(smallest t with S_KM(t) <= 0.5; censoring only at the horizon)",
            "also_reported": "t25 and midpoint_24_25 = (t24 + t25)/2 = np.median of 48 values",
            "exact": "cycle-by-cycle stepping until >= 25 grains crossed (ranks 24 and 25 observed)",
            "extrapH": "stop after H level-2 cycles, complete uncrossed grains by last-cycle energy rate "
                       "(Revision-3 rule), take the same ranks of the completed 48-grain vector",
            "two_step_n2": "t_(k) - n1, cycles at level 2 from the start of block 2",
            "ratio_scope": "CA-baseline-normalized ratios only for Tests 1-5 (delta_eps2 = 0.84 %, "
                           "N2_CA_exp = 15,000); Tests 6-9 raw ratios only",
        },
        "Gc_frozen_J_m2": round(gc_frozen, 4),
        "ca_425pct_anchor_check": {
            "N1_CA_exp": N1_CA_EXP,
            "exact": {k: r1(v) for k, v in ca425["exact"].items()},
            "extrap40": {k: r1(v) for k, v in ca425["extrap40"].items()},
            "exact_cycles_run": ca425["exact_cycles_run"],
        },
        "ca_084pct_baseline": {
            "N2_CA_exp": N2_CA_EXP_084,
            "exact": {k: r1(v) for k, v in ca_ex.items()},
            "extrap80": {k: r1(v) for k, v in ca_x80.items()},
            "exact_cycles_run": ca084["exact_cycles_run"],
            "extrap80_err_vs_exact_pct": {d: pct_err(ca_x80[d], ca_ex[d])
                                          for d in ("t24_km50", "midpoint_24_25")},
            "ratio_exact_t24_over_exp": ratio(ca_ex["t24_km50"], N2_CA_EXP_084),
            "revision3_subset_nanmedian_reproduced": r1(rev3_subset_median),
            "revision3_subset_note": "Revision-3 reported np.nanmedian of the crossed subset at its stop "
                                     "rule (first 25 crossings); superseded by t24_km50 above.",
            "init_cycle_exact_per_grain": ca084["init_cycle_exact"],
        },
        "tests": tests,
        "total_elapsed_s": round(time.time() - t0, 1),
    }
    with open(os.path.join(RES_DIR, "asm304_fullcohort_rev4.json"), "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)

    with open(os.path.join(RES_DIR, "asm_table65_source_rows.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["test", "n1", "delta_eps1_pct", "delta_eps2_pct", "n2_exp_failure", "N1_CA_exp",
                    "N2_CA_exp", "source_citation", "endpoint", "source_check"])
        for tid, n1, de2, n2_exp, n2_ca_exp in TABLE65:
            w.writerow([tid, n1, EPS1_PCT, de2, n2_exp, int(N1_CA_EXP),
                        "" if n2_ca_exp is None else int(n2_ca_exp), CITATION, ENDPOINT, SOURCE_CHECK])
    print(f"done in {time.time()-t0:.0f}s")


if __name__ == "__main__":
    main()
