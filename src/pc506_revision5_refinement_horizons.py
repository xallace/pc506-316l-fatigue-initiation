"""
PC-506 Revision-5, Point 3: substep refinement and cycle-jump refinement checked SEPARATELY on common
horizons (stress-controlled v2 SVE, src/pc506_316l_model.py, unchanged; aggregate seed = 2026, G = 120).

Settings (identical code paths to Revision-4; exact = cycle by cycle, jumped = r1.run_block_with_tol,
max_jump = 10,000):
  substep family, exact            : exact_sub16, exact_sub32, exact_sub64            (run horizon 10,000)
  substep family, fixed jump_tol   : sub16_tol010, sub32_tol010, sub64_tol010         (run horizon 3e6)
  jump family, fixed n_sub = 32    : exact_sub32, sub32_tol060, sub32_tol025, sub32_tol010
("tol010" = jump_tol 0.010, the Revision-4 setting; "tol025" = 0.025; "tol060" = 0.060.)

Common horizons H: 10,000 (exact and jumped) and 1e4, 1e5, 1e6, 3e6 (jumped). A jumped result at horizon H
is the 3e6 run right-censored at H (every grain with N_g > H is treated as not crossed). An exact run to
10,000 is identical to the Revision-4 exact run (horizon 20,000) censored at 10,000; this is checked against
results/per_grain_events_rev4.csv, as are the sub32_tol010 and sub64_tol010 runs (same machine).

Schedules: CA_290, CA_250, HiLo_290x302_250, LoHi_250x6729_290, FR_OL_pm360_then_250,
TO_OL_0_360_0_then_250 (definitions in results/loading_schedules_rev4.json).

Effects and eligibility rule (per grain g, per setting, at horizon H; aggregate seed 2026, G = 120):
  D_HiLo  : n1 = 302 cycles at +-290 MPa, then +-250 MPa.
            post-switch crosser at H : 302 < N_g,HiLo <= H
            uncensored (effect defined): additionally N_g,CA290 <= H and N_g,CA250 <= H
            D = 302 / N_g,CA290 + (N_g,HiLo - 302) / N_g,CA250
  D_LoHi  : n1 = 6729 cycles at +-250 MPa, then +-290 MPa; same rule with n1 = 6729, CA250 / CA290.
  R_FR_OL : cycle 1 = +-360 MPa sine (tension first), cycles 2.. = +-250 MPa.
            post-switch crosser at H : 1 < N_g,OL <= H;  uncensored: additionally N_g,CA250 <= H
            R = N_g,OL / N_g,CA250
  R_TO_OL : cycle 1 = 0 -> +360 -> 0 MPa (haversine), then +-250 MPa; same rule.
Censoring bounds for post-switch crossers (all grains that cross after the switch by H, whether or not the
CA crossings are observed): a CA crossing that is censored at H satisfies N_CA > H, so its Miner term n/N_CA
lies in (0, n/H) and a ratio N_OL/N_CA lies in (0, N_OL/H). The bounds below are the medians of the
per-grain lower and upper values over all post-switch crossers.
Matched cohort of a family at H: grains for which the effect is defined and uncensored at H in every setting
of that family.

Usage:
  python src/pc506_revision5_refinement_horizons.py            # run all 48 jobs (8 settings x 6 schedules), then analyse
  python src/pc506_revision5_refinement_horizons.py --analyse  # analyse results/per_grain_events_rev5.csv
Outputs:
  results/per_grain_events_rev5.csv           (every grain, schedule and setting at its run horizon)
  results/rev5_refinement_horizons.json       (KM N50 per H, effects per family and H, bounds, checks)
"""

import argparse
import csv
import json
import math
import multiprocessing as mp
import os
import platform
import sys
import time

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import numpy as np  # noqa: E402

SRC_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_DIR = os.path.dirname(SRC_DIR)
RES_DIR = os.path.join(REPO_DIR, "results")
if SRC_DIR not in sys.path:
    sys.path.insert(0, SRC_DIR)

import pc506_316l_model as m2  # noqa: E402
import pc506_revision1_verification as r1  # noqa: E402
import pc506_revision4_overload_and_paired as r4  # noqa: E402

SEED = 2026
N_GRAINS = 120
H_EXACT_RUN = 10_000
H_JUMP_RUN = 3_000_000
HORIZONS_JUMP = [10_000, 100_000, 1_000_000, 3_000_000]
H_COMMON_EXACT = 10_000
MAX_JUMP = 10_000
N1_HL, N1_LH = r4.N1_HL, r4.N1_LH
S_CA1, S_CA2 = r4.S_CA1, r4.S_CA2

SETTINGS = {  # tag: (n_sub, jump_tol or None)
    "exact_sub16": (16, None), "exact_sub32": (32, None), "exact_sub64": (64, None),
    "sub16_tol010": (16, 0.010), "sub32_tol010": (32, 0.010), "sub64_tol010": (64, 0.010),
    "sub32_tol025": (32, 0.025), "sub32_tol060": (32, 0.060),
}
SCHEDULES = ["CA_290", "CA_250", "HiLo_290x302_250", "LoHi_250x6729_290",
             "FR_OL_pm360_then_250", "TO_OL_0_360_0_then_250"]
FAMILIES = {
    "substep_exact": {"settings": ["exact_sub16", "exact_sub32", "exact_sub64"], "horizons": [H_COMMON_EXACT],
                      "reference": "exact_sub64",
                      "varies": "n_sub = 16, 32, 64; no cycle jump"},
    "substep_tol010": {"settings": ["sub16_tol010", "sub32_tol010", "sub64_tol010"], "horizons": HORIZONS_JUMP,
                       "reference": "sub64_tol010",
                       "varies": "n_sub = 16, 32, 64; jump_tol = 0.010 fixed"},
    "jump_sub32_with_exact": {"settings": ["exact_sub32", "sub32_tol060", "sub32_tol025", "sub32_tol010"],
                              "horizons": [H_COMMON_EXACT], "reference": "exact_sub32",
                              "varies": "jump_tol = 0.060, 0.025, 0.010 and exact (no jump); n_sub = 32 fixed"},
    "jump_sub32": {"settings": ["sub32_tol060", "sub32_tol025", "sub32_tol010"], "horizons": HORIZONS_JUMP,
                   "reference": "sub32_tol010",
                   "varies": "jump_tol = 0.060, 0.025, 0.010; n_sub = 32 fixed"},
}
EFFECTS = {
    "D_HiLo": {"kind": "miner", "seq": "HiLo_290x302_250", "n1": N1_HL, "ca1": "CA_290", "ca2": "CA_250",
               "rule": "302 < N_g,HiLo <= H; uncensored if N_g,CA290 <= H and N_g,CA250 <= H; "
                       "D = 302/N_g,CA290 + (N_g,HiLo - 302)/N_g,CA250"},
    "D_LoHi": {"kind": "miner", "seq": "LoHi_250x6729_290", "n1": N1_LH, "ca1": "CA_250", "ca2": "CA_290",
               "rule": "6729 < N_g,LoHi <= H; uncensored if N_g,CA250 <= H and N_g,CA290 <= H; "
                       "D = 6729/N_g,CA250 + (N_g,LoHi - 6729)/N_g,CA290"},
    "R_FR_OL": {"kind": "ratio", "seq": "FR_OL_pm360_then_250", "ca": "CA_250",
                "rule": "1 < N_g,FR_OL <= H; uncensored if N_g,CA250 <= H; R = N_g,FR_OL/N_g,CA250"},
    "R_TO_OL": {"kind": "ratio", "seq": "TO_OL_0_360_0_then_250", "ca": "CA_250",
                "rule": "1 < N_g,TO_OL <= H; uncensored if N_g,CA250 <= H; R = N_g,TO_OL/N_g,CA250"},
}
PER_GRAIN_CSV = os.path.join(RES_DIR, "per_grain_events_rev5.csv")
OUT_JSON = os.path.join(RES_DIR, "rev5_refinement_horizons.json")


# ---------------------------------------------------------------------------
# Runs (same code paths as src/pc506_revision4_overload_and_paired.py::run_schedule)
# ---------------------------------------------------------------------------
def run_schedule(poly, p, schedule, n_sub, jump_tol):
    model = m2.CrystalPlasticity316L(poly, p)
    exact = jump_tol is None
    horizon = H_EXACT_RUN if exact else H_JUMP_RUN

    def block(s_amp, n_cycles):
        if n_cycles <= 0:
            return
        if exact:
            for _ in range(int(n_cycles)):
                model.run_single_cycle(s_amp, -s_amp, n_substeps=n_sub)
        else:
            r1.run_block_with_tol(model, s_amp, -s_amp, int(n_cycles), n_substeps=n_sub,
                                  jump_tol=jump_tol, max_jump=MAX_JUMP)

    n_b1 = None
    if schedule == "CA_290":
        block(S_CA1, horizon)
    elif schedule == "CA_250":
        block(S_CA2, horizon)
    elif schedule == "HiLo_290x302_250":
        block(S_CA1, N1_HL)
        n_b1 = int(np.sum(~np.isnan(model.init_cycle)))
        block(S_CA2, horizon - N1_HL)
    elif schedule == "LoHi_250x6729_290":
        block(S_CA2, N1_LH)
        n_b1 = int(np.sum(~np.isnan(model.init_cycle)))
        block(S_CA1, horizon - N1_LH)
    else:
        r4.apply_first_cycle(model, schedule, n_sub)
        block(S_CA2, horizon - 1)
    return model.init_cycle.copy(), horizon, n_b1, float(model.cycle_count)


def run_job(job):
    tag, sch = job
    n_sub, tol = SETTINGS[tag]
    t1 = time.time()
    poly = m2.build_polycrystal(n_grains=N_GRAINS, seed=SEED, mean_d_um=45.0, sigma_ln_d=0.35)
    p = m2.default_316l_params()
    ni, horizon, n_b1, c_end = run_schedule(poly, p, sch, n_sub, tol)
    el = round(time.time() - t1, 1)
    print(f"[{tag}] {sch}: crossed={int(np.sum(~np.isnan(ni)))}/120 end={c_end:.0f} ({el}s)", flush=True)
    return tag, sch, [None if np.isnan(x) else float(x) for x in ni], horizon, n_b1, c_end, el


def cost_estimate(job):
    tag, _ = job
    n_sub, tol = SETTINGS[tag]
    return n_sub * (H_EXACT_RUN if tol is None else 400)


def run_all(n_proc):
    jobs = [(t, s) for t in SETTINGS for s in SCHEDULES]
    jobs.sort(key=cost_estimate, reverse=True)
    with mp.Pool(processes=n_proc) as pool:
        out = pool.map(run_job, jobs, chunksize=1)
    meta = {}
    with open(PER_GRAIN_CSV, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["setting", "n_sub", "jump_tol", "schedule", "grain", "event_cycle", "censored_at_run_horizon",
                    "run_horizon", "n1"])
        for tag, sch, ni, horizon, n_b1, c_end, el in sorted(out, key=lambda r: (list(SETTINGS).index(r[0]),
                                                                                 SCHEDULES.index(r[1]))):
            n_sub, tol = SETTINGS[tag]
            n1 = N1_HL if sch.startswith("HiLo") else (N1_LH if sch.startswith("LoHi") else "")
            for g, x in enumerate(ni):
                w.writerow([tag, n_sub, "" if tol is None else tol, sch, g, "" if x is None else repr(x),
                            int(x is None), horizon, n1])
            meta.setdefault(tag, {})[sch] = {"n_crossed_block1": n_b1, "cycle_count_end": c_end, "elapsed_s": el}
    return meta


# ---------------------------------------------------------------------------
# Analysis
# ---------------------------------------------------------------------------
def load_per_grain(path=PER_GRAIN_CSV):
    pg, horizon = {}, {}
    with open(path, encoding="utf-8") as f:
        for r in csv.DictReader(f):
            arr = pg.setdefault(r["setting"], {}).setdefault(r["schedule"], np.full(N_GRAINS, np.nan))
            arr[int(r["grain"])] = np.nan if r["event_cycle"] == "" else float(r["event_cycle"])
            horizon[r["setting"]] = int(r["run_horizon"])
    return pg, horizon


def censor(ni, H):
    return np.where(ni <= H, ni, np.nan)


def effect_at(pg_tag, eff, H):
    """Per-grain values at horizon H: (value or nan, post_switch_crosser mask, lower, upper)."""
    e = EFFECTS[eff]
    seq = censor(pg_tag[e["seq"]], H)
    if e["kind"] == "miner":
        n1 = e["n1"]
        ca1, ca2 = censor(pg_tag[e["ca1"]], H), censor(pg_tag[e["ca2"]], H)
        post = (~np.isnan(seq)) & (seq > n1)
        val = np.full(N_GRAINS, np.nan)
        ok = post & ~np.isnan(ca1) & ~np.isnan(ca2)
        val[ok] = n1 / ca1[ok] + (seq[ok] - n1) / ca2[ok]
        n2 = np.where(post, seq - n1, np.nan)
        t1_lo = np.where(np.isnan(ca1), 0.0, n1 / ca1)
        t1_hi = np.where(np.isnan(ca1), n1 / H, n1 / ca1)
        t2_lo = np.where(np.isnan(ca2), 0.0, n2 / ca2)
        t2_hi = np.where(np.isnan(ca2), n2 / H, n2 / ca2)
        lo, hi = t1_lo + t2_lo, t1_hi + t2_hi
    else:
        ca = censor(pg_tag[e["ca"]], H)
        post = (~np.isnan(seq)) & (seq > 1.0)
        val = np.full(N_GRAINS, np.nan)
        ok = post & ~np.isnan(ca)
        val[ok] = seq[ok] / ca[ok]
        lo = np.where(np.isnan(ca), 0.0, seq / ca)
        hi = np.where(np.isnan(ca), seq / H, seq / ca)
    lo = np.where(post, lo, np.nan)
    hi = np.where(post, hi, np.nan)
    return val, post, lo, hi


def qstats(x):
    x = np.asarray(x, float)
    if len(x) == 0:
        return {"n": 0, "median": None, "q25": None, "q75": None}
    return {"n": int(len(x)), "median": float(np.median(x)), "q25": float(np.percentile(x, 25)),
            "q75": float(np.percentile(x, 75))}


def km_n50(ni, H):
    km = r1.kaplan_meier_quantiles(censor(ni, H), censor_limit=float(H))
    return {"N50_km": km["N50_km"], "N10_km": km["N10_km"], "n_crossed": km["n_crossed"]}


def analyse(pg, run_horizon):
    out_fam = {}
    for fam, fd in FAMILIES.items():
        out_fam[fam] = {"settings": fd["settings"], "varies": fd["varies"], "reference_setting": fd["reference"],
                        "by_horizon": {}}
        for H in fd["horizons"]:
            for t in fd["settings"]:
                assert run_horizon[t] >= H, (t, H)
            hent = {"km_N50": {t: {s: km_n50(pg[t][s], H) for s in SCHEDULES} for t in fd["settings"]},
                    "effects": {}}
            for eff in EFFECTS:
                per = {t: effect_at(pg[t], eff, H) for t in fd["settings"]}
                matched = np.ones(N_GRAINS, bool)
                for t in fd["settings"]:
                    matched &= ~np.isnan(per[t][0])
                idx = np.where(matched)[0]
                ent = {"eligibility_rule": EFFECTS[eff]["rule"].replace("<= H", f"<= H = {H}"),
                       "aggregate": {"seed": SEED, "G": N_GRAINS},
                       "matched_grains": [int(i) for i in idx], "n_matched": int(len(idx)),
                       "by_setting": {}}
                ref = fd["reference"]
                for t in fd["settings"]:
                    val, post, lo, hi = per[t]
                    x = val[idx]
                    unmatched_unc = val[~np.isnan(val)]
                    ent["by_setting"][t] = {
                        "matched": {**qstats(x), "sign_test_vs_1": r4.sign_test_p(x)},
                        "max_abs_diff_vs_reference": (float(np.max(np.abs(x - per[ref][0][idx])))
                                                      if len(idx) else None),
                        "post_switch_crossers": int(np.sum(post)),
                        "post_switch_crossers_uncensored": int(len(unmatched_unc)),
                        "post_switch_crossers_with_censored_CA": int(np.sum(post) - len(unmatched_unc)),
                        "uncensored_all": qstats(unmatched_unc),
                        "censoring_bounds_median_all_post_switch_crossers": (
                            [float(np.median(lo[post])), float(np.median(hi[post]))] if np.any(post) else None),
                    }
                meds = [ent["by_setting"][t]["matched"]["median"] for t in fd["settings"]
                        if ent["by_setting"][t]["matched"]["median"] is not None]
                ent["spread_of_matched_medians"] = (max(meds) - min(meds)) if meds else None
                hent["effects"][eff] = ent
            out_fam[fam]["by_horizon"][str(H)] = hent
    return out_fam


def reproduction_checks(pg):
    """Exact runs vs Revision-4 exact_sub32 censored at 10,000; tol010 runs vs Revision-4 (3e6)."""
    rev4 = {}
    with open(os.path.join(RES_DIR, "per_grain_events_rev4.csv"), encoding="utf-8") as f:
        for r in csv.DictReader(f):
            arr = rev4.setdefault(r["setting"], {}).setdefault(r["schedule"], np.full(N_GRAINS, np.nan))
            arr[int(r["grain"])] = np.nan if r["event_cycle"] == "" else float(r["event_cycle"])
    checks = []
    for t5, t4, H in (("exact_sub32", "exact_sub32", H_COMMON_EXACT), ("sub32_tol010", "sub32_tol010", H_JUMP_RUN),
                      ("sub64_tol010", "sub64_tol010", H_JUMP_RUN)):
        for s in SCHEDULES:
            a, b = censor(pg[t5][s], H), censor(rev4[t4][s], H)
            same_nan = bool(np.array_equal(np.isnan(a), np.isnan(b)))
            m = ~np.isnan(a) & ~np.isnan(b)
            maxdiff = float(np.max(np.abs(a[m] - b[m]))) if np.any(m) else 0.0
            checks.append({"rev5_setting": t5, "rev4_setting": t4, "schedule": s, "censored_at": H,
                           "same_censoring": same_nan, "max_abs_diff_cycles": maxdiff,
                           "identical": same_nan and maxdiff == 0.0})
    return checks


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--analyse", action="store_true", help="only analyse the existing per-grain CSV")
    ap.add_argument("--procs", type=int, default=int(os.environ.get("PC506_PROCS", "6")))
    args = ap.parse_args()
    t0 = time.time()
    meta_path = os.path.join(RES_DIR, "rev5_refinement_runs_meta.json")
    if not args.analyse:
        n_proc = max(1, min(args.procs, os.cpu_count() or 1))
        meta = run_all(n_proc)
        with open(meta_path, "w", encoding="utf-8") as f:
            json.dump({"environment": {"python": platform.python_version(), "numpy": np.__version__,
                                       "platform": platform.platform()},
                       "runs": meta, "run_elapsed_s": round(time.time() - t0, 1), "procs": n_proc}, f, indent=2)
    with open(meta_path, encoding="utf-8") as f:
        meta = json.load(f)
    pg, run_horizon = load_per_grain()
    out = {
        "script": "src/pc506_revision5_refinement_horizons.py",
        "environment": meta["environment"],
        "aggregate": {"seed": SEED, "G": N_GRAINS, "mean_d_um": 45.0, "sigma_ln_d": 0.35,
                      "model": "src/pc506_316l_model.py default_316l_params() (unchanged since 36e26e9)"},
        "settings": {t: {"n_sub": n, "jump_tol": tol, "max_jump": None if tol is None else MAX_JUMP,
                         "run_horizon": run_horizon[t]} for t, (n, tol) in SETTINGS.items()},
        "horizon_rule": "results at horizon H = run right-censored at H (N_g > H counts as not crossed); exact runs "
                        "end at 10,000, jumped runs at 3e6",
        "eligibility_rules": {k: v["rule"] for k, v in EFFECTS.items()},
        "censoring_bounds_rule": "post-switch crossers whose CA crossing is censored at H: Miner term n/N_CA in "
                                 "(0, n/H), ratio N_OL/N_CA in (0, N_OL/H); bounds = medians of per-grain lower "
                                 "and upper values over all post-switch crossers",
        "families": analyse(pg, run_horizon),
        "reproduction_vs_rev4": reproduction_checks(pg),
        "runs": meta["runs"],
        "run_elapsed_s": meta["run_elapsed_s"],
        "procs": meta.get("procs"),
        "analysis_elapsed_s": round(time.time() - t0, 1) if args.analyse else None,
    }
    with open(OUT_JSON, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    n_id = sum(c["identical"] for c in out["reproduction_vs_rev4"])
    print(f"reproduction vs Rev-4: {n_id}/{len(out['reproduction_vs_rev4'])} identical; done in {time.time()-t0:.0f}s")


if __name__ == "__main__":
    main()
