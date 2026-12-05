"""
PC-506 Revision-4, Points 2 and 4 (stress-controlled v2 SVE, G = 120 grains, seed 2026).

Point 2 - overload histories:
  Revision-3 labelled `model.run_single_cycle(360.0, 0.0, n)` as a tensile-only excursion 0 -> +360 -> 0.
  run_single_cycle applies s(k) = s_mean + s_amp * sin(2*pi*(k + 0.5)/n), so (360, 0) gives
  s_mean = s_amp = 180 MPa: an R = 0 sine that starts and ends at the MEAN (180 -> 360 -> 180 -> 0 -> 180).
  Revision-4 runs a true tensile-only excursion that starts and ends at 0 MPa:
      s(k) = 180 * (1 - cos(2*pi*(k + 0.5)/n))      (0 -> +360 -> 0, R = 0, never below 0)
  on the same midpoint sampling grid and the same substep duration dt = 1/n as every other cycle.
  The Revision-3 waveform is kept as a labelled reference ("R0_meanphase_rev3").
  Every applied substep stress of cycles 1 and 2 is recorded from the solver call itself
  (wrapper around step_substep) and exported to results/overload_waveforms_rev4.csv.

Point 4 - medians and paired grain-level effects:
  The same schedules are run in three discretization settings with identical code paths:
    exact_sub32   : cycle-by-cycle, n_sub = 32, no cycle jumping, common horizon H_EXACT
    sub32_tol010  : r1.run_block_with_tol, n_sub = 32, jump_tol = 0.010, max_jump = 10,000
    sub64_tol010  : r1.run_block_with_tol, n_sub = 64, jump_tol = 0.010, max_jump = 10,000
  (jumped runs right-censored at 3,000,000 cycles, exact runs at H_EXACT).
  Per-grain Miner sums (Hi-Lo, Lo-Hi) and per-grain overload ratios N_OL/N_CA250 are compared on the
  grain cohort that is eligible and uncensored in ALL three settings (matched cohort).

Outputs:
  results/rev4_overload_and_paired.json
  results/per_grain_events_rev4.csv
  results/overload_waveforms_rev4.csv
  results/loading_schedules_rev4.json
"""

import csv
import json
import math
import multiprocessing as mp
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

import pc506_316l_model as m2  # noqa: E402
import pc506_revision1_verification as r1  # noqa: E402

CENSOR_JUMP = 3_000_000.0
H_EXACT = 20_000
N1_HL = 302
N1_LH = 6729
S_OL = 360.0
S_CA2 = 250.0
S_CA1 = 290.0
SETTINGS = [
    ("exact_sub32", 32, None),
    ("sub32_tol010", 32, 0.010),
    ("sub64_tol010", 64, 0.010),
]
SCHEDULES = ["CA_290", "CA_250", "HiLo_290x302_250", "LoHi_250x6729_290",
             "FR_OL_pm360_then_250", "TO_OL_0_360_0_then_250", "R0_meanphase_rev3_then_250"]


# ---------------------------------------------------------------------------
# Waveforms (applied macroscopic stress at substep k of n; time in s, period T = 1 s)
# ---------------------------------------------------------------------------
def theta(k, n):
    return 2.0 * math.pi * (k + 0.5) / n


def tensile_only_samples(s_peak, n):
    """True tensile-only excursion 0 -> +s_peak -> 0 (haversine), R = 0, minimum >= 0."""
    return [0.5 * s_peak * (1.0 - math.cos(theta(k, n))) for k in range(n)]


def run_tensile_only_cycle(model, s_peak, n):
    """Same update as CrystalPlasticity316L.run_single_cycle, only the applied stress sequence differs."""
    dt = 1.0 / n
    dG_cycle = np.zeros((model.G, model.S), dtype=float)
    for s_t in tensile_only_samples(s_peak, n):
        dG_cycle += model.step_substep(s_t, dt)
    model.cycle_count += 1.0
    model._check_initiation(model.cycle_count)
    return dG_cycle


def apply_first_cycle(model, schedule, n):
    if schedule == "FR_OL_pm360_then_250":
        model.run_single_cycle(S_OL, -S_OL, n_substeps=n)
    elif schedule == "TO_OL_0_360_0_then_250":
        run_tensile_only_cycle(model, S_OL, n)
    elif schedule == "R0_meanphase_rev3_then_250":
        model.run_single_cycle(S_OL, 0.0, n_substeps=n)
    else:
        raise ValueError(schedule)


def phase_label(schedule, cycle, k, n):
    q = (4 * k) // n  # quarter of the period containing the sample point
    if cycle == 2 or schedule.startswith("CA"):
        amp = S_CA2
        return ["rising 0 -> +%g" % amp, "falling +%g -> 0" % amp,
                "falling 0 -> -%g" % amp, "rising -%g -> 0" % amp][q]
    if schedule == "FR_OL_pm360_then_250":
        return ["rising 0 -> +360", "falling +360 -> 0", "falling 0 -> -360", "rising -360 -> 0"][q]
    if schedule == "TO_OL_0_360_0_then_250":
        return ["rising 0 -> +180", "rising +180 -> +360", "falling +360 -> +180", "falling +180 -> 0"][q]
    if schedule == "R0_meanphase_rev3_then_250":
        return ["rising +180 -> +360", "falling +360 -> +180", "falling +180 -> 0", "rising 0 -> +180"][q]
    raise ValueError(schedule)


def record_applied_history(poly, p, schedule, n):
    """Run cycles 1-2 of an overload schedule and record the stress actually passed to step_substep."""
    model = m2.CrystalPlasticity316L(poly, p)
    log = []
    orig = model.step_substep

    def wrapped(sigma_macro, dt):
        log.append((float(sigma_macro), float(dt), int(model.cycle_count) + 1))
        return orig(sigma_macro, dt)

    model.step_substep = wrapped
    try:
        apply_first_cycle(model, schedule, n)
        model.run_single_cycle(S_CA2, -S_CA2, n_substeps=n)
    finally:
        del model.step_substep
    rows = []
    t = 0.0
    for idx, (s, dt, cyc) in enumerate(log):
        k = idx % n
        t_frac = (k + 0.5) / n
        rows.append({
            "schedule": schedule, "n_substeps": n, "cycle": cyc, "substep": k + 1,
            "t_cycle_fraction": round(t_frac, 6),
            "t_model_s": round((cyc - 1) + t_frac, 6),
            "dt_s": round(dt, 6),
            "sigma_applied_MPa": round(s, 6),
            "phase_description": phase_label(schedule, cyc, k, n),
        })
        t += dt
    return rows


# ---------------------------------------------------------------------------
# Runs
# ---------------------------------------------------------------------------
def run_schedule(poly, p, schedule, n_sub, jump_tol):
    model = m2.CrystalPlasticity316L(poly, p)
    exact = jump_tol is None
    horizon = H_EXACT if exact else int(CENSOR_JUMP)

    def block(s_amp, n_cycles):
        if n_cycles <= 0:
            return
        if exact:
            for _ in range(int(n_cycles)):
                model.run_single_cycle(s_amp, -s_amp, n_substeps=n_sub)
        else:
            r1.run_block_with_tol(model, s_amp, -s_amp, int(n_cycles), n_substeps=n_sub,
                                  jump_tol=jump_tol, max_jump=10000)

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
        apply_first_cycle(model, schedule, n_sub)
        block(S_CA2, horizon - 1)
    return model.init_cycle.copy(), float(horizon), n_b1, float(model.cycle_count)


def run_job(job):
    """Worker: one schedule in one setting (deterministic; builds its own SVE)."""
    tag, n_sub, tol, sch = job
    t1 = time.time()
    poly = m2.build_polycrystal(n_grains=120, seed=2026, mean_d_um=45.0, sigma_ln_d=0.35)
    p = m2.default_316l_params()
    ni, horizon, n_b1, c_end = run_schedule(poly, p, sch, n_sub, tol)
    return ni, horizon, n_b1, c_end, round(time.time() - t1, 1)


def miner_per_grain(ni_seq, n1, ni_ca1, ni_ca2):
    ok = (~np.isnan(ni_seq)) & (ni_seq > n1) & (~np.isnan(ni_ca1)) & (~np.isnan(ni_ca2))
    D = np.full(len(ni_seq), np.nan)
    D[ok] = n1 / ni_ca1[ok] + (ni_seq[ok] - n1) / ni_ca2[ok]
    return D


def ratio_per_grain(ni_ol, ni_ca):
    ok = (~np.isnan(ni_ol)) & (~np.isnan(ni_ca))
    R = np.full(len(ni_ol), np.nan)
    R[ok] = ni_ol[ok] / ni_ca[ok]
    return R


def qstats(x):
    x = np.asarray(x, float)
    if len(x) == 0:
        return {"n": 0, "median": None, "q25": None, "q75": None, "min": None, "max": None}
    return {"n": int(len(x)), "median": float(np.median(x)), "q25": float(np.percentile(x, 25)),
            "q75": float(np.percentile(x, 75)), "min": float(np.min(x)), "max": float(np.max(x))}


def sign_test_p(x):
    """Two-sided exact binomial sign test of median(x) = 1 (ties dropped)."""
    x = np.asarray(x, float)
    pos = int(np.sum(x > 1.0))
    neg = int(np.sum(x < 1.0))
    n = pos + neg
    if n == 0:
        return {"n_above_1": pos, "n_below_1": neg, "p_two_sided": None}
    k = min(pos, neg)
    tail = sum(math.comb(n, i) for i in range(0, k + 1)) / 2.0 ** n
    return {"n_above_1": pos, "n_below_1": neg, "p_two_sided": min(1.0, 2.0 * tail)}


def main():
    t0 = time.time()
    poly = m2.build_polycrystal(n_grains=120, seed=2026, mean_d_um=45.0, sigma_ln_d=0.35)
    p = m2.default_316l_params()

    # ---------------- Point 2: applied histories of cycles 1-2 ----------------
    wf_rows = []
    for n in (32, 64):
        for sch in ("FR_OL_pm360_then_250", "TO_OL_0_360_0_then_250", "R0_meanphase_rev3_then_250"):
            wf_rows += record_applied_history(poly, p, sch, n)
    with open(os.path.join(RES_DIR, "overload_waveforms_rev4.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(wf_rows[0].keys()), lineterminator="\n")
        w.writeheader()
        w.writerows(wf_rows)
    wf_summary = {}
    for n in (32, 64):
        for sch in ("FR_OL_pm360_then_250", "TO_OL_0_360_0_then_250", "R0_meanphase_rev3_then_250"):
            c1 = [r["sigma_applied_MPa"] for r in wf_rows if r["schedule"] == sch and r["n_substeps"] == n
                  and r["cycle"] == 1]
            wf_summary[f"{sch}|n{n}"] = {
                "cycle1_first_sample_MPa": c1[0], "cycle1_last_sample_MPa": c1[-1],
                "cycle1_max_MPa": max(c1), "cycle1_min_MPa": min(c1),
                "cycle1_argmax_t_fraction": round((c1.index(max(c1)) + 0.5) / n, 6),
                "cycle1_n_samples_below_0": int(sum(1 for s in c1 if s < 0.0)),
            }
    print(f"waveforms exported ({len(wf_rows)} rows) {time.time()-t0:.0f}s")

    # ---------------- Runs in three settings (independent jobs, one process each) ----------------
    jobs = [(tag, n_sub, tol, sch) for tag, n_sub, tol in SETTINGS for sch in SCHEDULES]
    n_proc = max(1, min(int(os.environ.get("PC506_PROCS", "6")), os.cpu_count() or 1))
    with mp.Pool(processes=n_proc) as pool:
        job_out = pool.map(run_job, jobs, chunksize=1)
    per_grain = {}
    meta = {}
    for tag, n_sub, tol in SETTINGS:
        per_grain[tag] = {}
        meta[tag] = {"n_substeps": n_sub, "jump_tol": tol, "max_jump": None if tol is None else 10000,
                     "censor_limit": float(H_EXACT) if tol is None else CENSOR_JUMP, "runs": {}}
    for (tag, n_sub, tol, sch), (ni, horizon, n_b1, c_end, el) in zip(jobs, job_out):
        per_grain[tag][sch] = ni
        km = r1.kaplan_meier_quantiles(ni, censor_limit=horizon)
        meta[tag]["runs"][sch] = {"km": km, "n_crossed_block1": n_b1, "cycle_count_end": c_end,
                                  "elapsed_s": el}
        print(f"[{tag}] {sch}: N10={km['N10_km']} N50={km['N50_km']} crossed={km['n_crossed']} ({el:.0f}s)")

    # ---------------- Medians, Miner statistics, N50 ratios per setting ----------------
    results = {}
    for tag, _, _ in SETTINGS:
        pg = per_grain[tag]
        cl = meta[tag]["censor_limit"]
        runs = meta[tag]["runs"]
        n50 = {s: runs[s]["km"]["N50_km"] for s in SCHEDULES}
        results[tag] = {
            "N50_km": n50,
            "N50_ratio_vs_CA250": {s: (None if n50[s] is None else n50[s] / n50["CA_250"])
                                   for s in ("FR_OL_pm360_then_250", "TO_OL_0_360_0_then_250",
                                             "R0_meanphase_rev3_then_250")},
            "miner_HiLo": r1.compute_strict_miner_stats(pg["HiLo_290x302_250"], N1_HL, pg["CA_290"],
                                                        pg["CA_250"], cl),
            "miner_LoHi": r1.compute_strict_miner_stats(pg["LoHi_250x6729_290"], N1_LH, pg["CA_250"],
                                                        pg["CA_290"], cl),
        }

    # ---------------- Paired effects on the matched cohort ----------------
    effects = {
        "D_HiLo": lambda pg: miner_per_grain(pg["HiLo_290x302_250"], N1_HL, pg["CA_290"], pg["CA_250"]),
        "D_LoHi": lambda pg: miner_per_grain(pg["LoHi_250x6729_290"], N1_LH, pg["CA_250"], pg["CA_290"]),
        "ratio_FR_OL": lambda pg: ratio_per_grain(pg["FR_OL_pm360_then_250"], pg["CA_250"]),
        "ratio_TO_OL": lambda pg: ratio_per_grain(pg["TO_OL_0_360_0_then_250"], pg["CA_250"]),
        "ratio_R0_meanphase_rev3": lambda pg: ratio_per_grain(pg["R0_meanphase_rev3_then_250"], pg["CA_250"]),
    }
    tags = [s[0] for s in SETTINGS]
    paired = {}
    for name, fn in effects.items():
        vals = {tag: fn(per_grain[tag]) for tag in tags}
        matched = np.ones(120, dtype=bool)
        for tag in tags:
            matched &= ~np.isnan(vals[tag])
        idx = np.where(matched)[0]
        entry = {"matched_grains": [int(i) for i in idx], "n_matched": int(len(idx)), "by_setting": {},
                 "paired_differences_vs_exact": {}}
        for tag in tags:
            x = vals[tag][idx]
            entry["by_setting"][tag] = {**qstats(x), "n_eligible_unmatched": int(np.sum(~np.isnan(vals[tag]))),
                                        "sign_test_vs_1": sign_test_p(x)}
        for tag in tags[1:]:
            d = vals[tag][idx] - vals["exact_sub32"][idx]
            entry["paired_differences_vs_exact"][tag] = {
                "median": float(np.median(d)) if len(d) else None,
                "max_abs": float(np.max(np.abs(d))) if len(d) else None,
                "median_of_effect_shift": (float(np.median(vals[tag][idx]) - np.median(vals["exact_sub32"][idx]))
                                           if len(d) else None),
            }
        meds = [entry["by_setting"][t]["median"] for t in tags if entry["by_setting"][t]["median"] is not None]
        entry["spread_of_medians_across_settings"] = (max(meds) - min(meds)) if meds else None
        paired[name] = entry

    # ---------------- Reproduction of archived Revision-3 values ----------------
    with open(os.path.join(RES_DIR, "rev3_exact_and_joint_refinement.json"), encoding="utf-8") as f:
        a3 = json.load(f)
    ex3 = a3["exact_no_jump_through_N50_sub32"]
    j64 = a3["joint_refinement_and_tensile_ol"]["sub64_tol010"]
    j32 = a3["joint_refinement_and_tensile_ol"]["sub32_tol010_tensile_ol_only"]
    rep = [
        ("exact CA_290 N50", ex3["CA_290"]["km"]["N50_km"], results["exact_sub32"]["N50_km"]["CA_290"]),
        ("exact CA_250 N50", ex3["CA_250"]["km"]["N50_km"], results["exact_sub32"]["N50_km"]["CA_250"]),
        ("exact HiLo N50", ex3["HiLo_290_250"]["km"]["N50_km"], results["exact_sub32"]["N50_km"]["HiLo_290x302_250"]),
        ("exact LoHi N50", ex3["LoHi_250_290"]["km"]["N50_km"], results["exact_sub32"]["N50_km"]["LoHi_250x6729_290"]),
        ("exact FR OL N50", ex3["FullyReversed_OL_360_250"]["km"]["N50_km"],
         results["exact_sub32"]["N50_km"]["FR_OL_pm360_then_250"]),
        ("exact Rev-3 'TensileOnly' (= R0 mean-phase) N50", ex3["TensileOnly_OL_360_250"]["km"]["N50_km"],
         results["exact_sub32"]["N50_km"]["R0_meanphase_rev3_then_250"]),
        ("sub64_tol010 CA_290 N50", j64["CA_290"]["N50_km"], results["sub64_tol010"]["N50_km"]["CA_290"]),
        ("sub64_tol010 CA_250 N50", j64["CA_250"]["N50_km"], results["sub64_tol010"]["N50_km"]["CA_250"]),
        ("sub64_tol010 HiLo N50", j64["HiLo_290_250"]["km"]["N50_km"],
         results["sub64_tol010"]["N50_km"]["HiLo_290x302_250"]),
        ("sub64_tol010 LoHi N50", j64["LoHi_250_290"]["km"]["N50_km"],
         results["sub64_tol010"]["N50_km"]["LoHi_250x6729_290"]),
        ("sub64_tol010 HiLo D_unc median", j64["HiLo_290_250"]["miner"]["D_uncensored_median"],
         results["sub64_tol010"]["miner_HiLo"]["D_uncensored_median"]),
        ("sub64_tol010 LoHi D_unc median", j64["LoHi_250_290"]["miner"]["D_uncensored_median"],
         results["sub64_tol010"]["miner_LoHi"]["D_uncensored_median"]),
        ("sub64_tol010 FR OL N50", j64["FullyReversed_OL_360_250"]["km"]["N50_km"],
         results["sub64_tol010"]["N50_km"]["FR_OL_pm360_then_250"]),
        ("sub64_tol010 Rev-3 'TensileOnly' (= R0 mean-phase) N50", j64["TensileOnly_OL_360_250"]["km"]["N50_km"],
         results["sub64_tol010"]["N50_km"]["R0_meanphase_rev3_then_250"]),
        ("sub32_tol010 CA_250 N50", j32["km_ca250"]["N50_km"], results["sub32_tol010"]["N50_km"]["CA_250"]),
        ("sub32_tol010 Rev-3 'TensileOnly' (= R0 mean-phase) N50", j32["km_tensile_only_ol"]["N50_km"],
         results["sub32_tol010"]["N50_km"]["R0_meanphase_rev3_then_250"]),
    ]
    reproduction = [{"quantity": q, "archived_rev3": a, "rerun_rev4": b,
                     "rel_diff": (None if (a is None or b is None) else (b - a) / a)} for q, a, b in rep]

    out = {
        "script": "src/pc506_revision4_overload_and_paired.py",
        "environment": {"python": platform.python_version(), "numpy": np.__version__,
                        "platform": platform.platform()},
        "definitions": {
            "N50_km": "Kaplan-Meier 50th percentile over all 120 grains = 60th ordered crossing "
                      "(censoring only at the run horizon)",
            "exact_horizon_cycles": H_EXACT,
            "jump_censor_limit_cycles": CENSOR_JUMP,
            "miner_D_grain": "n1/N_g,CA1 + (N_g,seq - n1)/N_g,CA2 for grains that survive block 1, cross in "
                             "block 2 and have finite CA crossings at both levels (same setting)",
            "ratio_grain": "N_g,OL / N_g,CA250 for grains with finite crossings in both runs (same setting)",
            "matched_cohort": "grains for which the effect is defined (eligible and uncensored) in all three "
                              "settings: exact_sub32 (censored at H_EXACT), sub32_tol010 and sub64_tol010 "
                              "(censored at 3e6)",
        },
        "settings": meta,
        "results": results,
        "paired_effects_matched_cohort": paired,
        "waveform_summary": wf_summary,
        "reproduction_of_archived_rev3": reproduction,
        "total_elapsed_s": round(time.time() - t0, 1),
    }
    with open(os.path.join(RES_DIR, "rev4_overload_and_paired.json"), "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)

    with open(os.path.join(RES_DIR, "per_grain_events_rev4.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["setting", "schedule", "grain", "event_cycle", "censored", "censor_limit", "n1",
                    "in_matched_cohort_for"])
        for tag, _, _ in SETTINGS:
            cl = meta[tag]["censor_limit"]
            for sch in SCHEDULES:
                ni = per_grain[tag][sch]
                n1 = N1_HL if sch.startswith("HiLo") else (N1_LH if sch.startswith("LoHi") else "")
                for g in range(120):
                    tags_in = [e for e, v in paired.items() if g in v["matched_grains"]]
                    w.writerow([tag, sch, g, "" if np.isnan(ni[g]) else repr(float(ni[g])),
                                int(np.isnan(ni[g])), int(cl), n1, ";".join(tags_in)])

    # ---------------- Loading schedules (Revision-4 labels) ----------------
    with open(os.path.join(RES_DIR, "loading_schedules_rev3.json"), encoding="utf-8") as f:
        ls = json.load(f)
    ls["revision"] = "revision-4"
    ls["time_convention"] = ("Stress-controlled model time in s with period T = 1 s per cycle: substep k of n "
                             "applies sigma at t = (k + 0.5)/n for dt = 1/n (gamma_dot_0 = 2.5e-3 1/s). "
                             "Jumped cycles (sub*_tol*) are extrapolated, not time-stepped.")
    ls["overload_waveforms"] = {
        "FR_OL_pm360_then_250": {
            "cycle_1": "sigma(t) = 360 sin(2 pi t): 0 -> +360 -> 0 -> -360 -> 0 MPa, R = -1, tension first, "
                       "sinusoidal (not triangular), sampled at t = (k + 0.5)/n",
            "cycles_2_on": "sigma(t) = 250 sin(2 pi t), R = -1",
            "code_call": "model.run_single_cycle(360.0, -360.0, n_substeps=n)",
            "previous_labels": ["Single Tensile OL (Revision-2)",
                                "Fully reversed triangular cycle (Revision-3, waveform is sinusoidal)"],
        },
        "TO_OL_0_360_0_then_250": {
            "cycle_1": "sigma(t) = 180 (1 - cos(2 pi t)): 0 -> +360 -> 0 MPa, R = 0, minimum >= 0, peak at "
                       "t = 0.5, starts and ends at 0 MPa",
            "cycles_2_on": "sigma(t) = 250 sin(2 pi t), R = -1",
            "code_call": "run_tensile_only_cycle(model, 360.0, n) in src/pc506_revision4_overload_and_paired.py",
            "new_in": "revision-4",
        },
        "R0_meanphase_rev3_then_250": {
            "cycle_1": "sigma(t) = 180 + 180 sin(2 pi t): +180 -> +360 -> +180 -> 0 -> +180 MPa (R = 0 sine "
                       "starting and ending at the mean, not at 0)",
            "cycles_2_on": "sigma(t) = 250 sin(2 pi t), R = -1",
            "code_call": "model.run_single_cycle(360.0, 0.0, n_substeps=n)",
            "previous_labels": ["Tensile-Only +360 MPa excursion 0 -> +360 -> 0 (Revision-3, mislabelled)"],
        },
        "applied_history_file": "results/overload_waveforms_rev4.csv (cycles 1-2, every substep, n = 32 and 64)",
    }
    with open(os.path.join(RES_DIR, "loading_schedules_rev4.json"), "w", encoding="utf-8") as f:
        json.dump(ls, f, indent=2)
    print(f"done in {time.time()-t0:.0f}s")


if __name__ == "__main__":
    main()
