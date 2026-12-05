"""
PC-506 Revision-3 Part 1 (Points 1 & 2):
  - Exact cycle-by-cycle (no-jump) benchmarks through median crossing (N50) at n_sub=32
    for CA 290, CA 250, Hi-Lo (290x302->250), Lo-Hi (250x6729->290),
    Fully-Reversed ±360 MPa OL (Cycle 1, R=-1 -> 250), and
    Tensile-Only +360 MPa OL (Cycle 1, 0->+360->0, R=0 -> 250).
  - Jointly refined jump run (sub64_tol010: n_sub=64, jump_tol=0.010, max_jump=10000)
    plus sub32_tol010 Tensile-Only OL run.
"""

import json
import os
import sys
import time
import numpy as np

SRC_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_DIR = os.path.dirname(SRC_DIR)
RES_DIR = os.path.join(REPO_DIR, "results")
if SRC_DIR not in sys.path:
    sys.path.insert(0, SRC_DIR)

import pc506_316l_model as m2
import pc506_revision1_verification as r1
os.makedirs(RES_DIR, exist_ok=True)


def run_tensile_only_excursion(model, s_peak=360.0, n_substeps=32):
    """
    Genuine tensile-only half-cycle overload excursion: 0 -> +s_peak -> 0 MPa (R = 0).
    No compressive stress below 0 MPa. Uses the exact same substep constitutive update
    as CrystalPlasticity316L.run_single_cycle (with s_min = 0.0).
    """
    return model.run_single_cycle(s_peak, 0.0, n_substeps=n_substeps)


def run_exact_until_n50(model, s_max, s_min, max_cycles, n_substeps=32, target_frac=0.52):
    """Run exact cycle-by-cycle stepping (ZERO cycle jumping) until >52% of grains cross or max_cycles."""
    for _ in range(int(max_cycles)):
        model.run_single_cycle(s_max, s_min, n_substeps=n_substeps)
        if np.mean(~np.isnan(model.init_cycle)) >= target_frac:
            break
    return int(round(model.cycle_count))


def main():
    t0 = time.time()
    poly = m2.build_polycrystal(n_grains=120, seed=2026, mean_d_um=45.0, sigma_ln_d=0.35)
    p = m2.default_316l_params()
    censor_limit = 3_000_000.0
    n1_hl = 302
    n1_lh = 6729

    # ------------------------------------------------------------------
    # A. Exact No-Jump Benchmarks Through Median Crossing (n_sub=32)
    # ------------------------------------------------------------------
    print("=== A. Exact No-Jump Benchmarks Through Median Crossing (n_sub=32) ===")
    exact_n50 = {}

    # 1. CA 290
    t1 = time.time()
    mod = m2.CrystalPlasticity316L(poly, p)
    c_end = run_exact_until_n50(mod, 290.0, -290.0, 2000, n_substeps=32)
    km = r1.kaplan_meier_quantiles(mod.init_cycle, censor_limit=float(c_end))
    exact_n50["CA_290"] = {"cycles_run": c_end, "elapsed_s": round(time.time() - t1, 1), "km": km}
    print(f"  [exact CA_290] N10={km['N10_km']:.0f}, N50={km['N50_km']:.0f} (ran {c_end} cyc in {time.time()-t1:.1f}s)")

    # 2. CA 250
    t1 = time.time()
    mod.reset()
    c_end = run_exact_until_n50(mod, 250.0, -250.0, 10000, n_substeps=32)
    km = r1.kaplan_meier_quantiles(mod.init_cycle, censor_limit=float(c_end))
    exact_n50["CA_250"] = {"cycles_run": c_end, "elapsed_s": round(time.time() - t1, 1), "km": km}
    ni_ca250_ex = mod.init_cycle.copy()
    print(f"  [exact CA_250] N10={km['N10_km']:.0f}, N50={km['N50_km']:.0f} (ran {c_end} cyc in {time.time()-t1:.1f}s)")

    # 3. Hi-Lo (290x302 -> 250)
    t1 = time.time()
    mod.reset()
    for _ in range(n1_hl):
        mod.run_single_cycle(290.0, -290.0, n_substeps=32)
    n_cross_b1_hl = int(np.sum(~np.isnan(mod.init_cycle)))
    c_end = run_exact_until_n50(mod, 250.0, -250.0, 8000, n_substeps=32)
    km = r1.kaplan_meier_quantiles(mod.init_cycle, censor_limit=float(c_end))
    exact_n50["HiLo_290_250"] = {
        "cycles_run": c_end, "n_crossed_block1": n_cross_b1_hl,
        "elapsed_s": round(time.time() - t1, 1), "km": km
    }
    print(f"  [exact HiLo]   N10={km['N10_km']:.0f}, N50={km['N50_km']:.0f}, b1_cross={n_cross_b1_hl} (ran {c_end} cyc in {time.time()-t1:.1f}s)")

    # 4. Lo-Hi (250x6729 -> 290)
    t1 = time.time()
    mod.reset()
    for _ in range(n1_lh):
        mod.run_single_cycle(250.0, -250.0, n_substeps=32)
    n_cross_b1_lh = int(np.sum(~np.isnan(mod.init_cycle)))
    c_end = run_exact_until_n50(mod, 290.0, -290.0, 2000, n_substeps=32)
    km = r1.kaplan_meier_quantiles(mod.init_cycle, censor_limit=float(c_end))
    exact_n50["LoHi_250_290"] = {
        "cycles_run": c_end, "n_crossed_block1": n_cross_b1_lh,
        "elapsed_s": round(time.time() - t1, 1), "km": km
    }
    print(f"  [exact LoHi]   N10={km['N10_km']:.0f}, N50={km['N50_km']:.0f}, b1_cross={n_cross_b1_lh} (ran {c_end} cyc in {time.time()-t1:.1f}s)")

    # 5. Fully-Reversed ±360 MPa OL (Cycle 1, R=-1 -> 250)
    t1 = time.time()
    mod.reset()
    mod.run_single_cycle(360.0, -360.0, n_substeps=32)
    c_end = run_exact_until_n50(mod, 250.0, -250.0, 10000, n_substeps=32)
    km = r1.kaplan_meier_quantiles(mod.init_cycle, censor_limit=float(c_end))
    ol_fr_ratio = float(km["N50_km"] / exact_n50["CA_250"]["km"]["N50_km"])
    exact_n50["FullyReversed_OL_360_250"] = {
        "cycles_run": c_end, "elapsed_s": round(time.time() - t1, 1),
        "km": km, "N50_ratio_vs_exact_CA250": round(ol_fr_ratio, 4)
    }
    print(f"  [exact FR_OL]  N10={km['N10_km']:.0f}, N50={km['N50_km']:.0f}, ratio={ol_fr_ratio:.4f} (ran {c_end} cyc in {time.time()-t1:.1f}s)")

    # 6. Tensile-Only +360 MPa OL (Cycle 1, 0->+360->0, R=0 -> 250)
    t1 = time.time()
    mod.reset()
    run_tensile_only_excursion(mod, 360.0, n_substeps=32)
    c_end = run_exact_until_n50(mod, 250.0, -250.0, 10000, n_substeps=32)
    km = r1.kaplan_meier_quantiles(mod.init_cycle, censor_limit=float(c_end))
    ol_to_ratio = float(km["N50_km"] / exact_n50["CA_250"]["km"]["N50_km"])
    exact_n50["TensileOnly_OL_360_250"] = {
        "cycles_run": c_end, "elapsed_s": round(time.time() - t1, 1),
        "km": km, "N50_ratio_vs_exact_CA250": round(ol_to_ratio, 4)
    }
    print(f"  [exact TO_OL]  N10={km['N10_km']:.0f}, N50={km['N50_km']:.0f}, ratio={ol_to_ratio:.4f} (ran {c_end} cyc in {time.time()-t1:.1f}s)")

    # ------------------------------------------------------------------
    # B. Tensile-Only OL at sub32_tol010 + Jointly Refined sub64_tol010
    # ------------------------------------------------------------------
    print("\n=== B. Joint Refinement (sub64_tol010) & Tensile-Only OL (sub32_tol010) ===")
    joint_results = {}
    for tag, n_sub, j_tol, m_jmp in [
        ("sub32_tol010_tensile_ol_only", 32, 0.010, 10000),
        ("sub64_tol010", 64, 0.010, 10000),
    ]:
        t1 = time.time()
        model = m2.CrystalPlasticity316L(poly, p)
        if tag == "sub32_tol010_tensile_ol_only":
            # Just run CA 250 + Tensile-Only OL at sub32_tol010
            model.reset()
            r1.run_block_with_tol(model, 250.0, -250.0, int(censor_limit), n_substeps=n_sub, jump_tol=j_tol, max_jump=m_jmp)
            ni_ca250 = model.init_cycle.copy()
            model.reset()
            run_tensile_only_excursion(model, 360.0, n_substeps=n_sub)
            r1.run_block_with_tol(model, 250.0, -250.0, int(censor_limit) - 1, n_substeps=n_sub, jump_tol=j_tol, max_jump=m_jmp)
            ni_to = model.init_cycle.copy()
            km_to = r1.kaplan_meier_quantiles(ni_to, censor_limit)
            km_250 = r1.kaplan_meier_quantiles(ni_ca250, censor_limit)
            both_u = (~np.isnan(ni_to)) & (~np.isnan(ni_ca250))
            ratios = ni_to[both_u] / ni_ca250[both_u]
            joint_results[tag] = {
                "n_substeps": n_sub, "jump_tol": j_tol, "elapsed_s": round(time.time() - t1, 1),
                "km_tensile_only_ol": km_to,
                "km_ca250": km_250,
                "N50_ratio": round(float(km_to["N50_km"] / km_250["N50_km"]), 4),
                "n_both_uncensored": int(np.sum(both_u)),
                "grain_ratio_median": round(float(np.median(ratios)), 4),
                "grain_ratio_q25": round(float(np.percentile(ratios, 25)), 4),
                "grain_ratio_q75": round(float(np.percentile(ratios, 75)), 4),
            }
            print(f"  [{tag}] TO_OL N50={km_to['N50_km']:.0f}, ratio={joint_results[tag]['N50_ratio']:.4f} ({time.time()-t1:.1f}s)")
        else:
            # Full jointly refined sub64_tol010
            ca_r = {}
            for amp in (290.0, 250.0):
                model.reset()
                r1.run_block_with_tol(model, amp, -amp, int(censor_limit), n_substeps=n_sub, jump_tol=j_tol, max_jump=m_jmp)
                ca_r[amp] = model.init_cycle.copy()

            # Hi-Lo
            model.reset()
            r1.run_block_with_tol(model, 290.0, -290.0, n1_hl, n_substeps=n_sub, jump_tol=j_tol, max_jump=m_jmp)
            r1.run_block_with_tol(model, 250.0, -250.0, int(censor_limit) - n1_hl, n_substeps=n_sub, jump_tol=j_tol, max_jump=m_jmp)
            ni_hl = model.init_cycle.copy()

            # Lo-Hi
            model.reset()
            r1.run_block_with_tol(model, 250.0, -250.0, n1_lh, n_substeps=n_sub, jump_tol=j_tol, max_jump=m_jmp)
            r1.run_block_with_tol(model, 290.0, -290.0, int(censor_limit) - n1_lh, n_substeps=n_sub, jump_tol=j_tol, max_jump=m_jmp)
            ni_lh = model.init_cycle.copy()

            # Fully-Reversed ±360 OL
            model.reset()
            model.run_single_cycle(360.0, -360.0, n_substeps=n_sub)
            r1.run_block_with_tol(model, 250.0, -250.0, int(censor_limit) - 1, n_substeps=n_sub, jump_tol=j_tol, max_jump=m_jmp)
            ni_ol_fr = model.init_cycle.copy()

            # Tensile-Only +360 OL
            model.reset()
            run_tensile_only_excursion(model, 360.0, n_substeps=n_sub)
            r1.run_block_with_tol(model, 250.0, -250.0, int(censor_limit) - 1, n_substeps=n_sub, jump_tol=j_tol, max_jump=m_jmp)
            ni_ol_to = model.init_cycle.copy()

            km290 = r1.kaplan_meier_quantiles(ca_r[290.0], censor_limit)
            km250 = r1.kaplan_meier_quantiles(ca_r[250.0], censor_limit)
            km_hl = r1.kaplan_meier_quantiles(ni_hl, censor_limit)
            km_lh = r1.kaplan_meier_quantiles(ni_lh, censor_limit)
            km_fr = r1.kaplan_meier_quantiles(ni_ol_fr, censor_limit)
            km_to = r1.kaplan_meier_quantiles(ni_ol_to, censor_limit)

            m_hl = r1.compute_strict_miner_stats(ni_hl, n1_hl, ca_r[290.0], ca_r[250.0], censor_limit)
            m_lh = r1.compute_strict_miner_stats(ni_lh, n1_lh, ca_r[250.0], ca_r[290.0], censor_limit)

            joint_results[tag] = {
                "n_substeps": n_sub, "jump_tol": j_tol, "elapsed_s": round(time.time() - t1, 1),
                "CA_290": km290, "CA_250": km250,
                "HiLo_290_250": {"km": km_hl, "miner": m_hl},
                "LoHi_250_290": {"km": km_lh, "miner": m_lh},
                "FullyReversed_OL_360_250": {
                    "km": km_fr, "N50_ratio": round(float(km_fr["N50_km"] / km250["N50_km"]), 4)
                },
                "TensileOnly_OL_360_250": {
                    "km": km_to, "N50_ratio": round(float(km_to["N50_km"] / km250["N50_km"]), 4)
                },
            }
            print(f"  [{tag}] ({time.time()-t1:.1f}s) CA290={km290['N50_km']:.0f}, CA250={km250['N50_km']:.0f}, "
                  f"HiLo D={m_hl['D_uncensored_median']:.3f}, LoHi D={m_lh['D_uncensored_median']:.3f}, "
                  f"FR_OL={joint_results[tag]['FullyReversed_OL_360_250']['N50_ratio']:.4f}, "
                  f"TO_OL={joint_results[tag]['TensileOnly_OL_360_250']['N50_ratio']:.4f}")

    out = {
        "exact_no_jump_through_N50_sub32": exact_n50,
        "joint_refinement_and_tensile_ol": joint_results,
        "total_elapsed_s": round(time.time() - t0, 1),
    }
    out_path = os.path.join(RES_DIR, "rev3_exact_and_joint_refinement.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print("\nSAVED:", out_path, f"in {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
