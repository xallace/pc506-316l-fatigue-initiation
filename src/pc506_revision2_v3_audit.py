"""
PC-506 Revision-2 Part B:
- Extracts full-block (Blocks 1 & 2, all 10 steps) stresses from v3 Szlosarek 316L benchmark.
- Computes exact CA baseline error decomposition for ASM Table 6.5 (304 SS).
- Generates Revision-2 updated figures (with retracted Miner bands removed and grain-level labels).
"""

import csv
import json
import os
import sys
import time
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

REPO_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import pc506_316l_v3_blind_validation as v3

STAGE_DIR = REPO_DIR
RES_DIR = os.path.join(STAGE_DIR, "results")
FIG_DIR = os.path.join(STAGE_DIR, "figures")
os.makedirs(RES_DIR, exist_ok=True)
os.makedirs(FIG_DIR, exist_ok=True)


def run_part_b():
    t0 = time.time()
    ca_summary, va_comp, va_tens, rp02 = v3.run_szlosarek_benchmark()

    def summarize_full_blocks(va_res, mode_label):
        sa = np.array(va_res["sa"])
        sm = np.array(va_res["sm"])
        rows = []
        for blk in (1, 2):
            for st in range(10):
                c0 = (blk - 1) * 1000 + st * 100
                c1 = c0 + 100
                sl_sa = sa[c0:c1]
                sl_sm = sm[c0:c1]
                rows.append({
                    "mode": mode_label,
                    "block": blk,
                    "step_eps_a_pct": round(0.1 * (st + 1), 1),
                    "cycle_start": c0 + 1,
                    "cycle_end": c1,
                    "sa_first_MPa": round(float(sl_sa[0]), 2),
                    "sa_mid_MPa": round(float(sl_sa[49]), 2),
                    "sa_end_MPa": round(float(sl_sa[-1]), 2),
                    "sm_first_MPa": round(float(sl_sm[0]), 2),
                    "sm_mid_MPa": round(float(sl_sm[49]), 2),
                    "sm_end_MPa": round(float(sl_sm[-1]), 2),
                })
        return rows

    fb_rows = (
        summarize_full_blocks(va_comp, "compression_transition")
        + summarize_full_blocks(va_tens, "tension_transition")
    )
    with open(os.path.join(RES_DIR, "v3_full_block_stresses.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(fb_rows[0].keys()))
        w.writeheader()
        w.writerows(fb_rows)

    # ASM Table 6.5 (304 SS) CA Baseline Error Decomposition (exact same setup as v3!)
    preds = v3.run_asm_table65_benchmark()
    poly304 = v3.build_polycrystal(n_grains=48, seed=2026, E_target=195e3)
    p304 = v3.szlosarek_316l_params()
    p304["tau_0"] = 52.0
    p304["G_c"] = 1850.0
    mod304 = v3.StrainControlledCP316L(poly304, p304)

    def get_ca_life(mod, delta_eps_pct):
        eps_a = 0.5 * delta_eps_pct / 100.0
        mod.reset()
        mod.run_strain_transition(0.0, -eps_a, n_steps=8)
        n_run = 40 if delta_eps_pct > 2.0 else 80
        for _ in range(n_run):
            _, _, _, _, dG = mod.run_strain_cycle(eps_a, start_phase="comp", n_sub=16)
        uninit = np.isnan(mod.init_cycle)
        if np.any(uninit):
            rem_G = np.maximum(mod.p["G_c"] - np.max(mod.G_acc[uninit], axis=1), 0.0)
            dG_u = np.maximum(np.max(dG[uninit], axis=1), 1e-12)
            mod.init_cycle[uninit] = mod.cycle_count + rem_G / dG_u
        return float(np.median(mod.init_cycle))

    n_test = get_ca_life(mod304, 4.25)
    p304["G_c"] = p304["G_c"] * (100.0 / n_test)
    mod304 = v3.StrainControlledCP316L(poly304, p304)

    ca_baselines = {}
    for de_pct, n_exp_ca in [(4.25, 100.0), (0.84, 15000.0), (0.87, None), (0.99, None), (1.17, None), (1.40, None)]:
        n50 = get_ca_life(mod304, de_pct)
        ca_baselines[f"{de_pct:.2f}%"] = {
            "delta_eps_pct": de_pct,
            "N50_model_CA": round(n50, 1),
            "N_exp_CA": n_exp_ca,
            "baseline_ratio_model_over_exp": round(n50 / n_exp_ca, 4) if n_exp_ca else None,
        }
        print(f"  [304 CA] de={de_pct:.2f}% -> N50_model={n50:.1f}" + (f" vs N_exp={n_exp_ca:.0f} ({n50/n_exp_ca:.3f}x)" if n_exp_ca else ""))

    decomposed = []
    for row in preds:
        key = f"{row['de2_pct']:.2f}%"
        n2_ca_m = ca_baselines[key]["N50_model_CA"]
        n2_ca_e = ca_baselines[key]["N_exp_CA"]
        rem_m = row["n2_pred"] / n2_ca_m
        rem_e = (row["n2_exp"] / n2_ca_e) if n2_ca_e else None
        seq_ratio = (rem_m / rem_e) if rem_e else None
        decomposed.append({
            **row,
            "N2_model_CA": n2_ca_m,
            "N2_exp_CA": n2_ca_e,
            "rem_frac_model": round(rem_m, 4),
            "rem_frac_exp": round(rem_e, 4) if rem_e else None,
            "pure_sequence_ratio_model_over_exp": round(seq_ratio, 4) if seq_ratio else None,
        })

    out = {
        "opara830_access_status": {
            "doi": "10.25532/OPARA-830",
            "checked_utc": "2026-12-04T19:20Z",
            "status": "HTTP 503 Service Unavailable / /home HTML redirect on opara.zih.tu-dresden.de",
            "note": "Full 2,000-cycle model block histories exported in v3_full_block_stresses.csv for direct overlay once OPARA-830 bitstreams are restored; quantitative comparisons anchored to all published values in Szlosarek et al. (2025/2026), Phil. Mag. 106(7), DOI 10.1080/14786435.2025.2533966."
        },
        "szlosarek_rp02_model_MPa": round(float(rp02), 2),
        "szlosarek_full_blocks": fb_rows,
        "asm_304_Gc_frozen_J_m2": round(float(p304["G_c"]), 2),
        "asm_304_ca_baselines": ca_baselines,
        "asm_304_decomposed_tests": decomposed,
        "elapsed_s": round(time.time() - t0, 2),
    }
    with open(os.path.join(RES_DIR, "v3_full_blocks_and_304_decomposition.json"), "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    return out, va_comp, va_tens


def build_figures(part_a, part_b, va_comp, va_tens):
    plt.rcParams.update({
        "font.size": 9.5,
        "axes.titlesize": 10.2,
        "axes.labelsize": 9.3,
        "legend.fontsize": 7.8,
        "figure.dpi": 180,
    })

    # Figure 1: Converged Stress-Controlled Audit (replaces old pc506_316l_results.png)
    fig, axes = plt.subplots(1, 3, figsize=(14.4, 4.5))
    ex_n50 = part_a["exact_benchmarks_sub32"]["ca290_1600cyc"]["km"]["N50_km"]
    fg = part_a["factored_grid"]

    ax = axes[0]
    tol_labels = ["tol=0.060\n(sub=32)", "tol=0.025\n(sub=32)", "tol=0.010\n(sub=32)", "Exact\n(sub=32)"]
    tol_vals = [
        fg["sub32_tol060"]["CA_290"]["N50_km"],
        fg["sub32_tol025"]["CA_290"]["N50_km"],
        fg["sub32_tol010"]["CA_290"]["N50_km"],
        ex_n50,
    ]
    bars = ax.bar(tol_labels, tol_vals, color=["#94a3b8", "#3b82f6", "#1d4ed8", "#0f766e"],
                  width=0.56, edgecolor="#1e293b", linewidth=0.7)
    ax.axhline(ex_n50, color="#0f766e", linestyle="--", linewidth=1.1, label=f"Exact reference ({ex_n50:.0f} cyc)")
    for b, v in zip(bars, tol_vals):
        ax.text(b.get_x() + b.get_width() / 2, v + 18, f"{v:.0f}", ha="center", va="bottom", fontsize=8.5, fontweight="bold")
    ax.set_ylabel("Median grain energy-crossing $N_{50,\\mathrm{th}}$ [cycles]")
    ax.set_title("(a) Jump-Tolerance Convergence (CA 290 MPa)")
    ax.set_ylim(0, max(tol_vals) * 1.18)
    ax.legend(loc="lower right")
    ax.grid(axis="y", alpha=0.3)

    ax = axes[1]
    c_ref = fg["sub32_tol010"]
    hl_m = c_ref["HiLo_290_250"]["cohort_miner"]
    lh_m = c_ref["LoHi_250_290"]["cohort_miner"]
    ol_m = c_ref["Single_OL_360_250"]
    cats = ["Hi–Lo\n(290→250)\nconverged $D$", "Lo–Hi\n(250→290)\nconverged $D$", "Single OL\n(360→250)\n$N_{50}$ ratio"]
    meds = [hl_m["D_uncensored"]["median"], lh_m["D_uncensored"]["median"], ol_m["N50_ratio_ol_over_ca"]]
    q25s = [hl_m["D_uncensored"]["q25"], lh_m["D_uncensored"]["q25"], ol_m["grain_ratio_uncensored_q25"]]
    q75s = [hl_m["D_uncensored"]["q75"], lh_m["D_uncensored"]["q75"], ol_m["grain_ratio_uncensored_q75"]]
    yerr_lo = [max(0.0, m - lo) for m, lo in zip(meds, q25s)]
    yerr_hi = [max(0.0, hi - m) for m, hi in zip(meds, q75s)]
    ax.axhline(1.0, color="#334155", linestyle="--", linewidth=1.1, label="Linear Miner / Unity ($D=1.0$)")
    ax.bar(cats, meds, yerr=[yerr_lo, yerr_hi], capsize=5, color=["#cbd5e1", "#cbd5e1", "#2563eb"],
           edgecolor="#1e293b", linewidth=0.8, width=0.52)
    for idx, m in enumerate(meds):
        ax.text(idx, m + yerr_hi[idx] + 0.025, f"{m:.3f}", ha="center", va="bottom", fontsize=8.5, fontweight="bold")
    ax.set_ylabel("Converged grain-level Miner sum $D$ / OL ratio")
    ax.set_title("(b) Converged Audit (sub=32, tol=0.01)")
    ax.set_ylim(0.5, 1.45)
    ax.legend(loc="upper left")
    ax.grid(axis="y", alpha=0.3)

    ax = axes[2]
    scheds = ["CA 290", "CA 250", "Single OL", "Random\nBlocks"]
    n10s = [c_ref["CA_290"]["N10_km"], c_ref["CA_250"]["N10_km"], ol_m["km_ol"]["N10_km"], c_ref["RandomBlocks_seed777"]["N10_km"]]
    n50s = [c_ref["CA_290"]["N50_km"], c_ref["CA_250"]["N50_km"], ol_m["km_ol"]["N50_km"], c_ref["RandomBlocks_seed777"]["N50_km"]]
    x = np.arange(len(scheds))
    ax.scatter(x, n50s, s=65, color="#1d4ed8", zorder=4, label="KM Median $N_{50,\\mathrm{th}}$")
    ax.scatter(x, n10s, s=45, marker="v", color="#0f766e", zorder=4, label="KM 10th pct $N_{10,\\mathrm{th}}$")
    for xi, lo, md in zip(x, n10s, n50s):
        ax.plot([xi, xi], [lo, md], color="#64748b", linewidth=2.0, zorder=3)
    ax.set_yscale("log")
    ax.set_xticks(x)
    ax.set_xticklabels(scheds)
    ax.set_ylabel("Grain energy-threshold crossings $N_{g,\\mathrm{th}}$ [cycles]")
    ax.set_title("(c) Grain-Level Threshold Distributions (Not $50\\,\\mu$m $N_i$)")
    ax.legend(loc="lower right")
    ax.grid(True, which="both", alpha=0.25)

    fig.suptitle("PC-506 Revision-2: Converged Stress-Controlled Audit (AISI 316L, $G=120$ Grains, Grain-Level $N_{g,\\mathrm{th}}$)",
                 fontsize=11.3, fontweight="bold", y=1.01)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "pc506_316l_results.png"), bbox_inches="tight")
    plt.close(fig)

    # Figure 2: Updated v3 Blind Validation + Full-Block Stresses + 304 Baseline Decomposition
    fig, axes = plt.subplots(1, 3, figsize=(14.6, 4.5))

    ax = axes[0]
    fb = [r for r in part_b["szlosarek_full_blocks"] if r["mode"] == "compression_transition"]
    b1 = [r for r in fb if r["block"] == 1]
    b2 = [r for r in fb if r["block"] == 2]
    eps_steps = [r["step_eps_a_pct"] for r in b1]
    ax.plot(eps_steps, [r["sa_end_MPa"] for r in b1], "o-", color="#2563eb", linewidth=1.8, label="Model Block 1 (end of step)")
    ax.plot(eps_steps, [r["sa_end_MPa"] for r in b2], "s--", color="#dc2626", linewidth=1.8, label="Model Block 2 (end of step)")
    ax.scatter([0.2, 1.0], [250.0, 444.0], marker="^", s=65, color="#0f766e", zorder=5, label="Szlosarek exp. B1 (0.2%, 1.0%)")
    ax.scatter([0.1, 0.2], [176.0, 300.0], marker="D", s=55, color="#9333ea", zorder=5, label="Szlosarek exp. B2 (0.1%, 0.2%)")
    ax.set_xlabel("Total strain amplitude $\\varepsilon_a$ [%]")
    ax.set_ylabel("Stress amplitude $\\sigma_a$ [MPa]")
    ax.set_title("(a) Szlosarek 316L Full-Block $\\sigma_a$ (B1 & B2)")
    ax.legend(loc="lower right", fontsize=7.4)
    ax.grid(True, alpha=0.3)

    ax = axes[1]
    cyc = np.arange(1, len(va_comp["sm"]) + 1)
    mask = (cyc >= 990) & (cyc <= 1450)
    ax.plot(cyc[mask], np.array(va_comp["sm"])[mask], color="#2563eb", linewidth=1.9, label="Model: Comp. transition")
    ax.plot(cyc[mask], np.array(va_tens["sm"])[mask], color="#dc2626", linestyle="--", linewidth=1.9, label="Model: Tens. transition")
    ax.axhspan(195, 209, xmin=0.0, xmax=0.09, color="#0f766e", alpha=0.25, label="Exp. drop jump (+195 to +209 MPa)")
    ax.axhline(0.0, color="#475569", linewidth=0.8)
    ax.set_xlabel("Cycle number $N$")
    ax.set_ylabel("Mean stress $\\sigma_m$ [MPa]")
    ax.set_title("(b) Blind $\\sigma_m$ Jump & Relaxation (Drop 1.0%→0.1%)")
    ax.legend(loc="upper right", fontsize=7.4)
    ax.grid(True, alpha=0.3)

    ax = axes[2]
    t15 = part_b["asm_304_decomposed_tests"][:5]
    raw_ratios = [t["ratio"] for t in t15]
    seq_ratios = [t["pure_sequence_ratio_model_over_exp"] for t in t15]
    x = np.arange(len(t15))
    w_bar = 0.36
    ax.bar(x - w_bar / 2, raw_ratios, width=w_bar, color="#94a3b8", edgecolor="#1e293b", label="Raw $n_{2,\\mathrm{pred}}/n_{2,\\mathrm{exp}}$")
    ax.bar(x + w_bar / 2, seq_ratios, width=w_bar, color="#0f766e", edgecolor="#1e293b", label="Baseline-normalized sequence ratio")
    ax.axhline(1.0, color="#334155", linestyle="--", linewidth=1.0, label="Unity (exact agreement)")
    ax.set_xticks(x)
    ax.set_xticklabels([f"T{t['test']}\n($n_1$={t['n1']})" for t in t15])
    ax.set_ylabel("Model / Experiment Ratio")
    ax.set_title("(c) ASM 304 SS ($\\Delta\\varepsilon_2=0.84\\%$): Baseline vs. Sequence")
    ax.set_ylim(0, max(max(seq_ratios), 1.35) * 1.18)
    ax.legend(loc="upper right", fontsize=7.4)
    ax.grid(axis="y", alpha=0.3)

    fig.suptitle("PC-506 Revision-2: v3 Strain-Controlled Blind Stress Validation & 304 SS Baseline Decomposition",
                 fontsize=11.3, fontweight="bold", y=1.01)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, "pc506_v3_blind_validation.png"), bbox_inches="tight")
    plt.close(fig)
    print("Saved updated figures to", FIG_DIR)


if __name__ == "__main__":
    with open(os.path.join(RES_DIR, "factored_convergence_and_cohorts.json"), encoding="utf-8") as f:
        part_a = json.load(f)
    part_b, vc, vt = run_part_b()
    build_figures(part_a, part_b, vc, vt)
    print("\nPART B & FIGURES COMPLETE.")
