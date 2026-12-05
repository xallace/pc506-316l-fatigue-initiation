"""
PC-506 Revision-3 Part 2 (Points 3 & 4):
  - Point 3: Export cycle-resolved v3 stresses (4,000 rows: trans_comp & trans_tension,
    Cycles 1-2000), verify exact reversal alignment at Cycles 999-1004, and compute
    reversal-aligned errors (sigma_a, sigma_m, sigma_max, sigma_min) against deposited
    OPARA-830 histories for BOTH Block 1 and Block 2.
  - Point 4: Check ASM Table 6.5 (304 SS) two-step life extrapolation error across all 9 tests
    comparing n_exact_b2 = 60 (original v3), 200, 500, and exact no-extrapolation stepping
    through median crossing. Explicitly limit CA baseline attribution to Tests 1-5.
  - Regenerate both Revision-3 figures with all updated labels and OPARA-830 direct overlay.
"""

import csv
import json
import os
import sys
import time
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

SRC_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_DIR = os.path.dirname(SRC_DIR)
RES_DIR = os.path.join(REPO_DIR, "results")
REV2_RES = RES_DIR
FIG_DIR = os.path.join(REPO_DIR, "figures")
if SRC_DIR not in sys.path:
    sys.path.insert(0, SRC_DIR)

import pc506_316l_v3_blind_validation as v3
os.makedirs(RES_DIR, exist_ok=True)
os.makedirs(FIG_DIR, exist_ok=True)

t0 = time.time()

# ===========================================================================
# POINT 3: Cycle-Resolved v3 Stresses & Reversal-Aligned OPARA-830 Comparison
# ===========================================================================
print("=== POINT 3: Cycle-Resolved v3 Stresses & Reversal-Aligned OPARA-830 Audit ===")
ca_mod_summary, va_comp_mod, va_tens_mod, rp02 = v3.run_szlosarek_benchmark()

# Export cycle-resolved CSV (4,000 rows: Cycles 1..2000 for both modes)
cyc_rows = []
for mode_label, res in [("compression_transition", va_comp_mod), ("tension_transition", va_tens_mod)]:
    for i in range(2000):
        cyc = i + 1
        blk = 1 if cyc <= 1000 else 2
        step_idx = ((cyc - 1) % 1000) // 100
        eps_a_pct = round(0.1 * (step_idx + 1), 1)
        cyc_rows.append({
            "mode": mode_label,
            "cycle": cyc,
            "block": blk,
            "eps_a_pct": eps_a_pct,
            "sigma_max_MPa": round(float(res["smax"][i]), 3),
            "sigma_min_MPa": round(float(res["smin"][i]), 3),
            "sigma_a_MPa": round(float(res["sa"][i]), 3),
            "sigma_m_MPa": round(float(res["sm"][i]), 3),
        })

csv_path = os.path.join(RES_DIR, "v3_cycle_resolved_stresses.csv")
with open(csv_path, "w", newline="", encoding="utf-8") as f:
    w = csv.DictWriter(f, fieldnames=list(cyc_rows[0].keys()))
    w.writeheader()
    w.writerows(cyc_rows)
print(f"Exported {len(cyc_rows)} rows to {csv_path}")

# Load deposited OPARA-830 summary and score reversal-aligned errors for Block 1 & Block 2
df_opara = pd.read_csv(os.environ.get("OPARA830_SUMMARY_CSV", os.path.join(REPO_DIR, "opara830_cycle_summary.csv.gz")))
va_comp_exp = df_opara[df_opara["file"].str.contains("trans_comp", case=False)].sort_values("cycle").reset_index(drop=True)
va_tens_exp = df_opara[df_opara["file"].str.contains("trans_tension", case=False)].sort_values("cycle").reset_index(drop=True)

def reversal_aligned_errors(exp_df, mod_res, mode_label):
    e2k = exp_df[exp_df["cycle"] <= 2000].sort_values("cycle")
    cyc = e2k["cycle"].values.astype(int)
    idx = cyc - 1

    # Print Cycles 999-1004 alignment check
    print(f"\n  Reversal alignment check ({mode_label}, Cycles 999-1004):")
    align_rows = []
    for c_chk in range(999, 1005):
        er = e2k[e2k["cycle"] == c_chk].iloc[0]
        mi = c_chk - 1
        row_a = {
            "cycle": c_chk,
            "exp_smax": round(float(er["sigma_max_MPa"]), 2),
            "exp_smin": round(float(er["sigma_min_MPa"]), 2),
            "exp_sa": round(float(er["sigma_a_MPa"]), 2),
            "exp_sm": round(float(er["sigma_m_MPa"]), 2),
            "mod_smax": round(float(mod_res["smax"][mi]), 2),
            "mod_smin": round(float(mod_res["smin"][mi]), 2),
            "mod_sa": round(float(mod_res["sa"][mi]), 2),
            "mod_sm": round(float(mod_res["sm"][mi]), 2),
        }
        align_rows.append(row_a)
        print(f"    Cyc {c_chk}: Exp(sa={row_a['exp_sa']:5.1f}, sm={row_a['exp_sm']:+6.1f}) | "
              f"Mod(sa={row_a['mod_sa']:5.1f}, sm={row_a['mod_sm']:+6.1f})")

    def block_metrics(mask):
        out = {}
        for col_e, key_m in [
            ("sigma_a_MPa", "sa"),
            ("sigma_m_MPa", "sm"),
            ("sigma_max_MPa", "smax"),
            ("sigma_min_MPa", "smin"),
        ]:
            diff = np.array(mod_res[key_m])[idx][mask] - e2k[col_e].values[mask]
            out[key_m] = {
                "rmse_MPa": round(float(np.sqrt(np.mean(diff ** 2))), 2),
                "mae_MPa": round(float(np.mean(np.abs(diff))), 2),
                "bias_MPa": round(float(np.mean(diff)), 2),
            }
        return out

    b1 = cyc <= 1000
    b2 = cyc > 1000
    relax = (cyc >= 1001) & (cyc <= 1400)
    all2k = cyc <= 2000

    return {
        "mode": mode_label,
        "alignment_cycles_999_1004": align_rows,
        "block1_cycles_1_1000": block_metrics(b1),
        "block2_cycles_1001_2000": block_metrics(b2),
        "relaxation_window_1001_1400": block_metrics(relax),
        "all_2000_cycles": block_metrics(all2k),
    }, cyc, e2k

opara_comp_err, cyc_c, e2k_c = reversal_aligned_errors(va_comp_exp, va_comp_mod, "compression_transition")
opara_tens_err, cyc_t, e2k_t = reversal_aligned_errors(va_tens_exp, va_tens_mod, "tension_transition")

opara_out = {
    "source_dataset": {
        "name": "OPARA-830: Variable total strain amplitude loading of 316L",
        "doi": "10.25532/OPARA-830",
        "license": "CC BY-NC-SA 4.0",
        "reversal_pairing_convention": "Cycle N pairs reversal N and reversal N+0.5 from *_peaks.txt; verified against hysteresis files to 1.0-1.8 MPa median sigma_a agreement."
    },
    "compression_transition": opara_comp_err,
    "tension_transition": opara_tens_err,
}
with open(os.path.join(RES_DIR, "opara830_reversal_aligned_errors.json"), "w", encoding="utf-8") as f:
    json.dump(opara_out, f, indent=2)


# ===========================================================================
# POINT 4: ASM Table 6.5 (304 SS) Two-Step Life Extrapolation Check
# ===========================================================================
print("\n=== POINT 4: ASM Table 6.5 (304 SS) Two-Step Life Extrapolation Audit ===")
poly304 = v3.build_polycrystal(n_grains=48, seed=2026, E_target=195e3)
p304 = v3.szlosarek_316l_params()
p304["tau_0"] = 52.0
p304["G_c"] = 1850.0
mod304 = v3.StrainControlledCP316L(poly304, p304)

def get_ca_life_304(mod, delta_eps_pct, exact_to_n50=False):
    eps_a = 0.5 * delta_eps_pct / 100.0
    mod.reset()
    mod.run_strain_transition(0.0, -eps_a, n_steps=8)
    if exact_to_n50:
        for _ in range(4000):
            mod.run_strain_cycle(eps_a, start_phase="comp", n_sub=16)
            if np.mean(~np.isnan(mod.init_cycle)) >= 0.52:
                break
        return float(np.nanmedian(mod.init_cycle)) if np.mean(~np.isnan(mod.init_cycle)) >= 0.5 else None
    n_run = 40 if delta_eps_pct > 2.0 else 80
    for _ in range(n_run):
        _, _, _, _, dG = mod.run_strain_cycle(eps_a, start_phase="comp", n_sub=16)
    uninit = np.isnan(mod.init_cycle)
    if np.any(uninit):
        rem_G = np.maximum(mod.p["G_c"] - np.max(mod.G_acc[uninit], axis=1), 0.0)
        dG_u = np.maximum(np.max(dG[uninit], axis=1), 1e-12)
        mod.init_cycle[uninit] = mod.cycle_count + rem_G / dG_u
    return float(np.median(mod.init_cycle))

n_test = get_ca_life_304(mod304, 4.25)
p304["G_c"] = p304["G_c"] * (100.0 / n_test)
mod304 = v3.StrainControlledCP316L(poly304, p304)

# Also check exact no-extrapolation CA 0.84% baseline!
n_ca_084_extrap = get_ca_life_304(mod304, 0.84, exact_to_n50=False)
n_ca_084_exact = get_ca_life_304(mod304, 0.84, exact_to_n50=True)
print(f"  304 CA 0.84% baseline: 80-cyc extrap={n_ca_084_extrap:.1f} vs exact no-extrap={n_ca_084_exact:.1f} "
      f"(diff={100*(n_ca_084_extrap - n_ca_084_exact)/n_ca_084_exact:+.2f}%)")

table65 = [
    (1, 10, 0.84, 9461, 15000.0),
    (2, 22, 0.84, 7812, 15000.0),
    (3, 25, 0.84, 14440, 15000.0),
    (4, 35, 0.84, 9645, 15000.0),
    (5, 46, 0.84, 7120, 15000.0),
    (6, 70, 0.87, 5481, None),
    (7, 10, 0.99, 5438, None),
    (8, 35, 1.17, 1899, None),
    (9, 70, 1.40, 576, None),
]

eps1_a = 0.5 * 4.25 / 100.0
extrap_rows = []
for tid, n1, de2, n2_exp, n2_ca_exp in table65:
    eps2_a = 0.5 * de2 / 100.0
    mod304.reset()
    mod304.run_strain_transition(0.0, -eps1_a, n_steps=8)
    for _ in range(n1):
        mod304.run_strain_cycle(eps1_a, start_phase="comp", n_sub=16)
    mod304.run_strain_transition(-eps1_a, -eps2_a, n_steps=8)

    preds_by_horizon = {}
    for c2 in range(1, 3501):
        _, _, _, _, dG2 = mod304.run_strain_cycle(eps2_a, start_phase="comp", n_sub=16)
        if c2 in (60, 200, 500):
            ic = mod304.init_cycle.copy()
            uninit = np.isnan(ic)
            if np.any(uninit):
                rem_G = np.maximum(mod304.p["G_c"] - np.max(mod304.G_acc[uninit], axis=1), 0.0)
                dG_u = np.maximum(np.max(dG2[uninit], axis=1), 1e-12)
                ic[uninit] = mod304.cycle_count + rem_G / dG_u
            preds_by_horizon[f"extrap_{c2}"] = round(max(float(np.median(ic)) - n1, 1.0), 1)
        if np.mean(~np.isnan(mod304.init_cycle)) >= 0.52:
            # Record exact median crossing (no extrapolation!)
            crossed = np.sort(mod304.init_cycle[~np.isnan(mod304.init_cycle)])
            # Exact KM median for n=48 is index 23 (24th crossing)
            n2_exact = float(crossed[23]) - n1
            preds_by_horizon["exact_no_extrap"] = round(max(n2_exact, 1.0), 1)
            break

    n_ex = preds_by_horizon["exact_no_extrap"]
    err60 = 100.0 * (preds_by_horizon["extrap_60"] - n_ex) / n_ex
    # Limit baseline-normalized ratio strictly to Tests 1-5 (where n2_ca_exp=15000 is tabulated!)
    if n2_ca_exp is not None:
        rem_m_exact = n_ex / n_ca_084_exact
        rem_e = n2_exp / n2_ca_exp
        seq_ratio_exact = round(rem_m_exact / rem_e, 4)
    else:
        rem_m_exact = rem_e = seq_ratio_exact = None

    row = {
        "test": tid, "n1": n1, "de2_pct": de2, "n2_exp_failure": n2_exp,
        "n2_ca_exp_tabulated": n2_ca_exp,
        "n2_pred_extrap60": preds_by_horizon["extrap_60"],
        "n2_pred_extrap200": preds_by_horizon.get("extrap_200"),
        "n2_pred_extrap500": preds_by_horizon.get("extrap_500"),
        "n2_pred_exact_no_extrap": n_ex,
        "extrap60_err_vs_exact_pct": round(err60, 2),
        "raw_ratio_exact_over_exp": round(n_ex / n2_exp, 4),
        "baseline_normalized_seq_ratio_tests1_5_only": seq_ratio_exact,
    }
    extrap_rows.append(row)
    print(f"  T{tid} (n1={n1:2d}, de2={de2:.2f}%): extrap60={row['n2_pred_extrap60']:6.1f} | "
          f"exact={n_ex:6.1f} (err60={err60:+5.2f}%) | exp={n2_exp:5d} | raw={row['raw_ratio_exact_over_exp']:.3f}x"
          + (f" | norm_seq={seq_ratio_exact:.3f}x" if seq_ratio_exact else " | [no CA ref]"))

asm_out = {
    "source": {
        "citation": "S. S. Manson & G. R. Halford, Fatigue and Durability of Structural Materials (ASM International, 2006), Ch. 6, Table 6.5, p. 150",
        "doi": "10.31399/asm.tb.fdsm.t69870123",
        "material": "Annealed AISI 304 stainless steel, room temperature air, total-strain control",
        "experimental_endpoint": "Macroscopic specimen total failure life n2 (cycles to failure), distinct from simulated grain-level energy-threshold crossing N_g,th."
    },
    "Gc_frozen_J_m2": round(float(p304["G_c"]), 2),
    "ca_084pct_baseline": {
        "N_exp_tabulated": 15000.0,
        "N50_model_extrap80": round(n_ca_084_extrap, 1),
        "N50_model_exact_no_extrap": round(n_ca_084_exact, 1),
        "baseline_ratio_exact_over_exp": round(n_ca_084_exact / 15000.0, 4),
        "scope_note": "Quantitative CA-baseline attribution is restricted strictly to Tests 1-5 (de2=0.84%), where N2_exp=15,000 is explicitly tabulated in ASM Ch. 6. Tests 6-9 (0.87%-1.40%) lack tabulated CA reference lives in Table 6.5 and are not decomposed."
    },
    "tests": extrap_rows,
}
with open(os.path.join(RES_DIR, "asm304_extrapolation_audit.json"), "w", encoding="utf-8") as f:
    json.dump(asm_out, f, indent=2)


# ===========================================================================
# REGENERATE REVISION-3 FIGURES
# ===========================================================================
with open(os.path.join(RES_DIR, "rev3_exact_and_joint_refinement.json")) as f:
    p1 = json.load(f)
with open(os.path.join(REV2_RES, "factored_convergence_and_cohorts.json")) as f:
    p2_old = json.load(f)

plt.rcParams.update({"font.size": 9.3, "axes.titlesize": 10.1, "legend.fontsize": 7.5, "figure.dpi": 180})

# Figure 1: Exact No-Jump vs. Jumped Convergence + Both Overload Waveforms
fig, axes = plt.subplots(1, 3, figsize=(14.6, 4.5))

ax = axes[0]
ex_m = p1["exact_no_jump_through_N50_sub32"]
fg = p2_old["factored_grid"]
j64 = p1["joint_refinement_and_tensile_ol"]["sub64_tol010"]
labels_a = ["CA 290", "Hi–Lo\n(290→250)", "CA 250", "FR OL\n(±360)", "TO OL\n(+360)"]
v_exact = [ex_m["CA_290"]["km"]["N50_km"], ex_m["HiLo_290_250"]["km"]["N50_km"],
           ex_m["CA_250"]["km"]["N50_km"], ex_m["FullyReversed_OL_360_250"]["km"]["N50_km"],
           ex_m["TensileOnly_OL_360_250"]["km"]["N50_km"]]
v_s32 = [fg["sub32_tol010"]["CA_290"]["N50_km"], fg["sub32_tol010"]["HiLo_290_250"]["km"]["N50_km"],
         fg["sub32_tol010"]["CA_250"]["N50_km"], fg["sub32_tol010"]["Single_OL_360_250"]["km_ol"]["N50_km"],
         p1["joint_refinement_and_tensile_ol"]["sub32_tol010_tensile_ol_only"]["km_tensile_only_ol"]["N50_km"]]
v_s64 = [j64["CA_290"]["N50_km"], j64["HiLo_290_250"]["km"]["N50_km"],
         j64["CA_250"]["N50_km"], j64["FullyReversed_OL_360_250"]["km"]["N50_km"],
         j64["TensileOnly_OL_360_250"]["km"]["N50_km"]]
x = np.arange(len(labels_a))
w = 0.26
ax.bar(x - w, v_exact, width=w, color="#0f766e", edgecolor="#1e293b", label="Exact no-jump (sub=32)")
ax.bar(x,     v_s32,   width=w, color="#2563eb", edgecolor="#1e293b", label="Jumped (sub=32, tol=0.01)")
ax.bar(x + w, v_s64,   width=w, color="#7c3aed", edgecolor="#1e293b", label="Joint refined (sub=64, tol=0.01)")
ax.set_yscale("log")
ax.set_xticks(x)
ax.set_xticklabels(labels_a)
ax.set_ylabel("Median grain energy-crossing $N_{50,\\mathrm{th}}$ [cycles]")
ax.set_title("(a) Exact No-Jump vs. Jumped $N_{50,\\mathrm{th}}$")
ax.legend(loc="lower right", fontsize=7.0)
ax.grid(True, which="both", axis="y", alpha=0.25)

ax = axes[1]
cats = ["Hi–Lo\n(sub64,tol01)", "Lo–Hi\n(sub64,tol01)", "FR ±360 OL\n(exact)", "TO +360 OL\n(exact)"]
vals = [j64["HiLo_290_250"]["miner"]["D_uncensored_median"],
        j64["LoHi_250_290"]["miner"]["D_uncensored_median"],
        ex_m["FullyReversed_OL_360_250"]["N50_ratio_vs_exact_CA250"],
        ex_m["TensileOnly_OL_360_250"]["N50_ratio_vs_exact_CA250"]]
ax.axhline(1.0, color="#334155", linestyle="--", linewidth=1.1, label="Unity ($D=1.0$)")
bars = ax.bar(cats, vals, color=["#94a3b8", "#94a3b8", "#2563eb", "#0f766e"], edgecolor="#1e293b", width=0.52)
for b, v in zip(bars, vals):
    ax.text(b.get_x() + b.get_width() / 2, v + 0.015, f"{v:.3f}", ha="center", va="bottom", fontsize=8.5, fontweight="bold")
ax.set_ylabel("Grain-level Miner $D$ / $N_{50}$ ratio")
ax.set_title("(b) Converged $D$ & Both OL Waveforms")
ax.set_ylim(0.8, 1.18)
ax.legend(loc="upper right")
ax.grid(axis="y", alpha=0.3)

ax = axes[2]
# Setting-dependent spread of CA250 N50 across all settings
s_labels = ["Exact\n(sub32)", "sub32\ntol010", "sub64\ntol010", "sub32\ntol025", "sub64\ntol025", "sub32\ntol060"]
s_vals = [ex_m["CA_250"]["km"]["N50_km"], fg["sub32_tol010"]["CA_250"]["N50_km"],
          j64["CA_250"]["N50_km"], fg["sub32_tol025"]["CA_250"]["N50_km"],
          fg["sub64_tol025"]["CA_250"]["N50_km"], fg["sub32_tol060"]["CA_250"]["N50_km"]]
ax.plot(range(len(s_labels)), s_vals, "o-", color="#1d4ed8", linewidth=1.8, markersize=6)
ax.axhline(ex_m["CA_250"]["km"]["N50_km"], color="#0f766e", linestyle="--", linewidth=1.0, label=f"Exact no-jump ({ex_m['CA_250']['km']['N50_km']:.0f})")
ax.set_xticks(range(len(s_labels)))
ax.set_xticklabels(s_labels, fontsize=8.0)
ax.set_ylabel("CA 250 MPa $N_{50,\\mathrm{th}}$ [cycles]")
ax.set_title("(c) Setting-Dependent Spread at 250 MPa")
ax.legend(loc="upper left")
ax.grid(True, alpha=0.3)

fig.suptitle("PC-506 Revision-3: Exact No-Jump Benchmarks, Joint Refinement & Overload Waveforms (Grain-Level $N_{g,\\mathrm{th}}$)",
             fontsize=11.0, fontweight="bold", y=1.01)
fig.tight_layout()
fig.savefig(os.path.join(FIG_DIR, "pc506_316l_results.png"), bbox_inches="tight")
plt.close(fig)

# Figure 2: Direct Reversal-Aligned OPARA-830 Overlay + ASM 304 Tests 1-5 Exact Decomposition
fig, axes = plt.subplots(1, 3, figsize=(14.8, 4.5))

ax = axes[0]
ax.plot(cyc_c, e2k_c["sigma_a_MPa"].values, color="#0f172a", linewidth=1.15, alpha=0.85, label="OPARA-830 Exp. (trans_comp)")
ax.plot(cyc_c, np.array(va_comp_mod["sa"])[:2000], color="#2563eb", linewidth=1.3, linestyle="--",
        label=f"Blind v3 (B1={opara_comp_err['block1_cycles_1_1000']['sa']['rmse_MPa']:.1f}, B2={opara_comp_err['block2_cycles_1001_2000']['sa']['rmse_MPa']:.1f} MPa)")
ax.axvline(1000.5, color="#94a3b8", linestyle=":", linewidth=1.0)
ax.set_xlabel("Cycle number $N$")
ax.set_ylabel("Stress amplitude $\\sigma_a$ [MPa]")
ax.set_title("(a) Reversal-Aligned OPARA-830 $\\sigma_a(N)$")
ax.legend(loc="lower right", fontsize=7.0)
ax.grid(True, alpha=0.28)

ax = axes[1]
mc = (cyc_c >= 990) & (cyc_c <= 1450)
mt = (cyc_t >= 990) & (cyc_t <= 1450)
ax.plot(cyc_c[mc], e2k_c["sigma_m_MPa"].values[mc], color="#0f172a", linewidth=1.5, label="OPARA-830 (Comp. trans.)")
ax.plot(cyc_c[mc], np.array(va_comp_mod["sm"])[:2000][mc], color="#2563eb", linewidth=1.5, linestyle="--", label="Blind v3 (Comp. trans.)")
ax.plot(cyc_t[mt], e2k_t["sigma_m_MPa"].values[mt], color="#7f1d1d", linewidth=1.5, label="OPARA-830 (Tens. trans.)")
ax.plot(cyc_t[mt], np.array(va_tens_mod["sm"])[:2000][mt], color="#ef4444", linewidth=1.5, linestyle="--", label="Blind v3 (Tens. trans.)")
ax.axhline(0.0, color="#64748b", linewidth=0.8)
ax.set_xlabel("Cycle number $N$")
ax.set_ylabel("Mean stress $\\sigma_m$ [MPa]")
ax.set_title("(b) Reversal-Aligned OPARA-830 $\\sigma_m(N)$")
ax.legend(loc="upper right", fontsize=7.0)
ax.grid(True, alpha=0.28)

ax = axes[2]
t15 = extrap_rows[:5]
raw_r = [r["raw_ratio_exact_over_exp"] for r in t15]
seq_r = [r["baseline_normalized_seq_ratio_tests1_5_only"] for r in t15]
x = np.arange(5)
w_b = 0.36
ax.bar(x - w_b / 2, raw_r, width=w_b, color="#94a3b8", edgecolor="#1e293b", label="Raw exact $n_{2,\\mathrm{pred}}/n_{2,\\mathrm{exp}}$")
ax.bar(x + w_b / 2, seq_r, width=w_b, color="#0f766e", edgecolor="#1e293b", label="CA-baseline-normalized (Tests 1–5 only)")
ax.axhline(1.0, color="#334155", linestyle="--", linewidth=1.0, label="Unity")
ax.set_xticks(x)
ax.set_xticklabels([f"T{r['test']}\n($n_1$={r['n1']})" for r in t15])
ax.set_ylabel("Model / Experiment Ratio")
ax.set_title("(c) ASM Table 6.5 (304 SS, Tests 1–5 Only)")
ax.set_ylim(0, max(max(seq_r), 1.45) * 1.18)
ax.legend(loc="upper right", fontsize=6.9)
ax.grid(axis="y", alpha=0.3)

fig.suptitle("PC-506 Revision-3: Direct OPARA-830 Reversal Overlay & ASM 304 Exact Extrapolation Audit",
             fontsize=11.0, fontweight="bold", y=1.01)
fig.tight_layout()
fig.savefig(os.path.join(FIG_DIR, "pc506_v3_blind_validation.png"), bbox_inches="tight")
plt.close(fig)

print(f"\nPART 2 & FIGURES COMPLETE in {time.time() - t0:.1f}s.")
