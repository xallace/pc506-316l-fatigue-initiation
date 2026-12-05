"""
PC-506 Revision-4 figures, drawn only from committed Revision-4 outputs:
  figures/pc506_316l_results.png        <- results/rev4_overload_and_paired.json, results/overload_waveforms_rev4.csv
  figures/pc506_v3_blind_validation.png <- results/v3_reversal_stresses_rev4.csv,
                                           results/opara830_reversal_errors_rev4.json,
                                           results/asm304_fullcohort_rev4.json
"""

import csv
import json
import os

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

REPO_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(REPO_DIR, "results")
FIG = os.path.join(REPO_DIR, "figures")

INK = "#191919"
MUTED = "#6b6b6b"
GRID = "#e6e6e6"
C1, C2, C3 = "#257de0", "#f47230", "#00b894"   # categorical slots 1-3 (validated, light surface)
SETTINGS = [("exact_sub32", "exact, n_sub=32, no jump", C1, ""),
            ("sub32_tol010", "n_sub=32, jump_tol=0.010", C2, "//"),
            ("sub64_tol010", "n_sub=64, jump_tol=0.010", C3, "\\\\")]

plt.rcParams.update({"font.size": 9, "axes.titlesize": 10, "legend.fontsize": 7.5, "figure.dpi": 170,
                     "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK,
                     "axes.spines.top": False, "axes.spines.right": False})


def load(name):
    with open(os.path.join(RES, name), encoding="utf-8") as f:
        return json.load(f)


def read_csv(name):
    with open(os.path.join(RES, name), encoding="utf-8") as f:
        return list(csv.DictReader(f))


def fig_stress_controlled():
    d = load("rev4_overload_and_paired.json")
    wf = read_csv("overload_waveforms_rev4.csv")
    fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.6))

    # (a) applied histories, cycles 1-2, n_sub = 32
    ax = axes[0]
    for sch, lab, col, ls in [("FR_OL_pm360_then_250", "fully reversed ±360 (R = −1)", C1, "-"),
                              ("TO_OL_0_360_0_then_250", "tensile-only 0→+360→0 (R = 0), Rev-4", C2, "-"),
                              ("R0_meanphase_rev3_then_250", "Rev-3 run: 180 ± 180, starts at mean", C3, "--")]:
        rows = [r for r in wf if r["schedule"] == sch and r["n_substeps"] == "32"]
        t = [float(r["t_model_s"]) for r in rows]
        s = [float(r["sigma_applied_MPa"]) for r in rows]
        ax.plot(t, s, ls, color=col, lw=2, marker="o", ms=3, label=lab)
    ax.axhline(0, color=MUTED, lw=0.8)
    ax.axvline(1.0, color=MUTED, lw=0.8, ls=":")
    ax.text(0.5, -395, "cycle 1 (overload)", ha="center", color=INK, fontsize=8)
    ax.text(1.5, -395, "cycle 2 (±250)", ha="center", color=INK, fontsize=8)
    ax.set_xlabel("model time t [s] (period 1 s, sample at (k + 0.5)/32)")
    ax.set_ylabel("applied stress σ [MPa]")
    ax.set_ylim(-420, 420)
    ax.set_title("(a) Applied overload histories, n_sub = 32")
    ax.legend(loc="upper right", fontsize=7, frameon=False)
    ax.grid(True, color=GRID, lw=0.6)

    # (b) N50 per schedule and setting
    ax = axes[1]
    sch = [("CA_290", "CA 290"), ("CA_250", "CA 250"), ("HiLo_290x302_250", "Hi–Lo"),
           ("LoHi_250x6729_290", "Lo–Hi"), ("FR_OL_pm360_then_250", "FR OL"),
           ("TO_OL_0_360_0_then_250", "TO OL"), ("R0_meanphase_rev3_then_250", "Rev-3 R0")]
    x = np.arange(len(sch))
    w = 0.26
    for i, (tag, lab, col, hatch) in enumerate(SETTINGS):
        vals = [d["results"][tag]["N50_km"][s] or np.nan for s, _ in sch]
        ax.bar(x + (i - 1) * w, vals, width=w - 0.02, color=col, hatch=hatch, edgecolor="white", lw=0.5,
               label=lab)
    ax.set_xticks(x)
    ax.set_xticklabels([l for _, l in sch], fontsize=8)
    ax.set_ylabel("KM N50 of grain energy crossings [cycles]")
    ax.set_title("(b) Full-cohort N50 (G = 120) by setting")
    ax.set_ylim(0, 10000)
    ax.legend(loc="upper left", frameon=False)
    ax.grid(True, axis="y", color=GRID, lw=0.6)

    # (c) paired effects on the matched cohort
    ax = axes[2]
    eff = [("D_HiLo", "Hi–Lo D"), ("D_LoHi", "Lo–Hi D"), ("ratio_FR_OL", "FR OL\nN_OL/N_CA"),
           ("ratio_TO_OL", "TO OL\nN_OL/N_CA")]
    pe = d["paired_effects_matched_cohort"]
    for j, (key, lab) in enumerate(eff):
        for i, (tag, _, col, _) in enumerate(SETTINGS):
            st = pe[key]["by_setting"][tag]
            if st["median"] is None:
                continue
            xp = j + (i - 1) * 0.24
            ax.vlines(xp, st["min"], st["max"], color=col, lw=1)
            ax.add_patch(plt.Rectangle((xp - 0.08, st["q25"]), 0.16, st["q75"] - st["q25"], facecolor=col,
                                       edgecolor="white", alpha=0.85))
            ax.plot([xp - 0.1, xp + 0.1], [st["median"]] * 2, color=INK, lw=2)
    ax.axhline(1.0, color=INK, lw=1, ls="--")
    ax.set_xticks(range(len(eff)))
    ax.set_xticklabels([f"{lab}\n(n = {pe[k]['n_matched']})" for k, lab in eff], fontsize=8)
    ax.set_ylabel("per-grain effect (median, IQR box, range)")
    ax.set_title("(c) Paired effects on matched uncensored grains")
    handles = [plt.Rectangle((0, 0), 1, 1, color=c) for _, _, c, _ in SETTINGS]
    ax.set_ylim(0.6, 1.55)
    ax.legend(handles, [l for _, l, _, _ in SETTINGS], loc="upper left", frameon=False)
    ax.grid(True, axis="y", color=GRID, lw=0.6)

    fig.suptitle("PC-506 Revision-4: stress-controlled SVE, grain-level energy crossings N_g,th (not specimen "
                 "initiation lives)", fontsize=10.5, y=1.02)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "pc506_316l_results.png"), bbox_inches="tight")
    plt.close(fig)


def fig_strain_controlled():
    rows = read_csv("v3_reversal_stresses_rev4.csv")
    err = load("opara830_reversal_errors_rev4.json")
    asm = load("asm304_fullcohort_rev4.json")
    fig, axes = plt.subplots(1, 3, figsize=(15.0, 4.6))

    def series(mode, col):
        r = [x for x in rows if x["mode"] == mode]
        return np.array([int(x["cycle"]) for x in r]), np.array([float(x[col]) for x in r])

    ax = axes[0]
    n, e = series("compression_transition", "exp_sigma_a_MPa")
    _, m = series("compression_transition", "model_sigma_a_rev_MPa")
    w = err["modes"]["compression_transition"]["windows"]
    ax.plot(n, e, color=INK, lw=1.2, label="OPARA-830 trans_comp (reversals N, N+0.5)")
    ax.plot(n, m, color=C1, lw=1.6, ls="--",
            label=f"v3 model at the same reversals (RMSE B1 {w['block1_cycles_1_1000']['amplitude_reversal']['rmse_MPa']:.1f}, "
                  f"B2 {w['block2_cycles_1001_2000']['amplitude_reversal']['rmse_MPa']:.1f} MPa)")
    ax.axvline(1000.5, color=MUTED, ls=":", lw=1)
    ax.set_xlabel("cycle N")
    ax.set_ylabel("stress amplitude σa [MPa]")
    ax.set_title("(a) σa at corresponding strain reversals")
    ax.set_ylim(150, 600)
    ax.legend(loc="upper left", fontsize=7, frameon=False)
    ax.grid(True, color=GRID, lw=0.6)

    ax = axes[1]
    for mode, lab, col_m in [("compression_transition", "trans_comp", C1), ("tension_transition", "trans_tension", C2)]:
        n, e = series(mode, "exp_sigma_m_MPa")
        _, m = series(mode, "model_sigma_m_rev_MPa")
        k = (n >= 990) & (n <= 1450)
        ax.plot(n[k], e[k], color=INK, lw=1.4, ls="-" if mode.startswith("comp") else "-.",
                label=f"OPARA-830 {lab}")
        ax.plot(n[k], m[k], color=col_m, lw=1.8, ls="--", label=f"v3 model {lab}")
    ax.axhline(0, color=MUTED, lw=0.8)
    ax.axvspan(1001, 1400, color="#f2f2f2", zorder=0)
    ax.set_xlabel("cycle N")
    ax.set_ylabel("mean stress σm [MPa]")
    ax.set_title("(b) σm relaxation, window 1001–1400 shaded")
    ax.legend(loc="upper right", fontsize=7, frameon=False)
    ax.grid(True, color=GRID, lw=0.6)

    ax = axes[2]
    t = asm["tests"]
    x = np.arange(len(t))
    raw = [r["raw_ratio_pred_over_exp"]["exact"]["t24_km50"] for r in t]
    nrm = [r["normalized_ratio_tests1_5"]["exact"]["t24_km50"] if r["normalized_ratio_tests1_5"] else np.nan
           for r in t]
    ax.bar(x - 0.19, raw, width=0.36, color=C1, edgecolor="white", label="raw n2,pred / n2,exp (all 9)")
    ax.bar(x + 0.19, nrm, width=0.36, color=C2, hatch="//", edgecolor="white",
           label="CA-baseline-normalized (Tests 1–5 only)")
    ax.axhline(1.0, color=INK, ls="--", lw=1)
    ax.set_xticks(x)
    ax.set_xticklabels([f"T{r['test']}\n{r['delta_eps2_pct']:.2f}%" for r in t], fontsize=8)
    ax.set_ylabel("ratio (KM 50th percentile, rank 24 of 48)")
    ax.set_title("(c) ASM Table 6.5, 304 SS: exact stepping")
    ax.legend(loc="upper right", fontsize=7, frameon=False)
    ax.grid(True, axis="y", color=GRID, lw=0.6)

    fig.suptitle("PC-506 Revision-4: v3 strain-controlled SVE vs. OPARA-830 reversals and ASM 304 two-step tests",
                 fontsize=10.5, y=1.02)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "pc506_v3_blind_validation.png"), bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    fig_stress_controlled()
    fig_strain_controlled()
    print("figures written")
