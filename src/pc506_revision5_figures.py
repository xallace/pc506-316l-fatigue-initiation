"""
PC-506 Revision-5 figures, drawn only from committed Revision-5 (and unchanged Revision-4) outputs:
  figures/pc506_316l_results.png        <- results/rev5_refinement_horizons.json
  figures/pc506_v3_blind_validation.png <- results/rev5_time_basis_opara830.json,
                                           results/v3_reversal_stresses_rev5.csv,
                                           results/asm304_fullcohort_rev4.json,
                                           results/asm_table65_source_check_rev5.json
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
C1, C2, C3, C4 = "#257de0", "#f47230", "#00b894", "#8e5cd9"   # categorical slots 1-4
EFF = [("D_HiLo", "Hi–Lo D (R1)"), ("D_LoHi", "Lo–Hi D (R2)"), ("R_FR_OL", "FR OL ratio (R3)"),
       ("R_TO_OL", "TO OL ratio (R4)")]

plt.rcParams.update({"font.size": 9, "axes.titlesize": 10, "legend.fontsize": 7.5, "figure.dpi": 170,
                     "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK,
                     "axes.spines.top": False, "axes.spines.right": False})


def load(name):
    with open(os.path.join(RES, name), encoding="utf-8") as f:
        return json.load(f)


def read_csv(name):
    with open(os.path.join(RES, name), encoding="utf-8") as f:
        return list(csv.DictReader(f))


def boxes(ax, fam_entry, settings, labels, colors, title):
    """matched medians, IQR boxes and ranges of one family at one horizon"""
    eff = fam_entry["effects"]
    k = len(settings)
    w = 0.8 / k
    for j, (key, _) in enumerate(EFF):
        for i, s in enumerate(settings):
            st = eff[key]["by_setting"][s]["matched"]
            if st["median"] is None:
                continue
            xp = j + (i - (k - 1) / 2) * w
            ax.add_patch(plt.Rectangle((xp - 0.35 * w, st["q25"]), 0.7 * w, st["q75"] - st["q25"], facecolor=colors[i],
                                       edgecolor="white", alpha=0.85))
            ax.plot([xp - 0.42 * w, xp + 0.42 * w], [st["median"]] * 2, color=INK, lw=2)
    ax.axhline(1.0, color=INK, lw=1, ls="--")
    ax.set_xticks(range(len(EFF)))
    ax.set_xticklabels([f"{lab}\n(n = {eff[k_]['n_matched']})" for k_, lab in EFF], fontsize=7.5)
    ax.set_xlim(-0.6, len(EFF) - 0.4)
    ax.set_ylabel("per-grain effect, matched grains (median, IQR box)")
    ax.set_title(title)
    handles = [plt.Rectangle((0, 0), 1, 1, color=c) for c in colors]
    ax.legend(handles, labels, loc="upper left", frameon=False)
    ax.grid(True, axis="y", color=GRID, lw=0.6)


def fig_stress_controlled():
    d = load("rev5_refinement_horizons.json")
    fams = d["families"]
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 4.8))

    boxes(axes[0], fams["substep_exact"]["by_horizon"]["10000"], ["exact_sub16", "exact_sub32", "exact_sub64"],
          ["n_sub = 16", "n_sub = 32", "n_sub = 64"], [C1, C2, C3],
          "(a) Substep refinement, exact stepping, H = 10⁴")
    boxes(axes[1], fams["jump_sub32_with_exact"]["by_horizon"]["10000"],
          ["exact_sub32", "sub32_tol060", "sub32_tol025", "sub32_tol010"],
          ["exact (no jump)", "jump_tol 0.060", "jump_tol 0.025", "jump_tol 0.010"], [INK, C1, C2, C3],
          "(b) Jump refinement vs. exact, n_sub = 32, H = 10⁴")
    lo = min(a.get_ylim()[0] for a in axes[:2])
    hi = max(a.get_ylim()[1] for a in axes[:2])
    for a in axes[:2]:
        a.set_ylim(lo - 0.01, hi + 0.02)

    # (c) horizon dependence of the n_sub = 32, jump_tol = 0.010 setting (jump family cohort)
    ax = axes[2]
    F = fams["jump_sub32"]
    Hs = [int(h) for h in F["by_horizon"]]
    cols = [C1, C2, C3, C4]
    for j, ((key, lab), col) in enumerate(zip(EFF, cols)):
        med, q25, q75, blo, bhi, n = [], [], [], [], [], []
        for h in F["by_horizon"]:
            e = F["by_horizon"][h]["effects"][key]
            st = e["by_setting"]["sub32_tol010"]
            med.append(st["matched"]["median"])
            q25.append(st["matched"]["q25"])
            q75.append(st["matched"]["q75"])
            b = st["censoring_bounds_median_all_post_switch_crossers"]
            blo.append(b[0])
            bhi.append(b[1])
            n.append(e["n_matched"])
        x = np.array(Hs, float) * (1.0 + 0.06 * (j - 1.5))
        ax.plot(x, med, "-o", color=col, lw=1.6, ms=4, label=f"{lab}, matched median")
        ax.vlines(x * 1.03, blo, bhi, color=col, lw=3, alpha=0.45)
        for xi, yi, ni in zip(x, med, n):
            ax.annotate(f"{ni}", (xi, yi), textcoords="offset points", xytext=(-4, 5 if j % 2 == 0 else -10),
                        ha="right", fontsize=6.5, color=col)
    ax.axhline(1.0, color=INK, lw=1, ls="--")
    ax.set_xscale("log")
    ax.set_xticks(Hs)
    ax.set_xticklabels(["10⁴", "10⁵", "10⁶", "3×10⁶"])
    ax.set_xlabel("common horizon H [cycles]")
    ax.set_ylabel("per-grain effect (median)")
    ax.set_title("(c) n_sub = 32, jump_tol 0.010: median vs. H\n(numbers: matched grains; bars: censoring "
                 "bounds, all post-switch crossers)", fontsize=9)
    ax.legend(loc="upper right", frameon=False, fontsize=7)
    ax.grid(True, color=GRID, lw=0.6)

    fig.suptitle("PC-506 Revision-5: stress-controlled SVE (seed 2026, G = 120), grain-level energy crossings "
                 "N_g,th on common horizons (not specimen initiation lives)", fontsize=10.5, y=1.02)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "pc506_316l_results.png"), bbox_inches="tight")
    plt.close(fig)


def fig_strain_controlled():
    tb = load("rev5_time_basis_opara830.json")
    rows = read_csv("v3_reversal_stresses_rev5.csv")
    asm = load("asm304_fullcohort_rev4.json")
    src = load("asm_table65_source_check_rev5.json")
    fig, axes = plt.subplots(2, 2, figsize=(13.0, 9.0))

    # (a) CA checks
    ax = axes[0, 0]
    ca = tb["ca_checks"]
    amps = sorted(ca["physical"]["by_amplitude"], key=float)
    x = [float(a) for a in amps]
    ax.plot(x, [ca["physical"]["by_amplitude"][a]["sigma_a_model_MPa"] for a in amps], "-o", color=C1, lw=1.8,
            label=f"v3 model, physical dt (bias vs. OPARA {ca['physical']['vs_opara830_ca']['bias_MPa']:+.1f} MPa)")
    ax.plot(x, [ca["cycle_fraction"]["by_amplitude"][a]["sigma_a_model_MPa"] for a in amps], "--s", color=C2, lw=1.4,
            ms=4, label=f"v3 model, cycle-fraction dt, Rev-1..4 (bias "
                        f"{ca['cycle_fraction']['vs_opara830_ca']['bias_MPa']:+.1f} MPa)")
    ro = [(float(a), v["target_RO_d05_MPa"]) for a, v in ca["physical"]["by_amplitude"].items() if "target_RO_d05_MPa" in v]
    ax.plot([r[0] for r in sorted(ro)], [r[1] for r in sorted(ro)], "D", color=INK, ms=6, mfc="white",
            label="calibration target: R–O, Szlosarek Eqs. (8)–(9), d = 0.5")
    me = [(float(a), v["opara830_sigma_a_c241_250_MPa"]) for a, v in ca["physical"]["by_amplitude"].items()
          if "opara830_sigma_a_c241_250_MPa" in v]
    ax.plot([r[0] for r in sorted(me)], [r[1] for r in sorted(me)], "^", color=INK, ms=7,
            label="OPARA-830 CA tests, cycles 241–250")
    ax.set_xlabel("strain amplitude ε_a [%]")
    ax.set_ylabel("stress amplitude σa [MPa]")
    ax.set_title(f"(a) CA checks, ε̇ = {tb['time_basis']['eps_dot_per_s']:g} 1/s (Szlosarek et al. 2025, p. 619)")
    ax.legend(loc="lower right", fontsize=7, frameon=False)
    ax.grid(True, color=GRID, lw=0.6)

    def series(conv, mode, col):
        r = [q for q in rows if q["time_convention"] == conv and q["mode"] == mode]
        return np.array([int(q["cycle"]) for q in r]), np.array([float(q[col]) for q in r])

    # (b) sigma_a, trans_comp
    ax = axes[0, 1]
    n, e = series("physical", "compression_transition", "exp_sigma_a_MPa")
    _, mp_ = series("physical", "compression_transition", "model_sigma_a_MPa")
    _, mc = series("cycle_fraction", "compression_transition", "model_sigma_a_MPa")
    wp = tb["va"]["physical"]["compression_transition"]["windows"]
    wc = tb["va"]["cycle_fraction"]["compression_transition"]["windows"]
    ax.plot(n, e, color=INK, lw=1.2, label="OPARA-830 trans_comp (reversals N, N+0.5)")
    ax.plot(n, mp_, color=C1, lw=1.6,
            label=f"v3, physical dt (bias B1 {wp['block1_1_1000']['amplitude']['bias_MPa']:+.1f}, "
                  f"B2 {wp['block2_1001_2000']['amplitude']['bias_MPa']:+.1f} MPa)")
    ax.plot(n, mc, color=C2, lw=1.2, ls="--",
            label=f"v3, cycle-fraction dt, Rev-4 (bias B1 {wc['block1_1_1000']['amplitude']['bias_MPa']:+.1f}, "
                  f"B2 {wc['block2_1001_2000']['amplitude']['bias_MPa']:+.1f} MPa)")
    ax.axvline(1000.5, color=MUTED, ls=":", lw=1)
    ax.set_xlabel("cycle N")
    ax.set_ylabel("stress amplitude σa [MPa]")
    ax.set_title("(b) σa at corresponding strain reversals, trans_comp")
    ax.set_ylim(150, 620)
    ax.legend(loc="upper left", fontsize=7, frameon=False)
    ax.grid(True, color=GRID, lw=0.6)

    # (c) sigma_m relaxation, both transitions
    ax = axes[1, 0]
    for mode, lab, col in [("compression_transition", "trans_comp", C1), ("tension_transition", "trans_tension", C3)]:
        n, e = series("physical", mode, "exp_sigma_m_MPa")
        _, mp_ = series("physical", mode, "model_sigma_m_MPa")
        _, mc = series("cycle_fraction", mode, "model_sigma_m_MPa")
        k = (n >= 990) & (n <= 1450)
        rl = tb["va"]["physical"][mode]["mean_stress_relaxation"]
        ax.plot(n[k], e[k], color=INK, lw=1.4, ls="-" if mode.startswith("comp") else "-.", label=f"OPARA-830 {lab}")
        ax.plot(n[k], mp_[k], color=col, lw=1.8,
                label=f"v3 {lab}, physical dt (RMSE 1001–1400: {rl['sigma_m_rmse_1001_1400']:.1f} MPa)")
        ax.plot(n[k], mc[k], color=col, lw=1.0, ls=":", label=f"v3 {lab}, cycle-fraction dt")
    ax.axhline(0, color=MUTED, lw=0.8)
    ax.axvspan(1001, 1400, color="#f2f2f2", zorder=0)
    ax.set_xlabel("cycle N")
    ax.set_ylabel("mean stress σm [MPa]")
    ax.set_title("(c) σm relaxation after the 1.0 % → 0.1 % drop (1001–1400 shaded)")
    ax.legend(loc="upper right", fontsize=6.5, frameon=False)
    ax.grid(True, color=GRID, lw=0.6)

    # (d) ASM 304: cross-endpoint sequence diagnostics
    ax = axes[1, 1]
    t = asm["tests"]
    x = np.arange(len(t))
    raw = [r["raw_ratio_pred_over_exp"]["exact"]["t24_km50"] for r in t]
    nrm = [r["normalized_ratio_tests1_5"]["exact"]["t24_km50"] if r["normalized_ratio_tests1_5"] else np.nan
           for r in t]
    ax.bar(x - 0.19, raw, width=0.36, color=C1, edgecolor="white",
           label="raw: grain t(24) / specimen n2,exp (all 9)")
    ax.bar(x + 0.19, nrm, width=0.36, color=C2, hatch="//", edgecolor="white",
           label="normalized: (n2/N2,CA) grain threshold ÷ (n2/N2,CA) specimen failure (Tests 1–5)")
    ax.axhline(1.0, color=INK, ls="--", lw=1)
    ax.set_xticks(x)
    ax.set_xticklabels([f"T{r['test']}\n{r['delta_eps2_pct']:.2f}%" for r in t], fontsize=8)
    ax.set_ylabel("cross-endpoint ratio (KM rank 24 of 48)")
    ax.set_title("(d) ASM Table 6.5, 304 SS: cross-endpoint sequence diagnostics\n"
                 "(model: grain energy threshold; experiment: specimen failure; not the same endpoint)", fontsize=9)
    status = ("Table 6.5 rows and CA anchors checked against the ASM Ch. 6 PDF, p. 150 "
              f"({src['pdf_check']['values_read']['checked_on']})" if src.get("pdf_check", {}).get("all_identical")
              else "rows, anchors and failure criterion not verified against Table 6.5 (no access, "
                   f"{src['access_check']['date']})")
    ax.text(0.99, 0.84, status, transform=ax.transAxes, ha="right", va="top", fontsize=6.5, color=MUTED)
    ax.legend(loc="upper right", fontsize=6.5, frameon=False)
    ax.grid(True, axis="y", color=GRID, lw=0.6)

    fig.suptitle("PC-506 Revision-5: v3 strain-controlled SVE on the physical time basis vs. OPARA-830, and ASM 304 "
                 "cross-endpoint diagnostics", fontsize=10.5, y=1.0)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "pc506_v3_blind_validation.png"), bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    fig_stress_controlled()
    fig_strain_controlled()
    print("figures written")
