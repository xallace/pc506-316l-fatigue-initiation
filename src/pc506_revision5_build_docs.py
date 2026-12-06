"""
PC-506 Revision-5: generate every Revision-5 table and every number in the Revision-5 prose from the committed
JSON outputs, so the report, README, issue body and Revision-5 comment cannot disagree.

  python src/pc506_revision5_build_docs.py                      # rewrite PC-506_submission_report.md, README.md
  python src/pc506_revision5_build_docs.py --issue-dir DIR --commit SHA
                                                                # also write DIR/issue_181_body_revision5.md and
                                                                # DIR/revision5_comment.md (needs the live body
                                                                # DIR/issue181_body_live_before_rev5.md)
  python src/pc506_revision5_build_docs.py --check [--issue-dir DIR --commit SHA]
                                                                # regenerate in memory, compare byte for byte and
                                                                # check every generated table in every document

Sources: results/rev5_time_basis_opara830.json, results/calibration_audit_rev5.json,
         results/rev5_refinement_horizons.json, results/asm_table65_source_check_rev5.json,
         results/asm304_fullcohort_rev4.json and the Revision-4 JSON files (carried tables)
"""

import argparse
import json
import os
import re
import sys

SRC_DIR = os.path.dirname(os.path.abspath(__file__))
if SRC_DIR not in sys.path:
    sys.path.insert(0, SRC_DIR)

import pc506_revision4_build_docs as b4  # noqa: E402
from pc506_revision4_build_docs import cyc, f1, f2, f3, pval, replace_section, replace_section_text, table  # noqa: E402,F401

REPO = b4.REPO
RES = b4.RES
REPORT = b4.REPORT
README = b4.README
REPO_URL = b4.REPO_URL
REV4_COMMIT = "a308e4ddff1676b80a82dbf705086463cb222dd7"
MODES = [("compression_transition", "`trans_comp`"), ("tension_transition", "`trans_tension`")]
CONV = [("physical", "physical"), ("cycle_fraction", "cycle-fraction (Rev-1..4)")]
EFF = [("D_HiLo", "Hi–Lo Miner D", "R1"), ("D_LoHi", "Lo–Hi Miner D", "R2"),
       ("R_FR_OL", "FR OL N_OL/N_CA250", "R3"), ("R_TO_OL", "TO OL N_OL/N_CA250", "R4")]
SET_SHORT = {"exact_sub16": "exact n16", "exact_sub32": "exact n32", "exact_sub64": "exact n64",
             "sub16_tol010": "n16 tol 0.010", "sub32_tol010": "n32 tol 0.010", "sub64_tol010": "n64 tol 0.010",
             "sub32_tol025": "n32 tol 0.025", "sub32_tol060": "n32 tol 0.060"}
HLAB = {"10000": "10⁴", "100000": "10⁵", "1000000": "10⁶", "3000000": "3×10⁶"}


def load(name):
    with open(os.path.join(RES, name), encoding="utf-8") as f:
        return json.load(f)


def s1(x):
    """signed, 1 decimal, no negative zero"""
    if x is None:
        return "–"
    v = round(x, 1)
    return f"{(0.0 if v == 0 else v):+.1f}"


def fp(v):
    if isinstance(v, float):
        return f"{v:.10g}"
    return str(v)


class D5:
    def __init__(self):
        self.d4 = b4.D()
        self.tb = load("rev5_time_basis_opara830.json")
        self.cal = load("calibration_audit_rev5.json")
        self.ref = load("rev5_refinement_horizons.json")
        self.src = load("asm_table65_source_check_rev5.json")
        self.asm = self.d4.asm


# ============================================================================ Point 1: time basis
def t_ca(d):
    tb = d.tb["ca_checks"]
    ph, cf = tb["physical"], tb["cycle_fraction"]
    rows = []
    for a, rp in ph["by_amplitude"].items():
        rc = cf["by_amplitude"][a]
        tgt = f1(rp["target_RO_d05_MPa"]) if "target_RO_d05_MPa" in rp else "–"
        mea = (f"{f1(rp['opara830_sigma_a_c241_250_MPa'])} (ε_a {rp['opara830_eps_a_c241_250_pct']:.3f} %)"
               if "opara830_sigma_a_c241_250_MPa" in rp else "–")
        dif = " / ".join([s1(rp["diff_vs_RO_MPa"]) if "diff_vs_RO_MPa" in rp else "–",
                          s1(rp["diff_vs_opara830_MPa"]) if "diff_vs_opara830_MPa" in rp else "–"])
        rows.append([a, f"{rp['cycle_period_s']:g}", f1(rc["sigma_a_model_MPa"]), f1(rp["sigma_a_model_MPa"]),
                     tgt, mea, dif])
    rows.append(["Rp0.2 (monotonic)", "–", f1(cf["rp02_model_MPa"]), f1(ph["rp02_model_MPa"]), "390.0", "–",
                 f"{s1(ph['rp02_model_MPa'] - 390.0)} / –"])
    rows.append(["RMSE (bias) vs. R–O target", "", f"{f1(cf['vs_RO_d05']['rmse_MPa'])} ({s1(cf['vs_RO_d05']['bias_MPa'])})",
                 f"{f1(ph['vs_RO_d05']['rmse_MPa'])} ({s1(ph['vs_RO_d05']['bias_MPa'])})", "", "", ""])
    rows.append(["RMSE (bias) vs. OPARA-830 CA", "", f"{f1(cf['vs_opara830_ca']['rmse_MPa'])} "
                 f"({s1(cf['vs_opara830_ca']['bias_MPa'])})", f"{f1(ph['vs_opara830_ca']['rmse_MPa'])} "
                 f"({s1(ph['vs_opara830_ca']['bias_MPa'])})", "", "", ""])
    return table(["ε_a [%]", "period, physical [s]", "σa model, cycle-fraction dt [MPa]",
                  "σa model, physical dt [MPa]", "target: R–O, Eqs. (8)–(9), d = 0.5 [MPa]",
                  "measured: OPARA-830 CA, cycles 241–250 [MPa]", "physical − target / − measured [MPa]"], rows)


WIN = [("block1_1_1000", "Block 1, cycles 1–1000"), ("block1_101_1000", "Block 1, cycles 101–1000"),
       ("flagged_1_100", "cycles 1–100 only"), ("block2_1001_2000", "Block 2, cycles 1001–2000"),
       ("relax_1001_1400", "relaxation 1001–1400"), ("all_1_2000", "all, 1–2000"), ("all_101_2000", "all, 101–2000")]
WIN_SHORT = ["block1_1_1000", "block1_101_1000", "block2_1001_2000", "relax_1001_1400"]


def br(m):
    return f"{s1(m['bias_MPa'])} / {f2(m['rmse_MPa'])}"


def t_va(d, wins=None):
    rows = []
    for m, ml in MODES:
        for w, wl in WIN:
            if wins and w not in wins:
                continue
            p = d.tb["va"]["physical"][m]["windows"][w]
            c = d.tb["va"]["cycle_fraction"][m]["windows"][w]
            rows.append([ml, wl, br(p["amplitude"]), br(p["mean_stress"]), br(c["amplitude"]), br(c["mean_stress"])])
    return table(["Test", "Window", "σa bias / RMSE, physical dt [MPa]", "σm bias / RMSE, physical dt [MPa]",
                  "σa bias / RMSE, cycle-fraction dt (Rev-4) [MPa]", "σm bias / RMSE, cycle-fraction dt [MPa]"], rows)


def t_relax(d):
    rows = []
    for m, ml in MODES:
        for c, cl in CONV:
            v = d.tb["va"][c][m]
            sp, rl = v["spot_cycles"], v["mean_stress_relaxation"]
            cells = [ml, cl]
            for n in ("1001", "1100", "1200", "1300", "1400"):
                cells.append(f"{s1(sp[n]['exp_sm'])} / {s1(sp[n]['model_sm'])}")
            cells.append(f"{rl['exp_half_relaxation_cycle']} / {rl['model_half_relaxation_cycle']}")
            cells.append(f"{f2(rl['sigma_m_rmse_1001_1400'])} / {s1(rl['sigma_m_bias_1001_1400'])}")
            rows.append(cells)
    return table(["Test", "time basis", "σm(1001) exp / model", "σm(1100) exp / model", "σm(1200) exp / model",
                  "σm(1300) exp / model", "σm(1400) exp / model", "half-relaxation cycle exp / model",
                  "σm RMSE / bias, 1001–1400 [MPa]"], rows)


def tb_facts(d):
    tb = d.tb
    va = tb["va"]
    f = {}
    for m, key in (("compression_transition", "c"), ("tension_transition", "t")):
        for c, ck in (("physical", "p"), ("cycle_fraction", "f")):
            w = va[c][m]["windows"]
            f[f"{key}{ck}_b1"] = s1(w["block1_1_1000"]["amplitude"]["bias_MPa"])
            f[f"{key}{ck}_b1c"] = s1(w["block1_101_1000"]["amplitude"]["bias_MPa"])
            f[f"{key}{ck}_b2"] = s1(w["block2_1001_2000"]["amplitude"]["bias_MPa"])
            f[f"{key}{ck}_smr"] = f2(w["relax_1001_1400"]["mean_stress"]["rmse_MPa"])
            f[f"{key}{ck}_sm_b1"] = f2(w["block1_1_1000"]["mean_stress"]["rmse_MPa"])
            f[f"{key}{ck}_sm_b1c"] = f2(w["block1_101_1000"]["mean_stress"]["rmse_MPa"])
            sp = va[c][m]["spot_cycles"]["1001"]
            f[f"{key}{ck}_j"] = s1(sp["model_sm"] - sp["exp_sm"])
            f[f"{key}{ck}_flag_sa"] = s1(w["flagged_1_100"]["amplitude"]["bias_MPa"])
            f[f"{key}{ck}_flag_sm"] = s1(w["flagged_1_100"]["mean_stress"]["bias_MPa"])
    ca = tb["ca_checks"]
    f["ca_ro_f"], f["ca_ro_p"] = s1(ca["cycle_fraction"]["vs_RO_d05"]["bias_MPa"]), s1(ca["physical"]["vs_RO_d05"]["bias_MPa"])
    f["ca_op_f"], f["ca_op_p"] = (s1(ca["cycle_fraction"]["vs_opara830_ca"]["bias_MPa"]),
                                  s1(ca["physical"]["vs_opara830_ca"]["bias_MPa"]))
    f["rp_f"], f["rp_p"] = f1(ca["cycle_fraction"]["rp02_model_MPa"]), f1(ca["physical"]["rp02_model_MPa"])
    fc = tb["trans_tension_flagged_cycles"]["experimental_check"]
    a1, a2 = fc["1-100"], fc["101-200"]
    f["fl_c1"], f["fl_t1"] = f1(a1["trans_comp_sigma_a_mean"]), f1(a1["trans_tension_sigma_a_mean"])
    f["fl_d1"] = s1(a1["trans_tension_sigma_a_mean"] - a1["trans_comp_sigma_a_mean"])
    f["fl_c2"], f["fl_t2"] = f1(a2["trans_comp_sigma_a_mean"]), f1(a2["trans_tension_sigma_a_mean"])
    f["fl_d2"] = s1(a2["trans_tension_sigma_a_mean"] - a2["trans_comp_sigma_a_mean"])
    jt = fc["sigma_a_cycles_99_100_101_102"]["tension_transition"]
    jc = fc["sigma_a_cycles_99_100_101_102"]["compression_transition"]
    f["fl_jt"] = f"{f1(jt[0])} → {f1(jt[1])} MPa ({s1(jt[1] - jt[0])} MPa)"
    f["fl_jc"] = f"{f1(jc[0])} → {f1(jc[1])} MPa ({s1(jc[1] - jc[0])} MPa)"
    f["reg"] = f"{tb['regression_cycle_fraction_vs_rev4']['max_abs_diff_MPa']:.3f}"
    f["eps_dot"] = f"{tb['time_basis']['eps_dot_per_s']:g}"
    f["t1000"] = f"{va['physical']['compression_transition']['model_time_at_cycle_1000_s']:,.0f}"
    f["t2000"] = f"{va['physical']['compression_transition']['model_time_at_cycle_2000_s']:,.0f}"
    return f


def p_tb(d):
    f = tb_facts(d)
    return (
        "OPARA-830 has no time stamps: every file in both zips (`*_peaks.txt`, `*_peak_values.txt`, "
        "`*_hysteresis.txt`) has the columns `cycle, strain in mm/mm, stress in N/mm²`. The test rate is the one "
        "reported for these tests by Szlosarek et al. (*Phil. Mag.* 106(7), 2025, p. 619, Experimental methods): "
        f"ASTM E606, MTS Landmark 250, room temperature, **strain rate ε̇ = {f['eps_dot']} 1/s**, R_ε = −1, CA tests "
        "0.3–1.0 %, VA tests 0.1–1.0 %. A constant strain rate is a triangular strain–time signal, so Revision-5 "
        "gives every substep that moves the total strain from ε_prev to ε_target the duration "
        "**dt = |ε_target − ε_prev| / ε̇**: the initial ramp, the monotonic check, every CA cycle, every OPARA-830 cycle "
        "and the first cycle after each amplitude step of both transitions (period 4 ε_a/ε̇: 1 s at 0.1 %, 3 s at "
        f"0.3 %, 10 s at 1.0 %; cycle 1000 ends at t = {f['t1000']} s, cycle 2000 at {f['t2000']} s). Revisions 1–4 used "
        "dt = 1/16 per cycle substep at every amplitude (period 1 s, which equals the physical period only at 0.1 %) "
        "and dt = 0.05 for the initial ramp. dt enters the viscoplastic increment and the slip-rate factor of the "
        "stored energy in `step_strain`; solver, parameters and strain paths (16 substeps per cycle, turning points "
        "at substeps 8 and 16) are unchanged. `src/pc506_revision5_time_basis.py` runs both conventions; the "
        f"cycle-fraction run reproduces `results/v3_reversal_stresses_rev4.csv` exactly (largest difference "
        f"{f['reg']} MPa). Outputs: `results/rev5_time_basis_opara830.json`, `results/v3_reversal_stresses_rev5.csv` "
        "(every cycle, both conventions, model and experiment, flagged cycles marked).")


def p_ca(d):
    f = tb_facts(d)
    return (
        "CA checks: fresh model state for every amplitude, ramp 0 → −ε_a in 8 steps, then 250 cycles −ε_a → +ε_a → "
        "−ε_a; model σa = mean over cycles 241–250 of (max − min)/2 of the 16 substep stresses (rule of "
        "`run_szlosarek_benchmark`). Targets: the calibration target, the Ramberg–Osgood curve of "
        "Szlosarek Eqs. (8)–(9) at d = 0.5 (K′ = 3342 MPa, n′ = 0.397, E = 195 GPa, p. 622), at the four calibration "
        "amplitudes; and the measured OPARA-830 CA tests at their five amplitudes (reversal-point σa, mean of cycles "
        "241–250, `data/opara830_ca_reversals_c1-250.csv`). The physical time basis lowers the CA stress amplitudes, "
        f"but the CA over-prediction remains: bias {f['ca_ro_f']} → {f['ca_ro_p']} MPa against the R–O target and "
        f"{f['ca_op_f']} → {f['ca_op_p']} MPa against the measured tests; Rp0.2 {f['rp_f']} → {f['rp_p']} MPa against "
        "390 MPa (the paper gives no rate for the tensile test; the same ε̇ is used).")


def p_va(d):
    f = tb_facts(d)
    return (
        "Both OPARA-830 transitions are compared at corresponding strain reversals (pairing unchanged from "
        "Revision-4). With the physical time basis the Block-1 amplitude bias falls from "
        f"{f['cf_b1']} to {f['cp_b1']} MPa (`trans_comp`) and from {f['tf_b1']} to {f['tp_b1']} MPa (`trans_tension`), "
        f"the Block-2 bias from {f['cf_b2']} to {f['cp_b2']} and from {f['tf_b2']} to {f['tp_b2']} MPa. The error of the "
        f"mean-stress jump at cycle 1001 falls from {f['cf_j']} to {f['cp_j']} MPa and from {f['tf_j']} to {f['tp_j']} MPa. "
        f"The relaxation after the drop is not improved: σm RMSE over 1001–1400 is {f['cp_smr']} (`trans_comp`) and "
        f"{f['tp_smr']} MPa (`trans_tension`) with physical dt, against {f['cf_smr']} and {f['tf_smr']} MPa before; the "
        "model relaxes too fast during the first amplitude steps of Block 2 (cycles 1100–1300 in the next table) and "
        "both reach about zero by cycle 1400.")


def p_flag(d):
    f = tb_facts(d)
    return (
        "Flagged cycles 1–100 of `trans_tension`: the OPARA-830 readme states that in this test \"the stress was "
        "calculated wrong in the first 100 cycles and corrected afterwads\" and that a small discontinuity at cycle "
        "100 can come from the correction. The values are used as published (not corrected, not removed) in every "
        "window that contains them, and every Block-1 and all-cycle metric is also given without them (cycles "
        "101–1000 and 101–2000). Excluding them changes the `trans_tension` Block-1 amplitude bias from "
        f"{f['tp_b1']} to {f['tp_b1c']} MPa and the σm RMSE from {f['tp_sm_b1']} to {f['tp_sm_b1c']} MPa (physical dt); "
        f"over cycles 1–100 alone the bias is {f['tp_flag_sa']} MPa (σa) and {f['tp_flag_sm']} MPa (σm). Experimental "
        f"plausibility of the corrected values: mean σa over cycles 1–100 is {f['fl_t1']} MPa in `trans_tension` "
        f"against {f['fl_c1']} MPa in `trans_comp` (same 0.1 % amplitude, difference {f['fl_d1']} MPa), and "
        f"{f['fl_t2']} against {f['fl_c2']} MPa in the unflagged cycles 101–200 (difference {f['fl_d2']} MPa); the "
        f"discontinuity is σa {f['fl_jt']} from cycle 99 to 100 in `trans_tension` (`trans_comp`: {f['fl_jc']}). No "
        "conclusion depends on the flagged cycles.")


# ============================================================================ Point 2: calibration audit
def cal_facts(d):
    v = d.cal["variants"]
    out = {}
    for k in v:
        fr = v[k]["freeze"]
        out[k] = {"commit": fr["first_commit"], "date": fr["first_committed"],
                  "unchanged": fr["unchanged_in_all_commits"],
                  "n_commits": len(fr["file_commits"]),
                  "files": v[k]["freeze_commit_contents"]}
    return out


def gc_start(v304):
    m = re.search(r"start ([0-9.]+) J/m", v304["fitting_procedure"]["G_c"])
    if not m:
        raise KeyError("G_c start value in calibration_audit_rev5.json")
    return f"{float(m.group(1)):,.0f}"


def t_cal(d):
    v = d.cal["variants"]
    cf = cal_facts(d)
    ca = d.tb["ca_checks"]
    v3 = v["v3_strain_316L"]
    v304 = v["v3_strain_304SS"]
    chk304 = v304["fitting_procedure"]["check_after_freeze"]
    tg = v3["ca_targets"]["cyclic_curve"]["sigma_a_targets_MPa"]

    def freeze_cell(k):
        c = cf[k]
        res = [f for f in c["files"] if f.startswith("results/")]
        n = c["n_commits"]
        hist = ("file unchanged since (one committed version)" if n == 1 else
                f"parameter values identical in all {n} committed versions of the file")
        return (f"`{c['commit']}`, {c['date']}; the same commit already contains {', '.join('`' + r + '`' for r in res)}; "
                f"{hist} (git history): {'yes' if c['unchanged'] else 'NO'}")

    rows = [
        ["v2, stress-controlled 316L (`src/pc506_316l_model.py`, G = 120, seed 2026)",
         "no numeric CA targets recorded; Revision-1/2 records: \"CA R = −1 response\", \"elastic/yield properties "
         "and CA S-N order of magnitude (225–290 MPa)\"; elastic constants C11/C12/C44 = 207/133/117 GPa (Ledbetter, "
         "via HAL 2024)",
         "manual, no optimizer, no recorded iterations; τ0, K_f, β_cs, τ_cs, G_c named as calibrated",
         freeze_cell("v2_stress_316L"), "none reported (no target to compare with)"],
        ["v3, strain-controlled 316L (`szlosarek_316l_params()`, G = 64, seed 2026)",
         "Szlosarek et al. 2025: E = 195 GPa and Rp0.2 = 390 MPa (p. 622); R–O Eqs. (8)–(9) at d = 0.5 (p. 622): σa = "
         f"{tg['0.3']}/{tg['0.5']}/{tg['0.7']}/{tg['1.0']} MPa at ε_a = 0.3/0.5/0.7/1.0 %; G_c: recorded target "
         "\"~1,000–17,000 cycles across 1.0 %–0.3 %\", which does not match the paper's Table 3 (1,334–65,535 cycles); "
         "no per-amplitude life target recorded",
         "manual, no optimizer; τ0 = 46 MPa, K_f, two-component Armstrong–Frederick back stress, H_bz, G_c tuned by "
         "hand (Revision-2 record)",
         freeze_cell("v3_strain_316L") + "; stored-energy slip-rate factor changed afterwards in `04299e2` "
         "(crossing cycles only, not stresses)",
         f"physical dt: Rp0.2 {f1(ca['physical']['rp02_model_MPa'])} vs. 390 MPa; σa RMSE "
         f"{f1(ca['physical']['vs_RO_d05']['rmse_MPa'])} MPa (bias {s1(ca['physical']['vs_RO_d05']['bias_MPa'])}) vs. "
         f"R–O, {f1(ca['physical']['vs_opara830_ca']['rmse_MPa'])} MPa vs. OPARA-830 CA (Section 2.1)"],
        ["v3, strain-controlled 304 SS (`run_asm_table65_benchmark()`, G = 48, seed 2026)",
         "ASM Ch. 6, Table 6.5 (p. 150) anchors: Δε = 4.25 % → N = 100 cycles to failure (fit target) and Δε = 0.84 % "
         "→ N = 15,000 (check only); " + ("checked against the chapter PDF, identical (Section 5)"
                                          if d.src.get("pdf_check", {}).get("all_identical")
                                          else "not verified against the chapter (Section 5)"),
         f"all v3 316L values kept except τ0 (46 → 52 MPa, set by hand, no source recorded) and G_c: one-point "
         f"scaling of the start value {gc_start(v304)} J/m² by 100/N50,model(4.25 %) at run "
         f"time → {fp(v304['parameters']['G_c'])} J/m²",
         freeze_cell("v3_strain_304SS"),
         f"KM t(24) at 4.25 %: {cyc(chk304['4.25pct_KM_t24_exact'])} vs. 100; at 0.84 %: "
         f"{cyc(chk304['0.84pct_KM_t24_exact'])} vs. 15,000 (cross-endpoint, Section 5)"],
    ]
    return table(["Variant", "CA targets and source", "fitting procedure", "frozen in (commit, time) and what that "
                  "commit already contains", "CA residual after freezing"], rows)


def t_params_v3(d):
    v = d.cal["variants"]
    p316, p304 = v["v3_strain_316L"]["parameters"], v["v3_strain_304SS"]["parameters"]
    rows = []
    for k in p316:
        ch = p316[k] != p304[k]
        rows.append([f"**{k}**" if ch else k, fp(p316[k]), fp(p304[k]), "**changed**" if ch else "same"])
    rows.append(["**SVE grains G**", "64", "48", "**changed**"])
    return table(["parameter (`szlosarek_316l_params()` key)", "v3 316L", "v3 304 SS", "316L → 304"], rows)


def t_params_v2(d):
    p = d.cal["variants"]["v2_stress_316L"]["parameters"]
    items = list(p.items())
    half = (len(items) + 1) // 2
    rows = []
    for i in range(half):
        a = items[i]
        b = items[i + half] if i + half < len(items) else ("", "")
        rows.append([a[0], fp(a[1]), b[0], fp(b[1]) if b[0] else ""])
    return table(["parameter", "value", "parameter", "value"], rows)


def p_cal(d):
    cf = cal_facts(d)
    return (
        "`src/pc506_revision5_calibration_audit.py` writes `results/calibration_audit_rev5.json`: CA targets with "
        "source and page, fitting procedure, freeze commit, the parameter values read from the code (live) and from "
        "every committed version of the file (no parameter changed after its freeze), and the achieved CA residuals. "
        "**Scope of the fixed-parameter claim.** No parameter of any variant was changed after its freeze commit, and "
        "every held-out result of Revisions 1–5 was computed after it with these values. The freeze commit of each "
        "variant already contains that variant's first held-out outputs (v2: `"
        f"{cf['v2_stress_316L']['commit']}`; v3 316L and 304 SS: `{cf['v3_strain_316L']['commit']}`), so the repository "
        "cannot show that the values were fixed before the first held-out run inside that commit. For v3 316L the "
        "OPARA-830 cycle data were obtained after the freeze (the Revision-2 record notes OPARA-830 HTTP 503 at "
        "2026-12-04T19:20Z; the zips used carry local file times of 2026-12-04 22:18–22:22 CET, about seven hours "
        "after `9aca944`), but the VA values quoted in the paper text (σa 444 → 176 MPa at cycles 1000/1001, σm about "
        "+195 to +209 MPa, N_f = 6,540) were printed as comparators by the freeze-commit code and were therefore "
        "known when the parameters were set. The fixed-parameter claim is therefore limited to: no refit after the "
        "freeze commits and none to the OPARA-830 cycle-by-cycle record; it is not a demonstration of a blind "
        "calibration against the paper's VA summary values. The CA residuals of the 316L calibration "
        "(Section 2.1) are of the same size as the VA amplitude bias, which is consistent with no VA tuning but does "
        "not prove it. For 304 SS, the nine tabulated n2 values were in the file when τ0 = 52 MPa was set.")


# ============================================================================ Point 3: refinement
def rules_block(d):
    r = d.ref["eligibility_rules"]
    return "\n".join([
        f"- **R1, Hi–Lo Miner D** (302 cycles at ±290 MPa, then ±250 MPa): {r['D_HiLo']}.",
        f"- **R2, Lo–Hi Miner D** (6,729 cycles at ±250 MPa, then ±290 MPa): {r['D_LoHi']}.",
        f"- **R3, FR OL ratio** (cycle 1 ±360 MPa sine, tension first, then ±250 MPa): {r['R_FR_OL']}.",
        f"- **R4, TO OL ratio** (cycle 1 0 → +360 → 0 MPa, then ±250 MPa): {r['R_TO_OL']}.",
        f"- Aggregate for every effect: seed = {d.ref['aggregate']['seed']}, G = {d.ref['aggregate']['G']} grains "
        "(the same SVE in every run). Post-switch crosser at H = grain that crosses after the switch (R1, R2) or "
        "after the overload cycle (R3, R4) and not later than H. Censoring bounds: " + d.ref["censoring_bounds_rule"] +
        ". Matched cohort = grains whose effect is defined and uncensored at H in every setting of the table row.",
    ])


def med_cell(b):
    m = b["matched"]
    if not m["n"]:
        return "–"
    return f"{f3(m['median'])} [{f3(m['q25'])}–{f3(m['q75'])}]"


def bounds_cell(b):
    x = b["censoring_bounds_median_all_post_switch_crossers"]
    return "–" if x is None else f"[{f3(x[0])}, {f3(x[1])}]"


def t_ref(d, fam, with_h=True, horizons=None):
    F = d.ref["families"][fam]
    sets = F["settings"]
    ref = F["reference_setting"]
    others = [s for s in sets if s != ref]
    rows = []
    for k, lab, rule in EFF:
        for H, he in F["by_horizon"].items():
            if horizons and H not in horizons:
                continue
            e = he["effects"][k]
            cells = [f"{lab} ({rule}; seed 2026, G = 120)"]
            if with_h:
                cells.append(HLAB[H])
            cells.append(e["n_matched"])
            cells += [med_cell(e["by_setting"][s]) for s in sets]
            cells.append(" / ".join(f3(e["by_setting"][s]["max_abs_diff_vs_reference"]) for s in others))
            cells.append(" / ".join(f"{e['by_setting'][s]['post_switch_crossers']} "
                                    f"({e['by_setting'][s]['post_switch_crossers_uncensored']})" for s in sets))
            cells.append(" / ".join(bounds_cell(e["by_setting"][s]) for s in sets))
            rows.append(cells)
    hdr = ["Effect (rule; aggregate)"] + (["H"] if with_h else []) + ["matched grains"]
    hdr += [f"{SET_SHORT[s]} median [IQR]" for s in sets]
    hdr += [f"max \\|Δ\\| vs. {SET_SHORT[ref]} ({' / '.join(SET_SHORT[s] for s in others)})",
            f"post-switch crossers (uncensored) {' / '.join(SET_SHORT[s] for s in sets)}",
            f"median bounds, all post-switch crossers {' / '.join(SET_SHORT[s] for s in sets)}"]
    return table(hdr, rows)


def t_ref_n50(d):
    fams = d.ref["families"]
    h4 = {}
    for fam in ("substep_exact", "jump_sub32_with_exact", "substep_tol010"):
        h4.update(fams[fam]["by_horizon"]["10000"]["km_N50"])
    h6 = {}
    for fam in ("substep_tol010", "jump_sub32"):
        h6.update(fams[fam]["by_horizon"]["3000000"]["km_N50"])
    order4 = ["exact_sub16", "exact_sub32", "exact_sub64", "sub32_tol060", "sub32_tol025", "sub16_tol010",
              "sub32_tol010", "sub64_tol010"]
    order6 = ["sub32_tol060", "sub32_tol025", "sub16_tol010", "sub32_tol010", "sub64_tol010"]
    def cell(x, h):
        n50 = cyc(x["N50_km"]) if x["N50_km"] is not None else f"> {h}"
        return f"{n50} ({x['n_crossed']})"

    rows = []
    for sch, lab in b4.SCH_LABEL.items():
        if sch.startswith("R0"):
            continue
        rows.append([lab, "10⁴"] + [cell(h4[s][sch], "10⁴") for s in order4])
        rows.append([lab, "3×10⁶", "–", "–", "–"] + [cell(h6[s][sch], "3×10⁶") for s in order6])
    return table(["Schedule (KM N50, crossed/120 at H)", "H"] + [SET_SHORT[s] for s in order4], rows)


def ref_facts(d):
    fams = d.ref["families"]
    rep = d.ref["reproduction_vs_rev4"]
    out = {"rep_n": len(rep), "rep_id": sum(1 for c in rep if c["identical"]),
           "rep_exact": sum(1 for c in rep if c["identical"] and c["rev5_setting"] == "exact_sub32"),
           "rep_exact_n": sum(1 for c in rep if c["rev5_setting"] == "exact_sub32"),
           "rep_jump": sum(1 for c in rep if c["identical"] and c["rev5_setting"] != "exact_sub32"),
           "rep_jump_n": sum(1 for c in rep if c["rev5_setting"] != "exact_sub32"),
           "rep_jump_max": max((c["max_abs_diff_cycles"] for c in rep if c["rev5_setting"] != "exact_sub32"),
                               default=0.0)}
    lines, above, mixed = [], [], []
    for k, lab, rule in EFF:
        meds = []
        for fam, F in fams.items():
            for H, he in F["by_horizon"].items():
                for s in F["settings"]:
                    m = he["effects"][k]["by_setting"][s]["matched"]["median"]
                    if m is not None:
                        meds.append(m)
        ex = fams["substep_exact"]["by_horizon"]["10000"]["effects"][k]
        jx = fams["jump_sub32_with_exact"]["by_horizon"]["10000"]["effects"][k]
        st = fams["substep_tol010"]["by_horizon"]
        jt = fams["jump_sub32"]["by_horizon"]
        n_lo = min(st["10000"]["effects"][k]["n_matched"], jt["10000"]["effects"][k]["n_matched"])
        n_hi = max(st["3000000"]["effects"][k]["n_matched"], jt["3000000"]["effects"][k]["n_matched"])
        side = ("above unity in every setting and horizon" if all(m > 1 for m in meds) else
                "below unity in every setting and horizon" if all(m < 1 for m in meds) else
                "on both sides of unity")
        (above if all(m > 1 for m in meds) else mixed).append(lab)
        lines.append(
            f"- {lab} ({rule}; seed 2026, G = 120): exact stepping at H = 10⁴, n_sub 16/32/64: "
            f"{' / '.join(f3(ex['by_setting'][s]['matched']['median']) for s in ['exact_sub16', 'exact_sub32', 'exact_sub64'])} "
            f"(n = {ex['n_matched']}); jump_tol 0.060/0.025/0.010 against exact at H = 10⁴, n_sub 32: "
            f"{' / '.join(f3(jx['by_setting'][s]['matched']['median']) for s in ['sub32_tol060', 'sub32_tol025', 'sub32_tol010'])} "
            f"vs. {f3(jx['by_setting']['exact_sub32']['matched']['median'])} (n = {jx['n_matched']}); matched cohort "
            f"of the jumped families grows from {n_lo} grains at H = 10⁴ to {n_hi} at 3×10⁶; all matched medians "
            f"{f3(min(meds))}–{f3(max(meds))}, {side}.")
    out["lines"] = "\n".join(lines)
    out["above"] = ", ".join(above) if above else "none"
    out["mixed"] = ", ".join(mixed) if mixed else "none"

    # per-grain convergence: largest |delta| of a matched grain against the family's reference setting
    def maxd(fam, setting, horizons=None):
        F = fams[fam]
        vals = [F["by_horizon"][H]["effects"][k]["by_setting"][setting]["max_abs_diff_vs_reference"]
                for H in F["by_horizon"] if horizons is None or H in horizons for k, _, _ in EFF]
        return max(v for v in vals if v is not None)

    out["dx32"] = f3(maxd("substep_exact", "exact_sub32"))
    out["dx16"] = f3(maxd("substep_exact", "exact_sub16"))
    out["dj010"] = f3(maxd("jump_sub32_with_exact", "sub32_tol010"))
    out["dj025"] = f3(maxd("jump_sub32_with_exact", "sub32_tol025"))
    out["dj060"] = f3(maxd("jump_sub32_with_exact", "sub32_tol060"))
    out["ds32_big"] = f3(maxd("substep_tol010", "sub32_tol010", ["100000", "1000000", "3000000"]))
    out["dt025_big"] = f3(maxd("jump_sub32", "sub32_tol025", ["100000", "1000000", "3000000"]))
    # spread of matched medians of one effect within one family and horizon
    spreads = [he["effects"][k]["spread_of_matched_medians"] for F in fams.values() for he in F["by_horizon"].values()
               for k, _, _ in EFF if he["effects"][k]["spread_of_matched_medians"] is not None]
    out["spread_max"] = f3(max(spreads))
    # full-cohort KM N50
    kx = fams["substep_exact"]["by_horizon"]["10000"]["km_N50"]
    rel = {s: kx["exact_sub64"][s]["N50_km"] / kx["exact_sub32"][s]["N50_km"] - 1.0 for s in kx["exact_sub32"]}
    worst = max(rel, key=lambda s: abs(rel[s]))
    out["n50_sub_worst"] = (f"{b4.SCH_LABEL[worst]}, {cyc(kx['exact_sub16'][worst]['N50_km'])} / "
                            f"{cyc(kx['exact_sub32'][worst]['N50_km'])} / {cyc(kx['exact_sub64'][worst]['N50_km'])} "
                            f"cycles for n_sub = 16 / 32 / 64 ({100 * rel[worst]:+.1f} % from 32 to 64)")
    kj = fams["jump_sub32_with_exact"]["by_horizon"]["10000"]["km_N50"]
    relj = {s: kj["sub32_tol010"][s]["N50_km"] / kj["exact_sub32"][s]["N50_km"] - 1.0 for s in kj["exact_sub32"]
            if kj["sub32_tol010"][s]["N50_km"] is not None}
    wj = max(relj, key=lambda s: abs(relj[s]))
    out["n50_jump_worst"] = (f"{b4.SCH_LABEL[wj]}, {cyc(kj['sub32_tol010'][wj]['N50_km'])} cycles with jump_tol "
                             f"0.010 against {cyc(kj['exact_sub32'][wj]['N50_km'])} with exact stepping "
                             f"({100 * relj[wj]:+.1f} %)")
    return out


def p_ref(d):
    rf = ref_facts(d)
    return (
        "`src/pc506_revision5_refinement_horizons.py` runs the six schedules (CA ±290, CA ±250, Hi–Lo, Lo–Hi, FR OL, "
        "TO OL) of the unchanged stress-controlled SVE in eight settings and analyses them in four families, each "
        "varying one discretization parameter: **substep refinement** n_sub = 16/32/64 with exact stepping "
        "(no jump) and with jump_tol = 0.010 fixed; **jump refinement** jump_tol = 0.060/0.025/0.010 at n_sub = 32, "
        "against exact stepping at H = 10⁴. Exact runs end at 10⁴ cycles, jumped runs at 3×10⁶ (max_jump 10,000); "
        "a result at horizon H is the run right-censored at H, so every comparison in one row uses the same H. "
        f"Reproduction: the exact n_sub = 32 runs equal the Revision-4 exact runs censored at 10⁴ "
        f"({rf['rep_exact']} of {rf['rep_exact_n']} schedules identical) and the jump_tol = 0.010 runs equal the "
        f"Revision-4 runs ({rf['rep_jump']} of {rf['rep_jump_n']} identical). Outputs: "
        "`results/rev5_refinement_horizons.json`, `results/per_grain_events_rev5.csv` (every grain, schedule and "
        "setting). Eligibility rules (stated with every effect below):")


def p_ref_sum(d):
    rf = ref_facts(d)
    return ("Summary per effect:\n\n" + rf["lines"] + "\n\n"
            "Convergence. Substep refinement with exact stepping: n_sub = 32 and 64 agree to within "
            f"{rf['dx32']} on every matched grain of every effect at H = 10⁴, n_sub = 16 does not (up to {rf['dx16']}). "
            "Jump refinement against exact stepping at n_sub = 32, H = 10⁴: the largest change of a matched grain is "
            f"{rf['dj060']} (jump_tol 0.060), {rf['dj025']} (0.025) and {rf['dj010']} (0.010). At H ≥ 10⁵, where only "
            f"jumped runs exist, single grains still move by up to {rf['dt025_big']} between jump_tol 0.025 and 0.010 and "
            f"by up to {rf['ds32_big']} between n_sub = 32 and 64 at jump_tol 0.010, so per-grain values are not "
            "converged in the cycle jump at long horizons; the matched medians of one effect differ by at most "
            f"{rf['spread_max']} within any family and horizon. The full-cohort KM N50 (Section 4.5) is less converged "
            f"than the per-grain ratios: the largest substep change is {rf['n50_sub_worst']}; the largest jump bias at "
            f"H = 10⁴ is {rf['n50_jump_worst']}.\n\n"
            f"Above unity in every setting and horizon: {rf['above']}. On both sides of unity: {rf['mixed']}. The "
            "overload ratios exceed unity by a few per cent, which is of the same order as the setting-to-setting "
            "spread of the medians; they are reported, not claimed as a resolved effect. All values are grain-level "
            "energy-crossing effects of one aggregate (seed 2026, G = 120) under rules R1–R4; they are not "
            "specimen-level sequence or overload effects. Revision-4 Section 2.4, which compared exact and jumped runs "
            "at different horizons, is superseded by this section.")


# ============================================================================ Point 4: ASM 304
def t_asm_r5(d):
    rows = []
    for t in d.asm["tests"]:
        nr = t["normalized_ratio_tests1_5"]
        rr = t["raw_ratio_pred_over_exp"]
        rows.append([f"Test {t['test']}", f"{t['n2_exp_failure']:,}",
                     "15,000" if t["N2_CA_exp"] else "not tabulated",
                     f3(rr["exact"]["t24_km50"]),
                     f3(nr["exact"]["t24_km50"]) if nr else "– (no CA reference)",
                     f3(nr["exact"]["midpoint_24_25"]) if nr else "–",
                     f3(nr["extrap"]["t24_km50"]) if nr else "–"])
    return table(["Test", "n2,exp (specimen failure)", "N2,CA,exp (specimen failure)",
                  "raw ratio, cross-endpoint: grain t(24) / specimen n2,exp",
                  "**cross-endpoint sequence diagnostic** (n2/N2,CA)grain threshold ÷ (n2/N2,CA)specimen failure, "
                  "exact t(24) (Tests 1–5)",
                  "same, exact midpoint", "same, extrap. t(24)"], rows)


def p_asm_src(d):
    ac = d.src["access_check"]
    if "pdf_check" in d.src:
        pc = d.src["pdf_check"]
        pv = pc["values_read"]
        res = ("all 9 rows (n1, Δε2, n2), Δε1 = 4.25 % and both CA anchors (4.25 % → 100, 0.84 % → 15,000 cycles) "
               "are identical to the values used by the code" if pc["all_identical"] else
               f"**mismatches**: {json.dumps(pc['mismatches'])}")
        return (
            "Source check of the nine comparator rows, both CA anchors and the experimental failure criterion "
            "(`src/pc506_revision5_asm_source_rows.py --pdf-values data/asm_table65_pdf_values.json` → "
            "`results/asm_table65_source_rows.csv`, `results/asm_table65_source_check_rev5.json`): the values of "
            f"Table 6.5 were read off the official chapter PDF ({pv['official_pdf']}, DOI "
            f"`10.31399/asm.tb.fdsm.t69870123`, p. {pv['page']} = PDF page {pv['pdf_page']}; table source "
            f"{pv['table_source']}) by the submitter on {pv['checked_on']} and compared automatically with the code: "
            f"{res}. Failure criterion: cycles to failure, i.e. macroscopic specimen failure (heading: Δε1 = 4.25 % → "
            "failure at N1 = 100 cycles, Δε2 = 0.84 % → N2 = 15,000 cycles), not a 50 µm crack endpoint. The PDF "
            f"itself is not redistributed; an automated download was not possible ({ac['direct_download']}, sign-in "
            "page), so the comparison rests on the values read off by the submitter, recorded in "
            "`data/asm_table65_pdf_values.json`.")
    return (
        "Source check of the nine comparator rows, both CA anchors and the experimental failure criterion "
        f"(`src/pc506_revision5_asm_source_rows.py` → `results/asm_table65_source_rows.csv`, "
        f"`results/asm_table65_source_check_rev5.json`): the official chapter PDF ({ac['official_pdf']}, DOI "
        f"`10.31399/asm.tb.fdsm.t69870123`) was requested on {ac['date']}; the direct download returns "
        f"{ac['direct_download']}, and in a browser the ASM Digital Library chapter page reads \"You do not currently "
        "have access to this chapter. Sign in\". The one public candidate for the original record that was checked, "
        "NASA TM-87325 (Manson & Halford 1986, NTRS 19860018208), does not contain these data: the text layer of the "
        "NTRS scan contains neither the tabulated values (9461, 15000, 4.25, 0.84) nor \"304\" or \"stainless\". "
        "**The rows, anchors "
        "and failure criterion are therefore still not verified against Table 6.5 or an original test record**; the "
        "CSV states this per row, and the CSV is written from the code's own values so that it cannot differ from "
        "what was simulated. The script compares every value automatically once the PDF values are supplied "
        "(`--pdf-values`).")


def p_asm_xep(d):
    nr = [t["normalized_ratio_tests1_5"]["exact"]["t24_km50"] for t in d.asm["tests"] if t["normalized_ratio_tests1_5"]]
    raw = [t["raw_ratio_pred_over_exp"]["exact"]["t24_km50"] for t in d.asm["tests"]]
    return (
        "**Endpoints.** The model quantity is the grain-level energy-threshold crossing of the SVE (KM 50th percentile "
        "= rank 24 of 48 grains); the experimental quantity is specimen failure (n2 = cycles to failure at level 2, "
        "N2,CA = CA cycles to failure). The normalized values (Tests 1–5) are (n2,pred / N2,CA,model) ÷ (n2,exp / "
        "N2,CA,exp), i.e. a normalized grain-threshold sequence ratio divided by a normalized specimen-failure "
        "sequence ratio. They are **cross-endpoint sequence diagnostics**: they ask whether the prior 4.25 % block "
        "shortens the model's own endpoint by a similar fraction as it shortens specimen failure, and they are not "
        "a prediction of the same endpoint; the raw ratios n2,pred/n2,exp compare different endpoints as well. "
        f"Values: normalized {f3(min(nr))}–{f3(max(nr))} (Tests 1–5), raw {f3(min(raw))}–{f3(max(raw))} (all 9). "
        "Table, figure and comment use this label.")


# ============================================================================ blocks
def relabel_p1(txt):
    """Revision-4 paragraph with the Revision-5 cross-endpoint labels (numbers unchanged)"""
    rep = [("Raw exact ratios n2,pred/n2,exp:", "Raw exact cross-endpoint ratios n2,pred/n2,exp:"),
           ("CA-baseline-normalized ratios (Tests 1–5 only, same quantile and method in numerator and denominator):",
            "CA-baseline-normalized cross-endpoint sequence diagnostics (Tests 1–5 only, same quantile and method in "
            "numerator and denominator; Revision-5 label):")]
    for a, c in rep:
        if a not in txt:
            raise KeyError(a)
        txt = txt.replace(a, c)
    return txt


def blocks(d):
    b4b = b4.blocks(d.d4)
    b = {
        "P_TB": p_tb(d), "P_CA": p_ca(d), "T_CA": t_ca(d), "P_VA": p_va(d), "T_VA": t_va(d),
        "T_VA_SHORT": t_va(d, WIN_SHORT), "T_RELAX": t_relax(d), "P_FLAG": p_flag(d),
        "P_CAL": p_cal(d), "T_CAL": t_cal(d), "T_PARAMS_V3": t_params_v3(d), "T_PARAMS_V2": t_params_v2(d),
        "P_REF": p_ref(d), "RULES": rules_block(d),
        "T_REF_EXACT": t_ref(d, "substep_exact", with_h=False),
        "T_REF_SUB": t_ref(d, "substep_tol010"),
        "T_REF_JX": t_ref(d, "jump_sub32_with_exact", with_h=False),
        "T_REF_JUMP": t_ref(d, "jump_sub32"),
        "T_REF_N50": t_ref_n50(d), "P_REF_SUM": p_ref_sum(d),
        "P_ASM_SRC": p_asm_src(d), "P_ASM_XEP": p_asm_xep(d), "T_ASM_R5": t_asm_r5(d),
        "T_ASM_Q": b4b["T_ASM_Q"], "P1_REV4": relabel_p1(b4b["P1"]),
        "T_WAVE": b4b["T_WAVE"], "T_N50": b4b["T_N50"], "T_RECON": b4b["T_RECON"], "P2_REV4": b4b["P2"],
        "P4_RECON_REV4": b4b["P4_RECON"],
    }
    return b


USES_REPORT = ["T_CA", "T_VA", "T_RELAX", "T_CAL", "T_PARAMS_V3", "T_PARAMS_V2", "T_REF_EXACT", "T_REF_SUB",
               "T_REF_JX", "T_REF_JUMP", "T_REF_N50", "T_ASM_R5", "T_ASM_Q", "T_WAVE", "T_N50", "T_RECON"]
USES_README = ["T_VA_SHORT", "T_CAL", "T_REF_JX", "T_ASM_R5"]
USES_BODY = ["T_VA_SHORT", "T_CAL", "T_REF_EXACT", "T_REF_JX", "T_ASM_R5"]
USES_COMMENT = ["T_CA", "T_VA", "T_RELAX", "T_CAL", "T_PARAMS_V3", "T_REF_EXACT", "T_REF_SUB", "T_REF_JX",
                "T_REF_JUMP", "T_ASM_R5"]


# ============================================================================ documents
def renumber_carried(txt):
    """Sections 5 (model) and 6 (limitations) of the carried text become 7 and 8."""
    rep = [("## 5. Model Specification", "## 7. Model Specification"),
           ("### 5.1 ", "### 7.1 "), ("### 5.2 ", "### 7.2 "), ("### 5.3 ", "### 7.3 "),
           ("Sections 5.1–5.3 and the references", "Sections 7.1–7.3 and the references"),
           ("initiation criterion in Section 5.2", "initiation criterion in Section 7.2"),
           ("superseded by Sections 2–4.", "superseded by Sections 2–6."),
           ("## 6. Limitations and Open Prerequisites", "## 8. Limitations and Open Prerequisites")]
    for a, c in rep:
        if a not in txt:
            raise KeyError(a)
        txt = txt.replace(a, c)
    return txt


def carried_parts():
    with open(REPORT, encoding="utf-8") as f:
        txt = f.read()
    for head in ("## 5. Model Specification", "## 7. Model Specification"):
        if head in txt:
            i5 = txt.index(head)
            break
    i_rep = txt.index("## 9. Reproduction") if "## 9. Reproduction" in txt else txt.index("## 7. Reproduction")
    ir = txt.index("## References")
    model = txt[i5:i_rep]
    if model.startswith("## 5."):
        model = renumber_carried(model)
    lim_extra = ("4. **316L CA calibration (Revision-5):** the v3 316L parameters over-predict the CA stress amplitudes "
                 "also with the physical time basis (Section 2.1); a documented CA re-calibration with recorded targets, "
                 "followed by a new held-out OPARA-830 comparison, is open.\n")
    if lim_extra not in model:
        model = model.rstrip("\n") + "\n" + lim_extra + "\n"
    return {"model_and_limitations": model, "references": txt[ir:]}


def build_report(d, carried):
    b = blocks(d)
    env = d.tb["environment"]
    envs = f"Python {env['python']}, NumPy {env['numpy']}, {env['platform'].split('-')[0]}"
    parts = [
        "# PC-506 Partial Progress (Revision-5): Zero-Refitting 3D FCC Crystal Plasticity Audit for "
        "Variable-Amplitude Loading in AISI 316L",
        "",
        "**Status:** Partial progress. Revision-5 answers the four `revision-5` points: a physical time basis from "
        "the reported test strain rate for the CA checks and both OPARA-830 transitions, including the flagged first "
        "100 `trans_tension` cycles (Section 2); a closed CA calibration audit of all three model variants that states "
        "the scope of the fixed-parameter claim (Section 3); substep and cycle-jump refinement checked separately on "
        "common horizons with matched-grain results and censoring bounds (Section 4); and the ASM Table 6.5 source "
        "check with the normalized 304 ratios labelled as cross-endpoint sequence diagnostics (Section 5). The "
        "retracted v2 Miner-band claims and all quantitative specimen-level 50 µm initiation claims remain "
        "withdrawn. Every table and number in Sections 2–6 is generated from the committed JSON files by "
        "`src/pc506_revision5_build_docs.py`.",
        "",
        "## 1. Scope of Retained Results",
        "1. **Stress-controlled 3D FCC SVE (`src/pc506_316l_model.py`, G = 120 grains, `seed=2026`):** a "
        "grain-level stored-energy threshold-crossing model; results are simulated crossing cycles N_g,th, "
        "reported per discretization setting and common horizon.",
        "2. **Total-strain-controlled 3D FCC SVE (`src/pc506_316l_v3_blind_validation.py`, G = 64 grains):** cyclic "
        "stress and mean-stress relaxation against the OPARA-830 reversal histories (DOI `10.25532/OPARA-830`) on the "
        "physical time basis of the tests, and a two-step sequence diagnostic on annealed 304 SS (ASM Ch. 6, "
        "Table 6.5; G = 48 grains) whose model and experimental endpoints differ.",
        "3. **No specimen-level 50 µm initiation claim:** all life distributions are simulated grain-level "
        "energy-threshold crossing cycles N_g,th.",
        "",
        "## 2. v3 Model on the Physical Time Basis: CA Checks and OPARA-830 (Point 1)",
        b["P_TB"], "",
        "### 2.1 Constant-amplitude checks",
        b["P_CA"], "", b["T_CA"], "",
        "### 2.2 Both OPARA-830 transitions at corresponding reversals",
        b["P_VA"], "", b["T_VA"], "",
        "### 2.3 Mean-stress relaxation after the 1.0 % → 0.1 % drop",
        b["T_RELAX"], "",
        "### 2.4 Flagged cycles 1–100 of `trans_tension`",
        b["P_FLAG"], "",
        "## 3. Constant-Amplitude Calibration Audit and Scope of the Fixed-Parameter Claim (Point 2)",
        b["P_CAL"], "", b["T_CAL"], "",
        "Complete v3 parameter lists, 316L against 304 SS (every changed entry in bold):", "",
        b["T_PARAMS_V3"], "",
        "Complete v2 parameter list (`default_316l_params()`, unchanged since `36e26e9`):", "",
        b["T_PARAMS_V2"], "",
        "## 4. Substep and Cycle-Jump Refinement on Common Horizons (Point 3)",
        b["P_REF"], "", b["RULES"], "",
        "### 4.1 Substep refinement, exact stepping, H = 10⁴",
        b["T_REF_EXACT"], "",
        "### 4.2 Substep refinement at jump_tol = 0.010, H = 10⁴ to 3×10⁶",
        b["T_REF_SUB"], "",
        "### 4.3 Jump refinement against exact stepping, n_sub = 32, H = 10⁴",
        b["T_REF_JX"], "",
        "### 4.4 Jump refinement, n_sub = 32, H = 10⁴ to 3×10⁶",
        b["T_REF_JUMP"], "",
        "### 4.5 Full-cohort KM N50 by setting and horizon",
        b["T_REF_N50"], "",
        b["P_REF_SUM"], "",
        "## 5. ASM Table 6.5 (304 SS): Source Check and Cross-Endpoint Diagnostics (Point 4)",
        b["P_ASM_SRC"], "", b["P_ASM_XEP"], "", b["T_ASM_R5"], "",
        "Full-cohort quantiles (Revision-4, unchanged; script `src/pc506_revision4_asm304.py`):", "",
        b["P1_REV4"], "", b["T_ASM_Q"], "",
        f"The Revision-3 reconciliation tables of Revision-4 are in the report at commit `{REV4_COMMIT[:7]}`.", "",
        "## 6. Revision-4 Results Carried Over (unchanged)",
        "",
        "### 6.1 Applied overload histories",
        b["P2_REV4"], "", b["T_WAVE"], "",
        "### 6.2 Full-cohort medians by setting (Revision-4 horizons)",
        f"Exact runs censored at {d.d4.ol['definitions']['exact_horizon_cycles']:,} cycles, jumped runs at "
        f"{d.d4.ol['definitions']['jump_censor_limit_cycles']:.0e}".replace("e+06", "×10⁶") +
        " (different horizons; Section 4 compares on common horizons).", "",
        b["T_N50"], "",
        "### 6.3 Reconciliation with the archived Revision-3 output",
        b["P4_RECON_REV4"], "", b["T_RECON"], "",
        carried["model_and_limitations"].rstrip(), "",
        "## 9. Reproduction", "",
        "```bash",
        "pip install -r requirements.txt",
        "python src/pc506_revision5_time_basis.py            # Point 1 -> results/rev5_time_basis_opara830.json, results/v3_reversal_stresses_rev5.csv",
        "#   optional: --zips <folder with OPARA-830 constant_amplitude.zip> rebuilds data/opara830_ca_reversals_c1-250.csv",
        "python src/pc506_revision5_calibration_audit.py     # Point 2 -> results/calibration_audit_rev5.json (reads git history if present)",
        "python src/pc506_revision5_refinement_horizons.py   # Point 3 -> results/rev5_refinement_horizons.json, results/per_grain_events_rev5.csv",
        "python src/pc506_revision5_asm_source_rows.py --pdf-values data/asm_table65_pdf_values.json   # Point 4 -> results/asm_table65_source_rows.csv, results/asm_table65_source_check_rev5.json",
        "python src/pc506_revision5_figures.py               # both figures",
        "python src/pc506_revision5_build_docs.py --check    # every table in report and README matches the JSON files",
        "```", "",
        f"Revision-5 outputs were produced on one machine ({envs}; recorded in each JSON). Run times: "
        f"{d.tb['total_elapsed_s'] / 60:.0f} min (time basis), "
        f"{d.ref['run_elapsed_s'] / 60:.0f} min (refinement, {sum(len(v) for v in d.ref['runs'].values())} runs, "
        f"{d.ref['procs']} processes; `PC506_PROCS` changes that). The Revision-4 scripts and outputs from which the "
        "carried tables of Sections 5 and 6 are generated are kept unchanged (`src/pc506_revision4_*`, "
        "`results/*rev4*`), as are earlier revisions' files.", "",
        carried["references"].rstrip(),
        "",
    ]
    return "\n".join(parts)


def build_readme(d):
    b = blocks(d)
    return "\n".join([
        "# PC-506: 3D FCC crystal plasticity audit for variable-amplitude loading of AISI 316L",
        "",
        "Companion repository for the Physics Commons solution issue "
        "[OpenRSI-Foundation/physics-commons#181](https://github.com/OpenRSI-Foundation/physics-commons/issues/181) "
        "(problem PC-506, partial progress). Technical report: `PC-506_submission_report.md`.",
        "",
        "All life distributions are simulated grain-level energy-threshold crossings N_g,th, not specimen-level "
        "crack-initiation lives. The v2 Miner-band claims are retracted.",
        "",
        "## Revision-5 at a glance",
        "",
        "| Point | Change | Files |",
        "| --- | --- | --- |",
        "| 1 | Physical time basis dt = \\|Δε\\|/ε̇ with the reported test rate ε̇ = 4·10⁻³ 1/s for the CA checks and both OPARA-830 transitions; old convention reproduced exactly; flagged `trans_tension` cycles 1–100 used as published and reported with and without | `src/pc506_revision5_time_basis.py`, `results/rev5_time_basis_opara830.json`, `results/v3_reversal_stresses_rev5.csv`, `data/opara830_ca_reversals_c1-250.csv` |",
        "| 2 | Closed CA calibration audit of v2 316L, v3 316L and v3 304 SS: targets with source, procedure, freeze commit from git history, full parameter lists, 316L → 304 changes | `src/pc506_revision5_calibration_audit.py`, `results/calibration_audit_rev5.json` |",
        "| 3 | Substep (n_sub 16/32/64) and jump (tol 0.060/0.025/0.010, exact) refinement separately on common horizons 10⁴–3×10⁶; matched cohorts, censoring bounds, seed and eligibility rule with every effect | `src/pc506_revision5_refinement_horizons.py`, `results/rev5_refinement_horizons.json`, `results/per_grain_events_rev5.csv` |",
        "| 4 | ASM Table 6.5: 9 rows, both CA anchors and the failure criterion compared with the official chapter PDF (p. 150, values read off by the submitter); normalized 304 ratios labelled as cross-endpoint sequence diagnostics | `src/pc506_revision5_asm_source_rows.py`, `data/asm_table65_pdf_values.json`, `results/asm_table65_source_rows.csv`, `results/asm_table65_source_check_rev5.json` |",
        "",
        "### OPARA-830, corresponding strain reversals, physical vs. Revision-4 time basis",
        "",
        b["T_VA_SHORT"],
        "",
        "### Calibration audit",
        "",
        b["T_CAL"],
        "",
        "### Jump refinement against exact stepping (n_sub = 32, H = 10⁴)",
        "",
        b["T_REF_JX"],
        "",
        "### ASM Table 6.5 (304 SS): cross-endpoint sequence diagnostics",
        "",
        b["T_ASM_R5"],
        "",
        "## Reproduction",
        "",
        "```bash",
        "pip install -r requirements.txt",
        "python src/pc506_revision5_time_basis.py",
        "python src/pc506_revision5_calibration_audit.py",
        "python src/pc506_revision5_refinement_horizons.py",
        "python src/pc506_revision5_asm_source_rows.py --pdf-values data/asm_table65_pdf_values.json",
        "python src/pc506_revision5_figures.py",
        "python src/pc506_revision5_build_docs.py --check",
        "```",
        "",
        "## Data",
        "",
        "- `data/opara830_va_reversals_c1-2000.csv` and `data/opara830_ca_reversals_c1-250.csv` are derived from R. "
        "Szlosarek, S. Henkel, P. Nitzsche, *Variable total strain amplitude loading of 316L*, OPARA-830, TU "
        "Bergakademie Freiberg, DOI [10.25532/OPARA-830](https://doi.org/10.25532/OPARA-830), licensed CC BY-NC-SA "
        "4.0; these files are shared under the same license, as are the `exp_*` columns of "
        "`results/v3_reversal_stresses_rev4.csv` and `results/v3_reversal_stresses_rev5.csv`, which repeat their "
        "values. The raw zips are not redistributed here.",
        "- `results/asm_table65_source_rows.csv` lists the ASM Table 6.5 values used by the code with their citation "
        "and check status.",
        "",
    ])


def build_issue_body(d, live, commit):
    b = blocks(d)
    result = "\n".join([
        "> **Revision-5 scope notice:** the v2 stress-controlled Miner-band claims (D = 0.72 / 1.18) remain "
        "retracted as discretization artifacts, and all quantitative specimen-level 50 µm initiation claims remain "
        "withdrawn. All life distributions are simulated grain-level energy-threshold crossings N_g,th, stated per "
        "discretization setting and common horizon. The 304 SS comparison is a cross-endpoint sequence diagnostic.",
        "",
        "**Retained contributions (Revision-5; every table below is generated from the committed JSON files)**",
        "",
        "1. **Total-strain-controlled v3 SVE (G = 64) vs. both OPARA-830 transitions on the physical time basis "
        "(dt = |Δε|/ε̇, ε̇ = 4·10⁻³ 1/s from Szlosarek et al. 2025, p. 619).**",
        "",
        b["P_VA"], "", b["T_VA_SHORT"], "",
        "2. **Calibration audit and scope of the fixed-parameter claim.**",
        "",
        b["T_CAL"], "",
        "3. **Stress-controlled SVE (G = 120, seed 2026): substep and jump refinement on common horizons** (all "
        "horizons and the jumped families: report Section 4).",
        "",
        b["RULES"], "",
        b["T_REF_EXACT"], "", b["T_REF_JX"], "",
        "4. **ASM Table 6.5 (304 SS): cross-endpoint sequence diagnostics.** " + b["P_ASM_SRC"],
        "",
        b["T_ASM_R5"], "",
        "5. **Open prerequisites for full PC-506 resolution:** endpoint calibration of G_c against held-out "
        "same-heat 50 µm surface-replica measurements and a gauge-grain sampling model; a documented 316L CA "
        "re-calibration (the CA over-prediction remains with the physical time basis).",
        "",
        "**Companion repository and artifacts**",
        f"- Repository: {REPO_URL}",
        "- Technical report: `PC-506_submission_report.md` (Sections 2–5 answer revision-5)",
        "- Revision-5 code: `src/pc506_revision5_time_basis.py`, `src/pc506_revision5_calibration_audit.py`, "
        "`src/pc506_revision5_refinement_horizons.py`, `src/pc506_revision5_asm_source_rows.py`, "
        "`src/pc506_revision5_figures.py`, `src/pc506_revision5_build_docs.py`",
        "- Revision-5 data: `results/rev5_time_basis_opara830.json`, `results/v3_reversal_stresses_rev5.csv`, "
        "`data/opara830_ca_reversals_c1-250.csv`, `results/calibration_audit_rev5.json`, "
        "`results/rev5_refinement_horizons.json`, `results/per_grain_events_rev5.csv`, "
        "`results/asm_table65_source_rows.csv`, `results/asm_table65_source_check_rev5.json`",
        "",
        f"![PC-506 Revision-5 refinement on common horizons](https://raw.githubusercontent.com/xallace/pc506-316l-fatigue-initiation/{commit}/figures/pc506_316l_results.png)",
        "",
        f"![PC-506 Revision-5 OPARA-830 on the physical time basis and ASM 304](https://raw.githubusercontent.com/xallace/pc506-316l-fatigue-initiation/{commit}/figures/pc506_v3_blind_validation.png)",
    ])
    out = replace_section(live, "Result", result)
    out = replace_section(out, "Materials", f"{REPO_URL} (commit `{commit}`)")
    tools = replace_section_text(live, "Tools used")
    old = "Claude Code (Anthropic) for Revision-2 repository integration and for Revision-4 code, runs and consistency checks"
    new = ("Claude Code (Anthropic) for Revision-2 repository integration and for Revision-4 and Revision-5 code, runs "
           "and consistency checks")
    if old in tools:
        tools = tools.replace(old, new)
    elif "Revision-5" not in tools:
        tools = tools.rstrip().rstrip(".") + "; Claude Code (Anthropic) for Revision-5 code, runs and consistency checks."
    out = replace_section(out, "Tools used", tools)
    notes = replace_section_text(live, "Notes").split("\n")
    rev_hist = ("- **Revision history:** initial submission (commit `36e26e9`), Revision-1 (commit `04299e2`), "
                "Revision-2 (commit `cbd4bcb`), Revision-3 (commit `bd853a957c09ac335b6065374bbcb7e91748145a`), "
                f"Revision-4 (commit `{REV4_COMMIT}`), Revision-5 (commit `{commit}`). The v2 stress-controlled "
                "two-step Miner-band claims ($D = 0.72 / 1.18$) are retracted as discretization artifacts, and all "
                "quantitative specimen-level $50\\,\\mu\\text{m}$ initiation claims are withdrawn.")
    notes = [rev_hist if ln.startswith("- **Revision history:**") else ln for ln in notes]
    notes = [(ln.replace("Revision-4 outputs record Python/NumPy/platform.",
                         "Revision-4 and Revision-5 outputs record Python/NumPy/platform.")
              .replace("(report Sections 2.3 and 4)", "(report Sections 5 and 6.3)"))
             if ln.startswith("- **Determinism") else ln for ln in notes]
    src_note = ("- **ASM Table 6.5 source status (Revision-5):** the official chapter PDF was not accessible "
                "(ASM Digital Library chapter page: \"You do not currently have access to this chapter\", checked "
                "2026-12-06), so the nine rows, both CA "
                "anchors and the failure criterion are not verified against the printed table; see "
                "`results/asm_table65_source_check_rev5.json`.")
    if "pdf_check" not in d.src and not any(ln.startswith("- **ASM Table 6.5 source status") for ln in notes):
        notes.append(src_note)
    out = replace_section(out, "Notes", "\n".join(notes))
    return out


def build_comment(d, commit):
    b = blocks(d)
    return "\n".join([
        f"**Revision-5** (commit [`{commit[:7]}`]({REPO_URL}/commit/{commit})). Each point refers to the report "
        "section; all tables are generated from the committed JSON files "
        "(`python src/pc506_revision5_build_docs.py --check`).",
        "",
        "**1. Physical time basis, both transitions, flagged cycles (report Section 2).**",
        "",
        b["P_TB"], "", b["P_CA"], "", b["T_CA"], "", b["P_VA"], "", b["T_VA"], "", b["T_RELAX"], "", b["P_FLAG"], "",
        "**2. CA targets, fitting procedure and parameter record (report Section 3).**",
        "",
        b["P_CAL"], "", b["T_CAL"], "", b["T_PARAMS_V3"], "",
        "The complete v2 parameter list is in report Section 3 and in `results/calibration_audit_rev5.json`.",
        "",
        "**3. Substep and cycle-jump refinement separately on common horizons (report Section 4).**",
        "",
        b["P_REF"], "", b["RULES"], "",
        "Substep refinement, exact stepping, H = 10⁴:", "", b["T_REF_EXACT"], "",
        "Substep refinement at jump_tol = 0.010:", "", b["T_REF_SUB"], "",
        "Jump refinement against exact stepping, n_sub = 32, H = 10⁴:", "", b["T_REF_JX"], "",
        "Jump refinement, n_sub = 32:", "", b["T_REF_JUMP"], "",
        b["P_REF_SUM"], "",
        "**4. ASM Table 6.5 rows and cross-endpoint labelling (report Section 5).**",
        "",
        b["P_ASM_SRC"], "", b["P_ASM_XEP"], "", b["T_ASM_R5"], "",
    ])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--issue-dir")
    ap.add_argument("--commit")
    args = ap.parse_args()
    d = D5()
    outputs = {REPORT: build_report(d, carried_parts()), README: build_readme(d)}
    uses = {REPORT: USES_REPORT, README: USES_README}
    if args.issue_dir:
        if not args.commit:
            sys.exit("--issue-dir needs --commit")
        with open(os.path.join(args.issue_dir, "issue181_body_live_before_rev5.md"), encoding="utf-8") as f:
            live = f.read().replace("\r\n", "\n")
        pb = os.path.join(args.issue_dir, "issue_181_body_revision5.md")
        pc = os.path.join(args.issue_dir, "revision5_comment.md")
        outputs[pb] = build_issue_body(d, live, args.commit)
        outputs[pc] = build_comment(d, args.commit)
        uses[pb], uses[pc] = USES_BODY, USES_COMMENT
    bad = 0
    for path, txt in outputs.items():
        if args.check:
            with open(path, encoding="utf-8") as f:
                cur = f.read()
            ok = cur == txt
            bad += not ok
            print(("OK      " if ok else "DIFFERS ") + os.path.relpath(path, REPO) + f"  ({len(txt):,} chars)")
        else:
            with open(path, "w", encoding="utf-8", newline="\n") as f:
                f.write(txt)
            print("wrote", path, f"({len(txt):,} chars)")
    if args.check:
        b = blocks(d)
        for path, keys in uses.items():
            with open(path, encoding="utf-8") as f:
                cur = f.read()
            for k in keys:
                if b[k] not in cur:
                    bad += 1
                    print(f"MISSING {k} in {os.path.relpath(path, REPO)}")
        print("check:", "PASS" if bad == 0 else f"FAIL ({bad})")
        sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
