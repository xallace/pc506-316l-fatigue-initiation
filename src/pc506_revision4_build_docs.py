"""
PC-506 Revision-4: generate every Revision-4 table and every number in the Revision-4 prose from the
committed JSON outputs, so the report, README, issue body and Revision-4 comment cannot disagree.

  python src/pc506_revision4_build_docs.py                      # rewrite PC-506_submission_report.md, README.md
  python src/pc506_revision4_build_docs.py --issue-dir DIR --commit SHA
                                                                # also write DIR/issue_181_body_revision4.md and
                                                                # DIR/revision4_comment.md (needs the live body
                                                                # DIR/issue181_body_live_before_rev4.md)
  python src/pc506_revision4_build_docs.py --check [--issue-dir DIR --commit SHA]
                                                                # regenerate in memory and compare byte for byte

Sources: results/asm304_fullcohort_rev4.json, results/rev4_overload_and_paired.json,
         results/opara830_reversal_errors_rev4.json, results/loading_schedules_rev4.json,
         results/rev3_exact_and_joint_refinement.json (archived Revision-3 output)
"""

import argparse
import json
import os
import re
import sys

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(REPO, "results")
REPORT = os.path.join(REPO, "PC-506_submission_report.md")
README = os.path.join(REPO, "README.md")
REPO_URL = "https://github.com/xallace/pc506-316l-fatigue-initiation"

# Values exactly as printed in the Revision-3 report table (commit bd853a9), quoted for reconciliation only.
REV3_REPORT_TEXT = {
    "exact CA_290 N50": "970", "exact CA_250 N50": "6,387", "exact HiLo N50": "4,867",
    "exact LoHi N50": "6,387", "exact FR OL N50": "6,542",
    "exact Rev-3 'TensileOnly' (= R0 mean-phase) N50": "6,520",
    "sub64_tol010 CA_290 N50": "1,110", "sub64_tol010 CA_250 N50": "7,496",
    "sub64_tol010 HiLo N50": "5,392", "sub64_tol010 LoHi N50": "6,866",
    "sub64_tol010 HiLo D_unc median": "1.019", "sub64_tol010 LoHi D_unc median": "1.011",
    "sub64_tol010 FR OL N50": "7,692", "sub64_tol010 Rev-3 'TensileOnly' (= R0 mean-phase) N50": "7,558",
    "sub32_tol010 CA_250 N50": "7,444", "sub32_tol010 Rev-3 'TensileOnly' (= R0 mean-phase) N50": "7,524",
}
SET_LABEL = {"exact_sub32": "exact (`n_sub=32`, no jump)", "sub32_tol010": "`sub32_tol010`",
             "sub64_tol010": "`sub64_tol010`"}
SETTINGS = ["exact_sub32", "sub32_tol010", "sub64_tol010"]
SCH_LABEL = {"CA_290": "CA ±290 MPa", "CA_250": "CA ±250 MPa", "HiLo_290x302_250": "Hi–Lo `290×302 → 250`",
             "LoHi_250x6729_290": "Lo–Hi `250×6729 → 290`",
             "FR_OL_pm360_then_250": "FR OL: ±360 (cycle 1) → ±250",
             "TO_OL_0_360_0_then_250": "TO OL: 0→+360→0 (cycle 1) → ±250",
             "R0_meanphase_rev3_then_250": "Rev-3 run: 180±180 (cycle 1) → ±250"}


def load(name):
    with open(os.path.join(RES, name), encoding="utf-8") as f:
        return json.load(f)


# ----------------------------------------------------------------------------- formatting
def cyc(x):
    if x is None:
        return "censored"
    return f"{x:,.0f}" if abs(x - round(x)) < 1e-9 else f"{x:,.1f}"


def f3(x):
    return "–" if x is None else f"{x:.3f}"


def f2(x):
    return "–" if x is None else f"{x:.2f}"


def f1(x):
    return "–" if x is None else f"{x:.1f}"


def pct(x):
    return "–" if x is None else f"{x:+.2f}%"


def sgn1(x):
    if x is None:
        return "–"
    v = round(x, 1)
    return f"{(0.0 if v == 0 else v):+.1f}"


def pval(p):
    if p is None:
        return "–"
    return f"{p:.3f}" if p >= 0.001 else f"{p:.1e}"


def table(header, rows, align=None):
    align = align or ["---"] * len(header)
    out = ["| " + " | ".join(header) + " |", "| " + " | ".join(align) + " |"]
    out += ["| " + " | ".join(str(c) for c in r) + " |" for r in rows]
    return "\n".join(out)


# ----------------------------------------------------------------------------- data
class D:
    def __init__(self):
        self.asm = load("asm304_fullcohort_rev4.json")
        self.ol = load("rev4_overload_and_paired.json")
        self.op = load("opara830_reversal_errors_rev4.json")
        self.ls = load("loading_schedules_rev4.json")
        self.a3 = load("rev3_exact_and_joint_refinement.json")
        self.asm3 = load("asm304_extrapolation_audit.json")


# ----------------------------------------------------------------------------- Point 1 tables
def t_asm_quantiles(d):
    a = d.asm
    ca4, ca8 = a["ca_425pct_anchor_check"], a["ca_084pct_baseline"]
    rows = [["CA 4.25 % anchor (N = 100 exp.)", "–", "4.25", "–", cyc(ca4["exact"]["t24_km50"]),
             cyc(ca4["exact"]["t25"]), cyc(ca4["exact"]["midpoint_24_25"]), "40",
             cyc(ca4["extrap40"]["t24_km50"]), cyc(ca4["extrap40"]["midpoint_24_25"]), "–"],
            ["CA 0.84 % baseline (N = 15,000 exp.)", "–", "0.84", "–", cyc(ca8["exact"]["t24_km50"]),
             cyc(ca8["exact"]["t25"]), cyc(ca8["exact"]["midpoint_24_25"]), "80",
             cyc(ca8["extrap80"]["t24_km50"]), cyc(ca8["extrap80"]["midpoint_24_25"]),
             f"{pct(ca8['extrap80_err_vs_exact_pct']['t24_km50'])} / "
             f"{pct(ca8['extrap80_err_vs_exact_pct']['midpoint_24_25'])}"]]
    for t in a["tests"]:
        e, x = t["n2_exact"], t["n2_extrap60"]
        er = t["errors_pct"]["extrap60_vs_exact"]
        rows.append([f"Test {t['test']}", t["n1"], f"{t['delta_eps2_pct']:.2f}", t["n_crossed_block1"],
                     cyc(e["t24_km50"]), cyc(e["t25"]), cyc(e["midpoint_24_25"]), "60",
                     cyc(x["t24_km50"]), cyc(x["midpoint_24_25"]),
                     f"{pct(er['t24_km50'])} / {pct(er['midpoint_24_25'])}"])
    return table(["Case", "n1 (4.25 %)", "Δε2 [%]", "grains crossed in block 1", "exact t(24) = KM N50",
                  "exact t(25)", "exact midpoint", "extrap. horizon", "extrap. t(24)", "extrap. midpoint",
                  "extrap. error t(24) / midpoint"], rows)


def t_asm_ratios(d):
    rows = []
    for t in d.asm["tests"]:
        nr = t["normalized_ratio_tests1_5"]
        rr = t["raw_ratio_pred_over_exp"]
        rows.append([f"Test {t['test']}", f"{t['n2_exp_failure']:,}",
                     "15,000" if t["N2_CA_exp"] else "not tabulated",
                     f3(rr["exact"]["t24_km50"]), f3(rr["exact"]["midpoint_24_25"]),
                     f3(nr["exact"]["t24_km50"]) if nr else "– (no CA reference)",
                     f3(nr["exact"]["midpoint_24_25"]) if nr else "–",
                     f3(nr["extrap"]["t24_km50"]) if nr else "–"])
    return table(["Test", "n2,exp (failure)", "N2,CA,exp", "raw n2,pred/n2,exp exact t(24)",
                  "raw exact midpoint", "normalized exact t(24) (Tests 1–5)", "normalized exact midpoint",
                  "normalized extrap. t(24)"], rows)


def t_asm_recon(d):
    """Archived Revision-3 304 values (results/asm304_extrapolation_audit.json) vs. the Revision-4 re-run."""
    a3 = d.asm3
    ca3 = a3["ca_084pct_baseline"]
    ca4 = d.asm["ca_084pct_baseline"]
    rows = [["CA 0.84 % \"exact\" (Rev-3: nanmedian of crossed subset)", cyc(ca3["N50_model_exact_no_extrap"]),
             cyc(ca4["revision3_subset_nanmedian_reproduced"]), cyc(ca4["exact"]["t24_km50"])],
            ["CA 0.84 % extrap80 (np.median = midpoint)", cyc(ca3["N50_model_extrap80"]),
             cyc(ca4["extrap80"]["midpoint_24_25"]), cyc(ca4["extrap80"]["t24_km50"])]]
    for t3, t4 in zip(a3["tests"], d.asm["tests"]):
        assert t3["test"] == t4["test"]
        rows.append([f"Test {t3['test']} exact (24th crossing)", cyc(t3["n2_pred_exact_no_extrap"]),
                     cyc(t4["n2_exact"]["t24_km50"]), cyc(t4["n2_exact"]["t24_km50"])])
        rows.append([f"Test {t3['test']} extrap60 (np.median = midpoint)", cyc(t3["n2_pred_extrap60"]),
                     cyc(t4["n2_extrap60"]["midpoint_24_25"]), cyc(t4["n2_extrap60"]["t24_km50"])])
    return table(["Quantity (Revision-3 definition)", "archived Rev-3 JSON", "Rev-4 re-run, same definition",
                  "Rev-4 value, KM t(24)"], rows)


def asm_recon_facts(d):
    diffs = []
    for t3, t4 in zip(d.asm3["tests"], d.asm["tests"]):
        a, b = t3["n2_pred_exact_no_extrap"], t4["n2_exact"]["t24_km50"]
        diffs.append((b - a, 100.0 * (b - a) / a))
    i = max(range(len(diffs)), key=lambda k: abs(diffs[k][1]))
    return {"max_cyc": f"{diffs[i][0]:+.0f}", "max_pct": f"{diffs[i][1]:+.2f}%",
            "n_identical": sum(1 for x in diffs if x[0] == 0)}


def asm_facts(d):
    a = d.asm
    ca8 = a["ca_084pct_baseline"]
    errs = [t["errors_pct"]["extrap60_vs_exact"]["t24_km50"] for t in a["tests"]]
    errs_m = [t["errors_pct"]["extrap60_vs_exact"]["midpoint_24_25"] for t in a["tests"]]
    nr = [t["normalized_ratio_tests1_5"]["exact"]["t24_km50"] for t in a["tests"] if t["normalized_ratio_tests1_5"]]
    raw = [t["raw_ratio_pred_over_exp"]["exact"]["t24_km50"] for t in a["tests"]]
    per_grain = [x for x in ca8["init_cycle_exact_per_grain"] if x is not None]
    sub = ca8["revision3_subset_nanmedian_reproduced"]
    a3 = d.asm3["ca_084pct_baseline"]
    env = a["environment"]
    return {
        "rev3_rank": 1 + sum(1 for x in per_grain if x < sub),
        "rev3_ca_err": f"{100*(a3['N50_model_extrap80'] - a3['N50_model_exact_no_extrap'])/a3['N50_model_exact_no_extrap']:+.1f} %",
        "env": f"Python {env['python']}, NumPy {env['numpy']}, {env['platform'].split('-')[0]}",
        "n1_exp": f"{a['ca_425pct_anchor_check']['N1_CA_exp']:,.0f}",
        "n2_exp": f"{ca8['N2_CA_exp']:,.0f}",
        "gc": f"{a['Gc_frozen_J_m2']:,.1f}",
        "ca_ex": cyc(ca8["exact"]["t24_km50"]), "ca_ex25": cyc(ca8["exact"]["t25"]),
        "ca_mid": cyc(ca8["exact"]["midpoint_24_25"]),
        "ca_x80": cyc(ca8["extrap80"]["t24_km50"]),
        "ca_err": pct(ca8["extrap80_err_vs_exact_pct"]["t24_km50"]),
        "ca_ratio": f3(ca8["ratio_exact_t24_over_exp"]),
        "rev3_sub": cyc(ca8["revision3_subset_nanmedian_reproduced"]),
        "err60_min": pct(min(errs)), "err60_max": pct(max(errs)),
        "err60m_min": pct(min(errs_m)), "err60m_max": pct(max(errs_m)),
        "nr_min": f3(min(nr)), "nr_max": f3(max(nr)), "raw_min": f3(min(raw)), "raw_max": f3(max(raw)),
        "ca4_ex": cyc(a["ca_425pct_anchor_check"]["exact"]["t24_km50"]),
        "ca4_x40": cyc(a["ca_425pct_anchor_check"]["extrap40"]["t24_km50"]),
    }


# ----------------------------------------------------------------------------- Point 2 tables
def t_waveforms(d):
    ws = d.ol["waveform_summary"]
    lw = d.ls["overload_waveforms"]
    form = {"FR_OL_pm360_then_250": "σ = 360 sin(2πt)", "TO_OL_0_360_0_then_250": "σ = 180 (1 − cos 2πt)",
            "R0_meanphase_rev3_then_250": "σ = 180 + 180 sin(2πt)"}
    rows = []
    for key, v in ws.items():
        sch, n = key.split("|")
        rows.append([SCH_LABEL[sch], form[sch], n[1:], f"{v['cycle1_first_sample_MPa']:.2f} / "
                     f"{v['cycle1_last_sample_MPa']:.2f}", f"{v['cycle1_min_MPa']:.2f} / {v['cycle1_max_MPa']:.2f}",
                     f"{v['cycle1_argmax_t_fraction']:.4f}", v["cycle1_n_samples_below_0"]])
    assert set(lw) >= {"FR_OL_pm360_then_250", "TO_OL_0_360_0_then_250", "R0_meanphase_rev3_then_250"}
    return table(["Schedule", "cycle 1, t in s (period 1 s)", "n_sub", "first / last sample [MPa]",
                  "min / max sample [MPa]", "t of max sample [s]", "samples < 0"], rows)


def t_n50(d):
    r = d.ol["results"]
    st = d.ol["settings"]
    rows = []
    for sch in SCH_LABEL:
        cells = [SCH_LABEL[sch]]
        for s in SETTINGS:
            km = st[s]["runs"][sch]["km"]
            cells.append(f"{cyc(km['N50_km'])} ({km['n_crossed']}/120)")
        rows.append(cells)
    for sch in ("FR_OL_pm360_then_250", "TO_OL_0_360_0_then_250", "R0_meanphase_rev3_then_250"):
        rows.append([f"N50 ratio {SCH_LABEL[sch].split(':')[0]} / CA 250"] +
                    [f3(r[s]["N50_ratio_vs_CA250"][sch]) for s in SETTINGS])
    hdr = ["Schedule (KM N50, crossed/120 at the horizon)",
           f"exact, `n_sub=32`, horizon {d.ol['definitions']['exact_horizon_cycles']:,}",
           "`sub32_tol010`, horizon 3×10⁶", "`sub64_tol010`, horizon 3×10⁶"]
    return table(hdr, rows)


def t_recon(d):
    rows = []
    for q in d.ol["reproduction_of_archived_rev3"]:
        a, b = q["archived_rev3"], q["rerun_rev4"]
        is_d = "D_unc" in q["quantity"]
        fa = f3(a) if is_d else cyc(a)
        fb = f3(b) if is_d else cyc(b)
        txt = REV3_REPORT_TEXT[q["quantity"]]
        # a transcription error is a printed value that no rounding or truncation of the archived value explains
        tol = 0.0005 if is_d else 1.0
        flag = "" if abs(float(txt.replace(",", "")) - a) < tol else " **(transcription error)**"
        rd = q["rel_diff"]
        rows.append([q["quantity"], txt + flag, fa, fb, "0 (identical)" if rd == 0 else f"{100*rd:+.3f}%"])
    return table(["Quantity", "Rev-3 report text", "archived Rev-3 JSON", "Rev-4 re-run (this machine)",
                  "re-run vs. archived"], rows)


def recon_typos(d):
    out = {}
    for q in d.ol["reproduction_of_archived_rev3"]:
        if q["quantity"] in ("sub64_tol010 HiLo N50", "sub64_tol010 LoHi N50"):
            out[q["quantity"]] = cyc(q["archived_rev3"])
    return out


def t_miner(d):
    rows = []
    for s in SETTINGS:
        for k, lab in (("miner_HiLo", "Hi–Lo"), ("miner_LoHi", "Lo–Hi")):
            m = d.ol["results"][s][k]
            rows.append([SET_LABEL[s], lab, m["n_survived_b1_crossed_b2"], m["n_uncensored_both_ca"],
                         f"{f3(m['D_uncensored_median'])} [{f3(m['D_uncensored_q25'])}–{f3(m['D_uncensored_q75'])}]",
                         f"[{f3(m['D_all_eligible_lower_bound_median'])}, {f3(m['D_all_eligible_upper_bound_median'])}]"])
    return table(["Setting", "Sequence", "survived B1, crossed B2", "uncensored in both CA runs",
                  "D median [IQR], uncensored", "median bounds over all B2 crossings"], rows)


EFF = [("D_HiLo", "Hi–Lo Miner D"), ("D_LoHi", "Lo–Hi Miner D"), ("ratio_FR_OL", "FR OL N_OL/N_CA250"),
       ("ratio_TO_OL", "TO OL N_OL/N_CA250"), ("ratio_R0_meanphase_rev3", "Rev-3 R0 run N_OL/N_CA250")]


def t_paired(d):
    pe = d.ol["paired_effects_matched_cohort"]
    rows = []
    for k, lab in EFF:
        e = pe[k]
        cells = [lab, e["n_matched"]]
        for s in SETTINGS:
            b = e["by_setting"][s]
            cells.append(f"{f3(b['median'])} [{f3(b['q25'])}–{f3(b['q75'])}]")
        pdv = e["paired_differences_vs_exact"]
        cells.append(f"{f3(pdv['sub32_tol010']['max_abs'])} / {f3(pdv['sub64_tol010']['max_abs'])}")
        cells.append(f3(e["spread_of_medians_across_settings"]))
        cells.append(" / ".join(pval(e["by_setting"][s]["sign_test_vs_1"]["p_two_sided"]) for s in SETTINGS))
        rows.append(cells)
    return table(["Per-grain effect", "matched grains", "exact median [IQR]", "`sub32_tol010` median [IQR]",
                  "`sub64_tol010` median [IQR]", "max |Δ| vs. exact (sub32 / sub64)", "spread of medians",
                  "sign test p vs. 1 (exact / sub32 / sub64)"], rows)


# ----------------------------------------------------------------------------- Point 3 tables
WIN = [("block1_cycles_1_1000", "Block 1 (1–1000)"), ("block2_cycles_1001_2000", "Block 2 (1001–2000)"),
       ("relaxation_window_1001_1400", "Relaxation 1001–1400")]
MODES = [("compression_transition", "`trans_comp`"), ("tension_transition", "`trans_tension`")]


def t_opara(d):
    rows = []
    for m, ml in MODES:
        for w, wl in WIN:
            x = d.op["modes"][m]["windows"][w]
            rows.append([ml, wl, f2(x["amplitude_reversal"]["rmse_MPa"]), sgn1(x["amplitude_reversal"]["bias_MPa"]),
                         f2(x["mean_stress_reversal"]["rmse_MPa"]), sgn1(x["mean_stress_reversal"]["bias_MPa"]),
                         f2(x["mean_stress_loopmaxmin_rev3"]["rmse_MPa"])])
    return table(["Test", "Window", "σa RMSE [MPa]", "σa bias [MPa]", "σm RMSE [MPa]", "σm bias [MPa]",
                  "σm RMSE, Rev-3 loop max/min [MPa]"], rows)


def t_opara_spots(d):
    rows = []
    for m, ml in MODES:
        sp = d.op["modes"][m]["spot_cycles"]
        for n in ("1000", "1001", "1002", "1150", "1350"):
            s = sp[n]
            rows.append([ml, n, f"{s['exp_sa']:.1f} / {sgn1(s['exp_sm'])}", f"{s['model_sa']:.1f} / {sgn1(s['model_sm'])}",
                         f"{s['model_sa_loopmaxmin_rev3']:.1f} / {sgn1(s['model_sm_loopmaxmin_rev3'])}"])
    return table(["Test", "Cycle", "OPARA-830 σa / σm [MPa]", "model at reversals σa / σm [MPa]",
                  "Rev-3 loop max/min σa / σm [MPa]"], rows)


# ----------------------------------------------------------------------------- shared text
def fact_paired(d):
    pe = d.ol["paired_effects_matched_cohort"]
    devs = []
    for k, _ in EFF[:4]:
        for s in SETTINGS:
            m = pe[k]["by_setting"][s]["median"]
            if m is not None:
                devs.append(abs(m - 1.0))
    spreads = [pe[k]["spread_of_medians_across_settings"] for k, _ in EFF[:4]
               if pe[k]["spread_of_medians_across_settings"] is not None]
    lines = []
    for k, lab in EFF[:4]:
        meds = [pe[k]["by_setting"][s]["median"] for s in SETTINGS]
        side = ("above unity in all three settings" if all(m > 1 for m in meds) else
                "below unity in all three settings" if all(m < 1 for m in meds) else
                "on different sides of unity depending on the setting")
        mx = max(pe[k]["paired_differences_vs_exact"][s]["max_abs"] for s in SETTINGS[1:])
        lines.append(f"- {lab} (n = {pe[k]['n_matched']}): medians {' / '.join(f3(m) for m in meds)} "
                     f"(exact / `sub32_tol010` / `sub64_tol010`), {side}; the largest change of a single grain's "
                     f"value against exact stepping is {f3(mx)}.")
    above = [k for k, _ in EFF[:4] if all(pe[k]["by_setting"][s]["median"] > 1 for s in SETTINGS)]
    mixed = [lab for k, lab in EFF[:4] if k not in above and
             not all(pe[k]["by_setting"][s]["median"] < 1 for s in SETTINGS)]
    dev_above = [abs(pe[k]["by_setting"][s]["median"] - 1.0) for k in above for s in SETTINGS]
    return {"dev_min": f"{100*min(devs):.1f}%", "dev_max": f"{100*max(devs):.1f}%",
            "dev_above_min": f"{100*min(dev_above):.1f}%" if dev_above else "–",
            "dev_above_max": f"{100*max(dev_above):.1f}%" if dev_above else "–",
            "above": ", ".join(lab for k, lab in EFF[:4] if k in above), "mixed": ", ".join(mixed),
            "lines": "\n".join(lines),
            "spread_max": f3(max(spreads)), "H": f"{d.ol['definitions']['exact_horizon_cycles']:,}"}


def recon_facts(d):
    exact = [q for q in d.ol["reproduction_of_archived_rev3"] if q["quantity"].startswith("exact")]
    jumped = [q for q in d.ol["reproduction_of_archived_rev3"] if not q["quantity"].startswith("exact")]
    jm = max(jumped, key=lambda q: abs(q["rel_diff"]))
    return {"n_exact": len(exact), "n_exact_same": sum(1 for q in exact if q["rel_diff"] == 0),
            "j_max_q": jm["quantity"], "j_max": f"{100*jm['rel_diff']:+.2f}%",
            "ca290_64": next(q for q in jumped if q["quantity"] == "sub64_tol010 CA_290 N50")["rel_diff"]}


def blocks(d):
    """All generated Markdown blocks (shared by report, README, issue body and comment)."""
    af = asm_facts(d)
    fp = fact_paired(d)
    ty = recon_typos(d)
    b = {}
    b["T_ASM_Q"] = t_asm_quantiles(d)
    b["T_ASM_R"] = t_asm_ratios(d)
    b["T_WAVE"] = t_waveforms(d)
    b["T_N50"] = t_n50(d)
    b["T_RECON"] = t_recon(d)
    b["T_MINER"] = t_miner(d)
    b["T_PAIRED"] = t_paired(d)
    b["T_OPARA"] = t_opara(d)
    b["T_OPARA_SPOTS"] = t_opara_spots(d)
    b["P1"] = (
        f"Revision-3 compared three different quantiles: the CA 0.84 % \"exact\" baseline was `np.nanmedian` of the "
        f"grains crossed when 52 % had crossed (re-run here: {af['rev3_sub']} cycles, rank {af['rev3_rank']} of 48), the "
        f"two-step \"exact\" values were the 24th crossing, and the extrapolated values were `np.median` of 48 "
        f"(midpoint of ranks 24 and 25). Revision-4 uses one definition everywhere: the Kaplan–Meier 50th percentile "
        f"of all G = 48 grains, t(24) = 24th ordered crossing (censoring only at the horizon), and also reports "
        f"t(25) and the midpoint. \"Exact\" steps cycle by cycle until 25 grains have crossed, so both ranks are "
        f"observed events. G_c stays frozen at {af['gc']} J/m² (same 4.25 % calibration as Revision-3; at 4.25 % "
        f"exact t(24) = {af['ca4_ex']} vs. extrapolated {af['ca4_x40']}).\n\n"
        f"Corrected CA 0.84 % baseline: exact t(24) = **{af['ca_ex']}** (t(25) = {af['ca_ex25']}, midpoint "
        f"{af['ca_mid']}), 80-cycle extrapolation t(24) = {af['ca_x80']} ({af['ca_err']}); ratio to N2,exp = {af['n2_exp']}: "
        f"{af['ca_ratio']}. The 60-cycle block-2 extrapolation deviates from exact stepping by {af['err60_min']} to "
        f"{af['err60_max']} on t(24) ({af['err60m_min']} to {af['err60m_max']} on the midpoint) across all 9 tests. "
        f"Raw exact ratios n2,pred/n2,exp: {af['raw_min']}–{af['raw_max']}. CA-baseline-normalized ratios (Tests 1–5 "
        f"only, same quantile and method in numerator and denominator): {af['nr_min']}–{af['nr_max']}. Tests 6–9 have "
        f"no tabulated CA life at their Δε2 and are reported raw only.")
    ar = asm_recon_facts(d)
    b["T_ASM_RECON"] = t_asm_recon(d)
    b["P1_RECON"] = (
        f"Consequence for Revision-3: its CA 0.84 % \"exact\" value {af['rev3_sub']} (reproduced exactly on this "
        f"machine) was not a median of the cohort, so the reported \"{af['rev3_ca_err']}\" error of the 80-cycle extrapolation "
        f"and the normalized ratios built on it are withdrawn; on one definition the CA extrapolation error is "
        f"{af['ca_err']}. Re-running the Revision-3 two-step definitions on this machine ({af['env']}) "
        f"reproduces {ar['n_identical']} of 9 exact values identically; the largest difference from "
        f"the archived Revision-3 run (different machine) is {ar['max_cyc']} cycles ({ar['max_pct']}). The cause of "
        f"this machine dependence was not isolated; all Revision-4 numbers come from one machine and record its "
        f"environment in the JSON.")
    b["P1_SRC"] = (
        "Source rows: `results/asm_table65_source_rows.csv` (9 rows: test, n1, Δε1, Δε2, n2,exp, N1,CA,exp, N2,CA,exp, "
        "citation, endpoint). Citation: Manson & Halford, *Fatigue and Durability of Structural Materials* (ASM "
        "International, 2006), Ch. 6, Table 6.5, p. 150, DOI `10.31399/asm.tb.fdsm.t69870123`. Endpoint: specimen "
        "failure life under total-strain control, not the simulated grain-level crossing. The rows are the values "
        "used by the code since commit `9aca944`; they were not re-read against the printed table in this revision "
        "(column `source_check`).")
    b["P2"] = (
        "Revision-3 labelled `run_single_cycle(360.0, 0.0)` as a tensile-only excursion 0 → +360 → 0. That call "
        "applies σ = 180 + 180 sin(2πt), i.e. 180 → 360 → 180 → 0 → 180 MPa: an R = 0 sine that starts and ends at "
        "the mean. It is kept only as a labelled reference (\"Rev-3 run\"). Revision-4 adds a true tensile-only "
        "excursion σ = 180 (1 − cos 2πt), 0 → +360 → 0 MPa, R = 0, no compressive sample, on the same midpoint grid "
        "(t = (k + 0.5)/n s, dt = 1/n s, period 1 s, γ̇0 in 1/s). The fully reversed overload is σ = 360 sin(2πt), "
        "tension first, sinusoidal (Revision-3 called it triangular). Cycle 2 onward is σ = 250 sin(2πt) in every "
        "schedule. Every applied substep stress of cycles 1 and 2 (n = 32 and 64) is recorded from the solver call "
        "itself in `results/overload_waveforms_rev4.csv`; labels and code calls are in "
        "`results/loading_schedules_rev4.json`.")
    rf = recon_facts(d)
    b["P4_RECON"] = (
        f"The two Revision-3 report cells were transcription errors: `sub64_tol010` Hi–Lo N50 is "
        f"{ty['sub64_tol010 HiLo N50']} and Lo–Hi N50 is {ty['sub64_tol010 LoHi N50']} in the archived "
        f"`results/rev3_exact_and_joint_refinement.json` (report text: {REV3_REPORT_TEXT['sub64_tol010 HiLo N50']} and {REV3_REPORT_TEXT['sub64_tol010 LoHi N50']}). All Revision-4 tables are "
        f"generated from the JSON files by `src/pc506_revision4_build_docs.py`. Re-running every archived quantity "
        f"on this machine reproduces {rf['n_exact_same']} of {rf['n_exact']} exact no-jump values identically; the "
        f"jumped values that depend on the 250 MPa block differ from the archived run (different machine) by up to "
        f"{rf['j_max']} ({rf['j_max_q']}), consistent with the platform dependence of the cycle jump disclosed in "
        f"Revision-2. The Revision-4 tables use the re-run values of this machine throughout; the archived values "
        f"are listed for reconciliation only.")
    b["P4_PAIRED"] = (
        f"Paired effects: every schedule was re-run in the three settings with identical code paths; exact runs are "
        f"right-censored at {fp['H']} cycles, jumped runs at 3×10⁶. Per-grain Miner sums and overload ratios are "
        f"compared on the grains for which the effect is defined and uncensored in all three settings (matched "
        f"cohort):\n\n{fp['lines']}\n\n"
        f"{fp['above']} stay above unity in every setting, by {fp['dev_above_min']} to {fp['dev_above_max']}; "
        f"{fp['mixed']} is not resolved by these discretizations. The medians of one effect differ between "
        f"settings by up to {fp['spread_max']}, and single grains move far more. These small deviations from "
        f"unity are therefore stated only together with their setting and censoring rule: they hold for grains "
        f"that cross before {fp['H']} cycles in every exact run (early crossers, not the full cohort), they are "
        f"grain-level energy crossings, and they are not specimen-level sequence or overload effects.")
    zip_mb = f"{sum(v['bytes'] for v in d.op['source_dataset']['raw_files'].values()) / 1e6:.1f}"
    b["P3"] = (
        "Preprocessing: `src/opara830_cycle_summary.py` (unchanged copy of the script that produced the cycle "
        "summary) reads the `*_peaks.txt` files straight from the OPARA-830 zips; `src/pc506_revision4_opara830_reversals.py "
        "--zips <folder>` writes the reversal rows of cycles 1–2000 of both variable-amplitude tests to "
        f"`data/opara830_va_reversals_c1-2000.csv` (values unchanged, CC BY-NC-SA 4.0). The raw zips ({zip_mb} MB, "
        "SHA-256 in `results/opara830_reversal_errors_rev4.json`) are not committed. Dependencies: NumPy and "
        "Matplotlib only (pandas is needed only for the superseded Revision-3 script).\n\n"
        "Pairing: OPARA-830 cycle N = reversal N + reversal N + 0.5 (`trans_comp`: N tensile; `trans_tension`: N "
        "compressive). The model stress is taken at the substep whose strain target is the same turning point "
        "(substeps 8 and 16 of 16), in the same order, so cycle 1001 is compared at its ±0.1 % reversals and the "
        "unloading ramp from ±1.0 % no longer enters. σa and σm are formed from the two reversal stresses; "
        "bias = mean(model − experiment). Cycle-resolved values: `results/v3_reversal_stresses_rev4.csv`.")
    return b


# ----------------------------------------------------------------------------- documents
def build_report(d, carried):
    b = blocks(d)
    parts = [
        "# PC-506 Partial Progress (Revision-4): Zero-Refitting 3D FCC Crystal Plasticity Audit for "
        "Variable-Amplitude Loading in AISI 316L",
        "",
        "**Status:** Partial progress. Revision-4 answers the four `revision-4` points: one full-cohort survival "
        "quantile for the 304 comparison with auditable source rows (Section 4), recorded overload histories with a "
        "true tensile-only excursion (Section 2.1), an OPARA-830 comparison at corresponding strain reversals with "
        "its preprocessing (Section 3), and medians reconciled with the archived output plus paired grain-level "
        "effects across settings (Section 2.2–2.4). The retracted v2 Miner-band claims and all quantitative "
        "specimen-level 50 µm initiation claims remain withdrawn. Every table and number in Sections 2–4 is "
        "generated from the committed JSON files by `src/pc506_revision4_build_docs.py`.",
        "",
        "## 1. Scope of Retained Results",
        "1. **Stress-controlled 3D FCC SVE (`src/pc506_316l_model.py`, G = 120 grains, `seed=2026`):** a "
        "grain-level stored-energy threshold-crossing model; results are simulated crossing cycles N_g,th, "
        "reported per discretization setting.",
        "2. **Total-strain-controlled 3D FCC SVE (`src/pc506_316l_v3_blind_validation.py`, G = 64 grains):** blind "
        "cyclic stress and mean-stress relaxation against the OPARA-830 reversal histories (DOI `10.25532/OPARA-830`) "
        "and a two-step check on annealed 304 SS (ASM Ch. 6, Table 6.5; G = 48 grains).",
        "3. **No specimen-level 50 µm initiation claim:** all life distributions are simulated grain-level "
        "energy-threshold crossing cycles N_g,th.",
        "",
        "## 2. Stress-Controlled SVE: Overload Histories, Medians and Paired Effects (Points 2 and 4)",
        "",
        "### 2.1 Applied overload histories",
        b["P2"], "", b["T_WAVE"], "",
        "### 2.2 Full-cohort medians by setting",
        "Scripts: `src/pc506_revision4_overload_and_paired.py` → `results/rev4_overload_and_paired.json`, "
        "`results/per_grain_events_rev4.csv` (every grain, run and setting; censored rows marked).", "",
        b["T_N50"], "",
        "### 2.3 Reconciliation with the archived Revision-3 output",
        b["P4_RECON"], "", b["T_RECON"], "",
        "### 2.4 Miner sums and paired grain-level effects",
        b["T_MINER"], "", b["P4_PAIRED"], "", b["T_PAIRED"], "",
        "## 3. v3 Model vs. OPARA-830 at Corresponding Strain Reversals (Point 3)",
        b["P3"], "", b["T_OPARA"], "", b["T_OPARA_SPOTS"], "",
        "## 4. ASM Table 6.5 (304 SS): One Full-Cohort Survival Quantile (Point 1)",
        "Script: `src/pc506_revision4_asm304.py` → `results/asm304_fullcohort_rev4.json`. n2 = level-2 cycles "
        "from the start of block 2 to the k-th crossing of all 48 grains.", "",
        b["P1"], "", b["T_ASM_Q"], "", b["T_ASM_R"], "", b["P1_RECON"], "", b["T_ASM_RECON"], "",
        b["P1_SRC"], "",
        carried["model_and_limitations"].rstrip(), "",
        "## 7. Reproduction", "",
        "```bash",
        "pip install -r requirements.txt",
        "python src/pc506_revision4_asm304.py                 # Point 1 -> results/asm304_fullcohort_rev4.json, results/asm_table65_source_rows.csv",
        "python src/pc506_revision4_overload_and_paired.py    # Points 2, 4 -> results/rev4_overload_and_paired.json, per_grain_events_rev4.csv, overload_waveforms_rev4.csv, loading_schedules_rev4.json",
        "python src/pc506_revision4_opara830_reversals.py     # Point 3 -> results/v3_reversal_stresses_rev4.csv, results/opara830_reversal_errors_rev4.json",
        "#   optional: --zips <folder with OPARA-830 variable_amplitude.zip> rebuilds data/opara830_va_reversals_c1-2000.csv",
        "python src/opara830_cycle_summary.py --dir <folder with both OPARA-830 zips> --out opara830_cycle_summary.csv",
        "python src/pc506_revision4_figures.py                # both figures from the Revision-4 outputs",
        "python src/pc506_revision4_build_docs.py --check     # tables in report and README match the JSON files",
        "```", "",
        f"Revision-4 outputs were produced on one machine ({asm_facts(d)['env']}; recorded in each JSON). Earlier revisions' scripts and outputs are kept unchanged (`src/pc506_revision1_*` to "
        "`src/pc506_revision3_*`, `results/*rev2*`, `results/*rev3*`); `src/pc506_revision3_v3_and_304.py` needs "
        "pandas and contains the superseded 304 quantile.", "",
        # author list of reference 10 corrected against Crossref (10.1080/14786435.2025.2533966), checked 2026-12-05
        carried["references"].replace(
            "10. P. Szlosarek, A. Pawar, S. Henkel, *Variable strain",
            "10. R. Szlosarek, V. H. Pawar, S. Henkel, P. Nitzsche, M. Kröger, H. Biermann, *Variable strain").rstrip(),
        "",
    ]
    return "\n".join(parts)


def carried_parts():
    with open(REPORT, encoding="utf-8") as f:
        txt = f.read()
    i5 = txt.index("## 5. Model Specification")
    i7 = txt.index("## 7. Reproduction")
    ir = txt.index("## References")
    return {"model_and_limitations": txt[i5:i7], "references": txt[ir:]}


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
        "## Revision-4 at a glance",
        "",
        "| Point | Change | Files |",
        "| --- | --- | --- |",
        "| 1 | One full-cohort survival quantile (KM 50th percentile = rank 24 of 48, plus rank 25 and midpoint) for the 304 CA baseline, extrapolated and exact two-step methods; Revision-3 `np.nanmedian` bug removed; source rows exported | `src/pc506_revision4_asm304.py`, `results/asm304_fullcohort_rev4.json`, `results/asm_table65_source_rows.csv` |",
        "| 2 | Applied overload histories recorded per substep; true tensile-only excursion 0 → +360 → 0 MPa; the Revision-3 \"tensile-only\" run relabelled (it was 180 ± 180 MPa) | `src/pc506_revision4_overload_and_paired.py`, `results/overload_waveforms_rev4.csv`, `results/loading_schedules_rev4.json` |",
        "| 3 | OPARA-830 preprocessing committed; model and experiment compared at the same strain reversals; amplitude/mean RMSE, bias and relaxation-window error for both blocks and both tests | `src/opara830_cycle_summary.py`, `src/pc506_revision4_opara830_reversals.py`, `data/opara830_va_reversals_c1-2000.csv`, `results/v3_reversal_stresses_rev4.csv`, `results/opara830_reversal_errors_rev4.json` |",
        "| 4 | Two Revision-3 transcription errors corrected; paired grain-level effects on a matched cohort across three settings; all tables generated from JSON | `results/rev4_overload_and_paired.json`, `results/per_grain_events_rev4.csv`, `src/pc506_revision4_build_docs.py` |",
        "",
        "### Paired grain-level effects (matched uncensored cohort)",
        "",
        b["T_PAIRED"],
        "",
        "### OPARA-830, corresponding strain reversals",
        "",
        b["T_OPARA"],
        "",
        "### ASM Table 6.5 (304 SS), exact stepping, KM 50th percentile",
        "",
        b["T_ASM_R"],
        "",
        "## Reproduction",
        "",
        "```bash",
        "pip install -r requirements.txt",
        "python src/pc506_revision4_asm304.py",
        "python src/pc506_revision4_overload_and_paired.py",
        "python src/pc506_revision4_opara830_reversals.py",
        "python src/pc506_revision4_figures.py",
        "python src/pc506_revision4_build_docs.py --check",
        "```",
        "",
        f"Run times on the test machine ({asm_facts(d)['env']}, recorded as `total_elapsed_s` in each JSON): "
        f"{d.asm['total_elapsed_s'] / 60:.0f} min (304), {d.ol['total_elapsed_s'] / 60:.0f} min (overload and paired "
        f"effects, 6 processes; `PC506_PROCS` changes that), {d.op['total_elapsed_s'] / 60:.0f} min (OPARA-830).",
        "",
        "## Data",
        "",
        "- `data/opara830_va_reversals_c1-2000.csv` is derived from R. Szlosarek, S. Henkel, P. Nitzsche, *Variable "
        "total strain amplitude loading of 316L*, OPARA-830, TU Bergakademie Freiberg, DOI "
        "[10.25532/OPARA-830](https://doi.org/10.25532/OPARA-830), licensed CC BY-NC-SA 4.0; this file is shared "
        "under the same license, as are the `exp_*` columns of `results/v3_reversal_stresses_rev4.csv`, which repeat "
        "its values. The raw zips are not redistributed here.",
        "- `results/asm_table65_source_rows.csv` lists the ASM Table 6.5 values used by the code with their citation.",
        "",
    ])


def build_issue_body(d, live, commit):
    b = blocks(d)
    result = "\n".join([
        "> **Revision-4 scope notice:** the v2 stress-controlled Miner-band claims (D = 0.72 / 1.18) remain "
        "retracted as discretization artifacts, and all quantitative specimen-level 50 µm initiation claims remain "
        "withdrawn. All life distributions are simulated grain-level energy-threshold crossings N_g,th, stated per "
        "discretization setting.",
        "",
        "**Retained contributions (Revision-4; every table below is generated from the committed JSON files)**",
        "",
        "1. **Stress-controlled 3D FCC SVE (G = 120, AISI 316L): overload histories and paired effects.**",
        "",
        b["P2"], "", b["T_N50"], "", b["P4_PAIRED"], "", b["T_PAIRED"], "",
        "2. **Total-strain-controlled v3 SVE (G = 64) vs. OPARA-830 at corresponding strain reversals.**",
        "",
        b["T_OPARA"], "",
        "3. **ASM Table 6.5 (304 SS), one full-cohort quantile (KM 50th percentile = rank 24 of 48).**",
        "",
        b["T_ASM_R"], "",
        "4. **Open prerequisites for full PC-506 resolution:** endpoint calibration of G_c against held-out "
        "same-heat 50 µm surface-replica measurements and a gauge-grain sampling model.",
        "",
        "**Companion repository and artifacts**",
        f"- Repository: {REPO_URL}",
        "- Technical report: `PC-506_submission_report.md` (Sections 2–4 answer revision-4)",
        "- Revision-4 code: `src/pc506_revision4_asm304.py`, `src/pc506_revision4_overload_and_paired.py`, "
        "`src/pc506_revision4_opara830_reversals.py`, `src/opara830_cycle_summary.py`, "
        "`src/pc506_revision4_figures.py`, `src/pc506_revision4_build_docs.py`",
        "- Revision-4 data: `results/asm304_fullcohort_rev4.json`, `results/asm_table65_source_rows.csv`, "
        "`results/rev4_overload_and_paired.json`, `results/per_grain_events_rev4.csv`, "
        "`results/overload_waveforms_rev4.csv`, `results/loading_schedules_rev4.json`, "
        "`results/opara830_reversal_errors_rev4.json`, `results/v3_reversal_stresses_rev4.csv`, "
        "`data/opara830_va_reversals_c1-2000.csv`",
        "",
        f"![PC-506 Revision-4 stress-controlled SVE](https://raw.githubusercontent.com/xallace/pc506-316l-fatigue-initiation/{commit}/figures/pc506_316l_results.png)",
        "",
        f"![PC-506 Revision-4 OPARA-830 reversals and ASM 304](https://raw.githubusercontent.com/xallace/pc506-316l-fatigue-initiation/{commit}/figures/pc506_v3_blind_validation.png)",
    ])
    out = replace_section(live, "Result", result)
    out = replace_section(out, "Materials", f"{REPO_URL} (commit `{commit}`)")
    tools = replace_section_text(live, "Tools used")
    old_cc = "Claude Code (Anthropic) for Revision-2 repository integration and consistency checks"
    if old_cc in tools:
        tools = tools.replace(old_cc, "Claude Code (Anthropic) for Revision-2 repository integration and for "
                                      "Revision-4 code, runs and consistency checks")
    else:
        tools = tools.rstrip().rstrip(".") + "; Claude Code (Anthropic) for Revision-4 code, runs and consistency checks."
    out = replace_section(out, "Tools used", tools)
    notes = replace_section_text(live, "Notes").split("\n")
    notes = [("- **Revision history:** initial submission (commit `36e26e9`), Revision-1 (commit `04299e2`), "
              "Revision-2 (commit `cbd4bcb`), Revision-3 (commit `bd853a957c09ac335b6065374bbcb7e91748145a`), "
              f"Revision-4 (commit `{commit}`). The v2 stress-controlled two-step Miner-band claims ($D = 0.72 / "
              "1.18$) are retracted as discretization artifacts, and all quantitative specimen-level "
              "$50\\,\\mu\\text{m}$ initiation claims are withdrawn.")
             if ln.startswith("- **Revision history:**") else ln for ln in notes]
    rf, ar = recon_facts(d), asm_recon_facts(d)
    notes = [("- **Determinism and platform:** within a fixed environment `src/pc506_316l_model.py` is "
              "bit-for-bit deterministic (`seed=2026`). Across machines, the stress-controlled exact no-jump values "
              f"match the archived Revision-3 run ({rf['n_exact_same']} of {rf['n_exact']} identical), the jumped "
              f"250 MPa-dependent values differ by up to {rf['j_max']}, and the strain-controlled 304 two-step "
              f"exact values by up to {ar['max_cyc']} cycles ({ar['max_pct']}) (report Sections 2.3 and 4). "
              "Revision-4 outputs record Python/NumPy/platform.")
             if ln.startswith("- **Determinism") else ln for ln in notes]
    out = replace_section(out, "Notes", "\n".join(notes))
    return out


def section_bounds(txt, name):
    m = re.search(r"^### " + re.escape(name) + r"\n", txt, flags=re.M)
    if not m:
        raise KeyError(name)
    start = m.end()
    n = re.search(r"^### ", txt[start:], flags=re.M)
    end = start + n.start() if n else len(txt)
    return start, end


def replace_section_text(txt, name):
    s, e = section_bounds(txt, name)
    return txt[s:e].strip("\n")


def replace_section(txt, name, new):
    s, e = section_bounds(txt, name)
    return txt[:s] + "\n" + new.strip("\n") + "\n\n" + txt[e:]


def build_comment(d, commit):
    b = blocks(d)
    return "\n".join([
        f"**Revision-4** (commit [`{commit[:7]}`]({REPO_URL}/commit/{commit})). Each point below refers to the "
        "report section; all tables are generated from the committed JSON files "
        "(`python src/pc506_revision4_build_docs.py --check`).",
        "",
        "**1. One full-cohort survival quantile for the 304 comparison (report Section 4).**",
        "",
        b["P1"], "", b["T_ASM_Q"], "", b["T_ASM_R"], "", b["P1_RECON"], "", b["T_ASM_RECON"], "",
        b["P1_SRC"], "",
        "**2. Applied overload histories (report Section 2.1).**",
        "",
        b["P2"], "", b["T_WAVE"], "", b["T_N50"], "",
        "**3. OPARA-830 preprocessing and reversal-aligned comparison (report Section 3).**",
        "",
        b["P3"], "", b["T_OPARA"], "", b["T_OPARA_SPOTS"], "",
        "**4. Archived medians and paired effects (report Sections 2.3–2.4).**",
        "",
        b["P4_RECON"], "", b["T_RECON"], "", b["P4_PAIRED"], "", b["T_MINER"], "",
        b["T_PAIRED"], "",
        "Also corrected: the author list of report reference 10 (Szlosarek et al., *Phil. Mag.* 106(7), 2025), "
        "checked against Crossref.",
        "",
    ])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--issue-dir")
    ap.add_argument("--commit")
    args = ap.parse_args()
    d = D()
    outputs = {REPORT: build_report(d, carried_parts()), README: build_readme(d)}
    if args.issue_dir:
        if not args.commit:
            sys.exit("--issue-dir needs --commit")
        with open(os.path.join(args.issue_dir, "issue181_body_live_before_rev4.md"), encoding="utf-8") as f:
            live = f.read().replace("\r\n", "\n")
        outputs[os.path.join(args.issue_dir, "issue_181_body_revision4.md")] = build_issue_body(d, live, args.commit)
        outputs[os.path.join(args.issue_dir, "revision4_comment.md")] = build_comment(d, args.commit)
    bad = 0
    for path, txt in outputs.items():
        if args.check:
            with open(path, encoding="utf-8") as f:
                cur = f.read()
            ok = cur == txt
            bad += not ok
            print(("OK      " if ok else "DIFFERS ") + os.path.relpath(path, REPO))
        else:
            with open(path, "w", encoding="utf-8", newline="\n") as f:
                f.write(txt)
            print("wrote", path)
    if args.check:
        # every generated table must appear verbatim in each document that uses it
        b = blocks(d)
        uses = {REPORT: ["T_WAVE", "T_N50", "T_RECON", "T_MINER", "T_PAIRED", "T_OPARA", "T_OPARA_SPOTS",
                         "T_ASM_Q", "T_ASM_R", "T_ASM_RECON"], README: ["T_PAIRED", "T_OPARA", "T_ASM_R"]}
        if args.issue_dir:
            uses[os.path.join(args.issue_dir, "issue_181_body_revision4.md")] = ["T_N50", "T_PAIRED", "T_OPARA", "T_ASM_R"]
            uses[os.path.join(args.issue_dir, "revision4_comment.md")] = ["T_ASM_Q", "T_ASM_R", "T_ASM_RECON",
                                                                          "T_WAVE", "T_N50",
                                                                          "T_OPARA", "T_OPARA_SPOTS", "T_RECON",
                                                                          "T_MINER", "T_PAIRED"]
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
