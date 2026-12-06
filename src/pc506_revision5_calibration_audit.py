"""
PC-506 Revision-5, Point 2: closed constant-amplitude (CA) calibration audit for every model variant.

Variants
  v2_stress_316L   src/pc506_316l_model.py               default_316l_params()      G = 120, seed 2026
  v3_strain_316L   src/pc506_316l_v3_blind_validation.py szlosarek_316l_params()    G = 64,  seed 2026
  v3_strain_304SS  src/pc506_316l_v3_blind_validation.py run_asm_table65_benchmark(): szlosarek_316l_params()
                   with tau_0 and G_c replaced (G_c by one-point scaling at run time)  G = 48,  seed 2026

For each variant the audit records: the CA targets with their source, the fitting procedure, the freeze
commit (first commit containing the parameter values, checked to be unchanged in every later commit), what
else that commit contained, the complete parameter list, and the achieved CA residuals taken from the
Revision-5 / Revision-4 outputs. The parameter values are read from the live code (import) and, when a git
checkout is present, from every historical version of the file (ast, no code execution of old versions).

Usage: python src/pc506_revision5_calibration_audit.py
Output: results/calibration_audit_rev5.json
"""

import ast
import json
import os
import re
import subprocess
import sys

SRC_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_DIR = os.path.dirname(SRC_DIR)
RES_DIR = os.path.join(REPO_DIR, "results")
if SRC_DIR not in sys.path:
    sys.path.insert(0, SRC_DIR)

import pc506_316l_model as m2  # noqa: E402
import pc506_316l_v3_blind_validation as v3  # noqa: E402

V2_FILE = "src/pc506_316l_model.py"
V3_FILE = "src/pc506_316l_v3_blind_validation.py"


def git(*args):
    try:
        return subprocess.run(["git", *args], cwd=REPO_DIR, capture_output=True, text=True, check=True,
                              encoding="utf-8").stdout
    except (OSError, subprocess.CalledProcessError):
        return None


def params_from_source(src, func_name):
    tree = ast.parse(src)
    for node in ast.walk(tree):
        if isinstance(node, ast.FunctionDef) and node.name == func_name:
            for sub in ast.walk(node):
                if isinstance(sub, ast.Return) and isinstance(sub.value, ast.Dict):
                    return ast.literal_eval(sub.value)
    raise KeyError(func_name)


def asm304_overrides_from_source(src):
    body = src[src.index("def run_asm_table65_benchmark"):]
    tau0 = float(re.search(r'p\["tau_0"\]\s*=\s*([0-9.eE+-]+)', body).group(1))
    gc0 = float(re.search(r'p\["G_c"\]\s*=\s*([0-9.eE+-]+)', body).group(1))
    rule = re.search(r'p\["G_c"\]\s*=\s*p\["G_c"\]\s*\*\s*\(([^)]*)\)', body).group(1)
    grains = int(re.search(r"build_polycrystal\(n_grains=(\d+)", body).group(1))
    return {"tau_0": tau0, "G_c_start": gc0, "G_c_scaling_rule": f"G_c = G_c_start * ({rule})",
            "n_grains": grains}


def file_history(path):
    out = git("log", "--reverse", "--format=%h %cI", "--", path)
    if out is None:
        return None
    return [ln.split(" ", 1) for ln in out.strip().splitlines()]


def history_check(path, func_name, live, extract=None):
    hist = file_history(path)
    if hist is None:
        return {"checked": False, "reason": "no git checkout"}
    versions = []
    for h, date in hist:
        src = git("show", f"{h}:{path}")
        vals = extract(src) if extract else params_from_source(src, func_name)
        versions.append({"commit": h, "committed": date, "equal_to_live": vals == live})
    return {"checked": True, "file_commits": versions,
            "first_commit": versions[0]["commit"], "first_committed": versions[0]["committed"],
            "unchanged_in_all_commits": all(v["equal_to_live"] for v in versions)}


def commit_files(h):
    out = git("show", "--name-only", "--format=", h)
    return None if out is None else [ln for ln in out.strip().splitlines() if ln]


def load(name):
    p = os.path.join(RES_DIR, name)
    if not os.path.exists(p):
        return None
    with open(p, encoding="utf-8") as f:
        return json.load(f)


def main():
    v2p = m2.default_316l_params()
    v3p = v3.szlosarek_316l_params()
    with open(os.path.join(REPO_DIR, V3_FILE), encoding="utf-8") as f:
        v3_src = f.read()
    ov = asm304_overrides_from_source(v3_src)
    asm = load("asm304_fullcohort_rev4.json")
    gc_304 = asm["Gc_frozen_J_m2"] if asm else None
    p304 = dict(v3p)
    p304["tau_0"] = ov["tau_0"]
    p304["G_c"] = gc_304
    tb = load("rev5_time_basis_opara830.json")

    diff_316_304 = []
    for k in v3p:
        if v3p[k] != p304[k]:
            diff_316_304.append({"parameter": k, "v3_316L": v3p[k], "v3_304SS": p304[k]})
    diff_316_304.append({"parameter": "n_grains (SVE)", "v3_316L": 64, "v3_304SS": ov["n_grains"]})

    ca316 = {}
    if tb:
        for conv, c in tb["ca_checks"].items():
            ca316[conv] = {
                "Rp02_model_MPa": round(c["rp02_model_MPa"], 1), "Rp02_target_MPa": 390.0,
                "sigma_a_vs_RO_d05": {a: {"model": round(r["sigma_a_model_MPa"], 1),
                                          "target": round(r["target_RO_d05_MPa"], 1)}
                                      for a, r in c["by_amplitude"].items() if "target_RO_d05_MPa" in r},
                "sigma_a_RMSE_vs_RO_MPa": round(c["vs_RO_d05"]["rmse_MPa"], 1),
                "sigma_a_vs_opara830_c241_250": {a: {"model": round(r["sigma_a_model_MPa"], 1),
                                                     "measured": round(r["opara830_sigma_a_c241_250_MPa"], 1)}
                                                 for a, r in c["by_amplitude"].items()
                                                 if "opara830_sigma_a_c241_250_MPa" in r},
                "sigma_a_RMSE_vs_opara830_MPa": round(c["vs_opara830_ca"]["rmse_MPa"], 1)}

    v2_hist = history_check(V2_FILE, "default_316l_params", v2p)
    v3_hist = history_check(V3_FILE, "szlosarek_316l_params", v3p)
    ov_live = {k: ov[k] for k in ("tau_0", "G_c_start", "G_c_scaling_rule", "n_grains")}
    v304_hist = history_check(V3_FILE, None, ov_live, extract=asm304_overrides_from_source)
    slip_scale_change = None
    if v3_hist.get("checked"):
        d = git("diff", "9aca944", "04299e2", "--", V3_FILE)
        slip_scale_change = {"commit": "04299e2", "committed": "2026-12-04T15:51:12+01:00",
                             "diff_lines": [ln for ln in d.splitlines() if ln.startswith(("-        slip", "+        slip"))]}

    audit = {
        "script": "src/pc506_revision5_calibration_audit.py",
        "scope_of_fixed_parameter_claim": (
            "No parameter of any variant was changed after its freeze commit. The freeze commit of every variant "
            "also contains that variant's first held-out outputs, so the repository cannot show that the values "
            "were fixed before the first held-out run inside that commit. What it shows: (1) the values are "
            "identical in every later commit; (2) every held-out result reported in Revisions 1-5 was computed "
            "after the freeze with these values; (3) for v3 316L, the OPARA-830 cycle data were obtained after "
            "the freeze (Revision-2 record: OPARA-830 HTTP 503 at 2026-12-04T19:20Z; the zips were first saved "
            "locally 2026-12-04 22:18-22:22 CET), but the VA values quoted in the paper text (sigma_a 444 -> 176 "
            "MPa, sigma_m about +195 to +209 MPa, N_f = 6,540) were printed as comparators by the freeze-commit "
            "code, so they were known when the parameters were set; (4) the v3 stored-energy law was changed "
            "after the first held-out run (04299e2), which changes crossing cycles but not stresses."),
        "variants": {
            "v2_stress_316L": {
                "code": f"{V2_FILE}::default_316l_params()", "sve": {"G": 120, "seed": 2026,
                                                                    "mean_d_um": 45.0, "sigma_ln_d": 0.35},
                "ca_targets": {
                    "recorded_numeric_targets": None,
                    "recorded_description": "results/calibration_record.json (Revision-1): 'Manual physical-scale "
                                            "calibration strictly on constant-amplitude R=-1 response (no automated "
                                            "fit to raw CA specimen table)'; calibration_record_rev2.json: 'against "
                                            "316L room-temperature elastic/yield properties and CA S-N order of "
                                            "magnitude (225-290 MPa)'",
                    "literature_fixed": {"C11_C12_C44_GPa": [207.0, 133.0, 117.0],
                                         "source": "Ledbetter values cited in HAL hal-04542726 (2024)",
                                         "b_m": 2.5e-10, "mean_d_um": 45.0, "sigma_ln_d": 0.35},
                    "status": "no numeric CA target values (stress amplitude/life pairs) were recorded when the "
                              "parameters were set; none can be reconstructed from the repository",
                },
                "fitting_procedure": "manual (no optimizer, no recorded iterations); 'calibrated' per Revision-2 "
                                     "record: tau_0, K_f, beta_cs, tau_cs, G_c; all other values set directly",
                "freeze": v2_hist,
                "freeze_commit_contents": commit_files("36e26e9"),
                "held_out_runs": "all two-step (Hi-Lo, Lo-Hi), overload and refinement runs of Revisions 0-5",
                "parameters": v2p,
            },
            "v3_strain_316L": {
                "code": f"{V3_FILE}::szlosarek_316l_params()", "sve": {"G": 64, "seed": 2026, "E_macro_MPa": 195e3},
                "ca_targets": {
                    "source": "Szlosarek et al., Phil. Mag. 106(7) 617-633 (2025), DOI 10.1080/14786435.2025.2533966",
                    "E_GPa": {"value": 195.0, "where": "p. 622 (printed '195 MPa', ultrasonic test)"},
                    "Rp02_MPa": {"value": 390.0, "where": "p. 622"},
                    "cyclic_curve": {"where": "p. 622, Eqs. (8)-(9), Ramberg-Osgood with K'(d), n'(d)",
                                     "used": "d = 0.5: n' = 0.39695, K' = 3342.1 MPa (code: 0.397, 3342)",
                                     "sigma_a_targets_MPa": {"0.3": 262.8, "0.5": 343.3, "0.7": 405.3, "1.0": 480.0}},
                    "G_c": {"value": 18500.0, "recorded_target": "calibration_record.json: 'G_c calibrated strictly "
                            "to CA LCF scale (~1,000-17,000 cycles across 1.0%-0.3%)'",
                            "paper_table3_Nf": {"1.0": 1334, "0.8": 2920, "0.6": 7860, "0.4": 30945, "0.3": 65535},
                            "status": "the recorded G_c target range does not match Table 3 (65,535 cycles at "
                                      "0.3 %) and no per-amplitude life targets were recorded; G_c = 18,500 is "
                                      "therefore not traceable to a stated CA life target. No 316L life is claimed."},
                    "test_rate": "4e-3 1/s, p. 619 (used for the Revision-5 physical time basis)",
                },
                "fitting_procedure": "manual tuning (no optimizer) of tau_0 = 46 MPa, K_f = 22, two-component "
                                     "Armstrong-Frederick back stress (c_chi1, d_chi1, c_chi2, d_chi2), H_bz and "
                                     "G_c (Revision-2 record); remaining values set directly",
                "freeze": v3_hist,
                "freeze_commit_contents": commit_files("9aca944"),
                "later_model_change": {"what": "stored-energy slip-rate factor in step_strain (dt-invariant form)",
                                       **(slip_scale_change or {}),
                                       "effect": "changes G accumulation (crossing cycles), not stresses; "
                                                 "parameter values unchanged"},
                "held_out_runs": "OPARA-830 trans_comp and trans_tension cycles 1-2000 (Revision-3 to 5)",
                "achieved_ca_residuals": ca316 or "run src/pc506_revision5_time_basis.py first",
                "parameters": v3p,
            },
            "v3_strain_304SS": {
                "code": f"{V3_FILE}::run_asm_table65_benchmark() and src/pc506_revision4_asm304.py",
                "sve": {"G": ov["n_grains"], "seed": 2026, "E_macro_MPa": 195e3},
                "ca_targets": {
                    "anchors": {"delta_eps_4.25pct_N": 100, "delta_eps_0.84pct_N": 15000},
                    "source": "Manson & Halford, Fatigue and Durability of Structural Materials (ASM 2006), Ch. 6, "
                              "Table 6.5, p. 150, DOI 10.31399/asm.tb.fdsm.t69870123",
                    "source_check": "see results/asm_table65_source_rows.csv (column source_check)",
                    "used_for_fit": "4.25 % anchor only; the 0.84 % anchor is a check, not a fit target",
                },
                "fitting_procedure": {
                    "constitutive": "all v3 316L values kept except tau_0, set manually from 46 to 52 MPa (the code "
                                    "comment says 'slightly lower initial CRSS', which contradicts the increase; no "
                                    "source for 52 MPa is recorded)",
                    "G_c": f"one-point scaling at run time: start {ov['G_c_start']} J/m^2, {ov['G_c_scaling_rule']} "
                           f"with n_test = model N50 at the 4.25 % anchor (40 cycles + extrapolation) -> "
                           f"{gc_304} J/m^2 under the current energy law",
                    "check_after_freeze": {
                        "4.25pct_KM_t24_exact": asm["ca_425pct_anchor_check"]["exact"]["t24_km50"] if asm else None,
                        "4.25pct_target": 100,
                        "0.84pct_KM_t24_exact": asm["ca_084pct_baseline"]["exact"]["t24_km50"] if asm else None,
                        "0.84pct_target": 15000,
                        "source": "results/asm304_fullcohort_rev4.json"},
                },
                "freeze": v304_hist,
                "freeze_commit_contents": commit_files("9aca944"),
                "held_out_runs": "the 9 two-step tests of Table 6.5 (n2 after n1 cycles at 4.25 %)",
                "note_on_held_out_status": "the 9 tabulated n2 values were in the same file when tau_0 = 52 MPa "
                                           "was set (commit 9aca944)",
                "parameters": p304,
            },
        },
        "parameters_changed_v3_316L_to_304SS": diff_316_304,
        "parameters_unchanged_v3_316L_to_304SS": sorted(k for k in v3p if v3p[k] == p304[k]),
    }
    with open(os.path.join(RES_DIR, "calibration_audit_rev5.json"), "w", encoding="utf-8") as f:
        json.dump(audit, f, indent=2)
    for k, v in audit["variants"].items():
        fr = v["freeze"]
        print(k, "freeze", fr.get("first_commit"), fr.get("first_committed"), "unchanged:",
              fr.get("unchanged_in_all_commits"))
    print("316L -> 304 changes:", diff_316_304)


if __name__ == "__main__":
    main()
