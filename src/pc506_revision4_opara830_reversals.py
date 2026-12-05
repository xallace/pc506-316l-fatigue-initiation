"""
PC-506 Revision-4, Point 3: v3 strain-controlled SVE vs. OPARA-830 at corresponding strain reversals.

Experimental side (OPARA-830, DOI 10.25532/OPARA-830, CC BY-NC-SA 4.0):
  variable_amplitude.zip -> variable_0_1_1_trans_comp_peaks.txt and variable_0_1_1_trans_tension_peaks.txt
  (columns "cycle, strain in mm/mm, stress in N/mm^2", one row per reversal, labels 1, 1.5, 2, ...).
  Cycle N = reversal labelled N + reversal labelled N + 0.5 (same rule as src/opara830_cycle_summary.py).
  trans_comp: reversal N is the tensile reversal; trans_tension: reversal N is the compressive reversal.
  With --zips <folder> the reversal rows of cycles 1-2000 are read straight from the zip (nothing is
  extracted) and written to data/opara830_va_reversals_c1-2000.csv; without --zips that committed extract
  is used.

Model side (src/pc506_316l_v3_blind_validation.py, unchanged, run_szlosarek_benchmark()):
  Every call of StrainControlledCP316L.step_strain is logged (strain target, stress). The model stress at a
  strain reversal is the stress of the substep whose strain target is the turning point (+eps_a or -eps_a).
  Model cycle N contains the same two reversals in the same order as OPARA-830 cycle N:
    mode "comp": reversal N at +eps_a (substep 8 of 16), reversal N + 0.5 at -eps_a (substep 16)
    mode "tens": reversal N at -eps_a (substep 8 of 16), reversal N + 0.5 at +eps_a (substep 16)
  so cycle 1001 is compared at its +/-0.1 % reversals and the unloading ramp from +/-1.0 % (which
  Revision-3 included through max/min over the whole cycle) no longer enters.

Outputs:
  results/v3_reversal_stresses_rev4.csv      (model and experiment, cycles 1-2000, both modes)
  results/opara830_reversal_errors_rev4.json (amplitude/mean RMSE and bias, Block 1, Block 2,
                                              relaxation window 1001-1400, per 100-cycle step)
"""

import argparse
import csv
import json
import os
import platform
import sys
import time
import zipfile

import numpy as np

SRC_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_DIR = os.path.dirname(SRC_DIR)
RES_DIR = os.path.join(REPO_DIR, "results")
DATA_DIR = os.path.join(REPO_DIR, "data")
EXTRACT = os.path.join(DATA_DIR, "opara830_va_reversals_c1-2000.csv")
if SRC_DIR not in sys.path:
    sys.path.insert(0, SRC_DIR)

import opara830_cycle_summary as ocs  # noqa: E402
import pc506_316l_v3_blind_validation as v3  # noqa: E402

N_MAX = 2000
VA_FILES = {"compression_transition": "variable_0_1_1_trans_comp_peaks.txt",
            "tension_transition": "variable_0_1_1_trans_tension_peaks.txt"}
WINDOWS = {"block1_cycles_1_1000": (1, 1000), "block2_cycles_1001_2000": (1001, 2000),
           "relaxation_window_1001_1400": (1001, 1400), "all_cycles_1_2000": (1, 2000)}


def build_extract(zip_dir):
    z = zipfile.ZipFile(os.path.join(zip_dir, "variable_amplitude.zip"))
    names = {os.path.basename(n): n for n in z.namelist()}
    rows_out = []
    for mode, fname in VA_FILES.items():
        _, rows = ocs.read_rows(z, names[fname])
        cycles, _, _ = ocs.summarise(rows)       # same validity/cut rule as the summary script
        n_valid = len(cycles)
        for k in range(min(N_MAX, n_valid)):
            a, b = rows[2 * k], rows[2 * k + 1]
            assert a[1] == k + 1 and b[1] == k + 1.5
            rows_out.append({"file": fname, "mode": mode, "cycle": k + 1,
                             "rev_N_strain_pct": "%.8f" % (a[2] * 100), "rev_N_stress_MPa": "%.5f" % a[3],
                             "rev_N5_strain_pct": "%.8f" % (b[2] * 100), "rev_N5_stress_MPa": "%.5f" % b[3]})
    os.makedirs(DATA_DIR, exist_ok=True)
    with open(EXTRACT, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows_out[0].keys()), lineterminator="\n")
        w.writeheader()
        w.writerows(rows_out)
    return EXTRACT


def load_extract():
    exp = {m: {} for m in VA_FILES}
    with open(EXTRACT, encoding="utf-8") as f:
        for r in csv.DictReader(f):
            eN, sN = float(r["rev_N_strain_pct"]), float(r["rev_N_stress_MPa"])
            e5, s5 = float(r["rev_N5_strain_pct"]), float(r["rev_N5_stress_MPa"])
            if eN > 0 > e5:
                st, sc, et, ec = sN, s5, eN, e5
            elif e5 > 0 > eN:
                st, sc, et, ec = s5, sN, e5, eN
            else:
                raise ValueError(f"same-sign reversal pair in {r}")
            exp[r["mode"]][int(r["cycle"])] = {"sN": sN, "sN5": s5, "s_tens_rev": st, "s_comp_rev": sc,
                                               "e_tens_rev_pct": et, "e_comp_rev_pct": ec}
    return exp


def run_model_logged():
    """Run the unchanged v3 benchmark with a logging wrapper around step_strain / reset."""
    cls = v3.StrainControlledCP316L
    orig_step, orig_reset = cls.step_strain, cls.reset
    segments = []

    def reset_logged(self):
        orig_reset(self)
        segments.append([])

    def step_logged(self, eps_target, dt=0.05):
        s, dG = orig_step(self, eps_target, dt=dt)
        segments[-1].append((float(eps_target), float(s)))
        return s, dG

    cls.reset, cls.step_strain = reset_logged, step_logged
    try:
        ca_summary, va_comp, va_tens, rp02 = v3.run_szlosarek_benchmark()
    finally:
        cls.reset, cls.step_strain = orig_reset, orig_step
    va_segs = [s for s in segments if len(s) == 3000 * 16]
    assert len(va_segs) == 2, [len(s) for s in segments]
    return {"compression_transition": (va_segs[0], va_comp), "tension_transition": (va_segs[1], va_tens)}


def model_reversals(seg, mode):
    """Per cycle: stress at reversal N and N+0.5 (substeps 8 and 16 of the cycle), checked by strain."""
    out = {}
    levels = [0.001 * k for k in range(1, 11)]
    for i in range(N_MAX):
        cyc = seg[16 * i:16 * (i + 1)]
        eps_a = levels[(i % 1000) // 100]
        (e8, s8), (e16, s16) = cyc[7], cyc[15]
        sgn = 1.0 if mode == "compression_transition" else -1.0
        assert abs(e8 - sgn * eps_a) < 1e-12 and abs(e16 + sgn * eps_a) < 1e-12, (mode, i, e8, e16)
        # the two substeps really are turning points of the strain path
        prev_e = seg[16 * i + 6][0]
        next_e = seg[16 * i + 8][0]
        assert (e8 - prev_e) * (next_e - e8) < 0
        st, sc = (s8, s16) if sgn > 0 else (s16, s8)
        loop = [s for _, s in cyc]
        out[i + 1] = {"eps_a_pct": round(eps_a * 100, 1), "sN": s8, "sN5": s16, "s_tens_rev": st,
                      "s_comp_rev": sc, "loop_max": max(loop), "loop_min": min(loop)}
    return out


def metrics(diff):
    d = np.asarray(diff, float)
    return {"rmse_MPa": round(float(np.sqrt(np.mean(d ** 2))), 2),
            "bias_MPa": round(float(np.mean(d)), 2),
            "mae_MPa": round(float(np.mean(np.abs(d))), 2),
            "n_cycles": int(len(d))}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--zips", help="folder with OPARA-830 variable_amplitude.zip (rebuilds the extract)")
    args = ap.parse_args()
    t0 = time.time()
    if args.zips:
        build_extract(args.zips)
    exp = load_extract()

    runs = run_model_logged()
    rows, out_modes = [], {}
    for mode, (seg, res) in runs.items():
        mod = model_reversals(seg, mode)
        # cross-check: loop max/min from the log equal the benchmark's own per-cycle smax/smin
        assert all(abs(mod[n]["loop_max"] - res["smax"][n - 1]) < 1e-9 and
                   abs(mod[n]["loop_min"] - res["smin"][n - 1]) < 1e-9 for n in range(1, N_MAX + 1))
        cycles = sorted(set(mod) & set(exp[mode]))
        per = {}
        for n in cycles:
            m, e = mod[n], exp[mode][n]
            sa_m, sm_m = 0.5 * (m["s_tens_rev"] - m["s_comp_rev"]), 0.5 * (m["s_tens_rev"] + m["s_comp_rev"])
            sa_e, sm_e = 0.5 * (e["s_tens_rev"] - e["s_comp_rev"]), 0.5 * (e["s_tens_rev"] + e["s_comp_rev"])
            sa_l, sm_l = 0.5 * (m["loop_max"] - m["loop_min"]), 0.5 * (m["loop_max"] + m["loop_min"])
            per[n] = (sa_m, sm_m, sa_e, sm_e, sa_l, sm_l, m, e)
            rows.append({
                "mode": mode, "cycle": n, "block": 1 if n <= 1000 else 2, "eps_a_nominal_pct": m["eps_a_pct"],
                "exp_strain_tens_rev_pct": round(e["e_tens_rev_pct"], 5),
                "exp_strain_comp_rev_pct": round(e["e_comp_rev_pct"], 5),
                "model_sigma_rev_N_MPa": round(m["sN"], 3), "model_sigma_rev_N5_MPa": round(m["sN5"], 3),
                "exp_sigma_rev_N_MPa": round(e["sN"], 3), "exp_sigma_rev_N5_MPa": round(e["sN5"], 3),
                "model_sigma_a_rev_MPa": round(sa_m, 3), "model_sigma_m_rev_MPa": round(sm_m, 3),
                "exp_sigma_a_MPa": round(sa_e, 3), "exp_sigma_m_MPa": round(sm_e, 3),
                "model_sigma_a_loopmaxmin_rev3_MPa": round(sa_l, 3),
                "model_sigma_m_loopmaxmin_rev3_MPa": round(sm_l, 3),
            })
        win = {}
        for wname, (a, b) in WINDOWS.items():
            ns = [n for n in cycles if a <= n <= b]
            win[wname] = {
                "amplitude_reversal": metrics([per[n][0] - per[n][2] for n in ns]),
                "mean_stress_reversal": metrics([per[n][1] - per[n][3] for n in ns]),
                "tensile_reversal_stress": metrics([per[n][6]["s_tens_rev"] - per[n][7]["s_tens_rev"] for n in ns]),
                "compressive_reversal_stress": metrics([per[n][6]["s_comp_rev"] - per[n][7]["s_comp_rev"] for n in ns]),
                "amplitude_loopmaxmin_rev3": metrics([per[n][4] - per[n][2] for n in ns]),
                "mean_stress_loopmaxmin_rev3": metrics([per[n][5] - per[n][3] for n in ns]),
            }
        steps = []
        for blk in (1, 2):
            for j in range(10):
                a = (blk - 1) * 1000 + 100 * j + 1
                ns = [n for n in cycles if a <= n <= a + 99]
                steps.append({"block": blk, "cycles": f"{a}-{a+99}", "eps_a_nominal_pct": round(0.1 * (j + 1), 1),
                              "amplitude": metrics([per[n][0] - per[n][2] for n in ns]),
                              "mean_stress": metrics([per[n][1] - per[n][3] for n in ns]),
                              "exp_sigma_m_first_last": [round(per[ns[0]][3], 1), round(per[ns[-1]][3], 1)],
                              "model_sigma_m_first_last": [round(per[ns[0]][1], 1), round(per[ns[-1]][1], 1)]})
        spots = {}
        for n in (1, 2, 100, 101, 999, 1000, 1001, 1002, 1003, 1150, 1350, 1400):
            if n in per:
                sa_m, sm_m, sa_e, sm_e, sa_l, sm_l, m, e = per[n]
                spots[str(n)] = {"model_sa": round(sa_m, 1), "model_sm": round(sm_m, 1),
                                 "exp_sa": round(sa_e, 1), "exp_sm": round(sm_e, 1),
                                 "model_sa_loopmaxmin_rev3": round(sa_l, 1), "model_sm_loopmaxmin_rev3": round(sm_l, 1)}
        out_modes[mode] = {"n_cycles_compared": len(cycles), "windows": win, "per_step": steps, "spot_cycles": spots}

    with open(os.path.join(RES_DIR, "v3_reversal_stresses_rev4.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    out = {
        "script": "src/pc506_revision4_opara830_reversals.py",
        "environment": {"python": platform.python_version(), "numpy": np.__version__,
                        "platform": platform.platform()},
        "source_dataset": {
            "name": "OPARA-830: Variable total strain amplitude loading of 316L (TU Bergakademie Freiberg)",
            "doi": "10.25532/OPARA-830", "license": "CC BY-NC-SA 4.0",
            "raw_files": {"constant_amplitude.zip": {"bytes": 58919752, "sha256":
                          "95bac50f7f853b3856cad2b8a263d4f629d4bf6032077a9edfc9eecaab2c93d7"},
                          "variable_amplitude.zip": {"bytes": 219788857, "sha256":
                          "b648e0038f62cb583d2d42287c281d0dcebac9a15eb0494a818c9ca430cda706"}},
            "files_used": list(VA_FILES.values()),
            "dataset_readme_note": "variable_amplitude/readme.txt: in variable_0_1_1_trans_tension the stress was "
                                   "calculated wrong in the first 100 cycles and corrected afterwards; a small "
                                   "discontinuity at cycle 100 can come from the correction.",
            "extract": "data/opara830_va_reversals_c1-2000.csv (reversal rows of cycles 1-2000, values unchanged)",
        },
        "pairing": {
            "experiment": "cycle N = reversal labelled N + reversal labelled N + 0.5 (*_peaks.txt)",
            "model": "cycle N = stress at substep 8 (reversal N) and substep 16 (reversal N + 0.5) of the 16 "
                     "substeps; trans_comp/mode comp: N tensile, N + 0.5 compressive; trans_tension/mode tens: "
                     "N compressive, N + 0.5 tensile (same order as the experiment)",
            "sigma_a": "(sigma at tensile reversal - sigma at compressive reversal)/2",
            "sigma_m": "(sigma at tensile reversal + sigma at compressive reversal)/2",
            "bias": "mean(model - experiment)",
            "model_strain_amplitude": "nominal 0.1 %..1.0 %; the experiment's reversal strains are in the CSV",
            "rev3_comparison": "*_loopmaxmin_rev3 = Revision-3 definition (max/min over all 16 substeps of a cycle)",
        },
        "modes": out_modes,
        "total_elapsed_s": round(time.time() - t0, 1),
    }
    with open(os.path.join(RES_DIR, "opara830_reversal_errors_rev4.json"), "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    for mode, mo in out_modes.items():
        for wname, wv in mo["windows"].items():
            print(f"{mode:24s} {wname:28s} sa RMSE {wv['amplitude_reversal']['rmse_MPa']:6.2f} bias "
                  f"{wv['amplitude_reversal']['bias_MPa']:+7.2f} | sm RMSE {wv['mean_stress_reversal']['rmse_MPa']:6.2f} "
                  f"bias {wv['mean_stress_reversal']['bias_MPa']:+7.2f}")
    print(f"done in {time.time()-t0:.0f}s")


if __name__ == "__main__":
    main()
