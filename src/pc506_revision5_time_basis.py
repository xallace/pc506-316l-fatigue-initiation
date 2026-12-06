"""
PC-506 Revision-5, Point 1: physical time basis for the strain-controlled v3 SVE
(src/pc506_316l_v3_blind_validation.py, solver and parameters unchanged; G = 64 grains, seed = 2026).

Time basis
  OPARA-830 (DOI 10.25532/OPARA-830) contains no time stamps: every data file has the columns
  "cycle, strain in mm/mm, stress in N/mm^2". The test rate is taken from the paper that reports the tests:
  Szlosarek et al., Phil. Mag. 106(7) (2025), DOI 10.1080/14786435.2025.2533966, p. 619 (Experimental
  methods): ASTM E606, MTS Landmark 250, room temperature, strain rate 4e-3 1/s, R_eps = -1, CA tests
  0.3-1.0 %, VA tests 0.1-1.0 %. A constant strain rate means a triangular strain-time signal.
  physical convention : every substep that moves the total strain from eps_prev to eps_target gets
                        dt = |eps_target - eps_prev| / EPS_DOT, EPS_DOT = 4e-3 1/s (cycle period
                        4 eps_a / EPS_DOT: 1 s at 0.1 %, 10 s at 1.0 %). Used for the CA checks, the monotonic
                        check, the initial ramp and every cycle of both OPARA-830 transitions.
  cycle_fraction      : the Revision-1..4 convention (dt = 1/16 per cycle substep, i.e. period 1 s at every
                        amplitude; dt = 0.05 for the initial ramp and the monotonic check). Run again here and
                        checked to reproduce results/v3_reversal_stresses_rev4.csv exactly.
  The strain paths (16 substeps per cycle, turning points at substeps 8 and 16, first cycle of a step
  starting from the previous reversal) are those of run_szlosarek_benchmark(); only dt differs.

Comparisons
  CA checks      : model sigma_a = mean over cycles 241-250 of (max - min)/2 of the 16 substep stresses
                   (run_szlosarek_benchmark rule), after the initial ramp 0 -> -eps_a.
                   Targets: (a) calibration target = Ramberg-Osgood curve of Szlosarek Eqs. (8)-(9) at d = 0.5
                   (K' = 3342 MPa, n' = 0.397, E = 195 GPa) at 0.3/0.5/0.7/1.0 %; (b) measured OPARA-830 CA
                   tests at 0.3/0.4/0.6/0.8/1.0 %: reversal-point sigma_a, mean over cycles 241-250.
  VA transitions : as Revision-4 (pairing at corresponding reversals, src/pc506_revision4_opara830_reversals.py),
                   for both trans_comp and trans_tension, windows incl. trans_tension Block 1 with and without
                   the cycles 1-100 that the OPARA-830 readme flags ("stress calculated wrong in the first 100
                   cycles and corrected afterwards"). The flagged cycles are used as published (no correction,
                   no removal) in the 1-1000 windows and excluded in the 101-1000 windows.
  Mean-stress relaxation error after the 1.0 % -> 0.1 % drop (cycles 1001-1400): RMSE and bias of sigma_m,
                   relaxed amount sigma_m(1001) - sigma_m(1400), and the first cycle >= 1001 with
                   |sigma_m| <= 0.5 |sigma_m(1001)| (half-relaxation cycle), model vs. experiment.

Usage: python src/pc506_revision5_time_basis.py [--zips <folder with constant_amplitude.zip>] [--procs 3]
Outputs: results/rev5_time_basis_opara830.json, results/v3_reversal_stresses_rev5.csv,
         data/opara830_ca_reversals_c1-250.csv (rebuilt only with --zips)
"""

import argparse
import csv
import json
import multiprocessing as mp
import os
import platform
import sys
import time
import zipfile

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import numpy as np  # noqa: E402

SRC_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_DIR = os.path.dirname(SRC_DIR)
RES_DIR = os.path.join(REPO_DIR, "results")
DATA_DIR = os.path.join(REPO_DIR, "data")
if SRC_DIR not in sys.path:
    sys.path.insert(0, SRC_DIR)

import opara830_cycle_summary as ocs  # noqa: E402
import pc506_316l_v3_blind_validation as v3  # noqa: E402
import pc506_revision4_opara830_reversals as r4o  # noqa: E402

EPS_DOT = 4.0e-3          # 1/s, Szlosarek et al. 2025, p. 619
N_SUB = 16
N_VA = 2000
CA_N = 250
CA_WINDOW = (241, 250)
CA_AMPS_PCT = [0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 1.0]
RO_AMPS_PCT = [0.3, 0.5, 0.7, 1.0]
OPARA_CA = {0.3: "const_0_3_peak_values.txt", 0.4: "const_0_4_peaks.txt", 0.6: "const_0_6_peaks.txt",
            0.8: "const_0_8_peaks.txt", 1.0: "const_1_0_peaks.txt"}
CA_EXTRACT = os.path.join(DATA_DIR, "opara830_ca_reversals_c1-250.csv")
SZLOSAREK_TABLE3_NF = {1.0: 1334, 0.8: 2920, 0.6: 7860, 0.4: 30945, 0.3: 65535}
WINDOWS = [("block1_1_1000", 1, 1000), ("block1_101_1000", 101, 1000), ("block2_1001_2000", 1001, 2000),
           ("relax_1001_1400", 1001, 1400), ("all_1_2000", 1, 2000), ("all_101_2000", 101, 2000),
           ("flagged_1_100", 1, 100)]
CONVENTIONS = ["cycle_fraction", "physical"]


class Driver:
    """Applies a total-strain path to StrainControlledCP316L with one of the two time conventions."""

    def __init__(self, model, convention):
        self.m, self.conv, self.eps = model, convention, 0.0
        self.t = 0.0

    def reset(self):
        self.m.reset()
        self.eps, self.t = 0.0, 0.0

    def step(self, eps_target, dt_legacy):
        dt = dt_legacy if self.conv == "cycle_fraction" else abs(eps_target - self.eps) / EPS_DOT
        s, _ = self.m.step_strain(eps_target, dt=dt)
        self.eps = eps_target
        self.t += dt
        return s

    def cycle(self, start, top, bottom):
        """One cycle start -> top -> bottom in 8 + 8 substeps (dt_legacy = 1/16); returns 16 stresses."""
        path = np.concatenate([np.linspace(start, top, 9)[1:], np.linspace(top, bottom, 9)[1:]])
        return [self.step(e, 1.0 / N_SUB) for e in path]


def ro_stress(eps_a, K_p=3342.0, n_p=0.397, E=195e3):
    lo, hi = 0.0, 1200.0
    for _ in range(50):
        mid = 0.5 * (lo + hi)
        if mid / E + (mid / K_p) ** (1.0 / n_p) < eps_a:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def job_ca(convention):
    poly = v3.build_polycrystal(n_grains=64, seed=2026, E_target=195e3)
    d = Driver(v3.StrainControlledCP316L(poly), convention)
    # monotonic check (run_szlosarek_benchmark 1A): 40 points 0..0.8 %, dt_legacy = 0.05
    d.reset()
    eps_t = np.linspace(0.0, 0.008, 40)
    sig = [d.step(e, 0.05) for e in eps_t]
    eps_p = eps_t - np.array(sig) / 195e3
    rp02 = float(np.interp(0.002, eps_p, sig))
    out = {"rp02_model_MPa": rp02, "monotonic_dt_s": (0.05 if convention == "cycle_fraction"
                                                      else (0.008 / 39) / EPS_DOT), "ca": {}}
    for a_pct in CA_AMPS_PCT:
        eps_a = a_pct / 100.0
        d.reset()
        for e in np.linspace(0.0, -eps_a, 9)[1:]:       # run_strain_transition(0, -eps_a, n_steps=8)
            d.step(e, 0.05)
        sa = []
        for _ in range(CA_N):
            s = d.cycle(-eps_a, eps_a, -eps_a)
            sa.append(0.5 * (max(s) - min(s)))
        model = d.m
        uninit = np.isnan(model.init_cycle)
        out["ca"][f"{a_pct:.1f}"] = {
            "sigma_a_model_MPa": float(np.mean(sa[CA_WINDOW[0] - 1:CA_WINDOW[1]])),
            "sigma_a_model_cycle1_MPa": float(sa[0]),
            "cycle_period_s": (1.0 if convention == "cycle_fraction" else 4 * eps_a / EPS_DOT),
            "grains_crossed_by_250": int(np.sum(~uninit)),
        }
    return convention, "ca", out


def job_va(args):
    convention, mode = args
    poly = v3.build_polycrystal(n_grains=64, seed=2026, E_target=195e3)
    d = Driver(v3.StrainControlledCP316L(poly), convention)
    d.reset()
    levels = [0.001 * k for k in range(1, 11)]
    sgn = 1.0 if mode == "compression_transition" else -1.0
    prev_rev = 0.0
    rows = {}
    n = 0
    for blk in range(2):
        for eps_a in levels:
            top, bottom = sgn * eps_a, -sgn * eps_a
            for c in range(100):
                start = prev_rev if c == 0 else bottom
                s = d.cycle(start, top, bottom)
                n += 1
                sN, sN5 = s[7], s[15]
                st, sc = (sN, sN5) if sgn > 0 else (sN5, sN)
                rows[n] = {"eps_a_pct": round(eps_a * 100, 1), "sN": sN, "sN5": sN5, "s_tens_rev": st,
                           "s_comp_rev": sc, "t_end_s": d.t}
            prev_rev = bottom
    return convention, mode, rows


def build_ca_extract(zip_dir):
    z = zipfile.ZipFile(os.path.join(zip_dir, "constant_amplitude.zip"))
    names = {os.path.basename(n): n for n in z.namelist()}
    out = []
    for a_pct, fname in OPARA_CA.items():
        _, rows = ocs.read_rows(z, names[fname])
        cycles, _, _ = ocs.summarise(rows)
        for N, emax, emin, smax, smin in cycles[:CA_N]:
            out.append({"file": fname, "eps_a_nominal_pct": a_pct, "cycle": N,
                        "eps_max_pct": "%.8f" % (emax * 100), "eps_min_pct": "%.8f" % (emin * 100),
                        "sigma_max_MPa": "%.5f" % smax, "sigma_min_MPa": "%.5f" % smin})
    with open(CA_EXTRACT, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(out[0].keys()), lineterminator="\n")
        w.writeheader()
        w.writerows(out)


def load_ca_extract():
    ca = {}
    with open(CA_EXTRACT, encoding="utf-8") as f:
        for r in csv.DictReader(f):
            a = float(r["eps_a_nominal_pct"])
            N = int(r["cycle"])
            if CA_WINDOW[0] <= N <= CA_WINDOW[1]:
                ca.setdefault(a, []).append((0.5 * (float(r["sigma_max_MPa"]) - float(r["sigma_min_MPa"])),
                                             0.5 * (float(r["eps_max_pct"]) - float(r["eps_min_pct"]))))
    return {a: {"sigma_a_MPa": float(np.mean([x[0] for x in v])), "eps_a_pct": float(np.mean([x[1] for x in v])),
                "n_cycles": len(v)} for a, v in ca.items()}


def metrics(diff):
    d = np.asarray(diff, float)
    return {"rmse_MPa": float(np.sqrt(np.mean(d ** 2))), "bias_MPa": float(np.mean(d)), "n_cycles": int(len(d))}


def half_relax_cycle(sm, start=1001, end=2000):
    ref = abs(sm[start])
    for n in range(start, end + 1):
        if abs(sm[n]) <= 0.5 * ref:
            return n
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--zips", help="folder with OPARA-830 constant_amplitude.zip (rebuilds the CA extract)")
    ap.add_argument("--procs", type=int, default=3)
    args = ap.parse_args()
    t0 = time.time()
    if args.zips:
        build_ca_extract(args.zips)
    exp_va = r4o.load_extract()
    exp_ca = load_ca_extract()

    jobs_ca = list(CONVENTIONS)
    jobs_va = [(c, m) for c in CONVENTIONS for m in ("compression_transition", "tension_transition")]
    with mp.Pool(processes=max(1, args.procs)) as pool:
        res_va = pool.map_async(job_va, jobs_va, chunksize=1)
        res_ca = pool.map_async(job_ca, jobs_ca, chunksize=1)
        out_va, out_ca = res_va.get(), res_ca.get()
    model_va = {(c, m): rows for c, m, rows in out_va}
    model_ca = {c: o for c, _, o in out_ca}

    # ---- regression: cycle_fraction convention vs. Revision-4 model reversal stresses ----
    rev4 = {}
    with open(os.path.join(RES_DIR, "v3_reversal_stresses_rev4.csv"), encoding="utf-8") as f:
        for r in csv.DictReader(f):
            rev4[(r["mode"], int(r["cycle"]))] = (float(r["model_sigma_rev_N_MPa"]), float(r["model_sigma_rev_N5_MPa"]))
    maxdiff = 0.0
    for (c, m), rows in model_va.items():
        if c != "cycle_fraction":
            continue
        for n, v in rows.items():
            a, b = rev4[(m, n)]
            maxdiff = max(maxdiff, abs(round(v["sN"], 3) - a), abs(round(v["sN5"], 3) - b))
    regression = {"compared": "cycle_fraction run vs results/v3_reversal_stresses_rev4.csv (model reversal "
                              "stresses, 3 decimals, cycles 1-2000, both modes)",
                  "max_abs_diff_MPa": maxdiff, "identical_to_3_decimals": maxdiff == 0.0}

    # ---- VA comparison ----
    csv_rows, va_out = [], {}
    for conv in CONVENTIONS:
        va_out[conv] = {}
        for mode in ("compression_transition", "tension_transition"):
            rows = model_va[(conv, mode)]
            per = {}
            for n in range(1, N_VA + 1):
                mv, ev = rows[n], exp_va[mode][n]
                sa_m = 0.5 * (mv["s_tens_rev"] - mv["s_comp_rev"])
                sm_m = 0.5 * (mv["s_tens_rev"] + mv["s_comp_rev"])
                sa_e = 0.5 * (ev["s_tens_rev"] - ev["s_comp_rev"])
                sm_e = 0.5 * (ev["s_tens_rev"] + ev["s_comp_rev"])
                per[n] = (sa_m, sm_m, sa_e, sm_e)
                csv_rows.append({"time_convention": conv, "mode": mode, "cycle": n,
                                 "eps_a_nominal_pct": mv["eps_a_pct"], "model_t_end_of_cycle_s": round(mv["t_end_s"], 6),
                                 "flagged_opara830_readme": int(mode == "tension_transition" and n <= 100),
                                 "model_sigma_rev_N_MPa": round(mv["sN"], 3), "model_sigma_rev_N5_MPa": round(mv["sN5"], 3),
                                 "exp_sigma_rev_N_MPa": round(ev["sN"], 3), "exp_sigma_rev_N5_MPa": round(ev["sN5"], 3),
                                 "model_sigma_a_MPa": round(sa_m, 3), "model_sigma_m_MPa": round(sm_m, 3),
                                 "exp_sigma_a_MPa": round(sa_e, 3), "exp_sigma_m_MPa": round(sm_e, 3)})
            win = {}
            for name, a, b in WINDOWS:
                ns = range(a, b + 1)
                win[name] = {"amplitude": metrics([per[k][0] - per[k][2] for k in ns]),
                             "mean_stress": metrics([per[k][1] - per[k][3] for k in ns])}
            sm_mod = {k: per[k][1] for k in per}
            sm_exp = {k: per[k][3] for k in per}
            relax = {"model_sigma_m_1001": sm_mod[1001], "exp_sigma_m_1001": sm_exp[1001],
                     "model_sigma_m_1400": sm_mod[1400], "exp_sigma_m_1400": sm_exp[1400],
                     "model_relaxed_1001_to_1400": sm_mod[1001] - sm_mod[1400],
                     "exp_relaxed_1001_to_1400": sm_exp[1001] - sm_exp[1400],
                     "model_half_relaxation_cycle": half_relax_cycle(sm_mod),
                     "exp_half_relaxation_cycle": half_relax_cycle(sm_exp),
                     "sigma_m_rmse_1001_1400": win["relax_1001_1400"]["mean_stress"]["rmse_MPa"],
                     "sigma_m_bias_1001_1400": win["relax_1001_1400"]["mean_stress"]["bias_MPa"]}
            spots = {str(k): {"model_sa": per[k][0], "model_sm": per[k][1], "exp_sa": per[k][2], "exp_sm": per[k][3]}
                     for k in (1, 99, 100, 101, 1000, 1001, 1002, 1100, 1101, 1150, 1200, 1300, 1350, 1400)}
            steps = []
            for blk in (1, 2):
                for j in range(10):
                    a = (blk - 1) * 1000 + 100 * j + 1
                    ns = range(a, a + 100)
                    steps.append({"block": blk, "cycles": f"{a}-{a + 99}", "eps_a_nominal_pct": round(0.1 * (j + 1), 1),
                                  "amplitude": metrics([per[k][0] - per[k][2] for k in ns]),
                                  "mean_stress": metrics([per[k][1] - per[k][3] for k in ns]),
                                  "exp_sigma_m_first_last": [per[a][3], per[a + 99][3]],
                                  "model_sigma_m_first_last": [per[a][1], per[a + 99][1]]})
            va_out[conv][mode] = {"windows": win, "mean_stress_relaxation": relax, "spot_cycles": spots,
                                  "per_step": steps,
                                  "model_time_at_cycle_1000_s": rows[1000]["t_end_s"],
                                  "model_time_at_cycle_2000_s": rows[2000]["t_end_s"]}

    # ---- flagged cycles 1-100 of trans_tension: experimental plausibility check ----
    def exp_mean(mode, a, b, idx):
        vals = []
        for k in range(a, b + 1):
            ev = exp_va[mode][k]
            sa = 0.5 * (ev["s_tens_rev"] - ev["s_comp_rev"])
            sm = 0.5 * (ev["s_tens_rev"] + ev["s_comp_rev"])
            vals.append((sa, sm)[idx])
        return float(np.mean(vals))
    flag_check = {}
    for a, b in ((1, 100), (101, 200)):
        flag_check[f"{a}-{b}"] = {
            "trans_comp_sigma_a_mean": exp_mean("compression_transition", a, b, 0),
            "trans_tension_sigma_a_mean": exp_mean("tension_transition", a, b, 0),
            "trans_comp_sigma_m_mean": exp_mean("compression_transition", a, b, 1),
            "trans_tension_sigma_m_mean": exp_mean("tension_transition", a, b, 1)}
    flag_check["sigma_a_cycles_99_100_101_102"] = {
        m: [0.5 * (exp_va[m][k]["s_tens_rev"] - exp_va[m][k]["s_comp_rev"]) for k in (99, 100, 101, 102)]
        for m in ("compression_transition", "tension_transition")}

    # ---- CA checks ----
    ca_out = {}
    for conv in CONVENTIONS:
        mc = model_ca[conv]
        rows = {}
        for a_pct in CA_AMPS_PCT:
            k = f"{a_pct:.1f}"
            r = dict(mc["ca"][k])
            if a_pct in RO_AMPS_PCT:
                r["target_RO_d05_MPa"] = ro_stress(a_pct / 100.0)
                r["diff_vs_RO_MPa"] = r["sigma_a_model_MPa"] - r["target_RO_d05_MPa"]
            if a_pct in exp_ca:
                r["opara830_sigma_a_c241_250_MPa"] = exp_ca[a_pct]["sigma_a_MPa"]
                r["opara830_eps_a_c241_250_pct"] = exp_ca[a_pct]["eps_a_pct"]
                r["diff_vs_opara830_MPa"] = r["sigma_a_model_MPa"] - exp_ca[a_pct]["sigma_a_MPa"]
            rows[k] = r
        d_ro = [rows[f"{a:.1f}"]["diff_vs_RO_MPa"] for a in RO_AMPS_PCT]
        d_op = [rows[f"{a:.1f}"]["diff_vs_opara830_MPa"] for a in sorted(exp_ca)]
        ca_out[conv] = {"rp02_model_MPa": mc["rp02_model_MPa"], "rp02_target_MPa": 390.0,
                        "monotonic_dt_s": mc["monotonic_dt_s"], "by_amplitude": rows,
                        "vs_RO_d05": {"rmse_MPa": float(np.sqrt(np.mean(np.square(d_ro)))),
                                      "bias_MPa": float(np.mean(d_ro)), "n": len(d_ro)},
                        "vs_opara830_ca": {"rmse_MPa": float(np.sqrt(np.mean(np.square(d_op)))),
                                           "bias_MPa": float(np.mean(d_op)), "n": len(d_op)}}

    with open(os.path.join(RES_DIR, "v3_reversal_stresses_rev5.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(csv_rows[0].keys()), lineterminator="\n")
        w.writeheader()
        w.writerows(csv_rows)
    out = {
        "script": "src/pc506_revision5_time_basis.py",
        "environment": {"python": platform.python_version(), "numpy": np.__version__, "platform": platform.platform()},
        "time_basis": {
            "source": "Szlosarek, Pawar, Henkel, Nitzsche, Kroeger, Biermann, Phil. Mag. 106(7) 617-633 (2025), "
                      "DOI 10.1080/14786435.2025.2533966, p. 619: strain rate 4e-3 1/s, R_eps = -1, ASTM E606, "
                      "MTS Landmark 250, RT; CA 0.3-1.0 %, VA 0.1-1.0 %",
            "opara830_time_stamps": "none: all files have the columns 'cycle, strain in mm/mm, stress in N/mm^2' "
                                    "(*_peaks.txt, *_peak_values.txt, *_hysteresis.txt in both zips)",
            "eps_dot_per_s": EPS_DOT,
            "physical_rule": "dt = |eps_target - eps_prev| / eps_dot for every substep (initial ramp, monotonic "
                             "check, CA cycles, VA cycles, first cycle after an amplitude step)",
            "cycle_fraction_rule": "Revision-1..4: dt = 1/16 per cycle substep (period 1 s at every amplitude), "
                                   "dt = 0.05 for the initial ramp and the monotonic check",
            "period_examples_s": {"0.1%": 4 * 0.001 / EPS_DOT, "0.3%": 4 * 0.003 / EPS_DOT, "1.0%": 4 * 0.01 / EPS_DOT},
            "dt_enters": "viscoplastic increment dgamma = gamma_dot_0 * dt * f(overstress) and the stored-energy "
                         "slip-rate factor (|dgamma|/dt)^0.72 in StrainControlledCP316L.step_strain",
            "tensile_test_rate": "not reported in the paper; the monotonic check uses the same 4e-3 1/s",
        },
        "regression_cycle_fraction_vs_rev4": regression,
        "ca_checks": ca_out,
        "ca_reference": {"RO_d05": "Szlosarek Eqs. (8)-(9) at d = 0.5: n' = 0.39695, K' = 3342.1 MPa (code uses "
                                   "3342, 0.397), E = 195 GPa",
                         "opara830": "data/opara830_ca_reversals_c1-250.csv, reversal-point sigma_a, mean of cycles "
                                     "241-250 (same window as the model)",
                         "szlosarek_table3_Nf": SZLOSAREK_TABLE3_NF},
        "va": va_out,
        "trans_tension_flagged_cycles": {
            "readme": "variable_amplitude/readme.txt: 'in the test variable_0_1_1_trans_tension the stress was "
                      "calculated wrong in the first 100 cycles and corrected afterwads'; 'the small discontinuity "
                      "in the stress signal at cycle 100 can occur from the correction'",
            "handling": "values used as published; Block 1 metrics reported over cycles 1-1000 (flagged cycles "
                        "included) and 101-1000 (flagged cycles excluded); all-cycle metrics over 1-2000 and "
                        "101-2000; the flagged window 1-100 is also reported alone",
            "experimental_check": flag_check,
        },
        "total_elapsed_s": round(time.time() - t0, 1),
    }
    with open(os.path.join(RES_DIR, "rev5_time_basis_opara830.json"), "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print(f"regression vs Rev-4: max diff {maxdiff} MPa")
    for conv in CONVENTIONS:
        print(conv, "Rp02", round(ca_out[conv]["rp02_model_MPa"], 1), "CA vs RO", ca_out[conv]["vs_RO_d05"],
              "CA vs OPARA", ca_out[conv]["vs_opara830_ca"])
        for mode, mo in va_out[conv].items():
            for name in ("block1_1_1000", "block1_101_1000", "block2_1001_2000"):
                wv = mo["windows"][name]
                print(f"  {mode:24s} {name:18s} sa bias {wv['amplitude']['bias_MPa']:+7.2f} rmse "
                      f"{wv['amplitude']['rmse_MPa']:6.2f} | sm bias {wv['mean_stress']['bias_MPa']:+7.2f} rmse "
                      f"{wv['mean_stress']['rmse_MPa']:6.2f}")
    print(f"done in {time.time()-t0:.0f}s")


if __name__ == "__main__":
    main()
