# PC-506 Partial Progress (Revision-5): Zero-Refitting 3D FCC Crystal Plasticity Audit for Variable-Amplitude Loading in AISI 316L

**Status:** Partial progress. Revision-5 answers the four `revision-5` points: a physical time basis from the reported test strain rate for the CA checks and both OPARA-830 transitions, including the flagged first 100 `trans_tension` cycles (Section 2); a closed CA calibration audit of all three model variants that states the scope of the fixed-parameter claim (Section 3); substep and cycle-jump refinement checked separately on common horizons with matched-grain results and censoring bounds (Section 4); and the ASM Table 6.5 source check with the normalized 304 ratios labelled as cross-endpoint sequence diagnostics (Section 5). The retracted v2 Miner-band claims and all quantitative specimen-level 50 µm initiation claims remain withdrawn. Every table and number in Sections 2–6 is generated from the committed JSON files by `src/pc506_revision5_build_docs.py`.

## 1. Scope of Retained Results
1. **Stress-controlled 3D FCC SVE (`src/pc506_316l_model.py`, G = 120 grains, `seed=2026`):** a grain-level stored-energy threshold-crossing model; results are simulated crossing cycles N_g,th, reported per discretization setting and common horizon.
2. **Total-strain-controlled 3D FCC SVE (`src/pc506_316l_v3_blind_validation.py`, G = 64 grains):** cyclic stress and mean-stress relaxation against the OPARA-830 reversal histories (DOI `10.25532/OPARA-830`) on the physical time basis of the tests, and a two-step sequence diagnostic on annealed 304 SS (ASM Ch. 6, Table 6.5; G = 48 grains) whose model and experimental endpoints differ.
3. **No specimen-level 50 µm initiation claim:** all life distributions are simulated grain-level energy-threshold crossing cycles N_g,th.

## 2. v3 Model on the Physical Time Basis: CA Checks and OPARA-830 (Point 1)
OPARA-830 has no time stamps: every file in both zips (`*_peaks.txt`, `*_peak_values.txt`, `*_hysteresis.txt`) has the columns `cycle, strain in mm/mm, stress in N/mm²`. The test rate is the one reported for these tests by Szlosarek et al. (*Phil. Mag.* 106(7), 2025, p. 619, Experimental methods): ASTM E606, MTS Landmark 250, room temperature, **strain rate ε̇ = 0.004 1/s**, R_ε = −1, CA tests 0.3–1.0 %, VA tests 0.1–1.0 %. A constant strain rate is a triangular strain–time signal, so Revision-5 gives every substep that moves the total strain from ε_prev to ε_target the duration **dt = |ε_target − ε_prev| / ε̇**: the initial ramp, the monotonic check, every CA cycle, every OPARA-830 cycle and the first cycle after each amplitude step of both transitions (period 4 ε_a/ε̇: 1 s at 0.1 %, 3 s at 0.3 %, 10 s at 1.0 %; cycle 1000 ends at t = 5,498 s, cycle 2000 at 10,998 s). Revisions 1–4 used dt = 1/16 per cycle substep at every amplitude (period 1 s, which equals the physical period only at 0.1 %) and dt = 0.05 for the initial ramp. dt enters the viscoplastic increment and the slip-rate factor of the stored energy in `step_strain`; solver, parameters and strain paths (16 substeps per cycle, turning points at substeps 8 and 16) are unchanged. `src/pc506_revision5_time_basis.py` runs both conventions; the cycle-fraction run reproduces `results/v3_reversal_stresses_rev4.csv` exactly (largest difference 0.000 MPa). Outputs: `results/rev5_time_basis_opara830.json`, `results/v3_reversal_stresses_rev5.csv` (every cycle, both conventions, model and experiment, flagged cycles marked).

### 2.1 Constant-amplitude checks
CA checks: fresh model state for every amplitude, ramp 0 → −ε_a in 8 steps, then 250 cycles −ε_a → +ε_a → −ε_a; model σa = mean over cycles 241–250 of (max − min)/2 of the 16 substep stresses (rule of `run_szlosarek_benchmark`). Targets: the calibration target, the Ramberg–Osgood curve of Szlosarek Eqs. (8)–(9) at d = 0.5 (K′ = 3342 MPa, n′ = 0.397, E = 195 GPa, p. 622), at the four calibration amplitudes; and the measured OPARA-830 CA tests at their five amplitudes (reversal-point σa, mean of cycles 241–250, `data/opara830_ca_reversals_c1-250.csv`). The physical time basis lowers the CA stress amplitudes, but the CA over-prediction remains: bias +69.8 → +51.5 MPa against the R–O target and +74.2 → +55.9 MPa against the measured tests; Rp0.2 336.8 → 336.6 MPa against 390 MPa (the paper gives no rate for the tensile test; the same ε̇ is used).

| ε_a [%] | period, physical [s] | σa model, cycle-fraction dt [MPa] | σa model, physical dt [MPa] | target: R–O, Eqs. (8)–(9), d = 0.5 [MPa] | measured: OPARA-830 CA, cycles 241–250 [MPa] | physical − target / − measured [MPa] |
| --- | --- | --- | --- | --- | --- | --- |
| 0.3 | 3 | 358.4 | 347.9 | 262.8 | 285.8 (ε_a 0.302 %) | +85.2 / +62.1 |
| 0.4 | 4 | 397.7 | 382.3 | – | 316.2 (ε_a 0.400 %) | – / +66.1 |
| 0.5 | 5 | 428.8 | 410.4 | 343.3 | – | +67.1 / – |
| 0.6 | 6 | 451.3 | 431.3 | – | 364.7 (ε_a 0.600 %) | – / +66.6 |
| 0.7 | 7 | 470.6 | 449.2 | 405.3 | – | +44.0 / – |
| 0.8 | 8 | 486.7 | 464.0 | – | 411.8 (ε_a 0.800 %) | – / +52.2 |
| 1.0 | 10 | 512.8 | 489.9 | 480.0 | 457.2 (ε_a 1.000 %) | +9.9 / +32.7 |
| Rp0.2 (monotonic) | – | 336.8 | 336.6 | 390.0 | – | -53.4 / – |
| RMSE (bias) vs. R–O target |  | 73.8 (+69.8) | 58.7 (+51.5) |  |  |  |
| RMSE (bias) vs. OPARA-830 CA |  | 75.0 (+74.2) | 57.4 (+55.9) |  |  |  |

### 2.2 Both OPARA-830 transitions at corresponding reversals
Both OPARA-830 transitions are compared at corresponding strain reversals (pairing unchanged from Revision-4). With the physical time basis the Block-1 amplitude bias falls from +74.3 to +58.6 MPa (`trans_comp`) and from +70.7 to +55.0 MPa (`trans_tension`), the Block-2 bias from +53.1 to +37.0 and from +51.5 to +35.5 MPa. The error of the mean-stress jump at cycle 1001 falls from +23.9 to +6.3 MPa and from -20.0 to -2.4 MPa. The relaxation after the drop is not improved: σm RMSE over 1001–1400 is 32.17 (`trans_comp`) and 33.23 MPa (`trans_tension`) with physical dt, against 31.40 and 32.73 MPa before; the model relaxes too fast during the first amplitude steps of Block 2 (cycles 1100–1300 in the next table) and both reach about zero by cycle 1400.

| Test | Window | σa bias / RMSE, physical dt [MPa] | σm bias / RMSE, physical dt [MPa] | σa bias / RMSE, cycle-fraction dt (Rev-4) [MPa] | σm bias / RMSE, cycle-fraction dt [MPa] |
| --- | --- | --- | --- | --- | --- |
| `trans_comp` | Block 1, cycles 1–1000 | +58.6 / 61.15 | -2.5 / 9.73 | +74.3 / 78.17 | -2.5 / 9.73 |
| `trans_comp` | Block 1, cycles 101–1000 | +62.9 / 64.13 | -1.0 / 8.77 | +80.4 / 82.15 | -1.0 / 8.78 |
| `trans_comp` | cycles 1–100 only | +19.4 / 19.44 | -15.8 / 15.92 | +19.4 / 19.44 | -15.8 / 15.92 |
| `trans_comp` | Block 2, cycles 1001–2000 | +37.0 / 40.15 | -6.5 / 20.72 | +53.1 / 57.28 | -5.8 / 20.29 |
| `trans_comp` | relaxation 1001–1400 | +20.5 / 21.57 | -23.4 / 32.17 | +29.1 / 30.65 | -22.3 / 31.40 |
| `trans_comp` | all, 1–2000 | +47.8 / 51.72 | -4.5 / 16.19 | +63.7 / 68.53 | -4.2 / 15.91 |
| `trans_comp` | all, 101–2000 | +49.3 / 52.88 | -3.9 / 16.20 | +66.0 / 70.17 | -3.6 / 15.91 |
| `trans_tension` | Block 1, cycles 1–1000 | +55.0 / 57.68 | -2.8 / 8.70 | +70.7 / 74.76 | -2.9 / 8.69 |
| `trans_tension` | Block 1, cycles 101–1000 | +59.2 / 60.54 | -1.8 / 8.15 | +76.7 / 78.61 | -1.8 / 8.14 |
| `trans_tension` | cycles 1–100 only | +16.8 / 16.82 | -12.6 / 12.65 | +16.8 / 16.82 | -12.6 / 12.64 |
| `trans_tension` | Block 2, cycles 1001–2000 | +35.5 / 38.64 | +11.3 / 21.25 | +51.5 / 55.77 | +10.6 / 20.90 |
| `trans_tension` | relaxation 1001–1400 | +18.9 / 20.02 | +22.1 / 33.23 | +27.6 / 29.02 | +21.0 / 32.73 |
| `trans_tension` | all, 1–2000 | +45.2 / 49.09 | +4.2 / 16.24 | +61.1 / 65.95 | +3.9 / 16.01 |
| `trans_tension` | all, 101–2000 | +46.7 / 50.22 | +5.1 / 16.41 | +63.5 / 67.55 | +4.7 / 16.17 |

### 2.3 Mean-stress relaxation after the 1.0 % → 0.1 % drop
| Test | time basis | σm(1001) exp / model | σm(1100) exp / model | σm(1200) exp / model | σm(1300) exp / model | σm(1400) exp / model | half-relaxation cycle exp / model | σm RMSE / bias, 1001–1400 [MPa] |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `trans_comp` | physical | +209.2 / +215.5 | +198.3 / +182.4 | +71.5 / +12.1 | +17.1 / +4.0 | +1.4 / +1.1 | 1102 / 1101 | 32.17 / -23.4 |
| `trans_comp` | cycle-fraction (Rev-1..4) | +209.2 / +233.1 | +198.3 / +184.8 | +71.5 / +12.9 | +17.1 / +4.1 | +1.4 / +1.4 | 1102 / 1101 | 31.40 / -22.3 |
| `trans_tension` | physical | -213.1 / -215.5 | -175.9 / -182.4 | -73.5 / -12.1 | -22.1 / -4.0 | -6.8 / -1.1 | 1102 / 1101 | 33.23 / +22.1 |
| `trans_tension` | cycle-fraction (Rev-1..4) | -213.1 / -233.1 | -175.9 / -184.8 | -73.5 / -12.9 | -22.1 / -4.1 | -6.8 / -1.4 | 1102 / 1101 | 32.73 / +21.0 |

### 2.4 Flagged cycles 1–100 of `trans_tension`
Flagged cycles 1–100 of `trans_tension`: the OPARA-830 readme states that in this test "the stress was calculated wrong in the first 100 cycles and corrected afterwads" and that a small discontinuity at cycle 100 can come from the correction. The values are used as published (not corrected, not removed) in every window that contains them, and every Block-1 and all-cycle metric is also given without them (cycles 101–1000 and 101–2000). Excluding them changes the `trans_tension` Block-1 amplitude bias from +55.0 to +59.2 MPa and the σm RMSE from 8.70 to 8.15 MPa (physical dt); over cycles 1–100 alone the bias is +16.8 MPa (σa) and -12.6 MPa (σm). Experimental plausibility of the corrected values: mean σa over cycles 1–100 is 178.2 MPa in `trans_tension` against 175.5 MPa in `trans_comp` (same 0.1 % amplitude, difference +2.6 MPa), and 263.6 against 259.4 MPa in the unflagged cycles 101–200 (difference +4.2 MPa); the discontinuity is σa 177.9 → 175.5 MPa (-2.4 MPa) from cycle 99 to 100 in `trans_tension` (`trans_comp`: 175.5 → 175.7 MPa (+0.2 MPa)). No conclusion depends on the flagged cycles.

## 3. Constant-Amplitude Calibration Audit and Scope of the Fixed-Parameter Claim (Point 2)
`src/pc506_revision5_calibration_audit.py` writes `results/calibration_audit_rev5.json`: CA targets with source and page, fitting procedure, freeze commit, the parameter values read from the code (live) and from every committed version of the file (no parameter changed after its freeze), and the achieved CA residuals. **Scope of the fixed-parameter claim.** No parameter of any variant was changed after its freeze commit, and every held-out result of Revisions 1–5 was computed after it with these values. The freeze commit of each variant already contains that variant's first held-out outputs (v2: `36e26e9`; v3 316L and 304 SS: `9aca944`), so the repository cannot show that the values were fixed before the first held-out run inside that commit. For v3 316L the OPARA-830 cycle data were obtained after the freeze (the Revision-2 record notes OPARA-830 HTTP 503 at 2026-12-04T19:20Z; the zips used carry local file times of 2026-12-04 22:18–22:22 CET, about seven hours after `9aca944`), but the VA values quoted in the paper text (σa 444 → 176 MPa at cycles 1000/1001, σm about +195 to +209 MPa, N_f = 6,540) were printed as comparators by the freeze-commit code and were therefore known when the parameters were set. The fixed-parameter claim is therefore limited to: no refit after the freeze commits and none to the OPARA-830 cycle-by-cycle record; it is not a demonstration of a blind calibration against the paper's VA summary values. The CA residuals of the 316L calibration (Section 2.1) are of the same size as the VA amplitude bias, which is consistent with no VA tuning but does not prove it. For 304 SS, the nine tabulated n2 values were in the file when τ0 = 52 MPa was set.

| Variant | CA targets and source | fitting procedure | frozen in (commit, time) and what that commit already contains | CA residual after freezing |
| --- | --- | --- | --- | --- |
| v2, stress-controlled 316L (`src/pc506_316l_model.py`, G = 120, seed 2026) | no numeric CA targets recorded; Revision-1/2 records: "CA R = −1 response", "elastic/yield properties and CA S-N order of magnitude (225–290 MPa)"; elastic constants C11/C12/C44 = 207/133/117 GPa (Ledbetter, via HAL 2024) | manual, no optimizer, no recorded iterations; τ0, K_f, β_cs, τ_cs, G_c named as calibrated | `36e26e9`, 2026-12-04T04:13:35+01:00; the same commit already contains `results/pc506_316l_v2_results.json`; parameter values identical in all 1 committed version(s) of the file up to Revision-4: yes | none reported (no target to compare with) |
| v3, strain-controlled 316L (`szlosarek_316l_params()`, G = 64, seed 2026) | Szlosarek et al. 2025: E = 195 GPa and Rp0.2 = 390 MPa (p. 622); R–O Eqs. (8)–(9) at d = 0.5 (p. 622): σa = 262.8/343.3/405.3/480.0 MPa at ε_a = 0.3/0.5/0.7/1.0 %; G_c: recorded target "~1,000–17,000 cycles across 1.0 %–0.3 %", which does not match the paper's Table 3 (1,334–65,535 cycles); no per-amplitude life target recorded | manual, no optimizer; τ0 = 46 MPa, K_f, two-component Armstrong–Frederick back stress, H_bz, G_c tuned by hand (Revision-2 record) | `9aca944`, 2026-12-04T15:25:47+01:00; the same commit already contains `results/pc506_v3_blind_validation.json`; parameter values identical in all 2 committed version(s) of the file up to Revision-4: yes; stored-energy slip-rate factor changed afterwards in `04299e2` (crossing cycles only, not stresses) | physical dt: Rp0.2 336.6 vs. 390 MPa; σa RMSE 58.7 MPa (bias +51.5) vs. R–O, 57.4 MPa vs. OPARA-830 CA (Section 2.1) |
| v3, strain-controlled 304 SS (`run_asm_table65_benchmark()`, G = 48, seed 2026) | ASM Table 6.5 anchors as used by the code: Δε = 4.25 % → N = 100 (fit target) and Δε = 0.84 % → N = 15,000 (check only); not verified against the chapter (Section 5) | all v3 316L values kept except τ0 (46 → 52 MPa, set by hand, no source recorded) and G_c: one-point scaling of the start value 1,850 J/m² by 100/N50,model(4.25 %) at run time → 7254.902 J/m² | `9aca944`, 2026-12-04T15:25:47+01:00; the same commit already contains `results/pc506_v3_blind_validation.json`; parameter values identical in all 2 committed version(s) of the file up to Revision-4: yes | KM t(24) at 4.25 %: 95 vs. 100; at 0.84 %: 2,964 vs. 15,000 (cross-endpoint, Section 5) |

Complete v3 parameter lists, 316L against 304 SS (every changed entry in bold):

| parameter (`szlosarek_316l_params()` key) | v3 316L | v3 304 SS | 316L → 304 |
| --- | --- | --- | --- |
| b | 2.5e-10 | 2.5e-10 | same |
| mu | 75000 | 75000 | same |
| alpha_taylor | 0.3 | 0.3 | same |
| k_hp | 0.22 | 0.22 | same |
| **tau_0** | 46 | 52 | **changed** |
| rho_0 | 1e+12 | 1e+12 | same |
| K_f | 22 | 22 | same |
| y_c0 | 1.8e-08 | 1.8e-08 | same |
| y_c_max | 5.5e-08 | 5.5e-08 | same |
| tau_cs | 135 | 135 | same |
| tau_cs_scale | 55 | 55 | same |
| beta_cs | 0.25 | 0.25 | same |
| d_struct_0 | 1.5e-06 | 1.5e-06 | same |
| K_sim | 10 | 10 | same |
| d_struct_min | 2.5e-07 | 2.5e-07 | same |
| d_struct_max | 2e-06 | 2e-06 | same |
| c_refine | 6 | 6 | same |
| c_recover | 0.25 | 0.25 | same |
| tau_psb_nuc | 135 | 135 | same |
| delta_tau_psb | 12 | 12 | same |
| c_psb_grow | 10 | 10 | same |
| c_psb_heal | 0.01 | 0.01 | same |
| c_chi1 | 16000 | 16000 | same |
| d_chi1 | 450 | 450 | same |
| c_chi2 | 2600 | 2600 | same |
| d_chi2 | 58 | 58 | same |
| gamma_dot_0 | 0.12 | 0.12 | same |
| m_rate | 12 | 12 | same |
| H_bz | 18000 | 18000 | same |
| a_th | 5e-05 | 5e-05 | same |
| xi_stored | 0.05 | 0.05 | same |
| p_irr_min | 0.04 | 0.04 | same |
| p_irr_max | 0.22 | 0.22 | same |
| k_normal | 0.55 | 0.55 | same |
| sigma_y_ref | 390 | 390 | same |
| **G_c** | 18500 | 7254.902 | **changed** |
| **SVE grains G** | 64 | 48 | **changed** |

Complete v2 parameter list (`default_316l_params()`, unchanged since `36e26e9`):

| parameter | value | parameter | value |
| --- | --- | --- | --- |
| b | 2.5e-10 | c_recover | 0.3 |
| mu | 73900 | tau_psb_nuc | 106 |
| alpha_taylor | 0.3 | delta_tau_psb | 20 |
| k_hp | 0.2 | c_psb_grow | 16 |
| tau_0 | 52 | c_psb_heal | 0.015 |
| rho_0 | 1e+12 | c_chi | 2600 |
| K_f | 28 | d_chi | 70 |
| y_c0 | 2.6e-08 | gamma_dot_0 | 0.0025 |
| y_c_max | 7e-08 | m_rate | 10 |
| tau_cs | 105 | H_bz | 22000 |
| tau_cs_scale | 45 | a_th | 5e-05 |
| beta_cs | 0.2 | xi_stored | 0.05 |
| c_sweep | 1.2 | p_irr_min | 0.03 |
| d_struct_0 | 1.5e-06 | p_irr_max | 0.24 |
| K_sim | 10 | k_normal | 0.65 |
| d_struct_min | 2.5e-07 | sigma_y_ref | 230 |
| d_struct_max | 2e-06 | G_c | 260 |
| c_refine | 8 |  |  |

## 4. Substep and Cycle-Jump Refinement on Common Horizons (Point 3)
`src/pc506_revision5_refinement_horizons.py` runs the six schedules (CA ±290, CA ±250, Hi–Lo, Lo–Hi, FR OL, TO OL) of the unchanged stress-controlled SVE in eight settings and analyses them in four families, each varying one discretization parameter: **substep refinement** n_sub = 16/32/64 with exact stepping (no jump) and with jump_tol = 0.010 fixed; **jump refinement** jump_tol = 0.060/0.025/0.010 at n_sub = 32, against exact stepping at H = 10⁴. Exact runs end at 10⁴ cycles, jumped runs at 3×10⁶ (max_jump 10,000); a result at horizon H is the run right-censored at H, so every comparison in one row uses the same H. Reproduction: the exact n_sub = 32 runs equal the Revision-4 exact runs censored at 10⁴ (6 of 6 schedules identical) and the jump_tol = 0.010 runs equal the Revision-4 runs (12 of 12 identical). Outputs: `results/rev5_refinement_horizons.json`, `results/per_grain_events_rev5.csv` (every grain, schedule and setting). Eligibility rules (stated with every effect below):

- **R1, Hi–Lo Miner D** (302 cycles at ±290 MPa, then ±250 MPa): 302 < N_g,HiLo <= H; uncensored if N_g,CA290 <= H and N_g,CA250 <= H; D = 302/N_g,CA290 + (N_g,HiLo - 302)/N_g,CA250.
- **R2, Lo–Hi Miner D** (6,729 cycles at ±250 MPa, then ±290 MPa): 6729 < N_g,LoHi <= H; uncensored if N_g,CA250 <= H and N_g,CA290 <= H; D = 6729/N_g,CA250 + (N_g,LoHi - 6729)/N_g,CA290.
- **R3, FR OL ratio** (cycle 1 ±360 MPa sine, tension first, then ±250 MPa): 1 < N_g,FR_OL <= H; uncensored if N_g,CA250 <= H; R = N_g,FR_OL/N_g,CA250.
- **R4, TO OL ratio** (cycle 1 0 → +360 → 0 MPa, then ±250 MPa): 1 < N_g,TO_OL <= H; uncensored if N_g,CA250 <= H; R = N_g,TO_OL/N_g,CA250.
- Aggregate for every effect: seed = 2026, G = 120 grains (the same SVE in every run). Post-switch crosser at H = grain that crosses after the switch (R1, R2) or after the overload cycle (R3, R4) and not later than H. Censoring bounds: post-switch crossers whose CA crossing is censored at H: Miner term n/N_CA in (0, n/H), ratio N_OL/N_CA in (0, N_OL/H); bounds = medians of per-grain lower and upper values over all post-switch crossers. Matched cohort = grains whose effect is defined and uncensored at H in every setting of the table row.

### 4.1 Substep refinement, exact stepping, H = 10⁴
| Effect (rule; aggregate) | matched grains | exact n16 median [IQR] | exact n32 median [IQR] | exact n64 median [IQR] | max \|Δ\| vs. exact n64 (exact n16 / exact n32) | post-switch crossers (uncensored) exact n16 / exact n32 / exact n64 | median bounds, all post-switch crossers exact n16 / exact n32 / exact n64 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Hi–Lo Miner D (R1; seed 2026, G = 120) | 50 | 1.011 [0.985–1.030] | 1.032 [1.011–1.053] | 1.031 [1.017–1.054] | 0.085 / 0.018 | 57 (50) / 65 (61) / 65 (61) | [1.004, 1.013] / [1.027, 1.030] / [1.027, 1.030] |
| Lo–Hi Miner D (R2; seed 2026, G = 120) | 7 | 1.023 [1.007–1.069] | 1.003 [1.002–1.020] | 1.002 [1.001–1.012] | 0.069 / 0.009 | 17 (7) / 21 (8) / 21 (9) | [1.005, 1.228] / [0.931, 1.145] / [0.880, 1.118] |
| FR OL N_OL/N_CA250 (R3; seed 2026, G = 120) | 68 | 1.034 [1.016–1.083] | 1.016 [1.008–1.042] | 1.016 [1.007–1.039] | 1.161 / 0.030 | 68 (68) / 69 (69) / 69 (69) | [1.034, 1.034] / [1.015, 1.015] / [1.015, 1.015] |
| TO OL N_OL/N_CA250 (R4; seed 2026, G = 120) | 68 | 1.032 [1.011–1.087] | 1.021 [1.008–1.059] | 1.019 [1.008–1.053] | 1.289 / 0.033 | 68 (68) / 69 (69) / 69 (69) | [1.032, 1.032] / [1.023, 1.023] / [1.019, 1.019] |

### 4.2 Substep refinement at jump_tol = 0.010, H = 10⁴ to 3×10⁶
| Effect (rule; aggregate) | H | matched grains | n16 tol 0.010 median [IQR] | n32 tol 0.010 median [IQR] | n64 tol 0.010 median [IQR] | max \|Δ\| vs. n64 tol 0.010 (n16 tol 0.010 / n32 tol 0.010) | post-switch crossers (uncensored) n16 tol 0.010 / n32 tol 0.010 / n64 tol 0.010 | median bounds, all post-switch crossers n16 tol 0.010 / n32 tol 0.010 / n64 tol 0.010 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Hi–Lo Miner D (R1; seed 2026, G = 120) | 10⁴ | 47 | 1.013 [0.971–1.042] | 1.037 [1.012–1.058] | 1.025 [1.000–1.047] | 0.167 / 0.082 | 55 (48) / 62 (59) / 61 (58) | [1.001, 1.013] / [1.025, 1.032] / [1.024, 1.025] |
| Hi–Lo Miner D (R1; seed 2026, G = 120) | 10⁵ | 63 | 0.996 [0.866–1.025] | 1.020 [0.941–1.054] | 1.012 [0.947–1.042] | 0.256 / 0.082 | 75 (63) / 84 (75) / 83 (75) | [0.961, 0.969] / [1.005, 1.005] / [1.001, 1.001] |
| Hi–Lo Miner D (R1; seed 2026, G = 120) | 10⁶ | 67 | 0.981 [0.860–1.024] | 1.015 [0.923–1.052] | 1.007 [0.938–1.037] | 0.558 / 0.082 | 83 (67) / 91 (77) / 91 (78) | [0.944, 0.949] / [1.000, 1.000] / [0.995, 0.995] |
| Hi–Lo Miner D (R1; seed 2026, G = 120) | 3×10⁶ | 70 | 0.973 [0.854–1.022] | 1.012 [0.903–1.050] | 1.001 [0.904–1.031] | 0.558 / 0.082 | 92 (72) / 102 (82) / 102 (80) | [0.904, 0.904] / [0.994, 0.994] / [0.984, 0.984] |
| Lo–Hi Miner D (R2; seed 2026, G = 120) | 10⁴ | 8 | 1.044 [1.022–1.095] | 1.004 [0.997–1.011] | 0.995 [0.979–1.000] | 0.105 / 0.037 | 21 (10) / 22 (10) / 23 (11) | [1.017, 1.253] / [0.943, 1.129] / [0.962, 1.021] |
| Lo–Hi Miner D (R2; seed 2026, G = 120) | 10⁵ | 23 | 1.086 [1.025–1.127] | 1.003 [0.988–1.016] | 0.998 [0.968–1.025] | 0.342 / 0.060 | 53 (25) / 53 (26) / 55 (28) | [1.126, 1.154] / [1.044, 1.099] / [1.043, 1.103] |
| Lo–Hi Miner D (R2; seed 2026, G = 120) | 10⁶ | 27 | 1.086 [1.034–1.146] | 1.008 [0.992–1.028] | 1.001 [0.977–1.035] | 0.804 / 0.077 | 55 (29) / 54 (28) / 56 (31) | [1.126, 1.126] / [1.049, 1.049] / [1.050, 1.051] |
| Lo–Hi Miner D (R2; seed 2026, G = 120) | 3×10⁶ | 30 | 1.092 [1.042–1.268] | 1.010 [0.993–1.042] | 1.007 [0.980–1.045] | 0.804 / 0.218 | 58 (34) / 57 (33) / 59 (33) | [1.132, 1.133] / [1.044, 1.044] / [1.047, 1.047] |
| FR OL N_OL/N_CA250 (R3; seed 2026, G = 120) | 10⁴ | 66 | 1.072 [1.026–1.098] | 1.027 [1.001–1.047] | 1.030 [1.003–1.050] | 0.627 / 0.116 | 66 (66) / 67 (67) / 68 (67) | [1.072, 1.072] / [1.027, 1.027] / [1.029, 1.029] |
| FR OL N_OL/N_CA250 (R3; seed 2026, G = 120) | 10⁵ | 82 | 1.051 [1.008–1.094] | 1.021 [0.994–1.045] | 1.025 [0.992–1.048] | 0.627 / 0.454 | 82 (82) / 84 (84) / 84 (84) | [1.051, 1.051] / [1.021, 1.021] / [1.024, 1.024] |
| FR OL N_OL/N_CA250 (R3; seed 2026, G = 120) | 10⁶ | 86 | 1.040 [0.999–1.093] | 1.018 [0.993–1.043] | 1.023 [0.990–1.047] | 0.627 / 0.454 | 91 (86) / 89 (86) / 88 (87) | [1.030, 1.030] / [1.017, 1.017] / [1.021, 1.021] |
| FR OL N_OL/N_CA250 (R3; seed 2026, G = 120) | 3×10⁶ | 89 | 1.034 [0.987–1.092] | 1.017 [0.987–1.040] | 1.019 [0.989–1.047] | 0.627 / 0.454 | 97 (91) / 96 (91) / 96 (89) | [1.028, 1.028] / [1.009, 1.009] / [1.009, 1.009] |
| TO OL N_OL/N_CA250 (R4; seed 2026, G = 120) | 10⁴ | 66 | 1.054 [1.015–1.099] | 1.045 [1.024–1.083] | 1.038 [1.022–1.072] | 0.661 / 0.074 | 67 (67) / 68 (68) / 68 (67) | [1.053, 1.053] / [1.045, 1.045] / [1.037, 1.037] |
| TO OL N_OL/N_CA250 (R4; seed 2026, G = 120) | 10⁵ | 82 | 1.037 [0.999–1.093] | 1.043 [1.016–1.080] | 1.036 [1.011–1.061] | 0.661 / 0.194 | 82 (82) / 84 (84) / 85 (84) | [1.037, 1.037] / [1.043, 1.043] / [1.036, 1.036] |
| TO OL N_OL/N_CA250 (R4; seed 2026, G = 120) | 10⁶ | 86 | 1.034 [0.995–1.090] | 1.042 [1.013–1.080] | 1.036 [1.008–1.061] | 0.745 / 0.194 | 87 (86) / 87 (86) / 87 (87) | [1.032, 1.032] / [1.042, 1.042] / [1.035, 1.035] |
| TO OL N_OL/N_CA250 (R4; seed 2026, G = 120) | 3×10⁶ | 89 | 1.032 [0.992–1.087] | 1.039 [1.011–1.078] | 1.035 [1.000–1.059] | 0.745 / 0.194 | 95 (91) / 94 (91) / 94 (89) | [1.022, 1.022] / [1.034, 1.034] / [1.032, 1.032] |

### 4.3 Jump refinement against exact stepping, n_sub = 32, H = 10⁴
| Effect (rule; aggregate) | matched grains | exact n32 median [IQR] | n32 tol 0.060 median [IQR] | n32 tol 0.025 median [IQR] | n32 tol 0.010 median [IQR] | max \|Δ\| vs. exact n32 (n32 tol 0.060 / n32 tol 0.025 / n32 tol 0.010) | post-switch crossers (uncensored) exact n32 / n32 tol 0.060 / n32 tol 0.025 / n32 tol 0.010 | median bounds, all post-switch crossers exact n32 / n32 tol 0.060 / n32 tol 0.025 / n32 tol 0.010 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Hi–Lo Miner D (R1; seed 2026, G = 120) | 54 | 1.032 [1.011–1.051] | 1.010 [0.985–1.029] | 1.015 [0.979–1.037] | 1.032 [1.002–1.056] | 0.176 / 0.135 / 0.031 | 65 (61) / 60 (54) / 60 (58) / 62 (59) | [1.027, 1.030] / [1.006, 1.007] / [1.004, 1.009] / [1.025, 1.032] |
| Lo–Hi Miner D (R2; seed 2026, G = 120) | 3 | 1.003 [1.003–1.004] | 1.025 [0.984–1.037] | 1.018 [1.009–1.030] | 1.010 [1.007–1.012] | 0.060 / 0.038 / 0.011 | 21 (8) / 22 (8) / 24 (12) / 22 (10) | [0.931, 1.145] / [0.776, 1.063] / [0.993, 1.068] / [0.943, 1.129] |
| FR OL N_OL/N_CA250 (R3; seed 2026, G = 120) | 59 | 1.015 [1.008–1.044] | 1.041 [1.003–1.070] | 1.030 [1.010–1.065] | 1.024 [0.996–1.047] | 0.210 / 0.120 / 0.097 | 69 (69) / 59 (59) / 67 (67) / 67 (67) | [1.015, 1.015] / [1.041, 1.041] / [1.027, 1.027] / [1.027, 1.027] |
| TO OL N_OL/N_CA250 (R4; seed 2026, G = 120) | 56 | 1.023 [1.008–1.065] | 1.049 [1.024–1.091] | 1.044 [1.023–1.092] | 1.048 [1.023–1.085] | 0.235 / 0.123 / 0.147 | 69 (69) / 56 (56) / 66 (66) / 68 (68) | [1.023, 1.023] / [1.049, 1.049] / [1.043, 1.043] / [1.045, 1.045] |

### 4.4 Jump refinement, n_sub = 32, H = 10⁴ to 3×10⁶
| Effect (rule; aggregate) | H | matched grains | n32 tol 0.060 median [IQR] | n32 tol 0.025 median [IQR] | n32 tol 0.010 median [IQR] | max \|Δ\| vs. n32 tol 0.010 (n32 tol 0.060 / n32 tol 0.025) | post-switch crossers (uncensored) n32 tol 0.060 / n32 tol 0.025 / n32 tol 0.010 | median bounds, all post-switch crossers n32 tol 0.060 / n32 tol 0.025 / n32 tol 0.010 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Hi–Lo Miner D (R1; seed 2026, G = 120) | 10⁴ | 54 | 1.010 [0.985–1.029] | 1.015 [0.979–1.037] | 1.032 [1.002–1.056] | 0.166 / 0.156 | 60 (54) / 60 (58) / 62 (59) | [1.006, 1.007] / [1.004, 1.009] / [1.025, 1.032] |
| Hi–Lo Miner D (R1; seed 2026, G = 120) | 10⁵ | 70 | 0.993 [0.865–1.025] | 0.991 [0.900–1.035] | 1.019 [0.989–1.050] | 0.630 / 0.505 | 80 (71) / 82 (73) / 84 (75) | [0.986, 0.986] / [0.976, 0.976] / [1.005, 1.005] |
| Hi–Lo Miner D (R1; seed 2026, G = 120) | 10⁶ | 76 | 0.989 [0.810–1.025] | 0.986 [0.893–1.031] | 1.014 [0.941–1.049] | 0.630 / 0.505 | 91 (78) / 91 (77) / 91 (77) | [0.958, 0.958] / [0.946, 0.956] / [1.000, 1.000] |
| Hi–Lo Miner D (R1; seed 2026, G = 120) | 3×10⁶ | 79 | 0.988 [0.668–1.023] | 0.982 [0.885–1.029] | 1.011 [0.926–1.048] | 0.630 / 0.511 | 102 (79) / 102 (82) / 102 (82) | [0.905, 0.905] / [0.916, 0.916] / [0.994, 0.994] |
| Lo–Hi Miner D (R2; seed 2026, G = 120) | 10⁴ | 5 | 1.025 [0.980–1.044] | 1.018 [1.007–1.042] | 1.003 [1.000–1.010] | 0.067 / 0.062 | 22 (8) / 24 (12) / 22 (10) | [0.776, 1.063] / [0.993, 1.068] / [0.943, 1.129] |
| Lo–Hi Miner D (R2; seed 2026, G = 120) | 10⁵ | 21 | 0.926 [0.827–0.980] | 0.992 [0.946–1.025] | 1.009 [0.999–1.027] | 0.366 / 0.216 | 54 (25) / 56 (27) / 53 (26) | [1.013, 1.034] / [1.045, 1.095] / [1.044, 1.099] |
| Lo–Hi Miner D (R2; seed 2026, G = 120) | 10⁶ | 27 | 0.926 [0.834–0.999] | 0.986 [0.948–1.028] | 1.008 [0.993–1.028] | 0.393 / 0.216 | 57 (32) / 57 (31) / 54 (28) | [1.025, 1.025] / [1.048, 1.055] / [1.049, 1.049] |
| Lo–Hi Miner D (R2; seed 2026, G = 120) | 3×10⁶ | 30 | 0.939 [0.843–1.023] | 0.996 [0.951–1.052] | 1.008 [0.993–1.035] | 0.393 / 0.734 | 60 (33) / 60 (36) / 57 (33) | [1.023, 1.023] / [1.045, 1.046] / [1.044, 1.044] |
| FR OL N_OL/N_CA250 (R3; seed 2026, G = 120) | 10⁴ | 59 | 1.041 [1.003–1.070] | 1.030 [1.010–1.065] | 1.024 [0.996–1.047] | 0.306 / 0.139 | 59 (59) / 67 (67) / 67 (67) | [1.041, 1.041] / [1.027, 1.027] / [1.027, 1.027] |
| FR OL N_OL/N_CA250 (R3; seed 2026, G = 120) | 10⁵ | 78 | 1.039 [0.985–1.076] | 1.021 [0.988–1.061] | 1.024 [0.996–1.047] | 0.584 / 0.383 | 80 (79) / 83 (82) / 84 (84) | [1.039, 1.039] / [1.020, 1.020] / [1.021, 1.021] |
| FR OL N_OL/N_CA250 (R3; seed 2026, G = 120) | 10⁶ | 85 | 1.035 [0.979–1.077] | 1.017 [0.971–1.053] | 1.019 [0.993–1.044] | 1.062 / 0.383 | 88 (87) / 88 (86) / 89 (86) | [1.035, 1.035] / [1.016, 1.016] / [1.017, 1.017] |
| FR OL N_OL/N_CA250 (R3; seed 2026, G = 120) | 3×10⁶ | 88 | 1.035 [0.975–1.079] | 1.016 [0.960–1.053] | 1.017 [0.989–1.041] | 1.062 / 0.621 | 96 (88) / 96 (91) / 96 (91) | [1.031, 1.031] / [1.010, 1.010] / [1.009, 1.009] |
| TO OL N_OL/N_CA250 (R4; seed 2026, G = 120) | 10⁴ | 56 | 1.049 [1.024–1.091] | 1.044 [1.023–1.092] | 1.048 [1.023–1.085] | 0.306 / 0.115 | 56 (56) / 66 (66) / 68 (68) | [1.049, 1.049] / [1.043, 1.043] / [1.045, 1.045] |
| TO OL N_OL/N_CA250 (R4; seed 2026, G = 120) | 10⁵ | 76 | 1.059 [1.024–1.125] | 1.038 [1.018–1.080] | 1.045 [1.022–1.082] | 1.038 / 0.220 | 78 (77) / 83 (82) / 84 (84) | [1.058, 1.058] / [1.035, 1.035] / [1.043, 1.043] |
| TO OL N_OL/N_CA250 (R4; seed 2026, G = 120) | 10⁶ | 85 | 1.059 [1.024–1.133] | 1.031 [1.014–1.072] | 1.043 [1.013–1.081] | 1.827 / 0.322 | 88 (87) / 87 (86) / 87 (86) | [1.056, 1.056] / [1.031, 1.031] / [1.042, 1.042] |
| TO OL N_OL/N_CA250 (R4; seed 2026, G = 120) | 3×10⁶ | 88 | 1.056 [1.023–1.127] | 1.031 [0.999–1.072] | 1.041 [1.012–1.079] | 1.827 / 0.774 | 95 (88) / 94 (91) / 94 (91) | [1.049, 1.049] / [1.027, 1.027] / [1.034, 1.034] |

### 4.5 Full-cohort KM N50 by setting and horizon
| Schedule (KM N50, crossed/120 at H) | H | exact n16 | exact n32 | exact n64 | n32 tol 0.060 | n32 tol 0.025 | n16 tol 0.010 | n32 tol 0.010 | n64 tol 0.010 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| CA ±290 MPa | 10⁴ | 629 (94) | 970 (92) | 1,072 (92) | 1,084.6 (90) | 1,055.2 (90) | 648.8 (91) | 1,006.4 (91) | 1,110.3 (91) |
| CA ±290 MPa | 3×10⁶ | – | – | – | 1,084.6 (116) | 1,055.2 (115) | 648.8 (116) | 1,006.4 (115) | 1,110.3 (115) |
| CA ±250 MPa | 10⁴ | 6,356 (69) | 6,387 (70) | 6,539 (70) | 8,966.1 (63) | 8,126.2 (67) | 7,992.8 (67) | 7,476.4 (68) | 7,515.9 (67) |
| CA ±250 MPa | 3×10⁶ | – | – | – | 8,966.1 (88) | 8,126.2 (91) | 7,992.8 (91) | 7,476.4 (91) | 7,515.9 (89) |
| Hi–Lo `290×302 → 250` | 10⁴ | 3,259 (76) | 4,867 (74) | 5,172 (74) | 5,454.5 (69) | 5,238.3 (69) | 3,394.0 (74) | 5,218.1 (71) | 5,404.6 (70) |
| Hi–Lo `290×302 → 250` | 3×10⁶ | – | – | – | 5,454.5 (111) | 5,238.3 (111) | 3,394.0 (111) | 5,218.1 (111) | 5,404.6 (111) |
| Lo–Hi `250×6729 → 290` | 10⁴ | 6,356 (79) | 6,387 (83) | 6,539 (82) | 7,046.9 (77) | 6,955 (79) | 6,843.6 (78) | 6,832.8 (80) | 6,842.9 (79) |
| Lo–Hi `250×6729 → 290` | 3×10⁶ | – | – | – | 7,046.9 (115) | 6,955 (115) | 6,843.6 (115) | 6,832.8 (115) | 6,842.9 (115) |
| FR OL: ±360 (cycle 1) → ±250 | 10⁴ | 6,692 (68) | 6,542 (69) | 6,614 (69) | > 10⁴ (59) | 8,249.2 (67) | 7,570.2 (66) | 7,657.5 (67) | 7,682.3 (68) |
| FR OL: ±360 (cycle 1) → ±250 | 3×10⁶ | – | – | – | 10,639.5 (96) | 8,249.2 (96) | 7,570.2 (97) | 7,657.5 (96) | 7,682.3 (96) |
| TO OL: 0→+360→0 (cycle 1) → ±250 | 10⁴ | 6,704 (68) | 6,520 (69) | 6,594 (69) | > 10⁴ (56) | 8,466.6 (66) | 7,706.4 (67) | 7,744.2 (68) | 7,688.9 (68) |
| TO OL: 0→+360→0 (cycle 1) → ±250 | 3×10⁶ | – | – | – | 12,253.1 (95) | 8,466.6 (94) | 7,706.4 (95) | 7,744.2 (94) | 7,688.9 (94) |

Summary per effect:

- Hi–Lo Miner D (R1; seed 2026, G = 120): exact stepping at H = 10⁴, n_sub 16/32/64: 1.011 / 1.032 / 1.031 (n = 50); jump_tol 0.060/0.025/0.010 against exact at H = 10⁴, n_sub 32: 1.010 / 1.015 / 1.032 vs. 1.032 (n = 54); matched cohort of the jumped families grows from 47 grains at H = 10⁴ to 79 at 3×10⁶; all matched medians 0.973–1.037, on both sides of unity.
- Lo–Hi Miner D (R2; seed 2026, G = 120): exact stepping at H = 10⁴, n_sub 16/32/64: 1.023 / 1.003 / 1.002 (n = 7); jump_tol 0.060/0.025/0.010 against exact at H = 10⁴, n_sub 32: 1.025 / 1.018 / 1.010 vs. 1.003 (n = 3); matched cohort of the jumped families grows from 5 grains at H = 10⁴ to 30 at 3×10⁶; all matched medians 0.926–1.092, on both sides of unity.
- FR OL N_OL/N_CA250 (R3; seed 2026, G = 120): exact stepping at H = 10⁴, n_sub 16/32/64: 1.034 / 1.016 / 1.016 (n = 68); jump_tol 0.060/0.025/0.010 against exact at H = 10⁴, n_sub 32: 1.041 / 1.030 / 1.024 vs. 1.015 (n = 59); matched cohort of the jumped families grows from 59 grains at H = 10⁴ to 89 at 3×10⁶; all matched medians 1.015–1.072, above unity in every setting and horizon.
- TO OL N_OL/N_CA250 (R4; seed 2026, G = 120): exact stepping at H = 10⁴, n_sub 16/32/64: 1.032 / 1.021 / 1.019 (n = 68); jump_tol 0.060/0.025/0.010 against exact at H = 10⁴, n_sub 32: 1.049 / 1.044 / 1.048 vs. 1.023 (n = 56); matched cohort of the jumped families grows from 56 grains at H = 10⁴ to 89 at 3×10⁶; all matched medians 1.019–1.059, above unity in every setting and horizon.

Convergence. Substep refinement with exact stepping: n_sub = 32 and 64 agree to within 0.033 on every matched grain of every effect at H = 10⁴, n_sub = 16 does not (up to 1.289). Jump refinement against exact stepping at n_sub = 32, H = 10⁴: the largest change of a matched grain is 0.235 (jump_tol 0.060), 0.135 (0.025) and 0.147 (0.010). At H ≥ 10⁵, where only jumped runs exist, single grains still move by up to 0.774 between jump_tol 0.025 and 0.010 and by up to 0.454 between n_sub = 32 and 64 at jump_tol 0.010, so per-grain values are not converged in the cycle jump at long horizons; the matched medians of one effect differ by at most 0.088 within any family and horizon. The full-cohort KM N50 (Section 4.5) is less converged than the per-grain ratios: the largest substep change is CA ±290 MPa, 629 / 970 / 1,072 cycles for n_sub = 16 / 32 / 64 (+10.5 % from 32 to 64); the largest jump bias at H = 10⁴ is TO OL: 0→+360→0 (cycle 1) → ±250, 7,744.2 cycles with jump_tol 0.010 against 6,520 with exact stepping (+18.8 %).

Above unity in every setting and horizon: FR OL N_OL/N_CA250, TO OL N_OL/N_CA250. On both sides of unity: Hi–Lo Miner D, Lo–Hi Miner D. The overload ratios exceed unity by a few per cent, which is of the same order as the setting-to-setting spread of the medians; they are reported, not claimed as a resolved effect. All values are grain-level energy-crossing effects of one aggregate (seed 2026, G = 120) under rules R1–R4; they are not specimen-level sequence or overload effects. Revision-4 Section 2.4, which compared exact and jumped runs at different horizons, is superseded by this section.

## 5. ASM Table 6.5 (304 SS): Source Check and Cross-Endpoint Diagnostics (Point 4)
Source check of the nine comparator rows, both CA anchors and the experimental failure criterion (`src/pc506_revision5_asm_source_rows.py` → `results/asm_table65_source_rows.csv`, `results/asm_table65_source_check_rev5.json`): the official chapter PDF (https://dl.asminternational.org/handbooks/monograph/chapter-pdf/563465/t69870123.pdf, DOI `10.31399/asm.tb.fdsm.t69870123`) was requested on 2026-12-06; the direct download returns HTTP 403, and in a browser the ASM Digital Library chapter page reads "You do not currently have access to this chapter. Sign in". The one public candidate for the original record that was checked, NASA TM-87325 (Manson & Halford 1986, NTRS 19860018208), does not contain these data: the text layer of the NTRS scan contains neither the tabulated values (9461, 15000, 4.25, 0.84) nor "304" or "stainless". **The rows, anchors and failure criterion are therefore still not verified against Table 6.5 or an original test record**; the CSV states this per row, and the CSV is written from the code's own values so that it cannot differ from what was simulated. The script compares every value automatically once the PDF values are supplied (`--pdf-values`).

**Endpoints.** The model quantity is the grain-level energy-threshold crossing of the SVE (KM 50th percentile = rank 24 of 48 grains); the experimental quantity is specimen failure (n2 = cycles to failure at level 2, N2,CA = CA cycles to failure). The normalized values (Tests 1–5) are (n2,pred / N2,CA,model) ÷ (n2,exp / N2,CA,exp), i.e. a normalized grain-threshold sequence ratio divided by a normalized specimen-failure sequence ratio. They are **cross-endpoint sequence diagnostics**: they ask whether the prior 4.25 % block shortens the model's own endpoint by a similar fraction as it shortens specimen failure, and they are not a prediction of the same endpoint; the raw ratios n2,pred/n2,exp compare different endpoints as well. Values: normalized 0.728–1.406 (Tests 1–5), raw 0.126–0.413 (all 9). Table, figure and comment use this label.

| Test | n2,exp (specimen failure) | N2,CA,exp (specimen failure) | raw ratio, cross-endpoint: grain t(24) / specimen n2,exp | **cross-endpoint sequence diagnostic** (n2/N2,CA)grain threshold ÷ (n2/N2,CA)specimen failure, exact t(24) (Tests 1–5) | same, exact midpoint | same, extrap. t(24) |
| --- | --- | --- | --- | --- | --- | --- |
| Test 1 | 9,461 | 15,000 | 0.256 | 1.294 | 1.281 | 1.319 |
| Test 2 | 7,812 | 15,000 | 0.278 | 1.406 | 1.397 | 1.354 |
| Test 3 | 14,440 | 15,000 | 0.144 | 0.728 | 0.728 | 0.709 |
| Test 4 | 9,645 | 15,000 | 0.185 | 0.934 | 0.952 | 0.941 |
| Test 5 | 7,120 | 15,000 | 0.198 | 1.001 | 1.052 | 1.069 |
| Test 6 | 5,481 | not tabulated | 0.126 | – (no CA reference) | – | – |
| Test 7 | 5,438 | not tabulated | 0.317 | – (no CA reference) | – | – |
| Test 8 | 1,899 | not tabulated | 0.413 | – (no CA reference) | – | – |
| Test 9 | 576 | not tabulated | 0.354 | – (no CA reference) | – | – |

Full-cohort quantiles (Revision-4, unchanged; script `src/pc506_revision4_asm304.py`):

Revision-3 compared three different quantiles: the CA 0.84 % "exact" baseline was `np.nanmedian` of the grains crossed when 52 % had crossed (re-run here: 2,143 cycles, rank 13 of 48), the two-step "exact" values were the 24th crossing, and the extrapolated values were `np.median` of 48 (midpoint of ranks 24 and 25). Revision-4 uses one definition everywhere: the Kaplan–Meier 50th percentile of all G = 48 grains, t(24) = 24th ordered crossing (censoring only at the horizon), and also reports t(25) and the midpoint. "Exact" steps cycle by cycle until 25 grains have crossed, so both ranks are observed events. G_c stays frozen at 7,254.9 J/m² (same 4.25 % calibration as Revision-3; at 4.25 % exact t(24) = 95 vs. extrapolated 94.6).

Corrected CA 0.84 % baseline: exact t(24) = **2,964** (t(25) = 3,049, midpoint 3,006.5), 80-cycle extrapolation t(24) = 2,964.5 (+0.02%); ratio to N2,exp = 15,000: 0.198. The 60-cycle block-2 extrapolation deviates from exact stepping by -3.70% to +6.79% on t(24) (-0.90% to +2.81% on the midpoint) across all 9 tests. Raw exact cross-endpoint ratios n2,pred/n2,exp: 0.126–0.413. CA-baseline-normalized cross-endpoint sequence diagnostics (Tests 1–5 only, same quantile and method in numerator and denominator; Revision-5 label): 0.728–1.406. Tests 6–9 have no tabulated CA life at their Δε2 and are reported raw only.

| Case | n1 (4.25 %) | Δε2 [%] | grains crossed in block 1 | exact t(24) = KM N50 | exact t(25) | exact midpoint | extrap. horizon | extrap. t(24) | extrap. midpoint | extrap. error t(24) / midpoint |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| CA 4.25 % anchor (N = 100 exp.) | – | 4.25 | – | 95 | 96 | 95.5 | 40 | 94.6 | 95.5 | – |
| CA 0.84 % baseline (N = 15,000 exp.) | – | 0.84 | – | 2,964 | 3,049 | 3,006.5 | 80 | 2,964.5 | 3,003.2 | +0.02% / -0.11% |
| Test 1 | 10 | 0.84 | 0 | 2,420 | 2,439 | 2,429.5 | 60 | 2,465.4 | 2,497.8 | +1.88% / +2.81% |
| Test 2 | 22 | 0.84 | 0 | 2,170 | 2,205 | 2,187.5 | 60 | 2,089.8 | 2,180 | -3.70% / -0.34% |
| Test 3 | 25 | 0.84 | 0 | 2,076 | 2,140 | 2,108 | 60 | 2,024.1 | 2,097.7 | -2.50% / -0.49% |
| Test 4 | 35 | 0.84 | 0 | 1,780 | 1,899 | 1,839.5 | 60 | 1,792.9 | 1,823 | +0.72% / -0.90% |
| Test 5 | 46 | 0.84 | 2 | 1,408 | 1,595 | 1,501.5 | 60 | 1,503.6 | 1,517.3 | +6.79% / +1.05% |
| Test 6 | 70 | 0.87 | 9 | 691 | 727 | 709 | 60 | 720.9 | 726.8 | +4.33% / +2.51% |
| Test 7 | 10 | 0.99 | 0 | 1,726 | 1,861 | 1,793.5 | 60 | 1,740.1 | 1,789.9 | +0.82% / -0.20% |
| Test 8 | 35 | 1.17 | 0 | 784 | 839 | 811.5 | 60 | 795.6 | 828.8 | +1.48% / +2.13% |
| Test 9 | 70 | 1.40 | 9 | 204 | 220 | 212 | 60 | 203.2 | 211.3 | -0.39% / -0.33% |

The Revision-3 reconciliation tables of Revision-4 are in the report at commit `a308e4d`.

## 6. Revision-4 Results Carried Over (unchanged)

### 6.1 Applied overload histories
Revision-3 labelled `run_single_cycle(360.0, 0.0)` as a tensile-only excursion 0 → +360 → 0. That call applies σ = 180 + 180 sin(2πt), i.e. 180 → 360 → 180 → 0 → 180 MPa: an R = 0 sine that starts and ends at the mean. It is kept only as a labelled reference ("Rev-3 run"). Revision-4 adds a true tensile-only excursion σ = 180 (1 − cos 2πt), 0 → +360 → 0 MPa, R = 0, no compressive sample, on the same midpoint grid (t = (k + 0.5)/n s, dt = 1/n s, period 1 s, γ̇0 in 1/s). The fully reversed overload is σ = 360 sin(2πt), tension first, sinusoidal (Revision-3 called it triangular). Cycle 2 onward is σ = 250 sin(2πt) in every schedule. Every applied substep stress of cycles 1 and 2 (n = 32 and 64) is recorded from the solver call itself in `results/overload_waveforms_rev4.csv`; labels and code calls are in `results/loading_schedules_rev4.json`.

| Schedule | cycle 1, t in s (period 1 s) | n_sub | first / last sample [MPa] | min / max sample [MPa] | t of max sample [s] | samples < 0 |
| --- | --- | --- | --- | --- | --- | --- |
| FR OL: ±360 (cycle 1) → ±250 | σ = 360 sin(2πt) | 32 | 35.29 / -35.29 | -358.27 / 358.27 | 0.2344 | 16 |
| TO OL: 0→+360→0 (cycle 1) → ±250 | σ = 180 (1 − cos 2πt) | 32 | 0.87 / 0.87 | 0.87 / 359.13 | 0.4844 | 0 |
| Rev-3 run: 180±180 (cycle 1) → ±250 | σ = 180 + 180 sin(2πt) | 32 | 197.64 / 162.36 | 0.87 / 359.13 | 0.2344 | 0 |
| FR OL: ±360 (cycle 1) → ±250 | σ = 360 sin(2πt) | 64 | 17.66 / -17.66 | -359.57 / 359.57 | 0.2422 | 32 |
| TO OL: 0→+360→0 (cycle 1) → ±250 | σ = 180 (1 − cos 2πt) | 64 | 0.22 / 0.22 | 0.22 / 359.78 | 0.4922 | 0 |
| Rev-3 run: 180±180 (cycle 1) → ±250 | σ = 180 + 180 sin(2πt) | 64 | 188.83 / 171.17 | 0.22 / 359.78 | 0.2422 | 0 |

### 6.2 Full-cohort medians by setting (Revision-4 horizons)
Exact runs censored at 20,000 cycles, jumped runs at 3×10⁶ (different horizons; Section 4 compares on common horizons).

| Schedule (KM N50, crossed/120 at the horizon) | exact, `n_sub=32`, horizon 20,000 | `sub32_tol010`, horizon 3×10⁶ | `sub64_tol010`, horizon 3×10⁶ |
| --- | --- | --- | --- |
| CA ±290 MPa | 970 (96/120) | 1,006.4 (115/120) | 1,110.3 (115/120) |
| CA ±250 MPa | 6,387 (77/120) | 7,476.4 (91/120) | 7,515.9 (89/120) |
| Hi–Lo `290×302 → 250` | 4,867 (82/120) | 5,218.1 (111/120) | 5,404.6 (111/120) |
| Lo–Hi `250×6729 → 290` | 6,387 (94/120) | 6,832.8 (115/120) | 6,842.9 (115/120) |
| FR OL: ±360 (cycle 1) → ±250 | 6,542 (77/120) | 7,657.5 (96/120) | 7,682.3 (96/120) |
| TO OL: 0→+360→0 (cycle 1) → ±250 | 6,520 (77/120) | 7,744.2 (94/120) | 7,688.9 (94/120) |
| Rev-3 run: 180±180 (cycle 1) → ±250 | 6,520 (77/120) | 7,702.8 (94/120) | 7,722.6 (94/120) |
| N50 ratio FR OL / CA 250 | 1.024 | 1.024 | 1.022 |
| N50 ratio TO OL / CA 250 | 1.021 | 1.036 | 1.023 |
| N50 ratio Rev-3 run / CA 250 | 1.021 | 1.030 | 1.027 |

### 6.3 Reconciliation with the archived Revision-3 output
The two Revision-3 report cells were transcription errors: `sub64_tol010` Hi–Lo N50 is 5,447.2 and Lo–Hi N50 is 6,840 in the archived `results/rev3_exact_and_joint_refinement.json` (report text: 5,392 and 6,866). All Revision-4 tables are generated from the JSON files by `src/pc506_revision4_build_docs.py`. Re-running every archived quantity on this machine reproduces 6 of 6 exact no-jump values identically; the jumped values that depend on the 250 MPa block differ from the archived run (different machine) by up to +2.38% (sub32_tol010 Rev-3 'TensileOnly' (= R0 mean-phase) N50), consistent with the platform dependence of the cycle jump disclosed in Revision-2. The Revision-4 tables use the re-run values of this machine throughout; the archived values are listed for reconciliation only.

| Quantity | Rev-3 report text | archived Rev-3 JSON | Rev-4 re-run (this machine) | re-run vs. archived |
| --- | --- | --- | --- | --- |
| exact CA_290 N50 | 970 | 970 | 970 | 0 (identical) |
| exact CA_250 N50 | 6,387 | 6,387 | 6,387 | 0 (identical) |
| exact HiLo N50 | 4,867 | 4,867 | 4,867 | 0 (identical) |
| exact LoHi N50 | 6,387 | 6,387 | 6,387 | 0 (identical) |
| exact FR OL N50 | 6,542 | 6,542 | 6,542 | 0 (identical) |
| exact Rev-3 'TensileOnly' (= R0 mean-phase) N50 | 6,520 | 6,520 | 6,520 | 0 (identical) |
| sub64_tol010 CA_290 N50 | 1,110 | 1,110.3 | 1,110.3 | +0.000% |
| sub64_tol010 CA_250 N50 | 7,496 | 7,496.2 | 7,515.9 | +0.263% |
| sub64_tol010 HiLo N50 | 5,392 **(transcription error)** | 5,447.2 | 5,404.6 | -0.781% |
| sub64_tol010 LoHi N50 | 6,866 **(transcription error)** | 6,840 | 6,842.9 | +0.042% |
| sub64_tol010 HiLo D_unc median | 1.019 | 1.019 | 1.004 | -1.521% |
| sub64_tol010 LoHi D_unc median | 1.011 | 1.011 | 1.001 | -0.973% |
| sub64_tol010 FR OL N50 | 7,692 | 7,692.5 | 7,682.3 | -0.134% |
| sub64_tol010 Rev-3 'TensileOnly' (= R0 mean-phase) N50 | 7,558 | 7,558.4 | 7,722.6 | +2.173% |
| sub32_tol010 CA_250 N50 | 7,444 | 7,443.6 | 7,476.4 | +0.440% |
| sub32_tol010 Rev-3 'TensileOnly' (= R0 mean-phase) N50 | 7,524 | 7,523.9 | 7,702.8 | +2.377% |

## 7. Model Specification

Sections 7.1–7.3 and the references are carried over from the initial submission (commit `36e26e9`) so that the report stays self-contained. The only change is the Revision-2 wording of the initiation criterion in Section 7.2 (grain-level threshold crossing $N_{g,\text{th}}$, no specimen-level $50\,\mu\text{m}$ claim). The v2 results tables of the initial submission are superseded by Sections 2–6.

### 7.1 Target Alloy, Microstructure, and Environment Specification

Solution-annealed **AISI 316L (EN 1.4404)** austenitic stainless steel was selected as a single-phase FCC benchmark alloy (12 $\{111\}\langle 110\rangle$ slip systems, Burgers vector $b = 2.5 \times 10^{-10}\text{ m}$) with extensive persistent slip band (PSB) and variable-amplitude fatigue documentation:

| Specification | Value | Source / Basis |
| :--- | :--- | :--- |
| **Alloy & Crystal Structure** | Solution-annealed AISI 316L (EN 1.4404), single-phase FCC | [Zhu Group, IJP 2021](https://www.zhugroup.gatech.edu/paper/IJP21.pdf) |
| **Cubic Elastic Constants (RT)** | $C_{11} = 207\text{ GPa}$, $C_{12} = 133\text{ GPa}$, $C_{44} = 117\text{ GPa}$ | Ledbetter benchmark cited in [HAL 2024](https://hal.science/hal-04542726v1/file/main.pdf) |
| **Derived VRH Polycrystal Moduli** | $E_{\text{VRH}} = 191.7\text{ GPa}$, $G_{\text{VRH}} = 73.9\text{ GPa}$, $\nu_{\text{VRH}} = 0.297$ | Computed directly from $C_{11}, C_{12}, C_{44}$ |
| **Microstructure SVE Ensemble** | $G = 120$ grains, Haar-uniform random 3D texture, lognormal grain diameter $\bar{d} = 45\,\mu\text{m}$ ($\sigma_{\ln d} = 0.35$) | Equiaxed wrought 316L surface-grain ensemble ([Authorea 2024](https://www.authorea.com/doi/10.22541/au.172726019.91297434)) |
| **Environment & Initiation Threshold** | Laboratory air, $20\text{–}25\,^\circ\text{C}$; small-crack threshold $a_{\text{th}} = 50\,\mu\text{m}$ | Operational short-crack threshold in [Metals 2023](https://www.mdpi.com/2075-4701/13/3/487) |

### 7.2 Mathematical Formulation

#### 1. Anisotropic Elastic & Berveiller–Zaoui Intergranular Localization

Each grain $g \in \{1,\dots,G\}$ has a 3D crystal-to-sample rotation $\mathbf{R}_g \in SO(3)$, 12 rotated slip-system Schmid tensors $\mathbf{P}_g^\alpha = \frac{1}{2}(\mathbf{s}_g^\alpha \otimes \mathbf{n}_g^\alpha + \mathbf{n}_g^\alpha \otimes \mathbf{s}_g^\alpha)$, and normal projection tensors $\mathbf{N}_g^\alpha = \mathbf{n}_g^\alpha \otimes \mathbf{n}_g^\alpha$. Under uniaxial macroscopic stress $\bar{\sigma}(t)$, local grain stress combines Eshelby–Kröner anisotropic elastic localization $A_{\text{el},g}$ with Berveiller–Zaoui Type-II intergranular residual stress:

$$\boldsymbol{\sigma}_g(t) = A_{\text{el},g}\, k_{\text{micro},g}\, \bar{\sigma}(t)\, (\mathbf{e}_1 \otimes \mathbf{e}_1) - H_{\text{BZ}}\left(\boldsymbol{\varepsilon}_g^p(t) - \bar{\boldsymbol{\varepsilon}}^p(t)\right)$$

where $\bar{\boldsymbol{\varepsilon}}^p = \frac{1}{G}\sum_{g=1}^G \boldsymbol{\varepsilon}_g^p$. Resolved shear stress is $\tau_g^\alpha = \boldsymbol{\sigma}_g : \mathbf{P}_g^\alpha$ and slip-plane normal stress is $\sigma_{n,g}^\alpha = \boldsymbol{\sigma}_g : \mathbf{N}_g^\alpha$.

#### 2. Substructure-Sensitive Crystal Plasticity with Stress-Dependent Cross-Slip

Plastic slip rate on slip system $\alpha$ follows a rate-dependent viscoplastic power law driven by effective shear stress $\tau_{\text{eff}}^\alpha = \tau^\alpha - \chi^\alpha$:

$$\dot{\gamma}^\alpha = \dot{\gamma}_0 \left|\frac{\tau^\alpha - \chi^\alpha}{\tau_c^\alpha}\right|^m \operatorname{sgn}(\tau^\alpha - \chi^\alpha)$$

The slip resistance $\tau_c^\alpha$ couples lattice friction, Hall–Petch grain-size strengthening, Taylor forest hardening, dislocation substructure wall spacing $d_{\text{struct}}^\alpha$, and persistent slip band (PSB) channel softening $\phi_{\text{PSB}}^\alpha \in [0, 1]$:

$$\tau_c^\alpha = \tau_0 + \frac{k_{\text{HP}}}{\sqrt{d_g}} + \alpha_T \mu b \sqrt{\sum_\beta \rho^\beta} + \frac{0.25\,\mu b}{d_{\text{struct}}^\alpha} - \Delta\tau_{\text{PSB}}\,\phi_{\text{PSB}}^\alpha$$

Four coupled state variables carry load-sequence memory across arbitrary spectra:

1. **Dislocation density $\rho^\alpha$ with Essmann–Mughrabi stress-dependent cross-slip annihilation $y_c(\tau^\alpha)$** ([Pauš et al. / Essmann–Mughrabi](https://www.researchgate.net/publication/270973647_A_dislocation_dynamics_analysis_of_the_critical_cross-slip_annihilation_distance_and_the_cyclic_saturation_stress_in_fcc_single_crystals_at_different_temperatures)):
   $$\dot{\rho}^\alpha = \left(\frac{1}{b\,l_{\text{mfp}}^\alpha} - \frac{2\,y_c(\tau^\alpha)\,S_{\text{sweep}}^\alpha\,\rho^\alpha}{b}\right)|\dot{\gamma}^\alpha|, \qquad \frac{1}{l_{\text{mfp}}^\alpha} = \frac{1}{d_g} + \frac{1}{d_{\text{struct}}^\alpha} + \frac{\sqrt{\sum_\beta \rho^\beta}}{K_f}$$
   $$y_c(\tau^\alpha) = \min\!\left[y_{c,0}\left(1 + \beta_{\text{cs}}\left(\frac{\langle |\tau^\alpha| - \tau_{\text{cs}} \rangle}{\tau_{\text{cs,scale}}}\right)^2\right),\; y_{c,\max}\right]$$
   where $S_{\text{sweep}}^\alpha = 1 + c_{\text{sweep}}\,\phi_{\text{PSB}}^\alpha (y_c(\tau^\alpha)/y_{c,0} - 1)$ captures cross-slip dipole sweep-out when stress steps upward in Lo–Hi sequences.
2. **Dislocation substructure spacing $d_{\text{struct}}^\alpha$** (asymmetric Holt/Mughrabi similitude refinement vs. slow recovery):
   $$\dot{d}_{\text{struct}}^\alpha = c_d \left(d_{\text{eq}}(\tau^\alpha) - d_{\text{struct}}^\alpha\right)|\dot{\gamma}^\alpha|, \qquad d_{\text{eq}}(\tau^\alpha) = \operatorname{clip}\!\left(\frac{K_{\text{sim}}\mu b}{|\tau^\alpha|},\; d_{\min},\; d_{\max}\right)$$
   with $c_d = c_{\text{refine}}$ when $d_{\text{eq}} < d_{\text{struct}}^\alpha$ and $c_d = c_{\text{recover}} \ll c_{\text{refine}}$ otherwise.
3. **PSB localization maturity $\phi_{\text{PSB}}^\alpha \in [0, 1]$** (strong memory across Hi–Lo transitions):
   $$\dot{\phi}_{\text{PSB}}^\alpha = \begin{cases} c_{\text{grow}}(1 - \phi_{\text{PSB}}^\alpha)|\dot{\gamma}^\alpha|, & |\tau^\alpha| > \tau_{\text{psb,nuc}} \\ -c_{\text{heal}}\,\phi_{\text{PSB}}^\alpha|\dot{\gamma}^\alpha|, & |\tau^\alpha| \le \tau_{\text{psb,nuc}} \end{cases}$$
4. **Nonlinear kinematic back-stress $\chi^\alpha$** (Armstrong–Frederick wall polarization):
   $$\dot{\chi}^\alpha = c_\chi \sqrt{\frac{d_{\text{struct},0}}{d_{\text{struct}}^\alpha}}\,\dot{\gamma}^\alpha - d_\chi \chi^\alpha |\dot{\gamma}^\alpha|$$

#### 3. Path-Integrated Stored-Energy Initiation Criterion (No Rainflow Counting)

Without cycle counting or spectrum refitting, stored dislocation energy per unit slip-band area $G^\alpha(t)$ $[\text{J/m}^2]$ is integrated along the raw loading path:

$$\dot{G}^\alpha = \xi\, p_{\text{irr}}(\phi_{\text{PSB}}^\alpha)\, \left(1 + k_n \frac{\langle \sigma_n^\alpha \rangle}{\sigma_{y,\text{ref}}}\right) |\tau^\alpha \dot{\gamma}^\alpha| \sqrt{d_g\, a_{\text{th}}}$$

where $p_{\text{irr}}(\phi_{\text{PSB}}^\alpha) = p_{\text{irr,min}} + (p_{\text{irr,max}} - p_{\text{irr,min}})\phi_{\text{PSB}}^\alpha$. Grain $g$ records a stored-energy threshold crossing at the first cycle $N_{g,\text{th}}$ satisfying $\max_\alpha G_g^\alpha(t) \ge G_c$. The Kaplan–Meier distribution of $N_{g,\text{th}}$ across the $G$-grain SVE (with right-censoring at the horizon) is what this submission reports. *Revision-2:* $a_{\text{th}} = 50\,\mu\text{m}$ enters only as a length scale in $\dot{G}^\alpha$; $G_c$ has not been calibrated against a measured $50\,\mu\text{m}$ crack, so $N_{g,\text{th}}$ is not a specimen-level initiation life (Section 1, item 3).

### 7.3 Frozen Material Parameters (Constant-Amplitude Calibration, Stress-Controlled `src/pc506_316l_model.py`)

| Parameter | Symbol | Value | Physical Role |
| :--- | :--- | :--- | :--- |
| Burgers vector / VRH shear modulus | $b,\; \mu$ | $2.5\times 10^{-10}\text{ m}$, $73.9\text{ GPa}$ | FCC 316L lattice & elasticity |
| Lattice friction / Hall–Petch / Taylor | $\tau_0,\; k_{\text{HP}},\; \alpha_T$ | $52\text{ MPa}$, $0.20\text{ MPa}\sqrt{\text{m}}$, $0.30$ | Baseline CRSS & forest hardening |
| Cross-slip annihilation law | $y_{c,0},\; y_{c,\max},\; \tau_{\text{cs}},\; \beta_{\text{cs}}$ | $26\text{ nm}$, $70\text{ nm}$, $105\text{ MPa}$, $0.20$ | Stress-activated screw-dipole annihilation |
| Substructure spacing | $d_0,\; d_{\min},\; d_{\max},\; c_{\text{refine}}/c_{\text{recover}}$ | $1.5,\; 0.25,\; 2.0\,\mu\text{m}$, $8.0 / 0.30$ | Asymmetric refinement vs. recovery |
| PSB localization | $\tau_{\text{psb,nuc}},\; \Delta\tau_{\text{PSB}},\; c_{\text{grow}}/c_{\text{heal}}$ | $106\text{ MPa}$, $20\text{ MPa}$, $16.0 / 0.015$ | PSB barrier drop & Hi–Lo memory |
| Kinematic / intergranular stress | $c_\chi,\; d_\chi,\; H_{\text{BZ}}$ | $2600\text{ MPa}$, $70$, $22000\text{ MPa}$ | Bauschinger & Type-II residual stress |
| Initiation criterion | $\xi,\; p_{\text{irr}},\; k_n,\; G_c$ | $0.05$, $0.03\text{–}0.24$, $0.65$, $260\text{ J/m}^2$ | Path-integrated stored energy at $a_{\text{th}} = 50\,\mu\text{m}$ |

## 8. Limitations and Open Prerequisites

1. **Mean-field vs. full-field spatial localization:** Berveiller–Zaoui captures grain-level Type-II residual stress but omits local grain-boundary triple-junction stress concentrations and slip-transfer barriers. Extending the same constitutive law to a 2D/3D FFT spectral crystal plasticity solver is the direct next step.
2. **Specimen-level endpoint:** Endpoint calibration of $G_c$ against held-out same-heat $50\,\mu\text{m}$ surface-replica measurements and a spatially dependent gauge-grain sampling model are open prerequisites for any specimen-level PC-506 prediction (Revision-2).
3. **Environment coupling:** The current parameters represent room-temperature laboratory air; extending to corrosive/LWR water or hydrogen environments requires coupling $p_{\text{irr}}$ and $G_c$ to environmental slip-irreversibility mechanisms.
4. **316L CA calibration (Revision-5):** the v3 316L parameters over-predict the CA stress amplitudes also with the physical time basis (Section 2.1); a documented CA re-calibration with recorded targets, followed by a new held-out OPARA-830 comparison, is open.

## 9. Reproduction

```bash
pip install -r requirements.txt
python src/pc506_revision5_time_basis.py            # Point 1 -> results/rev5_time_basis_opara830.json, results/v3_reversal_stresses_rev5.csv
#   optional: --zips <folder with OPARA-830 constant_amplitude.zip> rebuilds data/opara830_ca_reversals_c1-250.csv
python src/pc506_revision5_calibration_audit.py     # Point 2 -> results/calibration_audit_rev5.json (reads git history if present)
python src/pc506_revision5_refinement_horizons.py   # Point 3 -> results/rev5_refinement_horizons.json, results/per_grain_events_rev5.csv
python src/pc506_revision5_asm_source_rows.py       # Point 4 -> results/asm_table65_source_rows.csv, results/asm_table65_source_check_rev5.json
python src/pc506_revision5_figures.py               # both figures
python src/pc506_revision5_build_docs.py --check    # every table in report and README matches the JSON files
```

Revision-5 outputs were produced on one machine (Python 3.12.10, NumPy 2.5.3, Windows; recorded in each JSON). Run times: 1 min (time basis), 20 min (refinement, 48 runs, 7 processes; `PC506_PROCS` changes that). The Revision-4 scripts and outputs from which the carried tables of Sections 5 and 6 are generated are kept unchanged (`src/pc506_revision4_*`, `results/*rev4*`), as are earlier revisions' files.

## References

1. Physics Commons Problem PC-506, OpenRSI-Physics: [https://openrsi.foundation/openrsi-physics/#commons/p/PC-506](https://openrsi.foundation/openrsi-physics/#commons/p/PC-506)
2. *Prediction of Fatigue Crack Initiation under Variable Amplitude Loading: Literature Review*, *Metals* 13(3), 487 (2023): [https://www.mdpi.com/2075-4701/13/3/487](https://www.mdpi.com/2075-4701/13/3/487)
3. S. Dindarlou & G. M. Castelluccio, *Assessment of fatigue crack initiation after overloads with substructure-sensitive crystal plasticity*, *International Journal of Fatigue* 198, 108937 (2025), DOI `10.1016/j.ijfatigue.2025.108937`: [https://research.utwente.nl/en/publications/assessment-of-fatigue-crack-initiation-after-overloads-with-subst/](https://research.utwente.nl/en/publications/assessment-of-fatigue-crack-initiation-after-overloads-with-subst/)
4. *Tensile and micro-compression behaviour of AISI 316L austenitic stainless steel single crystals at 20°C and 300°C*, HAL (2024): [https://hal.science/hal-04542726v1/file/main.pdf](https://hal.science/hal-04542726v1/file/main.pdf)
5. *Micromechanical crystal plasticity back stress evolution within FCC dislocation substructure*, *International Journal of Plasticity* (2021): [https://www.zhugroup.gatech.edu/paper/IJP21.pdf](https://www.zhugroup.gatech.edu/paper/IJP21.pdf)
6. J. Polák & J. Man, *Initiation of Stage I Fatigue Cracks – Experiments and Models*, *Procedia Engineering* 101, 386–394 (2015): [https://www.researchgate.net/publication/274013142_Initiation_of_Stage_I_Fatigue_Cracks_-_Experiments_and_Models](https://www.researchgate.net/publication/274013142_Initiation_of_Stage_I_Fatigue_Cracks_-_Experiments_and_Models)
7. *High cycle fatigue behavior of 316L stainless steel* (two-step Hi–Lo / Lo–Hi and periodic overload sequence effects): [https://www.researchgate.net/publication/248525206_High_cycle_fatigue_behavior_of_316L_stainless_steel](https://www.researchgate.net/publication/248525206_High_cycle_fatigue_behavior_of_316L_stainless_steel)
8. *Fatigue properties of 316 stainless steel and its failure due to internal cracks in low-cycle and extremely low-cycle fatigue regimes* (repeated two-step Miner sum $D \approx 0.9$): [https://www.researchgate.net/publication/248525456_Fatigue_properties_of_316_stainless_steel_and_its_failure_due_to_internal_cracks_in_low-cycle_and_extremely_low-cycle_fatigue_regimes](https://www.researchgate.net/publication/248525456_Fatigue_properties_of_316_stainless_steel_and_its_failure_due_to_internal_cracks_in_low-cycle_and_extremely_low-cycle_fatigue_regimes)
9. *A dislocation dynamics analysis of the critical cross-slip annihilation distance and the cyclic saturation stress in fcc single crystals at different temperatures* (Essmann–Mughrabi cross-slip annihilation): [https://www.researchgate.net/publication/270973647_A_dislocation_dynamics_analysis_of_the_critical_cross-slip_annihilation_distance_and_the_cyclic_saturation_stress_in_fcc_single_crystals_at_different_temperatures](https://www.researchgate.net/publication/270973647_A_dislocation_dynamics_analysis_of_the_critical_cross-slip_annihilation_distance_and_the_cyclic_saturation_stress_in_fcc_single_crystals_at_different_temperatures)
10. R. Szlosarek, V. H. Pawar, S. Henkel, P. Nitzsche, M. Kröger, H. Biermann, *Variable strain amplitude loading of steel 316L – experimental results and analytical modelling*, *Philosophical Magazine* 106(7), 617–633 (online 2025), DOI `10.1080/14786435.2025.2533966`
11. *Cumulative Fatigue Damage*, in *Fatigue and Durability of Structural Materials*, ASM International (2006), pp. 123–156, DOI `10.31399/asm.tb.fdsm.t69870123` (Table 6.5, annealed 304 SS)
- R. Szlosarek, S. Henkel, P. Nitzsche, *Variable total strain amplitude loading of 316L* (OPARA-830 dataset, TU Bergakademie Freiberg, 2025), DOI `10.25532/OPARA-830`: https://doi.org/10.25532/OPARA-830
