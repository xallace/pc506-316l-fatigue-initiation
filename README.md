# PC-506: 3D FCC crystal plasticity audit for variable-amplitude loading of AISI 316L

Companion repository for the Physics Commons solution issue [OpenRSI-Foundation/physics-commons#181](https://github.com/OpenRSI-Foundation/physics-commons/issues/181) (problem PC-506, partial progress). Technical report: `PC-506_submission_report.md`.

All life distributions are simulated grain-level energy-threshold crossings N_g,th, not specimen-level crack-initiation lives. The v2 Miner-band claims are retracted.

## Revision-5 at a glance

| Point | Change | Files |
| --- | --- | --- |
| 1 | Physical time basis dt = \|Δε\|/ε̇ with the reported test rate ε̇ = 4·10⁻³ 1/s for the CA checks and both OPARA-830 transitions; old convention reproduced exactly; flagged `trans_tension` cycles 1–100 used as published and reported with and without | `src/pc506_revision5_time_basis.py`, `results/rev5_time_basis_opara830.json`, `results/v3_reversal_stresses_rev5.csv`, `data/opara830_ca_reversals_c1-250.csv` |
| 2 | Closed CA calibration audit of v2 316L, v3 316L and v3 304 SS: targets with source, procedure, freeze commit from git history, full parameter lists, 316L → 304 changes | `src/pc506_revision5_calibration_audit.py`, `results/calibration_audit_rev5.json` |
| 3 | Substep (n_sub 16/32/64) and jump (tol 0.060/0.025/0.010, exact) refinement separately on common horizons 10⁴–3×10⁶; matched cohorts, censoring bounds, seed and eligibility rule with every effect | `src/pc506_revision5_refinement_horizons.py`, `results/rev5_refinement_horizons.json`, `results/per_grain_events_rev5.csv` |
| 4 | ASM Table 6.5: 9 rows, both CA anchors and the failure criterion compared with the official chapter PDF (p. 150, values read off by the submitter); normalized 304 ratios labelled as cross-endpoint sequence diagnostics | `src/pc506_revision5_asm_source_rows.py`, `data/asm_table65_pdf_values.json`, `results/asm_table65_source_rows.csv`, `results/asm_table65_source_check_rev5.json` |

### OPARA-830, corresponding strain reversals, physical vs. Revision-4 time basis

| Test | Window | σa bias / RMSE, physical dt [MPa] | σm bias / RMSE, physical dt [MPa] | σa bias / RMSE, cycle-fraction dt (Rev-4) [MPa] | σm bias / RMSE, cycle-fraction dt [MPa] |
| --- | --- | --- | --- | --- | --- |
| `trans_comp` | Block 1, cycles 1–1000 | +58.6 / 61.15 | -2.5 / 9.73 | +74.3 / 78.17 | -2.5 / 9.73 |
| `trans_comp` | Block 1, cycles 101–1000 | +62.9 / 64.13 | -1.0 / 8.77 | +80.4 / 82.15 | -1.0 / 8.78 |
| `trans_comp` | Block 2, cycles 1001–2000 | +37.0 / 40.15 | -6.5 / 20.72 | +53.1 / 57.28 | -5.8 / 20.29 |
| `trans_comp` | relaxation 1001–1400 | +20.5 / 21.57 | -23.4 / 32.17 | +29.1 / 30.65 | -22.3 / 31.40 |
| `trans_tension` | Block 1, cycles 1–1000 | +55.0 / 57.68 | -2.8 / 8.70 | +70.7 / 74.76 | -2.9 / 8.69 |
| `trans_tension` | Block 1, cycles 101–1000 | +59.2 / 60.54 | -1.8 / 8.15 | +76.7 / 78.61 | -1.8 / 8.14 |
| `trans_tension` | Block 2, cycles 1001–2000 | +35.5 / 38.64 | +11.3 / 21.25 | +51.5 / 55.77 | +10.6 / 20.90 |
| `trans_tension` | relaxation 1001–1400 | +18.9 / 20.02 | +22.1 / 33.23 | +27.6 / 29.02 | +21.0 / 32.73 |

### Calibration audit

| Variant | CA targets and source | fitting procedure | frozen in (commit, time) and what that commit already contains | CA residual after freezing |
| --- | --- | --- | --- | --- |
| v2, stress-controlled 316L (`src/pc506_316l_model.py`, G = 120, seed 2026) | no numeric CA targets recorded; Revision-1/2 records: "CA R = −1 response", "elastic/yield properties and CA S-N order of magnitude (225–290 MPa)"; elastic constants C11/C12/C44 = 207/133/117 GPa (Ledbetter, via HAL 2024) | manual, no optimizer, no recorded iterations; τ0, K_f, β_cs, τ_cs, G_c named as calibrated | `36e26e9`, 2026-12-04T04:13:35+01:00; the same commit already contains `results/pc506_316l_v2_results.json`; file unchanged since (one committed version) (git history): yes | none reported (no target to compare with) |
| v3, strain-controlled 316L (`szlosarek_316l_params()`, G = 64, seed 2026) | Szlosarek et al. 2025: E = 195 GPa and Rp0.2 = 390 MPa (p. 622); R–O Eqs. (8)–(9) at d = 0.5 (p. 622): σa = 262.8/343.3/405.3/480.0 MPa at ε_a = 0.3/0.5/0.7/1.0 %; G_c: recorded target "~1,000–17,000 cycles across 1.0 %–0.3 %", which does not match the paper's Table 3 (1,334–65,535 cycles); no per-amplitude life target recorded | manual, no optimizer; τ0 = 46 MPa, K_f, two-component Armstrong–Frederick back stress, H_bz, G_c tuned by hand (Revision-2 record) | `9aca944`, 2026-12-04T15:25:47+01:00; the same commit already contains `results/pc506_v3_blind_validation.json`; parameter values identical in all 2 committed versions of the file (git history): yes; stored-energy slip-rate factor changed afterwards in `04299e2` (crossing cycles only, not stresses) | physical dt: Rp0.2 336.6 vs. 390 MPa; σa RMSE 58.7 MPa (bias +51.5) vs. R–O, 57.4 MPa vs. OPARA-830 CA (Section 2.1) |
| v3, strain-controlled 304 SS (`run_asm_table65_benchmark()`, G = 48, seed 2026) | ASM Ch. 6, Table 6.5 (p. 150) anchors: Δε = 4.25 % → N = 100 cycles to failure (fit target) and Δε = 0.84 % → N = 15,000 (check only); checked against the chapter PDF, identical (Section 5) | all v3 316L values kept except τ0 (46 → 52 MPa, set by hand, no source recorded) and G_c: one-point scaling of the start value 1,850 J/m² by 100/N50,model(4.25 %) at run time → 7254.902 J/m² | `9aca944`, 2026-12-04T15:25:47+01:00; the same commit already contains `results/pc506_v3_blind_validation.json`; parameter values identical in all 2 committed versions of the file (git history): yes | KM t(24) at 4.25 %: 95 vs. 100; at 0.84 %: 2,964 vs. 15,000 (cross-endpoint, Section 5) |

### Jump refinement against exact stepping (n_sub = 32, H = 10⁴)

| Effect (rule; aggregate) | matched grains | exact n32 median [IQR] | n32 tol 0.060 median [IQR] | n32 tol 0.025 median [IQR] | n32 tol 0.010 median [IQR] | max \|Δ\| vs. exact n32 (n32 tol 0.060 / n32 tol 0.025 / n32 tol 0.010) | post-switch crossers (uncensored) exact n32 / n32 tol 0.060 / n32 tol 0.025 / n32 tol 0.010 | median bounds, all post-switch crossers exact n32 / n32 tol 0.060 / n32 tol 0.025 / n32 tol 0.010 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Hi–Lo Miner D (R1; seed 2026, G = 120) | 54 | 1.032 [1.011–1.051] | 1.010 [0.985–1.029] | 1.015 [0.979–1.037] | 1.032 [1.002–1.056] | 0.176 / 0.135 / 0.031 | 65 (61) / 60 (54) / 60 (58) / 62 (59) | [1.027, 1.030] / [1.006, 1.007] / [1.004, 1.009] / [1.025, 1.032] |
| Lo–Hi Miner D (R2; seed 2026, G = 120) | 3 | 1.003 [1.003–1.004] | 1.025 [0.984–1.037] | 1.018 [1.009–1.030] | 1.010 [1.007–1.012] | 0.060 / 0.038 / 0.011 | 21 (8) / 22 (8) / 24 (12) / 22 (10) | [0.931, 1.145] / [0.776, 1.063] / [0.993, 1.068] / [0.943, 1.129] |
| FR OL N_OL/N_CA250 (R3; seed 2026, G = 120) | 59 | 1.015 [1.008–1.044] | 1.041 [1.003–1.070] | 1.030 [1.010–1.065] | 1.024 [0.996–1.047] | 0.210 / 0.120 / 0.097 | 69 (69) / 59 (59) / 67 (67) / 67 (67) | [1.015, 1.015] / [1.041, 1.041] / [1.027, 1.027] / [1.027, 1.027] |
| TO OL N_OL/N_CA250 (R4; seed 2026, G = 120) | 56 | 1.023 [1.008–1.065] | 1.049 [1.024–1.091] | 1.044 [1.023–1.092] | 1.048 [1.023–1.085] | 0.235 / 0.123 / 0.147 | 69 (69) / 56 (56) / 66 (66) / 68 (68) | [1.023, 1.023] / [1.049, 1.049] / [1.043, 1.043] / [1.045, 1.045] |

### ASM Table 6.5 (304 SS): cross-endpoint sequence diagnostics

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

## Reproduction

```bash
pip install -r requirements.txt
python src/pc506_revision5_time_basis.py
python src/pc506_revision5_calibration_audit.py
python src/pc506_revision5_refinement_horizons.py
python src/pc506_revision5_asm_source_rows.py --pdf-values data/asm_table65_pdf_values.json
python src/pc506_revision5_figures.py
python src/pc506_revision5_build_docs.py --check
```

## Data

- `data/opara830_va_reversals_c1-2000.csv` and `data/opara830_ca_reversals_c1-250.csv` are derived from R. Szlosarek, S. Henkel, P. Nitzsche, *Variable total strain amplitude loading of 316L*, OPARA-830, TU Bergakademie Freiberg, DOI [10.25532/OPARA-830](https://doi.org/10.25532/OPARA-830), licensed CC BY-NC-SA 4.0; these files are shared under the same license, as are the `exp_*` columns of `results/v3_reversal_stresses_rev4.csv` and `results/v3_reversal_stresses_rev5.csv`, which repeat their values. The raw zips are not redistributed here.
- `results/asm_table65_source_rows.csv` lists the ASM Table 6.5 values used by the code with their citation and check status.
