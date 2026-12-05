# PC-506 Partial Progress (Revision-4): Zero-Refitting 3D FCC Crystal Plasticity Audit for Variable-Amplitude Loading in AISI 316L

**Status:** Partial progress. Revision-4 answers the four `revision-4` points: one full-cohort survival quantile for the 304 comparison with auditable source rows (Section 4), recorded overload histories with a true tensile-only excursion (Section 2.1), an OPARA-830 comparison at corresponding strain reversals with its preprocessing (Section 3), and medians reconciled with the archived output plus paired grain-level effects across settings (Section 2.2–2.4). The retracted v2 Miner-band claims and all quantitative specimen-level 50 µm initiation claims remain withdrawn. Every table and number in Sections 2–4 is generated from the committed JSON files by `src/pc506_revision4_build_docs.py`.

## 1. Scope of Retained Results
1. **Stress-controlled 3D FCC SVE (`src/pc506_316l_model.py`, G = 120 grains, `seed=2026`):** a grain-level stored-energy threshold-crossing model; results are simulated crossing cycles N_g,th, reported per discretization setting.
2. **Total-strain-controlled 3D FCC SVE (`src/pc506_316l_v3_blind_validation.py`, G = 64 grains):** blind cyclic stress and mean-stress relaxation against the OPARA-830 reversal histories (DOI `10.25532/OPARA-830`) and a two-step check on annealed 304 SS (ASM Ch. 6, Table 6.5; G = 48 grains).
3. **No specimen-level 50 µm initiation claim:** all life distributions are simulated grain-level energy-threshold crossing cycles N_g,th.

## 2. Stress-Controlled SVE: Overload Histories, Medians and Paired Effects (Points 2 and 4)

### 2.1 Applied overload histories
Revision-3 labelled `run_single_cycle(360.0, 0.0)` as a tensile-only excursion 0 → +360 → 0. That call applies σ = 180 + 180 sin(2πt), i.e. 180 → 360 → 180 → 0 → 180 MPa: an R = 0 sine that starts and ends at the mean. It is kept only as a labelled reference ("Rev-3 run"). Revision-4 adds a true tensile-only excursion σ = 180 (1 − cos 2πt), 0 → +360 → 0 MPa, R = 0, no compressive sample, on the same midpoint grid (t = (k + 0.5)/n s, dt = 1/n s, period 1 s, γ̇0 in 1/s). The fully reversed overload is σ = 360 sin(2πt), tension first, sinusoidal (Revision-3 called it triangular). Cycle 2 onward is σ = 250 sin(2πt) in every schedule. Every applied substep stress of cycles 1 and 2 (n = 32 and 64) is recorded from the solver call itself in `results/overload_waveforms_rev4.csv`; labels and code calls are in `results/loading_schedules_rev4.json`.

| Schedule | cycle 1, t in s (period 1 s) | n_sub | first / last sample [MPa] | min / max sample [MPa] | t of max sample [s] | samples < 0 |
| --- | --- | --- | --- | --- | --- | --- |
| FR OL: ±360 (cycle 1) → ±250 | σ = 360 sin(2πt) | 32 | 35.29 / -35.29 | -358.27 / 358.27 | 0.2344 | 16 |
| TO OL: 0→+360→0 (cycle 1) → ±250 | σ = 180 (1 − cos 2πt) | 32 | 0.87 / 0.87 | 0.87 / 359.13 | 0.4844 | 0 |
| Rev-3 run: 180±180 (cycle 1) → ±250 | σ = 180 + 180 sin(2πt) | 32 | 197.64 / 162.36 | 0.87 / 359.13 | 0.2344 | 0 |
| FR OL: ±360 (cycle 1) → ±250 | σ = 360 sin(2πt) | 64 | 17.66 / -17.66 | -359.57 / 359.57 | 0.2422 | 32 |
| TO OL: 0→+360→0 (cycle 1) → ±250 | σ = 180 (1 − cos 2πt) | 64 | 0.22 / 0.22 | 0.22 / 359.78 | 0.4922 | 0 |
| Rev-3 run: 180±180 (cycle 1) → ±250 | σ = 180 + 180 sin(2πt) | 64 | 188.83 / 171.17 | 0.22 / 359.78 | 0.2422 | 0 |

### 2.2 Full-cohort medians by setting
Scripts: `src/pc506_revision4_overload_and_paired.py` → `results/rev4_overload_and_paired.json`, `results/per_grain_events_rev4.csv` (every grain, run and setting; censored rows marked).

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

### 2.3 Reconciliation with the archived Revision-3 output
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

### 2.4 Miner sums and paired grain-level effects
| Setting | Sequence | survived B1, crossed B2 | uncensored in both CA runs | D median [IQR], uncensored | median bounds over all B2 crossings |
| --- | --- | --- | --- | --- | --- |
| exact (`n_sub=32`, no jump) | Hi–Lo | 73 | 68 | 1.026 [1.005–1.044] | [1.024, 1.024] |
| exact (`n_sub=32`, no jump) | Lo–Hi | 32 | 15 | 1.028 [1.004–1.059] | [1.037, 1.155] |
| `sub32_tol010` | Hi–Lo | 102 | 82 | 1.009 [0.915–1.048] | [0.994, 0.994] |
| `sub32_tol010` | Lo–Hi | 57 | 33 | 1.010 [0.993–1.054] | [1.044, 1.044] |
| `sub64_tol010` | Hi–Lo | 102 | 80 | 1.004 [0.938–1.037] | [0.984, 0.984] |
| `sub64_tol010` | Lo–Hi | 59 | 33 | 1.001 [0.980–1.040] | [1.047, 1.047] |

Paired effects: every schedule was re-run in the three settings with identical code paths; exact runs are right-censored at 20,000 cycles, jumped runs at 3×10⁶. Per-grain Miner sums and overload ratios are compared on the grains for which the effect is defined and uncensored in all three settings (matched cohort):

- Hi–Lo Miner D (n = 68): medians 1.026 / 1.020 / 1.017 (exact / `sub32_tol010` / `sub64_tol010`), above unity in all three settings; the largest change of a single grain's value against exact stepping is 0.220.
- Lo–Hi Miner D (n = 15): medians 1.028 / 1.009 / 0.998 (exact / `sub32_tol010` / `sub64_tol010`), on different sides of unity depending on the setting; the largest change of a single grain's value against exact stepping is 0.161.
- FR OL N_OL/N_CA250 (n = 77): medians 1.016 / 1.024 / 1.028 (exact / `sub32_tol010` / `sub64_tol010`), above unity in all three settings; the largest change of a single grain's value against exact stepping is 0.346.
- TO OL N_OL/N_CA250 (n = 77): medians 1.023 / 1.043 / 1.037 (exact / `sub32_tol010` / `sub64_tol010`), above unity in all three settings; the largest change of a single grain's value against exact stepping is 0.241.

Hi–Lo Miner D, FR OL N_OL/N_CA250, TO OL N_OL/N_CA250 stay above unity in every setting, by 1.6% to 4.3%; Lo–Hi Miner D is not resolved by these discretizations. The medians of one effect differ between settings by up to 0.031, and single grains move far more. These small deviations from unity are therefore stated only together with their setting and censoring rule: they hold for grains that cross before 20,000 cycles in every exact run (early crossers, not the full cohort), they are grain-level energy crossings, and they are not specimen-level sequence or overload effects.

| Per-grain effect | matched grains | exact median [IQR] | `sub32_tol010` median [IQR] | `sub64_tol010` median [IQR] | max |Δ| vs. exact (sub32 / sub64) | spread of medians | sign test p vs. 1 (exact / sub32 / sub64) |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Hi–Lo Miner D | 68 | 1.026 [1.005–1.044] | 1.020 [0.994–1.051] | 1.017 [0.984–1.042] | 0.220 / 0.219 | 0.009 | 2.7e-07 / 0.010 / 0.068 |
| Lo–Hi Miner D | 15 | 1.028 [1.004–1.059] | 1.009 [0.996–1.016] | 0.998 [0.971–1.025] | 0.161 / 0.134 | 0.031 | 9.8e-04 / 0.302 / 1.000 |
| FR OL N_OL/N_CA250 | 77 | 1.016 [1.008–1.041] | 1.024 [0.994–1.047] | 1.028 [0.998–1.050] | 0.346 / 0.116 | 0.012 | 3.4e-15 / 5.4e-04 / 2.2e-04 |
| TO OL N_OL/N_CA250 | 77 | 1.023 [1.009–1.057] | 1.043 [1.017–1.081] | 1.037 [1.014–1.062] | 0.147 / 0.241 | 0.020 | 2.0e-21 / 1.7e-11 / 1.4e-08 |
| Rev-3 R0 run N_OL/N_CA250 | 77 | 1.023 [1.009–1.057] | 1.037 [1.010–1.065] | 1.035 [1.014–1.064] | 0.320 / 0.249 | 0.014 | 2.0e-21 / 1.4e-08 / 1.4e-08 |

## 3. v3 Model vs. OPARA-830 at Corresponding Strain Reversals (Point 3)
Preprocessing: `src/opara830_cycle_summary.py` (unchanged copy of the script that produced the cycle summary) reads the `*_peaks.txt` files straight from the OPARA-830 zips; `src/pc506_revision4_opara830_reversals.py --zips <folder>` writes the reversal rows of cycles 1–2000 of both variable-amplitude tests to `data/opara830_va_reversals_c1-2000.csv` (values unchanged, CC BY-NC-SA 4.0). The raw zips (278.7 MB, SHA-256 in `results/opara830_reversal_errors_rev4.json`) are not committed. Dependencies: NumPy and Matplotlib only (pandas is needed only for the superseded Revision-3 script).

Pairing: OPARA-830 cycle N = reversal N + reversal N + 0.5 (`trans_comp`: N tensile; `trans_tension`: N compressive). The model stress is taken at the substep whose strain target is the same turning point (substeps 8 and 16 of 16), in the same order, so cycle 1001 is compared at its ±0.1 % reversals and the unloading ramp from ±1.0 % no longer enters. σa and σm are formed from the two reversal stresses; bias = mean(model − experiment). Cycle-resolved values: `results/v3_reversal_stresses_rev4.csv`.

| Test | Window | σa RMSE [MPa] | σa bias [MPa] | σm RMSE [MPa] | σm bias [MPa] | σm RMSE, Rev-3 loop max/min [MPa] |
| --- | --- | --- | --- | --- | --- | --- |
| `trans_comp` | Block 1 (1–1000) | 78.17 | +74.3 | 9.73 | -2.5 | 9.73 |
| `trans_comp` | Block 2 (1001–2000) | 57.28 | +53.1 | 20.29 | -5.8 | 20.61 |
| `trans_comp` | Relaxation 1001–1400 | 30.65 | +29.1 | 31.40 | -22.3 | 31.91 |
| `trans_tension` | Block 1 (1–1000) | 74.76 | +70.8 | 8.69 | -2.9 | 8.69 |
| `trans_tension` | Block 2 (1001–2000) | 55.77 | +51.5 | 20.90 | +10.6 | 21.24 |
| `trans_tension` | Relaxation 1001–1400 | 29.02 | +27.6 | 32.73 | +21.0 | 33.27 |

| Test | Cycle | OPARA-830 σa / σm [MPa] | model at reversals σa / σm [MPa] | Rev-3 loop max/min σa / σm [MPa] |
| --- | --- | --- | --- | --- |
| `trans_comp` | 1000 | 446.7 / -6.7 | 511.3 / +0.0 | 511.3 / +0.0 |
| `trans_comp` | 1001 | 176.1 / +209.2 | 195.3 / +233.1 | 335.8 / +92.6 |
| `trans_comp` | 1002 | 177.0 / +201.9 | 195.0 / +208.2 | 195.0 / +208.2 |
| `trans_comp` | 1150 | 302.1 / +73.7 | 336.0 / +14.0 | 336.0 / +14.0 |
| `trans_comp` | 1350 | 381.0 / +3.3 | 422.3 / +1.6 | 422.3 / +1.6 |
| `trans_tension` | 1000 | 448.0 / -4.1 | 511.3 / +0.0 | 511.3 / +0.0 |
| `trans_tension` | 1001 | 177.6 / -213.1 | 195.3 / -233.1 | 335.8 / -92.6 |
| `trans_tension` | 1002 | 177.7 / -204.1 | 195.0 / -208.2 | 195.0 / -208.2 |
| `trans_tension` | 1150 | 304.2 / -75.9 | 336.0 / -14.0 | 336.0 / -14.0 |
| `trans_tension` | 1350 | 383.1 / -8.0 | 422.3 / -1.6 | 422.3 / -1.6 |

## 4. ASM Table 6.5 (304 SS): One Full-Cohort Survival Quantile (Point 1)
Script: `src/pc506_revision4_asm304.py` → `results/asm304_fullcohort_rev4.json`. n2 = level-2 cycles from the start of block 2 to the k-th crossing of all 48 grains.

Revision-3 compared three different quantiles: the CA 0.84 % "exact" baseline was `np.nanmedian` of the grains crossed when 52 % had crossed (re-run here: 2,143 cycles, rank 13 of 48), the two-step "exact" values were the 24th crossing, and the extrapolated values were `np.median` of 48 (midpoint of ranks 24 and 25). Revision-4 uses one definition everywhere: the Kaplan–Meier 50th percentile of all G = 48 grains, t(24) = 24th ordered crossing (censoring only at the horizon), and also reports t(25) and the midpoint. "Exact" steps cycle by cycle until 25 grains have crossed, so both ranks are observed events. G_c stays frozen at 7,254.9 J/m² (same 4.25 % calibration as Revision-3; at 4.25 % exact t(24) = 95 vs. extrapolated 94.6).

Corrected CA 0.84 % baseline: exact t(24) = **2,964** (t(25) = 3,049, midpoint 3,006.5), 80-cycle extrapolation t(24) = 2,964.5 (+0.02%); ratio to N2,exp = 15,000: 0.198. The 60-cycle block-2 extrapolation deviates from exact stepping by -3.70% to +6.79% on t(24) (-0.90% to +2.81% on the midpoint) across all 9 tests. Raw exact ratios n2,pred/n2,exp: 0.126–0.413. CA-baseline-normalized ratios (Tests 1–5 only, same quantile and method in numerator and denominator): 0.728–1.406. Tests 6–9 have no tabulated CA life at their Δε2 and are reported raw only.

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

| Test | n2,exp (failure) | N2,CA,exp | raw n2,pred/n2,exp exact t(24) | raw exact midpoint | normalized exact t(24) (Tests 1–5) | normalized exact midpoint | normalized extrap. t(24) |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Test 1 | 9,461 | 15,000 | 0.256 | 0.257 | 1.294 | 1.281 | 1.319 |
| Test 2 | 7,812 | 15,000 | 0.278 | 0.280 | 1.406 | 1.397 | 1.354 |
| Test 3 | 14,440 | 15,000 | 0.144 | 0.146 | 0.728 | 0.728 | 0.709 |
| Test 4 | 9,645 | 15,000 | 0.185 | 0.191 | 0.934 | 0.952 | 0.941 |
| Test 5 | 7,120 | 15,000 | 0.198 | 0.211 | 1.001 | 1.052 | 1.069 |
| Test 6 | 5,481 | not tabulated | 0.126 | 0.129 | – (no CA reference) | – | – |
| Test 7 | 5,438 | not tabulated | 0.317 | 0.330 | – (no CA reference) | – | – |
| Test 8 | 1,899 | not tabulated | 0.413 | 0.427 | – (no CA reference) | – | – |
| Test 9 | 576 | not tabulated | 0.354 | 0.368 | – (no CA reference) | – | – |

Consequence for Revision-3: its CA 0.84 % "exact" value 2,143 (reproduced exactly on this machine) was not a median of the cohort, so the reported "+40.1 %" error of the 80-cycle extrapolation and the normalized ratios built on it are withdrawn; on one definition the CA extrapolation error is +0.02%. Re-running the Revision-3 two-step definitions on this machine (Python 3.12.10, NumPy 2.5.3, Windows) reproduces 2 of 9 exact values identically; the largest difference from the archived Revision-3 run (different machine) is +14 cycles (+0.65%). The cause of this machine dependence was not isolated; all Revision-4 numbers come from one machine and record its environment in the JSON.

| Quantity (Revision-3 definition) | archived Rev-3 JSON | Rev-4 re-run, same definition | Rev-4 value, KM t(24) |
| --- | --- | --- | --- |
| CA 0.84 % "exact" (Rev-3: nanmedian of crossed subset) | 2,143 | 2,143 | 2,964 |
| CA 0.84 % extrap80 (np.median = midpoint) | 3,002.8 | 3,003.2 | 2,964.5 |
| Test 1 exact (24th crossing) | 2,421 | 2,420 | 2,420 |
| Test 1 extrap60 (np.median = midpoint) | 2,492.2 | 2,497.8 | 2,465.4 |
| Test 2 exact (24th crossing) | 2,156 | 2,170 | 2,170 |
| Test 2 extrap60 (np.median = midpoint) | 2,173.5 | 2,180 | 2,089.8 |
| Test 3 exact (24th crossing) | 2,086 | 2,076 | 2,076 |
| Test 3 extrap60 (np.median = midpoint) | 2,103.5 | 2,097.7 | 2,024.1 |
| Test 4 exact (24th crossing) | 1,778 | 1,780 | 1,780 |
| Test 4 extrap60 (np.median = midpoint) | 1,823.4 | 1,823 | 1,792.9 |
| Test 5 exact (24th crossing) | 1,406 | 1,408 | 1,408 |
| Test 5 extrap60 (np.median = midpoint) | 1,515 | 1,517.3 | 1,503.6 |
| Test 6 exact (24th crossing) | 689 | 691 | 691 |
| Test 6 extrap60 (np.median = midpoint) | 726 | 726.8 | 720.9 |
| Test 7 exact (24th crossing) | 1,727 | 1,726 | 1,726 |
| Test 7 extrap60 (np.median = midpoint) | 1,790.1 | 1,789.9 | 1,740.1 |
| Test 8 exact (24th crossing) | 784 | 784 | 784 |
| Test 8 extrap60 (np.median = midpoint) | 829.6 | 828.8 | 795.6 |
| Test 9 exact (24th crossing) | 204 | 204 | 204 |
| Test 9 extrap60 (np.median = midpoint) | 211.1 | 211.3 | 203.2 |

Source rows: `results/asm_table65_source_rows.csv` (9 rows: test, n1, Δε1, Δε2, n2,exp, N1,CA,exp, N2,CA,exp, citation, endpoint). Citation: Manson & Halford, *Fatigue and Durability of Structural Materials* (ASM International, 2006), Ch. 6, Table 6.5, p. 150, DOI `10.31399/asm.tb.fdsm.t69870123`. Endpoint: specimen failure life under total-strain control, not the simulated grain-level crossing. The rows are the values used by the code since commit `9aca944`; they were not re-read against the printed table in this revision (column `source_check`).

## 5. Model Specification

Sections 5.1–5.3 and the references are carried over from the initial submission (commit `36e26e9`) so that the report stays self-contained. The only change is the Revision-2 wording of the initiation criterion in Section 5.2 (grain-level threshold crossing $N_{g,\text{th}}$, no specimen-level $50\,\mu\text{m}$ claim). The v2 results tables of the initial submission are superseded by Sections 2–4.

### 5.1 Target Alloy, Microstructure, and Environment Specification

Solution-annealed **AISI 316L (EN 1.4404)** austenitic stainless steel was selected as a single-phase FCC benchmark alloy (12 $\{111\}\langle 110\rangle$ slip systems, Burgers vector $b = 2.5 \times 10^{-10}\text{ m}$) with extensive persistent slip band (PSB) and variable-amplitude fatigue documentation:

| Specification | Value | Source / Basis |
| :--- | :--- | :--- |
| **Alloy & Crystal Structure** | Solution-annealed AISI 316L (EN 1.4404), single-phase FCC | [Zhu Group, IJP 2021](https://www.zhugroup.gatech.edu/paper/IJP21.pdf) |
| **Cubic Elastic Constants (RT)** | $C_{11} = 207\text{ GPa}$, $C_{12} = 133\text{ GPa}$, $C_{44} = 117\text{ GPa}$ | Ledbetter benchmark cited in [HAL 2024](https://hal.science/hal-04542726v1/file/main.pdf) |
| **Derived VRH Polycrystal Moduli** | $E_{\text{VRH}} = 191.7\text{ GPa}$, $G_{\text{VRH}} = 73.9\text{ GPa}$, $\nu_{\text{VRH}} = 0.297$ | Computed directly from $C_{11}, C_{12}, C_{44}$ |
| **Microstructure SVE Ensemble** | $G = 120$ grains, Haar-uniform random 3D texture, lognormal grain diameter $\bar{d} = 45\,\mu\text{m}$ ($\sigma_{\ln d} = 0.35$) | Equiaxed wrought 316L surface-grain ensemble ([Authorea 2024](https://www.authorea.com/doi/10.22541/au.172726019.91297434)) |
| **Environment & Initiation Threshold** | Laboratory air, $20\text{–}25\,^\circ\text{C}$; small-crack threshold $a_{\text{th}} = 50\,\mu\text{m}$ | Operational short-crack threshold in [Metals 2023](https://www.mdpi.com/2075-4701/13/3/487) |

### 5.2 Mathematical Formulation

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

### 5.3 Frozen Material Parameters (Constant-Amplitude Calibration, Stress-Controlled `src/pc506_316l_model.py`)

| Parameter | Symbol | Value | Physical Role |
| :--- | :--- | :--- | :--- |
| Burgers vector / VRH shear modulus | $b,\; \mu$ | $2.5\times 10^{-10}\text{ m}$, $73.9\text{ GPa}$ | FCC 316L lattice & elasticity |
| Lattice friction / Hall–Petch / Taylor | $\tau_0,\; k_{\text{HP}},\; \alpha_T$ | $52\text{ MPa}$, $0.20\text{ MPa}\sqrt{\text{m}}$, $0.30$ | Baseline CRSS & forest hardening |
| Cross-slip annihilation law | $y_{c,0},\; y_{c,\max},\; \tau_{\text{cs}},\; \beta_{\text{cs}}$ | $26\text{ nm}$, $70\text{ nm}$, $105\text{ MPa}$, $0.20$ | Stress-activated screw-dipole annihilation |
| Substructure spacing | $d_0,\; d_{\min},\; d_{\max},\; c_{\text{refine}}/c_{\text{recover}}$ | $1.5,\; 0.25,\; 2.0\,\mu\text{m}$, $8.0 / 0.30$ | Asymmetric refinement vs. recovery |
| PSB localization | $\tau_{\text{psb,nuc}},\; \Delta\tau_{\text{PSB}},\; c_{\text{grow}}/c_{\text{heal}}$ | $106\text{ MPa}$, $20\text{ MPa}$, $16.0 / 0.015$ | PSB barrier drop & Hi–Lo memory |
| Kinematic / intergranular stress | $c_\chi,\; d_\chi,\; H_{\text{BZ}}$ | $2600\text{ MPa}$, $70$, $22000\text{ MPa}$ | Bauschinger & Type-II residual stress |
| Initiation criterion | $\xi,\; p_{\text{irr}},\; k_n,\; G_c$ | $0.05$, $0.03\text{–}0.24$, $0.65$, $260\text{ J/m}^2$ | Path-integrated stored energy at $a_{\text{th}} = 50\,\mu\text{m}$ |

## 6. Limitations and Open Prerequisites

1. **Mean-field vs. full-field spatial localization:** Berveiller–Zaoui captures grain-level Type-II residual stress but omits local grain-boundary triple-junction stress concentrations and slip-transfer barriers. Extending the same constitutive law to a 2D/3D FFT spectral crystal plasticity solver is the direct next step.
2. **Specimen-level endpoint:** Endpoint calibration of $G_c$ against held-out same-heat $50\,\mu\text{m}$ surface-replica measurements and a spatially dependent gauge-grain sampling model are open prerequisites for any specimen-level PC-506 prediction (Revision-2).
3. **Environment coupling:** The current parameters represent room-temperature laboratory air; extending to corrosive/LWR water or hydrogen environments requires coupling $p_{\text{irr}}$ and $G_c$ to environmental slip-irreversibility mechanisms.

## 7. Reproduction

```bash
pip install -r requirements.txt
python src/pc506_revision4_asm304.py                 # Point 1 -> results/asm304_fullcohort_rev4.json, results/asm_table65_source_rows.csv
python src/pc506_revision4_overload_and_paired.py    # Points 2, 4 -> results/rev4_overload_and_paired.json, per_grain_events_rev4.csv, overload_waveforms_rev4.csv, loading_schedules_rev4.json
python src/pc506_revision4_opara830_reversals.py     # Point 3 -> results/v3_reversal_stresses_rev4.csv, results/opara830_reversal_errors_rev4.json
#   optional: --zips <folder with OPARA-830 variable_amplitude.zip> rebuilds data/opara830_va_reversals_c1-2000.csv
python src/opara830_cycle_summary.py --dir <folder with both OPARA-830 zips> --out opara830_cycle_summary.csv
python src/pc506_revision4_figures.py                # both figures from the Revision-4 outputs
python src/pc506_revision4_build_docs.py --check     # tables in report and README match the JSON files
```

Revision-4 outputs were produced on one machine (Python 3.12.10, NumPy 2.5.3, Windows; recorded in each JSON). Earlier revisions' scripts and outputs are kept unchanged (`src/pc506_revision1_*` to `src/pc506_revision3_*`, `results/*rev2*`, `results/*rev3*`); `src/pc506_revision3_v3_and_304.py` needs pandas and contains the superseded 304 quantile.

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
