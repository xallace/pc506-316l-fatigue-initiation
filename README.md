# PC-506: 3D FCC crystal plasticity audit for variable-amplitude loading of AISI 316L

Companion repository for the Physics Commons solution issue [OpenRSI-Foundation/physics-commons#181](https://github.com/OpenRSI-Foundation/physics-commons/issues/181) (problem PC-506, partial progress). Technical report: `PC-506_submission_report.md`.

All life distributions are simulated grain-level energy-threshold crossings N_g,th, not specimen-level crack-initiation lives. The v2 Miner-band claims are retracted.

## Revision-4 at a glance

| Point | Change | Files |
| --- | --- | --- |
| 1 | One full-cohort survival quantile (KM 50th percentile = rank 24 of 48, plus rank 25 and midpoint) for the 304 CA baseline, extrapolated and exact two-step methods; Revision-3 `np.nanmedian` bug removed; source rows exported | `src/pc506_revision4_asm304.py`, `results/asm304_fullcohort_rev4.json`, `results/asm_table65_source_rows.csv` |
| 2 | Applied overload histories recorded per substep; true tensile-only excursion 0 → +360 → 0 MPa; the Revision-3 "tensile-only" run relabelled (it was 180 ± 180 MPa) | `src/pc506_revision4_overload_and_paired.py`, `results/overload_waveforms_rev4.csv`, `results/loading_schedules_rev4.json` |
| 3 | OPARA-830 preprocessing committed; model and experiment compared at the same strain reversals; amplitude/mean RMSE, bias and relaxation-window error for both blocks and both tests | `src/opara830_cycle_summary.py`, `src/pc506_revision4_opara830_reversals.py`, `data/opara830_va_reversals_c1-2000.csv`, `results/v3_reversal_stresses_rev4.csv`, `results/opara830_reversal_errors_rev4.json` |
| 4 | Two Revision-3 transcription errors corrected; paired grain-level effects on a matched cohort across three settings; all tables generated from JSON | `results/rev4_overload_and_paired.json`, `results/per_grain_events_rev4.csv`, `src/pc506_revision4_build_docs.py` |

### Paired grain-level effects (matched uncensored cohort)

| Per-grain effect | matched grains | exact median [IQR] | `sub32_tol010` median [IQR] | `sub64_tol010` median [IQR] | max |Δ| vs. exact (sub32 / sub64) | spread of medians | sign test p vs. 1 (exact / sub32 / sub64) |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Hi–Lo Miner D | 68 | 1.026 [1.005–1.044] | 1.020 [0.994–1.051] | 1.017 [0.984–1.042] | 0.220 / 0.219 | 0.009 | 2.7e-07 / 0.010 / 0.068 |
| Lo–Hi Miner D | 15 | 1.028 [1.004–1.059] | 1.009 [0.996–1.016] | 0.998 [0.971–1.025] | 0.161 / 0.134 | 0.031 | 9.8e-04 / 0.302 / 1.000 |
| FR OL N_OL/N_CA250 | 77 | 1.016 [1.008–1.041] | 1.024 [0.994–1.047] | 1.028 [0.998–1.050] | 0.346 / 0.116 | 0.012 | 3.4e-15 / 5.4e-04 / 2.2e-04 |
| TO OL N_OL/N_CA250 | 77 | 1.023 [1.009–1.057] | 1.043 [1.017–1.081] | 1.037 [1.014–1.062] | 0.147 / 0.241 | 0.020 | 2.0e-21 / 1.7e-11 / 1.4e-08 |
| Rev-3 R0 run N_OL/N_CA250 | 77 | 1.023 [1.009–1.057] | 1.037 [1.010–1.065] | 1.035 [1.014–1.064] | 0.320 / 0.249 | 0.014 | 2.0e-21 / 1.4e-08 / 1.4e-08 |

### OPARA-830, corresponding strain reversals

| Test | Window | σa RMSE [MPa] | σa bias [MPa] | σm RMSE [MPa] | σm bias [MPa] | σm RMSE, Rev-3 loop max/min [MPa] |
| --- | --- | --- | --- | --- | --- | --- |
| `trans_comp` | Block 1 (1–1000) | 78.17 | +74.3 | 9.73 | -2.5 | 9.73 |
| `trans_comp` | Block 2 (1001–2000) | 57.28 | +53.1 | 20.29 | -5.8 | 20.61 |
| `trans_comp` | Relaxation 1001–1400 | 30.65 | +29.1 | 31.40 | -22.3 | 31.91 |
| `trans_tension` | Block 1 (1–1000) | 74.76 | +70.8 | 8.69 | -2.9 | 8.69 |
| `trans_tension` | Block 2 (1001–2000) | 55.77 | +51.5 | 20.90 | +10.6 | 21.24 |
| `trans_tension` | Relaxation 1001–1400 | 29.02 | +27.6 | 32.73 | +21.0 | 33.27 |

### ASM Table 6.5 (304 SS), exact stepping, KM 50th percentile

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

## Reproduction

```bash
pip install -r requirements.txt
python src/pc506_revision4_asm304.py
python src/pc506_revision4_overload_and_paired.py
python src/pc506_revision4_opara830_reversals.py
python src/pc506_revision4_figures.py
python src/pc506_revision4_build_docs.py --check
```

Run times on the test machine (Python 3.12.10, NumPy 2.5.3, Windows, recorded as `total_elapsed_s` in each JSON): 13 min (304), 22 min (overload and paired effects, 6 processes; `PC506_PROCS` changes that), 7 min (OPARA-830).

## Data

- `data/opara830_va_reversals_c1-2000.csv` is derived from R. Szlosarek, S. Henkel, P. Nitzsche, *Variable total strain amplitude loading of 316L*, OPARA-830, TU Bergakademie Freiberg, DOI [10.25532/OPARA-830](https://doi.org/10.25532/OPARA-830), licensed CC BY-NC-SA 4.0; this file is shared under the same license, as are the `exp_*` columns of `results/v3_reversal_stresses_rev4.csv`, which repeat its values. The raw zips are not redistributed here.
- `results/asm_table65_source_rows.csv` lists the ASM Table 6.5 values used by the code with their citation.
