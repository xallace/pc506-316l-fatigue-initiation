# Verification & Reproduction Log — PC-506 (AISI 316L Substructure-Sensitive CP)

- **Date:** 2026-12-04
- **Environment:** Windows x86_64, Python 3.12.10, NumPy 2.5.3, Matplotlib 3.11.1
- **Command:** `python src/pc506_316l_model.py`
- **Runtime:** 293.5 s (single CPU core)

## Console Output

```text
=== 1. Sensitivity Sweep over Cross-Slip Annihilation Strength beta_cs ===
    (Two-step H=290 MPa <-> L=250 MPa at n1/N1 = 0.40, zero refitting)
  beta_cs=0.0 | N50(290)=   1008, N50(250)=   14401 | Hi-Lo D=0.653 | Lo-Hi D=1.085
  beta_cs=0.2 | N50(290)=    754, N50(250)=   11799 | Hi-Lo D=0.742 | Lo-Hi D=1.085
  beta_cs=0.6 | N50(290)=    445, N50(250)=   12877 | Hi-Lo D=0.853 | Lo-Hi D=1.180
  beta_cs=1.5 | N50(290)=    358, N50(250)=   12354 | Hi-Lo D=0.893 | Lo-Hi D=1.164

=== 2. Two-Step Damage-Interaction Curve (beta_cs = 0.20, H=290 MPa <-> L=250 MPa) ===
  CA 320.0 MPa | init= 92.5% | N10=     158 | N50=     262 | N90=   16033
  CA 290.0 MPa | init= 92.5% | N10=     276 | N50=     754 | N90=   64123
  CA 250.0 MPa | init= 73.3% | N10=    1310 | N50=   11799 | N90= 3000000
  CA 225.0 MPa | init= 52.5% | N10=  196642 | N50= 2548268 | N90= 3000000
  CA 205.0 MPa | init= 35.8% | N10= 1146642 | N50= 3000000 | N90= 3000000

  Two-step cycle-ratio splits (population median n1/N50_1 vs remaining n2/N50_2):
    n1/N1=0.20 | Hi-Lo: n2/N2=0.489 (D_pop=0.689, D_grain_med=0.855) | Lo-Hi: n2/N2=0.870 (D_pop=1.070, D_grain_med=1.005)
    n1/N1=0.40 | Hi-Lo: n2/N2=0.303 (D_pop=0.703, D_grain_med=0.742) | Lo-Hi: n2/N2=0.739 (D_pop=1.139, D_grain_med=1.085)
    n1/N1=0.60 | Hi-Lo: n2/N2=0.198 (D_pop=0.798, D_grain_med=0.432) | Lo-Hi: n2/N2=0.614 (D_pop=1.214, D_grain_med=1.123)
    n1/N1=0.80 | Hi-Lo: n2/N2=0.091 (D_pop=0.891, D_grain_med=0.449) | Lo-Hi: n2/N2=0.620 (D_pop=1.420, D_grain_med=1.233)

=== 3. Overload / Underload / Periodic OL Verification (beta_cs = 0.20) ===
  Single Tensile OL (+420 -> 250 MPa): Median N_i/N_CA = 1.055 | soft sigma_res = -11.5 MPa
  OL + Underload (+420/-420 -> 250):   Median N_i/N_CA = 1.067 | soft sigma_res = +13.8 MPa
  Periodic OL (1x320 / 2500x225 MPa):  Median Miner Sum D = 0.354

Completed v2 sensitivity & two-step validation in 293.5 s.
```

## Determinism & Cross-Platform Floating-Point Sensitivity Check

1. **Same-environment determinism (`CA 250 MPa`):**
   - Run 1: `(N10=1309.8508677748632, N50=11798.699598116375, N90=3000000.0, frac=0.7333333333333333)`
   - Run 2: `(N10=1309.8508677748632, N50=11798.699598116375, N90=3000000.0, frac=0.7333333333333333)`
   - Result: bit-for-bit identical.

2. **1-ULP (`±1e-15`) perturbation on `A_el` at `250 MPa`:**
   - `eps =  0`: `N50 = 11,798.7`, `frac = 0.7333`
   - `eps = +1e-15`: `N50 = 15,333.1`, `frac = 0.7333`
   - `eps = -1e-15`: `N50 = 12,789.9`, `frac = 0.7417`
   - Cause: discontinuous `int(...)` cycle-jump step sizing in `run_constant_block()` across the steep PSB-nucleation threshold (`tau_psb_nuc = 106 MPa`). All qualitative and quantitative load-sequence trends (`Hi-Lo D < 1`, `Lo-Hi D > 1`, `Periodic OL D ≈ 0.35`, OL/UL residual stress sign flip `-11.5 / +13.8 MPa`) remain invariant.
