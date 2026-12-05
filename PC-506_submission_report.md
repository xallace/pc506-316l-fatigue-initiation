# PC-506 Partial Progress (Revision-3): Zero-Refitting 3D FCC Crystal Plasticity Audit for Variable-Amplitude Loading in AISI 316L

**Status:** Partial progress (Revision-3 reconciles exact no-jump crossing benchmarks, joint refinement `sub64_tol010`, both fully reversed `±360 MPa` and tensile-only `+360 MPa` overload waveforms, direct reversal-aligned comparisons against the deposited **OPARA-830** dataset, and an exact no-extrapolation audit of ASM Table 6.5. All retracted v2 stress-controlled Miner-band claims and all quantitative specimen-level $50\,\mu\text{m}$ initiation claims remain withdrawn).

## 1. Scope of Retained Results
1. **Stress-controlled 3D FCC SVE ($G=120$ grains, `seed=2026`):** Retained strictly as a **grain-level stored-energy threshold-crossing** model ($N_{g,\text{th}}$). Earlier v2 claims of reproducing 316L Hi–Lo ($D=0.72$) and Lo–Hi ($D=1.18$) Miner bands were discretization artifacts and are **retracted**. Because exact no-jump stepping through $N_{50}$ at `250 MPa` (`6,387` cycles) reveals a `+16.5%` residual shift even at `jump_tol = 0.010` (`7,444` cycles), all jumped 250 MPa grain statistics are reported as **setting-dependent with their observed spread**. Across exact no-jump and jointly refined (`sub64_tol010`) checks, Hi–Lo/Lo–Hi Miner sums and both overload ratios remain tightly clustered near unity (`1.008–1.026`).
2. **Total-strain-controlled 3D FCC SVE (`src/pc506_316l_v3_blind_validation.py`, $G=64$ grains):** Retained strictly for **blind macroscopic cyclic stress and mean-stress relaxation** evaluated directly against the deposited **OPARA-830** raw reversal histories (`10.25532/OPARA-830`, 120,985 cycles; Szlosarek et al., *Phil. Mag.* 106(7), 2025/2026, DOI `10.1080/14786435.2025.2533966`) and an **exact no-extrapolation boundary check** on annealed 304 SS (ASM Ch. 6 Table 6.5, p. 150, DOI `10.31399/asm.tb.fdsm.t69870123`, with CA baseline attribution strictly restricted to Tests 1–5).
3. **Explicit withdrawal of specimen-level $50\,\mu\text{m}$ initiation claims:** All life distributions are labeled strictly as **simulated grain-level energy-threshold crossing cycles ($N_{g,\text{th}}$)**; no quantitative specimen-level $50\,\mu\text{m}$ crack-initiation claim is made.

## 2. Exact No-Jump Crossing Benchmarks, Joint Refinement & Overload Waveforms (Points 1–2)
We benchmarked **exact cycle-by-cycle stepping (zero cycle jumping, `n_sub=32`)** all the way through the median crossing ($N_{50,\text{th}}$) for every retained stress-controlled schedule, alongside a **jointly refined** jump run (`sub64_tol010`: `n_sub=64, jump_tol=0.010`, `src/pc506_revision3_exact_and_ol.py`, `results/rev3_exact_and_joint_refinement.json`).

We also corrected the overload waveform label everywhere (`results/loading_schedules_rev3.json`): the original Cycle-1 run is a **Fully-Reversed `±360 MPa` Overload Cycle** (`0 → +360 → 0 → −360 → 0 MPa`, $R = -1$, tension-first, followed by `±250 MPa` from Cycle 2 onward), and we added a genuine **Tensile-Only `+360 MPa` Excursion** (`0 → +360 → 0 MPa`, $R = 0$, zero compressive stress, followed by `±250 MPa` from Cycle 2 onward).

| Schedule | Exact No-Jump (`sub=32`) $N_{10}$ / $N_{50}$ | Jumped (`sub=32, tol=0.01`) $N_{50}$ | Joint Refined (`sub=64, tol=0.01`) $N_{50}$ | Key Ratio / Miner $D$ |
| :--- | :--- | :--- | :--- | :--- |
| CA 290 MPa | `315` / **`970`** | `1,006` (+3.7%) | `1,110` | — |
| CA 250 MPa | `874` / **`6,387`** | `7,444` (+16.5%) | `7,496` | — |
| Hi–Lo (`290×302 → 250`) | `338` / **`4,867`** (9 crossed B1) | `5,088` (+4.5%) | `5,392` | $D_{\text{unc}} = 1.019$ (`sub64_tol010`) |
| Lo–Hi (`250×6729 → 290`) | `874` / **`6,387`** (62 crossed B1) | `6,839` | `6,866` | $D_{\text{unc}} = 1.011$ (`sub64_tol010`) |
| Fully-Reversed `±360 MPa` OL | `873` / **`6,542`** | `7,664` | `7,692` | Exact $N_{50}$ ratio = **`1.024`** (`sub64`: `1.026`) |
| Tensile-Only `+360 MPa` OL | `878` / **`6,520`** | `7,524` | `7,558` | Exact $N_{50}$ ratio = **`1.021`** (`sub64`: `1.008`) |

### Setting- and Platform-Dependent Spread (250 MPa Schedules)
Across `exact (sub=32)` through `sub32_tol060`, `CA 250` $N_{50,\text{th}}$ spans **`6,387–10,779` cycles**, and an independent Windows re-run (`results/platform_check_win/`, Python 3.12.10, NumPy 2.5.3) reproduces exact-stepping, CA 290, and Random Blocks identically while shifting 250 MPa-dependent jumped values slightly (at `sub32_tol010`: Lo–Hi $D_{\text{unc}}$ `1.044 → 1.010`, Hi–Lo `1.013 → 1.009`, Fully-Reversed OL ratio `1.030 → 1.024`; up to 11% at `sub32_tol060`). Accordingly, all jumped 250 MPa grain-level statistics are explicitly reported as setting-dependent with their observed spread.

## 3. Miner Comparison Cohorts, Realized First-Block Fractions, and Censoring Bounds
Full per-grain event and right-censoring records (`results/per_grain_events_rev2.csv`, 840 rows at `sub32_tol010`, no $3\times 10^6$ denominator substitution):
- **CA runs (crossed / censored, KM $N_{10}, N_{50}, N_{90}$):** CA 290 (`115/5`: `315`, `1,006`, `61,434`), CA 250 (`90/30`: `1,278`, `7,444`, `> 3×10⁶`), CA 225 (`67/53`: `4,093`, `2,132,099`, `> 3×10⁶`).
- **Hi–Lo (`290×302 → 250`):** 9 crossed in B1; **111 at risk entering B2** (102 crossed in B2, 9 right-censored in B2; 81 uncensored in both CA1 & CA2). Realized $f_1 = n_1/N_{g,\text{CA1}}$ median = `0.295` (IQR `0.045–0.531`) across finite-CA1 at-risk grains (`0.410` in uncensored cohort). $D_{\text{unc}} = 1.013$ (IQR `0.908–1.046`); exact median bounds over all 102 B2 crossings `[0.994, 0.994]` and over all 111 at-risk grains `[0.972, 1.001]`.
- **Lo–Hi (`250×6729 → 290`):** 59 crossed in B1; **61 at risk entering B2** (56 crossed in B2, 5 right-censored in B2; 31 uncensored in both CA1 & CA2). Realized $f_1$ median = `0.362` (IQR `0.141–0.721`). $D_{\text{unc}} = 1.044$ (IQR `1.017–1.071`); exact median bounds over all 56 B2 crossings `[1.063, 1.063]` and over all 61 at-risk grains `[1.057, 1.075]`.
- **Random Blocks (`seed=777`, horizon 77,967):** 104 crossed / 16 censored; KM $N_{10}=1{,}276$, $N_{50}=2{,}683$, $N_{90}>77{,}967$.

## 4. Cycle-Resolved v3 Stresses, Direct OPARA-830 Overlay & ASM 304 Exact Extrapolation Audit (Points 3–4)
- **Cycle-resolved stress export & transition-path reconciliation:** All 4,000 simulated cycles (`Cycles 1–2000` for both `compression_transition` and `tension_transition`) are released in `results/v3_cycle_resolved_stresses.csv`. Transition paths in `results/calibration_record_rev3.json` are reconciled verbatim with `src/pc506_316l_v3_blind_validation.py` (lines 466–513): in `mode="comp"`, Cycle 1001 ramps directly from `prev_rev = -1.0%` UP to `+0.1%` (8 substeps) and DOWN to `-0.1%` (8 substeps); `mode="tens"` is the exact mirror (`+1.0% → -0.1% → +0.1%`). Because Cycle 1001's `s_hist` includes the unload ramp from `±1.0%`, Cycle 1002 is the model's first closed `±0.1%` loop (`sm = ±208.2 MPa`), whereas OPARA-830's reversal pairing (`N` and `N+0.5`) places the first closed `±0.1%` loop at Cycle 1001 (`sm = +209.2 / −213.1 MPa`).
- **Direct reversal-aligned errors against deposited OPARA-830 (`10.25532/OPARA-830`, `results/opara830_reversal_aligned_errors.json`):**
  - **Block 1 (Cycles 1–1000):** `trans_comp` $\sigma_a$ RMSE = `78.2 MPa` (bias `+74.3`), $\sigma_m$ RMSE = `9.7 MPa`; `trans_tension` $\sigma_a$ RMSE = `74.8 MPa` (bias `+70.8`), $\sigma_m$ RMSE = `8.7 MPa`.
  - **Block 2 (Cycles 1001–2000):** `trans_comp` $\sigma_a$ RMSE = `57.5 MPa` (bias `+53.3`), $\sigma_m$ RMSE = `20.6 MPa`; `trans_tension` $\sigma_a$ RMSE = `56.0 MPa` (bias `+51.7`), $\sigma_m$ RMSE = `21.2 MPa`.
  - **Relaxation window (Cycles 1001–1400):** $\sigma_m$ RMSE = `31.9 MPa` (`trans_comp`) / `33.3 MPa` (`trans_tension`), reflecting accurate drop-peak capture (`+208.2` vs. `+209.2 MPa`; `−208.2` vs. `−213.1 MPa`) with faster-than-experimental relaxation on the `0.2%` step (`+14.0` vs. `+73.7 MPa` at Cycle 1150).
- **ASM 304 SS source, exact no-extrapolation audit & Tests 1–5 scope (`results/asm304_extrapolation_audit.json`):**
  - *Source & endpoint:* Manson & Halford, *Fatigue and Durability of Structural Materials* (ASM International, 2006), Ch. 6, **Table 6.5, p. 150** (DOI `10.31399/asm.tb.fdsm.t69870123`), annealed AISI 304 SS, RT air; experimental endpoint = **macroscopic specimen failure life $n_2$**, distinct from simulated grain-level threshold crossing $N_{g,\text{th}}$.
  - *Extrapolation check:* Across all 9 two-step tests, 60-cycle Block-2 linear extrapolation deviated from exact no-extrapolation stepping to median crossing by **`+0.81%` to `+7.75%`** (e.g., Test 1: `2,492` vs. `2,421`; Test 5: `1,515` vs. `1,406`; Test 9: `211` vs. `204`). On the virgin **CA `0.84%` baseline**, 80-cycle extrapolation overestimated exact no-extrapolation crossing life by **`+40.1%`** (`3,003` vs. exact **`2,143`** cycles, vs. $N_{2,\text{exp}} = 15{,}000$, i.e., `0.143×` / 7.0× CA baseline error).
  - *Restricted attribution:* Because ASM Ch. 6 tabulates $N_{2,\text{exp}} = 15{,}000$ only at $\Delta\varepsilon_2 = 0.84\%$ (Tests 1–5) and supplies no CA reference lives for $\Delta\varepsilon_2 = 0.87\%\text{–}1.40\%$ (Tests 6–9), quantitative CA-baseline attribution is **strictly limited to Tests 1–5** (exact normalized remaining-life ratios `1.01×–1.93×`), while Tests 6–9 are reported raw without baseline decomposition.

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
python src/pc506_316l_model.py               # v2 stress-controlled model -> results/pc506_316l_v2_results.json, figures/pc506_316l_v2_sensitivity.png
python src/pc506_revision1_verification.py   # Revision-1 audit -> results/convergence_study.json, results/per_grain_events.csv, results/loading_schedules.json
python src/pc506_316l_v3_blind_validation.py # v3 strain-controlled model -> results/pc506_v3_blind_validation.json, figures/pc506_v3_blind_validation.png
python src/pc506_revision2_convergence_and_cohorts.py  # Revision-2 Part A -> results/factored_convergence_and_cohorts.json, results/per_grain_events_rev2.csv, results/calibration_record_rev2.json
python src/pc506_revision2_v3_audit.py
python src/pc506_revision3_exact_and_ol.py
python src/pc506_revision3_v3_and_304.py       # Revision-2 Part B -> results/v3_full_block_stresses.csv, results/v3_full_blocks_and_304_decomposition.json, both Revision-2 figures
```

Part A takes about 9 min (original run) to 28 min (Windows test machine); its 250 MPa-dependent outputs vary slightly by platform (Section 3). Run Part A before Part B: `src/pc506_revision2_v3_audit.py` reads `results/factored_convergence_and_cohorts.json` and overwrites `figures/pc506_v3_blind_validation.png` and `figures/pc506_316l_results.png`.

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
10. P. Szlosarek, A. Pawar, S. Henkel, *Variable strain amplitude loading of steel 316L – experimental results and analytical modelling*, *Philosophical Magazine* 106(7), 617–633 (online 2025), DOI `10.1080/14786435.2025.2533966`
11. *Cumulative Fatigue Damage*, in *Fatigue and Durability of Structural Materials*, ASM International (2006), pp. 123–156, DOI `10.31399/asm.tb.fdsm.t69870123` (Table 6.5, annealed 304 SS)
- R. Szlosarek, S. Henkel, P. Nitzsche, *Variable total strain amplitude loading of 316L* (OPARA-830 dataset, TU Bergakademie Freiberg, 2025), DOI `10.25532/OPARA-830`: https://doi.org/10.25532/OPARA-830
