# PC-506 Partial Progress (Revision-2): Zero-Refitting 3D FCC Crystal Plasticity Audit for Variable-Amplitude Loading in AISI 316L

**Problem ID:** [PC-506 — Predicting fatigue crack initiation under variable-amplitude loading](https://openrsi.foundation/openrsi-physics/#commons/p/PC-506)
**Repository:** [OpenRSI-Foundation/physics-commons](https://github.com/OpenRSI-Foundation/physics-commons)
**Verification Pathway:** Expert review (complete mathematical specification and deterministic, reader-checkable Python implementation)
**Contributor(s):** Walter Lehn (`@xallace`) (Independent researcher), with AI assistance (Gemini)
**Date:** 2026-12-04 (Revision-2)

**Status:** Partial progress (scope narrowed in Revision-2: v2 stress-controlled two-step Miner-band claims are **retracted**; all quantitative specimen-level $50\,\mu\text{m}$ crack-initiation claims are **withdrawn** pending same-heat endpoint calibration).

## 1. Scope of Retained Results
This Revision-2 package reconciles all code, figures, and text with our numerical convergence and statistical audits:
1. **Stress-controlled 3D FCC SVE ($G=120$ grains, `seed=2026`):** Retained strictly as a numerically verified **grain-level stored-energy threshold-crossing** model ($N_{g,\text{th}}$). Earlier v2 claims of reproducing 316L Hi–Lo ($D=0.72$) and Lo–Hi ($D=1.18$) Miner bands were discretization artifacts and are **retracted**. At convergence (`n_sub=32, jump_tol=0.01`), Hi–Lo and Lo–Hi grain-level Miner sums converge near unity ($D = 1.013$ and $1.044$), while Single Tensile OL (`360 -> 250 MPa`) shows a modest $3.0\%$ median retardation ($N_{50,\text{OL}}/N_{50,\text{CA}} = 1.030$).
2. **Total-strain-controlled 3D FCC SVE (`src/pc506_316l_v3_blind_validation.py`, $G=64$ grains):** Retained strictly for **blind macroscopic cyclic stress and mean-stress relaxation** against published AISI 316L (EN 1.4435) variable-amplitude data (Szlosarek et al., *Phil. Mag.* 106(7), 2025/2026, DOI `10.1080/14786435.2025.2533966`) and a **baseline-decomposed boundary check** on annealed 304 SS (ASM Ch. 6 Table 6.5, DOI `10.31399/asm.tb.fdsm.t69870123`).
3. **Explicit withdrawal of specimen-level $50\,\mu\text{m}$ initiation claims:** All life distributions are labeled strictly as **simulated grain-level energy-threshold crossing cycles ($N_{g,\text{th}}$)**. Because held-out same-heat $50\,\mu\text{m}$ surface-replica initiation measurements and a calibrated dependent gauge-grain sampling model are not yet available, we make **no quantitative specimen-level $50\,\mu\text{m}$ initiation claim**.

## 2. Factored Numerical Convergence & Exact Stepping Through Crossing Times (Point 2)
We varied substep count (`n_sub` = 16, 32, 64) and cycle-jump tolerance (`jump_tol` = 0.060, 0.025, 0.010) **separately** and benchmarked against **exact cycle-by-cycle stepping** (zero cycle jumping) through 1,600 cycles at 290 MPa (past $N_{10} = 315$ and $N_{50} = 970$ cycles).

### 2.1 Exact Cycle-by-Cycle Substep Sweep (CA 290 MPa, 1,600 Exact Cycles, Zero Jumping)
| `n_substeps` | Crossed / 120 | $N_{10,\text{th}}$ | $N_{50,\text{th}}$ | $G_{\text{med},1600}$ [J/m²] |
| :--- | :--- | :--- | :--- | :--- |
| 16 | 76 / 120 | 274 | 629 | 494.1 |
| 32 (ref.) | 74 / 120 | 315 | 970 | 380.3 |
| 64 | 69 / 120 | 331 | 1,072 | 357.0 |

### 2.2 Factored Grid (`n_sub` vs. `jump_tol`, Full $3\times 10^6$-Cycle Horizon)
| Config (`n_sub`, `jump_tol`) | CA290 $N_{50}$ (err vs. exact 970) | CA250 $N_{50}$ | Hi–Lo $D_{\text{unc}}$ | Lo–Hi $D_{\text{unc}}$ | Single OL $N_{50}$ Ratio |
| :--- | :--- | :--- | :--- | :--- | :--- |
| `sub16_tol025` (16, 0.025) | 689 (28.93%) | 9,088 | 0.929 | 1.065 | 1.003 |
| `sub32_tol060` (32, 0.060) | 1,085 (11.81%) | 10,779 | 0.988 | 0.961 | 1.067 |
| `sub32_tol025` (32, 0.025) | 1,055 (8.78%) | 8,115 | 0.986 | 0.997 | 1.027 |
| **`sub32_tol010` (32, 0.010)** | **1,006 (3.75%)** | **7,444** | **1.013** | **1.044** | **1.030** |
| `sub64_tol025` (64, 0.025) | 1,146 (18.15% vs. sub32; 6.9% vs. sub64 exact 1,072) | 8,231 | 0.977 | 0.992 | 1.009 |

## 3. Miner Comparison Cohorts, Realized First-Block Fractions, and Censoring Bounds (Points 2–3)
All values below are from the converged `sub32_tol010` run (`results/per_grain_events_rev2.csv`, 840 grain records, no $3\times 10^6$ denominator substitution):

| Schedule | Horizon | Crossed / Censored | KM $N_{10,\text{th}}$ | KM $N_{50,\text{th}}$ | KM $N_{90,\text{th}}$ |
| :--- | :--- | :--- | :--- | :--- | :--- |
| CA 290 MPa | $3\times 10^6$ | 115 / 5 | 315 | 1,006 | 61,434 |
| CA 250 MPa | $3\times 10^6$ | 90 / 30 | 1,278 | 7,444 | $> 3\times 10^6$ |
| CA 225 MPa | $3\times 10^6$ | 67 / 53 | 4,093 | 2,132,099 | $> 3\times 10^6$ |
| Hi–Lo (`290×302 → 250`) | $3\times 10^6$ | 111 / 9 | 339 | 5,088 | 1,604,763 |
| Lo–Hi (`250×6729 → 290`) | $3\times 10^6$ | 115 / 5 | 1,278 | 6,839 | 78,466 |
| Single OL (`360×1 → 250`) | $3\times 10^6$ | 96 / 24 | 1,299 | 7,664 | $> 3\times 10^6$ |
| Random Blocks (`seed=777`) | 77,967 | 104 / 16 | 1,276 | 2,683 | $> 77{,}967$ |

### Explicit Two-Step Miner Cohorts & Realized First-Block Fractions (`sub32_tol010`)
- **Hi–Lo (`290 MPa × 302 → 250 MPa`):**
  - Cohort: $G=120$ total; **9** crossed during Block 1; **111** still at risk entering Block 2 (**102** crossed in Block 2, **9** right-censored in Block 2); **81** uncensored in both CA1 and CA2.
  - Realized first-block fraction $f_1 = n_1 / N_{g,\text{CA1}}$: median **0.295** (IQR `0.045–0.531`) across the 106 finite-CA1 grains at risk after Block 1; median **0.410** (IQR `0.179–0.635`) in the 81-grain uncensored cohort.
  - Miner sum $D$: uncensored median **1.013** (IQR `0.908–1.046`); exact censoring bounds over all 102 Block-2 crossings **`[0.994, 0.994]`**; exact censoring bounds over **all 111 grains at risk after Block 1** (including the 9 right-censored in Block 2) **`[0.972, 1.001]`**.
- **Lo–Hi (`250 MPa × 6729 → 290 MPa`):**
  - Cohort: $G=120$ total; **59** crossed during Block 1; **61** still at risk entering Block 2 (**56** crossed in Block 2, **5** right-censored in Block 2); **31** uncensored in both CA1 and CA2.
  - Realized first-block fraction $f_1$: median **0.362** (IQR `0.141–0.721`) across the 31 finite-CA1 grains at risk after Block 1.
  - Miner sum $D$: uncensored median **1.044** (IQR `1.017–1.071`); exact bounds over all 56 Block-2 crossings **`[1.063, 1.063]`**; exact bounds over **all 61 grains at risk after Block 1** **`[1.057, 1.075]`**.
- **Single Tensile OL (`360 MPa × 1 → 250 MPa`):**
  - Cohort: **90** grains uncensored in both OL and CA250, **6** crossed only under OL, **0** censored only under OL, **24** right-censored in both.
  - KM $N_{50}$ ratio = **1.030** (`7,664 / 7,444`); grain-wise paired uncensored median = **1.014** (IQR `0.987–1.040`).

### Cross-Platform Reproduction of the Part-A Sweep
The values in Sections 2–3 come from the original run of `src/pc506_revision2_convergence_and_cohorts.py` (Gemini code-execution sandbox, 544 s; library versions not recorded). An independent re-run of the same script on Windows 11 x86_64 (Python 3.12.10, NumPy 2.5.3; 28 min) is committed in `results/platform_check_win/`.

- **Identical to all printed digits:** the exact-stepping benchmarks ($N_{50} = 629 / 970 / 1{,}072$ for `n_sub` = 16 / 32 / 64), the CA 290 MPa $N_{50}$ of all five grid configurations, and the random-block $N_{50}$ (2,683).
- **Shifted:** quantities that depend on the 250 MPa runs.

| `sub32_tol010` quantity | Original run | Windows re-run |
| :--- | :--- | :--- |
| CA 250 MPa KM $N_{50}$ (crossed / 120) | 7,444 (90) | 7,476 (91) |
| Hi–Lo $D_{\text{unc}}$ median (uncensored cohort) | 1.013 (81) | 1.009 (82) |
| Lo–Hi $D_{\text{unc}}$ median (uncensored cohort) | 1.044 (31) | 1.010 (33) |
| Hi–Lo median bounds, all grains at risk after Block 1 | [0.972, 1.001] | [0.956, 0.999] |
| Lo–Hi median bounds, all grains at risk after Block 1 | [1.057, 1.075] | [1.034, 1.071] |
| Single OL KM $N_{50}$ ratio | 1.030 | 1.024 |
| Single OL grain-wise paired median | 1.014 | 1.016 |

At the coarser grid points the shifts are larger (Single OL $N_{50}$ ratio 1.067 → 1.187 at `sub32_tol060` and 1.009 → 1.064 at `sub64_tol025`; CA 250 MPa $N_{50}$ 10,779 → 8,966 at `sub32_tol060`). We attribute the spread to the floating-point sensitivity of the adaptive cycle jump near the PSB-nucleation threshold at 250 MPa ($\tau_{\text{psb,nuc}} = 106\text{ MPa}$), already noted for the initial submission; it has not been isolated further. The conclusions of Sections 2–3 hold in both runs (converged two-step grain-level Miner sums 1.009–1.044, single-overload $N_{50}$ ratio 1.02–1.03), but values quoted to three decimals carry this platform spread. The Revision-2 Part B outputs (v3 full-block stresses) agree within 0.28 MPa.

## 4. Calibration, Strain-Time Convention, Full-Block Stresses & 304 SS Baseline Decomposition (Point 4)
- **Calibration & strain-time convention:** Documented in full in `results/calibration_record_rev2.json` (piecewise-linear triangular strain ramp, `dt = 1/n_sub`, `start_phase="comp"` vs. `"tens"`, 1-indexed Cycles 1–1000 = Block 1 and 1001–2000 = Block 2, manual CA-only calibration with CA $\sigma_a$ RMSE $= 74.1\text{ MPa}$).
- **Szlosarek 316L full-block stresses & OPARA-830 status:** Full 10-step Block-1 and Block-2 $\sigma_a$ and $\sigma_m$ tables for both compression- and tension-domain transitions are exported in `results/v3_full_block_stresses.csv` and plotted in `figures/pc506_v3_blind_validation.png`. The deposited OPARA-830 archive (`https://doi.org/10.25532/OPARA-830`, `opara.zih.tu-dresden.de`) returned server-side `HTTP 503` / `/home` HTML redirects on `2026-12-04`, preventing direct cycle-by-cycle overlay against the raw OPARA-830 CSVs; all quantitative comparisons are therefore anchored to published values in Szlosarek et al. (2025/2026).
- **Qualification of the ASM 304 SS martensite explanation:** Scaling $G_c = 7{,}255\text{ J/m}^2$ to the high-strain CA anchor $\Delta\varepsilon_1 = 4.25\%$ ($N_{50,\text{CA}} = 95.4$ vs. $100$ exp.) yields a low-amplitude CA baseline at $\Delta\varepsilon_2 = 0.84\%$ of **$N_{50,\text{CA}} = 3{,}003$ vs. $15{,}000$ exp. (`0.200×`, a 5.0× baseline error)**. Decomposing Tests 1–5 ($\Delta\varepsilon_2 = 0.84\%$) shows that once this 5.0× CA baseline mismatch is factored out, the normalized remaining-life fraction ($n_{2,\text{pred}}/N_{2,\text{model,CA}}$ vs. $n_{2,\text{exp}}/N_{2,\text{exp,CA}}$) falls within **`0.73×–1.39×`** of experiment (Test 1: `1.32×`, Test 2: `1.39×`, Test 3: `0.73×`, Test 4: `0.94×`, Test 5: `1.06×`). Accordingly, we **qualify** our earlier martensite remark: the raw 2.3–7.5× under-prediction in our v3 304 SS run is **dominated by the model's 5.0× CA low-amplitude baseline slope error**, and cannot be attributed solely to unmodeled $\gamma \to \alpha'$ martensitic transformation.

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
python src/pc506_revision2_v3_audit.py       # Revision-2 Part B -> results/v3_full_block_stresses.csv, results/v3_full_blocks_and_304_decomposition.json, both Revision-2 figures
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
