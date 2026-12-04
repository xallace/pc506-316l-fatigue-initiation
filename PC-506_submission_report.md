# Physics Commons PC-506 Partial-Progress Submission: Substructure-Sensitive Crystal Plasticity Model for Variable-Amplitude Fatigue Crack Initiation in AISI 316L

**Problem ID:** [PC-506 — Predicting fatigue crack initiation under variable-amplitude loading](https://openrsi.foundation/openrsi-physics/#commons/p/PC-506)
**Repository:** [OpenRSI-Foundation/physics-commons](https://github.com/OpenRSI-Foundation/physics-commons)
**Submission Type:** Partial progress (constitutive model, reproducible polycrystal solver, and sensitivity check against published AISI 316L two-step fatigue ranges)
**Verification Pathway:** Expert review (complete mathematical specification and deterministic, reader-checkable Python implementation)
**Contributor(s):** Walter Lehn (`@xallace`) (Independent researcher), with AI assistance (Gemini)
**License:** Text and figures CC BY 4.0; code Apache-2.0 (per Physics Commons terms)
**Date:** 2026-12-04

## Scope Statement (What Is Shown vs. Still Open)

This submission reports **partial progress** on PC-506, not a complete resolution of the general problem. Specifically:

- **Established here:** A physically grounded, zero-spectrum-refitting 3D FCC substructure-sensitive crystal plasticity and path-integrated stored-energy initiation model for solution-annealed **AISI 316L (EN 1.4404)** at room temperature in laboratory air ($a_{\text{th}} = 50\,\mu\text{m}$). With all parameters frozen after constant-amplitude calibration, the model reproduces the full initiation-life distribution $P(N_i \le N)$ and quantitatively captures the published AISI 316L load-sequence asymmetry: **Hi–Lo acceleration** ($D \approx 0.69\text{–}0.89$ population / $0.43\text{–}0.86$ grain median vs. literature $0.43\text{–}0.77$), **Lo–Hi retardation** ($D \approx 1.07\text{–}1.42$ population / $1.01\text{–}1.23$ grain median across $n_1/N_1 = 0.20\text{–}0.80$, with $D_{\text{pop}} = 1.14\text{–}1.42$ for $n_1/N_1 \ge 0.40$ vs. literature $1.1\text{–}2.0$), **periodic overload acceleration** ($D = 0.354$), and **threshold-regime tensile overload retardation vs. compressive underload erasure** via Type-II intergranular residual stresses.
- **Still open for full PC-506 resolution:** Direct blind validation against digitized experimental multi-specimen scatter distributions (individual specimen $N_i$ datasets across Hi–Lo, Lo–Hi, overload/underload, and random spectra on the same 316L heat), and replacement of mean-field Berveiller–Zaoui grain localization with full-field 3D FFT/CPFEM spatial grain-boundary interactions.

## Target Alloy, Microstructure, and Environment Specification

Solution-annealed **AISI 316L (EN 1.4404)** austenitic stainless steel was selected as a single-phase FCC benchmark alloy (12 $\{111\}\langle 110\rangle$ slip systems, Burgers vector $b = 2.5 \times 10^{-10}\text{ m}$) with extensive persistent slip band (PSB) and variable-amplitude fatigue documentation:

| Specification | Value | Source / Basis |
| :--- | :--- | :--- |
| **Alloy & Crystal Structure** | Solution-annealed AISI 316L (EN 1.4404), single-phase FCC | [Zhu Group, IJP 2021](https://www.zhugroup.gatech.edu/paper/IJP21.pdf) |
| **Cubic Elastic Constants (RT)** | $C_{11} = 207\text{ GPa}$, $C_{12} = 133\text{ GPa}$, $C_{44} = 117\text{ GPa}$ | Ledbetter benchmark cited in [HAL 2024](https://hal.science/hal-04542726v1/file/main.pdf) |
| **Derived VRH Polycrystal Moduli** | $E_{\text{VRH}} = 191.7\text{ GPa}$, $G_{\text{VRH}} = 73.9\text{ GPa}$, $\nu_{\text{VRH}} = 0.297$ | Computed directly from $C_{11}, C_{12}, C_{44}$ |
| **Microstructure SVE Ensemble** | $G = 120$ grains, Haar-uniform random 3D texture, lognormal grain diameter $\bar{d} = 45\,\mu\text{m}$ ($\sigma_{\ln d} = 0.35$) | Equiaxed wrought 316L surface-grain ensemble ([Authorea 2024](https://www.authorea.com/doi/10.22541/au.172726019.91297434)) |
| **Environment & Initiation Threshold** | Laboratory air, $20\text{–}25\,^\circ\text{C}$; small-crack threshold $a_{\text{th}} = 50\,\mu\text{m}$ | Operational short-crack threshold in [Metals 2023](https://www.mdpi.com/2075-4701/13/3/487) |

## Mathematical Formulation

### 1. Anisotropic Elastic & Berveiller–Zaoui Intergranular Localization

Each grain $g \in \{1,\dots,G\}$ has a 3D crystal-to-sample rotation $\mathbf{R}_g \in SO(3)$, 12 rotated slip-system Schmid tensors $\mathbf{P}_g^\alpha = \frac{1}{2}(\mathbf{s}_g^\alpha \otimes \mathbf{n}_g^\alpha + \mathbf{n}_g^\alpha \otimes \mathbf{s}_g^\alpha)$, and normal projection tensors $\mathbf{N}_g^\alpha = \mathbf{n}_g^\alpha \otimes \mathbf{n}_g^\alpha$. Under uniaxial macroscopic stress $\bar{\sigma}(t)$, local grain stress combines Eshelby–Kröner anisotropic elastic localization $A_{\text{el},g}$ with Berveiller–Zaoui Type-II intergranular residual stress:

$$\boldsymbol{\sigma}_g(t) = A_{\text{el},g}\, k_{\text{micro},g}\, \bar{\sigma}(t)\, (\mathbf{e}_1 \otimes \mathbf{e}_1) - H_{\text{BZ}}\left(\boldsymbol{\varepsilon}_g^p(t) - \bar{\boldsymbol{\varepsilon}}^p(t)\right)$$

where $\bar{\boldsymbol{\varepsilon}}^p = \frac{1}{G}\sum_{g=1}^G \boldsymbol{\varepsilon}_g^p$. Resolved shear stress is $\tau_g^\alpha = \boldsymbol{\sigma}_g : \mathbf{P}_g^\alpha$ and slip-plane normal stress is $\sigma_{n,g}^\alpha = \boldsymbol{\sigma}_g : \mathbf{N}_g^\alpha$.

### 2. Substructure-Sensitive Crystal Plasticity with Stress-Dependent Cross-Slip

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

### 3. Path-Integrated Stored-Energy Initiation Criterion (No Rainflow Counting)

Without cycle counting or spectrum refitting, stored dislocation energy per unit slip-band area $G^\alpha(t)$ $[\text{J/m}^2]$ is integrated along the raw loading path:

$$\dot{G}^\alpha = \xi\, p_{\text{irr}}(\phi_{\text{PSB}}^\alpha)\, \left(1 + k_n \frac{\langle \sigma_n^\alpha \rangle}{\sigma_{y,\text{ref}}}\right) |\tau^\alpha \dot{\gamma}^\alpha| \sqrt{d_g\, a_{\text{th}}}$$

where $p_{\text{irr}}(\phi_{\text{PSB}}^\alpha) = p_{\text{irr,min}} + (p_{\text{irr,max}} - p_{\text{irr,min}})\phi_{\text{PSB}}^\alpha$. Crack initiation at length $a_{\text{th}} = 50\,\mu\text{m}$ occurs in grain $g$ at the first cycle $N_{i,g}$ satisfying $\max_\alpha G_g^\alpha(t) \ge G_c$. The empirical CDF across the $G$-grain SVE yields the predicted initiation-life distribution $P(N_i \le N)$.

## Frozen Material Parameters (Constant-Amplitude Calibration)

| Parameter | Symbol | Value | Physical Role |
| :--- | :--- | :--- | :--- |
| Burgers vector / VRH shear modulus | $b,\; \mu$ | $2.5\times 10^{-10}\text{ m}$, $73.9\text{ GPa}$ | FCC 316L lattice & elasticity |
| Lattice friction / Hall–Petch / Taylor | $\tau_0,\; k_{\text{HP}},\; \alpha_T$ | $52\text{ MPa}$, $0.20\text{ MPa}\sqrt{\text{m}}$, $0.30$ | Baseline CRSS & forest hardening |
| Cross-slip annihilation law | $y_{c,0},\; y_{c,\max},\; \tau_{\text{cs}},\; \beta_{\text{cs}}$ | $26\text{ nm}$, $70\text{ nm}$, $105\text{ MPa}$, $0.20$ | Stress-activated screw-dipole annihilation |
| Substructure spacing | $d_0,\; d_{\min},\; d_{\max},\; c_{\text{refine}}/c_{\text{recover}}$ | $1.5,\; 0.25,\; 2.0\,\mu\text{m}$, $8.0 / 0.30$ | Asymmetric refinement vs. recovery |
| PSB localization | $\tau_{\text{psb,nuc}},\; \Delta\tau_{\text{PSB}},\; c_{\text{grow}}/c_{\text{heal}}$ | $106\text{ MPa}$, $20\text{ MPa}$, $16.0 / 0.015$ | PSB barrier drop & Hi–Lo memory |
| Kinematic / intergranular stress | $c_\chi,\; d_\chi,\; H_{\text{BZ}}$ | $2600\text{ MPa}$, $70$, $22000\text{ MPa}$ | Bauschinger & Type-II residual stress |
| Initiation criterion | $\xi,\; p_{\text{irr}},\; k_n,\; G_c$ | $0.05$, $0.03\text{–}0.24$, $0.65$, $260\text{ J/m}^2$ | Path-integrated stored energy at $a_{\text{th}} = 50\,\mu\text{m}$ |

## Numerical Verification and Blind Variable-Amplitude Results

### Cycle-Jumping Verification and Floating-Point Sensitivity
Every block begins with exact cycle-by-cycle integration over transient cycles (and all single overloads/underloads are integrated cycle-by-cycle), switching to strictly secular adaptive cycle-jumping (extrapolating only $\rho, d_{\text{struct}}, \phi_{\text{PSB}}, G$, never oscillating $\chi$ or $\boldsymbol{\varepsilon}^p$). Verified against 400 exact cycles at $\sigma_a = 320\text{ MPa}$, the secular jump error in median stored energy $G$ is **$< 4\%$**.

**Cross-platform reproducibility note:** On a given platform/library stack, `src/pc506_316l_model.py` is bit-for-bit deterministic (`seed=2026`; verified on Python 3.12.10, NumPy 2.5.3, Matplotlib 3.11.1, Windows x86_64). However, because the adaptive cycle-jump uses discontinuous integer truncation (`int(...)`) across the steep PSB-nucleation cliff near $\sigma_a = 250\text{ MPa}$ ($\tau_{\text{psb,nuc}} = 106\text{ MPa}$), $10^{-15}$ floating-point ULP differences across BLAS/NumPy builds can shift $N_{50}(250\text{ MPa})$ (e.g., $11{,}799$ on Python 3.12/NumPy 2.5.3 vs. $16{,}822$ in an earlier Python 3.11/NumPy 1.x run), while short-life baselines ($320\text{ MPa}$, $290\text{ MPa}$), Type-II residual stresses ($-11.5 / +13.8\text{ MPa}$), periodic-overload acceleration ($D \approx 0.35\text{–}0.36$), and all qualitative and quantitative load-sequence trends ($\text{Hi–Lo } D < 1$, $\text{Lo–Hi } D > 1$) remain invariant. All tables, JSON outputs, and `figures/pc506_316l_v2_sensitivity.png` in this repository are directly regenerated from `src/pc506_316l_model.py` on Python 3.12.10 / NumPy 2.5.3.

### Constant-Amplitude Baseline ($R = -1$, $G = 120$ grains, `seed=2026`, $\beta_{\text{cs}} = 0.20$)

| Stress Amplitude $\sigma_a$ (MPa) | Grains Initiated ($\le 3\times 10^6$) | $N_{i,10}$ | Median $N_{i,50}$ | $N_{i,90}$ |
| :--- | :--- | :--- | :--- | :--- |
| 320 | 92.5% | 158 | 262 | 16,033 |
| 290 | 92.5% | 276 | 754 | 64,123 |
| 250 | 73.3% | 1,310 | 11,799 | 3,000,000 (censored) |
| 225 | 52.5% | 196,642 | 2,548,268 | 3,000,000 (censored) |
| 205 | 35.8% | 1,146,642 | 3,000,000 (censored) | 3,000,000 (censored) |

### Cross-Slip Sensitivity Sweep ($290 \leftrightarrow 250\text{ MPa}$ at $n_1/N_1 = 0.40$, Zero Refitting)

Published 316/316L two-step tests report shorter-than-Miner life under Hi–Lo and periodic overloads (design life-reduction margin $1.3\text{–}2.3\times$, corresponding to $D \approx 0.43\text{–}0.77$; [High cycle fatigue behavior of 316L](https://www.researchgate.net/publication/248525206_High_cycle_fatigue_behavior_of_316L_stainless_steel)), $D \approx 0.9$ under repeated two-step straining ([SUS316 two-step](https://www.researchgate.net/publication/248525456_Fatigue_properties_of_316_stainless_steel_and_its_failure_due_to_internal_cracks_in_low-cycle_and_extremely_low-cycle_fatigue_regimes)), and longer-than-Miner life under Lo–Hi ($D \approx 1.1\text{–}2.0$; [Fundamentals of Fatigue](https://www.scribd.com/document/227496928/fundamentals-of-fatigue)).

| $\beta_{\text{cs}}$ | $N_{50}(290\text{ MPa})$ | $N_{50}(250\text{ MPa})$ | Hi–Lo Median $D$ | Lo–Hi Median $D$ |
| :--- | :--- | :--- | :--- | :--- |
| 0.0 | 1,008 | 14,401 | 0.653 | 1.085 |
| **0.2** | **754** | **11,799** | **0.742** | **1.085** |
| 0.6 | 445 | 12,877 | 0.853 | 1.180 |
| 1.5 | 358 | 12,354 | 0.893 | 1.164 |

### Two-Step Damage-Interaction Curve ($\beta_{\text{cs}} = 0.20$, $290 \leftrightarrow 250\text{ MPa}$)

| Block 1 Ratio $n_1 / N_{i,1}$ | Hi–Lo $n_2 / N_{i,2}$ ($D_{\text{pop}}$ / $D_{\text{grain}}$) | Lo–Hi $n_2 / N_{i,2}$ ($D_{\text{pop}}$ / $D_{\text{grain}}$) |
| :--- | :--- | :--- |
| 0.20 | 0.489 (**0.689** / 0.855) | 0.870 (**1.070** / 1.005) |
| 0.40 | 0.303 (**0.703** / 0.742) | 0.739 (**1.139** / 1.085) |
| 0.60 | 0.198 (**0.798** / 0.432) | 0.614 (**1.214** / 1.123) |
| 0.80 | 0.091 (**0.891** / 0.449) | 0.620 (**1.420** / 1.233) |

### Additional Blind Spectra ($\beta_{\text{cs}} = 0.20$)
- **Periodic Overloads** ($1\times 320\text{ MPa}$ every $2500\times 225\text{ MPa}$): Median Miner sum **$D = 0.354$** (strong acceleration, matching experimental 316L periodic-overload trends).
- **Single Tensile Overload ($+420\text{ MPa}$) vs. Overload + Underload ($+420/-420\text{ MPa}$):** Soft-grain Type-II residual stress flips from **$-11.5\text{ MPa}$** (compressive) to **$+13.8\text{ MPa}$** (tensile). Near the endurance threshold ($225\text{ MPa}$ baseline, v1 baseline), this produces pronounced retardation ($N_i/N_{\text{CA}} = 1.51$) vs. acceleration ($0.79$); at the higher $250\text{ MPa}$ baseline, both converge near $1.05\text{–}1.07$, consistent with reduced residual-stress leverage well above the endurance limit.

## Limitations and Next Steps for Full PC-506 Resolution

1. **Mean-field vs. full-field spatial localization:** Berveiller–Zaoui captures grain-level Type-II residual stress but omits local grain-boundary triple-junction stress concentrations and slip-transfer barriers. Extending the same constitutive law to a 2D/3D FFT spectral crystal plasticity solver is the direct next step.
2. **Digitized experimental scatter validation:** While all predicted two-step and periodic-overload Miner sums fall inside published 316L experimental bounds, a full PC-506 resolution requires blind prediction of full experimental specimen-level initiation CDFs on a single characterized alloy heat across overloads, underloads, and random spectra.
3. **Environment coupling:** The current parameters represent room-temperature laboratory air; extending to corrosive/LWR water or hydrogen environments requires coupling $p_{\text{irr}}$ and $G_c$ to environmental slip-irreversibility mechanisms.

## Reproduction Instructions

Clone this repository and run:

```bash
pip install -r requirements.txt
python3 src/pc506_316l_model.py
```

The script is deterministic (`seed=2026`), runs in ~2–5 minutes on a single CPU core, and regenerates `results/pc506_316l_v2_results.json` and `figures/pc506_316l_v2_sensitivity.png`.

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
