# Physics Commons PC-506 Reproducible Partial-Progress Bundle

This repository accompanies the partial-progress submission for [Physics Commons PC-506](https://openrsi.foundation/openrsi-physics/#commons/p/PC-506) (*Predicting fatigue crack initiation under variable-amplitude loading*).

**Status (Revision-3):** the v2 two-step Miner-band claims are retracted (discretization artifacts), all quantitative specimen-level 50 µm initiation claims are withdrawn, and all jumped 250 MPa grain-level statistics are reported as setting-dependent with exact no-jump references through median crossing. Retained life distributions are simulated grain-level stored-energy threshold crossings ($N_{g,\text{th}}$). See `PC-506_submission_report.md`.

## Contents
- `PC-506_submission_report.md`: Technical report (Revision-3 audit plus model specification).
- `src/pc506_316l_model.py`: Stress-controlled 3D FCC substructure-sensitive crystal plasticity solver for solution-annealed AISI 316L (EN 1.4404), `seed=2026`.
- `src/pc506_revision1_verification.py`: Revision-1 joint convergence audit, Kaplan–Meier statistics and loading schedules.
- `src/pc506_316l_v3_blind_validation.py`: Total-strain-controlled v3 model (Szlosarek 316L blocks, ASM Table 6.5 304 SS).
- `src/pc506_revision2_convergence_and_cohorts.py`: Revision-2 Part A: factored substep / jump-tolerance sweep, Miner cohorts and censoring bounds.
- `src/pc506_revision2_v3_audit.py`: Revision-2 Part B: v3 full-block stresses and 304 SS baseline audit.
- `src/pc506_revision3_exact_and_ol.py`: Revision-3 Part 1: exact no-jump crossing benchmarks (`n_sub=32`), joint refinement (`sub64_tol010`), and genuine tensile-only `+360 MPa` ($R=0$) vs. fully reversed `±360 MPa` ($R=-1$) overload runs.
- `src/pc506_revision3_v3_and_304.py`: Revision-3 Part 2: cycle-resolved v3 stress export (4,000 rows), reversal-aligned OPARA-830 Block-1/Block-2 error audit, ASM Table 6.5 exact no-extrapolation audit, and Revision-3 figures.
- `results/`: numerical outputs including Revision-3 files (`rev3_exact_and_joint_refinement.json`, `v3_cycle_resolved_stresses.csv`, `opara830_reversal_aligned_errors.json`, `asm304_extrapolation_audit.json`, `loading_schedules_rev3.json`, `calibration_record_rev3.json`) and `results/platform_check_win/`.
- `figures/pc506_316l_results.png`, `figures/pc506_v3_blind_validation.png`: Revision-3 figures.
- `figures/pc506_316l_v2_sensitivity.png`, `figures/pc506_316l_v1_cdfs.png`, `results/pc506_316l_v2_results.json`: initial-submission outputs kept for the record (retracted Miner bands).
- `log.md`: Local verification and reproduction log.
- `requirements.txt`: Minimal Python dependencies (`numpy`, `matplotlib`).

## Reproduction
```bash
pip install -r requirements.txt
python src/pc506_316l_model.py
python src/pc506_revision1_verification.py
python src/pc506_316l_v3_blind_validation.py
python src/pc506_revision2_convergence_and_cohorts.py
python src/pc506_revision2_v3_audit.py
python src/pc506_revision3_exact_and_ol.py
python src/pc506_revision3_v3_and_304.py
```

## Attribution & License
- Problem attribution: Physics Commons (OpenRSI-Physics), problem PC-506 (`https://openrsi.foundation/openrsi-physics/#commons/p/PC-506`).
- Text and figures: CC BY 4.0.
- Code: Apache-2.0.
