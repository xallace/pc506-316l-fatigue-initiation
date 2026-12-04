# Physics Commons PC-506 Reproducible Partial-Progress Bundle

This repository accompanies the partial-progress submission for [Physics Commons PC-506](https://openrsi.foundation/openrsi-physics/#commons/p/PC-506) (*Predicting fatigue crack initiation under variable-amplitude loading*).

**Status (Revision-2):** the v2 two-step Miner-band claims are retracted (discretization artifacts), and all quantitative specimen-level 50 µm initiation claims are withdrawn. Retained life distributions are simulated grain-level stored-energy threshold crossings. See `PC-506_submission_report.md`.

## Contents
- `PC-506_submission_report.md`: Technical report (Revision-2 audit plus model specification).
- `src/pc506_316l_model.py`: Stress-controlled 3D FCC substructure-sensitive crystal plasticity solver for solution-annealed AISI 316L (EN 1.4404), `seed=2026`.
- `src/pc506_revision1_verification.py`: Revision-1 joint convergence audit, Kaplan–Meier statistics and loading schedules.
- `src/pc506_316l_v3_blind_validation.py`: Total-strain-controlled v3 model (Szlosarek 316L blocks, ASM Table 6.5 304 SS).
- `src/pc506_revision2_convergence_and_cohorts.py`: Revision-2 Part A: factored substep / jump-tolerance sweep, exact-stepping benchmarks, Miner cohorts and censoring bounds, calibration record.
- `src/pc506_revision2_v3_audit.py`: Revision-2 Part B: v3 full-block stresses, 304 SS baseline decomposition, Revision-2 figures.
- `results/`: numerical outputs of the scripts above. The Revision-2 files are `factored_convergence_and_cohorts.json`, `per_grain_events_rev2.csv`, `calibration_record_rev2.json`, `v3_full_block_stresses.csv` and `v3_full_blocks_and_304_decomposition.json`.
- `results/platform_check_win/`: independent Windows re-run of Part A (Python 3.12.10, NumPy 2.5.3); 250 MPa-dependent values differ slightly from the original run (report, Section 3).
- `figures/pc506_316l_results.png`, `figures/pc506_v3_blind_validation.png`: Revision-2 figures.
- `figures/pc506_316l_v2_sensitivity.png`, `figures/pc506_316l_v1_cdfs.png`, `results/pc506_316l_v2_results.json`: initial-submission outputs, kept for the record (their two-step Miner bands are retracted).
- `log.md`: Local verification and reproduction log.
- `requirements.txt`: Minimal Python dependencies (`numpy`, `matplotlib`).

## Reproduction
```bash
pip install -r requirements.txt
python src/pc506_316l_model.py
python src/pc506_revision1_verification.py
python src/pc506_316l_v3_blind_validation.py
python src/pc506_revision2_convergence_and_cohorts.py   # Part A, before Part B
python src/pc506_revision2_v3_audit.py                  # Part B
```

## Attribution & License
- Problem attribution: Physics Commons (OpenRSI-Physics), problem PC-506 (`https://openrsi.foundation/openrsi-physics/#commons/p/PC-506`).
- Text and figures: CC BY 4.0.
- Code: Apache-2.0.
