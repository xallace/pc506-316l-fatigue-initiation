# Physics Commons PC-506 Reproducible Partial-Progress Bundle

This repository accompanies the partial-progress submission for [Physics Commons PC-506](https://openrsi.foundation/openrsi-physics/#commons/p/PC-506) (*Predicting fatigue crack initiation under variable-amplitude loading*).

## Contents
- `PC-506_submission_report.md`: Complete technical report formatted for `OpenRSI-Foundation/physics-commons`.
- `src/pc506_316l_model.py`: Self-contained, deterministic 3D FCC substructure-sensitive crystal plasticity and path-integrated initiation solver for solution-annealed AISI 316L (EN 1.4404).
- `results/pc506_316l_v2_results.json`: Verified numerical outputs (`seed=2026`, regenerated on Python 3.12.10 / NumPy 2.5.3).
- `figures/pc506_316l_v2_sensitivity.png`: Cross-slip sensitivity and two-step damage-interaction benchmark plot.
- `figures/pc506_316l_v1_cdfs.png`: Constant-amplitude baseline and 6-spectrum initiation CDF diagnostic plot (from v1 threshold-regime run).
- `log.md`: Local verification and reproduction log.
- `requirements.txt`: Minimal Python dependencies (`numpy`, `matplotlib`).

## Quick Reproduction
```bash
pip install -r requirements.txt
python3 src/pc506_316l_model.py
```

## Attribution & License
- Problem attribution: Physics Commons (OpenRSI-Physics), problem PC-506 (`https://openrsi.foundation/openrsi-physics/#commons/p/PC-506`).
- Text and figures: CC BY 4.0.
- Code: Apache-2.0.
