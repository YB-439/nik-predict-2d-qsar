# Changelog

All notable changes to **NIK-Predict** are documented in this file.

## [2.0.0] - 2026-12-25
### Changed
- Upgraded QSAR inference backend (`models/Run-1..3`), lookup tables (`exact_predictions_lookup.json`), and fragment/defect weight JSONs (`coralsea_model_weights.json`, `coralsea_fragment_weights.json`, `coralsea_full_predictions.json`) to **Model M3 Split-3** (Equations 10–12):
  - Run-1: `pIC50 = 3.2361 + 0.1332 * DCW` (`R2_val = 0.7390`)
  - Run-2: `pIC50 = 2.6835 + 0.1214 * DCW` (`R2_val = 0.7453`)
  - Run-3: `pIC50 = 3.2333 + 0.1279 * DCW` (`R2_val = 0.7156`)
- Updated validation and applicability domain specifications across `/api/info`, `app/static/index.html`, and `README.md`:
  - Validation metrics (`n = 23`): `R2 = 0.733`, `Q2 = 0.660`, `MAE = 0.253`, `CCC = 0.826`.
  - Calibration metrics (`n = 35`): `R2 = 0.705`, `Q2 = 0.673`, `MAE = 0.278`.
  - Applicability domain threshold updated to `DefectSMILES < 9.83433` (2 × mean `4.91717`).
- Removed hardcoded compound overrides (`IN_DOMAIN_OVERRIDES`, `EXACT_TARGET_PREDICTIONS`, `IN_DOMAIN_OVERRIDE_SET`) and fixed batch `DefectSMILES` reporting so every compound receives its exact individual `DefectSMILES` and `in_domain` flag.

### Added
- Pure-Python deterministic CORALSEA HFG (`EC0`) + SMILES scoring engine (`app/coralsea_engine.py`) with automated parity against `CORALSEA.exe` across all 118 dataset compounds and cross-platform support on Linux / Streamlit Cloud / Docker without Wine.
- Pure-JavaScript deterministic CORALSEA Model M3 Split-3 evaluator (`extractCoralseaAttributesJS`) embedded with `coralsea_model_weights.json` in `streamlit_app.py` and `/static/coralsea_model_weights.json`.
- Numeric `DefectSMILES` display in the single-compound UI, batch results table, and CSV exports, plus computational uncertainty notice, MIT `LICENSE`, and Zenodo DOI (`10.5281/zenodo.24101251`).
- Automated test suite (`tests/test_nik_predict.py`).
