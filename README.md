# NIK-Predict: NF-κB Inducing Kinase Bioactivity Prediction Platform

[![Streamlit App](https://static.streamlit.io/badges/streamlit_badge_black_white.svg)](https://nik-ddsl.streamlit.app/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![DOI](https://img.shields.io/badge/Zenodo-10.5281%2Fzenodo.24101251-blue.svg)](https://doi.org/10.5281/zenodo.24101251)

An open-source, deterministic **Streamlit** and **FastAPI** platform (`v2.0.0`) for predicting the cell-free biological inhibitory activity (pIC50) of small molecules against **NF-κB Inducing Kinase (NIK / MAP3K14)** using the **Model M3 (Split-3)** 3-run Monte Carlo 2D-QSAR ensemble calibrated in CORALSEA.

---

## Live Deployment & Archive

- **Live Web Portal**: [https://nik-ddsl.streamlit.app/](https://nik-ddsl.streamlit.app/)
- **Source Repository**: [https://github.com/YB-439/nik-predict-2d-qsar](https://github.com/YB-439/nik-predict-2d-qsar)
- **Zenodo Archive**: [https://doi.org/10.5281/zenodo.24101251](https://doi.org/10.5281/zenodo.24101251)

---

## Attribution & Laboratory Details

- **Laboratory**: Drug Design & Synthesis Lab (*In-Silico to In-Vivo*)
- **Department**: Department of Pharmaceutical Sciences and Drug Research
- **Institution**: Punjabi University, Patiala, Punjab, India
- **Contributors**: Anjali Sharma, Saurabh Gupta, Yogita Bansal
- **Contact Emails**: `drugdesignsynthesislab@gmail.com` | `Yogita_pharma@pbi.ac.in`

---

## Local Installation & Usage

### Prerequisites
- Python 3.10+ on Windows, macOS, or Linux (`pip install -r requirements.txt`).

### Option 1: Launch Streamlit Web App
```bash
git clone https://github.com/YB-439/nik-predict-2d-qsar.git
cd nik-predict-2d-qsar
pip install -r requirements.txt
streamlit run streamlit_app.py
```

### Option 2: Launch FastAPI Server
```bash
python run_server.py
```
Open [http://localhost:8005](http://localhost:8005) for the web UI and `/docs` for the OpenAPI specification.

---

## Model Specifications (Model M3 Split-3)

- **Dataset**: 118 human NIK inhibitors assayed uniformly via Promega ADP-Glo™ luminescent kinase assays (`IC50` converted to molar `pIC50`), split into active training (`n = 30`), invisible training (`n = 30`), calibration (`n = 35`), and external validation (`n = 23`).
- **Descriptors**: CORALSEA Hydrogen-Filled Graph (`EC0`) + SMILES structural attributes (`S(k)`, `SS(k)`, `SSS(k)`, `NOSP`, `HALO`, `BOND`, `$HARD`).
- **Ensemble Equations (Eqs. 10–12)**:
  - **Run-1**: `pIC50 = 3.2361 + 0.1332 * DCW` (`R2_cal = 0.7180`, `R2_val = 0.7390`)
  - **Run-2**: `pIC50 = 2.6835 + 0.1214 * DCW` (`R2_cal = 0.6816`, `R2_val = 0.7453`)
  - **Run-3**: `pIC50 = 3.2333 + 0.1279 * DCW` (`R2_cal = 0.7168`, `R2_val = 0.7156`)
- **Validation Performance (`n = 23`)**: `R2 = 0.733`, `Q2 = 0.660`, `MAE = 0.253`, `CCC = 0.826`, `IIC = 0.506`, `CII = 0.841`, `Avg Rm2 = 0.6045–0.6437`.
- **Calibration Performance (`n = 35`)**: `R2 = 0.705`, `Q2 = 0.673`, `MAE = 0.278`, `CCC = 0.831`.
- **Y-Randomization**: 10 trials × 10,000 permutations across active/invisible/calibration sets (`Rr2 = 0.0115–0.0654`, `cRp2 = 0.5135–0.7122`; validation set not separately permuted).
- **Applicability Domain (AD)**: Defined by `DefectSMILES < 9.83433` (`2 × mean DefectSMILES = 4.91717`). Overall dataset AD coverage is `100/118 (84.75%)`.

---

## Limitations & Uncertainty Notice

- Predictions apply to small-molecule NIK inhibitors (`MW >= 150 g/mol`) and reflect cell-free biochemical affinity derived from 2D connectivity only (no 3D conformation, cellular permeability, or ADMET effects).
- Outputs are computational hypotheses intended to guide experimental prioritization and require wet-lab verification.

---

## License

This project is released under the [MIT License](LICENSE).
