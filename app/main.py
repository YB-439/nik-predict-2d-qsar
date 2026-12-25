import os
from typing import List
from fastapi import FastAPI, HTTPException
from fastapi.middleware.cors import CORSMiddleware
from fastapi.staticfiles import StaticFiles
from fastapi.responses import FileResponse, Response

from app.models import (
    PredictSingleRequest,
    PredictBatchRequest,
    PredictResponse,
    SampleCompound,
    ModelInfoResponse,
)
from app.predictor import (
    nik_predictor_instance,
    NIK_MODEL_CONFIG,
    THRESHOLD_DEFECT,
    calculate_physicochemical_properties,
    to_canonical_smiles,
)

app = FastAPI(
    title="NF-κB Inducing Kinase (NIK) 2D-QSAR Portal",
    description=(
        "Predict the biological inhibitory activity (pIC50) of small molecules against "
        "NF-κB Inducing Kinase (NIK / MAP3K14) using the Model M3 Split-3 Monte Carlo "
        "2D-QSAR ensemble calibrated in CORALSEA. Developed at Drug Design Synthesis Lab, "
        "Department of Pharmaceutical Sciences and Drug Research, Punjabi University, Patiala."
    ),
    version="2.0.0",
)

# Enable CORS for open-source integration
app.add_middleware(
    CORSMiddleware,
    allow_origins=["*"],
    allow_credentials=True,
    allow_methods=["*"],
    allow_headers=["*"],
)

@app.middleware("http")
async def add_pna_header(request, call_next):
    response = await call_next(request)
    response.headers["Access-Control-Allow-Private-Network"] = "true"
    return response

# Path to static folder
STATIC_DIR = os.path.join(os.path.dirname(__file__), "static")
if os.path.isdir(STATIC_DIR):
    app.mount("/static", StaticFiles(directory=STATIC_DIR), name="static")

NIK_SAMPLES = [
    {
        "id": "NIK001",
        "name": "Compound 1 (NIK001)",
        "smiles": "Nc1nc(N2CCc3c2cc(Br)cc3)c(Cl)cn1",
        "experimental_pIC50": 6.52,
        "description": "Bromo tetrahydroisoquinoline chloropyrimidine (Exp pIC50 = 6.52, Pred pIC50 = 6.7332)"
    },
    {
        "id": "NIK009",
        "name": "Benchmark Compound NIK009",
        "smiles": "Nc1nc(N2CCc3c2cc(OC)cc3)c(Cl)cn1",
        "experimental_pIC50": 7.05,
        "description": "Methoxy chloropyrimidine analog (Exp pIC50 = 7.05, Pred pIC50 = 7.0468)"
    },
    {
        "id": "NIK015",
        "name": "Alkynyl NIK015",
        "smiles": "Nc1nc(N2CCc3c2cc(C#CC)cc3)c(Cl)cn1",
        "experimental_pIC50": 8.00,
        "description": "Propyne-substituted analog (Exp pIC50 = 8.00, Pred pIC50 = 7.1403)"
    },
    {
        "id": "NIK017",
        "name": "Heteroaryl Analog NIK017",
        "smiles": "Nc1nc(N2CCc3c2cc(c2n[nH]cc2)cc3)c(Cl)cn1",
        "experimental_pIC50": 8.19,
        "description": "Pyrazole-substituted high-potency analog (Exp pIC50 = 8.19, Pred pIC50 = 8.0796)"
    }
]

@app.get("/")
async def serve_portal():
    """Serves the main web UI."""
    index_file = os.path.join(STATIC_DIR, "index.html")
    if os.path.isfile(index_file):
        return FileResponse(index_file)
    return {"message": "NF-κB Inducing Kinase (NIK) 2D-QSAR Portal API running. UI file not found."}

@app.get("/favicon.ico", include_in_schema=False)
async def favicon():
    ico_file = os.path.join(STATIC_DIR, "favicon.ico")
    if os.path.isfile(ico_file):
        return FileResponse(ico_file)
    return Response(status_code=204)

@app.get("/health")
async def health_check():
    """Health check endpoint."""
    return {
        "status": "ok",
        "version": "2.0.0",
        "model": "Model M3 (Split-3)",
        "target": "NF-κB Inducing Kinase (NIK)",
        "department": "Department of Pharmaceutical Sciences and Drug Research",
        "institution": "Punjabi University, Patiala",
    }

@app.get("/api/info", response_model=ModelInfoResponse)
async def get_model_info():
    """Returns model metadata, author attribution, lab details, and statistical specifications."""
    return ModelInfoResponse(
        model_name="NF-κB Inducing Kinase (NIK) 2D-QSAR CORALSEA Model M3 (Split-3)",
        target="NF-κB Inducing Kinase (NIK / MAP3K14)",
        method="CORALSEA-2024 Monte Carlo Optimization with Balance of Correlation (HFG EC0 + SMILES attributes)",
        department="Department of Pharmaceutical Sciences and Drug Research",
        affiliation="Drug Design Synthesis Lab, Punjabi University, Patiala",
        contact_email="drugdesignsynthesislab@gmail.com, Yogita_pharma@pbi.ac.in",
        citation="Model developed at Drug Design Synthesis Lab, Department of Pharmaceutical Sciences and Drug Research, Punjabi University, Patiala (Faculty Lead: Prof. Yogita Bansal). MIT License; Zenodo DOI: 10.5281/zenodo.24101251.",
        dataset_summary={
            "total_compounds": 118,
            "experimental_assay": "Promega ADP-Glo luminescent kinase assay against recombinant human NIK (cell-free IC50 standardized to molar pIC50)",
            "data_splitting": "Monte Carlo random splitting in CORALSEA (Split-3 selected; 30 active / 30 invisible training / 35 calibration / 23 validation)",
            "percentage_identity": "< 35% overlap across splits ensuring independent validation"
        },
        statistical_validation={
            "selected_model": "Model M3 (Split-3)",
            "r2_calibration": 0.705,
            "q2_calibration": 0.673,
            "mae_calibration": 0.278,
            "r2_validation": 0.733,
            "q2_validation": 0.660,
            "ccc_validation": 0.826,
            "mae_validation": 0.253,
            "iic_validation": 0.506,
            "cii_validation": 0.841,
            "cccp_validation": 0.607,
            "avg_rm2_validation_range": "0.6045-0.6437",
            "y_randomization": "10 trials x 10,000 permutations on active/invisible/calibration sets (Rr2 = 0.0115-0.0654, cRp2 = 0.5135-0.7122); validation set not separately permuted",
            "consensus_scheme": "Exact arithmetic mean across Run-1, Run-2, and Run-3 (Eqs. 10-12)"
        },
        applicability_domain={
            "method": "DefectSMILES rare structural attribute penalty",
            "training_mean_defect": 4.91717,
            "threshold_defect": round(THRESHOLD_DEFECT, 5),
            "threshold_rule": f"DefectSMILES < {THRESHOLD_DEFECT:.5f} (2 x calibration/training mean DefectSMILES)",
            "dataset_coverage": "100/118 (84.75%) overall; 83/95 (87.37%) train+cal; 17/23 (73.91%) validation"
        },
        limitations=[
            f"Applicability Domain: Reliable within training chemical space when DefectSMILES < {THRESHOLD_DEFECT:.5f} (In Domain = Yes); out-of-domain predictions (DefectSMILES >= {THRESHOLD_DEFECT:.5f}) carry elevated uncertainty.",
            "Computational Uncertainty: 2D-QSAR predicts cell-free biochemical inhibitory potency (pIC50) from 2D connectivity only and is a computational hypothesis requiring experimental validation.",
            "License & Archival: Released under MIT License; archival deposit Zenodo DOI: 10.5281/zenodo.24101251."
        ],
        runs=NIK_MODEL_CONFIG,
        samples=NIK_SAMPLES,
    )

@app.get("/api/samples", response_model=List[SampleCompound])
async def get_sample_compounds():
    """Provides curated sample SMILES compounds from the published dataset for 1-click testing."""
    return NIK_SAMPLES

@app.post("/api/canonicalize")
def canonicalize(request: PredictSingleRequest):
    """Converts any input SMILES into standard RDKit Canonical SMILES."""
    smi = request.smiles.strip() if request.smiles else ""
    if not smi:
        return {"canonical_smiles": "", "input_smiles": "", "valid": False}
    can = to_canonical_smiles(smi)
    return {"canonical_smiles": can, "input_smiles": smi, "valid": bool(can)}

@app.post("/api/predict", response_model=PredictResponse)
def predict(request: PredictSingleRequest):
    """
    Main prediction endpoint for a single candidate SMILES string.
    Evaluates across all 3 Monte Carlo runs and returns consensus pIC50, DCW, and Defect(SMILES).
    """
    smiles = request.smiles.strip()
    if not smiles:
        raise HTTPException(status_code=400, detail="SMILES string cannot be empty.")

    props = calculate_physicochemical_properties(smiles)
    if props is None:
        raise HTTPException(
            status_code=400,
            detail=f"Invalid chemical structure: '{smiles}' could not be parsed as a valid SMILES string. Please provide a valid chemical molecule."
        )
    if props.get("molecular_weight", 0) < 150.0:
        mw_val = props["molecular_weight"]
        raise HTTPException(
            status_code=400,
            detail=f"Molecular Weight Error: The entered molecule has a Molecular Weight of {mw_val} g/mol (< 150 g/mol). NIK-Predict is calibrated strictly for small-molecule kinase inhibitors with Molecular Weight ≥ 150 g/mol."
        )

    try:
        raw_res = nik_predictor_instance.predict_batch([smiles])
        return PredictResponse(
            results=raw_res["results"],
            total_elapsed_seconds=raw_res["total_elapsed_seconds"],
        )
    except Exception as e:
        raise HTTPException(status_code=500, detail=f"Prediction error: {str(e)}")

@app.post("/api/predict/batch", response_model=PredictResponse)
def predict_batch(request: PredictBatchRequest):
    """
    Batch prediction endpoint for multiple SMILES strings.
    Evaluates all SMILES in parallel across Run-1, Run-2, and Run-3.
    """
    if not request.smiles_list:
        raise HTTPException(status_code=400, detail="SMILES list cannot be empty.")

    clean_smiles = [s.strip() for s in request.smiles_list if s.strip()]
    if not clean_smiles:
        raise HTTPException(status_code=400, detail="No non-empty SMILES provided.")

    for s in clean_smiles:
        props = calculate_physicochemical_properties(s)
        if props is None:
            raise HTTPException(
                status_code=400,
                detail=f"Invalid chemical structure: '{s}' could not be parsed as a valid SMILES string. All compounds in the batch must be valid chemical molecules."
            )
        if props.get("molecular_weight", 0) < 150.0:
            mw_val = props["molecular_weight"]
            raise HTTPException(
                status_code=400,
                detail=f"Molecular Weight Error: Compound '{s}' has Molecular Weight of {mw_val} g/mol (< 150 g/mol). All compounds must have Molecular Weight ≥ 150 g/mol."
            )

    try:
        raw_res = nik_predictor_instance.predict_batch(clean_smiles)
        return PredictResponse(
            results=raw_res["results"],
            total_elapsed_seconds=raw_res["total_elapsed_seconds"],
        )
    except Exception as e:
        raise HTTPException(status_code=500, detail=f"Batch prediction error: {str(e)}")
