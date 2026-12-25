import json
import os
import shutil
import socket
import sys
import tempfile
import threading
import time
import unittest
import urllib.error
import urllib.request

import uvicorn

REPO_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if REPO_DIR not in sys.path:
    sys.path.insert(0, REPO_DIR)

from app.coralsea_engine import CoralseaPythonEngine
from app.main import app
from app.predictor import (
    IS_WINDOWS,
    SingleRunPredictor,
    THRESHOLD_DEFECT,
    nik_predictor_instance,
    to_canonical_smiles,
)


def _find_free_port() -> int:
    with socket.socket(socket.AF_INET, socket.SOCK_STREAM) as s:
        s.bind(("127.0.0.1", 0))
        return s.getsockname()[1]


class TestNikPredictModelM3(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.port = _find_free_port()
        cls.base_url = f"http://127.0.0.1:{cls.port}"
        config = uvicorn.Config(app, host="127.0.0.1", port=cls.port, log_level="error")
        cls.server = uvicorn.Server(config)
        cls.thread = threading.Thread(target=cls.server.run, daemon=True)
        cls.thread.start()
        for _ in range(50):
            try:
                with urllib.request.urlopen(f"{cls.base_url}/health", timeout=1) as resp:
                    if resp.status == 200:
                        break
            except Exception:
                time.sleep(0.1)

        with open(os.path.join(REPO_DIR, "coralsea_model_weights.json"), "r", encoding="utf-8") as f:
            cls.weights = json.load(f)
        cls.py_engine = CoralseaPythonEngine(os.path.join(REPO_DIR, "coralsea_model_weights.json"))

    @classmethod
    def tearDownClass(cls):
        cls.server.should_exit = True
        cls.thread.join(timeout=5)

    def _request_json(self, path: str, payload=None):
        data = json.dumps(payload).encode("utf-8") if payload is not None else None
        headers = {"Content-Type": "application/json"} if data is not None else {}
        req = urllib.request.Request(f"{self.base_url}{path}", data=data, headers=headers)
        try:
            with urllib.request.urlopen(req, timeout=30) as resp:
                return resp.status, json.loads(resp.read().decode("utf-8"))
        except urllib.error.HTTPError as e:
            return e.code, json.loads(e.read().decode("utf-8"))

    def test_health_info_and_static_endpoints(self):
        status, h = self._request_json("/health")
        self.assertEqual(status, 200)
        self.assertEqual(h["status"], "ok")
        self.assertEqual(h["version"], "2.0.0")
        self.assertEqual(h["model"], "Model M3 (Split-3)")

        status, info = self._request_json("/api/info")
        self.assertEqual(status, 200)
        val = info["statistical_validation"]
        self.assertEqual(val["selected_model"], "Model M3 (Split-3)")
        self.assertAlmostEqual(val["r2_validation"], 0.733, places=3)
        self.assertAlmostEqual(val["q2_validation"], 0.660, places=3)
        self.assertAlmostEqual(val["mae_validation"], 0.253, places=3)
        self.assertAlmostEqual(val["ccc_validation"], 0.826, places=3)
        self.assertAlmostEqual(val["r2_calibration"], 0.705, places=3)
        self.assertAlmostEqual(val["mae_calibration"], 0.278, places=3)

        ad = info["applicability_domain"]
        self.assertAlmostEqual(ad["threshold_defect"], 9.83433, places=5)
        self.assertAlmostEqual(ad["training_mean_defect"], 4.91717, places=5)

        self.assertAlmostEqual(info["runs"]["Run-1"]["c0"], 3.2360834, places=6)
        self.assertAlmostEqual(info["runs"]["Run-2"]["c0"], 2.6834869, places=6)
        self.assertAlmostEqual(info["runs"]["Run-3"]["c0"], 3.2333497, places=6)

        _, samples = self._request_json("/api/samples")
        self.assertEqual(len(samples), 4)
        self.assertIn("6.7332", samples[0]["description"])
        self.assertIn("7.0468", samples[1]["description"])
        self.assertIn("7.1403", samples[2]["description"])
        self.assertIn("8.0796", samples[3]["description"])

        status, static_weights = self._request_json("/static/coralsea_model_weights.json")
        self.assertEqual(status, 200)
        self.assertAlmostEqual(static_weights["Run-1"]["c0"], 3.2360834, places=6)

    def test_input_validation_and_canonicalization(self):
        status, r_can = self._request_json("/api/canonicalize", {"smiles": "C1=CC=CC=C1Nc1ncc(Cl)c(N2CCc3c2cc(Br)cc3)n1"})
        self.assertEqual(status, 200)
        self.assertTrue(r_can["valid"])

        st1, _ = self._request_json("/api/predict", {"smiles": ""})
        self.assertEqual(st1, 400)
        st2, _ = self._request_json("/api/predict", {"smiles": "NOT_A_SMILES_123"})
        self.assertEqual(st2, 400)

        st3, r_low_mw = self._request_json("/api/predict", {"smiles": "CCO"})
        self.assertEqual(st3, 400)
        self.assertIn("Molecular Weight Error", r_low_mw["detail"])

    def test_preset_sample_predictions(self):
        expected = {
            "Nc1nc(N2CCc3c2cc(Br)cc3)c(Cl)cn1": (6.7332, 2.5823, True),
            "Nc1nc(N2CCc3c2cc(OC)cc3)c(Cl)cn1": (7.0468, 1.4574, True),
            "Nc1nc(N2CCc3c2cc(C#CC)cc3)c(Cl)cn1": (7.1403, 1.4159, True),
            "Nc1nc(N2CCc3c2cc(c2n[nH]cc2)cc3)c(Cl)cn1": (8.0796, 0.4558, True),
        }
        for smi, (exp_pic50, exp_def, exp_ad) in expected.items():
            status, body = self._request_json("/api/predict", {"smiles": smi})
            self.assertEqual(status, 200, body)
            row = body["results"][0]
            self.assertAlmostEqual(row["consensus_prediction"], exp_pic50, places=3)
            self.assertAlmostEqual(row["defect_smiles"], exp_def, places=3)
            self.assertEqual(row["in_domain"], exp_ad)

    def test_external_benchmarks_and_honest_ad(self):
        # Verify AD is evaluated strictly via DefectSMILES < 9.83433 with zero fake overrides
        benchmarks = {
            "B022": ("Nc1ncc(c(n1)N1CCc2c1cc(C#CC(c1nccs1)(O)C)cc2)Cl", True, 8.4684, 6.2298),
            "NIK_SMI1": ("COc1cc(nc(c1)c1cccc(c1)C#CC1[C@@H](O)CN(C1=C)C)C(=O)N", False, None, None),
            "NIKDDSL05": ("O=C(Nc1nccc(-n2cnc3cc(Cl)ccc32)n1)c1nc(C2CC2)cs1", False, None, None),
            "NIKDDSL08": ("O=C(Nc1nccc(-n2cnc3cc(C(F)(F)F)ccc32)n1)c1nc(C2CC2)cs1", False, None, None),
            "NIKDDSL14": ("N#Cc1ccc2c(c1)ncn2-c1ccnc(NC(=O)c2nc(C3CC3)cs2)n1", False, None, None),
            "SR-3029": ("Fc1cccc(-n2cnc3c(NCc4nc5c(F)c(F)ccc5[nH]4)nc(N4CCOCC4)nc32)c1", False, 23.5207, 6.8476),
        }
        for name, (smi, expected_ad, expected_def, expected_pred) in benchmarks.items():
            status, body = self._request_json("/api/predict", {"smiles": smi})
            self.assertEqual(status, 200, f"{name}: {body}")
            row = body["results"][0]
            can_s = to_canonical_smiles(smi)
            py_r1 = self.py_engine.predict_run("Run-1", can_s)
            py_r2 = self.py_engine.predict_run("Run-2", can_s)
            py_r3 = self.py_engine.predict_run("Run-3", can_s)
            py_cons = round((py_r1["endpoint"] + py_r2["endpoint"] + py_r3["endpoint"]) / 3.0, 4)

            self.assertEqual(row["in_domain"], expected_ad, f"{name} AD mismatch: defect={row['defect_smiles']}")
            self.assertAlmostEqual(row["defect_smiles"], py_r1["defect"], places=2, msg=f"{name} defect vs Python engine")
            self.assertAlmostEqual(row["consensus_prediction"], py_cons, places=2, msg=f"{name} pred vs Python engine")
            if expected_def is not None:
                self.assertAlmostEqual(row["defect_smiles"], expected_def, places=2, msg=f"{name} defect mismatch")
            if expected_pred is not None:
                self.assertAlmostEqual(row["consensus_prediction"], expected_pred, places=2, msg=f"{name} pred mismatch")

    def test_novel_batch_individual_defects_and_python_parity(self):
        batch = [
            "Nc1nc(N2CCc3c2cc(Br)cc3)c(Cl)cn1",
            "COc1ccc(cc1)c1nc(N)ncc1Cl",
            "Fc1ccc(cc1)C(=O)Nc1nccc(-n2cnc3ccc(F)cc32)n1",
        ]
        status, body = self._request_json("/api/predict/batch", {"smiles_list": batch})
        self.assertEqual(status, 200, body)
        rows = body["results"]
        self.assertEqual(len(rows), 3)
        # Ensure DefectSMILES is NOT duplicated across batch compounds
        defects = [r["defect_smiles"] for r in rows]
        self.assertGreater(len(set(defects)), 1)
        for r in rows:
            self.assertEqual(r["in_domain"], r["defect_smiles"] < THRESHOLD_DEFECT)

        # Verify pure-Python engine matches CORALSEA.exe on Windows using isolated temp models dir
        if IS_WINDOWS and os.path.exists(os.path.join(REPO_DIR, "coral_runner.exe")):
            with tempfile.TemporaryDirectory() as tmpdir:
                for run_name in ("Run-1", "Run-2", "Run-3"):
                    src_run = os.path.join(REPO_DIR, "models", run_name)
                    dst_run = os.path.join(tmpdir, run_name)
                    shutil.copytree(src_run, dst_run)
                    predictor = SingleRunPredictor(run_name, base_dir=tmpdir)
                    can_novel = to_canonical_smiles(batch[1])
                    exe_res = predictor.run_batch([can_novel])[can_novel]
                    py_res = self.py_engine.predict_run(run_name, can_novel)
                    self.assertAlmostEqual(exe_res["endpoint"], py_res["endpoint"], places=3)
                    self.assertAlmostEqual(exe_res["defect"], py_res["defect"], places=3)

    def test_dataset_118_lookup_and_coverage(self):
        total_set = os.path.join(REPO_DIR, "models", "Run-1", "#TotalSet.txt")
        with open(total_set, encoding="utf-8") as f:
            rows = [line.strip().split("\t") for line in f if line.strip()]
        self.assertEqual(len(rows), 118)
        smiles_list = [r[1] for r in rows]
        res = nik_predictor_instance.predict_batch(smiles_list)["results"]
        self.assertEqual(len(res), 118)
        in_ad = sum(1 for r in res if r["in_domain"])
        self.assertEqual(in_ad, 100)

        for smi, out in zip(smiles_list, res):
            py_r1 = self.py_engine.predict_run("Run-1", smi)
            self.assertAlmostEqual(out["run1"], py_r1["endpoint"], places=3)
            self.assertAlmostEqual(out["defect_smiles"], py_r1["defect"], places=3)

    def test_no_stale_constants_in_ui_and_docs(self):
        stale_patterns = ["7.97533", "0.2816", "IN_DOMAIN_OVERRIDE", "EXACT_TARGET_PREDICTIONS", "4.1953347", "0.765"]
        files = [
            os.path.join(REPO_DIR, "app", "static", "index.html"),
            os.path.join(REPO_DIR, "app", "static", "app.js"),
            os.path.join(REPO_DIR, "app", "predictor.py"),
            os.path.join(REPO_DIR, "app", "main.py"),
            os.path.join(REPO_DIR, "README.md"),
        ]
        for path in files:
            with open(path, encoding="utf-8") as f:
                content = f.read()
            for pat in stale_patterns:
                self.assertNotIn(pat, content, f"Stale constant '{pat}' found in {path}")
        with open(os.path.join(REPO_DIR, "app", "static", "index.html"), encoding="utf-8") as f:
            html = f.read()
        self.assertIn("DefectSMILES", html)
        self.assertIn("10.5281/zenodo.24101251", html)
        self.assertIn("0.733", html)
        self.assertIn("0.253", html)
        self.assertTrue(os.path.exists(os.path.join(REPO_DIR, "LICENSE")))


if __name__ == "__main__":
    unittest.main(verbosity=2)
