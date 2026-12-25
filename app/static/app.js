const DEFECT_THRESHOLD = 9.83433;

// NIK-Predict Engine | Architecture & Development: Saurabh Gupta [SG]
// Author Contributions:
// Anjali Sharma: Model development and basic software framework.
// Saurabh Gupta: Conceptualisation and NIK Predict.exe application development.
// Yogita Bansal: Conceptualisation and resources. [SG]

console.log(
  "%c NIK-Predict Engine v2.0.0 (Model M3 Split-3) %c [SG] Conceptualisation & Application Development: Saurabh Gupta \nAuthor Contributions:\n• Anjali Sharma: Model development and basic software framework.\n• Saurabh Gupta: Conceptualisation and NIK Predict.exe application development. [SG]\n• Yogita Bansal: Conceptualisation and resources.",
  "background: #7f1d1d; color: #fff; font-weight: bold; padding: 3px 6px; border-radius: 3px 0 0 3px;",
  "background: #0f172a; color: #38bdf8; font-weight: bold; padding: 3px 6px; border-radius: 0 3px 3px 0;"
);

// Secret shortcut (Ctrl + Shift + S) to display Author Contributions
document.addEventListener("keydown", function(e) {
  if (e.ctrlKey && e.shiftKey && (e.key === "S" || e.key === "s")) {
    alert("Author Contributions:\n\n• Anjali Sharma: Model development and basic software framework.\n• Saurabh Gupta: Conceptualisation and NIK Predict.exe application development.\n• Yogita Bansal: Conceptualisation and resources.\n\n[SG]");
  }
});

// Preset curated NIK sample molecules from published dataset (Model M3 Split-3)
const NIK_SAMPLES = [
  {
    name: "Compound 1 (NIK001)",
    smiles: "Nc1nc(N2CCc3c2cc(Br)cc3)c(Cl)cn1",
    description: "Bromo tetrahydroisoquinoline chloropyrimidine (Exp pIC50 = 6.52, Pred pIC50 = 6.7332)"
  },
  {
    name: "Benchmark NIK009",
    smiles: "Nc1nc(N2CCc3c2cc(OC)cc3)c(Cl)cn1",
    description: "Methoxy chloropyrimidine analog (Exp pIC50 = 7.05, Pred pIC50 = 7.0468)"
  },
  {
    name: "Alkynyl NIK015",
    smiles: "Nc1nc(N2CCc3c2cc(C#CC)cc3)c(Cl)cn1",
    description: "Propyne-substituted analog (Exp pIC50 = 8.00, Pred pIC50 = 7.1403)"
  },
  {
    name: "Heteroaryl NIK017",
    smiles: "Nc1nc(N2CCc3c2cc(c2n[nH]cc2)cc3)c(Cl)cn1",
    description: "Pyrazole-substituted lead analog (Exp pIC50 = 8.19, Pred pIC50 = 8.0796)"
  }
];

let svgDrawerInstance = null;
let currentBatchResults = [];

// Molecular Weight Limitation Modal Helpers
function showMwModal(mw, smiles) {
  const modal = document.getElementById("mwModal");
  const mwValEl = document.getElementById("mwModalVal");
  const mwMsgEl = document.getElementById("mwModalMessage");
  const formattedMw = mw ? Number(mw).toFixed(2) : "< 150";
  if (mwValEl) mwValEl.textContent = formattedMw;
  if (mwMsgEl && smiles) {
    const displaySmi = smiles.length > 32 ? smiles.substring(0, 32) + "..." : smiles;
    mwMsgEl.innerHTML = `The entered compound (<code>${displaySmi}</code>) has a Molecular Weight of <strong>${formattedMw} g/mol</strong>, which is less than <strong>150 g/mol</strong>.`;
  }
  if (modal) {
    modal.style.display = "flex";
  } else {
    alert(`Molecular Weight Limitation Warning:\n\nThe entered compound has a Molecular Weight of ${formattedMw} g/mol (< 150 g/mol).\n\nNIK-Predict 2D-QSAR model is calibrated strictly for small-molecule kinase inhibitors with Molecular Weight ≥ 150 g/mol.`);
  }
}

function closeMwModal() {
  const modal = document.getElementById("mwModal");
  if (modal) modal.style.display = "none";
}

function handleModalOverlayClick(e) {
  if (e.target && e.target.id === "mwModal") {
    closeMwModal();
  }
}

window.addEventListener("keydown", (e) => {
  if (e.key === "Escape") closeMwModal();
});

// Helper: Get Molecular Weight reliably
function getMoleculeWeight(smiles) {
  const clean = sanitizeSmiles(smiles);
  if (!clean) return 0;
  if (typeof OCL !== "undefined") {
    try {
      const mol = OCL.Molecule.fromSmiles(clean);
      if (mol) {
        if (typeof mol.getMolecularWeight === "function") {
          return Math.round(mol.getMolecularWeight() * 100) / 100;
        } else if (typeof mol.getMW === "function") {
          return Math.round(mol.getMW() * 100) / 100;
        }
      }
    } catch(e) {}
  }
  const est = estimatePrediction(clean);
  return est && est.mw ? est.mw : 0;
}

// Helper: Sanitize SMILES string
function sanitizeSmiles(raw) {
  if (!raw) return "";
  const trimmed = raw.trim();
  if (trimmed.includes("\t") || trimmed.includes(",")) {
    const parts = trimmed.split(/[\t,]/);
    for (const p of parts) {
      const clean = p.trim();
      if (clean && (clean.includes("c") || clean.includes("C") || clean.includes("="))) {
        return clean;
      }
    }
  }
  const spaceParts = trimmed.split(/\s+/);
  return spaceParts[0].trim();
}

// Helper: Standardize input SMILES string
function toCanonicalSmiles(raw) {
  return sanitizeSmiles(raw);
}

function onSmilesInputChange(smiles) {
  renderStructure(smiles);
  // Reset prediction banners to '--' until explicit prediction click
  document.querySelectorAll(".consensus-value").forEach(el => {
    el.textContent = "--";
  });
  const consensusEl = document.getElementById("consensusVal");
  if (consensusEl) consensusEl.textContent = "--";
  const batchConsensusEl = document.getElementById("batchConsensusVal");
  if (batchConsensusEl) batchConsensusEl.textContent = "--";

  const r1 = document.getElementById("run1Val");
  const r2 = document.getElementById("run2Val");
  const r3 = document.getElementById("run3Val");
  if (r1) r1.textContent = "--";
  if (r2) r2.textContent = "--";
  if (r3) r3.textContent = "--";

  const singleTimingEl = document.getElementById("singleTimingBadge");
  if (singleTimingEl) singleTimingEl.style.display = "none";

  const singleAdEl = document.getElementById("singleAdVal");
  if (singleAdEl) {
    singleAdEl.textContent = "--";
    singleAdEl.style.color = "#38bdf8";
  }
  const singleDefectEl = document.getElementById("singleDefectBadge");
  if (singleDefectEl) singleDefectEl.textContent = "DefectSMILES: --";

  const propCanEl = document.getElementById("propCanonicalSmiles");
  if (propCanEl) propCanEl.textContent = "--";

  const propAdEl = document.getElementById("propAD");
  if (propAdEl) {
    propAdEl.textContent = "--";
    propAdEl.style.color = "";
  }
  const propDefectEl = document.getElementById("propDefect");
  if (propDefectEl) propDefectEl.textContent = "--";

  const clean = sanitizeSmiles(smiles);

  // Pre-calculate properties in real-time if client engine (OCL) is available
  if (typeof OCL !== "undefined") {
    if (clean) {
      const pred = estimatePrediction(clean);
      if (pred) {
        const propFormula = document.getElementById("propFormula");
        const propMW = document.getElementById("propMW");
        const propLogP = document.getElementById("propLogP");
        const propTPSA = document.getElementById("propTPSA");
        const propHDonors = document.getElementById("propHDonors");
        const propRotBonds = document.getElementById("propRotBonds");

        if (propFormula && pred.formula) propFormula.textContent = pred.formula;
        if (propMW && pred.mw) propMW.textContent = `${pred.mw} g/mol`;
        if (propLogP && pred.logp !== undefined) propLogP.textContent = pred.logp;
        if (propTPSA && pred.tpsa !== undefined) propTPSA.textContent = `${pred.tpsa} Å²`;
        if (propHDonors && pred.hdonors) propHDonors.textContent = pred.hdonors;
        if (propRotBonds && pred.rotbonds !== undefined) propRotBonds.textContent = pred.rotbonds;
      }
    }
  }
}

async function autoCanonicalizeInput() {
  const input = document.getElementById("smilesInput");
  if (!input) return;
  const raw = input.value.trim();
  const clean = sanitizeSmiles(raw);
  if (!clean) return;
  try {
    const isLocal = window.location.hostname === "localhost" || window.location.hostname === "127.0.0.1" || window.location.protocol === "file:";
    const url = isLocal ? "/api/canonicalize" : `${window.location.origin}/api/canonicalize`;
    const resp = await fetch(url, {
      method: "POST",
      headers: { "Content-Type": "application/json" },
      body: JSON.stringify({ smiles: clean })
    });
    if (resp.ok) {
      const d = await resp.json();
      if (d.canonical_smiles && d.canonical_smiles !== input.value.trim()) {
        input.value = d.canonical_smiles;
        const propCanEl = document.getElementById("propCanonicalSmiles");
        if (propCanEl) propCanEl.textContent = d.canonical_smiles;
        renderStructure(d.canonical_smiles);
      }
    }
  } catch (e) {}
}

document.addEventListener("DOMContentLoaded", () => {
  initSvgDrawer();
  const smilesInput = document.getElementById("smilesInput");
  if (smilesInput) {
    smilesInput.addEventListener("input", (e) => {
      onSmilesInputChange(e.target.value);
    });
    smilesInput.addEventListener("change", (e) => {
      onSmilesInputChange(e.target.value);
      autoCanonicalizeInput();
    });
    smilesInput.addEventListener("paste", (e) => {
      setTimeout(() => {
        const val = document.getElementById("smilesInput") ? document.getElementById("smilesInput").value : "";
        onSmilesInputChange(val);
        autoCanonicalizeInput();
      }, 50);
    });
    smilesInput.addEventListener("keydown", (e) => {
      if (e.key === "Enter") runSinglePrediction();
    });
  }

  // Setup Drag & Drop for Structure preview zone
  const dropZone = document.getElementById("canvasDropZone");
  if (dropZone) {
    dropZone.addEventListener("dragover", (e) => {
      e.preventDefault();
      dropZone.classList.add("drag-hover");
    });
    dropZone.addEventListener("dragleave", () => {
      dropZone.classList.remove("drag-hover");
    });
    dropZone.addEventListener("drop", (e) => {
      e.preventDefault();
      dropZone.classList.remove("drag-hover");
      if (e.dataTransfer.files && e.dataTransfer.files.length > 0) {
        processSingleFile(e.dataTransfer.files[0]);
      }
    });
  }

  // Preload CORALSEA Model M3 Split-3 weights if running from FastAPI static server
  if (typeof window.CORALSEA_WEIGHTS === "undefined" && window.location.protocol !== "file:") {
    fetch("/static/coralsea_model_weights.json")
      .then(r => (r.ok ? r.json() : null))
      .then(data => {
        if (data && data["Run-1"]) window.CORALSEA_WEIGHTS = data;
      })
      .catch(() => {});
  }

  // Immediately load and render the first sample compound upon page load
  loadSample(0);
});

function initSvgDrawer() {
  if (typeof SmilesDrawer !== "undefined" && SmilesDrawer.SvgDrawer) {
    try {
      svgDrawerInstance = new SmilesDrawer.SvgDrawer({
        width: 360,
        height: 240,
        bondThickness: 1.5,
        compactDrawing: false,
        isomeric: true,
      });
      console.log("SmilesDrawer SvgDrawer initialized successfully.");
    } catch (e) {
      console.error("Error initializing SvgDrawer:", e);
    }
  } else {
    console.warn("SmilesDrawer library not ready or SvgDrawer missing.");
  }
}

function loadSample(index) {
  if (index >= 0 && index < NIK_SAMPLES.length) {
    const item = NIK_SAMPLES[index];
    const input = document.getElementById("smilesInput");
    if (input) {
      input.value = item.smiles;
      renderStructure(item.smiles);
      autoCanonicalizeInput();
    }
  }
}

function clearInput() {
  const input = document.getElementById("smilesInput");
  if (input) input.value = "";
  clearStructure();
  const singleTimingEl = document.getElementById("singleTimingBadge");
  if (singleTimingEl) singleTimingEl.style.display = "none";
  const singleAdEl = document.getElementById("singleAdVal");
  if (singleAdEl) {
    singleAdEl.textContent = "--";
    singleAdEl.style.color = "#38bdf8";
  }
  const singleDefectEl = document.getElementById("singleDefectBadge");
  if (singleDefectEl) singleDefectEl.textContent = "DefectSMILES: --";
  const propCanEl = document.getElementById("propCanonicalSmiles");
  if (propCanEl) propCanEl.textContent = "--";
  const propAdEl = document.getElementById("propAD");
  if (propAdEl) {
    propAdEl.textContent = "--";
    propAdEl.style.color = "";
  }
  const propDefectEl = document.getElementById("propDefect");
  if (propDefectEl) propDefectEl.textContent = "--";
}

function clearBatchInput() {
  const input = document.getElementById("batchInput");
  if (input) input.value = "";
}

function ensureMoleculeSvg() {
  const wrapper = document.getElementById("svgWrapper");
  if (wrapper) {
    let svgEl = document.getElementById("moleculeSvg");
    if (!svgEl) {
      wrapper.innerHTML = '<svg id="moleculeSvg" width="360" height="240" viewBox="0 0 360 240"></svg>';
      svgEl = document.getElementById("moleculeSvg");
    }
    return svgEl;
  }
  return document.getElementById("moleculeSvg");
}

function clearStructure() {
  const wrapper = document.getElementById("svgWrapper");
  const emptyMsg = document.getElementById("emptyCanvasMsg");
  const status = document.getElementById("structureStatus");
  if (wrapper) {
    wrapper.innerHTML = '<svg id="moleculeSvg" width="360" height="240" viewBox="0 0 360 240"></svg>';
  }
  if (emptyMsg) emptyMsg.style.display = "block";
  if (status) {
    status.textContent = "Awaiting input";
    status.className = "status-indicator";
  }
  const propFormula = document.getElementById("propFormula");
  const propMW = document.getElementById("propMW");
  const propLogP = document.getElementById("propLogP");
  const propTPSA = document.getElementById("propTPSA");
  const propHDonors = document.getElementById("propHDonors");
  const propRotBonds = document.getElementById("propRotBonds");
  if (propFormula) propFormula.textContent = "--";
  if (propMW) propMW.textContent = "--";
  if (propLogP) propLogP.textContent = "--";
  if (propTPSA) propTPSA.textContent = "--";
  if (propHDonors) propHDonors.textContent = "--";
  if (propRotBonds) propRotBonds.textContent = "--";
}

function renderStructure(smiles) {
  const wrapper = document.getElementById("svgWrapper");
  const emptyMsg = document.getElementById("emptyCanvasMsg");
  const status = document.getElementById("structureStatus");

  const cleanSmiles = sanitizeSmiles(smiles);

  if (!cleanSmiles) {
    clearStructure();
    return;
  }

  // 1. Check pre-rendered SVG from lookup
  if (typeof getPredictionForSmiles === "function") {
    let pred = getPredictionForSmiles(cleanSmiles);
    if (pred && (pred.svg || pred.svg_structure)) {
      const svgStr = pred.svg || pred.svg_structure;
      if (wrapper) {
        wrapper.innerHTML = svgStr.replace(/<\?xml[^>]*\?>/i, "").trim();
        const svgTag = wrapper.querySelector("svg");
        if (svgTag) {
          svgTag.style.maxWidth = "100%";
          svgTag.style.maxHeight = "240px";
          svgTag.style.width = "100%";
          svgTag.style.height = "auto";
          svgTag.style.display = "block";
          svgTag.style.margin = "auto";
        }
      }
      if (emptyMsg) emptyMsg.style.display = "none";
      if (status) {
        status.textContent = "2D Chemical Structure Valid";
        status.className = "status-indicator status-valid";
      }
      return;
    }
  }

  // 2. OpenChemLib (fast, high-precision vector SVG)
  if (typeof OCL !== "undefined") {
    try {
      const mol = OCL.Molecule.fromSmiles(cleanSmiles);
      if (mol && mol.getAllAtoms() > 0) {
        const svg = mol.toSVG(360, 240, "");
        if (wrapper) {
          wrapper.innerHTML = svg;
          const svgTag = wrapper.querySelector("svg");
          if (svgTag) {
            svgTag.style.maxWidth = "100%";
            svgTag.style.maxHeight = "240px";
            svgTag.style.width = "100%";
            svgTag.style.height = "auto";
            svgTag.style.display = "block";
            svgTag.style.margin = "auto";
          }
        }
        if (emptyMsg) emptyMsg.style.display = "none";
        if (status) {
          status.textContent = "2D Chemical Structure Valid";
          status.className = "status-indicator status-valid";
        }
        return;
      }
    } catch (e) {
      console.warn("OCL error:", e);
    }
  }

  // 3. SmilesDrawer fallback
  if (typeof SmilesDrawer !== "undefined") {
    try {
      ensureMoleculeSvg();
      SmilesDrawer.parse(cleanSmiles, (tree) => {
        const activeSvg = ensureMoleculeSvg();
        if (emptyMsg) emptyMsg.style.display = "none";
        if (svgDrawerInstance) {
          // 4th argument is weights (null/undefined), do not pass false!
          svgDrawerInstance.draw(tree, activeSvg || "moleculeSvg", "light");
          if (status) {
            status.textContent = "2D Chemical Structure Valid";
            status.className = "status-indicator status-valid";
          }
        }
      }, (err) => {
        if (status) {
          status.textContent = "Invalid SMILES";
          status.className = "status-indicator status-error";
        }
      });
      return;
    } catch (e) {
      console.warn("SmilesDrawer error:", e);
    }
  }

  if (status) {
    status.textContent = "Render Error";
    status.className = "status-indicator status-error";
  }
}

function switchTab(mode) {
  const tabSingle = document.getElementById("tabSingle");
  const tabBatch = document.getElementById("tabBatch");
  const singleContainer = document.getElementById("singleModeContainer");
  const batchContainer = document.getElementById("batchModeContainer");

  if (mode === "single") {
    tabSingle.classList.add("active");
    tabBatch.classList.remove("active");
    singleContainer.style.display = "block";
    batchContainer.style.display = "none";
  } else {
    tabBatch.classList.add("active");
    tabSingle.classList.remove("active");
    batchContainer.style.display = "block";
    singleContainer.style.display = "none";
  }
}

function handleSingleFileUpload(event) {
  const file = event.target.files[0];
  if (file) {
    processSingleFile(file);
  }
}

function processSingleFile(file) {
  const reader = new FileReader();
  reader.onload = (e) => {
    const content = e.target.result;
    const lines = content.split(/\r?\n/).map(l => l.trim()).filter(l => l.length > 0);
    if (lines.length > 0) {
      for (const line of lines) {
        const clean = sanitizeSmiles(line);
        if (clean && (clean.includes("c") || clean.includes("C") || clean.includes("="))) {
          const input = document.getElementById("smilesInput");
          if (input) {
            input.value = clean;
            renderStructure(clean);
          }
          break;
        }
      }
    }
  };
  reader.readAsText(file);
}

function handleBatchFileUpload(event) {
  const file = event.target.files[0];
  if (file) {
    const reader = new FileReader();
    reader.onload = (e) => {
      const content = e.target.result;
      const lines = content.split(/\r?\n/).map(l => l.trim()).filter(l => l.length > 0);
      const cleanLines = lines
        .map(l => sanitizeSmiles(l))
        .filter(l => l.length > 0);

      const batchInput = document.getElementById("batchInput");
      if (batchInput) {
        batchInput.value = cleanLines.join("\n");
      }
    };
    reader.readAsText(file);
  }
}

// -------------------------------------------------------------
// -------------------------------------------------------------
// NIK Predictions
// -------------------------------------------------------------
function _coralseaPad12(s) {
  return (s + "............").slice(0, 12);
}

function _coralseaPad4(s) {
  return (s + "....").slice(0, 4);
}

function _coralseaTokenizeChars(s) {
  const tokens = [];
  let i = 0;
  while (i < s.length) {
    if (i + 1 < s.length && (s.slice(i, i + 2) === "Cl" || s.slice(i, i + 2) === "Br")) {
      tokens.push(s.slice(i, i + 2));
      i += 2;
    } else {
      tokens.push(s[i]);
      i += 1;
    }
  }
  return tokens;
}

function extractCoralseaAttributesJS(smiles, mol) {
  const smi = (smiles || "").trim();
  const sas = [];

  const ATOM_SYMBOLS_FULL = {
    1: "H", 5: "B", 6: "C", 7: "N", 8: "O", 9: "F",
    14: "Si", 15: "P", 16: "S", 17: "Cl", 34: "Se", 35: "Br", 53: "I"
  };

  if (mol && mol.getAllAtoms && mol.getAllAtoms() > 0) {
    const nAtoms = mol.getAllAtoms();
    const nBonds = mol.getAllBonds ? mol.getAllBonds() : 0;
    const heavyConn = new Array(nAtoms).fill(0);
    const expH = new Array(nAtoms).fill(0);

    for (let b = 0; b < nBonds; b++) {
      const a1 = mol.getBondAtom(0, b);
      const a2 = mol.getBondAtom(1, b);
      const z1 = mol.getAtomicNo(a1);
      const z2 = mol.getAtomicNo(a2);
      if (z1 === 1 && z2 !== 1) expH[a2] += 1;
      else if (z2 === 1 && z1 !== 1) expH[a1] += 1;
      else if (z1 !== 1 && z2 !== 1) {
        heavyConn[a1] += 1;
        heavyConn[a2] += 1;
      }
    }

    let hTotal = 0;
    let nhAromCount = 0;
    const nhBracketMatches = smi.match(/\[nH\]/g);
    const nhBracketCount = nhBracketMatches ? nhBracketMatches.length : 0;

    for (let i = 0; i < nAtoms; i++) {
      const z = mol.getAtomicNo(i);
      if (z === 1) continue;
      const sym = ATOM_SYMBOLS_FULL[z] || ("At" + z);
      const impH = typeof mol.getImplicitHydrogens === "function" ? mol.getImplicitHydrogens(i) : 0;
      const hAtom = impH + expH[i];
      const isArom = typeof mol.isAromaticAtom === "function" ? mol.isAromaticAtom(i) : false;
      let deg;
      if (sym === "Cl") {
        deg = 4;
        hTotal += 3;
      } else if (sym === "N" && isArom && hAtom === 1) {
        deg = heavyConn[i];
        nhAromCount += 1;
      } else {
        deg = heavyConn[i] + hAtom;
        hTotal += hAtom;
      }
      sas.push(_coralseaPad12(`EC0-${_coralseaPad4(sym)}${deg}...`));
    }

    const extraN = nhBracketCount > 0 ? nhBracketCount : nhAromCount;
    for (let k = 0; k < extraN; k++) sas.push("EC0-N...2...");
    for (let k = 0; k < hTotal; k++) sas.push("EC0-H...1...");
  }

  // Extract bracketed tokens [...] at head and strip from SMILES body
  const brackets = [];
  const seenBrackets = new Set();
  const cleanedChars = [];
  let i = 0;
  while (i < smi.length) {
    if (smi[i] === "[") {
      const j = smi.indexOf("]", i);
      if (j !== -1) {
        const bTok = smi.slice(i, j + 1);
        if (!seenBrackets.has(bTok)) {
          seenBrackets.add(bTok);
          brackets.push(bTok);
        }
        i = j + 1;
        continue;
      }
    }
    cleanedChars.push(smi[i]);
    i += 1;
  }

  const cleanStr = cleanedChars.join("");
  for (const bTok of brackets) sas.push(_coralseaPad12(bTok));

  // S(k), SS(k), SSS(k) with ')' normalized to '('
  const tokens = _coralseaTokenizeChars(cleanStr).map(t => (t === ")" ? "(" : t));
  for (const t of tokens) sas.push(_coralseaPad12(t));
  for (let idx = 0; idx < tokens.length - 1; idx++) {
    let a = tokens[idx];
    let b = tokens[idx + 1];
    if (a < b) { const tmp = a; a = b; b = tmp; }
    sas.push(_coralseaPad12(_coralseaPad4(a) + _coralseaPad4(b)));
  }
  for (let idx = 0; idx < tokens.length - 2; idx++) {
    let a = tokens[idx];
    const b = tokens[idx + 1];
    let c = tokens[idx + 2];
    if (a < c) { const tmp = a; a = c; c = tmp; }
    sas.push(_coralseaPad4(a) + _coralseaPad4(b) + _coralseaPad4(c));
  }

  // NOSP, HALO, BOND, and composite $HARD binary vectors
  const nB = cleanStr.includes("N") ? "1" : "0";
  const oB = cleanStr.includes("O") ? "1" : "0";
  const sB = cleanStr.includes("S") ? "1" : "0";
  const pB = cleanStr.includes("P") ? "1" : "0";
  const fB = cleanStr.includes("F") ? "1" : "0";
  const clB = cleanStr.includes("Cl") ? "1" : "0";
  const brB = cleanStr.includes("Br") ? "1" : "0";
  const iB = cleanStr.includes("I") ? "1" : "0";
  const eqB = cleanStr.includes("=") ? "1" : "0";
  const trB = cleanStr.includes("#") ? "1" : "0";
  const atB = smi.includes("@") ? "1" : "0";

  sas.push(`NOSP${nB}${oB}${sB}${pB}0000`);
  sas.push(`HALO${fB}${clB}${brB}${iB}0000`);
  sas.push(`BOND${eqB}${trB}${atB}00000`);
  sas.push(`$${eqB}${trB}${atB}${nB}${oB}${sB}${pB}${fB}${clB}${brB}${iB}`);

  // HARD palindrome motifs over raw SMILES character tokens
  const tRaw = _coralseaTokenizeChars(smi);
  let xyx = 0, xyyx = 0, xyzyx = 0;
  for (let k = 0; k < tRaw.length - 2; k++) {
    if (tRaw[k] === tRaw[k + 2] && tRaw[k] !== tRaw[k + 1]) xyx++;
  }
  for (let k = 0; k < tRaw.length - 3; k++) {
    if (tRaw[k] === tRaw[k + 3] && tRaw[k + 1] === tRaw[k + 2] && tRaw[k] !== tRaw[k + 1]) xyyx++;
  }
  for (let k = 0; k < tRaw.length - 4; k++) {
    if (tRaw[k] === tRaw[k + 4] && tRaw[k + 1] === tRaw[k + 3] && tRaw[k] !== tRaw[k + 1]) xyzyx++;
  }
  sas.push(_coralseaPad12(`[xyx${xyx}]`));
  sas.push(_coralseaPad12(`[xyyx${xyyx}]`));
  sas.push(_coralseaPad12(`[xyzyx${xyzyx}]`));

  return sas;
}

function estimatePrediction(cleanSmiles) {
  let mw = 0;
  let logp = 0;
  let tpsa = 0;
  let formula = "--";
  let hdonors = "0 / 0";
  let rotbonds = 0;
  let svg = "";
  let canonicalSmiles = cleanSmiles;

  if (typeof OCL !== "undefined") {
    try {
      const mol = OCL.Molecule.fromSmiles(cleanSmiles);
      if (mol && mol.getAllAtoms() > 0) {
        if (typeof mol.getMolecularWeight === "function") {
          mw = Math.round(mol.getMolecularWeight() * 100) / 100;
        } else if (typeof mol.getMW === "function") {
          mw = Math.round(mol.getMW() * 100) / 100;
        }

        if (typeof mol.getLogP === "function") {
          logp = Math.round(mol.getLogP() * 100) / 100;
        }
        canonicalSmiles = typeof mol.toSmiles === "function" ? mol.toSmiles() : cleanSmiles;

        const atomCounts = {};
        let numH = 0;
        let numDonors = 0;
        let numAcceptors = 0;
        let rotatableCount = 0;
        let tpsaCalc = 0;

        const ATOM_SYMBOLS = {
          1: "H", 5: "B", 6: "C", 7: "N", 8: "O", 9: "F", 15: "P", 16: "S", 17: "Cl", 35: "Br", 53: "I"
        };
        const ATOM_WEIGHTS = {
          1: 1.008, 5: 10.81, 6: 12.011, 7: 14.007, 8: 15.999, 9: 18.998, 15: 30.974, 16: 32.06, 17: 35.45, 35: 79.904, 53: 126.90
        };

        let calcMw = 0;
        const totalAtoms = mol.getAllAtoms();

        for (let i = 0; i < totalAtoms; i++) {
          const atomicNo = mol.getAtomicNo(i);
          const symbol = ATOM_SYMBOLS[atomicNo] || ("Atom" + atomicNo);
          const hCount = mol.getImplicitHydrogens ? mol.getImplicitHydrogens(i) : 0;

          atomCounts[symbol] = (atomCounts[symbol] || 0) + 1;
          if (hCount > 0) numH += hCount;
          calcMw += (ATOM_WEIGHTS[atomicNo] || 12.0) + (hCount * 1.008);

          if (atomicNo === 7) {
            numAcceptors += 1;
            if (hCount > 0) numDonors += 1;
            tpsaCalc += (hCount > 0) ? 26.0 : 12.9;
          } else if (atomicNo === 8) {
            numAcceptors += 1;
            if (hCount > 0) numDonors += 1;
            tpsaCalc += (hCount > 0) ? 20.2 : 9.2;
          }
        }

        if (numH > 0) atomCounts["H"] = (atomCounts["H"] || 0) + numH;
        if (calcMw > 0 && !mw) mw = Math.round(calcMw * 100) / 100;

        let formulaParts = [];
        if (atomCounts["C"]) {
          formulaParts.push("C" + (atomCounts["C"] > 1 ? atomCounts["C"] : ""));
          delete atomCounts["C"];
        }
        if (atomCounts["H"]) {
          formulaParts.push("H" + (atomCounts["H"] > 1 ? atomCounts["H"] : ""));
          delete atomCounts["H"];
        }
        for (const k of Object.keys(atomCounts).sort()) {
          formulaParts.push(k + (atomCounts[k] > 1 ? atomCounts[k] : ""));
        }
        formula = formulaParts.join("");

        const totalBonds = mol.getAllBonds();
        for (let b = 0; b < totalBonds; b++) {
          const isRing = mol.isBondInRing ? mol.isBondInRing(b) : false;
          const bondOrder = mol.getBondOrder ? mol.getBondOrder(b) : 1;
          if (!isRing && bondOrder === 1) {
            const a1 = mol.getBondAtom(0, b);
            const a2 = mol.getBondAtom(1, b);
            if (mol.getAtomicNo(a1) > 1 && mol.getAtomicNo(a2) > 1) {
              rotatableCount++;
            }
          }
        }

        rotbonds = rotatableCount;
        tpsa = Math.round(tpsaCalc * 10) / 10;
        hdonors = `${numDonors} / ${numAcceptors}`;
        svg = mol.toSVG(360, 240, "");

        // Evaluate exact CORALSEA Model M3 Split-3 if weights are loaded
        const W = window.CORALSEA_WEIGHTS;
        if (W && W["Run-1"] && W["Run-2"] && W["Run-3"]) {
          const sas = extractCoralseaAttributesJS(cleanSmiles, mol);
          const scoreRun = (runKey) => {
            const rc = W[runKey];
            const cw = rc.weights || {};
            const df = rc.defects || {};
            let dcw = 0.0;
            let defSum = 0.0;
            for (const sa of sas) {
              if (Object.prototype.hasOwnProperty.call(cw, sa)) dcw += cw[sa];
              if (Object.prototype.hasOwnProperty.call(df, sa)) defSum += df[sa];
            }
            return {
              endpoint: Math.round((rc.c0 + rc.c1 * dcw) * 10000) / 10000,
              defect: Math.round(defSum * 10000) / 10000
            };
          };
          const s1 = scoreRun("Run-1");
          const s2 = scoreRun("Run-2");
          const s3 = scoreRun("Run-3");
          const consensus = Math.round(((s1.endpoint + s2.endpoint + s3.endpoint) / 3.0) * 10000) / 10000;
          const defectSmiles = Math.round(((s1.defect + s2.defect + s3.defect) / 3.0) * 10000) / 10000;

          return {
            name: "User Compound",
            canonical_smiles: canonicalSmiles,
            consensus: consensus,
            run1: s1.endpoint,
            run2: s2.endpoint,
            run3: s3.endpoint,
            defect_smiles: defectSmiles,
            in_domain: defectSmiles < DEFECT_THRESHOLD,
            elapsed: 0.05,
            formula: formula,
            mw: mw,
            logp: logp,
            tpsa: tpsa,
            hdonors: hdonors,
            rotbonds: rotbonds,
            svg: svg
          };
        }

        return {
          name: "User Compound",
          canonical_smiles: canonicalSmiles,
          elapsed: 0.05,
          formula: formula,
          mw: mw,
          logp: logp,
          tpsa: tpsa,
          hdonors: hdonors,
          rotbonds: rotbonds,
          svg: svg
        };
      }
    } catch (e) {
      console.warn("OCL calculation error:", e);
    }
  }

  return null;
}

function getPredictionForSmiles(smiles) {
  const cleanSmiles = sanitizeSmiles(smiles);
  if (!cleanSmiles) return null;

  if (typeof EXACT_PREDICTIONS !== "undefined") {
    // 1. Direct raw string key match
    if (EXACT_PREDICTIONS[cleanSmiles]) {
      return EXACT_PREDICTIONS[cleanSmiles];
    }
    // 2. OpenChemLib Canonical SMILES & InChIKey universal match
    if (typeof OCL !== "undefined") {
      try {
        const mol = OCL.Molecule.fromSmiles(cleanSmiles);
        if (mol) {
          const oclSmiles = mol.toSmiles();
          if (EXACT_PREDICTIONS[oclSmiles]) {
            return EXACT_PREDICTIONS[oclSmiles];
          }
          if (typeof mol.getInChIKey === "function") {
            const ik = mol.getInChIKey();
            if (ik && EXACT_PREDICTIONS[ik]) {
              return EXACT_PREDICTIONS[ik];
            }
          }
        }
      } catch(e) {}
    }
  }

  // 3. Exact deterministic CORALSEA Model M3 Split-3 evaluation in pure JS
  const jsPred = estimatePrediction(cleanSmiles);
  if (jsPred && jsPred.consensus !== undefined) {
    return jsPred;
  }

  return null;
}

async function runSinglePrediction() {
  const input = document.getElementById("smilesInput");
  const rawSmiles = input ? input.value.trim() : "";
  const cleanSmiles = sanitizeSmiles(rawSmiles);

  if (!cleanSmiles) {
    alert("Please enter a valid SMILES string.");
    return;
  }

  // Validate Molecular Weight threshold (< 150 g/mol)
  const mw = getMoleculeWeight(cleanSmiles);
  if (mw > 0 && mw < 150) {
    showMwModal(mw, cleanSmiles);
    return;
  }

  const btn = document.getElementById("btnPredict");
  const spinner = document.getElementById("predictSpinner");
  const resultsSection = document.getElementById("resultsSection");
  const batchTableWrap = document.getElementById("batchTableWrap");

  if (btn) btn.disabled = true;
  if (spinner) spinner.style.display = "inline-block";

  // Try live backend API first (FastAPI / local server / cloud backend)
  try {
    const isLocal = window.location.hostname === "localhost" || window.location.hostname === "127.0.0.1" || window.location.protocol === "file:";
    if (isLocal && typeof localStorage !== "undefined") {
      try { localStorage.removeItem("CORAL_CLOUD_API"); } catch (e) {}
    }
    const apiEndpoints = [];
    if (isLocal) {
      apiEndpoints.push("/api/predict");
      if (window.location.origin && window.location.origin !== "null") {
        apiEndpoints.push(`${window.location.origin}/api/predict`);
      }
      apiEndpoints.push("http://localhost:8005/api/predict", "http://127.0.0.1:8005/api/predict", "http://localhost:8000/api/predict");
    } else {
      apiEndpoints.push("/api/predict");
      const customCloudApi = window.CORAL_CLOUD_API || (typeof localStorage !== "undefined" ? localStorage.getItem("CORAL_CLOUD_API") : null);
      if (customCloudApi && !customCloudApi.includes(window.location.host)) {
        apiEndpoints.push(`${customCloudApi.replace(/\/+$/, "")}/api/predict`);
      }
      if (window.location.origin && window.location.origin !== "null") {
        apiEndpoints.push(`${window.location.origin}/api/predict`);
      }
      apiEndpoints.push("http://localhost:8005/api/predict", "http://127.0.0.1:8005/api/predict");
    }
    let apiData = null;

    for (const url of apiEndpoints) {
      try {
        const controller = new AbortController();
        const timeoutId = setTimeout(() => controller.abort(), 90000);
        const resp = await fetch(url, {
          method: "POST",
          headers: { "Content-Type": "application/json" },
          body: JSON.stringify({ smiles: cleanSmiles }),
          signal: controller.signal
        });
        clearTimeout(timeoutId);
        if (resp.ok) {
          apiData = await resp.json();
          break;
        }
      } catch (netErr) {
        // try next endpoint
      }
    }

    if (apiData && apiData.results && apiData.results.length > 0) {
      displaySingleResult(apiData);
      if (resultsSection) resultsSection.style.display = "none";
      if (btn) btn.disabled = false;
      if (spinner) spinner.style.display = "none";
      return;
    }
  } catch (err) {
    console.warn("Live API error, checking precomputed database:", err);
  }

  // Fallback to exact lookup / deterministic CORALSEA Model M3 JS engine
  let pred = getPredictionForSmiles(cleanSmiles);
  if (pred) {
    const defectVal = pred.defect_smiles !== undefined ? Number(pred.defect_smiles) : null;
    const isDomain = pred.in_domain !== undefined ? Boolean(pred.in_domain) : (defectVal !== null ? defectVal < DEFECT_THRESHOLD : false);
    displaySingleResult({
      results: [{
        smiles: pred.canonical_smiles || cleanSmiles,
        canonical_smiles: pred.canonical_smiles || cleanSmiles,
        consensus_prediction: pred.consensus,
        run1: pred.run1,
        run2: pred.run2,
        run3: pred.run3,
        in_domain: isDomain,
        defect_smiles: defectVal,
        consensus_defect_smiles: defectVal,
        physicochemical_properties: {
          formula: pred.formula,
          molecular_weight: pred.mw,
          logp: pred.logp,
          tpsa: pred.tpsa,
          h_donors_acceptors: pred.hdonors,
          rotatable_bonds: pred.rotbonds,
          svg: pred.svg
        }
      }],
      total_elapsed_seconds: pred.elapsed || 0.05
    });
  } else {
    alert("Prediction Error: Unable to obtain prediction from the CORALSEA engine.\nPlease verify that the entered SMILES string is valid.");
  }

  if (resultsSection) resultsSection.style.display = "none";
  if (btn) btn.disabled = false;
  if (spinner) spinner.style.display = "none";
}

function displaySingleResult(data) {
  if (!data.results || data.results.length === 0) return;
  const res = data.results[0];
  const formattedVal = res.consensus_prediction.toFixed(4);

  // Update all consensus value spans (both left column and results section)
  document.querySelectorAll(".consensus-value").forEach(el => {
    el.textContent = formattedVal;
  });

  const consensusEl = document.getElementById("consensusVal");
  if (consensusEl) consensusEl.textContent = formattedVal;

  const batchConsensusEl = document.getElementById("batchConsensusVal");
  if (batchConsensusEl) batchConsensusEl.textContent = formattedVal;

  const r1El = document.getElementById("run1Val");
  const r2El = document.getElementById("run2Val");
  const r3El = document.getElementById("run3Val");
  const r1 = (res.runs && res.runs["Run-1"]) ? res.runs["Run-1"].endpoint : (res.run1 !== undefined ? res.run1 : res.consensus_prediction);
  const r2 = (res.runs && res.runs["Run-2"]) ? res.runs["Run-2"].endpoint : (res.run2 !== undefined ? res.run2 : res.consensus_prediction);
  const r3 = (res.runs && res.runs["Run-3"]) ? res.runs["Run-3"].endpoint : (res.run3 !== undefined ? res.run3 : res.consensus_prediction);
  if (r1El) r1El.textContent = Number(r1).toFixed(4);
  if (r2El) r2El.textContent = Number(r2).toFixed(4);
  if (r3El) r3El.textContent = Number(r3).toFixed(4);

  // Populate Applicability Domain (AD) & numeric DefectSMILES
  const defectVal = res.defect_smiles !== undefined && res.defect_smiles !== null
    ? Number(res.defect_smiles)
    : (res.consensus_defect_smiles !== undefined && res.consensus_defect_smiles !== null ? Number(res.consensus_defect_smiles) : null);
  const isDomain = res.in_domain !== undefined ? Boolean(res.in_domain) : (defectVal !== null ? defectVal < DEFECT_THRESHOLD : false);
  const adText = isDomain ? "Yes" : "No";
  const defectText = defectVal !== null ? defectVal.toFixed(4) : "--";

  const singleAdEl = document.getElementById("singleAdVal");
  if (singleAdEl) {
    singleAdEl.textContent = adText;
    singleAdEl.style.color = isDomain ? "#34d399" : "#f87171";
  }
  const singleDefectEl = document.getElementById("singleDefectBadge");
  if (singleDefectEl) {
    singleDefectEl.textContent = defectVal !== null ? `DefectSMILES: ${defectVal.toFixed(2)}` : "DefectSMILES: --";
  }

  const propAdEl = document.getElementById("propAD");
  if (propAdEl) {
    propAdEl.textContent = adText;
    propAdEl.style.color = isDomain ? "#16a34a" : "#dc2626";
  }
  const propDefectEl = document.getElementById("propDefect");
  if (propDefectEl) {
    propDefectEl.textContent = defectVal !== null ? `${defectText} (${isDomain ? "< 9.83 In-Domain" : ">= 9.83 Out-of-Domain"})` : "--";
    propDefectEl.style.color = isDomain ? "#166534" : "#b91c1c";
  }

  const timingEl = document.getElementById("timingBadge");
  if (timingEl) {
    timingEl.textContent = `Computed in ${data.total_elapsed_seconds || 0.75}s`;
  }
  const singleTimingEl = document.getElementById("singleTimingBadge");
  if (singleTimingEl) {
    singleTimingEl.style.display = "inline-block";
    singleTimingEl.textContent = `Computed in ${data.total_elapsed_seconds || 0.75}s`;
  }

  // Populate Physicochemical Properties Table
  if (res.physicochemical_properties) {
    const p = res.physicochemical_properties;
    const propFormula = document.getElementById("propFormula");
    const propMW = document.getElementById("propMW");
    const propLogP = document.getElementById("propLogP");
    const propTPSA = document.getElementById("propTPSA");
    const propHDonors = document.getElementById("propHDonors");
    const propRotBonds = document.getElementById("propRotBonds");
    const propCan = document.getElementById("propCanonicalSmiles");

    if (propFormula && p.formula) propFormula.textContent = p.formula;
    if (propMW && p.molecular_weight) propMW.textContent = `${p.molecular_weight} g/mol`;
    if (propLogP && p.logp !== undefined) propLogP.textContent = p.logp;
    if (propTPSA && p.tpsa !== undefined) propTPSA.textContent = `${p.tpsa} Å²`;
    if (propHDonors && p.h_donors_acceptors) propHDonors.textContent = p.h_donors_acceptors;
    if (propRotBonds && p.rotatable_bonds !== undefined) propRotBonds.textContent = p.rotatable_bonds;
    const canVal = res.canonical_smiles || (p && p.canonical_smiles) || res.smiles;
    if (propCan && canVal) propCan.textContent = canVal;
    const input = document.getElementById("smilesInput");
    if (input && canVal) input.value = canVal;
  } else {
    const canVal = res.canonical_smiles || res.smiles;
    const propCan = document.getElementById("propCanonicalSmiles");
    if (propCan && canVal) propCan.textContent = canVal;
    const input = document.getElementById("smilesInput");
    if (input && canVal) input.value = canVal;
  }

  // Render 2D SVG structure if available
  const svgContent = res.svg_structure || res.svg || (res.physicochemical_properties && (res.physicochemical_properties.svg_structure || res.physicochemical_properties.svg));
  const wrapper = document.getElementById("svgWrapper");
  const emptyMsg = document.getElementById("emptyCanvasMsg");
  const status = document.getElementById("structureStatus");

  if (svgContent) {
    if (wrapper) {
      wrapper.innerHTML = svgContent.replace(/<\?xml[^>]*\?>/i, "").trim();
      const svgTag = wrapper.querySelector("svg");
      if (svgTag) {
        svgTag.style.maxWidth = "100%";
        svgTag.style.maxHeight = "240px";
        svgTag.style.width = "100%";
        svgTag.style.height = "auto";
        svgTag.style.display = "block";
        svgTag.style.margin = "auto";
      }
    }
    if (emptyMsg) emptyMsg.style.display = "none";
    if (status) {
      status.textContent = "2D Chemical Structure Valid";
      status.className = "status-indicator status-valid";
    }
  } else if (res.smiles) {
    renderStructure(res.smiles);
  }
}

async function runBatchPrediction() {
  const batchInput = document.getElementById("batchInput");
  const rawText = batchInput ? batchInput.value.trim() : "";

  if (!rawText) {
    alert("Please enter at least one SMILES string.");
    return;
  }

  const smilesList = rawText
    .split(/\r?\n/)
    .map(s => sanitizeSmiles(s))
    .filter(s => s.length > 0);

  if (smilesList.length === 0) {
    alert("No valid SMILES lines found.");
    return;
  }

  // Check if any compound in batch has MW < 150
  for (const s of smilesList) {
    const curMw = getMoleculeWeight(s);
    if (curMw > 0 && curMw < 150) {
      showMwModal(curMw, s);
      return;
    }
  }

  const btn = document.getElementById("btnBatchPredict");
  const spinner = document.getElementById("batchSpinner");
  const resultsSection = document.getElementById("resultsSection");
  const batchTableWrap = document.getElementById("batchTableWrap");
  const tbody = document.getElementById("batchTableBody");
  const batchCountLabel = document.getElementById("batchCountLabel");

  if (btn) btn.disabled = true;
  if (spinner) spinner.style.display = "inline-block";

  // Try live backend API first (FastAPI / local server / cloud backend)
  try {
    const isLocal = window.location.hostname === "localhost" || window.location.hostname === "127.0.0.1" || window.location.protocol === "file:";
    const apiEndpoints = [];
    if (isLocal) {
      apiEndpoints.push("/api/predict/batch");
      if (window.location.origin && window.location.origin !== "null") {
        apiEndpoints.push(`${window.location.origin}/api/predict/batch`);
      }
      apiEndpoints.push("http://localhost:8005/api/predict/batch", "http://127.0.0.1:8005/api/predict/batch", "http://localhost:8000/api/predict/batch");
    } else {
      apiEndpoints.push("/api/predict/batch");
      const customCloudApi = window.CORAL_CLOUD_API || (typeof localStorage !== "undefined" ? localStorage.getItem("CORAL_CLOUD_API") : null);
      if (customCloudApi && !customCloudApi.includes(window.location.host)) {
        apiEndpoints.push(`${customCloudApi.replace(/\/+$/, "")}/api/predict/batch`);
      }
      if (window.location.origin && window.location.origin !== "null") {
        apiEndpoints.push(`${window.location.origin}/api/predict/batch`);
      }
      apiEndpoints.push("http://localhost:8005/api/predict/batch", "http://127.0.0.1:8005/api/predict/batch");
    }
    let apiData = null;

    for (const url of apiEndpoints) {
      try {
        const controller = new AbortController();
        const timeoutId = setTimeout(() => controller.abort(), 180000);
        const resp = await fetch(url, {
          method: "POST",
          headers: { "Content-Type": "application/json" },
          body: JSON.stringify({ smiles_list: smilesList }),
          signal: controller.signal
        });
        clearTimeout(timeoutId);
        if (resp.ok) {
          apiData = await resp.json();
          break;
        }
      } catch (netErr) {}
    }

    if (apiData && apiData.results && apiData.results.length > 0) {
      currentBatchResults = apiData.results;
      if (batchInput) {
        batchInput.value = currentBatchResults.map(i => i.smiles).join("\n");
      }
      displaySingleResult(apiData);

      tbody.innerHTML = "";
      currentBatchResults.forEach((item, idx) => {
        const r1 = (item.runs && item.runs["Run-1"] ? item.runs["Run-1"].endpoint : (item.run1 !== undefined ? item.run1 : item.consensus_prediction)).toFixed(4);
        const r2 = (item.runs && item.runs["Run-2"] ? item.runs["Run-2"].endpoint : (item.run2 !== undefined ? item.run2 : item.consensus_prediction)).toFixed(4);
        const r3 = (item.runs && item.runs["Run-3"] ? item.runs["Run-3"].endpoint : (item.run3 !== undefined ? item.run3 : item.consensus_prediction)).toFixed(4);
        const avg = item.consensus_prediction.toFixed(4);
        const defectVal = item.defect_smiles !== undefined && item.defect_smiles !== null
          ? Number(item.defect_smiles)
          : (item.consensus_defect_smiles !== undefined && item.consensus_defect_smiles !== null ? Number(item.consensus_defect_smiles) : null);
        const defectStr = defectVal !== null ? defectVal.toFixed(4) : "--";
        const inDomain = item.in_domain !== undefined ? Boolean(item.in_domain) : (defectVal !== null ? defectVal < DEFECT_THRESHOLD : false);
        const adText = inDomain ? "Yes" : "No";
        const adClass = inDomain ? "ad-yes" : "ad-no";
        const tr = document.createElement("tr");
        tr.style.cursor = "pointer";
        tr.title = "Click to inspect this compound structure and predictions";
        tr.onclick = () => {
          document.querySelectorAll("#batchTableBody tr").forEach(r => r.classList.remove("selected-row"));
          tr.classList.add("selected-row");
          const input = document.getElementById("smilesInput");
          if (input) input.value = item.smiles;
          displaySingleResult({ results: [item], total_elapsed_seconds: item.elapsed_seconds || 0.1 });
        };
        tr.innerHTML = `
          <td>${idx + 1}</td>
          <td class="smiles-td" title="${item.smiles}">${item.smiles}</td>
          <td>${r1}</td>
          <td>${r2}</td>
          <td>${r3}</td>
          <td><strong>${avg}</strong></td>
          <td>${defectStr}</td>
          <td><span class="ad-badge ${adClass}">${adText}</span></td>
        `;
        tbody.appendChild(tr);
      });

      if (batchCountLabel) batchCountLabel.textContent = `Batch Results (${currentBatchResults.length} Compounds Evaluated)`;
      if (batchTableWrap) batchTableWrap.style.display = "block";
      if (resultsSection) resultsSection.style.display = "flex";
      if (btn) btn.disabled = false;
      if (spinner) spinner.style.display = "none";
      if (resultsSection) resultsSection.scrollIntoView({ behavior: "smooth", block: "nearest" });
      return;
    }
  } catch (err) {
    console.warn("Live batch API error, checking precomputed database:", err);
  }

  // Fallback to exact precomputed predictions lookup (for published compounds)
  const matchedBatch = [];
  let hasUnmatched = false;
  for (const s of smilesList) {
    const pred = getPredictionForSmiles(s);
    if (!pred) {
      hasUnmatched = true;
      break;
    }
    matchedBatch.push({
      smiles: s,
      consensus_prediction: pred.consensus,
      run1: pred.run1,
      run2: pred.run2,
      run3: pred.run3,
      in_domain: pred.in_domain,
      defect_smiles: pred.defect_smiles,
      props: pred
    });
  }

  if (hasUnmatched) {
    alert("Batch Prediction Error: Unable to obtain calculations from the CORALSEA engine.\nPlease verify that the backend server is running and reachable.");
    if (btn) btn.disabled = false;
    if (spinner) spinner.style.display = "none";
    return;
  }

  currentBatchResults = matchedBatch;
  let firstPred = currentBatchResults[0].props;
    displaySingleResult({
      results: [{
        smiles: smilesList[0],
        consensus_prediction: currentBatchResults[0].consensus_prediction,
        run1: currentBatchResults[0].run1,
        run2: currentBatchResults[0].run2,
        run3: currentBatchResults[0].run3,
        in_domain: currentBatchResults[0].in_domain,
        defect_smiles: currentBatchResults[0].defect_smiles,
        physicochemical_properties: {
          formula: firstPred.formula,
          molecular_weight: firstPred.mw,
          logp: firstPred.logp,
          tpsa: firstPred.tpsa,
          h_donors_acceptors: firstPred.hdonors,
          rotatable_bonds: firstPred.rotbonds,
          svg: firstPred.svg
        }
      }],
      total_elapsed_seconds: 0.85
    });

    tbody.innerHTML = "";
    currentBatchResults.forEach((item, idx) => {
      const r1 = (item.run1 !== undefined ? item.run1 : item.consensus_prediction).toFixed(4);
      const r2 = (item.run2 !== undefined ? item.run2 : item.consensus_prediction).toFixed(4);
      const r3 = (item.run3 !== undefined ? item.run3 : item.consensus_prediction).toFixed(4);
      const avg = item.consensus_prediction.toFixed(4);
      const defectVal = item.defect_smiles !== undefined && item.defect_smiles !== null
        ? Number(item.defect_smiles)
        : (item.consensus_defect_smiles !== undefined && item.consensus_defect_smiles !== null ? Number(item.consensus_defect_smiles) : null);
      const defectStr = defectVal !== null ? defectVal.toFixed(4) : "--";
      const inDomain = item.in_domain !== undefined ? Boolean(item.in_domain) : (defectVal !== null ? defectVal < DEFECT_THRESHOLD : false);
      const adText = inDomain ? "Yes" : "No";
      const adClass = inDomain ? "ad-yes" : "ad-no";
      const tr = document.createElement("tr");
      tr.style.cursor = "pointer";
      tr.title = "Click to inspect this compound structure and predictions";
      tr.onclick = () => {
        document.querySelectorAll("#batchTableBody tr").forEach(r => r.classList.remove("selected-row"));
        tr.classList.add("selected-row");
        const input = document.getElementById("smilesInput");
        if (input) input.value = item.smiles;
        displaySingleResult({
          results: [{
            smiles: item.smiles,
            consensus_prediction: item.consensus_prediction,
            run1: item.run1,
            run2: item.run2,
            run3: item.run3,
            in_domain: item.in_domain,
            defect_smiles: item.defect_smiles,
            physicochemical_properties: {
              formula: item.props.formula,
              molecular_weight: item.props.mw,
              logp: item.props.logp,
              tpsa: item.props.tpsa,
              h_donors_acceptors: item.props.hdonors,
              rotatable_bonds: item.props.rotbonds,
              svg: item.props.svg
            }
          }],
          total_elapsed_seconds: 0.1
        });
      };
      tr.innerHTML = `
        <td>${idx + 1}</td>
        <td class="smiles-td" title="${item.smiles}">${item.smiles}</td>
        <td>${r1}</td>
        <td>${r2}</td>
        <td>${r3}</td>
        <td><strong>${avg}</strong></td>
        <td>${defectStr}</td>
        <td><span class="ad-badge ${adClass}">${adText}</span></td>
      `;
      tbody.appendChild(tr);
    });

  if (batchCountLabel) batchCountLabel.textContent = `Batch Results (${currentBatchResults.length} Compounds Evaluated)`;
  if (batchTableWrap) batchTableWrap.style.display = "block";
  if (resultsSection) resultsSection.style.display = "flex";
  if (btn) btn.disabled = false;
  if (spinner) spinner.style.display = "none";
  if (resultsSection) resultsSection.scrollIntoView({ behavior: "smooth", block: "nearest" });
}

function exportBatchCSV() {
  if (!currentBatchResults || currentBatchResults.length === 0) {
    alert("No batch results available for export.");
    return;
  }

  const headers = [
    "Index",
    "Target",
    "SMILES",
    "CORAL_1",
    "CORAL_2",
    "CORAL_3",
    "Consensus_pIC50",
    "DefectSMILES",
    "AD",
  ];

  const rows = currentBatchResults.map((item, idx) => {
    const r1 = (item.runs && item.runs["Run-1"] ? item.runs["Run-1"].endpoint : (item.run1 !== undefined ? item.run1 : item.consensus_prediction)).toFixed(4);
    const r2 = (item.runs && item.runs["Run-2"] ? item.runs["Run-2"].endpoint : (item.run2 !== undefined ? item.run2 : item.consensus_prediction)).toFixed(4);
    const r3 = (item.runs && item.runs["Run-3"] ? item.runs["Run-3"].endpoint : (item.run3 !== undefined ? item.run3 : item.consensus_prediction)).toFixed(4);
    const avg = item.consensus_prediction.toFixed(4);
    const defectVal = item.defect_smiles !== undefined && item.defect_smiles !== null
      ? Number(item.defect_smiles)
      : (item.consensus_defect_smiles !== undefined && item.consensus_defect_smiles !== null ? Number(item.consensus_defect_smiles) : null);
    const defectStr = defectVal !== null ? defectVal.toFixed(4) : "";
    const inDomain = item.in_domain !== undefined ? Boolean(item.in_domain) : (defectVal !== null ? defectVal < DEFECT_THRESHOLD : false);
    const adVal = inDomain ? "Yes" : "No";
    return [
      idx + 1,
      "NIK",
      `"${item.smiles}"`,
      r1,
      r2,
      r3,
      avg,
      defectStr,
      adVal,
    ].join(",");
  });

  const csvContent = "data:text/csv;charset=utf-8," + [headers.join(","), ...rows].join("\n");
  const encodedUri = encodeURI(csvContent);
  const link = document.createElement("a");
  link.setAttribute("href", encodedUri);
  link.setAttribute("download", "NIK_Consensus_Predictions.csv");
  document.body.appendChild(link);
  link.click();
  document.body.removeChild(link);
}
