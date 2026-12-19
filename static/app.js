/* ═══════════════════════════════════════════════════════
   IntelligentLigPrep — frontend
   API calls, structural-QC tables, state selector,
   2D/3D viewers, similar ligands, collapsible sections,
   downloads
   ═══════════════════════════════════════════════════════ */
"use strict";

let _result = null;                        // current analysis result
const $ = id => document.getElementById(id);
const show = id => { const e = $(id); if (e) e.style.display = ""; };
const hide = id => { const e = $(id); if (e) e.style.display = "none"; };
const esc = s => String(s ?? "").replace(/[&<>"']/g, c => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;" }[c]));

// ── Collapsible result sections ───────────────────────────
function toggleSection(id, headerEl) {
  const body = $(id);
  if (!body) return;
  const collapsed = body.classList.toggle("collapsed");
  if (headerEl) headerEl.classList.toggle("is-collapsed", collapsed);
}

// ── Input helpers ─────────────────────────────────────────
function setExample(id) {
  $("chembl_input").value = id;
  $("smiles_input").value = "";
  $("clear-btn").style.display = "block";
  $("chembl_input").focus();
}
function clearInput() {
  $("chembl_input").value = "";
  $("smiles_input").value = "";
  $("clear-btn").style.display = "none";
  $("chembl_input").focus();
}
function hideError() { hide("error-panel"); }
function showError(title, msg) {
  $("error-title").textContent = title;
  $("error-msg").textContent = msg;
  show("error-panel");
  $("error-panel").scrollIntoView({ behavior: "smooth", block: "nearest" });
}
$("chembl_input").addEventListener("input", function () {
  $("clear-btn").style.display = this.value ? "block" : "none";
});
["chembl_input", "smiles_input"].forEach(id =>
  $(id).addEventListener("keydown", e => { if (e.key === "Enter") runAnalysis(); }));

// ── Loading animation ─────────────────────────────────────
const LS_IDS = ["ls1", "ls2", "ls3", "ls4", "ls5", "ls6"];
let _stepTimer = null;
function startLoading() {
  LS_IDS.forEach(id => { $(id).className = "load-step"; });
  $(LS_IDS[0]).className = "load-step active";
  let cur = 0;
  _stepTimer = setInterval(() => {
    if (cur < LS_IDS.length - 1) {
      $(LS_IDS[cur]).className = "load-step done";
      cur++;
      $(LS_IDS[cur]).className = "load-step active";
    }
  }, 1400);
}
function stopLoading() {
  clearInterval(_stepTimer);
  LS_IDS.forEach(id => { $(id).className = "load-step done"; });
}

// ══════════════════════════════════════════════════════════
// ANALYSIS
// ══════════════════════════════════════════════════════════
async function runAnalysis() {
  const cid = ($("chembl_input").value || "").trim();
  const smi = ($("smiles_input").value || "").trim();
  if (!cid && !smi) { showError("Input required", "Enter a ChEMBL ID (e.g. CHEMBL25) or a SMILES string."); return; }
  const ph = parseFloat($("opt-ph").value);
  if (!(ph >= 0 && ph <= 14)) { showError("Invalid pH", "pH must be a number between 0 and 14."); return; }

  hide("results-panel"); hide("error-panel"); show("loading-panel");
  $("analyze-btn").disabled = true;
  startLoading();
  const body = {
    chembl_id: smi ? "" : cid, smiles: smi,
    options: { ph, tautomer: $("opt-tautomer").value, protomer: $("opt-protomer").value, stereo: $("opt-stereo").value },
  };
  try {
    const resp = await fetch("/analyze", { method: "POST", headers: { "Content-Type": "application/json" }, body: JSON.stringify(body) });
    let data = null;
    try { data = await resp.json(); } catch (_) { /* non-JSON error page */ }
    if (!resp.ok) throw new Error((data && data.error) || `Server error (${resp.status})`);
    stopLoading(); hide("loading-panel");
    _result = data;
    renderAll(data);
    show("results-panel");
    setTimeout(() => $("results-panel").scrollIntoView({ behavior: "smooth", block: "start" }), 80);
  } catch (err) {
    stopLoading(); hide("loading-panel");
    showError("Preparation failed", err.message);
  } finally {
    $("analyze-btn").disabled = false;
  }
}

// ══════════════════════════════════════════════════════════
// RENDERING
// ══════════════════════════════════════════════════════════
const STATUSES = ["pass", "warn", "fail", "info", "not_assessed"];
function chips(sum) {
  return STATUSES.filter(k => sum[k]).map(k => `<span class="qchip ${k}">${sum[k]} ${k.replace("_", " ")}</span>`).join("");
}
function qcTable(rows) {
  let g = "", h = "";
  for (const c of rows || []) {
    if (c.group !== g) { g = c.group; h += `<tr class="grp"><td colspan="3">${esc(g)}</td></tr>`; }
    h += `<tr><td class="st ${esc(c.status)}">${esc(c.status.replace("_", " "))}</td><td>${esc(c.label)}</td>` +
         `<td>${esc(c.value)}${c.detail ? `<div class="small">${esc(c.detail)}</div>` : ""}</td></tr>`;
  }
  return h;
}

function renderAll(d) {
  renderHeader(d);
  $("qc-mol").innerHTML = qcTable(d.molecule_qc);
  renderStates(d);
  renderDescriptors(d);
  renderSimilarLigands(d);
  renderIdentifiers(d);
  render2D(d.svg_2d);
  // 3D tabs are rebuilt on demand; start on the 2D tab
  const first = document.querySelector(".vtab");
  switchViewer("2d", first);
}

function renderHeader(d) {
  const isChembl = !!d.chembl_id;
  $("res-id-label").textContent = isChembl ? "ChEMBL ID" : "INPUT";
  $("res-chembl-id").textContent = isChembl ? d.chembl_id : "SMILES";
  const name = isChembl && d.meta ? (d.meta.pref_name || d.chembl_id) : "Compound from SMILES";
  $("res-name").textContent = name;
  $("res-formula").textContent = (d.descriptors && d.descriptors.Formula) || "—";
  const flags = [];
  const std = d.standardisation || {};
  if (std.removed_fragments && std.removed_fragments.length) flags.push(`salt/fragment removed: ${std.removed_fragments.join(", ")}`);
  if (std.neutralised) flags.push("neutralised");
  flags.push(`${d.states.length} state${d.states.length === 1 ? "" : "s"} prepared`);
  if (d.truncated_states) flags.push("state list truncated");
  $("res-meta-flags").innerHTML = flags.map(f => `<span class="meta-flag">${esc(f)}</span>`).join("");
  const total = { pass: 0, warn: 0, fail: 0, info: 0, not_assessed: 0 };
  const add = s => { for (const k in s) total[k] = (total[k] || 0) + s[k]; };
  add(d.molecule_qc_summary); d.states.forEach(s => add(s.qc_summary));
  $("res-summary").innerHTML = chips(total) + (d.warnings && d.warnings.length
    ? ` <span class="small" style="align-self:center">${d.warnings.map(esc).join(" · ")}</span>` : "");
}

function renderStates(d) {
  const sel = $("state-select");
  sel.innerHTML = d.states.map((s, i) =>
    `<option value="${i}">${esc(s.label)} (charge ${s.net_charge >= 0 ? "+" : ""}${s.net_charge})</option>`).join("");
  sel.onchange = () => { showState(+sel.value); };
  showState(0);
}
function curState() { return _result.states[+$("state-select").value || 0]; }
function showState(i) {
  const s = _result.states[i];
  $("state-info").textContent = `${s.forcefield} energy ${s.energy_kcal_mol} kcal/mol · ${s.smiles}`;
  $("state-summary").innerHTML = chips(s.qc_summary) +
    (s.warnings && s.warnings.length ? ` <span class="small" style="align-self:center">${s.warnings.map(esc).join(" · ")}</span>` : "");
  $("qc-state").innerHTML = qcTable(s.qc);
  // refresh whichever 3D pane is visible
  const active = document.querySelector(".view-pane.active");
  if (active && active.id !== "view-2d") switchViewer(active.id.replace("view-", ""), null);
}

function renderDescriptors(d) {
  const desc = d.descriptors || {};
  const units = { MW: "Da", LogP: "", TPSA: "Å²", MolRefractivity: "" };
  const skip = new Set(["Formula", "ExactMW"]);
  $("features-grid").innerHTML = Object.entries(desc).filter(([k]) => !skip.has(k)).map(([k, v]) => `
    <div class="feat-card">
      <div class="feat-label">${esc(k)}</div>
      <div class="feat-value">${v === null ? "n/a" : esc(v)}<span class="feat-unit"> ${units[k] || ""}</span></div>
    </div>`).join("");
  $("rules-table").innerHTML = "<tr class='grp'><td>Rule</td><td>Violations</td><td>Detail</td></tr>" +
    (d.rules || []).map(r => `<tr><td>${esc(r.rule)}</td><td>${esc(r.violations)}</td><td>${esc(r.detail)}${r.note ? `<div class="small">${esc(r.note)}</div>` : ""}</td></tr>`).join("");
  const p = d.pains || {};
  $("pains-line").textContent = p.available
    ? `PAINS alerts (Baell & Holloway, A/B/C): ${p.n_alerts}${p.alerts && p.alerts.length ? " — " + p.alerts.join(", ") : ""}`
    : "PAINS catalogue unavailable (not assessed).";
}

function render2D(svg) {
  $("svg2d-container").innerHTML = svg
    ? svg
    : `<p style="padding:48px;color:#666;text-align:center;font-size:13px">2D structure unavailable</p>`;
}

// ── 3D viewers ────────────────────────────────────────────
function init3D(containerId, pdbData, bg) {
  const el = $(containerId);
  if (!el) return;
  el.innerHTML = "";
  if (!pdbData) { el.innerHTML = `<div style="color:#aaa;padding:40px;text-align:center">No 3D data</div>`; return; }
  if (!window.$3Dmol) { el.innerHTML = `<div style="color:#aaa;padding:40px;text-align:center">3D viewer unavailable (3Dmol.js could not be loaded). Use the downloads.</div>`; return; }
  try {
    const viewer = $3Dmol.createViewer(el, { backgroundColor: bg || "#0b1120" });
    viewer.addModel(pdbData, "pdb");
    viewer.setStyle({}, { stick: { radius: 0.15, colorscheme: "Jmol" } });
    viewer.zoomTo(); viewer.render();
    setTimeout(() => { viewer.resize(); viewer.render(); }, 200);
  } catch (e) {
    console.error(e);
    el.innerHTML = `<div style="color:#aaa;padding:40px;text-align:center">3D render error</div>`;
  }
}
function switchViewer(which, btn) {
  document.querySelectorAll(".view-pane").forEach(p => p.classList.remove("active"));
  if (btn) document.querySelectorAll(".vtab").forEach(t => t.classList.remove("active"));
  $(`view-${which}`).classList.add("active");
  if (btn) btn.classList.add("active");
  if (!_result) return;
  setTimeout(() => {
    const s = curState();
    if (which === "3d-before") init3D("viewer3d-before", s.pdb_embedded, "#0b1120");
    if (which === "3d-after")  init3D("viewer3d-after", s.pdb_minimised, "#0b1120");
  }, 100);
}

// ── Similar ligands ───────────────────────────────────────
function renderSimilarLigands(d) {
  const isChembl = !!d.chembl_id;
  const tog = $("sim-toggle"), body = $("sec-similar");
  tog.style.display = isChembl ? "" : "none";
  if (!isChembl) { body.style.display = "none"; return; }
  body.style.display = "";
  const similar = d.similar_ligands || [];
  $("similar-grid").innerHTML = similar.length ? similar.map(s => `
    <div class="similar-card" onclick="setExample('${esc(s.chembl_id)}')">
      <div class="sim-id">${esc(s.chembl_id)}</div>
      <div class="sim-name">${esc(s.name || "—")}</div>
      <div class="sim-similarity">${esc(s.similarity)}% similar</div>
    </div>`).join("")
    : `<p class="sim-empty">No similar ligands returned (Tanimoto ≥70%), or the ChEMBL similarity service was unavailable.</p>`;
}

// ── Identifiers / provenance ──────────────────────────────
function renderIdentifiers(d) {
  const desc = d.descriptors || {};
  $("res-smiles").textContent = d.parent_smiles || "—";
  $("res-input-smiles").textContent = d.input_smiles || "—";
  $("res-inchikey").textContent = (d.meta && d.meta.inchi_key) || "—";
  $("res-formula2").textContent = desc.Formula || "—";
  $("res-exactmw").textContent = desc.ExactMW ? desc.ExactMW + " Da" : "—";
  $("res-options").textContent = JSON.stringify(d.options);
  $("res-versions").textContent = Object.entries(d.tool_versions || {}).map(([k, v]) => `${k} ${v}`).join(", ");
  $("res-time").textContent = d.processing_time_s ? d.processing_time_s + " s" : "—";
}

// ══════════════════════════════════════════════════════════
// DOWNLOADS
// ══════════════════════════════════════════════════════════
function baseName() {
  const s = curState();
  return `${(_result.chembl_id || "ligand")}_state${s.index}`;
}
async function downloadState(kind) {
  if (!_result) return;
  const s = curState();
  const ext = kind === "pdbqt" ? "pdbqt" : "pdb";
  const tag = { pdb_minimised: "prepared", pdb_embedded: "initial", pdbqt: "prepared" }[kind];
  const name = `${baseName()}_${tag}.${ext}`;
  try {
    const r = await fetch("/download", { method: "POST", headers: { "Content-Type": "application/json" }, body: JSON.stringify({ text: s[kind], name }) });
    if (!r.ok) throw new Error(`HTTP ${r.status}`);
    triggerDownload(await r.blob(), name);
  } catch (e) { showError("Download failed", e.message); }
}
function downloadReport() {
  if (!_result) return;
  triggerDownload(new Blob([JSON.stringify(_result, null, 2)], { type: "application/json" }),
    `${_result.chembl_id || "ligand"}_report.json`);
}
function downloadSMILES() {
  if (!_result) return;
  const id = _result.chembl_id || "ligand";
  const lines = [`${_result.parent_smiles}\t${id}_parent`, ..._result.states.map(s => `${s.smiles}\t${id}_state${s.index}_${s.label}`)];
  triggerDownload(new Blob([lines.join("\n") + "\n"], { type: "text/plain" }), `${id}.smi`);
}
function triggerDownload(blob, filename) {
  const a = document.createElement("a");
  a.href = URL.createObjectURL(blob); a.download = filename;
  document.body.appendChild(a); a.click(); a.remove();
  setTimeout(() => URL.revokeObjectURL(a.href), 1000);
}
function copyText(elId) {
  const t = $(elId).textContent;
  if (navigator.clipboard) navigator.clipboard.writeText(t).catch(() => {});
}
