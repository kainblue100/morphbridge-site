/* MorphBridge live widgets — audit-compliant CUR-01 (no cross-task win/lose) */
(function () {
  const ASSET_BASE = (function () {
    const p = location.pathname.replace(/\\/g, "/");
    if (/(^|\/)(results|compare|modules|gap|paper|principles|tutorial)(\/|$)/.test(p)) {
      return "../assets/";
    }
    return "assets/";
  })();
  function bust(url) {
    return url + (url.includes("?") ? "&" : "?") + "t=" + Date.now();
  }
  function assetURL(rel) {
    const name = String(rel).replace(/^(\.\.\/)?assets\//, "");
    return ASSET_BASE + name;
  }
  async function getJSON(path) {
    const res = await fetch(bust(assetURL(path)), { cache: "no-store" });
    if (!res.ok) throw new Error(path + " " + res.status);
    return res.json();
  }
  function el(id) {
    return document.getElementById(id);
  }
  function fmt(x, d) {
    if (x == null || Number.isNaN(Number(x))) return "—";
    return Number(x).toFixed(d == null ? 4 : d);
  }
  async function renderLiveStatus() {
    const box = el("live-status");
    if (!box) return;
    try {
      const s = await getJSON(assetURL("live_status.json"));
      const gpu = (s.gpu || [])
        .map((g) => `GPU${g.index}: ${g.util} · ${g.memory}`)
        .join(" · ");
      const jobs = (s.jobs || []).length
        ? `<ul>${s.jobs.map((j) => `<li><code>${j}</code></li>`).join("")}</ul>`
        : "<p>No MorphBridge train jobs visible on this host snapshot.</p>";
      box.innerHTML =
        `<p><strong>Snapshot</strong> ${s.updated_at || "?"} · ${gpu || "GPU n/a"}</p>` +
        `<p class="note">Live JSON refresh only — static PNG figures are versioned snapshots (not redrawn by this timer).</p>` +
        jobs;
    } catch (e) {
      box.textContent = "live_status.json not available yet.";
    }
  }
  async function renderE2E() {
    const box = el("live-e2e");
    if (!box) return;
    try {
      const j = await getJSON(assetURL("e2e_all5_summary.json"));
      const rows = (j.results || [])
        .map(
          (r) =>
            `<tr><td>${r.tag || r.run_id || "?"}</td><td class="num">${fmt(r.pcc_mean)}</td>` +
            `<td class="num">${fmt(r.svg50_pcc)}</td>` +
            `<td class="num">${fmt(r.within_type_pcc)}</td>` +
            `<td class="num">${fmt(r.celltype_accuracy)}</td>` +
            `<td class="num">${fmt(r.celltype_macro_f1)}</td>` +
            `<td class="num">${r.n_test_patches != null ? r.n_test_patches : "—"}</td></tr>`
        )
        .join("");
      const stage = j.beat_ghist_status || (j.beat_ghist && j.beat_ghist.status) || "unknown";
      const nDone = (j.results || []).length;
      const nSvg = (j.svg50_meta && (j.svg50_meta.svg50_gene_ids || []).length) || "?";
      const beat = j.beat_ghist
        ? ` · beat-GHIST <code>${j.beat_ghist.run_id || "?"}</code> PCC ${fmt(j.beat_ghist.pcc_mean)}`
        : ` · beat-GHIST: <code>${stage}</code>`;
      box.innerHTML =
        `<p><strong>Run</strong> <code>${j.run_id || j.updated_at || "?"}</code> · updated ${j.updated_at || "?"}<br/>` +
        `lung Xenium HEX-SIFT holdout · CXG refs done: <b>${nDone}</b>/5 · SVG50 gene IDs: <b>${nSvg}</b>${beat}</p>` +
        `<table><thead><tr><th>CXG ref</th><th>PCC</th><th>SVG50</th><th>within-type</th><th>CT acc</th><th>macro-F1</th><th>n_test</th></tr></thead>` +
        `<tbody>${rows || "<tr><td colspan=7>pending</td></tr>"}</tbody></table>` +
        `<p class="note">Lung Xenium single-cell only — not ranked vs Fu GHIST breast HER2ST spot (~0.16/~0.27) or breast CT (~0.66). ` +
        `SVG50 genes: <code>svg50_gene_ids.json</code>. n_test = filtered patches. bbox-out=0 ≠ registration pass.</p>`;
    } catch (e) {
      box.textContent = "e2e_all5_summary.json missing.";
    }
  }
  async function renderModules() {
    const box = el("live-modules");
    if (!box) return;
    const specs = [
      ["fulltx_ridge_summary.json", "Full TX ridge", "reference extrapolation", "exploratory"],
      ["cnv_infer_summary.json", "Expr-window CNV score", "KMeans proxy", "exploratory"],
      ["spatial_subtype_summary.json", "Spatial domains", "8 preset clusters", "exploratory"],
      ["proteomics_stub_summary.json", "RNA protein proxy", "not molecular protein", "stub"],
      ["cross_cancer_summary.json", "Cross-atlas agree", "not independent cancer val.", "consistency"],
      ["cxg_hlca_celltype50_summary.json", "HLCA cell_type~50", "RNA reference annotation", "annotation"],
      ["hexsift_multi_compare_summary.json", "HEX-SIFT overlays", "registration QA blocked", "QA blocked"],
      ["he_qc_summary.json", "HE artifact QC", "raw vs aligned vs downsample", "QA"],
    ];
    const parts = [];
    for (const [file, title, meaning, level] of specs) {
      try {
        await getJSON(assetURL(file));
        parts.push(
          `<tr><td>${title}</td><td>present</td><td>${meaning}</td><td><code>${level}</code></td><td><code>${file}</code></td></tr>`
        );
      } catch (e) {
        parts.push(
          `<tr><td>${title}</td><td>missing</td><td>${meaning}</td><td><code>${level}</code></td><td><code>${file}</code></td></tr>`
        );
      }
    }
    box.innerHTML =
      `<table><thead><tr><th>Module</th><th>JSON</th><th>Meaning</th><th>Evidence</th><th>File</th></tr></thead>` +
      `<tbody>${parts.join("")}</tbody></table>` +
      `<p class="note">JSON presence ≠ validation. Multi-sample plate remains BLOCKED.</p>`;
  }
  async function renderCompareQA() {
    const box = el("qa-table");
    const overlays = el("overlays");
    const heqc = el("he-qc");
    if (!box) return;
    try {
      const j = await getJSON(assetURL("hexsift_multi_compare_summary.json"));
      let qc = null;
      try {
        qc = await getJSON(assetURL("he_qc_summary.json"));
      } catch (e) {
        qc = null;
      }
      const failMap = (qc && qc.first_failure_by_sample) || {};
      const rows = (j.samples || [])
        .map((s) => {
          const ff = failMap[s.folder] || "unchecked";
          const blocked = ff !== "none_detected_by_heuristic" && ff !== "unchecked";
          const qa = `first≈${ff}` + (blocked ? " · QA blocked" : " · pending landmark QC");
          return (
            `<tr><td>${s.folder}</td><td class="num">${s.n_types}</td><td>${s.label_file}</td>` +
            `<td class="num">${s.n_cells_in}</td><td class="num">${fmt(s.frac_out_of_he, 4)}</td>` +
            `<td>${qa}</td></tr>`
          );
        })
        .join("");
      box.innerHTML =
        `<p class="note"><strong>Registration:</strong> bbox-out=0 is NOT a pass. Plate: <code>${(qc && qc.plate_status) || "BLOCKED"}</code> · <code>${(qc && qc.run_id) || "he_qc?"}</code>.</p>` +
        `<table><thead><tr><th>Sample</th><th>#types</th><th>Label</th><th>N</th><th>bbox-out</th><th>Visual QC</th></tr></thead>` +
        `<tbody>${rows}</tbody></table>`;
      if (heqc && qc) {
        heqc.innerHTML = (qc.samples || [])
          .map((s) => {
            const base = assetURL(`figures/he_qc/${s.folder}/`);
            return (
              `<article class="card"><h3>${s.folder}</h3>` +
              `<p class="meta">first_failure=<code>${s.first_failure_stage}</code></p>` +
              `<div class="grid" style="grid-template-columns:repeat(3,1fr);gap:.4rem">` +
              `<figure><img src="${bust(base + "thumb_raw.png")}" alt="raw"/><figcaption>raw</figcaption></figure>` +
              `<figure><img src="${bust(base + "thumb_aligned.png")}" alt="aligned"/><figcaption>aligned</figcaption></figure>` +
              `<figure><img src="${bust(base + "thumb_plot_downsample.png")}" alt="plot"/><figcaption>plot-ds</figcaption></figure>` +
              `</div></article>`
            );
          })
          .join("");
      }
      if (overlays) {
        overlays.innerHTML = (j.samples || [])
          .map((s) => {
            const fig = (s.figure || "").replace(/^assets\//, "");
            return (
              `<article class="card"><h3>${s.folder} (debug)</h3>` +
              `<img src="${assetURL(fig)}?t=${Date.now()}" style="width:100%;opacity:.55"/>` +
              `<p class="meta">bbox-out=${fmt(s.frac_out_of_he, 4)} · NOT pass</p></article>`
            );
          })
          .join("");
      }
      const pre = el("qa-json");
      if (pre) pre.textContent = JSON.stringify({ compare: j, he_qc: qc }, null, 2);
    } catch (e) {
      box.textContent = "hexsift_multi_compare_summary.json missing.";
    }
  }
  async function refreshAll() {
    await Promise.all([renderLiveStatus(), renderE2E(), renderModules(), renderCompareQA()]);
  }
  document.addEventListener("DOMContentLoaded", () => {
    refreshAll();
    const sec = Number(document.body.dataset.refreshSec || "60");
    if (sec > 0) setInterval(refreshAll, sec * 1000);
  });
  window.MorphBridgeLive = { refreshAll, getJSON };
})();
