/* MorphBridge live result widgets — cache-busted fetch + optional auto-refresh */
(function () {
  // deferred scripts → currentScript is null; infer from page path
  // http.server may root at docs/ so path is /results/... not /docs/results/...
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
        : "<p>No MorphBridge train jobs visible.</p>";
      box.innerHTML = `<p><strong>Updated</strong> ${s.updated_at || "?"} · ${gpu || "GPU n/a"}</p>${jobs}`;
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
            `<tr><td>${r.tag}</td><td class="num">${fmt(r.pcc_mean)}</td>` +
            `<td class="num">${fmt(r.svg50_pcc)}</td>` +
            `<td class="num">${fmt(r.celltype_accuracy)}</td>` +
            `<td class="num">${fmt(r.celltype_macro_f1)}</td></tr>`
        )
        .join("");
      const g = j.published_ghist || {};
      const beat = j.beats_ghist_spot_pcc
        ? '<span style="color:#0b7a0b">best PCC &gt; GHIST lit. 0.16</span>'
        : '<span style="color:#b00020">best PCC still below GHIST lit. 0.16</span>';
      box.innerHTML =
        `<p><strong>Updated</strong> ${j.updated_at || "?"} · best=<b>${j.best_tag || "—"}</b> ` +
        `(PCC ${fmt(j.best_pcc)}) · ${beat}<br/>` +
        `running: <code>${j.running_tag || "—"}</code> ${j.running_last_ep || ""} · beat-GHIST: <code>${j.beat_ghist_status || "?"}</code></p>` +
        `<table><thead><tr><th>CXG ref</th><th>PCC</th><th>SVG50</th><th>CT acc</th><th>macro-F1</th></tr></thead>` +
        `<tbody>${rows || "<tr><td colspan=5>pending</td></tr>"}</tbody></table>` +
        `<p class="note">Holdout No17+TSU-41 · GHIST lit. spot PCC ${g.spot_pcc} / SVG ${g.spot_svg} / CT ${g.celltype_acc}</p>`;
    } catch (e) {
      box.textContent = "e2e_all5_summary.json missing.";
    }
  }
  async function renderModules() {
    const box = el("live-modules");
    if (!box) return;
    const specs = [
      ["fulltx_ridge_summary.json", "Full transcriptome"],
      ["cnv_infer_summary.json", "CNV / clones"],
      ["spatial_subtype_summary.json", "Spatial subtypes"],
      ["proteomics_stub_summary.json", "Proteomics stub"],
      ["cross_cancer_summary.json", "Cross-atlas"],
      ["cxg_hlca_celltype50_summary.json", "HLCA cell_type~50"],
      ["hexsift_multi_compare_summary.json", "HEX-SIFT multi-sample QA"],
    ];
    const parts = [];
    for (const [file, title] of specs) {
      try {
        const j = await getJSON(assetURL(file));
        let line = "";
        if (file.startsWith("hexsift")) {
          line = `${j.n_samples || (j.samples || []).length} samples · fine labels`;
        } else if (file.startsWith("cross")) {
          const m = j.macro || {};
          line = Object.entries(m)
            .map(([k, v]) => `${k.split("|")[0].replace("type_coarse_", "")}↔…=${fmt(v, 3)}`)
            .slice(0, 3)
            .join("; ");
        } else if (file.startsWith("fulltx")) {
          line = `${Object.keys(j.samples || {}).length} samples · ${ (j.targets || []).length || j.samples && Object.values(j.samples)[0] && Object.values(j.samples)[0].n_imputed_genes || "?"} genes`;
        } else if (file.startsWith("cnv")) {
          line = Object.entries(j.samples || {})
            .map(([k, v]) => `${k}: epi=${v.n_epi}`)
            .slice(0, 3)
            .join("; ");
        } else if (file.startsWith("spatial")) {
          line = `${Object.keys(j.samples || {}).length} samples · 8 domains`;
        } else if (file.startsWith("proteomics")) {
          line = `${(j.proteins || []).length} proxy proteins · ${Object.keys(j.samples || {}).length} samples`;
        } else if (file.startsWith("cxg_hlca")) {
          line = `${j.n_types || "?"} types · ${Object.keys(j.samples || {}).length} samples`;
        } else {
          line = "ok";
        }
        parts.push(`<tr><td>${title}</td><td>${line}</td><td><code>${file}</code></td></tr>`);
      } catch (e) {
        parts.push(`<tr><td>${title}</td><td>pending</td><td><code>${file}</code></td></tr>`);
      }
    }
    box.innerHTML =
      `<table><thead><tr><th>Module</th><th>Latest</th><th>JSON</th></tr></thead><tbody>${parts.join("")}</tbody></table>`;
  }
  async function renderCompareQA() {
    const box = el("qa-table");
    const overlays = el("overlays");
    if (!box) return;
    try {
      const j = await getJSON(assetURL("hexsift_multi_compare_summary.json"));
      const rows = (j.samples || [])
        .map(
          (s) =>
            `<tr><td>${s.folder}</td><td class="num">${s.n_types}</td><td>${s.label_file}</td>` +
            `<td class="num">${s.n_cells_in}</td><td class="num">${fmt(s.frac_out_of_he, 4)}</td>` +
            `<td><code>${JSON.stringify(s.he_shape)}</code></td></tr>`
        )
        .join("");
      box.innerHTML =
        `<table><thead><tr><th>Sample</th><th>#types</th><th>Label</th><th>In-HE</th><th>Out frac</th><th>HE shape</th></tr></thead>` +
        `<tbody>${rows}</tbody></table>` +
        `<p class="note">${(j.corrections_vs_prior_single_slide_page || j.protocol || "").toString()}</p>`;
      if (overlays) {
        overlays.innerHTML = (j.samples || [])
          .map((s) => {
            const fig = (s.figure || "").replace(/^assets\//, "");
            const src = assetURL(fig) + "?t=" + Date.now();
            return (
              `<article class="card"><h3>${s.folder}</h3>` +
              `<img src="${src}" alt="${s.folder}" style="width:100%;height:auto"/>` +
              `<p class="meta">${s.n_types} types · out=${fmt(s.frac_out_of_he, 4)}</p></article>`
            );
          })
          .join("");
      }
      const pre = el("qa-json");
      if (pre) pre.textContent = JSON.stringify(j, null, 2);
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
