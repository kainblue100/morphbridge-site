#!/usr/bin/env python3
import html
import re
import zipfile
from pathlib import Path

p = Path(r"C:\Users\Administrator\.copilot\session-state\e037c9ef-5889-4688-864f-a160ac647b66\files\空间转录组分析与作图_GitHub代码目录.docx")
out = Path(__file__).resolve().parents[1] / "data" / "SPATIAL_PLOT_GITHUB_INDEX.md"
z = zipfile.ZipFile(p)
xml = z.read("word/document.xml").decode("utf-8")
text = re.sub(r"</w:p>", "\n", xml)
text = re.sub(r"<[^>]+>", "", text)
text = html.unescape(text)
rels = z.read("word/_rels/document.xml.rels").decode("utf-8")
urls = re.findall(r'Target="(https?[^"]+)"', rels)
# keep github-ish
urls = [u for u in urls if "github" in u.lower() or "doi.org" in u.lower()]
lines = [
    "# Spatial transcriptomics plotting index (from docx)",
    "",
    "Source: 空间转录组分析与作图_GitHub代码目录.docx",
    "",
    "## Recommended Alloc-ST / Xenium figure order",
    "1. HEST/SpatialData: H&E–Xenium axes, units, ROI; report nucleus match + registration error.",
    "2. Main panels: H&E/boundaries → measured Xenium → GHIST → GHIST+ → Alloc-ST/MorphBridge → residual (zero-centered).",
    "3. Benchmark like GHIST+ Fig.3 but donor-holdout: paired PCC, within-type PCC, neighbor-delta; coverage.",
    "",
    "## GitHub / DOI links",
    "",
]
for u in urls:
    lines.append(f"- {u}")
lines += ["", "## Full extracted text", "", "```", text.strip()[:20000], "```", ""]
out.write_text("\n".join(lines), encoding="utf-8")
print("wrote", out, "urls", len(urls))
