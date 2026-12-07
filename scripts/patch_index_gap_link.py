from pathlib import Path

p = Path(r"E:/ongoing-ppt/morphbridge-site/docs/index.html")
t = p.read_text(encoding="utf-8")
en = '<li><a href="compare/index.html">UMAP / Labels</a> — Predicted vs true manifolds and H&amp;E annotations.</li>'
zh = '<li><a href="compare/index.html">UMAP / 标注</a> — 预测与真实流形及 H&amp;E 组织标注。</li>'
en2 = en + '\n      <li><a href="gap/index.html">Gap / Redesign</a> — Why we trail published GHIST and MorphBridge-X plan.</li>'
zh2 = zh + '\n      <li><a href="gap/index.html">差距 / 重设计</a> — 为何落后于已发表 GHIST 与 MorphBridge-X 方案。</li>'
if "Gap / Redesign</a> — Why" not in t:
    t = t.replace(en, en2, 1)
if "差距 / 重设计</a> — 为何" not in t:
    t = t.replace(zh, zh2, 1)
p.write_text(t, encoding="utf-8")
print("ok")
