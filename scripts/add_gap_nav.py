from pathlib import Path

root = Path(r"E:/ongoing-ppt/morphbridge-site/docs")
needle_en = 'UMAP / Labels</span><span data-lang="zh">UMAP / 标注</span></a>'
insert = (
    'UMAP / Labels</span><span data-lang="zh">UMAP / 标注</span></a>\n'
    '          <a href="GAP_HREF"><span data-lang="en">Gap / Redesign</span><span data-lang="zh">差距 / 重设计</span></a>'
)

for path in root.rglob("index.html"):
    text = path.read_text(encoding="utf-8")
    if "Gap / Redesign" in text:
        print("skip", path)
        continue
    if needle_en not in text:
        print("no needle", path)
        continue
    rel = path.relative_to(root)
    href = "gap/index.html" if rel.parent == Path(".") else "../gap/index.html"
    # mark active on gap page
    if rel.parts[:1] == ("gap",):
        addition = insert.replace("GAP_HREF", "index.html").replace(
            '<a href="index.html"><span data-lang="en">Gap / Redesign</span>',
            '<a class="active" href="index.html"><span data-lang="en">Gap / Redesign</span>',
        )
        # gap page already has active link; skip generic insert
        print("gap page already ok", path)
        continue
    text = text.replace(needle_en, insert.replace("GAP_HREF", href), 1)
    path.write_text(text, encoding="utf-8")
    print("updated", path)
