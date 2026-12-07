from pathlib import Path

root = Path(r"E:/ongoing-ppt/morphbridge-site/docs")
for path in root.rglob("*.html"):
    text = path.read_text(encoding="utf-8")
    if "`n" not in text:
        continue
    text = text.replace("`n", "\n")
    # dedupe accidental double UMAP links
    text = text.replace(
        '<a href="../compare/index.html">UMAP / Labels</a>\n        <a class="active" href="index.html">UMAP / Labels</a>',
        '<a class="active" href="index.html">UMAP / Labels</a>',
    )
    path.write_text(text, encoding="utf-8")
    print("fixed", path)
