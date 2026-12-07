from pathlib import Path

root = Path(r"E:/ongoing-ppt/morphbridge-site/docs")
for path in root.rglob("index.html"):
    text = path.read_text(encoding="utf-8")
    if "compare/index.html" in text:
        print("ok", path)
        continue
    replacements = [
        (
            '<a href="../results/index.html">Results</a>',
            '<a href="../results/index.html">Results</a>\n        <a href="../compare/index.html">UMAP / Labels</a>',
        ),
        (
            '<a href="results/index.html">Results</a>',
            '<a href="results/index.html">Results</a>\n        <a href="compare/index.html">UMAP / Labels</a>',
        ),
    ]
    for old, new in replacements:
        if old in text:
            path.write_text(text.replace(old, new, 1), encoding="utf-8")
            print("updated", path)
            break
    else:
        print("skip", path)
