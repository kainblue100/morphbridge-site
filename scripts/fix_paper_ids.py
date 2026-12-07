from pathlib import Path

path = Path(r"E:/ongoing-ppt/morphbridge-site/docs/paper/index.html")
text = path.read_text(encoding="utf-8")
for key in ("background", "design", "results", "discussion", "limitations"):
    text = text.replace(f'<h2 id="{key}" data-lang="en">', f'<span id="{key}"></span>\n    <h2 data-lang="en">')
    text = text.replace(f'<h2 id="{key}" data-lang="zh">', '<h2 data-lang="zh">')
path.write_text(text, encoding="utf-8")
print("fixed ids")
