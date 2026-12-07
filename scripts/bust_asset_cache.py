from pathlib import Path

root = Path(r"E:/ongoing-ppt/morphbridge-site/docs")
for path in root.rglob("*.html"):
    text = path.read_text(encoding="utf-8")
    text2 = text.replace('href="assets/styles.css"', 'href="assets/styles.css?v=2"')
    text2 = text2.replace('href="../assets/styles.css"', 'href="../assets/styles.css?v=2"')
    text2 = text2.replace('src="assets/i18n.js"', 'src="assets/i18n.js?v=2"')
    text2 = text2.replace('src="../assets/i18n.js"', 'src="../assets/i18n.js?v=2"')
    # load i18n without defer so lang CSS injects early
    text2 = text2.replace('src="assets/i18n.js?v=2" defer', 'src="assets/i18n.js?v=2"')
    text2 = text2.replace('src="../assets/i18n.js?v=2" defer', 'src="../assets/i18n.js?v=2"')
    if text2 != text:
        path.write_text(text2, encoding="utf-8")
        print("updated", path)
