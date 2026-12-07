# MorphBridge

**Disciplined morphology → spatial transcriptomics prediction**, with a CellGemma-style report site you can preview in the browser.

## Preview the website

```bash
python -m http.server 8080 --directory docs
```

Open [http://127.0.0.1:8080/](http://127.0.0.1:8080/)

Top-right **EN / 中文** toggles the full site. Preference is stored in `localStorage`.

| Page | Content |
|------|---------|
| [Home](docs/index.html) | Overview + Figure 1 |
| [Paper](docs/paper/index.html) | Background · Design · Results · Discussion |
| [Principles](docs/principles/index.html) | Design rationale / 原理解释 |
| [Tutorial](docs/tutorial/index.html) | Server reproduction steps |
| [Results](docs/results/index.html) | Fair comparison tables |
| [UMAP / Labels](docs/compare/index.html) | Expression UMAP + H&E tissue labels |

**GitHub:** [kainblue100/morphbridge-site](https://github.com/kainblue100/morphbridge-site)  
**Pages:** [https://kainblue100.github.io/morphbridge-site/](https://kainblue100.github.io/morphbridge-site/) (`main` / `/docs`)

## Headline numbers (Wang 4-fold)

| Dataset | Method | All-gene PCC | SVG PCC |
|---------|--------|-------------:|--------:|
| HER2ST | MorphBridge open | **0.079** | **0.224** |
| HER2ST | GHIST-spot (local) | 0.043 | 0.063 |
| HER2ST | Fu et al. GHIST (literature) | ~0.16 | ~0.27 |
| cSCC | MorphBridge open | **0.140** | **0.185** |
| cSCC | GHIST-spot (local) | 0.093 | 0.006 |

Raw metrics: [`data/morphbridge_vs_ghist.json`](data/morphbridge_vs_ghist.json).

## Regenerate figures

```bash
pip install matplotlib numpy
python scripts/make_figures.py
```

## Compute policy

All heavy training / fair-compare runs belong on the lab server (`bzhang@10.13.8.200`). This repo is the paper + tutorial + comparison front end.

## License

Research code and report materials for lab use. Cite MorphGate, HistoBridge, Wang et al. 2025, and Fu et al. GHIST when reusing numbers.
