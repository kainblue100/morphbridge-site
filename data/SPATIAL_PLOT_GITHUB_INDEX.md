# Spatial transcriptomics plotting index (from docx)

Source: 空间转录组分析与作图_GitHub代码目录.docx

## Recommended Alloc-ST / Xenium figure order
1. HEST/SpatialData: H&E–Xenium axes, units, ROI; report nucleus match + registration error.
2. Main panels: H&E/boundaries → measured Xenium → GHIST → GHIST+ → Alloc-ST/MorphBridge → residual (zero-centered).
3. Benchmark like GHIST+ Fig.3 but donor-holdout: paired PCC, within-type PCC, neighbor-delta; coverage.

## GitHub / DOI links

- https://github.com/scverse/squidpy/blob/4fbdb7f0542fe51b9f084bfbbecbc6eedd06242b/docs/notebooks/examples/plotting/plot_scatter.ipynb
- https://github.com/scverse/squidpy/blob/4fbdb7f0542fe51b9f084bfbbecbc6eedd06242b/docs/notebooks/examples/plotting/plot_segment.ipynb
- https://github.com/scverse/squidpy/blob/4fbdb7f0542fe51b9f084bfbbecbc6eedd06242b/src/squidpy/pl/_spatial.py
- https://github.com/scverse/spatialdata-plot/blob/74aba31e88aa4eb2af89ca94c670a6acd13264ba/src/spatialdata_plot/pl/basic.py
- https://github.com/ccb-hms/spatial-workshop-python/blob/8e815f8e7b9526a7fbf5da4a4afb03e2b2dbe576/notebooks/nb2_static_plotting.ipynb
- https://github.com/satijalab/seurat/blob/7586c08f8b3adb5cdf31b65dc73d49eb5f542ddd/R/visualization.R
- https://github.com/lmweber/ggspavis/blob/5b90add788182ec3bc4f23926c80d18fc80556ba/vignettes/ggspavis_overview.Rmd
- https://github.com/YuLab-SMU/ggsc/blob/6289f0feca33747dca305f4f2b394583aa70fc01/R/sc-spatial.R
- https://github.com/theMILOlab/SPATA2/blob/17c632fc4d6f28240fd29b42c84642784a227a8d/R/plotSurface.R
- https://github.com/LieberInstitute/spatialLIBD/blob/58d042f3bd6647cf85ff5a1244f9b9dda0814558/R/vis_gene.R
- https://github.com/LieberInstitute/spatialLIBD/blob/58d042f3bd6647cf85ff5a1244f9b9dda0814558/R/vis_clus.R
- https://github.com/scverse/spatialdata-tutorials/blob/2d81174a0f75837f8270a99ef7c859b5b1039789/notebooks/examples/technology_xenium.ipynb
- https://github.com/satijalab/seurat/blob/7586c08f8b3adb5cdf31b65dc73d49eb5f542ddd/vignettes/spatial_vignette_2.Rmd
- https://github.com/lmweber/OSTA/blob/021f05008db3c991dd9dc19c9445380969366b00/inst/pages/img-workflow-xenium.qmd
- https://github.com/prism-oncology/sopa/blob/5ad7d0360e6fc5480207d022fea473d328cd1b89/docs/tutorials/compare_segmentations.ipynb
- https://github.com/prism-oncology/sopa/blob/5ad7d0360e6fc5480207d022fea473d328cd1b89/docs/tutorials/he.ipynb
- https://github.com/satijalab/seurat/blob/7586c08f8b3adb5cdf31b65dc73d49eb5f542ddd/vignettes/spatial_vignette.Rmd
- https://github.com/satijalab/seurat/blob/7586c08f8b3adb5cdf31b65dc73d49eb5f542ddd/vignettes/visiumhd_analysis_vignette.Rmd
- https://github.com/satijalab/seurat/blob/7586c08f8b3adb5cdf31b65dc73d49eb5f542ddd/vignettes/visiumhd_analysis_cell_segmentations.Rmd
- https://github.com/scverse/spatialdata-tutorials/blob/2d81174a0f75837f8270a99ef7c859b5b1039789/notebooks/examples/technology_visium_hd.ipynb
- https://github.com/lmweber/OSTA/blob/021f05008db3c991dd9dc19c9445380969366b00/inst/pages/seq-workflow-visium-hd-seg.qmd
- https://github.com/scverse/spatialdata-tutorials/blob/2d81174a0f75837f8270a99ef7c859b5b1039789/notebooks/examples/technology_cosmx.ipynb
- https://github.com/Nanostring-Biostats/CosMx-Analysis-Scratch-Space/blob/d512f4e1d024be2933d7caf0bc075c8b62cf9f23/_code/vignette/5.%20define%20spatial%20context.Rmd
- https://github.com/Nanostring-Biostats/CosMx-Analysis-Scratch-Space/blob/d512f4e1d024be2933d7caf0bc075c8b62cf9f23/_code/cellPoly/vignettes/CellPoly%20vignette.Rmd
- https://github.com/scverse/spatialdata-tutorials/blob/2d81174a0f75837f8270a99ef7c859b5b1039789/notebooks/examples/technology_merfish.ipynb
- https://github.com/scverse/spatialdata-tutorials/blob/2d81174a0f75837f8270a99ef7c859b5b1039789/notebooks/examples/technology_stereoseq.ipynb
- https://github.com/scverse/squidpy/blob/4fbdb7f0542fe51b9f084bfbbecbc6eedd06242b/docs/notebooks/tutorials/tutorial_slideseqv2.ipynb
- https://github.com/scverse/squidpy/blob/4fbdb7f0542fe51b9f084bfbbecbc6eedd06242b/docs/notebooks/examples/graph/compute_moran.ipynb
- https://github.com/lmweber/nnSVG/blob/b32f6cffa1eb177a43c7f41c8cf812031317435d/vignettes/nnSVG.Rmd
- https://github.com/PYangLab/SVGbench/blob/c2a5e3caf612becda1bbb33099547159016577f9/03_SVG%20detection/plot_prop_overlapping_sigSVGs.R
- https://github.com/PYangLab/SVGbench/blob/c2a5e3caf612becda1bbb33099547159016577f9/05_robustness%20to%20sparsity/plot_spot_sampling_spearmans.R
- https://github.com/prabhakarlab/Banksy_py/blob/9278996c39e376277d57ef95278000447ba6c57c/src/banksy/plot_banksy.py
- https://github.com/prism-oncology/novae/blob/8f9374ad9fdb708babd642843312cb876957cc36/novae/plot/_spatial.py
- https://github.com/scverse/squidpy/blob/4fbdb7f0542fe51b9f084bfbbecbc6eedd06242b/docs/notebooks/examples/graph/compute_nhood_enrichment.ipynb
- https://github.com/scverse/squidpy/blob/4fbdb7f0542fe51b9f084bfbbecbc6eedd06242b/docs/notebooks/examples/graph/compute_co_occurrence.ipynb
- https://github.com/scverse/squidpy/blob/4fbdb7f0542fe51b9f084bfbbecbc6eedd06242b/docs/notebooks/examples/graph/compute_ripley.ipynb
- https://github.com/lmweber/OSTA/blob/021f05008db3c991dd9dc19c9445380969366b00/inst/pages/img-neighborhood-analysis.qmd
- https://github.com/immunitastx/monkeybread/blob/3f9ddf13d108436176b144ee39477f2621b83903/docs/notebooks/tutorial.ipynb
- https://github.com/BayraktarLab/cell2location/blob/afb07fda7f89458e44a4afdf21c26aeb7251ebfa/cell2location/plt/plot_factor_spatial.py
- https://github.com/dmcable/spacexr/blob/6be49015228d19aa293c92d615beabe90be56a97/vignettes/visium_multi.Rmd
- https://github.com/lmweber/OSTA/blob/021f05008db3c991dd9dc19c9445380969366b00/inst/pages/seq-deconvolution.qmd
- https://github.com/broadinstitute/Tangram/blob/4c68995a418f41dc8caef567598c4d9b47781a13/tutorial_tangram_with_squidpy.ipynb
- https://github.com/scverse/squidpy/blob/4fbdb7f0542fe51b9f084bfbbecbc6eedd06242b/docs/notebooks/examples/graph/compute_ligrec.ipynb
- https://github.com/jinworks/CellChat/blob/75253cd0c9e68410e6e721a6d3a0419a1d7e358f/tutorial/CellChat_analysis_of_spatial_transcriptomics_data.Rmd
- https://github.com/jinworks/CellChat/blob/75253cd0c9e68410e6e721a6d3a0419a1d7e358f/tutorial/CellChat_analysis_of_multiple_spatial_transcriptomics_datasets.Rmd
- https://github.com/zcang/COMMOT/blob/d117445bc07eaa19109c7609e97d9e35b26e99ca/commot/plotting/_plotting.py
- https://github.com/saezlab/liana-py/blob/852615d3533c641a74eaf36b2a0f5179ddd05ba1/src/liana/plotting/_connectivity_plot.py
- https://github.com/schwartzlab-methods/CellNEST/blob/2fd4f875ec2916ce51f674342aec1f59596c79ed/output_visualization_CellNEST_visium_hd.py
- https://github.com/mahmoodlab/HEST/blob/3ddb5eaf5bd2a8133e0c0e8015816489a3d99dc3/tutorials/scripts/2_check_xenium_alignment.py
- https://github.com/scverse/spatialdata-tutorials/blob/2d81174a0f75837f8270a99ef7c859b5b1039789/notebooks/examples/alignment_using_landmarks.ipynb
- https://github.com/JEFworks-Lab/STalign/blob/8a84bf1facc5173f7155400867a09c302125904e/docs/notebooks/merfish-visium-alignment-with-point-annotator.ipynb
- https://github.com/raphael-group/paste3/blob/b1f3f844275f7f3fe53e3d9d29880076d1796a04/docs/source/notebooks/paste2_tutorial.ipynb
- https://github.com/aristoteleo/spateo-release/blob/1bd8a35e6e7b0dfc712d76b1c32987dc06652774/spateo/plotting/static/align.py
- https://github.com/vitessce/easy_vitessce/blob/b39b93b103f8a3a98aa8eed44cd8ec88765b3388/docs/notebooks/spatialdata_xenium.ipynb
- https://github.com/scverse/spatialdata-tutorials/blob/2d81174a0f75837f8270a99ef7c859b5b1039789/notebooks/examples/napari_rois.ipynb
- https://github.com/pkosuri-lab/BellaVista/blob/508ec5e947625d943ac0f415bb7cbdb35bfab99d/README.md
- https://github.com/LuisAlonsoEsteban/HDViewer/blob/2ef6f396456e7eef6587b183a00d0489f1849255/README.md
- https://github.com/hossainms/xenium-human-lung-cancer-ffpe/blob/2133676c9dad5f88d5c0ca4668ddc98d4a6f91ad/notebooks/01_core_python.ipynb
- https://github.com/hossainms/xenium-human-lung-cancer-ffpe/blob/2133676c9dad5f88d5c0ca4668ddc98d4a6f91ad/notebooks/03_reference_mapping.ipynb
- https://github.com/RIOTOUS-TOYMAKER/Xenium_LUAD/blob/38fe29a936a8977c857e21e71da69378e2ee0983/global_clustering.ipynb
- https://github.com/RIOTOUS-TOYMAKER/Xenium_LUAD/blob/38fe29a936a8977c857e21e71da69378e2ee0983/annotation_pseudobulk.ipynb
- https://github.com/SydneyBioX/GHIST_figure/blob/a711e93da5d5abdd181d4880faddcc0a4f32ee29/Figure%203/Figure3.Rmd
- https://github.com/SydneyBioX/GHIST_plus/blob/3719c7563e9307b730859b1a2e13f7a83dda0bdc/Figure2.ipynb
- https://github.com/SydneyBioX/GHIST_plus/blob/3719c7563e9307b730859b1a2e13f7a83dda0bdc/Figure3.ipynb
- https://github.com/SydneyBioX/GHIST_plus/blob/3719c7563e9307b730859b1a2e13f7a83dda0bdc/Figure5.ipynb
- https://github.com/Jwzouchenlab/CarHE/blob/9a502f3762adb98baf32ee652328919c82d99be6/model/evaluate.py
- https://github.com/Jwzouchenlab/CarHE/blob/9a502f3762adb98baf32ee652328919c82d99be6/model/run_gradcam.py
- https://github.com/ratschlab/DeepSpot/blob/88eaec1637b3ebcbf34633e5e12de0cae29d4dd2/example_notebook/Xenium_single-cell_example/GettingStartedWithDeepCell_3_inference_xenium.ipynb
- https://github.com/10XGenomics/HumanColonCancer_VisiumHD/tree/df5801cf5e681b33b5026626989a7635fdf26b99/Figures
- https://github.com/dpcook/spatial_benchmark/blob/fd1b66f89145f907f9e964025b733ffe149aca34/figure4_notebook.Rmd
- https://github.com/BayraktarLab/sci-atlas/blob/4576fdbeaffa66396e403605a318371349a9e29c/notebooks/manuscript/Fig_5CE_SCI_Mouse_Xenium_Hspg2_Bgn_Col18a1_GP_expression_spatial.ipynb
- https://github.com/AllenInstitute/SEA-AD_2024/blob/126b3cf77095c4e0ac851ff579895b0e02c2d790/Spatial%20Transcriptomics/07_Spatial_Scatter_Plot_HCN1.ipynb
- https://github.com/AllenInstitute/SEA-AD_2024/blob/126b3cf77095c4e0ac851ff579895b0e02c2d790/Spatial%20Transcriptomics/05_Heatmap_Merfish_vs_snRNA.ipynb
- https://github.com/mahmoodlab/HEST/blob/3ddb5eaf5bd2a8133e0c0e8015816489a3d99dc3/tutorials/2-Interacting-with-HEST-1k.ipynb
- https://github.com/mahmoodlab/HEST/blob/3ddb5eaf5bd2a8133e0c0e8015816489a3d99dc3/tutorials/5-Batch-effect-visualization.ipynb
- https://github.com/eldadshulman/path2space-extended/tree/3817465a9a8f6c0b9d00871aad9799d0b1cc2a3e/benchmarking
- https://github.com/eldadshulman/path2space-extended/tree/3817465a9a8f6c0b9d00871aad9799d0b1cc2a3e/cell_type_deconvolution
- https://github.com/eldadshulman/path2space-extended/tree/3817465a9a8f6c0b9d00871aad9799d0b1cc2a3e/within_cell_type_variation
- https://github.com/eldadshulman/path2space-extended/tree/3817465a9a8f6c0b9d00871aad9799d0b1cc2a3e/tissue_preservation
- https://github.com/eldadshulman/path2space-extended/tree/3817465a9a8f6c0b9d00871aad9799d0b1cc2a3e/clustering_spatiotypes
- https://github.com/eldadshulman/path2space-extended/tree/3817465a9a8f6c0b9d00871aad9799d0b1cc2a3e/clustering_response_prediction
- https://github.com/eldadshulman/path2space-extended/tree/3817465a9a8f6c0b9d00871aad9799d0b1cc2a3e/spand
- https://github.com/eldadshulman/path2space-companion/blob/dd69f503e0f290ff4c5628ce2f723cbd7c638808/ge_model/examples/predict_demo.ipynb
- https://github.com/biopzhang/thor_scripts_ncomm/blob/b3df85db534ed389a9fbe483b6a05b2f89f24ee5/Fig2.compare_similarity.ipynb
- https://github.com/biopzhang/thor_scripts_ncomm/blob/b3df85db534ed389a9fbe483b6a05b2f89f24ee5/Fig2.plot_cluster_mean_expression.ipynb
- https://github.com/biopzhang/thor_scripts_ncomm/blob/b3df85db534ed389a9fbe483b6a05b2f89f24ee5/Fig3.fibrotic_proportion.ipynb
- https://github.com/biopzhang/thor_scripts_ncomm/blob/b3df85db534ed389a9fbe483b6a05b2f89f24ee5/Fig4.find_vessel_markers.ipynb
- https://github.com/biopzhang/thor_scripts_ncomm/blob/b3df85db534ed389a9fbe483b6a05b2f89f24ee5/Fig4.get_PLA2G2A_stratified_vessel_DEG.ipynb
- https://github.com/biopzhang/thor_scripts_ncomm/blob/b3df85db534ed389a9fbe483b6a05b2f89f24ee5/Fig5_6.DCIS_analysis.ipynb
- https://github.com/biopzhang/thor_scripts_ncomm/blob/b3df85db534ed389a9fbe483b6a05b2f89f24ee5/suppFig5.mouse_brain_MERFISH.ipynb
- https://github.com/biopzhang/thor_scripts_ncomm/blob/b3df85db534ed389a9fbe483b6a05b2f89f24ee5/suppFig6.integrate_thor_xenium.ipynb
- https://github.com/biopzhang/thor_scripts_ncomm/blob/b3df85db534ed389a9fbe483b6a05b2f89f24ee5/suppFig10.hotspot_module_detection_MOB.ipynb
- https://github.com/BiomedicalMachineLearning/STimage/tree/5a9696c3568a4f2728c96ed978bd60780eb437ec/Figure_scripts
- https://github.com/BiomedicalMachineLearning/STimage/tree/5a9696c3568a4f2728c96ed978bd60780eb437ec/Figure_scripts/Figure2
- https://github.com/BiomedicalMachineLearning/STimage/tree/5a9696c3568a4f2728c96ed978bd60780eb437ec/Figure_scripts/Figure3
- https://github.com/StatBiomed/FineST/blob/cf35c678ecb06e407b1da683e9f38df2302a9322/FineST/plottings.py
- https://github.com/StatBiomed/FineST/blob/cf35c678ecb06e407b1da683e9f38df2302a9322/docs/source/NPC_Evaluate.ipynb
- https://github.com/StatBiomed/FineST/blob/cf35c678ecb06e407b1da683e9f38df2302a9322/docs/source/CRC16_Train_Impute_count_HIPT.ipynb
- https://github.com/mlbio-epfl/LUNA/blob/64f10eb55a4cdc862c0535051a1fe042ab2ceadc/metrics/evaluation_plot.py
- https://github.com/mlbio-epfl/LUNA/blob/64f10eb55a4cdc862c0535051a1fe042ab2ceadc/example/MERFISH_mouse_cortex_test_only_mode.ipynb
- https://github.com/ZhoulabCPH/PathoSig/tree/836871a591f6cc8d9ac2dea17fe24aed0ef941f4/code/2_cox%20multiple%20factors%20analysis%20_and_prognosis
- https://github.com/NIUYI0511/PH2ST/blob/5d09189cf22bcf7696f99ba3de3e519b29e7b079/README.md
- https://github.com/winston52/RankByGene/blob/96a15496c2c1819af7df521ea0a5cf97bed5991b/README.md
- https://github.com/ratschlab/DeepSpot2Cell/blob/b5c9b6e261fd0ffeb6cd71e517b50e36ed99d7b9/tutorials/GettingStartedWithDeepSpot2Cell_3_inference.ipynb
- https://github.com/xiyangwhu/Alpha-Spatial/blob/42c8686455b96c2ace2b8c9756f377f5863993bd/code/reproduce_response.py
- https://github.com/xiyangwhu/Alpha-Spatial/blob/42c8686455b96c2ace2b8c9756f377f5863993bd/code/export_expression.py
- https://github.com/broadinstitute/Tangram/blob/4c68995a418f41dc8caef567598c4d9b47781a13/tangram/plot_utils.py
- https://github.com/SydneyBioX/GHIST_figure/tree/a711e93da5d5abdd181d4880faddcc0a4f32ee29/figure2
- https://github.com/SydneyBioX/GHIST_figure/tree/a711e93da5d5abdd181d4880faddcc0a4f32ee29/figure4
- https://github.com/SydneyBioX/GHIST_figure/tree/a711e93da5d5abdd181d4880faddcc0a4f32ee29/figure5
- https://github.com/SydneyBioX/GHIST_figure/tree/a711e93da5d5abdd181d4880faddcc0a4f32ee29/suppfigure19_impact_segmentation
- https://github.com/SydneyBioX/GHIST_plus/blob/3719c7563e9307b730859b1a2e13f7a83dda0bdc/Figure4.ipynb
- https://github.com/SydneyBioX/GHIST_figure/blob/a711e93da5d5abdd181d4880faddcc0a4f32ee29/suppfigure10_selected_gene_TCGA/panel.R
- https://github.com/SydneyBioX/GHIST_figure/blob/a711e93da5d5abdd181d4880faddcc0a4f32ee29/suppfigure11_more_marker_gene_TCGA/panel.R
- https://github.com/SydneyBioX/GHIST_figure/blob/a711e93da5d5abdd181d4880faddcc0a4f32ee29/suppfigure14_KM_tcga/panel.R
- https://github.com/SydneyBioX/GHIST_figure/blob/a711e93da5d5abdd181d4880faddcc0a4f32ee29/suppfigure15_volcano_cluster1_cluster2/panel.R
- https://github.com/SydneyBioX/GHIST_figure/blob/a711e93da5d5abdd181d4880faddcc0a4f32ee29/suppfigure16_KM_cluster1_cluster2/panel_a.R
- https://github.com/SydneyBioX/GHIST_figure/blob/a711e93da5d5abdd181d4880faddcc0a4f32ee29/suppfigure16_KM_cluster1_cluster2/panel_b.R
- https://github.com/SydneyBioX/GHIST_figure/blob/a711e93da5d5abdd181d4880faddcc0a4f32ee29/suppfigure18_impact_training_data/panel_a_b_c_d.R
- https://github.com/SydneyBioX/GHIST_figure/blob/a711e93da5d5abdd181d4880faddcc0a4f32ee29/suppfigure19_impact_segmentation/panel_a_b_c_d.R
- https://github.com/SydneyBioX/GHIST_figure/blob/a711e93da5d5abdd181d4880faddcc0a4f32ee29/suppfigure1_ablation/panel_a_b_c.R
- https://github.com/SydneyBioX/GHIST_figure/blob/a711e93da5d5abdd181d4880faddcc0a4f32ee29/suppfigure20_impact_celltype_annotation/panel_a_b_c.R
- https://github.com/SydneyBioX/GHIST_figure/blob/a711e93da5d5abdd181d4880faddcc0a4f32ee29/suppfigure21_impact_CZI/panel_a_b_c.R
- https://github.com/SydneyBioX/GHIST_figure/blob/a711e93da5d5abdd181d4880faddcc0a4f32ee29/suppfigure22_impact_patch_size/panel_a_b_c.R
- https://github.com/SydneyBioX/GHIST_figure/blob/a711e93da5d5abdd181d4880faddcc0a4f32ee29/suppfigure23_impact_lmorph/panel_a_b_c.R
- https://github.com/SydneyBioX/GHIST_figure/blob/a711e93da5d5abdd181d4880faddcc0a4f32ee29/suppfigure2_ablation_multiple_breastcancer/panel_a_b_c.R
- https://github.com/SydneyBioX/GHIST_figure/blob/a711e93da5d5abdd181d4880faddcc0a4f32ee29/suppfigure3_additional_marker_celltype_breast1_breast2/panel.R
- https://github.com/SydneyBioX/GHIST_figure/blob/a711e93da5d5abdd181d4880faddcc0a4f32ee29/suppfigure4_hvg_breast1_breast2/panel_a_b.R
- https://github.com/SydneyBioX/GHIST_figure/blob/a711e93da5d5abdd181d4880faddcc0a4f32ee29/suppfigure5_lung_prediction/panel_a_b.R
- https://github.com/SydneyBioX/GHIST_figure/blob/a711e93da5d5abdd181d4880faddcc0a4f32ee29/suppfigure6_melanoma_prediction/panel_a_b.R
- https://github.com/SydneyBioX/GHIST_figure/blob/a711e93da5d5abdd181d4880faddcc0a4f32ee29/suppfigure9_ghist_istar_compare/panel_a_b.R
- https://github.com/SydneyBioX/GHIST_figure/blob/a711e93da5d5abdd181d4880faddcc0a4f32ee29/Supplementary%20Figure%207/Supplementary_Figure7.Rmd
- https://github.com/SydneyBioX/GHIST_figure/blob/a711e93da5d5abdd181d4880faddcc0a4f32ee29/Supplementary%20Figure%208/Supplementary_Figure8.Rmd
- https://github.com/p-gueguen/Spatial_transcriptomics_tools/blob/bd5dfa9d62cf208d24cd39977a5664191a80afa0/README.md
- https://github.com/seandavi/awesome-single-cell/blob/51b4e42460c68d529b9154c9fb90e7217feb682f/README.md
- https://doi.org/10.64898/2026.05.16.725687
- https://doi.org/10.64898/2026.06.12.731496
- https://doi.org/10.1016/j.xcrm.2026.103013
- https://doi.org/10.1158/0008-5472.CAN-26-1365
- https://doi.org/10.1145/3799682.3841080
- https://doi.org/10.1016/j.media.2026.104197
- https://doi.org/10.64898/2026.09.16.751717
- https://doi.org/10.70401/EXO.2026.0020

## Full extracted text

```
空间转录组分析与作图
二维切片 GitHub 代码目录与论文复图索引 ｜ 2026-12-08
检索范围
135 条 GitHub 链接，来自 54 个公开仓库；另列未核实图代码的论文入口。
仅收二维组织切片及其关联的统计图，不收三维重建。检索 GitHub 仓库、实际绘图函数、论文 DOI 与代码可用性声明，按路径去重。对论文，只有作者明确映射或文件有图号时才标图号；模型源码、Notebook 示例及输出图片不等同逐图代码。混合用途仓库仅取二维相关部分。未逐个运行。
Alloc-ST / 肺腺癌 Xenium：推荐出图顺序
1. 用 HEST 和 SpatialData 核对 H&E 与 Xenium 的坐标方向、物理单位和 ROI；把核匹配率和配准误差单列。
2. 主图按 H&E/细胞边界 → Xenium 实测 → GHIST → GHIST+ → Alloc-ST → 误差图排列。同一基因、同一 ROI 共享细胞集合与表达色阶；误差用以零为中心的独立色阶。未匹配或缺测用不同符号，不当作零。
3. 对标图参考 GHIST+ Figure 3 的布局，但用自己的供体盲测口径，作供体配对 PCC、同类型内 PCC 和近邻差幅误差；报告覆盖率。空间图、邻域富集和通讯推断不代替真细胞表达检验。
01｜通用绘图：组织底图、基因表达、细胞轮廓
Squidpy 空间散点：按基因或注释着色  ·  scverse/squidpy
Squidpy 分割图：按细胞掩膜着色  ·  scverse/squidpy
Squidpy 绘图函数实现  ·  scverse/squidpy
SpatialData Plot：图像、形状、点、标签图层 API  ·  scverse/spatialdata-plot
哈佛医学院工作坊：静态空间绘图  ·  ccb-hms/spatial-workshop-python
Seurat 绘图函数实现  ·  satijalab/seurat
Bioconductor / ggplot2 空间绘图总览  ·  lmweber/ggspavis
ggsc 空间图层实现  ·  YuLab-SMU/ggsc
SPATA2 空间表面图函数  ·  theMILOlab/SPATA2
spatialLIBD：基因表达图  ·  LieberInstitute/spatialLIBD
spatialLIBD：组织域与聚类图  ·  LieberInstitute/spatialLIBD
02｜平台实操：Xenium、Visium、CosMx、MERFISH 和 Stereo-seq
Xenium：Python 导入和图层展示  ·  scverse/spatialdata-tutorials
Seurat：成像型空间数据和 Xenium FOV  ·  satijalab/seurat
OSTA：Xenium / Bioconductor 工作流  ·  lmweber/OSTA
SOPA：对比细胞分割结果  ·  prism-oncology/sopa
SOPA：H&E 相关工作流  ·  prism-oncology/sopa
Seurat：传统 Visium 空间表达及组织图  ·  satijalab/seurat
Seurat：Visium HD bin 分析  ·  satijalab/seurat
Seurat：Visium HD 细胞分割版  ·  satijalab/seurat
Visium HD：Python 数据与图层示例  ·  scverse/spatialdata-tutorials
OSTA：Visium HD 细胞分割工作流  ·  lmweber/OSTA
CosMx：Python 数据与图层示例  ·  scverse/spatialdata-tutorials
NanoString：CosMx 空间上下文  ·  Nanostring-Biostats/CosMx-Analysis-Scratch-Space
NanoString：CosMx 细胞多边形  ·  Nanostring-Biostats/CosMx-Analysis-Scratch-Space
MERFISH：Python 数据与图层示例  ·  scverse/spatialdata-tutorials
Stereo-seq：Python 数据与图层示例  ·  scverse/spatialdata-tutorials
Slide-seqV2：表达与聚类空间图  ·  scverse/squidpy
03｜空间统计：SVG、组织域、生态位与解卷积
Moran’s I 空间自相关  ·  scverse/squidpy
nnSVG：空间变异基因检测 R 示例  ·  lmweber/nnSVG
SVGbench：显著 SVG 重叠对比  ·  PYangLab/SVGbench
SVGbench：spot 下采样与秩相关图  ·  PYangLab/SVGbench
BANKSY 空间域绘图  ·  prabhakarlab/Banksy_py
Novae 空间组织域绘图源码  ·  prism-oncology/novae
邻域富集热图  ·  scverse/squidpy
距离–共现曲线  ·  scverse/squidpy
Ripley 空间统计  ·  scverse/squidpy
OSTA：成像型平台邻域分析  ·  lmweber/OSTA
Monkeybread：细胞生态位、距离和密度示例  ·  immunitastx/monkeybread
cell2location 空间细胞丰度图源码  ·  BayraktarLab/cell2location
spacexr/RCTD：Visium 细胞组成示例  ·  dmcable/spacexr
OSTA：空间解卷积  ·  lmweber/OSTA
Tangram：参考细胞映射与空间展示  ·  broadinstitute/Tangram
04｜细胞通讯：配体–受体、连线与空间热点
Squidpy 配体–受体示例  ·  scverse/squidpy
CellChat：空间通讯教程  ·  jinworks/CellChat
CellChat：多样本空间通讯比较  ·  jinworks/CellChat
COMMOT 绘图源码  ·  zcang/COMMOT
LIANA+：空间连通关系可视化  ·  saezlab/liana-py
CellNEST：Visium HD 结果展示  ·  schwartzlab-methods/CellNEST
05｜二维切片配准和交互浏览
HEST：H&E / Xenium 对齐检查  ·  mahmoodlab/HEST
SpatialData：手工地标配准  ·  scverse/spatialdata-tutorials
STalign：跨平台配准与坐标叠加  ·  JEFworks-Lab/STalign
PASTE2 教程：部分重叠切片配准  ·  raphael-group/paste3
Spateo 配准可视化源码  ·  aristoteleo/spateo-release
Vitessce：交互 Xenium 浏览  ·  vitessce/easy_vitessce
napari：交互框选 ROI  ·  scverse/spatialdata-tutorials
BellaVista：成像型空间数据交互浏览入口  ·  pkosuri-lab/BellaVista
HDViewer：Visium HD 多分辨率浏览入口  ·  LuisAlonsoEsteban/HDViewer
06｜肺腺癌实例、模型对标与论文复图
肺癌 Xenium FFPE：社区 Python 工作流  ·  hossainms/xenium-human-lung-cancer-ffpe
肺癌 Xenium FFPE：社区参考映射示例  ·  hossainms/xenium-human-lung-cancer-ffpe
Xenium 肺腺癌：全局聚类代码  ·  RIOTOUS-TOYMAKER/Xenium_LUAD
Xenium 肺腺癌：注释与伪 bulk  ·  RIOTOUS-TOYMAKER/Xenium_LUAD
GHIST Figure 3：论文复图  ·  SydneyBioX/GHIST_figure
GHIST+ Figure 2：局部表达与相关性  ·  SydneyBioX/GHIST_plus
GHIST+ Figure 3：表达预测基准  ·  SydneyBioX/GHIST_plus
GHIST+ Figure 5：单切片与泛癌比较  ·  SydneyBioX/GHIST_plus
CarHE：指标与绘图实现；默认测试检索库不适合盲测  ·  Jwzouchenlab/CarHE
CarHE：Grad-CAM 可视化入口  ·  Jwzouchenlab/CarHE
DeepSpot 仓库：Xenium 单细胞推理示例  ·  ratschlab/DeepSpot
10x Visium HD 结直肠癌整套论文复图脚本  ·  10XGenomics/HumanColonCancer_VisiumHD
空间平台比较：Figure 4 复图  ·  dpcook/spatial_benchmark
Xenium 论文图：标志基因和程序空间图（小鼠）  ·  BayraktarLab/sci-atlas
SEA-AD：MERFISH 基因空间散点  ·  AllenInstitute/SEA-AD_2024
SEA-AD：MERFISH 与 snRNA-seq 比较热图  ·  AllenInstitute/SEA-AD_2024
HEST：组织切片数据和空间可视化  ·  mahmoodlab/HEST
HEST：批次效应可视化  ·  mahmoodlab/HEST
07｜已读论文：图号、绘图实现与作者示例
Path2Space Fig. 3 / Table S3：Visium 基准分析  ·  eldadshulman/path2space-extended
Path2Space Fig. 4C、4D、S5B：细胞组成  ·  eldadshulman/path2space-extended
Path2Space Fig. 4E、4F、S5G、S5H：类型内表达相关  ·  eldadshulman/path2space-extended
Path2Space Fig. 2G：FF 与 FFPE 泛化  ·  eldadshulman/path2space-extended
Path2Space：spatiotype 与生存分析；未逐面板确认  ·  eldadshulman/path2space-extended
Path2Space：治疗响应分析；未逐面板确认  ·  eldadshulman/path2space-extended
Path2Space：HER2 空间异质性；未逐面板确认  ·  eldadshulman/path2space-extended
Path2Space：预测示例，非论文逐图脚本  ·  eldadshulman/path2space-companion
Thor Fig. 2：相似度比较  ·  biopzhang/thor_scripts_ncomm
Thor Fig. 2：簇平均表达  ·  biopzhang/thor_scripts_ncomm
Thor Fig. 3：纤维化比例  ·  biopzhang/thor_scripts_ncomm
Thor Fig. 4：血管标志  ·  biopzhang/thor_scripts_ncomm
Thor Fig. 4：分层差异表达  ·  biopzhang/thor_scripts_ncomm
Thor Figs. 5–6：DCIS 分析  ·  biopzhang/thor_scripts_ncomm
Thor Supp. Fig. 5：MERFISH  ·  biopzhang/thor_scripts_ncomm
Thor Supp. Fig. 6：Xenium 对照  ·  biopzhang/thor_scripts_ncomm
Thor Supp. Fig. 10：Hotspot 模块  ·  biopzhang/thor_scripts_ncomm
STimage：作者主图与补图目录（逐图进入）  ·  BiomedicalMachineLearning/STimage
STimage Fig. 2：基准及对应 notebooks  ·  BiomedicalMachineLearning/STimage
STimage Fig. 3：面板 a–d notebooks  ·  BiomedicalMachineLearning/STimage
FineST：绘图函数，非逐图映射  ·  StatBiomed/FineST
FineST：NPC 分析示例  ·  StatBiomed/FineST
FineST：CRC 数据训练及补全示例  ·  StatBiomed/FineST
LUNA：二维空间重建评估绘图  ·  mlbio-epfl/LUNA
LUNA：二维 MERFISH 示例，非 H&E 预测  ·  mlbio-epfl/LUNA
PathoSig：生存、治疗与混淆矩阵源码，未逐图编号  ·  ZhoulabCPH/PathoSig
PH2ST：模型仓库入口，未核实逐图复现脚本  ·  NIUYI0511/PH2ST
RankByGene：训练与推理入口，未核实逐图复现脚本  ·  winston52/RankByGene
DeepSpot2Cell：二维细胞预测示例，非逐图复现  ·  ratschlab/DeepSpot2Cell
Alpha Spatial：作者的治疗响应复算代码，未确认对应图号  ·  xiyangwhu/Alpha-Spatial
Alpha Spatial：表达导出，不是论文绘图脚本  ·  xiyangwhu/Alpha-Spatial
Tangram：空间对照和映射绘图实现，非逐图复现  ·  broadinstitute/Tangram
GHIST Fig. 2：面板 a–d、e–g 与对应公开数据  ·  SydneyBioX/GHIST_figure
GHIST Fig. 4：已公开的 b、c 面板 R 脚本及数据  ·  SydneyBioX/GHIST_figure
GHIST Fig. 5：面板 a、b–c、d 及 CNA 代码  ·  SydneyBioX/GHIST_figure
GHIST Supp. Fig. 19：分割影响及配套数据  ·  SydneyBioX/GHIST_figure
GHIST+ Fig. 4：面板补全和消融  ·  SydneyBioX/GHIST_plus
GHIST 作者补图脚本：suppfigure10_selected_gene_TCGA / panel.R  ·  SydneyBioX/GHIST_figure
GHIST 作者补图脚本：suppfigure11_more_marker_gene_TCGA / panel.R  ·  SydneyBioX/GHIST_figure
GHIST 作者补图脚本：suppfigure14_KM_tcga / panel.R  ·  SydneyBioX/GHIST_figure
GHIST 作者补图脚本：suppfigure15_volcano_cluster1_cluster2 / panel.R  ·  SydneyBioX/GHIST_figure
GHIST 作者补图脚本：suppfigure16_KM_cluster1_cluster2 / panel_a.R  ·  SydneyBioX/GHIST_figure
GHIST 作者补图脚本：suppfigure16_KM_cluster1_cluster2 / panel_b.R  ·  SydneyBioX/GHIST_figure
GHIST 作者补图脚本：suppfigure18_impact_training_data / panel_a_b_c_d.R  ·  SydneyBioX/GHIST_figure
GHIST 作者补图脚本：suppfigure19_impact_segmentation / panel_a_b_c_d.R  ·  SydneyBioX/GHIST_figure
GHIST 作者补图脚本：suppfigure1_ablation / panel_a_b_c.R  ·  SydneyBioX/GHIST_figure
GHIST 作者补图脚本：suppfigure20_impact_celltype_annotation / panel_a_b_c.R  ·  SydneyBioX/GHIST_figure
GHIST 作者补图脚本：suppfigure21_impact_CZI / panel_a_b_c.R  ·  SydneyBioX/GHIST_figure
GHIST 作者补图脚本：suppfigure22_impact_patch_size / panel_a_b_c.R  ·  SydneyBioX/GHIST_figure
GHIST 作者补图脚本：suppfigure23_impact_lmorph / panel_a_b_c.R  ·  SydneyBioX/GHIST_figure
GHIST 作者补图脚本：suppfigure2_ablation_multiple_breastcancer / panel_a_b_c.R  ·  SydneyBioX/GHIST_figure
GHIST 作者补图脚本：suppfigure3_additional_marker_celltype_breast1_breast2 / panel.R  ·  SydneyBioX/GHIST_figure
GHIST 作者补图脚本：suppfigure4_hvg_breast1_breast2 / panel_a_b.R  ·  SydneyBioX/GHIST_figure
GHIST 作者补图脚本：suppfigure5_lung_prediction / panel_a_b.R  ·  SydneyBioX/GHIST_figure
GHIST 作者补图脚本：suppfigure6_melanoma_prediction / panel_a_b.R  ·  SydneyBioX/GHIST_figure
GHIST 作者补图脚本：suppfigure9_ghist_istar_compare / panel_a_b.R  ·  SydneyBioX/GHIST_figure
GHIST 作者补图脚本：Supplementary Figure 7 / Supplementary_Figure7.Rmd  ·  SydneyBioX/GHIST_figure
GHIST 作者补图脚本：Supplementary Figure 8 / Supplementary_Figure8.Rmd  ·  SydneyBioX/GHIST_figure
08｜继续扩展的索引
按类别维护的空间转录组工具目录  ·  p-gueguen/Spatial_transcriptomics_tools
单细胞资源目录，用于继续检索  ·  seandavi/awesome-single-cell
09｜论文复图覆盖缺口
CarHE：已有评测与 Grad-CAM 实现，但未核实正式版逐图代码。FineST、LUNA、Tangram、PathoSig、Alpha Spatial：已定位示例或对应分析，不能据此宣称主图、补图全部覆盖。PH2ST、RankByGene：只确认模型仓库。
HEiST ｜ 核实到预印本记录，未定位作者逐图代码。
PICASSO ｜ 未核实原论文逐图代码；相关第三方实现不冒充原版。
Pan-tumor spatial transcriptomics ｜ 未核实作者逐图代码。
PRISM · NSCLC 治疗响应 ｜ 未核实逐图代码；不能使用同名 PRISM 空间成像仓库代替。
STMoE · 肺组织预测 ｜ 未核实逐图代码；搜索到同名但不相关的模型。
SPADE ｜ 未核实逐图代码；形态表征权重不等同绘图代码。
MINT ｜ 未核实逐图代码。
Predicting spatial transcriptomics from histology images: EXO 综述 ｜ 综述示意图不等同分析输出，未核实绘图源码。
```
