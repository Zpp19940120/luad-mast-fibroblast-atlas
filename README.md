# Lung adenocarcinoma after neoadjuvant chemoimmunotherapy

[Project site](https://zpp19940120.github.io/luad-mast-fibroblast-atlas/) · [Analysis guide](GUIDE.md) · [Dataset records](DATASETS.md)

This repository contains the analysis and plotting code for a study of mast cells, fibroblasts and CD8⁺ T cells in resected lung adenocarcinoma. The single-cell and spatial cohorts comprise different patients. The analyses connect cell composition with matrix remodelling, spatial distributions, T-cell states and clinical outcomes. Ligand–receptor predictions describe candidate interactions.

## Start here

```bash
python pipeline.py verify
```

Verification reads the source files only. It needs Python 3.10 or later and no patient data. Set the environment variable `LUAD_ROOT` to a separate private location before using `python pipeline.py prepare`. See the [guide](GUIDE.md) for the input contract, dependency order and data-access requirements.

## Figure index

| Figure | Analysis | Entry point |
| --- | --- | --- |
| 1 | Atlas and cellular co-occurrence | [Figure1_atlas.R](Figure1_atlas.R) |
| 2 | Mast, fibroblast and T-cell states | [Figure2_subtypes.R](Figure2_subtypes.R) |
| 3 | M4-associated fibroblast response | [Figure3_communication.R](Figure3_communication.R) |
| 4 | Receptors and matrix programmes | [Figure4_receptor_ecm.R](Figure4_receptor_ecm.R) |
| 5 | CD8 spatial distribution | [Figure5_spatial.R](Figure5_spatial.R) |
| 6 | CD8 transcriptional states | [Figure6_cd8_states.R](Figure6_cd8_states.R) |
| 7 | Candidate fibroblast signals | [Figure7_ligand_screen.R](Figure7_ligand_screen.R) |
| 8 | Clinical outcomes | [Figure8_clinical.R](Figure8_clinical.R) |
| S1 | Annotation reproducibility | [FigureS1_annotation.R](FigureS1_annotation.R) |
| S2 | External immune-cell analysis | [FigureS2_analysis.R](FigureS2_analysis.R) |
| S3 | Regulatory networks | [FigureS3_regulons.R](FigureS3_regulons.R) |
| S4 | Perturbation reference studies | [FigureS4_run.R](FigureS4_run.R) |
| S5 | Spatial and clonal evidence | [FigureS5_run.R](FigureS5_run.R) |
| S6 | Persistent stimulation | [FigureS6_run.R](FigureS6_run.R) |
| S7 | Recurrence and disease control | [FigureS7_outcomes.R](FigureS7_outcomes.R) |

## Access and reproducibility

All patient records, expression matrices, case-level assignments and controlled-access data remain outside this code release. Scripts retain study-specific quality thresholds and cohort-size checks. Running an entire figure requires the relevant inputs, including private or authorized data for some steps. The source checks test integrity and syntax, not numerical replication. No patient-level correspondence is used to join the two internal cohorts.

## Maintenance

Use issues for code questions and proposed changes. Remove personal information and file locations before sharing an error report. Do not attach case records or expression matrices. The site is static and is served from `index.html` on the main branch.

