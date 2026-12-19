# Reproduction guide

## Execution environment

Use Python 3.10+ and R 4.4+ with UTF-8 support. Install R packages through CRAN, Bioconductor or the relevant package project. Principal dependencies include Matrix, data.table, Seurat, SeuratObject, SCP, harmony, Rcpp, RcppHNSW, RhpcBLASctl, igraph, irlba, uwot, ggplot2, gtable, scales, readxl, RANN, rhdf5, matrixStats, edgeR, limma, fgsea, msigdbr, nichenetr, CellChat, decoupleR, ranger, nnls, survival, metafor, cmprsk, AnnotationDbi, hgu133plus2.db, png and pdftools. Harmony 1.2.4 was used for integration. Retain the study gene sets and original reference network versions.

The t-SNE and supplementary utilities also use Python with NumPy, SciPy, pandas, openTSNE, matplotlib, Pillow, h5py, PyMuPDF and a C++ compiler with zlib. The matrix extractors have study-specific dimensions. Review system dependencies before running them. Individual scripts can use additional packages named in their imports.

## Input contract

Set `LUAD_ROOT` outside the code checkout. Run `python pipeline.py prepare` to stage the companion scripts. A private tree contains three logical areas, `inputs`, `analysis` and `results`. Keep all generated files there. Entries below are relative to that tree.

| Input | Expected contents |
| --- | --- |
| `inputs/sc/patients.csv` | One row per internal single-cell specimen in study order. Columns `sample_id,batch,pathology,rec`. Use coded SC identifiers matching the pattern SC- followed by digits. Use MPR, pCR or NMPR for pathology. |
| `inputs/sc/{sample_id}` | Gzipped Matrix Market counts, features and barcodes in 10x format. |
| `inputs/spatial/sections.csv` | Independent spatial manifest with `pid,letter,pathology,imaging`. Use ST- followed by digits. Sort filenames consistently with the display order, and use the original section order for spatial windows. Do not match SC and ST suffixes. |
| `inputs/spatial/{pid}` | `filtered_feature_bc_matrix.h5` and `spatial/tissue_positions.csv`. |
| `inputs/geo/{accession}` | Original GEO files with their public names, including the metadata and expression files called by the scripts. For S2 provide the curated eligibility manifest under the GEO input area and set `S2_REEXTRACT=1` when regenerating the counts. |
| `analysis/Figure3/networks/网络` | NicheNet human receptor network and ligand–target matrix from Zenodo. Supply MSigDB collections, CellChatDB and local annotation resources as referenced by each module. |
| `inputs/survival`, `inputs/clinical`, `inputs/clinical_extra`, `inputs/immunotherapy`, `inputs/response` | Harmonized matrices, survival, endpoint and treatment annotations keyed to the matching cohort. OAK and POPLAR require authorized access. Registry records alone do not supply the expression matrices. |
| `results/Figure{number}/scripts/inputs` | Supplement-specific inputs, including perturbation, spatial, sorted-cell and clinical annotations. Preserve file names used in the companion scripts. |

## Order and scope

1. Start with `python pipeline.py 1`. Follow the numbered main analyses through 8. Figure 1 also has a separate rendering script. The original analysis scripts use checkpoints and precomputed resources. Preserve study-specific sample order, mapping tables, annotation objects and plotting assets. For each completed step, review the derived tables before promoting them to the corresponding `results/Figure{number}/tables` for later modules.
2. Use the S1–S7 entry points after the corresponding main analysis. S2 precedes S6. S3 and S4 precede S5. S6 precedes S7. The S4 download helper prepares public references. S5 uses spatial segmentation and clonotype annotations. The S6 helper scripts use separate stimulation and sorted-cell references.
3. Check n, denominators, model contrasts and missing data against the reported figure. MPR+ pools MPR and pCR. Figure 2 uses within-lineage fractions. Figure 8 joint groups use all annotated cells. Bulk ECM−CD8A describes the relative strength of matrix and CD8 expression.
4. The pipeline stages scripts and launches the requested analysis. It does not redistribute private inputs, generate a new patient crosswalk or automatically fetch restricted datasets. Precomputed reference tables and archives must be supplied separately. Do not use the study-specific cutoffs as defaults for a new study without review.

## Releasing changes

Edit the scripts and regenerate the source hashes using `python checks.py --renew` after reviewing changes. Use `python checks.py` and `python pipeline.py verify` to check source integrity. Where available the checks also invoke R to parse all R files. Run analytical tests on authorized local infrastructure. Publish only de-identified code and documentation.

