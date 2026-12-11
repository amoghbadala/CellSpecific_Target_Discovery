# Computational Discovery of Cell-Type-Enriched Targets for Precision Gene Editing

## Project Overview

This project uses publicly available human peripheral blood mononuclear cell (PBMC) single-cell RNA sequencing data to explore genes enriched in specific immune-cell populations.

The analysis prioritises **FCER1A** as an exploratory candidate associated with a small dendritic-like cell cluster and compares its expression with **CLEC10A** and **CD1C**. It also investigates publicly available regulatory annotations around the FCER1A genomic locus using ENCODE SCREEN.

**This is an exploratory computational prioritisation study. It does not demonstrate cell-specific promoter activity, delivery specificity, editing specificity, or therapeutic efficacy.**

## Dataset

- **Source:** 10x Genomics – PBMC 3K
- **Input:** Filtered gene-expression matrix (`matrix.mtx`, `genes.tsv`, `barcodes.tsv`)
- **Data type:** Processed count matrix, not raw FASTQ sequencing reads
- **Genome reference:** hg19
- **Download:** [10x Genomics PBMC 3K filtered gene-expression matrix](https://cf.10xgenomics.com/samples/cell-exp/1.1.0/pbmc3k/pbmc3k_filtered_gene_bc_matrices.tar.gz)

See [`data/README.md`](data/README.md) for dataset provenance and download instructions.

## Analysis Workflow

1. Load the filtered 10x Genomics matrix into Seurat.
2. Perform quality control and filter low-quality cells.
3. Normalise expression, identify variable features, scale data and perform PCA.
4. Construct a nearest-neighbour graph, cluster cells and visualise them using UMAP.
5. Identify cluster marker genes and inspect canonical immune-cell markers.
6. Assign provisional cell-type labels based on marker expression.
7. Identify exploratory cluster-enriched genes using adjusted significance, detection fractions and log fold change.
8. Compare FCER1A, CLEC10A and CD1C expression across annotated cell groups.
9. Investigate regulatory annotations around FCER1A using ENCODE SCREEN.

## Main Exploratory Findings

After the selected quality-control filters, **2,638 cells** were retained and **9 clusters** were identified.

One cluster containing **32 cells** was provisionally annotated as dendritic-like based on marker expression.

The proportion of cells expressing the three selected candidate genes in this cluster was:

| Gene | Dendritic-like cells expressing gene |
|---|---:|
| FCER1A | 81.2% |
| CLEC10A | 68.8% |
| CD1C | 56.2% |

FCER1A showed the highest proportion of expressing cells among these three candidates and was therefore prioritised for further exploratory investigation. CLEC10A and CD1C were retained as comparators.

These results are based on only 32 provisionally annotated cells and should not be interpreted as robust population-wide estimates.

## Regulatory Annotation: FCER1A

ENCODE SCREEN identifies promoter-class candidate cis-regulatory elements at the FCER1A locus.

The inspected chromatin evidence was mixed across immune-cell biosamples and did not establish dendritic-cell-specific promoter activity.

Aggregate maximum scores are not cell-type-specific measurements, and individual biosample signals do not independently demonstrate promoter specificity.

Further regulatory analysis and experimental validation would be required before making claims about cell-specific promoter function.

See [`docs/regulatory_evidence_FCER1A.md`](docs/regulatory_evidence_FCER1A.md) for the investigation details.

## Repository Structure

```text
cell-specific-target-discovery/
│
├── README.md
├── CITATION.cff
├── .gitignore
├── session_info.txt
│
├── data/
│   └── README.md
│
├── docs/
│   └── regulatory_evidence_FCER1A.md
│
├── scripts/
│   └── complete.script
│
└── results/
    ├── plots/
    │   └── 9 PDF figures
    ├── tables/
    │   └── 6 CSV result tables
    └── Cell_Specific_Target_Discovery.xlsx
```

The raw dataset and intermediate Seurat objects are not included in the repository. The dataset can be downloaded separately using the link above.

## Reproducing the Analysis

The analysis was performed in R using Seurat and supporting packages.

To reproduce the analysis:

1. Install R and RStudio.
2. Download and extract the 10x Genomics PBMC 3K filtered matrix.
3. Install the R packages required by `scripts/complete.script`.
4. Open the script in RStudio.
5. Set the working directory to the project root and follow the script's execution instructions.

The `session_info.txt` file records the R and package environment used for the analysis.

Independent reproduction has not yet been verified on a clean environment.

## Limitations

- The dataset is a relatively small, processed PBMC 3K dataset rather than raw sequencing data.
- Cell identities were assigned provisionally using marker expression; independent reference-based annotation has not been performed.
- The dendritic-like cluster contains only 32 cells, making expression estimates sensitive to individual cells and sampling.
- Gene-expression enrichment does not establish promoter specificity or cell-specific gene-editing activity.
- The ENCODE SCREEN evidence reviewed for FCER1A is mixed and does not establish dendritic-cell-specific regulatory activity.
- Candidate-ranking thresholds and the specificity score are exploratory and have not been experimentally validated.
- Independent datasets, stronger cell-type annotation, regulatory-element validation and experimental testing are needed before biological or therapeutic conclusions can be made.

## Project Status

Exploratory single-cell RNA-seq analysis, candidate prioritisation, regulatory annotation review and GitHub repository packaging completed.

Further validation and independent reproducibility testing remain future steps.

## Acknowledgements

The expression dataset was obtained from the publicly available 10x Genomics PBMC 3K resource. Regulatory annotations were investigated using ENCODE SCREEN.

Please consult and cite the original dataset and resource documentation when reusing these data.
