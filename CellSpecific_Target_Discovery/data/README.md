# Data provenance

This project uses the publicly available **10x Genomics PBMC 3K filtered gene-expression matrix**.

- Download URL: https://cf.10xgenomics.com/samples/cell-exp/1.1.0/pbmc3k/pbmc3k_filtered_gene_bc_matrices.tar.gz
- Expected extracted files: `matrix.mtx`, `genes.tsv`, and `barcodes.tsv` (inside the `hg19` directory in the archive).
- This is a processed, filtered count matrix. It is **not** raw FASTQ data and does not allow read-level processing to be reproduced.

The dataset is not committed to this repository. Download it from the source above and place the extracted matrix in the path expected by the analysis script. Check the script for the exact directory structure before running it.

Record the download date and any changes to the input files when reproducing the analysis.
