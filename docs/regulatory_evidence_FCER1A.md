# FCER1A regulatory annotation review

## Scope

A manual review of FCER1A in ENCODE SCREEN was performed to inspect candidate cis-regulatory elements (cCREs) around the gene. The locus was viewed on GRCh38.

## Elements noted during the review

- `EH38E1389734`: promoter-class cCRE, chr1:159,302,139–159,302,404 (GRCh38).
- `EH38E2842327`: promoter-class cCRE, chr1:159,302,420–159,302,621 (GRCh38).
- `EH38E2842328`: nearby proximal enhancer-class cCRE noted in the browser review.
- `EH38E2842321`: nearby CA-CTCF-class element noted in the browser review.

For `EH38E1389734`, the aggregate maximum scores noted during inspection were DNase 2.83, ATAC 1.70, H3K4me3 2.17, H3K27ac 1.76 and CTCF 1.50. These are aggregate maxima and must not be interpreted as dendritic-cell-specific scores.

In the inspected biosample rows, H3K27ac was 1.77 for a dendritic-cell sample and 1.58 for a CD14+ monocyte sample. H3K4me3 was observed in multiple biosamples, including mononuclear cells, common myeloid progenitors, CD14+ monocytes and dendritic cells. The strongest ATAC and DNase observations were not uniquely dendritic-cell-specific.

No usable transcription-factor motif result was obtained in the manual review. This should be described as unavailable in that review, not as evidence that motifs are absent.

## Interpretation

The inspected SCREEN records support the presence of promoter-class regulatory annotations and immune-cell chromatin activity around FCER1A. The evidence is mixed across biosamples and **does not demonstrate a dendritic-cell-specific promoter**. Further systematic analysis and experimental validation would be required to test cell-type-selective regulatory activity.

## Genome-build caution

The supplied 10x matrix is associated with hg19, whereas the SCREEN locus was inspected on GRCh38. Coordinates from these builds must not be directly compared. Use a documented liftOver procedure if coordinate-level comparison is required.

## Source

ENCODE SCREEN: https://screen.encodeproject.org/
