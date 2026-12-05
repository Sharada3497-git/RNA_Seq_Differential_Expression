# RNA-Seq Differential Gene Expression Analysis

## Project Overview
This project performs differential gene expression analysis using RNA-sequencing data to identify genes that show significant expression differences between Invasive Ductal Carcinoma (IDC) and normal breast tissue samples.

## Dataset
- **Source:** NCBI Gene Expression Omnibus (GEO)
- **GEO Accession:** GSE47462
- **Genes:** 22,775
- **Samples selected:** 18 (9 IDC and 9 normal)

## Tools and Technologies
- R
- RStudio
- DESeq2
- ggplot2
- pheatmap

## Workflow
1. Downloaded and imported raw gene count data.
2. Selected IDC and normal samples.
3. Performed data preprocessing.
4. Conducted differential gene expression analysis using DESeq2.
5. Identified significantly upregulated and downregulated genes.
6. Generated visualizations.

## Results
Using the selected criteria (adjusted p-value < 0.05 and absolute log2 fold change > 1):
- Total significant genes: 1,288
- Upregulated genes: 556
- Downregulated genes: 732

## Visualizations
- Volcano Plot
- Heatmap of Top 30 Genes
- PCA Plot
- MA Plot

## Files
- `scripts/` – R analysis scripts
- `results/` – Differential expression result files
- `graphs/` – Generated plots
- `data/` – Dataset files, if included

## Important Note
Sample selection and pairing should be checked against the original GEO sample metadata before drawing final biological conclusions.

## Acknowledgement
This repository contains a shared educational project. Contributors should be credited appropriately.
