# Shisa7 paper reproduction (GSE280431)

This repo provides an end-to-end, reproducible pipeline to reproduce the key computational findings in:
**Ellis RJ et al., Biological Psychiatry (2025)** — identifying **SHISA7** as a top predictive gene for heroin use from human OFC transcriptome data.

## Data
- GEO Series: **GSE280431** (human OFC FPKM + rat raw counts)  
  Download directly from GEO, or via `scripts/10_geo_download.sh` (optional).

## Quickstart (counts/meta -> DEG -> ML -> enrichment -> PPI -> report)
1. Create environment
```bash
conda env create -f environment.yml
conda activate shisa7-repro
```

2. Put your input files:
- `data/raw/counts.tsv`  (gene x sample raw counts OR FPKM/normalized matrix; see README below)
- `data/raw/meta.tsv`    (sample_id + label columns)

3. Run
```bash
bash run_all.sh
```

Outputs are written to `results/`.

## GEO inputs
GEO provides:
- `GSE280431_ofc_human_fpkm.csv.gz` (human OFC expression)
- `GSE280431_rat_raw_counts.csv.gz` (rat OFC raw counts)

For human FPKM, you can either:
- run ML directly on the provided FPKM (recommended to match the paper), or
- (optional) if you obtain raw counts from SRA, run DESeq2 as well.

## Repro notes
- The Supplementary Material describes the ML cross-validation design and feature-importance methods (ANOVA F-test, Gini, Shapley) and the human OFC RNA-seq description.

## License
MIT
