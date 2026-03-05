#!/usr/bin/env bash
set -euo pipefail

CONFIG=configs/config.yaml

python scripts/00_validate_inputs.py data/raw/counts.tsv data/raw/meta.tsv

mkdir -p results/deg results/enrichment results/ppi results/reports results/ml

Rscript scripts/01_deseq2_deg.R   --counts data/raw/counts.tsv   --meta data/raw/meta.tsv   --out_dir results/deg   --pos_label heroin

python scripts/02_ml_feature_select.py ${CONFIG}

Rscript scripts/03_enrichment_clusterprofiler.R   --deg_tsv results/deg/deseq2_results.tsv   --out_dir results/enrichment   --padj 0.05   --top_n 20

Rscript scripts/04_ppi_stringdb.R   --gene_list_csv results/ml/top_10_shap_xgb.csv   --out_dir results/ppi   --score 400

python scripts/05_make_report.py

echo "ALL DONE."
