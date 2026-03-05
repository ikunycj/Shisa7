import pandas as pd
import sys
from pathlib import Path

counts_path = Path(sys.argv[1])
meta_path = Path(sys.argv[2])

counts = pd.read_csv(counts_path, sep="\t")
meta = pd.read_csv(meta_path, sep="\t")

if counts.shape[1] < 3:
    print("ERROR: counts.tsv 至少应包含：gene + >=2个样本列")
    sys.exit(1)

first = counts.columns[0].lower()
if first not in ["gene", "genes", "symbol", "gene_symbol", "id"]:
    print("ERROR: counts.tsv 第一列应为基因名列（gene/symbol/id）。")
    sys.exit(1)

if "sample_id" not in meta.columns or "label" not in meta.columns:
    print("ERROR: meta.tsv 必须包含 sample_id 和 label 两列")
    sys.exit(1)

sample_cols = [str(c) for c in counts.columns[1:]]
meta_samples = meta["sample_id"].astype(str).tolist()

missing_in_meta = sorted(set(sample_cols) - set(meta_samples))
missing_in_counts = sorted(set(meta_samples) - set(sample_cols))

if missing_in_meta:
    print("ERROR: counts里这些样本在meta里不存在:", missing_in_meta)
    sys.exit(1)
if missing_in_counts:
    print("ERROR: meta里这些样本在counts里不存在:", missing_in_counts)
    sys.exit(1)

print("OK: inputs validated.")
