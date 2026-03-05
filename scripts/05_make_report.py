import json
import pandas as pd
from pathlib import Path

ml_dir = Path("results/ml")
deg_dir = Path("results/deg")

metrics = json.loads((ml_dir / "metrics.json").read_text(encoding="utf-8"))
top50 = pd.read_csv(ml_dir / "top50_by_ranker.csv")
deg = pd.read_csv(deg_dir / "deseq2_results.tsv", sep="\t")

def find_rank(gene):
    out = {}
    gene = gene.upper()
    for col in top50.columns:
        vals = top50[col].astype(str).str.upper().values
        if gene in vals:
            out[col] = int(list(vals).index(gene)) + 1
    return out

shisa7_rank = find_rank("SHISA7")

md = []
md.append("# Shisa7 复现结果报告（自动生成）\n")
md.append("## 1) ML 指标\n")
md.append("```json\n" + json.dumps(metrics, ensure_ascii=False, indent=2) + "\n```\n")

md.append("## 2) SHISA7 排名（若出现在 Top50）\n")
md.append(str(shisa7_rank) + "\n")

md.append("## 3) DEG：SHISA7 的差异结果（若存在）\n")
row = deg[deg["gene"].astype(str).str.upper()=="SHISA7"]
md.append(row.to_string(index=False) if len(row) else "未检测到 SHISA7（基因名不匹配或过滤掉）。")
md.append("\n")

(Path("results/reports")).mkdir(parents=True, exist_ok=True)
(Path("results/reports") / "report.md").write_text("\n".join(md), encoding="utf-8")
print("OK: report generated -> results/reports/report.md")
