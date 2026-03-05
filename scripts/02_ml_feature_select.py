import yaml, sys, json
import numpy as np
import pandas as pd
from pathlib import Path
from sklearn.model_selection import train_test_split
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import Pipeline
from sklearn.metrics import roc_auc_score, balanced_accuracy_score, f1_score
from sklearn.feature_selection import f_classif
from sklearn.ensemble import RandomForestClassifier
from xgboost import XGBClassifier
import shap

cfg = yaml.safe_load(open(sys.argv[1], "r", encoding="utf-8"))

counts_path = Path(cfg["inputs"]["counts_tsv"])
meta_path = Path(cfg["inputs"]["meta_tsv"])
seed = int(cfg["analysis"]["seed"])
test_size = float(cfg["analysis"]["test_size"])
top_k_list = list(cfg["analysis"]["top_k_list"])
pos_label = cfg["analysis"]["label_positive"]

out_dir = Path("results/ml")
out_dir.mkdir(parents=True, exist_ok=True)

counts = pd.read_csv(counts_path, sep="\t")
meta = pd.read_csv(meta_path, sep="\t")

gene_col = counts.columns[0]
counts = counts.set_index(gene_col)

counts = counts[meta["sample_id"].astype(str).tolist()]

# If matrix already normalized (e.g., FPKM), log1p helps stabilize anyway.
# If raw counts, this behaves like log1p(CPM).
lib_size = counts.sum(axis=0).replace(0, np.nan)
cpm = (counts.div(lib_size, axis=1) * 1e6).fillna(0.0)
X = np.log1p(cpm).T  # samples x genes

y = (meta["label"].astype(str) == pos_label).astype(int).values

X_train, X_test, y_train, y_test = train_test_split(
    X, y, test_size=test_size, random_state=seed, stratify=y
)

def eval_binary(proba, y_true, thr=0.5):
    pred = (proba >= thr).astype(int)
    return {
        "auroc": float(roc_auc_score(y_true, proba)),
        "bal_acc": float(balanced_accuracy_score(y_true, pred)),
        "f1": float(f1_score(y_true, pred))
    }

# 1) ANOVA F-test ranking
F, _p = f_classif(X_train, y_train)
anova_rank = pd.Series(F, index=X.columns).sort_values(ascending=False)

# 2) RF Gini importance ranking
rf = RandomForestClassifier(
    n_estimators=800, random_state=seed, n_jobs=-1, class_weight="balanced"
)
rf.fit(X_train, y_train)
rf_rank = pd.Series(rf.feature_importances_, index=X.columns).sort_values(ascending=False)

# 3) SHAP ranking with XGBoost
xgb = XGBClassifier(
    n_estimators=600, max_depth=4, learning_rate=0.03,
    subsample=0.8, colsample_bytree=0.8,
    reg_lambda=1.0, random_state=seed, n_jobs=-1,
    eval_metric="logloss"
)
xgb.fit(X_train, y_train)
explainer = shap.TreeExplainer(xgb)
shap_vals = explainer.shap_values(X_train)
shap_rank = pd.Series(np.abs(shap_vals).mean(axis=0), index=X.columns).sort_values(ascending=False)

rankers = {"anova_f": anova_rank, "rf_gini": rf_rank, "shap_xgb": shap_rank}
metrics = {}

for name, rank in rankers.items():
    metrics[name] = {}
    for k in top_k_list:
        genes = rank.head(k).index.tolist()

        model = Pipeline([
            ("scaler", StandardScaler(with_mean=True, with_std=True)),
            ("clf", XGBClassifier(
                n_estimators=400, max_depth=3, learning_rate=0.05,
                subsample=0.9, colsample_bytree=0.9,
                reg_lambda=1.0, random_state=seed, n_jobs=-1,
                eval_metric="logloss"
            ))
        ])
        model.fit(X_train[genes], y_train)
        proba = model.predict_proba(X_test[genes])[:, 1]
        metrics[name][f"top_{k}"] = eval_binary(proba, y_test, thr=0.5)

        pd.DataFrame({"gene": genes, "ranker": name}).to_csv(
            out_dir / f"top_{k}_{name}.csv", index=False
        )

with open(out_dir / "metrics.json", "w", encoding="utf-8") as f:
    json.dump(metrics, f, ensure_ascii=False, indent=2)

top50 = pd.DataFrame({
    "anova_f": anova_rank.head(50).index,
    "rf_gini": rf_rank.head(50).index,
    "shap_xgb": shap_rank.head(50).index
})
top50.to_csv(out_dir / "top50_by_ranker.csv", index=False)

print("OK: ML feature selection + evaluation done.")
