"""CellTypist automatic labels next to the clusters. Tutorial: github.com/Teichlab/celltypist docs/notebook/celltypist_tutorial.ipynb
Run: python 13_celltypist.py params.json   (models are downloaded on first use)"""
import json, sys
from pathlib import Path
import celltypist
import matplotlib.pyplot as plt
import numpy as np
import scanpy as sc
from celltypist import models

P = dict(input="results/scanpy/clustered.h5ad", out="results/celltypist", model=None,   # e.g. "Immune_All_Low.pkl": same species and tissue
         compare="leiden", layer="counts")
if len(sys.argv) > 1:
    P.update(json.loads(Path(sys.argv[1]).read_text()))
assert P["model"], "set model; models.models_description() lists them"
out = Path(P["out"]); (out / "figures").mkdir(parents=True, exist_ok=True)
sc.settings.autoshow = False
adata = sc.read_h5ad(P["input"])
adata.X = adata.layers[P["layer"]].copy()          # CellTypist wants log1p of counts scaled to 10,000 (scanpy's tutorial scales to the median)
sc.pp.normalize_total(adata, target_sum=1e4); sc.pp.log1p(adata)
if not Path(P["model"]).exists(): models.download_models(model=P["model"])
pred = celltypist.annotate(adata, model=P["model"], majority_voting=True)
adata = pred.to_adata()
sc.pl.umap(adata, color=[P["compare"], "predicted_labels", "majority_voting"], legend_loc="on data", show=False)
plt.gcf().savefig(out / "figures" / "umap.pdf", bbox_inches="tight"); plt.close("all")
celltypist.dotplot(pred, use_as_reference=P["compare"], use_as_prediction="majority_voting", show=False)
plt.gcf().savefig(out / "figures" / "dotplot.pdf", bbox_inches="tight")
adata.obs[["predicted_labels", "majority_voting", "conf_score"]].to_csv(out / "labels.csv")
print("median confidence:", round(float(np.median(adata.obs.conf_score)), 2), "; a type missing from the model is forced onto its nearest label")
