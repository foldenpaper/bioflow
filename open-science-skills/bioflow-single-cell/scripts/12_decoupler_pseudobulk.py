"""Pseudobulk DE with decoupler + PyDESeq2, then TF / pathway activity. Figures: dc.pl and PyDESeq2's own.
Tutorial: https://decoupler.readthedocs.io/en/latest/notebooks/scell/rna_psbk.html ; PyDESeq2: examples/plot_pasilla.py
Run: python 12_decoupler_pseudobulk.py params.json"""
import json, sys
from pathlib import Path
import decoupler as dc
import matplotlib.pyplot as plt
import pandas as pd
import scanpy as sc
from pydeseq2.dds import DeseqDataSet
from pydeseq2.default_inference import DefaultInference
from pydeseq2.ds import DeseqStats

P = dict(input="results/scanpy/clustered.h5ad", out="results/pseudobulk", sample="sample", condition="condition", cell_type="cell_type",
         which=None, treated=None, reference=None, covariates=[], layer="counts", min_cells=10, min_counts=1000,
         net="collectri", organism="human",      # "collectri" (TFs), "progeny", "hallmark" need the network; or a csv: source,target[,weight]
         top=15, n_cpus=2)
if len(sys.argv) > 1:
    P.update(json.loads(Path(sys.argv[1]).read_text()))
assert P["which"] and P["treated"] and P["reference"], "set which, treated and reference"
out = Path(P["out"]); fd = out / "figures"; fd.mkdir(parents=True, exist_ok=True)


def save(name, fig=None):  # only saves what the package drew
    fig = fig or plt.gcf()
    for ext in ("pdf", "png"): fig.savefig(fd / f"{name}.{ext}", dpi=200, bbox_inches="tight")
    plt.close("all")


adata = sc.read_h5ad(P["input"])
pdata = dc.pp.pseudobulk(adata, sample_col=P["sample"], groups_col=P["cell_type"], mode="sum", layer=P["layer"])
save("01_filter_samples", dc.pl.filter_samples(pdata, groupby=[P["condition"], P["cell_type"]], min_cells=P["min_cells"], min_counts=P["min_counts"], figsize=(5, 6), return_fig=True))
dc.pp.filter_samples(pdata, min_cells=P["min_cells"], min_counts=P["min_counts"])
sub = pdata[(pdata.obs[P["cell_type"]] == P["which"]) & pdata.obs[P["condition"]].isin([P["treated"], P["reference"]])].copy()
reps = sub.obs[P["condition"]].value_counts(); print(reps.to_dict())
if len(reps) < 2 or reps.min() < 2: sys.exit("a test needs at least 2 samples per condition")
sub.obs[P["condition"]] = pd.Categorical(sub.obs[P["condition"]].astype(str), categories=[P["reference"], P["treated"]])
for c in P["covariates"]: sub.obs[c] = sub.obs[c].astype(str) if not pd.api.types.is_numeric_dtype(sub.obs[c]) else sub.obs[c]
save("02_filter_genes", dc.pl.filter_by_expr(sub, group=P["condition"], min_count=10, min_total_count=15, return_fig=True))
dc.pp.filter_by_expr(sub, group=P["condition"], min_count=10, min_total_count=15)

inference = DefaultInference(n_cpus=P["n_cpus"])
dds = DeseqDataSet(adata=sub, design="~" + " + ".join([*P["covariates"], P["condition"]]), refit_cooks=True, inference=inference, quiet=True)
dds.deseq2(); dds.plot_dispersions(); save("03_dispersions")
stat = DeseqStats(dds, contrast=[P["condition"], P["treated"], P["reference"]], inference=inference, quiet=True); stat.summary()
res = stat.results_df.dropna(subset=["stat", "padj"]).sort_values("pvalue"); res.to_csv(out / "de.csv")
print("padj < 0.05:", int((res.padj < 0.05).sum()), "of", len(res))
stat.plot_MA(s=4); save("04_MA")
save("05_volcano", dc.pl.volcano(res, x="log2FoldChange", y="padj", top=P["top"], return_fig=True))

name = f"{P['treated']}.vs.{P['reference']}"
net = pd.read_csv(P["net"]) if P["net"].endswith("csv") else getattr(dc.op, P["net"])(organism=P["organism"])
data = res[["stat"]].T.rename(index={"stat": name})
acts, padj = dc.mt.ulm(data=data, net=net)
pd.DataFrame({"score": acts.T[name], "padj": padj.T[name]}).sort_values("padj").to_csv(out / f"activity_{Path(P['net']).stem}.csv")
acts = acts.loc[:, (padj.T < 0.05).iloc[:, 0]]
if acts.shape[1]:
    save("06_activity", dc.pl.barplot(data=acts, name=name, top=25, figsize=(4, 4), return_fig=True))
    best = acts.T[name].abs().idxmax()
    save("07_activity_targets", dc.pl.volcano(res, x="log2FoldChange", y="pvalue", net=net, name=best, top=10, return_fig=True))
else:
    print("no regulator at padj < 0.05")
