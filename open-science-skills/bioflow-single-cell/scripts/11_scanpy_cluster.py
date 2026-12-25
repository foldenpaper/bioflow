"""Scanpy route, in the order of its official tutorial. Every figure is a sc.pl function.
Tutorials: https://scanpy.readthedocs.io/en/stable/tutorials/basics/clustering.html , .../tutorials/plotting/core.html ,
           .../tutorials/trajectories/paga-paul15.html (only when `root` is set)
Run: python 11_scanpy_cluster.py params.json"""
import json, sys
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import scanpy as sc

P = dict(input="filtered_feature_bc_matrix", out="results/scanpy",
         sample=None,                         # obs column with the capture lane; None = one sample
         mt="MT-", ribo=("RPS", "RPL"), hb="^HB[^(P)]",   # mouse: "mt-", ("Rps","Rpl"), "^Hb[^(p)]"
         min_genes=100, min_cells=3, max_mt=None, max_genes=None,   # look at 01_qc first, then set the caps
         scrublet=True, n_top_genes=2000, n_pcs=50, harmony=None,   # harmony: obs column to integrate
         resolution=0.5, markers=None, labels=None, root=None, seed=0)
if len(sys.argv) > 1:
    P.update(json.loads(Path(sys.argv[1]).read_text()))
out = Path(P["out"]); (out / "figures").mkdir(parents=True, exist_ok=True)
sc.settings.autoshow = False
sc.set_figure_params(dpi_save=200, facecolor="white", vector_friendly=True)


def both(fn, *a, name, **k):  # draws with sc.pl, then saves that figure (sc.pl's own save= argument is being retired)
    fn(*a, show=False, **k)
    for ext in ("pdf", "png"):
        plt.gcf().savefig(out / "figures" / f"{name}_{fn.__name__}.{ext}", bbox_inches="tight", dpi=200)
    plt.close("all")


adata = sc.read_h5ad(P["input"]) if P["input"].endswith("h5ad") else sc.read_10x_h5(P["input"]) if P["input"].endswith("h5") else sc.read_10x_mtx(P["input"])
adata.var_names_make_unique()
x = adata.X[:200].toarray() if hasattr(adata.X, "toarray") else np.asarray(adata.X[:200])
if not np.allclose(x, np.rint(x)):
    sys.exit("X does not hold raw counts: the tutorial starts from counts")
batch = P["sample"]

# Quality control
adata.var["mt"] = adata.var_names.str.startswith(P["mt"])
adata.var["ribo"] = adata.var_names.str.startswith(tuple(P["ribo"]))
adata.var["hb"] = adata.var_names.str.contains(P["hb"])
sc.pp.calculate_qc_metrics(adata, qc_vars=["mt", "ribo", "hb"], inplace=True, log1p=True)
both(sc.pl.violin, adata, ["n_genes_by_counts", "total_counts", "pct_counts_mt"], jitter=0.4, multi_panel=True, name="01_qc")
both(sc.pl.scatter, adata, "total_counts", "n_genes_by_counts", color="pct_counts_mt", name="02_qc")
n0 = adata.n_obs
sc.pp.filter_cells(adata, min_genes=P["min_genes"]); sc.pp.filter_genes(adata, min_cells=P["min_cells"])
if P["max_mt"] is not None: adata = adata[adata.obs.pct_counts_mt < P["max_mt"]].copy()
if P["max_genes"] is not None: adata = adata[adata.obs.n_genes_by_counts < P["max_genes"]].copy()
print(f"cells kept: {adata.n_obs} of {n0}")
if P["scrublet"]:
    sc.pp.scrublet(adata, batch_key=batch, random_state=P["seed"])
    both(sc.pl.scrublet_score_distribution, adata, name="03")
    print("predicted doublets:", int(adata.obs.predicted_doublet.sum()), "(kept and coloured on the UMAP: drop the cells or the doublet cluster)")

# Normalization, feature selection, PCA
adata.layers["counts"] = adata.X.copy()
sc.pp.normalize_total(adata); sc.pp.log1p(adata)
sc.pp.highly_variable_genes(adata, n_top_genes=P["n_top_genes"], batch_key=batch)
both(sc.pl.highly_variable_genes, adata, name="04")
sc.tl.pca(adata, random_state=P["seed"])
both(sc.pl.pca_variance_ratio, adata, n_pcs=P["n_pcs"], log=True, name="05")
rep = "X_pca"
if P["harmony"]:
    import harmonypy  # its own call: scanpy 1.12's sc.external wrapper fails with harmonypy 2 (which now returns cells x PCs)
    z = np.asarray(harmonypy.run_harmony(adata.obsm["X_pca"], adata.obs, P["harmony"], random_state=P["seed"]).Z_corr)
    adata.obsm["X_pca_harmony"] = z if z.shape[0] == adata.n_obs else z.T; rep = "X_pca_harmony"
sc.pp.neighbors(adata, use_rep=rep, random_state=P["seed"]); sc.tl.umap(adata, random_state=P["seed"])
if batch or P["harmony"]: both(sc.pl.umap, adata, color=list(dict.fromkeys(filter(None, [batch, P["harmony"]]))), name="06_batch")

# Clustering, then a second look at QC on the UMAP
sc.tl.leiden(adata, flavor="igraph", n_iterations=2, resolution=P["resolution"], random_state=P["seed"])
both(sc.pl.umap, adata, color="leiden", legend_loc="on data", name="07_leiden")
qc = ["leiden", "log1p_total_counts", "pct_counts_mt", "log1p_n_genes_by_counts"] + (["predicted_doublet", "doublet_score"] if P["scrublet"] else [])
both(sc.pl.umap, adata, color=qc, wspace=0.5, ncols=2, name="08_qc")

# Markers describe the clusters; they are not a condition test
sc.tl.rank_genes_groups(adata, groupby="leiden", method="wilcoxon")
both(sc.pl.rank_genes_groups_dotplot, adata, groupby="leiden", standard_scale="var", n_genes=5, name="09_markers")
sc.get.rank_genes_groups_df(adata, group=None).to_csv(out / "cluster_markers.csv", index=False)
key = "leiden"
if P["markers"]:
    mk = {k: [g for g in v if g in adata.var_names] for k, v in P["markers"].items()}; mk = {k: v for k, v in mk.items() if v}
    both(sc.pl.dotplot, adata, mk, groupby="leiden", standard_scale="var", name="10_known_markers")
    both(sc.pl.stacked_violin, adata, mk, groupby="leiden", name="10_known_markers")
if P["labels"]:
    adata.obs["cell_type"] = adata.obs["leiden"].astype(str).map(lambda c: P["labels"].get(c, f"Unassigned {c}")).astype("category"); key = "cell_type"
    both(sc.pl.umap, adata, color="cell_type", name="11_cell_type")
if P["root"]:  # PAGA + diffusion pseudotime inside one process
    sc.tl.paga(adata, groups=key); both(sc.pl.paga, adata, color=[key], name="12")
    sc.tl.diffmap(adata); adata.uns["iroot"] = int(np.flatnonzero(adata.obs[key] == P["root"])[0]); sc.tl.dpt(adata)
    both(sc.pl.umap, adata, color=[key, "dpt_pseudotime"], legend_loc="on data", name="13_dpt")
adata.write_h5ad(out / "clustered.h5ad")
