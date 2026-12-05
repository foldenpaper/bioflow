# %% [markdown]
# # IR liver injury, real data: GSE315482 (mouse, CD45+ scRNA-seq + Visium)
#
# 60 min ischemia / 6 h reperfusion vs sham, C57BL/6. Same study for both modalities.
# - scRNA-seq: Batch 1 per-sample matrices, Sham_1, Sham_2, SedIR_1, SedIR_2 (2 vs 2).
#   SedIR_3/4 (Batch 2) are only in an aggregated R3 matrix whose library-to-sample
#   mapping is not stated on GEO, so they are left out (see todo.md).
# - Visium: Sham_1, Sham_2, IR_1, IR_2 sections (2 vs 2).
#
# Runs anywhere (Colab CPU, Mac, Linux): `python docs/examples/02_ir_liver_gse315482.py`.
# Env: BIOFLOW_PROJECTS (output base), BIOFLOW_DATA (download cache), BIOFLOW_TOPIC,
#      BIOFLOW_QUICK=1 (subsample for a fast smoke test).

# %%
import os
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

if "google.colab" in sys.modules and not os.environ.get("BIOFLOW_SKIP_INSTALL"):
    import subprocess
    repo = next(p for p in ("/content/bioflow", "/content/drive/MyDrive/bioflow") if Path(p).exists())
    subprocess.run("pip freeze | grep -iE '^(pandas|numpy)==' > /tmp/colab_pins.txt; "
                   f"pip -q install -e '{repo}[sc,spatial]' -c /tmp/colab_pins.txt", shell=True, check=True)
    sys.path.insert(0, repo)

import scanpy as sc  # noqa: E402

from bioflow import io, methods, notebook as nb, plots  # noqa: E402
from bioflow.figures import layout, save_figure, save_plot_data, palette_lock  # noqa: E402
from bioflow.project import init_project, output_group, write_manifest  # noqa: E402

T0 = time.time()
QUICK = os.environ.get("BIOFLOW_QUICK") == "1"
SEED = 0
TOPIC = os.environ.get("BIOFLOW_TOPIC", "Hepatic ischemia-reperfusion injury")
DATA = Path(os.environ.get("BIOFLOW_DATA", "/content/data" if Path("/content").exists()
                           else Path.home() / "bioflow_data")) / "GSE315482"
GEO = "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM9429nnn"
SC_ID, ST_ID = "GSE315482_scRNA", "GSE315482_Visium"

SC_SAMPLES = [  # (GSM, file stem, sample, condition)
    ("GSM9429339", "liver_SedSham_rep1", "Sham_1", "Sham"),
    ("GSM9429340", "liver_SedSham_rep2", "Sham_2", "Sham"),
    ("GSM9429341", "liver_SedIR_rep1", "IR_1", "IR"),
    ("GSM9429342", "liver_SedIR_rep2", "IR_2", "IR"),
]
ST_SAMPLES = [
    ("GSM9429345", "Spatial_liver_SedSham_rep1", "ST_Sham_1", "Sham"),
    ("GSM9429346", "Spatial_liver_SedSham_rep2", "ST_Sham_2", "Sham"),
    ("GSM9429347", "Spatial_liver_SedIR_rep1", "ST_IR_1", "IR"),
    ("GSM9429348", "Spatial_liver_SedIR_rep2", "ST_IR_2", "IR"),
]
# Visium is whole tissue: hepatocyte zonation, non-parenchymal and injury programs.
SPATIAL_MARKERS = {
    "Pericentral": ["Glul", "Cyp2e1", "Oat", "Lect2", "Cyp1a2", "Rhbg"],
    "Periportal": ["Cyp2f2", "Hal", "Sds", "Pck1", "Hsd17b13", "Aldh1b1"],
    "Stress/injury": ["Mt1", "Mt2", "Hmox1", "Saa1", "Saa2", "Lcn2"],
    "Immune-rich": ["Ptprc", "Lyz2", "Cd74", "S100a8", "S100a9", "C1qa"],
    "Portal/vascular": ["Dcn", "Col1a1", "Krt19", "Epcam", "Vwf", "Igfbp7"],
}
# CD45+ immune cells of mouse/human liver (canonical markers for this study; tune per dataset)
LIVER_IMMUNE_MARKERS = {
    "Kupffer": ["CLEC4F", "VSIG4", "CD5L", "TIMD4", "MARCO"],
    "Mono/Macrophage": ["LY6C2", "CCR2", "CHIL3", "PLAC8", "F13A1"],
    "Neutrophil": ["S100A8", "S100A9", "RETNLG", "CSF3R", "LY6G"],
    "cDC": ["XCR1", "CLEC9A", "CD209A", "FLT3", "H2-AB1"],
    "pDC": ["SIGLECH", "CCR9", "BST2", "CLEC12A"],
    "B": ["CD79A", "CD79B", "MS4A1", "CD19", "EBF1"],
    "Plasma": ["JCHAIN", "MZB1", "XBP1", "IGKC"],
    "CD4 T": ["CD3E", "CD4", "IL7R", "CD40LG"],
    "CD8 T": ["CD3E", "CD8A", "CD8B1", "CD8B"],
    "NK/ILC1": ["NKG7", "KLRB1C", "NCR1", "GZMA", "PRF1"],
    "Basophil/Mast": ["CPA3", "FCER1A", "MCPT8", "CD200R3"],
    # non-immune cells that leak into CD45+ sorts; labelled so they can be excluded
    "LSEC": ["KDR", "PTPRB", "DNASE1L3", "CLEC4G", "STAB2", "EHD3"],
    "Stellate/Fibroblast": ["DCN", "COL1A2", "COL3A1", "RELN", "LRAT"],
    "Hepatocyte": ["ALB", "APOA2", "SERPINA1C", "FABP1", "TTR"],
}


def step(dataset, num, status, method, note=""):
    nb.set_step(project, dataset, num, status, method=method, note=note)


project = init_project(TOPIC)
nb.init_notebook(project)
nb.upsert_dataset(project, SC_ID, title="Liver CD45+ immune cells after IR (60 min / 6 h) vs sham",
                  modality="scRNA-seq", organism="Mus musculus", samples=4,
                  design="Sham 2 vs IR 2 (Batch 1); IR_3/4 in aggregated Batch 2 not used",
                  source="GEO", url="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE315482",
                  role="主数据集")
nb.upsert_dataset(project, ST_ID, title="Liver Visium sections after IR vs sham (same study)",
                  modality="spatial (Visium)", organism="Mus musculus", samples=4,
                  design="Sham 2 vs IR 2 sections", source="GEO",
                  url="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE315482", role="空间验证")
print("project:", project)

# %% [markdown]
# ## 1. Download and read

# %%
step(SC_ID, "00", "running", "bioflow.io")
sc_parts = []
for gsm, stem, sample, cond in SC_SAMPLES:
    f = io.download(f"{GEO}/{gsm}/suppl/{gsm}_{stem}_feature_bc_matrix.tar.gz", DATA)
    sc_parts.append(io.read_10x_mtx(f, sample, cond, obs={"gsm": gsm, "batch": "Batch1"}))
adata = io.concat(sc_parts)
if QUICK:
    sc.pp.subsample(adata, n_obs=min(6000, adata.n_obs), random_state=SEED)
adata.uns["dataset"] = SC_ID
cells = adata.obs["sample"].value_counts().reindex([s[2] for s in SC_SAMPLES])
step(SC_ID, "00", "done", "bioflow.io",
     f"{adata.n_obs:,} cells × {adata.n_vars:,} genes; " + ", ".join(f"{k} {v:,}" for k, v in cells.items()))
nb.upsert_dataset(project, SC_ID, status="downloaded")

step(ST_ID, "00", "running", "bioflow.io")
st_parts = []
for gsm, stem, sample, cond in ST_SAMPLES:
    h5 = io.download(f"{GEO}/{gsm}/suppl/{gsm}_{stem}_filtered_feature_bc_matrix.h5", DATA)
    sp = io.download(f"{GEO}/{gsm}/suppl/{gsm}_{stem}_spatial.tar.gz", DATA)
    st_parts.append(io.read_visium(h5, sp, sample, cond, obs={"gsm": gsm}))
st = io.concat(st_parts)
st.uns["dataset"] = ST_ID
spots = st.obs["sample"].value_counts().reindex([s[2] for s in ST_SAMPLES])
step(ST_ID, "00", "done", "bioflow.io",
     f"{st.n_obs:,} spots × {st.n_vars:,} genes; " + ", ".join(f"{k} {v:,}" for k, v in spots.items()))
nb.upsert_dataset(project, ST_ID, status="downloaded")

# %% [markdown]
# ## 2. scRNA-seq: QC, doublets, normalization, clustering, annotation, pseudobulk DE

# %%
adata = methods.run("qc_mad_filtering", adata, project, dataset=SC_ID, max_pct_mt=20.0)
try:  # contract card: run, but record that it is not verified
    adata = methods.run("doublet_scrublet", adata, project, dataset=SC_ID,
                        note="scrublet per sample (contract card)")
except Exception as e:  # noqa: BLE001
    print("scrublet skipped:", e)
adata = methods.run("normalize_hvg_pca", adata, project, dataset=SC_ID, seed=SEED)
step(SC_ID, "02", "skip", "", "single batch (Batch 1), no integration needed")
adata = methods.run("leiden_marker_annotation", adata, project, dataset=SC_ID,
                    markers=LIVER_IMMUNE_MARKERS, resolution=0.8, min_score=0.2, seed=SEED)
print(adata.obs["cell_type"].value_counts())

# composition per sample (descriptive; n = 2 animals per group, no test)
with output_group(SC_ID):
    comp = (adata.obs.groupby(["sample", "condition", "cell_type"], observed=True).size()
            .rename("n_cells").reset_index())
    comp["fraction"] = comp["n_cells"] / comp.groupby("sample")["n_cells"].transform("sum")
    comp.to_csv(project / "results" / "tables" / SC_ID / "composition.csv", index=False)

adata = methods.run("pseudobulk_deseq2", adata, project, dataset=SC_ID,
                    treated="IR", reference="Sham", min_reps=2,
                    exclude=("Unassigned", "LSEC", "Stellate/Fibroblast", "Hepatocyte"),
                    note="2 vs 2 animals: exploratory; non-immune contaminants excluded")
de = adata.uns["pseudobulk_de"]
sig = {ct: int(((d.padj < 0.05) & (d.log2FoldChange.abs() > 1)).sum()) for ct, d in de.items()}
print("DE genes (padj<0.05, |lfc|>1):", sig)

# %% [markdown]
# ## 3. Visium: QC, normalization, domains, spatial statistics, domain pseudobulk DE

# %%
st = methods.run("qc_mad_filtering", st, project, dataset=ST_ID, max_pct_mt=25.0, nmads=5)
st = methods.run("normalize_hvg_pca", st, project, dataset=ST_ID, seed=SEED)
st = methods.run("leiden_marker_annotation", st, project, dataset=ST_ID, markers=SPATIAL_MARKERS,
                 resolution=0.5, min_score=0.1, key="domain", seed=SEED)
print(pd.crosstab(st.obs["domain"], st.obs["condition"]))
st = methods.run("squidpy_spatial_stats", st, project, dataset=ST_ID, cluster_key="domain",
                 library_key="library_id", n_perms=100 if not QUICK else 20, seed=SEED)

# Clusters follow condition on these sections (IR spots are dominated by the stress program),
# so a condition contrast inside clusters is impossible. Compare IR vs Sham inside
# hepatocyte zones instead: zone = tertile of (pericentral - periportal score) per section.
step(ST_ID, "06", "running", "zonation tertiles")
for zname in ("Pericentral", "Periportal", "Stress/injury"):
    genes = [g for g in SPATIAL_MARKERS[zname] if g in st.var_names]
    sc.tl.score_genes(st, genes, score_name=f"score_{zname}", random_state=SEED)
st.obs["zonation"] = st.obs["score_Pericentral"] - st.obs["score_Periportal"]
st.obs["zone"] = (st.obs.groupby("sample", observed=True)["zonation"]
                  .transform(lambda v: pd.qcut(v.rank(method="first"), 3, labels=False))
                  .map({0: "Periportal", 1: "Mid", 2: "Pericentral"}).astype("category"))
with output_group(ST_ID):
    zt = (st.obs.groupby(["sample", "condition", "zone"], observed=True)["score_Stress/injury"]
          .mean().rename("stress_score").reset_index())
    zt["zone"] = pd.Categorical(zt["zone"], ["Pericentral", "Mid", "Periportal"])
    zt = zt.sort_values(["zone", "sample"])
    zt.to_csv(project / "results" / "tables" / ST_ID / "stress_by_zone.csv", index=False)
    xy = pd.DataFrame(st.obsm["spatial"], columns=["x", "y"], index=st.obs_names)
    xy[["zone", "sample", "condition"]] = st.obs[["zone", "sample", "condition"]].values
    save_plot_data(xy, project, "spatial_zones")
    save_plot_data(zt.rename(columns={"stress_score": "log_cpm"}).assign(gene=zt["zone"].astype(str)),
                   project, "stress_by_zone")
step(ST_ID, "06", "done", "zonation tertiles", "zone = per-section tertile of pericentral − periportal score")
st_de = methods.run("pseudobulk_deseq2", st, project, dataset=ST_ID, group_key="zone",
                    treated="IR", reference="Sham", min_reps=2, min_cells=20,
                    note="per zone, 2 vs 2 sections: exploratory")

# score the scRNA IR signature of the most responsive immune type on the sections
best = max(sig, key=sig.get) if sig else None
if best:
    d = de[best].dropna(subset=["padj"])
    up = d[(d.padj < 0.05) & (d.log2FoldChange > 1)].nsmallest(50, "padj")["gene"]
    up = [g for g in up if g in st.var_names]
    if len(up) >= 5:
        sc.tl.score_genes(st, up, score_name="ir_signature", random_state=SEED)
        with output_group(ST_ID):
            per = st.obs.groupby(["sample", "condition"], observed=True)["ir_signature"].mean()
            per.rename("mean_score").reset_index().assign(signature=f"{best} IR-up (n={len(up)})").to_csv(
                project / "results" / "tables" / ST_ID / "ir_signature_by_section.csv", index=False)
            xy = pd.DataFrame(st.obsm["spatial"], columns=["x", "y"], index=st.obs_names)
            xy["score"] = st.obs["ir_signature"].values
            xy["sample"] = st.obs["sample"].values
            save_plot_data(xy, project, "ir_signature_spatial")

# %% [markdown]
# ## 4. Figures (from plot_data only)

# %%
step(SC_ID, "09", "running", "bioflow.plots")
P = f"{SC_ID}/"
tables = project / "results" / "tables" / SC_ID
de_files = sorted(tables.glob("de_*.csv"))
order = sorted(sig, key=sig.get, reverse=True)
fig, ax = layout("ADB;C;EFG", width="double", height_mm=215, height_ratios=[1.1, 1, 1.1],
                 width_ratios=[[1.1, 1, 1.15], None, [1, 1, 0.9]])
plots.embedding(project, P + "umap", color="cell_type", ax=ax["A"], legend="on_data")
plots.composition(project, P + "umap", ax=ax["B"])
plots.dotplot(project, P + "marker_dotplot", ax=ax["C"])
plots.embedding(project, P + "umap", color="condition", ax=ax["D"], legend="right")
for k, ct in zip("EF", order[:2]):
    safe = ct.replace(" ", "_").replace("/", "_")
    plots.volcano(project, P + f"volcano_{safe}", ax=ax[k], title=f"{ct}\nIR vs Sham", label_top=8)
if order:
    safe = order[0].replace(" ", "_").replace("/", "_")
    top6 = pd.read_csv(tables / f"de_{safe}.csv").dropna(subset=["padj"]).nsmallest(6, "padj")["gene"]
    plots.sample_expression(project, P + f"pseudobulk_{safe}", genes=list(top6), ax=ax["G"])
    ax["G"].tick_params(axis="x", labelrotation=90)
save_figure(fig, project / "results" / "figures" / "Figure1_scRNA_GSE315482")
step(SC_ID, "09", "done", "bioflow.plots", "Figure1_scRNA_GSE315482")

step(ST_ID, "09", "running", "bioflow.plots")
Q = f"{ST_ID}/"
sections = [s[2] for s in ST_SAMPLES]
fig, ax = layout("ABCD;EFGH;IIJJ", width="double", height_mm=190, height_ratios=[1, 1, 1.1])
for k, smp in zip("ABCD", sections):
    plots.spatial(project, Q + "spatial_clusters", color="domain", ax=ax[k], title=f"{smp}\nexpression clusters",
                  where={"sample": smp}, legend=(k == "D"))
for k, smp in zip("EFGH", sections):
    plots.spatial(project, Q + "spatial_zones", color="zone", ax=ax[k], title=f"{smp}\nzonation tertiles",
                  where={"sample": smp}, legend=(k == "H"), palette_key="domain")
plots.sample_expression(project, Q + "stress_by_zone", ax=ax["I"], ylabel="stress/injury score", italic=False)
st_res = st_de.uns["pseudobulk_de"]
if st_res:
    top_zone = max(st_res, key=lambda c: int((st_res[c].padj < 0.05).sum()))
    plots.volcano(project, Q + f"volcano_{top_zone}", ax=ax["J"], title=f"{top_zone} zone, IR vs Sham", label_top=8)
save_figure(fig, project / "results" / "figures" / "Figure2_Visium_GSE315482")
(project / "results" / "figures" / "Figure2_Visium_GSE315482.caption.md").write_text(
    "a–d, Leiden expression clusters per section, named by marker scores. On these sections the "
    "clusters follow the treatment group (IR spots are dominated by the stress/injury program), "
    "so a–d show the global IR vs Sham difference, not anatomical domains. "
    "e–h, hepatocyte zonation tertiles within each section (pericentral − periportal score). "
    "i, mean stress/injury score per zone, one dot per section (n = 2 per group, descriptive). "
    "j, pseudobulk DESeq2 within the zone with most DE genes, IR vs Sham, sections as replicates "
    "(n = 2 vs 2, exploratory).\n", encoding="utf-8")
step(ST_ID, "09", "done", "bioflow.plots", "Figure2_Visium_GSE315482")

# %% [markdown]
# ## 5. Manifest, ledger, todos

# %%
write_manifest(project, seed=SEED, extra={"datasets": [SC_ID, ST_ID], "quick": QUICK,
                                          "runtime_min": round((time.time() - T0) / 60, 1)})
for ds in (SC_ID, ST_ID):
    nb.upsert_dataset(project, ds, status="analyzing")
open_todos = {t["text"] for t in nb.read_todos(project)}
for text, imp in [
    ("GSE315482 Batch 2：确认 R3 聚合矩阵 4 个文库（-1…-4）哪两个是 SedIR_3/4，再把 IR 扩到 4 只", True),
    ("scRNA 现在是 2 vs 2，差异结果只作探索；需要更多 Sham 重复（GSE166178 可做外部验证）", True),
    ("核对自动注释（cluster_annotation.csv），必要时手动调整细胞类型名", False),
    ("Visium 做细胞类型去卷积（cell2location，需 GPU）", False),
]:
    if text not in open_todos:
        nb.add_todo(project, text, important=imp)
nb.log(project, f"GSE315482 scRNA + Visium 分析完成，用时 {(time.time() - T0) / 60:.1f} 分钟")
print("done in", round((time.time() - T0) / 60, 1), "min ->", project)
