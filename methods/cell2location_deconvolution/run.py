"""cell2location spot deconvolution (status: contract). Needs `pip install cell2location`, GPU.

run(vis, reference=ref) where ref has raw counts and obs[labels_key]."""
from __future__ import annotations

DEFAULTS = dict(reference=None, labels_key="cell_type", batch_key="sample",
                n_cells_per_location=8, detection_alpha=20, ref_epochs=250, epochs=30000)


def run(adata, project=None, **params):
    import cell2location as c2l
    p = {**DEFAULTS, **params}
    ref = p["reference"]
    if ref is None:
        raise ValueError("reference AnnData is required")
    c2l.models.RegressionModel.setup_anndata(ref, batch_key=p["batch_key"], labels_key=p["labels_key"])
    reg = c2l.models.RegressionModel(ref)
    reg.train(max_epochs=p["ref_epochs"])
    ref = reg.export_posterior(ref, sample_kwargs={"num_samples": 1000, "batch_size": 2500})
    sig = ref.varm["means_per_cluster_mu_fg"].copy()
    sig.columns = ref.uns["mod"]["factor_names"]
    shared = sig.index.intersection(adata.var_names)
    vis = adata[:, shared].copy()
    c2l.models.Cell2location.setup_anndata(vis, batch_key=p["batch_key"])
    m = c2l.models.Cell2location(vis, cell_state_df=sig.loc[shared],
                                 N_cells_per_location=p["n_cells_per_location"],
                                 detection_alpha=p["detection_alpha"])
    m.train(max_epochs=p["epochs"], batch_size=None, train_size=1)
    return m.export_posterior(vis, sample_kwargs={"num_samples": 1000, "batch_size": m.adata.n_obs})
