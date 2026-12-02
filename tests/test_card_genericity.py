"""Unit tests ensuring method cards and planning helpers are generic and require explicit parameters."""
from __future__ import annotations

import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from bioflow import enrich, library, methods, plan, rules


class _DummyAnnData:
    """Minimal AnnData-like object for fast guardrail checks without heavy deps."""

    def __init__(
        self,
        X: np.ndarray,
        obs: pd.DataFrame,
        var: pd.DataFrame | None = None,
        layers: dict | None = None,
        obsm: dict | None = None,
    ):
        self.X = X
        self.obs = obs
        self.var = var if var is not None else pd.DataFrame(index=[f"G{i}" for i in range(X.shape[1])])
        self.obs_names = obs.index
        self.var_names = self.var.index
        self.layers = layers if layers is not None else {}
        self.obsm = obsm if obsm is not None else {}
        self.uns: dict = {}

    @property
    def n_obs(self) -> int:
        return int(self.X.shape[0])

    @property
    def n_vars(self) -> int:
        return int(self.X.shape[1])

    def copy(self) -> "_DummyAnnData":
        out = _DummyAnnData(
            self.X.copy(),
            self.obs.copy(),
            self.var.copy(),
            layers={k: v.copy() for k, v in self.layers.items()},
            obsm={k: v.copy() for k, v in self.obsm.items()},
        )
        out.uns = dict(self.uns)
        return out

    def __getitem__(self, item) -> "_DummyAnnData":
        obs_mask = item[0] if isinstance(item, tuple) else item
        var_mask = item[1] if isinstance(item, tuple) and len(item) > 1 else slice(None)
        sub_obs = self.obs.loc[obs_mask] if hasattr(obs_mask, "dtype") and obs_mask.dtype == object else self.obs.iloc[obs_mask]
        sub_var = self.var.loc[var_mask] if hasattr(var_mask, "dtype") and var_mask.dtype == object else self.var.iloc[var_mask]
        r_idx = self.obs.index.get_indexer(sub_obs.index)
        c_idx = self.var.index.get_indexer(sub_var.index)
        sub_X = self.X[np.ix_(r_idx, c_idx)]
        sub_layers = {k: v[np.ix_(r_idx, c_idx)] for k, v in self.layers.items()}
        sub_obsm = {k: v[r_idx] for k, v in self.obsm.items()}
        return _DummyAnnData(sub_X, sub_obs.copy(), sub_var.copy(), layers=sub_layers, obsm=sub_obsm)


def _load_card_mod(card_id: str):
    p = Path(__file__).resolve().parent.parent / "methods" / card_id / "run.py"
    spec = importlib.util.spec_from_file_location(f"test_card_{card_id}", p)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _dummy_de_adata(n_per_group: int = 3, with_counts: bool = True, with_cell_type: bool = False):
    n = n_per_group * 2
    samples = [f"S{i}" for i in range(n)]
    conds = ["Vehicle"] * n_per_group + ["DrugX"] * n_per_group
    obs_data = {"sample": samples, "condition": conds}
    if with_cell_type:
        obs_data["cell_type"] = ["TypeA"] * n
    obs = pd.DataFrame(obs_data, index=samples)
    X = np.ones((n, 4), dtype=float)
    layers = {"counts": X.copy()} if with_counts else {}
    return _DummyAnnData(X, obs, layers=layers)


def test_card_defaults_have_no_legacy_topic_values():
    for cid in ("pseudobulk_deseq2", "bulk_deseq2", "bulk_wilcoxon", "limma_moderated_t"):
        mod = _load_card_mod(cid)
        assert mod.DEFAULTS["treated"] is None
        assert mod.DEFAULTS["reference"] is None

    leiden_mod = _load_card_mod("leiden_marker_annotation")
    assert leiden_mod.DEFAULTS["markers"] is None
    for legacy_attr in ("LIVER_MARKERS", "LIVER_IMMUNE_MARKERS", "NON_IMMUNE", "MARKER_SETS"):
        assert not hasattr(leiden_mod, legacy_attr)

    ct_mod = _load_card_mod("celltypist_reference_annotation")
    assert ct_mod.DEFAULTS["model"] is None

    liana_mod = _load_card_mod("liana_consensus_ccc")
    assert liana_mod.DEFAULTS["resource_name"] is None
    assert liana_mod.DEFAULTS["organism"] is None


def test_de_cards_require_explicit_valid_contrast():
    cases = [
        ("pseudobulk_deseq2", _dummy_de_adata(n_per_group=3, with_counts=True, with_cell_type=True)),
        ("bulk_deseq2", _dummy_de_adata(n_per_group=3, with_counts=True)),
        ("bulk_wilcoxon", _dummy_de_adata(n_per_group=8, with_counts=False)),
        ("limma_moderated_t", _dummy_de_adata(n_per_group=3, with_counts=False)),
    ]
    for cid, adata in cases:
        with pytest.raises(ValueError, match="treated and reference are required"):
            methods.run(cid, adata)
        with pytest.raises(ValueError, match="must differ"):
            methods.run(cid, adata, treated="DrugX", reference="DrugX")
        with pytest.raises(ValueError, match="not found in obs"):
            methods.run(cid, adata, treated="IR", reference="Sham")


def test_leiden_marker_annotation_requires_explicit_markers(tmp_path, monkeypatch):
    adata = _DummyAnnData(
        np.ones((6, 4), dtype=float),
        pd.DataFrame({"sample": ["S1"] * 6}, index=[f"C{i}" for i in range(6)]),
        obsm={"X_pca": np.zeros((6, 2), dtype=float)},
    )
    with pytest.raises(ValueError, match="markers is required"):
        methods.run("leiden_marker_annotation", adata)
    with pytest.raises(ValueError, match="unknown markers 'liver'"):
        methods.run("leiden_marker_annotation", adata, markers="liver")
    with pytest.raises(ValueError, match="no cell types"):
        methods.run("leiden_marker_annotation", adata, markers={})

    mod = _load_card_mod("leiden_marker_annotation")
    assert mod._resolve_markers({"T_cell": ["CD3D", "CD3E"]}) == {"T_cell": ["CD3D", "CD3E"]}

    gmt = tmp_path / "markers.gmt"
    gmt.write_text("B_cell\tna\tCD79A\tMS4A1\n", encoding="utf-8")
    assert mod._resolve_markers(str(gmt)) == {"B_cell": ["CD79A", "MS4A1"]}

    base = tmp_path / "projects"
    monkeypatch.setenv("BIOFLOW_PROJECTS", str(base))
    library.add_resource(gmt, base=base, rid="immune_panel", title="Immune panel", kind="markers")
    assert mod._resolve_markers("library:immune_panel") == {"B_cell": ["CD79A", "MS4A1"]}


def test_celltypist_and_liana_require_explicit_inputs():
    ct_adata = _DummyAnnData(np.ones((4, 3), dtype=float), pd.DataFrame(index=[f"C{i}" for i in range(4)]))
    with pytest.raises(ValueError, match="model is required"):
        methods.run("celltypist_reference_annotation", ct_adata)

    li_adata = _DummyAnnData(
        np.ones((4, 3), dtype=float),
        pd.DataFrame({"cell_type": ["A", "A", "B", "B"]}, index=[f"C{i}" for i in range(4)]),
    )
    with pytest.raises(ValueError, match="pass resource_name"):
        methods.run("liana_consensus_ccc", li_adata)

    liana_mod = _load_card_mod("liana_consensus_ccc")
    assert liana_mod._resolve_resource(None, "Mus musculus (Mouse)") == "mouseconsensus"
    assert liana_mod._resolve_resource(None, "Homo sapiens") == "consensus"
    assert liana_mod._resolve_resource("cellphonedb", "Mus musculus") == "cellphonedb"
    with pytest.raises(ValueError, match="no built-in LIANA resource"):
        liana_mod._resolve_resource(None, "Danio rerio")


def test_enrich_organism_name_and_rules_species_normalization():
    assert enrich.organism_name(None) == "human"
    assert enrich.organism_name("") == "human"
    assert enrich.organism_name("Mus musculus (Mouse)") == "mouse"
    assert enrich.organism_name("Homo sapiens (Human)") == "human"
    assert enrich.organism_name("Rattus norvegicus") == "rat"
    with pytest.raises(ValueError, match="unsupported organism"):
        enrich.organism_name("Danio rerio")

    base_feats = {"modality": "bulk RNA-seq", "n_samples": 6, "min_reps": 3, "n_batches": 1, "batch_confounded": False}
    steps_mouse = {s["step"]: s for s in rules.choose({**base_feats, "organism": "Mus musculus (Mouse)"}, "bulk_condition")}
    assert steps_mouse["enrichment"]["card"] == "gsea_prerank"
    assert steps_mouse["activity"]["card"] == "tf_pathway_activity"

    steps_fish = {s["step"]: s for s in rules.choose({**base_feats, "organism": "Danio rerio"}, "bulk_condition")}
    assert steps_fish["enrichment"]["card"] is None
    assert "activity" not in steps_fish


def test_plan_check_validates_markers_format(tmp_path):
    gmt = tmp_path / "panel.gmt"
    gmt.write_text("CellA\tna\tG1\tG2\n", encoding="utf-8")

    def _plan_with_markers(markers):
        return {
            "status": "approved",
            "datasets": [{
                "id": "D1",
                "recipe": "sc_condition",
                "modality": "scRNA-seq",
                "contrast": {"key": "condition", "reference": "Ctrl", "treated": "Trt"},
                "samples": [
                    {"sample": "C1", "condition": "Ctrl"},
                    {"sample": "C2", "condition": "Ctrl"},
                    {"sample": "T1", "condition": "Trt"},
                    {"sample": "T2", "condition": "Trt"},
                ],
                "steps": [],
                "params": {"annotation": {"markers": markers}, "de": {}},
            }],
        }

    assert any("must be a dict" in err for err in plan.check(_plan_with_markers("liver")))
    assert any("is empty" in err for err in plan.check(_plan_with_markers({})))
    assert plan.check(_plan_with_markers({"CellA": ["G1", "G2"]})) == []
    assert plan.check(_plan_with_markers("library:my_panel")) == []
    assert plan.check(_plan_with_markers(str(gmt))) == []


def test_enrichmap_spatial_scoring_requires_explicit_gene_sets(tmp_path, monkeypatch):
    mod = _load_card_mod("enrichmap_spatial_scoring")
    assert mod.DEFAULTS["gene_sets"] is None

    spatial_int = _DummyAnnData(
        np.array([[1, 2, 3, 4], [2, 1, 0, 5]], dtype=float),
        pd.DataFrame({"sample": ["S1", "S1"]}, index=["Spot1", "Spot2"]),
        var=pd.DataFrame(index=["G1", "G2", "G3", "G4"]),
        obsm={"spatial": np.array([[0.0, 0.0], [1.0, 0.0]])},
    )
    with pytest.raises(ValueError, match="gene_sets is required"):
        methods.run("enrichmap_spatial_scoring", spatial_int)
    with pytest.raises(ValueError, match="no non-empty"):
        methods.run("enrichmap_spatial_scoring", spatial_int, gene_sets={})
    with pytest.raises(ValueError, match="log-normalized"):
        methods.run("enrichmap_spatial_scoring", spatial_int, gene_sets={"SigA": ["G1", "G2"]})

    gs_dict, gw = mod._resolve_gene_sets({"SigA": ["G1", "G2"], "Signed": {"up": ["G1"], "down": ["G3"]}}, None, "human")
    assert gs_dict == {"SigA": ["G1", "G2"], "Signed": {"up": ["G1"], "down": ["G3"]}}
    assert gw is None

    gmt = tmp_path / "spatial_sig.gmt"
    gmt.write_text("MechSet\tna\tYAP1\tWWTR1\n", encoding="utf-8")
    assert mod._resolve_gene_sets(str(gmt), None, "human")[0] == {"MechSet": ["YAP1", "WWTR1"]}

    base = tmp_path / "projects"
    monkeypatch.setenv("BIOFLOW_PROJECTS", str(base))
    library.add_resource(gmt, base=base, rid="mech_test", title="Mech Test", kind="gene_sets")
    assert mod._resolve_gene_sets("library:mech_test", None, "human")[0] == {"MechSet": ["YAP1", "WWTR1"]}


def test_faceted_group_boxplot_requires_explicit_inputs():
    mod = _load_card_mod("faceted_group_boxplot")
    assert mod.DEFAULTS["group_key"] is None
    assert mod.DEFAULTS["score_cols"] is None
    assert mod.DEFAULTS["method_scores"] is None

    obs = pd.DataFrame(
        {"region": ["A", "A", "B", "B"], "sample": ["S1"] * 4, "sig1": [0.1, 0.2, 0.8, 0.9]},
        index=["C1", "C2", "C3", "C4"],
    )
    adata = _DummyAnnData(np.zeros((4, 2), dtype=float), obs)

    with pytest.raises(ValueError, match="group_key is required"):
        methods.run("faceted_group_boxplot", adata, score_cols=["sig1"])
    with pytest.raises(ValueError, match="score_cols or method_scores"):
        methods.run("faceted_group_boxplot", adata, group_key="region")
    with pytest.raises(ValueError, match="not found in adata.obs"):
        methods.run("faceted_group_boxplot", adata, group_key="region", score_cols=["missing_col"])

    obs_one = obs.copy()
    obs_one["region"] = "OnlyOne"
    one_grp = _DummyAnnData(np.zeros((4, 2), dtype=float), obs_one)
    with pytest.raises(ValueError, match="at least 2 groups"):
        methods.run("faceted_group_boxplot", one_grp, group_key="region", score_cols=["sig1"])


def test_faceted_group_boxplot_end_to_end(tmp_path):
    """Run single-method and multi-method stacked faceted_group_boxplot without pydeseq2."""
    from types import SimpleNamespace
    from bioflow import bench_cases
    from bioflow.project import init_project

    planted = bench_cases.REGISTRY["faceted_boxplot_planted_contrast"]["fn"]({}, tmp_path / "planted", {})
    assert planted["up_auroc"] >= 0.95
    assert planted["down_auroc"] <= 0.05
    assert planted["null_min_pvalue"] >= 0.05
    assert planted["figure_check_ok"] == 1.0
    assert planted["outputs_written"] == 1.0

    trap = bench_cases.REGISTRY["faceted_boxplot_null_and_trap"]["fn"]({}, tmp_path / "trap", {})
    assert trap["false_positive_fdr05_rate"] <= 0.05
    assert trap["single_group_refused"] == 1.0

    rng = np.random.default_rng(11)
    rows = []
    for sl in ("S1", "S2"):
        for grp in ("Control", "Injury"):
            shift = 1.8 if grp == "Injury" else 0.0
            for i in range(60):
                rows.append({
                    "id": f"{sl}_{grp}_{i}",
                    "sample": sl,
                    "region": grp,
                    "m1_a": float(rng.normal(shift, 0.8)),
                    "m1_b": float(rng.normal(shift * 0.7, 0.8)),
                    "m2_a": float(rng.normal(shift * 0.9, 0.8)),
                    "m2_b": float(rng.normal(shift * 0.6, 0.8)),
                })
    obs = pd.DataFrame(rows).set_index("id")
    obj = SimpleNamespace(obs=obs, obs_names=obs.index, uns={}, n_obs=len(obs), n_vars=0)
    proj = init_project("toy_multi_box", tmp_path / "multi")
    out = methods.run(
        "faceted_group_boxplot",
        obj,
        proj,
        group_key="region",
        row_key="sample",
        reference="Control",
        method_scores={
            "MethodA": {"FeatA": "m1_a", "FeatB": "m1_b"},
            "MethodB": {"FeatA": "m2_a", "FeatB": "m2_b"},
        },
        figure_name="multi_box_check",
        prefix="multi_box",
    )
    info = out.uns["multi_box"]
    assert info["check_ok"] is True
    assert info["check_issues"] == []
    assert (proj / "results/figures/multi_box_check.png").exists()
    assert (proj / "results/figures/multi_box_check.pdf").exists()
    assert set(info["stats"]["method"].unique()) == {"MethodA", "MethodB"}
