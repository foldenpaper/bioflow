"""Card previews and the Chinese gallery (bioflow/preview.py)."""
from __future__ import annotations

import pytest

from bioflow import methods, preview


def test_preview_blocks_name_toy_cases_and_plot_functions():
    from bioflow import bench_cases, plots
    for c in methods.load_cards():
        sp = preview.spec(c)
        if not sp:
            continue
        assert sp["case"] in bench_cases.REGISTRY, c["id"]
        assert sp.get("figures"), c["id"]
        for f in sp["figures"]:
            assert callable(getattr(plots, f["fn"], None)), (c["id"], f["fn"])


def test_render_writes_png(tmp_path):
    pytest.importorskip("decoupler")
    pytest.importorskip("PIL")
    out = preview.render("bulk_qc_filter", out=tmp_path / "p.png", workdir=tmp_path / "w")
    assert out.exists() and out.stat().st_size > 10_000


def test_gallery_lists_cards_with_chinese_readme():
    md = preview.gallery_markdown()
    assert "方法卡图库" in md
    for c in methods.load_cards():
        if (c["_dir"] / "README.zh.md").exists():
            assert f"`{c['id']}`" in md
