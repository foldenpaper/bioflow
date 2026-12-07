"""Card previews and the Chinese gallery (bioflow/preview.py)."""
from __future__ import annotations

import pytest

from bioflow import knowledge, methods, preview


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


def test_gallery_lists_cards_with_card_zh_and_no_readme_zh():
    assert not list(methods.CARDS.glob("*/README.zh.md"))
    md = preview.gallery_markdown()
    assert "方法卡图库" in md
    assert "README.zh.md" not in md
    assert (methods.CARDS / "GALLERY.zh.md").read_text(encoding="utf-8") == md
    for c in methods.load_cards():
        if (c["_dir"] / "card.zh.yaml").exists():
            assert f"`{c['id']}`" in md
        if (c["_dir"] / "preview.png").exists():
            assert f"![{c['id']}]({c['id']}/preview.png)" in md


def test_knowledge_preview_file_lookup():
    fp = knowledge.preview_file("bulk_deseq2")
    assert fp is not None and fp.name == "preview.png"
    assert knowledge.preview_file("nonexistent_card_xyz") is None
