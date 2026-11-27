import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pytest

from bioflow import methods, style, datasets
from bioflow.project import init_project, write_manifest


def test_all_cards_valid():
    cards = methods.load_cards()
    assert cards
    for c in cards:
        assert methods.validate(c) == [], c["id"]
    ids = [c["id"] for c in cards]
    assert len(ids) == len(set(ids))


def test_one_default_per_slot_modality():
    seen = {}
    for c in methods.load_cards():
        if c.get("default"):
            for m in c["modalities"]:
                key = (c["slot"], m)
                assert key not in seen or c["slot"] == "01_qc_preprocessing", key
                seen[key] = c["id"]


def test_search():
    assert any(c["id"] == "cell2location_deconvolution" for c in methods.search(modality="spatial"))


def test_modality_guess():
    assert datasets.guess_modality("10x Visium of liver") == "spatial"
    assert datasets.guess_modality("single-nucleus RNA-seq") == "snRNA-seq"
    assert datasets.guess_modality("scRNA-seq of liver") == "scRNA-seq"


def test_palette_stable():
    p = style.palette("condition", ["Sham", "IR", "Other"])
    assert p["IR"] == style.lock()["palettes"]["condition"]["IR"]
    assert p["Other"].startswith("#")


def test_project_and_style(tmp_path):
    root = init_project("Hepatic IR injury", tmp_path)
    assert (root / "results" / "figures").is_dir()
    try:
        style.apply_style()
    except RuntimeError:
        pytest.skip("allowed font not installed")
    fig, ax = plt.subplots(figsize=style.fig_size("single", 50))
    ax.scatter(range(20000), range(20000), s=1)
    out = style.save_figure(fig, root / "results" / "figures" / "test")
    assert all(p.exists() for p in out)
    m = json.loads(write_manifest(root, seed=0).read_text())
    assert m["seed"] == 0
