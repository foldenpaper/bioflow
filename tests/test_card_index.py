"""methods/INDEX.md and the implementation field stay in step with the cards."""
from bioflow import methods


def test_index_is_current():
    assert (methods.CARDS / "INDEX.md").read_text(encoding="utf-8") == methods.index_markdown(), \
        "run `python -m bioflow methods --index` after changing a card"


def test_every_card_says_whose_code_it_runs():
    for c in methods.load_cards():
        if c["status"] != "draft":
            assert (c.get("implementation") or {}).get("kind") in methods.IMPLEMENTATIONS, c["id"]


def test_parameters_read_without_import():
    p = methods.parameters(methods.get("pseudobulk_deseq2"))
    assert p and all(isinstance(k, str) for k in p)


def test_reimplementation_named_in_methods_text(monkeypatch):
    # no shipped card is a re-implementation any more (v0.53.0), so use a stand-in card
    from bioflow import draft
    card = {"id": "x", "source": {"citation": "Doe et al. 2020"}, "implementation": {"kind": "reimplementation"}}
    monkeypatch.setattr(draft.methods, "get", lambda cid: card)
    assert "re-implementation" in draft._cite("x")
    card["implementation"] = {"kind": "wrapper", "package": "R pkg"}
    assert "re-implementation" not in draft._cite("x")
