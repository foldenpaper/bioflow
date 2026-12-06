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


def test_reimplementation_named_in_methods_text():
    from bioflow import draft
    c = next(c for c in methods.load_cards()
             if (c.get("implementation") or {}).get("kind") == "reimplementation" and c["source"].get("citation"))
    assert "re-implementation" in draft._cite(c["id"])
