from __future__ import annotations

from bioflow import refs


def test_styles_and_comment_safety():
    lib = [
        dict(key="smith", authors=["Smith A"], year="2020", title="Trial", verification={"status": "verified"}),
        dict(key="lee", authors=["Lee B"], year="2021", title="Follow-up", verification={"status": "verified"}),
    ]
    md = "Text [@smith].\n<!-- AGENT: consider adding [@lee] later -->\n"
    for style, marker in [
        ("vancouver", "[1]"),
        ("nature", "¹"),
        ("cell", "(Smith, 2020)"),
        ("apa", "(Smith, 2020)"),
    ]:
        out = refs.render(md, lib, style)
        assert marker in out
        # Uncited @lee inside HTML comment must not crash or inflate reference list
        assert "Follow-up" not in out


def test_updates_and_retracted_title_verification(monkeypatch):
    assert refs.parse_crossref({"updated-by": [{"type": "retraction"}]})["retracted"]
    assert refs.parse_crossref({"updated-by": None, "update-to": None})["retracted"] is False
    assert not refs.parse_crossref({"update-to": [{"type": "retraction"}]})["retracted"]
    assert refs.parse_crossref({"relation": {"is-corrected-by": [{}]}})["corrected"]
    xml = (
        "<PubmedArticle><MedlineCitation><Article>"
        "<PublicationType>Retracted Publication</PublicationType>"
        "</Article></MedlineCitation></PubmedArticle>"
    )
    assert refs.parse_pubmed_xml(xml)[0]["retracted"]

    # Publisher prepends 'RETRACTED: ' to title; verify_entry must record retracted=True without mismatch masking it
    monkeypatch.setattr(
        refs,
        "fetch_pubmed",
        lambda _ids: [{
            "pmid": "12345",
            "title": "RETRACTED: Hepatic injury signaling",
            "authors": ["Smith A"],
            "year": "2022",
            "retracted": True,
            "corrected": False,
        }],
    )
    entry = {"key": "smith2022", "pmid": "12345", "title": "Hepatic injury signaling", "authors": ["Smith A"], "year": "2022"}
    verified = refs.verify_entry(entry)
    assert verified["retracted"] is True
    assert verified["verification"]["status"] == "verified"
