from __future__ import annotations

from bioflow import report


def test_specific_table_and_column(tmp_path):
    tables = tmp_path / "results" / "tables"
    tables.mkdir(parents=True)
    for name, effect in [("T_cell", 1), ("B_cell", -1)]:
        (tables / f"de_{name}.csv").write_text(
            f"gene,log2FC,baseMean,padj\nCD3D,{effect},4,0.01\n",
            encoding="utf-8",
        )
    md = tmp_path / "report.md"
    md.write_text(
        "T cell CD3D log2FC = -1. B cell CD3D log2FC = 4. T cell CD3D padj = 0.01.\n",
        encoding="utf-8",
    )
    assert [x["value"] for x in report.check_contextual_facts(tmp_path, md)] == ["-1", "4"]


def test_case_sensitive_genes_rounding_and_methods_exclusion(tmp_path):
    tables = tmp_path / "results" / "tables"
    tables.mkdir(parents=True)
    # WAS and SET are real HGNC symbols that collide with English words if matched case-insensitively
    (tables / "de_Kupffer.csv").write_text(
        "gene,log2FoldChange,padj\nWAS,3.50,0.001\nHmox1,2.412,0.004\n",
        encoding="utf-8",
    )
    md = tmp_path / "report.md"
    md.write_text(
        "## Methods\nKupffer threshold was set to log2FC = 1.0 and FDR = 0.05 (95% CI).\n\n"
        "## Results\nIn Kupffer cells, Hmox1 was induced (log2FC = 2.4, padj = 0.004).\n"
        "<!-- AGENT: verify WAS log2FC = 99.0 -->\n",
        encoding="utf-8",
    )
    assert report.check_contextual_facts(tmp_path, md) == []


def test_missing_and_uncited_cross_references(tmp_path):
    figs = tmp_path / "results" / "figures"
    (figs / "review" / "Fig2a").mkdir(parents=True)
    (figs / "Fig2a.png").touch()
    # Archived review copies must be ignored
    (figs / "review" / "Fig2a" / "v001.png").touch()
    md = tmp_path / "report.md"
    md.write_text("Fig. 9z and Supplementary Table S1.\n", encoding="utf-8")
    issues = report.check_cross_references(tmp_path, md)
    assert len(issues) == 3 and any("WARN" in x for x in issues)


def test_prefixed_zero_padded_figure_files_match_mentions(tmp_path):
    """`14d__Figure01_volcano.png` is Figure 1: no word boundary after '_', and 01 == 1."""
    figs = tmp_path / "results" / "figures"
    figs.mkdir(parents=True)
    (figs / "14d__Figure01_volcano.png").touch()
    (figs / "14d__Figure02b_gsea.png").touch()
    md = tmp_path / "report.md"
    md.write_text("See Figure 1 and Fig. 2b.\n", encoding="utf-8")
    assert report.check_cross_references(tmp_path, md) == []
