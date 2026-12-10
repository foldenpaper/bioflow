---
name: bioflow-import
description: AI-first workflow for adopting irregular legacy bioinformatics projects (R/Seurat/bulk/mixed) into BioFlow via curated copies + `import_manifest.json`, keeping large binaries as external/Baidu pointers.
---

# AI 直接接管旧项目到 BioFlow

当遇到结构不统一的旧项目（例如 R 分步目录、探索性子目录、数百张核验变体图和大体积 `.rds`）时，**不写定制解析脚本**，由 AI 直接阅读目录结构、`README.md` 和表头，按以下清单把核心成果整合进 BioFlow：

## 操作清单（绝不改动原目录）

1. **只读摸底**：查看旧目录的 `README.md`、子目录结构、文件体积和主要结果表表头（区分主图 vs 核验/无标签变体图，区分科学结论表 vs 大文件/中间对象）。
2. **轻量复制进课题目录**（`bioflow_projects/<slug>/` 或并入已有课题）：
   - 精选主图 `.png` → `results/figures/`（跳过 `核查/` 等审计图和 `*_cairo`/`*_无基因名`/`*_review` 变体）；
   - 核心统计结果表 `.csv`/`.tsv` → `results/tables/<dataset>/`（跳过重复 `.xlsx` 与过大的绘图中间表）；
   - 原有 `.md` 结论文档 → `literature/legacy_notes/`；
   - **大文件保护**：`.rds`、`.h5ad`、`.gz`、`.zip` 等大文件一律不复制，仅保留外部路径。
3. **写入 `import_manifest.json`**：
   - 记录 `source_root`、可选 `baidu_archive`（如 `/小鼠肝损伤bulk/result_全样本`）；
   - 在 `de_tables` 登记差异表的 `target_rel` 与列名映射（`gene_col`、`lfc_col`、`padj_col`），供 `report.py` 直接做上下调方向核查；
   - 在 `copied` 和 `pointers` 分别记录已复制文件与未移动的大文件指针（含 `baidu_path`，日后需要时可用 `bioflow baidu pull` 0 本地流量拉取）。
4. **登记笔记本并打通报告/论文流**：
   - 用 `bioflow.notebook`（`init_notebook`、`upsert_dataset`、`set_step`、`add_todo`）写入 `datasets.yaml`、`progress.md`、`todo.md`；
   - 运行 `python -m bioflow report draft <project>` 生成 `report/report.md` 骨架，由 AI 补齐 `<!-- AGENT -->` 段落；
   - 运行 `python -m bioflow review <project> --step report` 校验数字与方向，随后即可用 `python -m bioflow report paper draft <project>` 进入网页端批注修订。
