# 旧示例（只作参考）

这里的文件不在日常流程里，留着是为了看它们当时怎么写的：

- `00_setup_and_intake.ipynb`：agent + Colab CLI 之前，手动在 Colab 上装环境、做课题拆解的笔记本。现在由 agent 按 `skills/intake.md` 和 `skills/colab.md` 做。
- `02_ir_liver_gse315482.py`：IR 肝损伤 GSE315482 的手写分析脚本，`bioflow/recipes.py` 就是从它总结出来的。现在跑分析用 `python -m bioflow run <课题>`。

日常分析只有一个入口：`python -m bioflow run <课题>`（Colab 上由 `colab_monitor run … notebooks/run_plan.py` 包着它）。
