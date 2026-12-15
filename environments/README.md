# BioFlow Reproducible Environments

Direct package ranges remain declared in `pyproject.toml` (`requires-python = ">=3.10"`).
Single-environment pinned constraints live in `environments/*-py312.txt` so broad library compatibility and deterministic test/CI environments stay separated.

## 1. Dependency Inventory & Classification

Cross-referenced against `pyproject.toml`, `.github/workflows/ci.yml`, `bioflow/doctor.py`, `bioflow/envinspect.py` / `bioflow/_envprobe.py` (stdlib-only kernel probe), `methods/*/card.yaml`, and `tests/`:

| Tier | Entry / Location | Packages | Notes |
| --- | --- | --- | --- |
| **Required core** | `pyproject.toml` `[project.dependencies]` | `filelock>=3`, `pyyaml>=6`, `requests>=2.28`, `pandas>=2.2,<3`, `numpy>=1.26`, `matplotlib>=3.7`, `psutil>=5.9` (`win32` only) | `doctor.py` verifies all core imports (`FAIL` on absence, including `psutil` on Windows). `_envprobe.py` uses Python stdlib only. |
| **Optional — scRNA-seq / bulk DE** | `.[sc]` | `scanpy>=1.10`, `anndata>=0.10`, `igraph`, `leidenalg`, `scikit-misc`, `scikit-image`, `decoupler>=2.0`, `pydeseq2>=0.5` (`scipy` pulled via `anndata`/`scanpy`) | Covers `sc_condition` and Python fallback bulk DE. |
| **Optional — spatial** | `.[spatial]` | `squidpy>=1.4` | Spatial neighbor graphs and Visium helpers. |
| **Optional — multiomics & statistics** | `.[multiomics]` | `statsmodels>=0.14`, `scikit-learn>=1.3`, `h5py>=3.8`, `pyarrow>=14` | Proteomics/metabolomics, synthesis, and tabular/HDF5 IO. |
| **Optional — manuscripts** | `.[paper]` | `python-docx>=1`, `openpyxl>=3` | `.docx` and `.xlsx` bundle export. |
| **Optional — specialized cards** | `.[extras]` | `liana>=1.2`, `infercnvpy>=0.5`, `celltypist`, `harmonypy`, `scvi-tools`, `cell2location`, `enrichmap>=0.3`, `pybanksy>=0.2` (imports as `banksy`), `rdkit` | Heavy deep-learning packages (`scvi-tools`, `cell2location`, `torch`, `cytotrace2_py`) are on-demand/Colab; `pybanksy`, `infercnvpy`, and `rdkit` run in mainline `full` CI. |
| **Optional — legacy NumPy 1.x compat** | `.[compat]` + `compat-py312.txt` | `commot==0.0.3`, `numpy==1.26.4`, `anndata>=0.10`, `scipy>=1.10`, `statsmodels>=0.14`, `scikit-learn>=1.3` (`pyarrow==19.0.1`, `rdkit` constrained) | `commot 0.0.3` uses `np.Inf` (removed in NumPy 2.0), while `pyarrow>=20` requires `numpy>=2.0`. Isolated in `compat` without global downgrade, `--no-deps`, or `PYTHONPATH` overlays. |
| **Test & lint only** | `.[dev]` | `pytest>=7`, `ruff>=0.4` | Used only by local test runs and CI. |
| **System & R stack** | `environments/r-packages.json`, `scripts/ci_r_env.py` | `Rscript` (R 4.5 / Bioc 3.22), CRAN/Bioc/pinned GitHub R packages, `pandoc` (optional docx conversion), `rclone` / `colab` (remote sync), `node` (optional JS syntax test), `HOMER` (`BIOFLOW_HOMER`, external binary) | `EPIC` is academic-only and never auto-installed in CI. |

## 2. Three Standard Python Installation Entrypoints

Always isolate the environment before installing or testing:

```powershell
$env:PYTHONUTF8 = "1"
$env:PYTHONNOUSERSITE = "1"
Remove-Item Env:PYTHONPATH -ErrorAction SilentlyContinue
```

1. **Lightweight Runtime Check (`runtime`, no R stack required)**
   ```bash
   python -m venv .venv-runtime
   .venv-runtime/bin/python -m pip install -c environments/runtime-py312.txt -e ".[dev]" anndata
   .venv-runtime/bin/python -m pip check
   ```
2. **Mainline Full Check (`full`, NumPy 2.x)**
   ```bash
   python -m venv .venv-full
   .venv-full/bin/python -m pip install -c environments/full-py312.txt -e ".[dev,sc,paper,multiomics]" pybanksy infercnvpy rdkit
   .venv-full/bin/python -m pip check
   ```
3. **Legacy Optional Package Check (`compat`, NumPy 1.26.x for `commot==0.0.3`)**
   ```bash
   python -m venv .venv-compat
   .venv-compat/bin/python -m pip install -c environments/compat-py312.txt -e ".[dev,compat]"
   # Or with rdkit together for combined E1c verification:
   .venv-compat/bin/python -m pip install -c environments/compat-py312.txt -e ".[dev,compat]" rdkit
   .venv-compat/bin/python -m pip check
   ```

Regenerate constraint files after intentional dependency updates:

```bash
python scripts/compile_envs.py
```

## 3. Verified vs Unverified Platform Matrix

- **Verified in this round**:
  - `Windows 11 x86_64`, CPython `3.12.10` (`runtime`, `full`, `compat`, each rebuilt twice including `--no-cache-dir`), R `4.5.1` (`minimal` R stack).
  - `Ubuntu Linux x86_64` (`ubuntu-latest` GitHub Actions), CPython `3.12` (`runtime`, `full` + full Bioc 3.22 R stack, `compat`).
- **Declared by `requires-python = ">=3.10"` / scheduled matrix, not directly re-tested in this round**:
  - `macOS` (`macos-latest`), CPython `3.10`, `3.11`, `3.13`.
  - Optional external/large reference datasets gated by `BIOFLOW_BIG_REFERENCES` (BayesPrism TCGA GBM tutorial) and `BIOFLOW_HOMER` (HOMER promoter motif binary + database), and academic-only R package `EPIC`.
