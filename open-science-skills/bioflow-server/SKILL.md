---
name: bioflow-server
description: Run analyses on the user's own compute server from Open-Science - environment, official package installation, where files go, long jobs, and moving public datasets when the server's network is slow. Use for 服务器, 装包, 环境, 下载 GEO 数据, 长任务.
---

# 在服务器上跑

服务器的地址、目录规则以 Open-Science 里这台主机的备注为准，不写进仓库。下面用 `$ROOT` 代表备注里规定的那个唯一可写目录。

## 规矩

- 所有文件、环境、缓存、临时文件都在 `$ROOT` 里。备注里写了专用的运行命令就用它。
- 先看再动：`df -h $ROOT`、`free -g`、`nvidia-smi`、`ls $ROOT`。
- 不动已有环境。新环境单独建，装坏了不影响旧的。
- 装包、删文件之前先把命令给用户看。
- 超过几分钟的任务用 `nohup` 或 `tmux`，日志写到项目文件夹。

## 数据怎么上去

服务器下载公共数据很慢，按这个顺序走：

1. GEO、SRA 等公共数据先在 Colab 下载。
2. 存到谷歌硬盘，再转百度网盘。
3. 从百度网盘拉到 `$ROOT/项目/<课题>/data`。
4. 两头各算一次 `md5sum` 对上再分析。

## 装官方包

R 和 Bioconductor 的官方包都能从 conda-forge 和 bioconda 装，版本一致，不用编译。下面这组 2026-12-25 在 Linux、R 4.5.3 上实际装过，除了要从 bioconductor.org 再下载的数据包，其余都能加载：

```bash
export MAMBA_ROOT_PREFIX=$ROOT/micromamba
micromamba create -y -p $ROOT/envs/official-r -c conda-forge -c bioconda --strict-channel-priority \
  r-base=4.5 r-seurat r-harmony r-presto r-hdf5r r-msigdbr r-pheatmap r-wgcna r-survival r-survminer r-timeroc r-remotes \
  bioconductor-deseq2 bioconductor-apeglm bioconductor-enhancedvolcano bioconductor-edger bioconductor-limma \
  bioconductor-clusterprofiler bioconductor-enrichplot bioconductor-fgsea bioconductor-gsva \
  bioconductor-org.hs.eg.db bioconductor-org.mm.eg.db \
  bioconductor-dropletutils bioconductor-decontx bioconductor-scdblfinder bioconductor-speckle \
  bioconductor-ucell bioconductor-slingshot bioconductor-tradeseq bioconductor-complexheatmap \
  r-ggalluvial r-sna r-ggnetwork r-collapse r-circlize
micromamba create -y -p $ROOT/envs/official-py -c conda-forge python=3.12 pip
$ROOT/envs/official-py/bin/pip install scanpy igraph scikit-misc harmonypy celltypist decoupler pydeseq2 squidpy
```

- `org.*.eg.db`、`GO.db` 这类数据包在安装最后一步才从 bioconductor.org 下载。网络不通时安装**看起来成功但包不在**，装完一定逐个检查：
  `Rscript -e 'for (p in c("Seurat","DESeq2","clusterProfiler","org.Hs.eg.db","GO.db")) cat(p, requireNamespace(p, quietly=TRUE), "\n")'`
- CellChat v2 只在 GitHub 发布，作者给的装法是 `devtools::install_github("jinworks/CellChat")`。先征得用户同意。它要求 NMF ≥ 0.23，而 bioconda 的 `r-nmf` 只有 0.21，会报 `namespace 'NMF' 0.21.0 is being loaded`：从 CRAN 装 NMF（`install.packages("NMF")`，测试时是 0.28，cran.r-project.org 连不上就用 GitHub 上的 CRAN 镜像 `cran/NMF`），再装 CellChat。
- 装好后存一份 `sessionInfo()` 和 `pip freeze`，放进课题文件夹。
- 服务器语言环境是 C 时，图里的“·”“−”和希腊字母会变乱码：先 `export LC_ALL=C.UTF-8`。

## 跑脚本

本套 skill 的脚本都一样用：复制到课题文件夹，写一个 `params.json`，再运行。

```bash
Rscript 01_deseq2.R params.json        # 或 python 11_scanpy_cluster.py params.json
```

只把图、结果表、`sessionInfo` 和脚本取回来，大对象留在服务器上。
