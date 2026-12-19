---
name: bioflow-cloud
description: Resolve a BioFlow topic on the Mac, transfer directly between Baidu Netdisk and the isolated SSH workspace, and reconcile both clouds on a dedicated Colab.
---

# Mac 课题查找与双盘工作流

| 位置 | 读写范围 |
|---|---|
| Mac | 查本地课题、发任务、合并笔记本、保存同步清单。大文件不经 Mac |
| 分析 Colab | 原有 `colab run --transfer rclone` 直接读写 Google Drive |
| SSH | `bio-server` 的 `/zzz/run` 内运行。直接读写百度网盘，原有 BaiduPCS-Go 保留 |
| 同步 Colab | 单独的命名会话，用 rclone 和官方 bdpan 在两盘之间传输 |

## 从一句课题描述定位

在仓库根目录用 `.venv/bin/python`。用户只需描述课题和希望做的事。抽取有辨识度的中英文关键词、技术名或数据集号，
用 `--find` 核对候选和上次备份路径。可以把中文术语翻译成项目中使用的英文再查。查不到时不要新建同名课题。
有多个候选时，先结合描述和子课题标题缩小范围。仍有歧义才集中询问。数据集登记表在主课题与子课题之间共享。

```sh
PY=.venv/bin/python
$PY -m bioflow run ssh --find "APAP Visium"
$PY -m bioflow run ssh --check
$PY -m bioflow colab sync --status
```

精确 ID 优先。标题、可选的 `project.json` 中的 `aliases`、ID、常见数据集编号支持大小写和空格归一化。
查找只访问本地记录，清单文件数不代表实时网盘状态。按 AGENTS.md 查目标课题的笔记本编辑、进度和待办。
切换环境前若有对端未同步结果，先按下一节执行该主课题同步。Mac 直接编辑或手动放入网盘的文件可用显式
`--project` 扫描。首次使用旧课题时建议先对照最新 Drive 清单。

## 独立 Colab 同步

使用 `colab sessions` 核对独立会话。以下 `S` 代表已经分配且没有其他任务的命名会话。创建会话遵守
[Colab 规则](colab.md)。同步命令不申请、释放或保活运行时。不要在原备份任务尚未结束时复用其会话。

```sh
S=bf-sync
$PY -m bioflow colab sync "$S" --check
$PY -m bioflow colab sync "$S" --prepare
$PY -m bioflow colab sync "$S" --authorize
$PY -m bioflow colab sync "$S" --project "APAP Visium"
$PY -m bioflow colab sync "$S" --project "APAP Visium" --apply --limit 100
$PY -m bioflow colab sync "$S" --apply --interval-minutes 30
```

- `--prepare` 仅准备同步 VM 的工具。它复用分析端的 rclone 引导程序，并按 SHA-256 核对百度官方安装与登录辅助脚本。
- 使用官方授权前，先向用户说明该会话会访问百度应用目录，期间有读写权限。经同意后用 `--authorize`。
  在可交互终端启动，将生成的百度官方授权链接交给用户。用户在浏览器完成后，回到原终端按一次回车继续。
  不索要密码、Cookie、验证码，不记录授权链接。授权保留在该 VM，结束使用后可在该 VM 执行 `bdpan logout`。
- 未给 `--apply` 只预览，列出需传输、比对或人工核对的文件。预览不下载文件正文，不更新同步基线。
  `--project` 处理整个主课题，包括共享数据与子课题。可重复指定，或指定 `_library`。不指定时处理本机待办队列。
  `--all` 同时处理队列和本机登记的课题及共享库。不要同步整个网盘。
- 每轮可设 `--limit` 限制单个课题的文件处理数。首次确认相同内容可能需要回读旧文件，建议先小批执行。
  后续使用本机保存的共同版本增量比对。执行中断时再次运行，先核对已存在的文件。下载失败自动重试。
  `--interval-minutes` 是 Mac 前台调度循环，需要 Mac 在线且独立 VM 可用。Ctrl-C 停止调度，待办保留。
- 只从本机临时发送 gdrive 配置段给独立 Colab。一次暂存一个文件及其可能的旧版本和回读副本。
  若连接中断且未确认清理，按提示核实 VM 中相应的临时目录。禁止降级为经 Mac 上传大文件。
- 本机队列、逐文件报告和共同版本在 `~/.local/state/bioflow/<工作区标识>/`。可用 `BIOFLOW_SYNC_STATE` 指定根目录。
  课题锁与队列适用于同一台调度机，避免从多台机器同时写入同一课题。Notebook 的 Colab 页展示队列和最近一次记录。

## 在 SSH 获取文件或分析

```sh
$PY -m bioflow run ssh "APAP Visium" --authorize --pull data/processed
$PY -m bioflow run ssh "APAP Visium" --authorize --pull data/processed --script /path/to/analysis.py
```

- 每个任务使用一条独立的 SSH 连接。服务器为共享 root，管理员可能在会话期间访问授权信息。
  先确认用户接受本次百度网页授权，再在可交互终端运行。授权流程同上。已配置的 `/zzz/bin/bdpan`
  把凭据限制在本次隔离会话的临时文件系统。连接结束后新任务需要重新授权，不把 Google 凭据发往 SSH。
- `--pull` 相对主课题目录，可重复给文件或文件夹。默认取所选课题目录，子课题只取
  `topics/<子课题>/`，需要主课题共享输入时要明确给出所有需要的路径。优先用最小必要范围。
  没有 `--script` 时只下载。目标为 `/zzz/项目/<主课题>/<任务号>/bioflow_projects/<主课题>/`。
- `--script` 支持本地 Python 或 R 脚本，在服务器课题目录执行，设置 `BIOFLOW_PROJECTS`、`BIOFLOW_PROJECT`
  和 `BIOFLOW_RUN_ID`。使用服务器已安装的包，先检查所需环境与方法，遵守原有计划、溯源和复核规则。
  脚本、`run.log`、`run.json` 留在任务目录。保持连接直至任务结束。发生错误时先检查已有产物，不自动重跑。
- 成功后只上传新建或变动的结果到百度工作目录。笔记本按原有 `note sync` 规则合并到 Mac，保留本地待办。
  SSH 和分析 Colab 的输出会登记到本机队列。跨盘同步由另一个命令执行，登记待办不代表同步完成。

## 数据保护与旧备份

百度官方 [bdpan](https://github.com/baidu-netdisk/bdpan-storage) 的所有路径相对 `/apps/bdpan/`。
工作目录为 `bioflow_projects`，上次备份 `Google云盘备份/bioflow_projects` 只读。
默认复用 `~/.local/share/bioflow/drive-to-baidu/备份最终复核.csv`，可用 `BIOFLOW_BACKUP_CSV` 指定。
优先取工作目录内的版本，并用清单定位其余旧文件。读取旧文件时按准确字节数和 MD5 校验。
旧清单的零字节路径可以重建。新空文件、旧备份分卷或不唯一的名称需人工核对。

不传播删除。已建基线后发现缺失时保留另一侧，不自动补回。双方同时修改、原始数据同名变更、
路径不唯一或校验不符均保留现状并报告。单侧更新已有结果时先保存旧目标到该盘的
`bioflow_versions/<主课题>/<版本号>/`，再检查目标版本并上传。云端没有跨盘原子事务，传输期间避免并发编辑。
若有冲突，先查命令输出的逐文件报告，保留两个版本并核对来源，解决后重做预览和同步。
