---
name: bioflow-baidu-sync
description: Pull files from Baidu Netdisk to Google Drive through a Colab CPU runtime with zero local bandwidth or disk usage (`python -m bioflow baidu ...`).
---

# 百度网盘 → Google Drive 云端直拉（旧版单向导入）

课题传到 SSH、从服务器回传或双盘同步请按 [cloud.md](cloud.md) 操作。下面的旧版导入会创建和释放运行时，
不能用于现有命名会话或双向同步。新流程使用官方 bdpan 网页授权，无需 Cookie。

通过 **Colab CPU 实例**作为云端中转（`BaiduPCS-Go v4.0.2` 从百度网盘拉取分批暂存 → `rclone` 写入 Google Drive → 立刻清理临时文件），本机只发送控制指令，大文件完全不走本地宽带和硬盘。

## 一次性配置（仅需做一次）

1. **配置 Google Drive 的 `rclone` remote**（推荐命名 `gdrive`）：
   ```powershell
   rclone config
   # 新建 remote -> 名称填 gdrive -> 类型选 drive (Google Drive) -> 浏览器完成登录授权
   ```
   验证：`rclone lsd gdrive:` 能看到你的 Google Drive 根目录。
2. **获取并保存百度网盘凭证**（从浏览器登录 `pan.baidu.com`，F12 → Application/存储 → Cookies → 复制 `BDUSS` 和 `STOKEN`）：
   ```powershell
   python -m bioflow baidu setup
   # 若为百度 SVIP 账号，可加 --svip（默认并发=10）；普通账号切勿强开高并发，保持默认 1 防止限速
   ```
   凭证仅保存在本机 `~/.config/bioflow/baidu.json`（不进 git 仓、不进 Google Drive）。
3. **检查本地就绪状态**（不申请 Colab 实例、不扣算力）：
   ```powershell
   python -m bioflow baidu check
   ```

## 日常使用

```powershell
# 1. 查看百度网盘目录（走 Colab CPU，用完自动关机）
python -m bioflow baidu ls /小鼠肝损伤bulk

# 2. 先预览将传输哪些文件、跳过哪些已传文件（--dry-run 不实际下载上传）
python -m bioflow baidu pull /小鼠肝损伤bulk/result_全样本 --dry-run

# 3. 正式拉取到 Google Drive（默认写入 gdrive:bioflow_baidu/小鼠肝损伤bulk/result_全样本）
python -m bioflow baidu pull /小鼠肝损伤bulk/result_全样本

# 可选：自定义目标目录、过滤大文件或保留调试会话
python -m bioflow baidu pull /小鼠肝损伤bulk/result_全样本 "bioflow_projects/legacy_bulk" --exclude "*.rds"
```

## 安全与防限速约定

- **默认保守并发**：普通账号默认 `max_parallel=1`、`max_download_load=1`，避免触发百度封控；仅在传入 `--svip` 或 `setup --svip` 时才提速到 `10 / 5`。
- **绝不泄露凭证**：`BDUSS` / `STOKEN` / `rclone.conf` 仅在执行时临时传至 VM 的 `/tmp`，脚本 `finally` 块与本地 `finally` 块分别负责擦除凭证并 `colab stop` 释放实例。
- **只传目标 remote**：上传到 VM 的 rclone.conf 只含 `--remote` 那一段，其他网盘的 token 不离开本机。
- **已传判断**：Drive 上同名文件大小与百度显示大小相差 1% 以内视为已传（百度显示的大小是四舍五入的）；百度上改过的文件会重新拉取。
- **`colab new` 失败或超时**：会自动 `colab stop` 并释放无名实例，不留计费实例。
