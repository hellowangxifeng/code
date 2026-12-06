# 仓库说明

本仓库同步自本地工作目录 `C:\Users\Spidey\Desktop\code`，用于备份和版本管理
**代码、文档与小体积图片**。远程地址：
<https://github.com/hellowangxifeng/code>（私有仓库）。

## 已同步

- MATLAB 代码（`.m`）与 Python 代码（`.py`）
- 文档（`.md`、`.tex`、`.bib`、`.txt` 等）
- 小体积图片与示意图（`.png`、`.eps`、`.jpg`、`.vsdx`）
- 配置与小型表格（`.json`、`.yml`、`.xlsx`）

## 未同步（保留在本地）

以下内容由 `.gitignore` 排除，体积约 3.6 GB：

| 类型 | 体积 | 说明 |
|---|---:|---|
| `*.mat` | ~2.7 GB | 仿真/实验数据，最大单文件 897 MB |
| `*.csv` | ~440 MB | 原始与中间数据表 |
| `*.pdf` | ~197 MB | 论文、参考文献（`毕设论文/pic/` 的编译插图除外） |
| `*.fig` / `*.pickle` / `*.npz` | ~72 MB | 中间结果 |
| LaTeX 编译产物、缓存、临时文件 | — | 可重新生成 |

这样仓库保持在约 65 MB，不会触发 GitHub 单文件 100 MB 的限制。
需要完整数据时，请使用本地目录或另行做冷备份。

## 项目一览

| 目录 | 内容 |
|---|---|
| `RIS_dynamic/` | 动态海况下浮动 RIS 最优调相、延迟预测、服务角锥与粗糙面直达对照（主入口） |
| `RIS_delay/` | 调相硬件时延链、$\mathrm{SO}(3)$ 因果位姿预测（含 `vff_ar`）与新息安全阀等效抖动 |
| `RIS_phase/` | RIS 相位算法、光斑与链路仿真底层库 |
| `sea_wave/` | 海面波场、浮框配平与 RIS 六自由度水动力求解 |
| `W_RIS/` | RIS 下表面 BSF 与原始 MC 对比 |
| `RIS_model/` | RIS 器件参数与设计说明 |
| `date_set/` | OneDrive 水池浮体 6-DOF 实测数据集（用于外部泛化与极端波验证） |
| `yimiao/` | 水下蒙特卡洛光子传输模块 |
| `对比文献/` | 参考文献（PDF 未入库） |
| `毕设论文/` | 电子科技大学学位论文 LaTeX 工程（PDF 未入库） |

## 日常同步

在 `code` 目录运行一键脚本：

```powershell
.\sync.cmd
```

或指定提交说明：

```powershell
.\sync.cmd -Message "修了相位计算"
```

`sync.cmd` 只对当前进程临时放开 PowerShell 脚本限制，不修改系统安全设置。
也可以直接运行 `.\sync.ps1`，但需要先执行一次：

```powershell
Set-ExecutionPolicy -Scope CurrentUser RemoteSigned
```

脚本会自动排除 `.gitignore` 中的大数据，并拒绝超过 50 MB 的文件。

手动方式：

```powershell
cd C:\Users\Spidey\Desktop\code
git add -A
git commit -m "说明这次改了什么"
git push
```

拉取远程更新：

```powershell
git pull --rebase
```
