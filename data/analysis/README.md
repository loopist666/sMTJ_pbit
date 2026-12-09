# 分析归档（`data/analysis/`）

每次 kit 运行结束后，实验室框架会把这次运行的报告归档到这里，每个归档文件夹收一类测试。归档文件夹按 `<日期>_018S_<单元>_<配置>_<类型>` 命名，共 8 个：

| 归档 | 条目数 | 内容 |
|---|---|---|
| `2026-12-06_018S_R4C4_opencheck` | – | R4C4 开路检查（1 mA，±1 V）的 I–V 图和脚本，没有 INDEX.csv 和判定；原始数据在 `../raw/2026-12-06_211530_device_018S_R4C4_smtj_smtj_opencheck/` |
| `2026-12-06_018S_R4C4_hr_smtj_hr` | 1 | R4C4 高阻检查。STOP：接触检查在 −0.05 V 下只有 −2.62 nA（约 19 MΩ），判为开路 |
| `2026-12-08_018S_R4C4_hr_smtj_hr` | 1 | 高阻检查，**实际测的是 R4C5**（见下面的说明）。STOP：接触检查的第一个读数就顶到 10 µA 限流（R ≤ 5 kΩ），低于 10 kΩ 的安全下限 |
| `2026-12-08_018S_R4C5_smtj_smtj` | 1 | R4C5 `stage_check`。STOP：+1.0 V 下连续 3 次碰到 15.92 mA 限流 |
| `2026-12-08_018S_R4C5_pbit_noise` | 3 | R4C5 噪声测量 `small`、`survey`、`survey_hi`（`survey_hi` 在 +1.6 V 连续 50 次限流后中止） |
| `2026-12-08_018S_R4C5_pbit_write` | 3 | Stage 3（`cyc`、`mlw`、`pv_a`），2026-12-08 |
| `2026-12-09_018S_R4C5_pbit_ising` | 1 | Stage 4b（分时复用 Gibbs Ising） |
| `2026-12-09_018S_R4C5_pbit_write` | 63 | Stage 3（`pv_b`、`pv_a2`）、4a、4c、5、7–14，2026-12-09 |

> [!IMPORTANT]
> `2026-12-08_018S_R4C4_hr_smtj_hr` 和对应的原始数据 `../raw/2026-12-08_170719_device_018S_R4C4_hr_smtj_hr_check/` 名字里写的是 R4C4，但这次运行（2026-12-08 17:07）测的是 **R4C5**。用户 17:08 说明探针落在 R4C4 左侧的另一个物理单元上，见 [`../../docs/findings.md`](../../docs/findings.md) 第 0 节。数据和文件夹名都按原样保留，[`../catalog.csv`](../catalog.csv) 里这一行的 `cell` 写的是 R4C5，`note` 列有说明。

## 结构

- `INDEX.csv`：每个条目一行，列为 `no, folder, kind, V, n_runs, run_ids, time, verdict, reason`。
  - `V` 是这次运行中实际加过的最大偏压幅值，不是计划上限：pbit 条目等于原始数据 `run_summary.txt` 里的 `vmax_V`，smtj 条目等于 `max_abs_V`（在接触检查阶段就停止的运行为 0）。上限写在 `info.txt` 的 `What` 行，例如 `63_PBIT_1.6V` 是 `ceiling 1.800 V`。
  - `run_ids` 是原始数据文件夹名，对应 `../raw/<run_id>/`。
  - `verdict` 为 `pass` 或 `STOP`，`STOP` 时 `reason` 写明停止原因。
- 每个条目 `NN_<KIND>_<V>V/` 对应一次 kit 运行，包含：
  - `info.txt`：运行信息，包括阶段序列、上限、限流和结果；
  - kit 报告的 PNG、CSV 表和 `*_summary.txt`。
- 每次运行在哪个阶段、属于哪个运行标签，见 [`../catalog.csv`](../catalog.csv)。

## 上传时删掉的内容

1. **每个条目里原有的 `raw/` 子文件夹。** 它是 `data/raw/<run_id>/` 的副本（不含 `.mat`），`info.txt` 里也写明了这一点。上传前逐个文件比对过 SHA256：73 个条目、584 个文件全部相同，两边的文件列表也完全一致。所以 `info.txt` 中的 `-> raw/` 请对应到 `../raw/<run_id>/`。
2. **所有 `.mat` 文件。** 包括 `measurement_data.mat`、`metadata.mat`、`config_snapshot.mat` 等，共约 1.1 GB。它们与同一文件夹的 CSV、JSON、TXT 内容重复。

`info.txt`、`config_snapshot.txt`、`metadata.json` 等文件里保留了测量机上的绝对路径（`C:\Agent_assist_project\...`）。这些文件按原样保存，没有改动，校验值见 [`../SHA256SUMS`](../SHA256SUMS)。
