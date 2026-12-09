# 后续计划

本次测试在 2026-12-09 14:09（Stage 14 结束）后停止：14:50 起工作台由他人使用。下面是恢复测试时的顺序，依据各阶段规格表和 [Stage 15 规格表](stages/smtj_r4c5_stage15_spec_table.md) 第 5 节。

## 0. 恢复前

- **先重新打开闸门。** 2026-12-09 17:10 已按用户要求关闭实验室副本 `device_018S_R4C5_pbit.m` 的两个确认闸门（`compliance_confirmed`、`limits_confirmed` 改回 false）。恢复测试须经用户同意后再打开，改完跑 checkcode 和 test_dry_run。下面的只读脚本在真实模式下同样要求闸门打开。
- **重新确认落针和接触。** 工作台被别人用过，探针可能已经移动。先在 R4C5 上做一次只读检查（读 −10 mV），运行脚本见 [`pbit_r4c5_ro.m`](../code/runners/pbit_r4c5_ro.m)。
  - 2026-12-09 约 14:09 的最后一次读数是 35.78 Ω，之后没有再加偏压。
  - 如果读数明显偏离 35 Ω 附近，先停下来，不要直接跑 Stage 15。
- 限值不变：限流 105 mA，绝对电压 ≤ 5 V，R4C5 ≤ 2 V。一次只允许一个控制程序，遵守仪器锁。

## 1. Stage 15 实测：RESET 校验能否重新打开窗口

- 运行脚本 [`pbit_r4c5_stage15.m`](../code/runners/pbit_r4c5_stage15.m)。实测时加 7 步阶梯覆盖：`c15Mode='real'`，`c15Cfg=struct('R',struct('V',round(-(1.30:0.05:1.60),3)))`。
- 实测配置的 kit 估计约 2112 s，按以往经验实际约为估计的 0.63 倍。
- 分析函数在 [`code/analysis/s15/`](../code/analysis/s15/)。日志行前缀 A15，判据见规格表第 4 节。
- 15a 之后按下表选第二个标签：

| 15a 的结果 | 第二个标签 |
|---|---|
| 窗口重新打开（R ready ≥ 60 %） | **15a2**：同配置重复，检查可重复性 |
| 部分有效（20 % ≤ ready < 60 %） | **15b**：同样的 7 步阶梯，每步 10 s |
| RESET 校验无效（ready < 20 %） | **15b** 同上；仍无效时另写表，考虑更长的负偏压驻留或 0 V 休息 |
| 过 RESET 为主（R_v > 100 Ω 占多数） | **15b**：阶梯顶端降到 −1.50 V，每步 2 s |
| 安全停止或校准超出范围 | 停下来，先查原因 |

- 如果 15a 中 −1.60 V 步的最大电流 ≥ 100 mA，15b 的阶梯顶端降到 −1.55 V，因为每步 10 s 时整步限流会触发安全停止。

## 2. Stage 16：RESET 校验 + 固定测试偏压的 p-bit 重复性

- 前提：Stage 15 证明窗口能重新打开。
- 每个 episode 先做 RESET 校验，再用固定的 V_t（取 V50 附近）测试写，测 P(s > 0.5) 的重复性和随时间的漂移。
- 目标：确认在“RESET 校验 → 写”这个循环下，概率曲线可以重复、可以用 V_t 编程。这是原始任务第 2 点的要求。

## 3. 分时复用 Gibbs Ising 网络

- 已有结果：Stage 4b 用 kit 现有的 `gibbs` 阶段试过一次，用一个物理单元分时扮演 2 个自旋。结果是马尔可夫链近乎确定、会漂移、会卡住，不是玻尔兹曼采样。根本原因是 SET 的历史决定了 RESET 能否成功，单纯重新标定解决不了。详见 [Stage 4 规格表](stages/smtj_r4c5_stage4_spec_table.md) 和 [findings.md](findings.md)。
- [`code/kit_next/`](../code/kit_next/) 里是改好、还没装进 kit 的版本：
  - [`run_pbit_test.m`](../code/kit_next/run_pbit_test.m)：`gibbs` 阶段新增 `detect`（`'rise'` 或 `'drop'`）和 `r_pre_min_Ohm`。`'drop'` 用于随机开关方向是 SET 的单元，例如处于低态的 R4C5。
  - [`pbit_gibbs_report.m`](../code/kit_next/pbit_gibbs_report.m)：BLOCK 行显示 detect。
  - [`pbit_gibbs_selftest.m`](../code/kit_next/pbit_gibbs_selftest.m)：只在模拟器上运行，dev 副本 38/0 通过。
- 每次更新时，由其他自旋的当前状态算出局部场，再换算成写偏压。这对应原始任务第 3 点“用其他器件的输出驱动它”。
- 前提：Stage 15/16 给出可重复的概率曲线。
- 安装顺序：备份 kit → checkcode → test_dry_run → 两个 selftest → 模拟器演练 → 写规格表 → 实测。

## 4. 多值读出和写入

- 已有结果：
  - **闭环写-校验**可以把读数稳定地写进目标带：Stage 5 估计约 4 级、间隔约 5 Ω；Stage 7 的 7c 16/16、7b 23/23 进带。
  - **开环的单次测试写**做不到多值：可分电平（d′ ≥ 2，按 R_fin 计）Stage 13 只有 1–2 个，Stage 14 窗口关闭后只有 1 个。
- 下一步：走闭环路线。先用 RESET 校验（Stage 15）把起点拉进同一个电阻带，再用写-校验写出各个电平。判据是 SEP 行的可分电平数，以及 30 s 读驻留后的回弹。

## 5. 测试结束后的收尾

- 2026-12-09 17:10 按用户要求关闭了实验室副本 `device_018S_R4C5_pbit.m` 的 `compliance_confirmed` 和 `limits_confirmed`（`max_abs_voltage` 仍为 2.0 V）。仓库里的 [`code/config/device_018S_R4C5_pbit.m`](../code/config/device_018S_R4C5_pbit.m) 是关闭后的版本；Stage 1–14 测试时两个闸门为 true，见各次运行的 `config_snapshot.txt`。恢复测试时重新打开的闸门，测试结束后要再关上。
- 2026-12-08 修好了 `run_pbit_plan` / `run_pbit_cc` 的闸门漏洞：旧版在真实模式下也会打开闸门。修复记录见 [campaign_notes.md](campaign_notes.md)（2026-12-08 17:31 一节）。
- 实验室里还有几个更早的脚本和器件文件在真实模式下仍会打开闸门（`run_001_iv_ladder.m`、`run_it_series.m`、`run_iv_ladder.m`，以及 `device_001_it.m` 和 `device_001_iv.m`）。它们不在本仓库里，R4C5 也不用；要改需要先确认。

## 6. 不在本仓库的内容

- 更早的器件：001、052s_R2C2、dev1130，测试时间 2026-11-26 … 12-01。它们的数据和记录可以另行整理补充。
- 实验室测试框架本身（`setup_paths`、`begin_measurement`、`file_dataset` 等）不在仓库里。所以 `code/` 里的 MATLAB 代码只供阅读和复核分析，不能单独连仪器运行。
