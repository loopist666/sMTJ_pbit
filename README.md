# sMTJ p-bit：器件 018S 多单元分期测试总库

> [!IMPORTANT]
> 本仓库按**测试日期与物理器件/探针状态**严格分栏归档，历史对照数据与新阶段测试完全隔离：
>
> | 归档批次 | 测试日期 | 目标器件与物理状态 | 独立目录位置 | 核心结论 |
> | :--- | :--- | :--- | :--- | :--- |
> | **新阶段归档（BTO–NiFe VAN）** | **`2026-12-25 ~ 2026-12-26`** | **`018S R4C4`（重新落针恢复导通）** | `code/2026-12-25_018S_R4C4_van/`、`data/raw_2026-12-25_018S_R4C4/`、`results/2026-12-25_018S_R4C4_van/`、`logs/2026-12-25_018S_R4C4_van/`、[详情报告](docs/2026-12-25_018S_R4C4_van_report.md) | 多纳米柱并联 3–5 态跃迁（`-0.25 V` `K=5, H=2.28 bits`、`51` 次 RTN `dBIC=196`）；闭环二值 Ising `G=27.53 (p=1.55e-07)`；`K*=4` 客观定阶及自适应 `K*=5` 首测 |
> | 历史基线归档 | `2026-12-06 ~ 2026-12-09` | `018S R4C4`（12-06 高阻开路）与 `018S R4C5`（模拟忆阻器对照） | 根目录既有 `code/`、`data/raw/`、`results/`、`logs/`、[findings.md](docs/findings.md) | 保持原样未改动；`R4C5` Stage 14 停于 `35.78 Ω` |

---

## 2026-12-25 ~ 2026-12-26：`018S R4C4`（重新落针 BTO–NiFe VAN）多态 p-bit 与在环硬件 Ising / Potts 测试

本批次围绕 Keithley 4200A-SCS 上重新落针恢复 `38.77 Ω` 低阻通路的 **`018S R4C4`**（结合 `SI HAADF 340 kx combine.tif` 的 BTO–NiFe 垂直排列纳米复合结构），完成共计 **11 次实机测试**（索引见 [data/catalog.csv](data/catalog.csv) 末尾 `cell = R4C4_reland_20261225`，完整性校验见 [data/raw_2026-12-25_018S_R4C4/SHA256SUMS](data/raw_2026-12-25_018S_R4C4/SHA256SUMS)）。全部实验详情与逐段图表见 [docs/2026-12-25_018S_R4C4_van_report.md](docs/2026-12-25_018S_R4C4_van_report.md)。

| 批次 | 日期时间 (`run_id`) | 测试模式与内容 | 关键实测结论 | 图 |
| :--- | :--- | :--- | :--- | :--- |
| 接触恢复与宽压演化 | `2026-12-25 01:14–02:24` (`011430`..`021822`) | H0 探测 → `38.77 Ω` 低阻核验 → `S1` 基线 → `S2a (±0.40 V)` → `S2_wide (±1.50 V)` | `-0.40 V` 首现 `209↔306 Ω` (`10` 次跃迁)；`+0.40 V` 回 `212.3 kΩ`；`+0.80 V` 跳出高阻回 `48.5 Ω`；`-1.30 V (-56.4 mA)` 断至 `4.78 GΩ` | [S2a](results/2026-12-25_018S_R4C4_van/figures/s2a_regime_zoom.png)、[Wide](results/2026-12-25_018S_R4C4_van/figures/s2_wide_zoom.png) |
| GΩ 滞留唤醒与转移矩阵 | `2026-12-25 18:59–19:43` (`185949`, `193030`) | `30 s` `3.87 GΩ` 保持 + `<2 V` 唤醒；`80 mA 'dc'` 放宽限流多态扫描 | `+0.80 V` / `+1.80 V` 脉冲唤醒出 GΩ；`-0.400 V` 呈 `K=3` `[1.89, 2.25, 2.58] kΩ`，`-0.900 V` 呈 `K=2` `[279, 461] kΩ` | [VANv2](results/2026-12-25_018S_R4C4_van/figures/van_multistate_report_v2.png) |
| 自恢复与 `51` 次稳态 RTN | `2026-12-25 20:54` (`205447`) | 静置 `72 min` 后重新探测 + `-0.250 V` 60 s 维持 | `4.67 GΩ` 零偏自弛豫回 `499 Ω`；`-0.250 V` 连续捕获 **`51` 次双向跃迁** (`3275 ↔ 3338 Ω`, `dBIC=196.1`) | [Wakeup/RTN](results/2026-12-25_018S_R4C4_van/figures/van_wakeup_report.png) |
| 多纳米柱并联电导与离线求解 | `2026-12-25 22:45–23:05` (`224547`) | `±0.95 V` 短窗多态切换 + `14,467` 实测点离线 Ising/Potts 求解 | `0` 限流、`0` GΩ 滞留，`-0.250 V` 与 `-0.10 V` 均呈 **`K=5`**（`152` 个 $\Delta G$ 量子）；离线 3 着色 $100\%$ 求解 | [Multipillar](results/2026-12-25_018S_R4C4_van/figures/van_multipillar_report_real.png)、[Offline Ising](results/2026-12-25_018S_R4C4_van/figures/van_ising_offline_report.png) |
| 在环硬件（HITL）二值 Ising | `2026-12-25 23:09` (`230926`) | 4200A-SCS 闭环 `+0.40 V` 可重复入口 + `maxcut_4` / `ferro_4` (`88` 次更新) | 实时 `V50=0.240 V, w=0.025 V`；`maxcut_4 P_gs=0.977`、`ferro_4 P_gs=1.000`、**`G=27.53 (p=1.55e-07)`**；`0` 限流 | [HITL Ising](results/2026-12-25_018S_R4C4_van/figures/van_ising_real_report.png) |
| 实测定阶（`K*=4`）与自适应实机 Potts | `2026-12-26 00:21–01:21` (`010956`) | `230926` 1D DP 定阶 `K*=4` 逐态测评 + 4200A-SCS 自适应 `K*` (`140` 次更新) | 离线 `K*=4` `4-Coloring` `100%` 求解；实机在线选出 `K*=5`（`[1.70..5.09]x`, `0` 限流），并定位出校准后势垒软化与 `R_pre` 分母偏移现象 | [K* Benchmark](results/2026-12-25_018S_R4C4_van/figures/van_state_benchmark_report.png)、[HITL Potts](results/2026-12-25_018S_R4C4_van/figures/van_potts_real_report.png) |

---

# 历史基线：器件 018S 的 p-bit 与 Ising 测试（2026-12-06 … 12-09）

本仓库收录 2026-12-06 至 12-09 在 Keithley 4200A-SCS 上对器件 018S 的两个单元（R4C4、R4C5）所做的 p-bit 测试：原始测量数据、kit 归档报告、各阶段规格表、分析输出、图、控制台日志和 MATLAB 测试代码。测试任务（用户 2026-12-06）是：先检查器件是否符合 [loopist666/sMTJ_annealing](https://github.com/loopist666/sMTJ_annealing) 测得的分布；符合就改变偏压或预处理，让概率曲线发生可重复的变化，再用其他器件的输出驱动它，搭建 Ising p-bit 网络，并考虑多级多值读写，寻找可重复、可编程的稳定分布；不符合就先调偏压或预处理去拟合，仍不符合则继续 p-bit 路线（不要求完全符合原分布）。限流 105 mA，电压上限 5 V（R4C5 上限 2 V）。

**主线结果：两个单元都没能和参考分布对比；R4C5 在秒级直流驻留下是带慢隐变量的确定性模拟忆阻器，不是本征 p-bit。** 写-校验能让 RESET 一侧的写入型 P 曲线重复（Stage 5：V50 1.080 / 1.093 / 1.068 V），但改变起点不能编程曲线；SET 一侧即使每次写前先 D 写到目标带，曲线位置仍随历史漂移约 0.1 V，两个标签之间不能重复（Stage 12、13）。Stage 14 的深 D 写之后，器件停在约 35 Ω 的“底”上，窗口关闭。

> [!NOTE]
> 测试停在 Stage 14（2026-12-09 14:09，最后读数 35.78 Ω）。14:50 起工作台由他人使用，已经准备好的 Stage 15（用 RESET 校验重新打开窗口）只在模拟器上演练过，没有在器件上运行。17:10 已按用户要求关闭 R4C5 器件文件的两个确认闸门。恢复测试的步骤见 [docs/roadmap.md](docs/roadmap.md)。

## 主要发现

- **两个单元都没能和参考分布对比。** R4C4 原来 20–40 Ω 的低阻通路已经不在（12-06：±1 V 下 142–143 kΩ，23:36 H0 约 19 MΩ，判为开路）。R4C5 是 R4C4 左侧的另一个物理单元，身份门没过（\|I(−1 V)\| = 8.24 mA，门限 15–70 mA）。所以与 sMTJ_annealing 参考分布的符合性检查在两个单元上都没有做。
- **R4C5 是双极性阻变单元，不是平稳 RTN 型 p-bit。** +1 V 事件（3 次 15.92 mA 限流）后电阻从 263.7 Ω 变成 61.6 Ω。≤ 0.30 V 时很安静：1/f 噪声，没有 RTN，σ_rel 3.1–6.8e-4。更高电压下双极性阻变：约 −0.60 V RESET、+0.65 V SET，25/25（p ≈ 3e-8）。+1.6 V 驻留连续 50 次限流，触发紧急停机。
- **写入型概率曲线的形状由 SET 的历史决定。** Stage 3 中 SET +1.20 V 之后，2 s RESET 的过渡很陡（V50 1.005 V，w 0.0058 V）。SET +0.90 V 常常失败，并把单元棘轮式推到约 200 Ω。Stage 4b 一个单元分时扮演 2 个自旋的 Gibbs / Ising 链近乎确定、会卡住：P(基态) F1 0.974、AF 0.667，F2 只有 8/80 次有效，不是玻尔兹曼采样。
- **写-校验能让曲线重复，但不能编程。** Stage 5 的 V50 为 1.080 / 1.093 / 1.068 V，5b 对 5a 只差 +0.013 V。RESET 是确定性的乘法增量，逐次散布 log SD 约 3 %，相当于 w ≈ 0.011 V。所谓 p-bit 曲线只是 1.15 的阈值切在确定性的比值上。
- **慢隐变量造成棘轮和漂移。**
  - Stage 8：状态稳定的 17 个循环，SET 开关电压都在 1.18 / 1.20 V。
  - Stage 11：s 曲线中点每 +10 % R_std 右移 0.025 V（p 2e-22）。
  - Stage 12d：episode 内 R_std 每循环 +4.68 / +5.93 %。
  - 两个标签的曲线不能重复：Stage 12 差 0.107 V（p 9.6e-05），Stage 13 差 0.138 V（p 0.0012）。
- **随机性主要来自循环间部分 SET 的散布。** Stage 13 合并 P(s > 0.5) 在 0.90–1.30 V 为 [0 0.13 0.5 0.63 0.75]（V50 1.157 V）。本征的突变开关很少：Stage 9 为 1/16，Stage 10 为 20 次强 SET 中 1 次。
- **多值只在闭环下部分可行。**
  - Stage 5 写-校验估计约 4 级、间隔约 5 Ω。
  - Stage 7c 在校验过的起点上用 RESET 电压写出 5 个电平（第 2–3 组 70.0–105.7 Ω；含紧接校准的第 1 组时只有 1/5 的相邻 d′ ≥ 3）。30 s 读驻留中上漂 +0.75–3.82 %。
  - 开环单次写只有 1–2 个可分电平：Stage 3 `mlw` 1 级，Stage 13 1–2 级，Stage 14 1 级。
- **Stage 14 后窗口关闭。** 第 1 次 +1.65 V 深 D 写（R0_D 49.14 → 31.4 Ω）之后，器件停在约 35 Ω 的“底”。3 次 −1.30 V 2 s RESET 只能回到 35–38 Ω，窗口中位 0.30 / −0.10 Ω。最后读数 35.78 Ω（2026-12-09 14:08:59）。

![Stage 13 合并图：两个标签的写入结果和 P(s > 0.5)](results/figures/r4c5_stage13_pool.png)

Stage 13 合并图：每次写入前先 D 写到 [20, 36] Ω，再加一次测试 SET（0.90–1.30 V）。(c) 中 13a（蓝）和 13a2（橙）的 P(s > 0.5) 曲线相差 0.138 V（LR p 0.0012），黑线是合并拟合（V50 1.157 V）。图标题是分析脚本按宽松判据给出的自动标签，结论以 [findings.md](docs/findings.md) 第 15 节为准。

## 各阶段一览

器件 018S，单元 R4C4（12-06）和 R4C5（12-08 起）。时间是器件上实际运行的时间（准备和模拟器演练不算在内）。详细结果见 [docs/findings.md](docs/findings.md)。

| 阶段 | 日期时间 | 内容 | 主要结果（1 句） | 图 |
|---|---|---|---|---|
| R4C4：smtj kit、opencheck、HR 检查 | 2026-12-06 17:53–23:38 | 新 smtj kit 和规格表；连接检查、只读、opencheck（1 mA，±1 V）、高阻态 `hr_check` | 原来 20–40 Ω 的低阻通路已经不在（±1 V 下 142–143 kΩ，±0.05 V 下约 290 kΩ），23:36 的 H0 判为开路（−2.62 nA，约 19 MΩ）；参考分布符合性检查没有做 | [I–V](results/figures/opencheck_iv.png) |
| R4C5：身份检查与 +1 V 事件 | 2026-12-08 17:06–17:30 | H0（实际测的是 R4C5）、只读、`stage_check`、只读复查 | R4C5 是 R4C4 左侧的另一个物理单元；身份门没过（\|I(−1 V)\| = 8.24 mA，门限 15–70 mA），+1 V 时连续 3 次碰到 15.92 mA 限流后停止，低偏压电阻从 263.7 Ω 降到 61.6 Ω | — |
| R4C5 噪声 `small` | 2026-12-08 18:36 | ±0.05、±0.10 V 直流驻留，各 30 s | 很安静：读数 63.59 → 63.71 Ω，σ_rel 3.4–5.7e-4，1/f 噪声，没有 RTN | [概览](results/figures/r4c5_small_overview.png)、[噪声](results/figures/r4c5_small_noise_survey.png) |
| R4C5 噪声 `survey` | 2026-12-08 19:04 | ±0.05 … ±0.30 V，各 60 s，加回程 | 没有 RTN，限流 0 次；0.30 V 时电导只高约 4 %，偏压对噪声的可编程性不显著（配对 z 1.62） | [噪声](results/figures/r4c5_survey_noise.png) |
| R4C5 噪声 `survey_hi` | 2026-12-08 19:18–19:36 | ±0.35 … ±2.0 V，各 30 s（先负后正），上限 2 V | 双极性阻变：约 −0.60 V RESET、+0.65 V SET，25/25 次读数变化方向跟随极性（p ≈ 3e-8）；+1.6 V 驻留连续 50 次限流，19:36:22 紧急停机 | [概览](results/figures/r4c5_survey_hi_overview.png)、[驻留](results/figures/r4c5_survey_hi_holds.png) |
| R4C5 只读 | 2026-12-08 22:09 | −10 mV 接触检查 + 10 次读取 | 28.358 Ω（CV 0.03 %），不是短路也不是开路 | — |
| Stage 3 | 2026-12-08 23:39 – 12-09 00:24 | 双极性循环 `cyc`、多电平 SET `mlw`、写入型 p-bit `pv_a` / `pv_b` / `pv_a2` | 能重复写入（窗口 6.3，d′ 5.07），但 HRS 上漂；SET 电平只能分 1 级；SET +1.20 V 之后的 RESET 过渡很陡（V50 1.005 V，w 0.0058 V），SET +0.90 V 常常失败、把单元棘轮式推向高阻，A–B–A 没有恢复 | — |
| Stage 4（4a / 4b） | 2026-12-09 00:40–01:31 | 4a：细网格 P(\|V\|)；4b：一个单元分时扮演 2 个自旋，做 Gibbs / Ising（F1 / AF / F2） | 4a 拟合 V50 1.054 V、w 0.0334 V，但这是三种状态的混合；4b 的链近乎确定、会卡住（P(基态) F1 0.974、AF 0.667，F2 只有 8/80 次有效），不是玻尔兹曼采样 | [4a](results/figures/r4c5_4a_write_report.png)、[4b Gibbs](results/figures/r4c5_4b_gibbs_report.png)、[4b 写入](results/figures/r4c5_4b_write_report.png) |
| Stage 4c | 2026-12-09 01:46–02:29 | 每次 SET 前先预 RESET −1.30 V 2 s；A1（SET +1.20 V）、B（+1.00 V）、A2（+1.20 V） | A1 / A2 的 V50 为 1.000 / 0.980 V（宽松意义上可重复），但预 RESET 使 SET 读数每循环上漂约 1 %，翻转以“中间”为主；B 没有过渡，SET 电压不能当作调 V50 的旋钮 | [A1](results/figures/r4c5_4c_A1_write_report.png)、[B](results/figures/r4c5_4c_B_write_report.png)、[A2](results/figures/r4c5_4c_A2_write_report.png) |
| Stage 5（5a / 5b / 5a2） | 2026-12-09 03:01–03:40 | 写-校验：每次运行前 +1.20 V 校准，目标带按 R_cal 缩放；RESET 尝试 −\|V\| 2 s；每次运行 60 个循环 | 棘轮消除（60/60 个起点在带内）；V50 1.080 / 1.093 / 1.068 V，可重复 1、可编程 0；RESET 是确定性的乘法增量（w ≈ 0.011 V），不是本征 p-bit | [5a](results/figures/r4c5_stage5_5a_write_report.png)、[5b](results/figures/r4c5_stage5_5b_write_report.png)、[5a2](results/figures/r4c5_stage5_5a2_write_report.png) |
| Stage 6 | — | 分时复用 Ising（需要先改 kit） | 推迟，没有测 | — |
| Stage 7（7d / 7c / 7b / 7a） | 2026-12-09 04:01–04:44 | 不改 kit 的模拟状态图：开环脉冲串、多级写加读驻留、驻留时长、电压阶梯 | 以确定性为主的模拟忆阻器：RESET 电压可以编程平稳电平（80.6 / 91.1 / 111.7 Ω），但重复块比第 1 块低约 20 %；所有电平读出时按 log t 上漂；随机事件只有 2 次延迟突变 SET 和 1 次 RTN 样切换 | [7d](results/figures/r4c5_stage7_7d.png)、[7c](results/figures/r4c5_stage7_7c.png)、[7c 漂移](results/figures/r4c5_stage7_7c_drift.png)、[7b](results/figures/r4c5_stage7_7b.png)、[7a](results/figures/r4c5_stage7_7a.png)、[SET 开关](results/figures/r4c5_stage7_setsw.png) |
| Stage 8（8a / 8a2） | 2026-12-09 05:12–06:15 | SET 斜坡测开关电压，各 18 个循环 | 开关电压由器件状态决定：状态稳定的 17 个循环都在 1.18 / 1.20 V 开关；V50 1.1472 → 1.1757 V，突变 SET 0/18、2/18 | [8a](results/figures/r4c5_stage8_8a.png)、[8a2](results/figures/r4c5_stage8_8a2.png)、[对比](results/figures/r4c5_stage8_compare.png) |
| Stage 9（9a / 9a2） | 2026-12-09 06:15–07:20 | RESET 类型 × SET 类型 2 × 2 | 突变 SET 合计 1/16，各因子 Fisher p 都是 1.000；开关电压只随运行（+0.15 V）和圈序（+0.026 V/圈）变化 | [9a](results/figures/r4c5_stage9_9a.png)、[9a2](results/figures/r4c5_stage9_9a2.png)、[合并](results/figures/r4c5_stage9_pool.png) |
| Stage 10（10a / 10a2） | 2026-12-09 07:22–08:35 | D / U 写入加 P 探针 | 写不动（SEP p 0.400 / 1.000）；高支路 20 次强 SET 中有 1 次随机切到新的低态（33–40 Ω） | [10a](results/figures/r4c5_stage10_10a.png)、[10a2](results/figures/r4c5_stage10_10a2.png)、[合并](results/figures/r4c5_stage10_pool.png) |
| Stage 11（11a / 11a2） | 2026-12-09 08:35–09:33 | 单脉冲 SET 的 P 曲线，10 个偏压 × 5 次 | 11a 拟合 V50 1.163 V、w 0.0471 V，实际上是确定性的渐变部分 SET 加状态棘轮（中点每 +10 % R_std 右移 0.025 V，p 2e-22）；11a2 所有偏压 P = 0 | [11a](results/figures/r4c5_stage11_11a.png)、[11a2](results/figures/r4c5_stage11_11a2.png)、[合并](results/figures/r4c5_stage11_pool.png) |
| Stage 12（12d：12a / 12a2） | 2026-12-09 09:52–10:54 | D 写（SET 阶梯 ≤ +1.50 V）+ 每个 episode 9 个 U 探针循环，每标签 5 个 episode | D 写 10/10 ready；episode 内 R_std 每循环 +4.68 / +5.93 %（锯齿）；两标签曲线相差 0.107 V（p 9.6e-05），不可重复 | [12a](results/figures/r4c5_stage12_12a.png)、[12a2](results/figures/r4c5_stage12_12a2.png)、[合并](results/figures/r4c5_stage12_pool.png) |
| Stage 13（13a / 13a2） | 2026-12-09 11:11–12:20 | 每次写前 D 写（+1.30 … +1.50 V，目标带 [20, 36] Ω）+ 一次测试 SET（0.90–1.30 V），每标签 20 个 episode | D 写 27/40 ready；R_fin 只有 1–2 个可分电平；合并 P(s > 0.5) = [0 0.13 0.5 0.63 0.75]，V50 1.157 V；两标签相差 0.138 V（p 0.0012） | [13a](results/figures/r4c5_stage13_13a.png)、[13a2](results/figures/r4c5_stage13_13a2.png)、[合并](results/figures/r4c5_stage13_pool.png) |
| Stage 14（14a / 14a2） | 2026-12-09 12:55–14:09 | 深 D 写（+1.30 … +1.80 V，目标带 [20, 32.5] Ω）+ 一次测试 SET（0.90–1.20 V），每标签 20 个 episode | D 写 40/40 ready，但第 1 次 +1.65 V 深 D 写（R0_D 49.14 → 31.4 Ω）之后器件停在约 35 Ω 的“底”，窗口中位 0.30 / −0.10 Ω，没有可用的曲线；结束读数 35.78 Ω | [14a](results/figures/r4c5_stage14_14a.png)、[14a2](results/figures/r4c5_stage14_14a2.png)、[合并](results/figures/r4c5_stage14_pool.png) |
| Stage 15（RESET 校验） | 2026-12-09，只做了准备 | 每次测试 SET 前走负阶梯 −1.30 … −1.60 V（7 步，目标带 [42, 5000] Ω），再做测试 SET +0.90 … +1.30 V 2 s | 只在模拟器上演练过（模拟，不是器件数据）；14:50 起工作台由他人使用，实测没有开始 | — |

## 当前器件模型

截至 2026-12-09 14:09（Stage 14 结束），R4C5 在秒级直流驻留、−10 mV 读取的条件下，表现为带慢隐变量的确定性模拟忆阻器，而不是本征 p-bit（Stage 5、Stage 13）。正偏压给出渐变的部分 SET；负偏压 RESET 是确定性的乘法增量，逐次散布 log SD 约 3 %。写入后读数按对数时间部分回升：深 D 写后 10 s 回升 3.47 / 3.46 Ω，约 1.2 Ω/decade。慢隐变量随循环被推高（棘轮），s 曲线中点随之右移（Stage 11：R_std 每 +10 % 右移 0.025 V）。曲线的绝对位置随历史漂移约 0.1 V，两个标签之间不能重复（Stage 12 LR p 9.6e-05，Stage 13 LR p 0.0012）。p-bit 式的随机性来自循环间部分 SET 的散布：Stage 13 合并 P(s > 0.5) 在 0.90–1.30 V 为 [0 0.13 0.5 0.63 0.75]。Stage 14 的 +1.65 V 深 D 写之后出现约 35 Ω 的“底”，3 × −1.30 V RESET 拉不出来，窗口关闭（R0 − R_D 中位 0.30 / −0.10 Ω）。还没有测过更深的负阶梯（Stage 15）能否重新打开窗口；导电机制（导电细丝还是势垒软击穿）也没有证实。

## 数据与器件

器件 018S，单元 R4C4（2026-12-06）和 R4C5（2026-12-08 起）。R4C5 是 R4C4 左侧的另一个物理单元，也不是 sMTJ_annealing 参考数据的来源单元，所以那边文档里“R4C4 与 R4C5 为同一主器件”的说法不适用于本仓库。2026-12-08 17:07 的高阻检查名字里写的是 R4C4，实际测的是 R4C5（见 [catalog.csv](data/catalog.csv) 的 `note` 列）。

| 集合 | 数量 | 内容 |
|---|---|---|
| [原始数据](data/raw/) | 78 个运行，608 个文件，140.5 MB | 每次运行一个文件夹：测量 CSV、元数据、仪器命令日志、运行摘要 |
| [kit 归档](data/analysis/) | 8 个归档，73 个条目 | 每次运行的 kit 报告（PNG、CSV、摘要）和 `INDEX.csv` |
| [阶段分析输出](results/stage_outputs/) | Stage 7–14，104 个文件 | 每个标签和两标签合并的分析表格与图 |
| [图](results/figures/) | 42 张 PNG | 各阶段的报告图 |
| [规格表](docs/stages/) | 16 份 | 每个阶段的计划、判据和实际结果 |
| [控制台日志](logs/) | 25 个 | 运行脚本的屏幕输出 |

[运行目录](data/catalog.csv) · [SHA256](data/SHA256SUMS) · [归档说明](data/analysis/README.md) · [数据格式](docs/experiments.md)

上传时删掉了所有 `.mat` 文件（约 1.1 GB，内容与同一文件夹的 CSV、JSON、TXT 重复）和归档条目里重复的 `raw/` 子文件夹（73 个条目、584 个文件与 `data/raw/` 逐字节相同）。其余数据文件都按原样保存。

## 阅读与复现

- [测试结果：按时间顺序的全部阶段、综合结论和局限](docs/findings.md)
- [实验方法：仪器、安全限值、kit、分析定义、数据格式和文件对应关系](docs/experiments.md)
- [各阶段规格表](docs/stages/)
- [实验记录摘录：逐条时间线](docs/campaign_notes.md)
- [后续计划](docs/roadmap.md)

测试代码是 MATLAB（只用基础 MATLAB），运行在实验室的 4200 测试框架里（KXCI 驱动、安全层、数据归档）。框架不在本仓库，所以 kit 和运行脚本不能单独上机。代码、日志和数据文件都按测量时的样子保存，里面写的是测量机上的路径（`C:\Agent_assist_project\…` 和 agent 的 scratch 目录），对应到本仓库的位置见 experiments.md 第 7、8 节。kit 自带模拟器（`PbitSimDevice`、`SmtjSimDevice`），文档里标注“模拟”的结果都来自模拟器，不是器件数据。`code/kit/pbit/README.md` 是 kit 初版的说明，个别默认值和本次用的器件文件不同，以 experiments.md 为准。

```text
data/raw/               原始测量数据，每次运行一个文件夹
data/analysis/          kit 归档报告和 INDEX.csv
data/catalog.csv        运行目录：时间、单元、阶段、标签、日志、归档条目
data/SHA256SUMS         data/ 下所有文件的 SHA256
results/figures/        各阶段的图
results/stage_outputs/  Stage 7–14 的分析输出，每个标签一个文件夹
docs/                   测试结果、实验方法、实验记录摘录、后续计划
docs/stages/            各阶段规格表
logs/                   运行脚本的控制台日志
code/kit/               smtj kit 和 pbit kit：测试执行、停止规则、模拟器、自检
code/analysis_kit/      kit 的报告函数
code/config/            器件文件：限值、安全设置、确认闸门
code/runners/           各阶段运行脚本和模拟器演练设置
code/analysis/          各阶段分析（s7–s15）和几个辅助脚本
code/kit_next/          改好但还没装进 kit 的 gibbs 相（detect、r_pre_min_Ohm）
```

## 局限

- 只收录器件 018S 的这次测试。更早的器件（001、052s_R2C2、dev1130，2026-11-26 … 12-01）和实验室测试框架不在本仓库。
- 与参考分布的符合性没有在器件上测；噪声表征没有发现 RTN，原计划的 Stage 2（map）没有做；Stage 6（分时复用 Ising）推迟；Stage 15、16 没有在器件上运行。
- 12-08 之后的阻变数据都来自一个物理单元 R4C5，只用了直流恒压驻留（最短 2 s），没有用 PMU 脉冲，结论只针对这种条件。每个标签的样本小，例如 Stage 13 每个偏压只有 4 次写入。
- 模拟器演练的日志没有收录。Stage 3、4、4c、5 没有单独的阶段分析输出（结果在规格表和 kit 归档里），`results/figures/` 里没有 Stage 3 的图。

## 下一步

详见 [docs/roadmap.md](docs/roadmap.md) 和 [Stage 15 规格表](docs/stages/smtj_r4c5_stage15_spec_table.md) 第 5 节。

- **重新打开闸门，再确认接触。** 实验室副本 `device_018S_R4C5_pbit.m` 的 `compliance_confirmed` / `limits_confirmed` 已于 2026-12-09 17:10 按用户要求关闭；恢复测试须经用户同意后重新打开（改完跑 checkcode 和 test_dry_run）。工作台被别人用过，打开后先用 [`pbit_r4c5_ro.m`](code/runners/pbit_r4c5_ro.m) 在 R4C5 上只读一次（−10 mV，真实模式同样要求闸门打开）。如果读数明显偏离 35 Ω 附近，先停下来。
- **Stage 15 实测（RESET 校验能否重新打开窗口）。** 运行时用 `c15Mode='real'` 和 7 步阶梯覆盖（−1.30 … −1.60 V），先校准再跑 15a，kit 估计约 2112 s。第二个标签按 15a 的结果选：
  - 窗口重新打开 → 15a2；
  - 部分有效或无效 → 15b，每步 10 s；
  - 过 RESET 为主 → 15b，阶梯顶端 −1.50 V；
  - −1.60 V 步最大电流 ≥ 100 mA → 15b 顶端 −1.55 V；
  - 安全停止或校准超出范围 → 先停下来查原因。
- **Stage 16（只有窗口重新打开才做）。** 每个 episode 先做 RESET 校验，再用 V50 附近的固定 V_t 写入。测 P(s > 0.5) 的重复性和漂移，对应原始任务第 2 点。
- **有了可重复的曲线之后：**
  - 安装 [`code/kit_next/`](code/kit_next/)（`gibbs` 的 `detect` / `r_pre_min_Ohm`），顺序是备份 → checkcode → test_dry_run → 两个 selftest → 模拟 → 规格表 → 实测，然后做分时复用的 Gibbs Ising（原始任务第 3 点）。
  - 多值读写走闭环路线：RESET 校验 + 写-校验。判据是可分电平数和 30 s 回弹。
- **收尾。** 恢复测试时打开的闸门，测试全部结束后要再关上（`max_abs_voltage` 仍为 2.0 V）。仓库里的 [`device_018S_R4C5_pbit.m`](code/config/device_018S_R4C5_pbit.m) 是 17:10 关闭后的版本，测试时的设置见各次运行的 `config_snapshot.txt`。

数据覆盖器件 018S 在 2026-12-06 21:09 至 2026-12-09 14:09 之间的全部 78 次运行，文档整理于 2026-12-09。
