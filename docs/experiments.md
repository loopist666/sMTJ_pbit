# 实验方法

本文说明 2026-12-06 至 2026-12-09 在样品 018S（单元 R4C4、R4C5）上的测试是怎么做的，包括仪器与连接、安全限值、测试代码、读取与校准、分析中用到的量、模拟器演练和数据格式，以及日志、原始数据、归档三者之间怎么对应。

结果见 [findings.md](findings.md)；逐条实验记录见 [campaign_notes.md](campaign_notes.md)；各阶段的计划、判据和结果见 [stages/](stages/)；后续计划见 [roadmap.md](roadmap.md)。

> [!NOTE]
> 实验室框架不在本仓库中。`setup_paths`、`default_config`、`check_contact`、`set_voltage`、`begin_measurement`、`file_dataset`、`test_read_only` 等函数都由框架提供。器件文件先调用 `cfg = default_config();`，再设置本单元的字段。

## 1. 仪器与连接

| 项目 | 内容 | 出处 |
|---|---|---|
| 仪器 | Keithley 4200A-SCS；`*IDN?` 返回 `KEITHLEY INSTRUMENTS,KI4200A,1492026,V1.12` | `config_snapshot.txt`、`instrument_log.txt` |
| 通信 | KXCI，TCP 端口 5230（`cfg.instrument.transport = 'tcpclient'`） | `config_snapshot.txt` |
| 接线 | SMU1 接探针 A，GNDU 接探针 B（`cfg.instrument.return_path = 'gndu'`） | 4 个器件文件 |
| 激励 | 只用 SMU 直流恒压，不用 PMU（`cfg.pmu.enabled = false`）。规格表的原话是“不用；只有直流恒压驻留，最短 2 s”；`run_summary.txt` 中记为 `pulses applied : 0` | 器件文件；Stage 12–15 规格表 §1 |
| 采样 | 约 78 ms 一个读数 | `device_018S_R4C5_pbit.m` 的注释 |
| 软件 | MATLAB `26.2.0.3433840 (R2026b) Update 1` | `metadata.json` |

上机前提（[campaign_notes.md](campaign_notes.md) 2026-12-06 一节）：
- 已落针，KXCI 在跑，Clarius 已关，没有别的 MATLAB 连着仪器。
- KXCI 对未知命令也回 `ACK`，错误 −992 只显示在 4200A 的 KXCI 窗口里。用户 2026-12-06 21:04 决定只用 SMU，并按总表 §2 接受 4 条缓解措施：(1) 合规值和每条 `DV` 一起发，命令被拒绝时，电平和合规都保持上一条的值（≤ 105 mA）；(2) 每次设置后都有读数，|V| ≥ 0.05 V 时，开路 / 短路 / 反向规则能发现“偏压没加上”；(3) 0 V 休息时 |I| > 1 mA 连续 3 次就停（说明回零命令没有生效）；(4) 第一次用到 105 mA 是 `conform_small` 的 +1.5 V 预处理，`DV` 被拒绝时输出停在 0 V，由开路规则停，器件上没有偏压。
- 仪器锁：每次运行先占用框架的锁文件 `instrument_lock.json`（`instrument_log.txt` 中记为 `Instrument lock claimed`），结束后释放；过期的锁不被接受（`cfg.instrument.lock_allow_stale = false`）。运行脚本每次调用 kit 前都先确认锁文件不存在，例如 [`pbit_r4c5_small.m`](../code/runners/pbit_r4c5_small.m) 中的 `assert(exist(lockFile,'file') ~= 2, ...)`；规格表中写为“每次调用 kit 前检查仪器锁”。

### 单元与器件文件

- **R4C4**：2026-12-06 做了只读检查、开路检查和 HR 检查。两个 R4C4 器件文件的注释写明，这个单元当天（S2/S3）读到约 0.14–0.29 MΩ，而不是 19–38 Ω；用户决定把这个状态当作新器件，另建了 `device_018S_R4C4_hr.m` 和 [HR 规格表](stages/smtj_hr_spec_table.md)。
- **R4C5**：R4C4 左侧的另一个物理单元（用户 2026-12-08 17:08 的原话：“这里是左侧另一个物理单元”），也不是 msee_1029 数据的来源单元（见 [smtj_spec_table.md](stages/smtj_spec_table.md) 开头的说明）。2026-12-08 起的所有运行都在 R4C5 上。
- `2026-12-08_170719_device_018S_R4C4_hr_smtj_hr_check` 实际测的是 R4C5，文件夹名中的 `018S_R4C4_hr` 标错了。`data/raw` 没有改名，以 [campaign_notes.md](campaign_notes.md) “2026-12-08 17:07–17:14” 一节为准。[`catalog.csv`](../data/catalog.csv) 中这一行的 `cell` 仍写为 `R4C4`。

| 器件文件 | `device_id` | 用于 |
|---|---|---|
| [`device_018S_R4C4_smtj.m`](../code/config/device_018S_R4C4_smtj.m) | `018S_R4C4_smtj` | 2026-12-06 R4C4 只读检查（21:09）和开路检查（21:15） |
| [`device_018S_R4C4_hr.m`](../code/config/device_018S_R4C4_hr.m) | `018S_R4C4_hr` | HR 检查：2026-12-06 23:36（R4C4）；2026-12-08 17:07（实际测的是 R4C5） |
| [`device_018S_R4C5_smtj.m`](../code/config/device_018S_R4C5_smtj.m) | `018S_R4C5_smtj` | 2026-12-08 17:14 只读检查、17:15 `stage_check`、17:23 只读复查 |
| [`device_018S_R4C5_pbit.m`](../code/config/device_018S_R4C5_pbit.m) | `018S_R4C5_pbit` | 2026-12-08 18:36 起的全部 p-bit 运行，以及 22:09 的只读检查 |

## 2. 安全限值与停止规则

用户 2026-12-06 的要求（[campaign_notes.md](campaign_notes.md) 2026-12-06 一节）：“105 mA / 5 V 只是上限：从 1 mA、小偏压起”；“总表批一次后按阶段自主跑：小运行 → 看数据 → 完整运行 → 汇报；表外的事停下来问”。

### 2.1 器件文件中的限值

| 器件文件 | `max_abs_voltage` | `max_abs_current` | `min_resistance` | `max_compliance_hits` | 接触检查：电压；电流窗口 | `cfg.read`：电压；限流 |
|---|---|---|---|---|---|---|
| `R4C4_smtj` | 5.0 V | 0.135 A | 8 Ω | 5 | −0.01 V；1e-6–0.95e-3 A | −0.01 V；1e-3 A |
| `R4C4_hr` | 5.0 V | 1e-4 A | 1e4 Ω | 5 | −0.05 V；1e-8–2.5e-6 A | −0.05 V；1e-5 A |
| `R4C5_smtj` | 5.0 V | 0.135 A | 8 Ω | 5 | −0.01 V；1e-6–0.95e-3 A | −0.01 V；1e-3 A |
| `R4C5_pbit` | 2.0 V | 0.135 A | 8 Ω | 50 | −0.01 V；1e-8–1.25e-3 A | −0.01 V；1e-3 A（占位值） |

- `max_abs_current` 是 kit 的紧急中止值，限流 105 mA ≤ 0.8 × 135 mA。`R4C4_hr` 设为 1e-4 A，因为 HR 计划的限流 ≤ 50 µA。
- smtj 器件文件的 5.0 V 是用户上限，运行脚本按各计划再往下调。`R4C5_pbit` 的 2.0 V 是硬上限，来自用户 2026-12-08 18:31 的许可。`run_pbit_plan` 把直流 / 读取限流设为传给它的值（R4C5 为 105 mA），并把 `max_abs_voltage` 降到计划上限。例如 `140426` 运行的 `run_summary.txt` 中是 `dc_compliance_A : 0.105`、`max_abs_voltage_V : 1.8`。
- `R4C5_pbit` 另设 `max_test_duration` 为 3600 s（每次运行）。`max_compliance_hits` 50 次约合 4 s 的连续限流。限流命中要求 R ≤ |V| / 105 mA，即 0.3 V 时 2.9 Ω、2 V 时 19 Ω。高于 0.84 V 时，短路规则（8 Ω）在限流状态下不会触发，所以由连续 50 次限流来结束运行。
- 器件文件默认走模拟器（`cfg.mode.simulate_instrument = true`、`dry_run = true`、`require_user_confirmation = true`），只有运行脚本以 `'real'` 调用时才会连接仪器。

### 2.2 确认闸门

- 每个器件文件有两个闸门：`cfg.safety.compliance_confirmed` 和 `cfg.safety.limits_confirmed`。在真实模式下，只要两个不都是 `true`，`run_pbit_plan` 就在连接仪器之前报错 `run_pbit_plan:GatesClosed`；只有模拟器分支会把它们置为 `true`。这是 2026-12-08 的修复，拒绝测试 4/4 通过（见 [campaign_notes.md](campaign_notes.md) “2026-12-08 17:31–18:27” 一节）。闸门关闭时，`run_smtj` 同样拒绝真实运行。
- 闸门只在对应的规格表批准之后才打开：

| 器件文件 | 闸门记录 |
|---|---|
| `R4C4_smtj` | 2026-12-06 20:56 用户批准总表，20:57 打开；21:34 关闭 |
| `R4C4_hr` | 2026-12-06 21:34 HR 规格表获批；23:36 打开，23:38 关闭（H0 接触检查判为开路）；2026-12-08 17:06 重新打开，17:10 关闭（接触检查在 −50 mV 下顶到 10 µA 限流，即 R ≤ 5 kΩ） |
| `R4C5_smtj` | 2026-12-08 17:11 新建；17:13 打开，17:18 关闭；17:22 为一次只读复查重新打开，17:24 关闭 |
| `R4C5_pbit` | 2026-12-08 18:35 打开（R4C5 p-bit 规格表在对话中获批），Stage 1–14 期间一直开着；2026-12-09 17:10 按用户要求关闭（工作台由他人使用，Stage 15 推迟）。仓库里是关闭后的版本，测试时的设置见各次运行的 `config_snapshot.txt`；恢复测试的顺序见 [roadmap.md](roadmap.md) §0 |

- `run_pbit_plan` 加偏压之前还会检查（[kit README](../code/kit/pbit/README.md) “Safety” 一节）：`plan.ceiling_V` ≤ 器件文件的 `max_abs_voltage`，相位里写明的每个偏压 ≤ `plan.ceiling_V`；`compliance_A` ≤ 0.8 × `max_abs_current`；`budget_s`（默认 0.9 × `max_test_duration`）到时正常结束运行，估计时长超过它的计划直接被拒绝。

### 2.3 R4C5 的限值是怎么定下来的

以下均为 2026-12-08，详见 [campaign_notes.md](campaign_notes.md) 当天各节：
- 17:12 用户决定把 12-06 的低阻总表原样用于 R4C5：先做只读检查（−10 mV / 1 mA），再跑 `stage_check`（≤ 1.05 V）。
- 结果：17:14 只读检查得 263.7 Ω；17:15 `stage_check` 在 +1 V 下连续 3 次顶到 15.92 mA 限流，安全停止，身份门没有通过；17:23 只读复查得 61.62 Ω。17:24 低阻总表停用，原话是：“本表的 ±1 V / ±1.5 V 台阶和‘连续 3 次限流才停’的规则不得再用于约 260 Ω 的单元”（[smtj_spec_table.md](stages/smtj_spec_table.md)）。
- 17:30 用户决定继续用 R4C5。关于停止规则，原话是：“不要直接写突变急停，器件存在跳变情况，限流写105mA，达到限流也不用急停等待器件变化”。
- 18:31 用户批准 R4C5 p-bit 规格表：“不停，这里为什么限压0.3v，电压可以加到2v，继续”。18:35 打开闸门，18:36–18:38 先跑 small（|V| ≤ 0.1 V）；18:41 把 `max_abs_voltage` 从 0.3 V 提到 2.0 V。
- 19:03 用户回复“继续”：批准 survey（≤ 0.30 V）和 survey_hi（≤ 2.00 V），限流 105 mA；map 和其他步骤需要另行批准。
- 23:25 用户指示：“继续，先设定更宽松的判定条件，主要探索器件性质，以后写好 table 就直接跑”。此后的规格表（如 [Stage 5](stages/smtj_r4c5_stage5_spec_table.md)、[Stage 13](stages/smtj_r4c5_stage13_spec_table.md)）都写明：“判据宽松，以探索器件性质为主。本表写好、模拟器演练通过后直接跑，只在 kit 安全停止、校准超出范围或真正异常时停下来问您。”

### 2.4 HR 规格表（R4C4 高阻态）

依据 [smtj_hr_spec_table.md](stages/smtj_hr_spec_table.md) §1 和 §3：
- 限值：用户的 |V| ≤ 5 V、I ≤ 105 mA 只作为上限；限流按段设置，10–50 µA；测得 |I| > 100 µA 即紧急中止；接触检查用 −0.05 V、限流 10 µA，通过窗口 10 nA–2.5 µA（R 在 20 kΩ–5 MΩ）；`min_resistance` 为 10 kΩ。
- 停止规则共 8 条，每个读数都检查，任何一条触发就回 0 V 并结束该计划，例如 |R| < 20 kΩ 连续 3 次、|R| > 5 MΩ 持续 5 s、限流连续 3 次、0 V 静息时 |I| > 0.2 µA 连续 3 次；全文见该表 §3。
- H0 身份门：R(−0.1 V) 在 50 kΩ–2 MΩ 之间；R(±1 V) 在 50 kΩ–1 MΩ 之间；R(−1 V) 在 S3 的 143 kΩ ±50 % 以内。
- 两次 HR 检查都停在接触检查（归档条目均为 `01_SMTJ-hr-check_0.0V`）。

### 2.5 Stage 7–15 的停止规则

依据 [Stage 14 规格表](stages/smtj_r4c5_stage14_spec_table.md) §2，原文写“安全停止与 Stage 7–13 相同”；[Stage 15](stages/smtj_r4c5_stage15_spec_table.md) 写“与 Stage 7–14 相同”。

| 情况 | 判据 |
|---|---|
| 短路 | 驻留中 R < 8 Ω 连续 3 点；或接触检查 \|I\| > 1.25 mA |
| 开路 | R > 1 MΩ 持续 5 s；或接触检查 \|I\| < 10 nA |
| 持续限流 | 连续 50 次限流（约 4 s） |
| 过流 | \|I\| > 135 mA，kit 急停 |
| 其他 | 仪器状态不是 ok；到达时间上限 |

**不停**的情况：任何电阻跳变（包括跳到 8–20 Ω）、偶发限流、漂移、状态突变、episode 之间的趋势。kit 本身也没有“读数变 10 倍就停”的规则，因为开关和电平变化正是要测的量（kit README “Safety” 一节）。

| 情况 | 处理 |
|---|---|
| 校准：R_cal 不在 25.5–109.5 Ω 内，或校准时安全停止 / 出错 | 结束整个序列，停下来问 |
| 运行中安全停止或出错 | 结束整个序列，停下来问 |
| prepare 结果为 overshoot / not_ready | 不算停止：记录下来，从下一个单元开新的 kit 运行 |
| kit 运行次数达到 30 次，或这个标签剩余时间不到 180 s（Stage 14） | 结束这个标签，接着跑下一个 |

这些规则对应 [`pbit_r4c5_plans.m`](../code/kit/pbit/pbit_r4c5_plans.m) 的公共字段：`stop_after_hits` 50、`short_ohm` 8、`short_points` 3、`open_ohm` 1e6、`open_s` 5，以及 `budget_s` = 1.5 × 估计时长 + 120 s（部分计划另取 min(…, 3200 s)）。kit README “Safety” 一节列的是通用默认值（`stop_after_hits` 5、`short_ohm` 20 Ω、kit 急停 30 mA），R4C5 的计划和器件文件另有设置，以上面为准。

## 3. 测试代码

| 文件夹 | 内容 |
|---|---|
| [`code/config/`](../code/config/) | 4 个器件文件（§1） |
| [`code/kit/smtj/`](../code/kit/smtj/) | smtj kit：入口 `run_smtj`，以及 `run_smtj_test`、`smtj_plans`、`smtj_plan_check`、`smtj_plan_text`、`smtj_seg`、`SmtjSimDevice`、`smtj_selftest`；HR 部分为 `run_smtj_hr`、`smtj_hr_plans`、`smtj_hr_sim_defaults`、`smtj_hr_selftest` |
| [`code/kit/pbit/`](../code/kit/pbit/) | pbit kit：入口 `run_pbit_plan`，以及 `run_pbit_test`、`PbitSimDevice`、`pbit_selftest`、`pbit_gibbs_selftest`、R4C5 计划 `pbit_r4c5_plans` 和 [README](../code/kit/pbit/README.md)。`run_pbit_cc`、`run_pbit_cc_test`、`pbit_cc_selftest`（恒流测试）、`run_pbit_ptrack_test`、`pbit_ptrack_update`、`PbitPowerSimDevice` 这次没有用到：`catalog.csv` 里的 p-bit 运行全是 `pbit_test` |
| [`code/kit_next/`](../code/kit_next/) | 已修改但尚未装进 kit 的版本（gibbs 相的 `detect`、`r_pre_min_Ohm`），见 [roadmap.md](roadmap.md) §3 |
| [`code/runners/`](../code/runners/) | 运行脚本（见下表） |
| [`code/analysis_kit/`](../code/analysis_kit/) | 报告函数。`pbit/`：`pbit_report`、`pbit_write_report`、`pbit_noise_survey`、`pbit_levels`、`pbit_sigmoid_fit`、`pbit_gibbs_report`；`smtj/`：`smtj_analyze`、`smtj_hr_analyze`、`smtj_reference`、`smtj_logit_fit`、`smtj_ising_exact`、`smtj_trace_metrics` |
| [`code/analysis/`](../code/analysis/) | 各阶段的分析 `s7`–`s15`（含 `s12d`、`s12w`），以及 `plans_check.m`、`pv_rpre.m`、`stage5_dynamics.m` |

| 运行脚本 | 用途 |
|---|---|
| `smtj_conn` | 2026-12-06 KXCI 连接测试（只用 0 V） |
| `smtj_ro`、`smtj_ro_r4c5`、`pbit_r4c5_ro` | 只读检查（接触检查 + 10 次 −0.01 V 读取） |
| `smtj_opencheck`（`_real`、`_sim`、`_plot`） | R4C4 开路确认，固定限流 1 mA |
| `pbit_r4c5_small`、`pbit_r4c5_survey` | small、survey / survey_hi |
| `pbit_r4c5_stage3`、`pbit_r4c5_finepv`（4a）、`pbit_r4c5_stage4`（4b）、`pbit_r4c5_stage4c`、`pbit_r4c5_stage5`、`pbit_r4c5_stage7` … `pbit_r4c5_stage11`、`pbit_r4c5_stage12d`、`pbit_r4c5_stage13`、`pbit_r4c5_stage14`、`pbit_r4c5_stage15` | 各阶段 |
| `pbit_r4c5_stage12`、`pbit_r4c5_stage12w` | Stage 12 的另外两个方案：分时 Ising（gibbs 相 drop 模式，需要 `kit_next`）和多电平写-校验。都没有实测，Stage 12 实测用的是 `pbit_r4c5_stage12d` |
| `c11cfg_v2` | Stage 10 之后的 Stage 11 设置（测试网格上移，标准 SET 改为 +1.30 V） |
| `c12dcfg_sim`、`c12wcfg_sim`、`c13cfg_sim`、`c14cfg_sim`、`c15cfg_sim` | 模拟器演练设置（`PbitSimDevice` 替身） |

### 3.1 smtj kit

smtj kit 这次只实际跑了三次：两次 `hr_check`（2026-12-06 R4C4；2026-12-08，实际测的是 R4C5）和一次 `stage_check`（2026-12-08 R4C5），三次都是 STOP。按 [`run_smtj_test.m`](../code/kit/smtj/run_smtj_test.m) 的说明：
- 计划由段组成，段的类型有 check / hold / pcurve / gibbs。每一段的流程是：设限流 → 从 0 V 起升压，每步不超过 `plan.ramp_step_V`，每步读一次 → 执行本段 → 直接回 0 V → 0 V 休息，每 0.5 s 采样一次。
- check 段：先做 kit 的接触检查，再走一个阶梯。每步的限流为 `comp_factor` × |V| / R(上一步)，不低于 `comp_start_A`，不高于 `max_comp_A`。只要有一次限流，或 R < `short_ohm`，或 R > `open_ohm`，就停止。
- 停止规则：kit 中止；状态异常、限流、0 V 时 |I| 过大各自连续若干次（`bad_n`、`hit_n`、`zero_A` / `zero_n`）；|V| ≥ `r_min_V` 时的短路 / 负电阻 / 开路判据；可选的驻留中读数下降规则（`drop_rel`、`drop_n`）；超过 `budget_s`。触发后回 0 V，运行状态记为 `aborted`。

### 3.2 pbit kit（2026-12-08 18:36 起）

调用方式是 `run_pbit_plan(@device, 'sim' | 'real', plan, compliance_A)`：先检查计划（§2.2），再运行 [`run_pbit_test`](../code/kit/pbit/run_pbit_test.m)，然后归档一个数据集文件夹并写报告。`'sim'` 模式用 `PbitSimDevice`，数据写进临时文件夹（屏幕上打印 `PBIT sim data in ...`）。计划是一串相位（phase），第一个没有达到目标的相位结束整个运行；它的结果本身就是数据，不算失败。

| 相位 | 做什么 | 目标结果 | 其他结果 |
|---|---|---|---|
| `check` | 接触检查（电压取 `cfg.safety.contact_check.voltage`，R4C5 为 −0.01 V），然后在 `cfg.read.voltage` 读一次 | `ok` | 开路 / 短路时停止 |
| `hold` | 在 `V_V` 做一次长驻留 | `done` | `no_center`、`bad_bias` |
| `prepare` | 按顺序在 `biases_V` 各驻留一次，每次之后回 0 V 读一次；读数进入 [`r_lo_Ohm`, `r_hi_Ohm`] 就结束 | `ready` | `overshoot`、`not_ready` |
| `find` | 步进偏压，找开关点 | `found` | `jumped`、`not_found` |
| `map` | 多轮驻留，拟合 P(V)，以 V50 为中心重新定位 | `done` | `no_center`、`lost`、`drift` |
| `track` | 跟随 V50 | `done` | `lost`、`no_center`、`bad_bias` |
| `gibbs` | 在一个单元上分时对小型 Ising 问题做 Gibbs 采样；一次自旋更新就是一次写尝试 | `done` | |

Stage 7–15 只用 `check`、`hold`、`prepare`，`gibbs` 只在 Stage 4b 用过。prepare 的细节：驻留中每 1 s 检查一次最近 10 个偏压下采样的 R 中位数，越过 `hold_stop_ohm` 就提前结束这次驻留；往下拉 R 时，第一次限流后也立即结束。如果预读已经在带内，就不加偏压，直接记为 ready（“already in band”）。

| 阶段 | 作用 | 阶梯 | 目标带 | 提前结束一步的条件 |
|---|---|---|---|---|
| 12 | D 写 | +1.30、1.35、1.40、1.45、1.50 V，每步 2 s | [20, 50] Ω | 偏压下 R 中位数 ≤ 16 Ω，或第一次限流 |
| 13 | D 写 | 同 Stage 12 | [20, 36] Ω | 同 Stage 12 |
| 14 | 深 D 写 | +1.30 … +1.80 V，步长 0.05 V（11 步），每步 2 s | [20, 32.5] Ω | 同 Stage 12 |
| 15（只在模拟器上跑过） | RESET 校验 | −1.30 … −1.60 V，步长 0.05 V（7 步），每步 3 s（先等 0.5 s） | [42, 5000] Ω | 偏压下 R 中位数 ≥ 30 Ω；限流不结束这一步 |

Stage 12–14 中，读数低于目标带记为 overshoot，阶梯用完仍高于目标带记为 not_ready。Stage 15 方向相反：阶梯用完仍低于 42 Ω 记为 not_ready，高于 5000 Ω 记为 overshoot。

运行脚本的共同做法（Stage 5–15）：
- 一个脚本依次跑“校准 → 标签 → 校准 → 标签”：Stage 5 的标签是 5a / 5b / 5a2，Stage 7 是 7d / 7c / 7b / 7a，Stage 8–14 每阶段两个（如 8a / 8a2），Stage 15 只有 15a。
- 所有计划在加任何偏压之前就组装好并检查完；每次调用 kit 前检查仪器锁；每个标签跑完自动调用分析，分析出错不影响运行。
- prepare 结果为 overshoot / not_ready 时，kit 结束这次运行，脚本从下一个单元开新的子运行。Stage 12–14 的标签带 `_<k>` 后缀，如 `RESULT 13a2_12`。

## 4. 读取与校准

- 读取在 −0.01 V 进行，限流 0.105 A（`run_summary.txt` 中为 `read_voltage_V : -0.0100`、`read_averages : 3`、`dc_compliance_A : 0.105`）。smtj 器件文件下的只读检查用 −10 mV / 1 mA。
- 规格表里的“检查”指 kit 的 `check` 相位（接触检查 + 一次读取），“读驻留 −10 mV N s”指在 −0.01 V 做 N s 的 `hold`。
- 校准从 [Stage 5](stages/smtj_r4c5_stage5_spec_table.md) 开始采用：每个标签之前单独调用一次 `run_pbit_plan`，流程为：检查 → 4 × [+1.20 V 驻留 3 s → 检查]。R_cal 取后 3 次读数的中位数。
- Stage 5 用 k = R_cal / 36.5 Ω 缩放目标带（36.5 Ω 是早期 +1.2 V SET 的电平）；R_cal 的允许范围为约 25.5–91.2 Ω（0.70–2.50 × 36.5 Ω）。[Stage 7](stages/smtj_r4c5_stage7_spec_table.md) 把范围放宽到 25.5–109.5 Ω（0.70–3.00 × 36.5 Ω），之后各阶段沿用（§2.5）。
- 从 [Stage 8](stages/smtj_r4c5_stage8_spec_table.md) 起，计划不再用这个带，R_cal 只用来确认器件状态，并记录慢变量的历史。
- `catalog.csv` 中有 21 行 `CAL` 标签（Stage 5 有 3 行，Stage 7 有 4 行，Stage 8–14 各 2 行）。每次校准都有自己的原始数据文件夹和归档条目（`NN_PBIT_1.2V`），紧接在对应的 `RESULT <标签>` 之前。

日志中的校准结果行，例如 [`logs/stage7_real_1.log`](../logs/stage7_real_1.log)：

```text
CAL 7d: read before 92.78 Ohm; reads after the +1.20 V holds [73.75 72.04 70.98 69.66] Ohm; R at bias (end of hold) [32.57 32.24 32.02 31.82] Ohm; R_cal 70.98 Ohm (scale 1.945)
```

## 5. 分析中的定义

| 量 | 定义 | 出处 |
|---|---|---|
| R_cal、k | 校准中后 3 次读数的中位数；k = R_cal / 36.5 Ω | [Stage 5](stages/smtj_r4c5_stage5_spec_table.md) |
| V_rd、V_rdc | 斜坡中第一个使读数 ≤ 0.65 × R0 的电压；斜坡到 +1.30 V 仍没有达到时记为 +1.35 V（截尾）；V_rdc 取 V_rd 或截尾值 | [Stage 10](stages/smtj_r4c5_stage10_spec_table.md) |
| 突跳 | ≤ 2 个采样点内下降 > 5 %，且超过 8 倍稳健 SD，前 2 点不算（Stage 7–11 都一样） | [Stage 10](stages/smtj_r4c5_stage10_spec_table.md)、[Stage 11](stages/smtj_r4c5_stage11_spec_table.md) |
| R_std | 标准 SET 后的读数，用来跟踪慢变量；> 60 Ω 记为高支路。标准 SET 在该表 §1 中是 +1.20 V 2 s，开跑前（同表 §7a）改为 +1.30 V 2 s | [Stage 11](stages/smtj_r4c5_stage11_spec_table.md) |
| R0 | 快速 RESET 3 × [−1.30 V 2 s → 检查] 之后，读驻留 −10 mV 10 s → 检查得到的读数（测试前的 HRS）；Stage 15 为 RESET 校验后读驻留 20 s → 检查 | [Stage 11](stages/smtj_r4c5_stage11_spec_table.md)、[Stage 13](stages/smtj_r4c5_stage13_spec_table.md)、[Stage 15](stages/smtj_r4c5_stage15_spec_table.md) |
| r1 | 测试 SET（+V_t 2 s）之后紧接着检查的读数 | [Stage 11](stages/smtj_r4c5_stage11_spec_table.md)、[Stage 13](stages/smtj_r4c5_stage13_spec_table.md) |
| R_fin | 测试 SET 后先读驻留、再检查得到的读数：Stage 11、12 驻留 5 s，Stage 13–15 驻留 30 s | [Stage 12](stages/smtj_r4c5_stage12_spec_table.md)、[Stage 13](stages/smtj_r4c5_stage13_spec_table.md) |
| q、qf | q = r1 / R0，q ≤ 0.75 记为开关；qf = R_fin / R0 | [Stage 11](stages/smtj_r4c5_stage11_spec_table.md) |
| R0_D、V_D、R_v、R_D | D 写的流程：3 × [−1.30 V 2 s → 检查] → 读驻留 10 s → 检查（得 R0_D）→ prepare SET 阶梯 → 读驻留 10 s → 检查（得 R_D）。V_D 是写成时的偏压，R_v 是阶梯最后一次读数 | [Stage 12](stages/smtj_r4c5_stage12_spec_table.md) |
| D_ok | prepare 结果为 overshoot / not_ready 时记 D_ok = 0；写循环照跑，参照改用 R_v | [Stage 13](stages/smtj_r4c5_stage13_spec_table.md)、[Stage 14](stages/smtj_r4c5_stage14_spec_table.md) |
| R_ref | s 的参照电阻：Stage 11、12 用 R_std；Stage 13、14 用本 episode 的 R_D（D_ok = 0 时用 R_v）；Stage 15 固定为 35 Ω | [Stage 12](stages/smtj_r4c5_stage12_spec_table.md)、[Stage 13](stages/smtj_r4c5_stage13_spec_table.md)、[Stage 15](stages/smtj_r4c5_stage15_spec_table.md) |
| s、窗口 | s = (R0 − r1) / (R0 − R_ref)。s = 0 表示测试偏压没有改变电阻，s = 1 表示写到了参照电阻。窗口 = R0 − R_ref（Stage 13 TREND） | [Stage 11](stages/smtj_r4c5_stage11_spec_table.md) §9.4、[Stage 13](stages/smtj_r4c5_stage13_spec_table.md) |
| V_t | 测试 SET 的偏压：Stage 12 为 1.05、1.15、1.25 V；Stage 13、15 为 0.90、1.00、1.10、1.20、1.30 V；Stage 14 为 0.90、1.00、1.05、1.10、1.20 V。测试顺序用由运行标签生成的种子打乱 | Stage 12–15 |
| P(V)、V50、w | 用最大似然拟合 logistic 曲线 P(V) = 1 / (1 + exp(−(V − V50) / w))（w ≥ 2 mV），按循环做 200 次 bootstrap 给出 95 % 区间 | [Stage 11](stages/smtj_r4c5_stage11_spec_table.md)（FIT） |
| V_h | 对 s = 1 / (1 + exp(−(V_t − V_h) / w)) 做有界拟合（w 0.005–0.5 V，V_h 0.5–2.0 V）；状态模型 V_h = a + b · ln(R_std / 几何均值)，Stage 13 中用 R_ref 代替 R_std | [Stage 12](stages/smtj_r4c5_stage12_spec_table.md)（SCURVE）、[Stage 13](stages/smtj_r4c5_stage13_spec_table.md)（SFIT） |
| P(s > 0.5) | 每个偏压下 s > 0.5 的比例及其 Wilson 区间；再用最大似然拟合 logistic，给出 V50、宽度和对常数模型的 LR p，并统计 0.1 ≤ P ≤ 0.9 的偏压个数 | [Stage 13](stages/smtj_r4c5_stage13_spec_table.md)（LEVEL、PBIT） |
| ready 比例 | D 写中 ready 的比例和 Wilson 95 % 区间。“D 写有效”指开始的 D 写 ≥ 2 次，其中 ready ≥ 60 % | [Stage 12](stages/smtj_r4c5_stage12_spec_table.md)、[Stage 13](stages/smtj_r4c5_stage13_spec_table.md)（DWRITE） |
| d′、可分电平数 | 相邻偏压之间 r1、R_fin、s 的 d′。可分电平数从最低偏压起贪心计数：与上一个保留电平的 d′ ≥ 2 就保留，只用 n ≥ 2 的电平；Stage 14 改为与每个已保留电平的 d′ 都 ≥ 2 才保留 | [Stage 13](stages/smtj_r4c5_stage13_spec_table.md)、[Stage 14](stages/smtj_r4c5_stage14_spec_table.md)（SEP） |
| V_R、R_ok | V_R 是 RESET 校验把状态拉回高阻所需的偏压；R 单元结果为 not_ready / overshoot 时记 R_ok = 0，测试写照常进行 | [Stage 15](stages/smtj_r4c5_stage15_spec_table.md) |
| P(V_R ≤ \|V\|)、V50_R、w_R | RESET 一侧的 p-bit 曲线。只用走过阶梯的 R 单元：overshoot 记为在该步 RESET，not_ready 记为超过阶梯顶端。V50 由曲线穿过 0.5 处插值得到，另做区间删失 logistic 拟合得到 V50_R、w_R。这是阶梯的累积效果，不是单个脉冲的概率 | [Stage 15](stages/smtj_r4c5_stage15_spec_table.md)（RCDF） |

## 6. 模拟器演练

- 规则：“批准之前不加新偏压，只在模拟器里写代码和演练”（2026-12-06）；新的 R4C5 规格表要“先在模拟器演练，交用户批准后才做任何真实测试”（2026-12-08 17:21）；kit README 的要求是 “simulate first, and do a small run before a long one”；2026-12-08 23:25 之后，规格表写好、模拟器演练通过后直接跑（§2.3）。
- 模拟器：smtj kit 用 `SmtjSimDevice`；pbit kit 用 `PbitSimDevice`，这是两态电报模型，包括 sigmoid P(V)、游走的 V50、电平跳变和负偏压 SET，可以注入开路 / 短路 / 限流故障，只在 `'sim'` 模式下使用。
- 规格表中的演练一节（多数为 §6，Stage 3 为 §7，R4C5 p-bit 表为 §8）标题都注明“不是器件数据”。替身有局限，演练只检查流程：`PbitSimDevice` 是两态模型，+1.2 V 驻留会把 R 拉向 R_min 30 Ω，所以模拟出来的 R_cal 和带内比例不能代表器件（[Stage 5](stages/smtj_r4c5_stage5_spec_table.md) §6）；`c12wcfg_sim`、`c15cfg_sim` 等设置把替身设为两个电平，R_high = 1.6 × R_low。
- 停止路径演练举例，**模拟（不是器件数据）**：Stage 5 的 `sim_5` 中，替身 R_low 设为 300 Ω 时 R_cal 为 166.1 Ω，超出范围，脚本停在 `STOP calibration 5a`；R_low 设为 2e6 Ω 时，接触检查判为开路，kit 中止并停止。
- 模拟输出留在会话的 scratch 里（例如 2026-12-06 的 `sim_campaign/`），不在本仓库中。`results/stage_outputs/` 下只有 `real_*` 文件夹。
- **Stage 15 只做了模拟器演练。** 规格表原文：“只做了模拟器演练，没有实测。2026-12-09 14:50 起工作台由他人使用，实测推迟……本表中的结果全部来自模拟器，不是器件数据”。`catalog.csv` 中没有 Stage 15 的行。

## 7. 数据格式

### 7.1 原始数据（[`data/raw/`](../data/raw/)）

原始数据共 78 个文件夹，每次运行一个，命名格式是 `<日期>_<HHMMSS>_device_<device_id>_<test>`，例如 `2026-12-09_140426_device_018S_R4C5_pbit_pbit_test`。`data/raw` 是主副本，运行之后不再改动。

| 运行类型 | 文件 |
|---|---|
| pbit（70 个） | `config_snapshot.txt`、`instrument_log.txt`、`measurement_data.csv`、`metadata.json`、`pbit_decisions.csv`、`pbit_holds.csv`、`pbit_run.png`、`run_summary.txt`；Stage 4b（`2026-12-09_005246_…`）另有 `pbit_gibbs.csv` 和 3 个 `pbit_gibbs_block_*.json` |
| smtj `stage_check` / `hr_check` | `config_snapshot.txt`、`error_log.txt`、`instrument_log.txt`、`measurement_data.csv`、`metadata.json`、`run_summary.txt`、`smtj_plan.txt` |
| 只读检查 / 开路检查 | `config_snapshot.txt`、`instrument_log.txt`、`measurement_data.csv`、`metadata.json`、`run_summary.txt` |

有两个运行没有 `measurement_data.csv`：`2026-12-06_210902_…`（只读检查，接触检查报 `OPEN CIRCUIT: |I| = 3.55e-08 A at -0.010 V is below 1e-06 A`）和 `2026-12-08_170719_…`（`hr_check`，停在接触检查）。

`measurement_data.csv` 的列：
- pbit：`device_id,run_id,label,phase_index,phase_type,sample_kind,round_index,hold_index,bias_V,point_index,timestamp_s,t_hold_s,applied_voltage_V,measured_current_A,conductance_S,resistance_Ohm,compliance_A,compliance_hit,instrument_status`。每个采样一行，`sample_kind` 为 `bias`、`read` 或 `contact`。
- smtj：`sample_index,t_s,seg_index,seg_label,seg_kind,seg_role,phase,t_seg_s,V_set_V,I_A,R_ohm,compliance_A,compliance_hit,status,delta_mV,block`。`R_ohm` = V/I，带符号；`phase` 为 `contact`、`ramp`、`step`、`hold`、`rest`、`ref`、`test` 之一。
- 开路检查：`sample_index,t_s,phase,V_set_V,I_A,R_ohm,compliance_A,compliance_hit,status`。
- 只读检查：`device_id,run_id,read_index,timestamp_s,read_voltage_V,measured_current_A,conductance_S,resistance_Ohm,instrument_status`。

其他文件：
- `pbit_holds.csv`：每个恒压驻留一行，共 31 列，包括偏压、时长、点数、两个电平 `R_low_Ohm` / `R_high_Ohm`、`p_hiR`、跳变数、速率、驻留时间、`switching`、`read_R_Ohm`、`outcome` 等。
- `pbit_decisions.csv`：每个评估窗口一行，记录所采取的动作（`action`、`note`），以及 `V50_V`、`w_V` 等。
- `metadata.json`：运行信息，如 `test_name`、`run_id`、起止时间、`instrument`、`device`、`key_parameters`、`completed`、`safety_stop`、`abort_reason`、`config`。
- `run_summary.txt`：文本摘要，分运行头、INSTRUMENT、KEY PARAMETERS、RESULTS 四块；pbit 运行的 RESULTS 有 `phases`、`stop_kind`、`stop_reason`、`vmax_V` 等，smtj 运行有 `max_abs_V`、`stop_kind`、`stop_reason`。
- `instrument_log.txt`：带时间戳的 KXCI 命令和应答（如 `>> BC` / `<< ACK`、`*IDN?`），以及占锁、打开会话、回 0 V、断开的记录。
- `config_snapshot.txt`：运行时完整的 `cfg`。

### 7.2 分析归档（[`data/analysis/`](../data/analysis/)）

- 共 8 个归档文件夹，按 `<日期>_018S_<单元>_<配置>_<类型>` 命名，见 [data/analysis/README.md](../data/analysis/README.md)。
- `INDEX.csv` 每个条目一行，列为 `no,folder,kind,V,n_runs,run_ids,time,verdict,reason`。`2026-12-06_018S_R4C4_opencheck` 没有 `INDEX.csv`。
- 每个条目 `NN_<KIND>_<V>V/` 对应一次 kit 运行，内含 `info.txt` 和 kit 报告的 PNG、CSV、`*_summary.txt`。例如 [`63_PBIT_1.6V/`](../data/analysis/2026-12-09_018S_R4C5_pbit_write/63_PBIT_1.6V/) 里有 `14a2_stage14.png`、`info.txt`、`pbit_overview.png`、`pbit_report_holds.csv`、`pbit_summary.txt`。
- 条目名和 `INDEX.csv` 中的 `V` 是这次运行实际加过的最大 |偏压|：pbit 条目等于 `run_summary.txt` 的 `vmax_V`（70 个都核对过），smtj 条目等于 `max_abs_V`。计划上限写在 `info.txt` 的 `What` 行，例如 `63_PBIT_1.6V` 是 `ceiling 1.800 V`。
- `info.txt` 的字段：`Dataset`、`Filed`、`What`（相位序列、上限、限流、读取电压、各相位结果）、`Verdict`（`pass` 或 `STOP`）、`Run 1 : <run_id> -> raw/`、`Note`。`Note` 原文是 `raw/ and raw_c<k>/ are copies of the run directories without the .mat files (they repeat the CSV and JSON contents); the master copies stay unchanged in data/raw.`，所以 `-> raw/` 应对应到 `data/raw/<run_id>/`。
- 上传时删掉了每个条目里的 `raw/` 子文件夹（它是 `data/raw/<run_id>/` 的副本）和所有 `.mat` 文件（它们与同一文件夹里的 CSV、JSON、TXT 内容重复），说明见 [data/analysis/README.md](../data/analysis/README.md)。
- `info.txt`、`config_snapshot.txt`、`metadata.json` 等文件里保留了测量机上的绝对路径，没有改动。

### 7.3 阶段分析输出和日志

- [`results/stage_outputs/`](../results/stage_outputs/)：每个标签一个文件夹 `sN_out/real_<标签>_<时间>/`；`real_pool_<时间>` 是两个标签合并后的分析，`s8_out/real_compare_<时间>` 是 8a 和 8a2 的比较。Stage 12 的输出在 `s12d_out` 下；没有 `s15_out`。
- `<时间>` 与该阶段第一次校准的开始时间相同（相差 ≤ 1 s），同一阶段的各个文件夹共用这个时间。规格表和日志中的 `…\scratch\hw\sN_out\` 是测量时的路径，对应仓库里的 `results/stage_outputs/sN_out/`。
- 例如 [`s14_out/real_14a2_20261209_125500/`](../results/stage_outputs/s14_out/real_14a2_20261209_125500/) 里有 `14a2_stage14.png`、`s14_dwrites.csv`、`s14_levels.csv`、`s14_steps.csv`、`s14_summary.txt`、`s14_writes.csv`。
- [`results/figures/`](../results/figures/)：各阶段的图，文件名中带阶段和标签，例如 `r4c5_stage14_pool.png`、`opencheck_iv.png`。
- [`logs/`](../logs/)：25 个控制台日志，即运行脚本的屏幕输出，例如 `stage7_real_1.log`、`stage12d_real_1.log`、`hr_check_real_1208.log`。分析结果行以分析前缀开头，如 `A7`、`A13`、`P13`。

## 8. 文件对应关系

[`data/catalog.csv`](../data/catalog.csv) 中每个原始数据文件夹占一行，共 78 行：

| 列 | 含义 |
|---|---|
| `run_folder`、`date`、`time` | `data/raw/` 下的文件夹名；运行开始的日期和时间（与文件夹名一致） |
| `cell` | 单元，按文件夹名填写；只有 `2026-12-08_170719_…` 一行写的是实际测量的 R4C5（文件夹名是 R4C4，见 §1 和 `note` 列） |
| `config` | 器件文件，如 `device_018S_R4C5_pbit` |
| `test` | `read_only_check`（4 行）、`smtj_opencheck`（1 行）、`smtj_hr_check`（2 行）、`smtj_stage_check`（1 行）、`pbit_test`（70 行） |
| `stage` | `read_only`、`opencheck`、`hr_check`、`stage_check`、`small`、`survey`、`3`、`4a`、`4b`、`4c`、`5`、`7`–`14` |
| `tags` | 这次运行在控制台日志中的标签，如 `CAL 7d`、`RESULT 7d`、`RESULT 13a2_12`；small 一行只有 `RESULT` |
| `logs` | 记录这次运行的控制台日志（`logs/` 下的文件名） |
| `archive_entries` | 归档条目 `<归档>/<NN_entry>`；只读检查这一列为空；开路检查只填归档文件夹 `2026-12-06_018S_R4C4_opencheck`（它没有条目和 `INDEX.csv`） |
| `archive_verdict` | 归档结论：`pass`（69 行）或 `STOP`（4 行）；没有归档结论时为空 |
| `n_files`、`bytes` | 原始数据文件夹中的文件数和字节数 |
| `note` | 补充说明，只有两行有：`170719` 一行的单元标签，开路检查一行的归档 |

运行脚本的控制台日志中，kit 运行结束时会打印 `run_dir=`（原始数据文件夹）和 `dataset_dir=`（归档条目），二者都是测量机上的路径：`…\data\raw\<run>` 对应仓库的 `data/raw/<run>/`，`…\analysis\<归档>\<条目>` 对应 `data/analysis/<归档>/<条目>/`。例如 Stage 7 第一个标签（7d），[`logs/stage7_real_1.log`](../logs/stage7_real_1.log) 中是：

```text
RESULT 7d run_dir=…\data\raw\2026-12-09_040231_device_018S_R4C5_pbit_pbit_test
RESULT 7d dataset_dir=…\analysis\2026-12-09_018S_R4C5_pbit_write\14_PBIT_1.25V
```

`catalog.csv` 中对应的一行：

```text
2026-12-09_040231_device_018S_R4C5_pbit_pbit_test,2026-12-09,04:02:31,R4C5,device_018S_R4C5_pbit,pbit_test,7,RESULT 7d,stage7_real_1.log,2026-12-09_018S_R4C5_pbit_write/14_PBIT_1.25V,pass,8,2535389,
```

所以 `RESULT 7d` 的原始数据在 [`data/raw/2026-12-09_040231_device_018S_R4C5_pbit_pbit_test/`](../data/raw/2026-12-09_040231_device_018S_R4C5_pbit_pbit_test/)，kit 报告在 [`data/analysis/2026-12-09_018S_R4C5_pbit_write/14_PBIT_1.25V/`](../data/analysis/2026-12-09_018S_R4C5_pbit_write/14_PBIT_1.25V/)，阶段分析在 [`results/stage_outputs/s7_out/real_7d_20261209_040154/`](../results/stage_outputs/s7_out/real_7d_20261209_040154/)。它前面的校准 `CAL 7d` 是另一个文件夹 `2026-12-09_040155_…`（归档条目 `13_PBIT_1.2V`）。子运行（如 `RESULT 14a2_2`）也各有自己的原始数据文件夹和归档条目，例如 `2026-12-09_140426_device_018S_R4C5_pbit_pbit_test` 对应 `63_PBIT_1.6V`。
