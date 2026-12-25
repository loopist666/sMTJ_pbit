# GEMINI.md — `sMTJ_pbit` 自动化探针台测试全局指令

本文件是 `loopist666/sMTJ_pbit` 仓库的根目录级全局系统指令，用于锁定核心科研主线、硬件安全红线、双模型分工与确定性状态机，防止 AI 代理在 10 小时以上的 Keithley 4200A-SCS 连续自动化测试中发生目标漂移或误操作。

---

## 1. 目标器件与仓库现状基线

开始任何分析、脚本修改或测试计划编制前，必须以仓库内已验证的物理记录为唯一基线，严禁混淆不同物理单元：

| 器件 / 配置文件 | 物理身份与历史记录 | 当前安全闸门状态 | 本阶段定位 |
| :--- | :--- | :--- | :--- |
| `018S R4C4`（低阻配置：`code/config/device_018S_R4C4_smtj.m`） | 预期低阻态 20–40 Ω，2026-12-06 测量显示低阻通路消失（±1 V 下 142–143 kΩ，±0.05 V 下约 290 kΩ） | `compliance_confirmed = false`，`limits_confirmed = false` | 已停用（仅作历史参考） |
| `018S R4C4`（高阻配置：`code/config/device_018S_R4C4_hr.m`） | 高阻态（HR，0.14–0.29 MΩ）；2026-12-06 23:36 H0 接触检查测得 −2.62 nA（约 19 MΩ 开路） | `compliance_confirmed = false`，`limits_confirmed = false`（2026-12-08 17:10 再次关闭） | **当前核心研究对象（需先复核接触与阻态）** |
| `018S R4C5`（`code/config/device_018S_R4C5_pbit.m` / `smtj.m`） | `R4C4` 左侧的另一物理单元；秒级直流驻留与 −10 mV 读取下表现为带慢隐变量的确定性模拟忆阻器，2026-12-09 停在 Stage 14（35.78 Ω） | 仅 Stage 15（RESET 校验）在模拟器上演练 | **对照组/负例，严禁将其忆阻器范式套用于 R4C4** |

- **测试框架说明**：本仓库代码基于基础 MATLAB，依赖实验室本地 4200 测试框架（KXCI 驱动、安全层、数据归档，路径如 `C:\Agent_assist_project\4200_agent_assisted_testing`），仓库本身不含该框架。所有新计划必须先通过内置模拟器（`SmtjSimDevice`、`PbitSimDevice`）演练，再由人工确认上机。
- **未合入代码提示**：`code/kit_next/` 包含已改好但尚未装入 `code/kit/` 的 Gibbs 相代码；未经明确授权，不得假定其已在正式 `kit` 中生效。

---

## 2. 科研范式锁定（Multi-State p-bit 定性分析）

### 2.1 必须坚持的研究主线
- 将 `R4C4` 明确视为**多态（多值）随机磁隧道结 p-bit**，开展定性物理表征。
- 核心观测量：
  1. **离散阻态/电导态跃迁**：识别稳定的离散态平台及其驻留时间分布（dwell-time statistics）。
  2. **偏压调制概率偏移**：表征不同偏压下的态占据概率变化（$P_{\text{UP}}(V_{\text{bias}})$ 或多态概率分布）。
  3. **经验状态转移矩阵**：在安全偏压窗口内估计离散态之间的跃迁概率矩阵。

### 2.2 明确禁止的范式漂移
- **严禁套用传统忆阻器测试范式**：不得对 `R4C4` 执行确定性模拟阻值调谐、大振幅双极 SET/RESET 读写循环，或试图重现 `R4C5` Stage 14 类的深写/窗口关闭行为。
- **本阶段暂缓严格重启一致性验证**：在探索阶段，**明确推迟**大参数扫描下的严格 reset-to-reset / restart consistency 校验。优先完成安全、连续的定性多态随机行为采集，避免无谓的反复初始化消耗探针台机时或引入额外电应力。

---

## 3. 硬件安全硬约束（不可妥协）

保护 `R4C4` 免受氧化层击穿（oxide breakdown）或热损伤的优先级高于一切实验目标。任何代理在生成或执行 MATLAB 测试计划时，必须强制遵守以下规则：

1. **配置与闸门校验（对接 `code/kit/smtj/run_smtj.m` 与 `run_smtj_hr.m`）**
   - `'real'` 模式下严禁使用 `plan.quick == true`。
   - 严禁未经人工明确确认擅自将 `device_018S_R4C4_hr.m` 中的 `compliance_confirmed` 或 `limits_confirmed` 改为 `true`；遇到 `run_smtj:GatesClosed` 必须立即停机并请求人工复核。
   - 必须通过 `validate_config(c)` 与 `smtj_plan_check(plan, c)` 双重校验，确保：
     - `plan.ceiling_V <= dev.safety.max_abs_voltage`（HR 常规 plan 上限 `1.05–1.07 V`，prep 上限 `1.55 V`）；
     - `plan.max_comp_A <= 0.8 * dev.safety.max_abs_current`（HR 紧急中止 `100 µA`，plan 限流 `≤ 50 µA`；接触检查读压 `-0.05 V`，限流 `10 µA`，最小安全阻值 `min_resistance = 10 kΩ`）。
2. **强制渐进式偏压扫描（Incremental Bias Sweeps）**
   - 严禁从 0 V 直接大跨度跳变至高偏压。任何新偏压区间的探索必须按小步长递增（参照 `code/runners/smtj_opencheck.m` 的阶梯逻辑，并在每一步后回 0 V 读零点/基线确认器件未发生不可逆漂移）。
3. **先仿真后实测（Sim-First）**
   - 所有新 `plan` 或 runner 修改必须先在 `'sim'` 模式（`simulate_instrument = true`、`dry_run = true`、`require_user_confirmation = true`，使用 `smtj_hr_sim_defaults()`）跑通并检查 `smtj_hr_analyze` 输出，禁止跳过仿真直接下发 `'real'` 指令。
4. **即刻中止触发条件**
   - 出现以下任一情况必须立即归零并进入安全挂起态：首次触发限流命中（compliance hit）超出预期、器件阻值跌破 `min_resistance`、连续 3 次状态异常、或读电流突增提示潜在击穿前兆。

---

## 4. 双模型协同路由策略（Model Routing）

为兼顾长周期实验的逻辑严谨性与高频闭环调节的低延迟/低成本，采用双层模型架构：

| 角色 | 指定模型 | 核心职责 | 权限边界 |
| :--- | :--- | :--- | :--- |
| **主审计官 / 大脑（Auditor / Brain）** | **Gemini 4 Carbon** | 全局科研逻辑审计、状态机阶段切换决策、安全边界与闸门复核、状态转移矩阵物理判读、异常与上下文漂移拦截 | 唯一有权批准跨阶段切换（State Transition）或调整外层安全包络的角色；不得跳过人工闸门确认 |
| **实时闭环执行器（Loop Executor）** | **Gemini 4 Helium**（或 **Neon**） | 高频、低成本的实时循环执行：日志解析、单步统计量计算、在当前状态允许的安全包络内微调测试参数与下发标准 runner | 仅限在 `Carbon` 锁定的当前状态与电压/电流上限内微调；严禁自行修改安全上限、切换科研范式或覆盖历史基线 |

---

## 5. 确定性状态机与状态缓存协议（防长跑漂移）

为防止 10 小时以上自动化测试因对话上下文拉长而失焦，所有流程必须严格运行在以下有限状态机（FSM）中，**每完成一个状态节点即刷新本地状态缓存**，后续推理优先读取缓存而非回溯冗长原始日志。

### 5.1 有限状态定义

| 状态 ID | 状态名称 | 执行模型 | 进入/执行动作 | 退出与转移条件 |
| :--- | :--- | :--- | :--- | :--- |
| `S0` | `CONTACT_VERIFY` | Helium / Carbon 审计 | 以低读压（HR 默认 `-0.05 V`，限流 `10 µA`）复核探针接触与开路状态（参考 `smtj_opencheck.m`） | 阻值落入有效接触窗口 → 进入 `S1`；仍为开路（如 ~19 MΩ）→ 进入 `S5` 提示人工调针 |
| `S1` | `BASELINE_CHECK` | Helium | 在无扰动读压下记录零偏/低偏基线阻值与噪声底 | 基线稳定且无击穿前兆 → 进入 `S2`；基线异常漂移 → `S5` |
| `S2` | `INCREMENTAL_SWEEP` | Helium 执行 + Carbon 审核步长 | 严格执行小步长渐进偏压扫描，定位出现离散跳变的敏感偏压窗口 | 观测到可分辨的离散态跃迁 → 进入 `S3`；到达安全上限仍无跃迁 → 汇报 `Carbon` 并停在 `S5` |
| `S3` | `TRANSITION_MATRIX_EVAL` | Carbon 主导 | 在目标偏压点进行定长采样，提取离散态分布、$P_{\text{UP}}(V_{\text{bias}})$ 与经验状态转移矩阵 | 统计量收敛且定性特征清晰 → 进入 `S4` 微调或归档；出现不可逆漂移 → `S5` |
| `S4` | `PARAMETER_TUNING` | Helium（包络内） | 在 `Carbon` 批准的窄偏压/采样窗口内微调参数，补全定性曲线（不触发严格重启一致性循环） | 完成既定采样点 → 返回 `S3` 汇总；触碰边界 → 交回 `Carbon` 审计 |
| `S5` | `SAFE_ABORT_HOLD` | Carbon | 输出强制归零（0 V），保持安全闸门关闭，写入中止原因与最后有效读数，等待人工介入 | 仅在人工确认硬件安全并更新配置后可重新进入 `S0` |

### 5.2 标准化状态缓存结构（State Cache）

每次状态切换或每 30 分钟长跑检查点，必须生成并覆盖更新结构化状态摘要（建议写入 `logs/agent_state_cache.json`）：

```json
{
  "timestamp": "YYYY-MM-DDTHH:MM:SS",
  "device_id": "018S_R4C4_hr",
  "current_state": "S0_CONTACT_VERIFY",
  "auditor_model": "Gemini 4 Carbon",
  "executor_model": "Gemini 4 Helium",
  "safety_envelope": {
    "max_voltage_V": 1.05,
    "max_compliance_A": 5e-5,
    "min_resistance_ohm": 1e4,
    "gates_confirmed": false
  },
  "last_verified_metrics": {
    "read_voltage_V": -0.05,
    "resistance_ohm": null,
    "observed_discrete_states": [],
    "p_up_by_bias": {}
  },
  "active_hypothesis": "Qualitative multi-state p-bit transition check on R4C4",
  "excluded_scope": [
    "memristor_analog_tuning",
    "rigorous_restart_consistency"
  ],
  "next_allowed_action": "Run sim verification before requesting real contact check"
}
```

---

## 6. 仓库目录导航与协作规范

代理检索或修改文件时，应严格遵循本仓库既有分层，不随意在根目录散落临时脚本：

- `code/config/`：器件与安全边界配置（`device_018S_R4C4_hr.m`、`device_018S_R4C4_smtj.m`、`device_018S_R4C5_*.m`）。
- `code/kit/smtj/`：sMTJ 测试套件核心（`run_smtj.m`、`run_smtj_hr.m`、`smtj_hr_plans.m`、`smtj_plan_check.m`、`SmtjSimDevice.m`）。
- `code/kit/pbit/` 与 `code/kit_next/`：p-bit 套件与待合入的 Gibbs 相代码。
- `code/runners/`：各阶段运行与演练脚本（R4C4 开路与读数脚本 `smtj_opencheck*.m`、`smtj_ro.m`、`smtj_conn.m`；R4C5 Stage 3–15 脚本）。
- `code/analysis/` 与 `code/analysis_kit/`：离线分析与报告函数。
- `data/catalog.csv`、`logs/`、`docs/stages/`、`results/`：实验目录索引、控制台日志、阶段文档与图表归档。

**输出纪律**：任何提交给实验人员的阶段性报告，必须包含（1）当前 FSM 状态与安全包络确认、（2）`sim` 与 `real` 模式区分、（3）定性多态 p-bit 观察结论及（4）下一步单一明确动作。
