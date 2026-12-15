# 深入研究计划：RQ1 的形成与缓解机制

## 0. 研究对象与机制类型选择

已有 RQ1 是：复合高温—高湿事件后，干燥背景 BA 的负荷恢复是否比湿润背景 BA 更慢？主结果为 dry−humid = 3.562 小时，95% CI [1.068, 6.046]，Mann–Whitney p=.0081；未删失样本差异仍为 2.441 小时。该现象是需要解释的负面风险（峰后恢复慢可能增加备用与运行压力），不是改善性结果，因此两类机制均有独立意义，按规范先做：

1. **现象形成机制识别**：为什么干燥背景会出现更慢的峰后恢复，重点检验峰值放大、持续暴露/热惯性和气象适应路径。
2. **现象缓解机制识别**：什么因素能减弱恢复延迟，重点检验峰后天气 relief（湿球下降、风增强、降水）这一可由小时数据直接测量的保护性条件。需求响应和预冷作为理论上重要但当前缺少直接干预变量的候选，必须记录为暂不可检验，不能把普通不显著当反证。

所有机制结论都限定为 pilot 的统计机制证据；`research_idea.md` 规定的供需异常控制和 BA 面积加权尚未同时满足，不能升级为因果机制。

## 1. 数据、样本和统一判定规则

- 样本：`data/processed/compound_humid_heat_events.csv` 的 358 个事件，气候层由 2001—2021 NASA POWER 暖季湿球基准预先定义，2022—2025 事件结果；小时源为 `hourly_multisource_panel.csv`，含 NASA、GHCNh、EIA 负荷和质量字段。
- 结果：`recovery_hours`（0—24 小时，24 标记删失）；主效应为 dry−humid。
- 机制分析的最低主判定：核心路径效应方向符合理论、95% CI 不跨理论零点且 p<.05；若理论预测是条件效应，直接报告交互项和简单斜率，不用“某组显著、另一组不显著”替代差异检验。
- 稳健支持：主路径 + 2—3 项事前适合的替代测量/样本/模型检查，方向和实际量级不发生实质改变；辅助检验不要求全部显著，但若核心路径显著性消失且区间明显趋近零，降级为初步/未获支持。
- 稳健反证：先确认测量、时间顺序和精度；再用等效性/区间界定（而非普通 p>.05）排除有意义效应范围，且该结论在 2—3 项稳健性分析中保持。候选暂不可检验时保留缺口，不写成反证。
- 多重比较：F1—F3、B3 的核心路径各自为一个机制家族；同一家族的辅助规格用 Holm 校正并报告原始/校正 p。探索性新增预测明确标记，不用探索性 p 值替代主判定。

## 2. 文献和理论依据

文献检索记录详见 [`analysis/deepening_literature_scout.md`](../deepening_literature_scout.md)。当前可核查依据：

- Maia-Silva, Kumar & Nateghi (2020), *Nature Communications*, 11, 1686, DOI [10.1038/s41467-020-15393-8](https://doi.org/10.1038/s41467-020-15393-8)：湿度/热应激为美国夏季负荷的重要信息，支持潜热—冷却需求路径。
- Wang & Bielicki (2018), *Energy*, 142, 473–485, DOI [10.1016/j.energy.2017.10.037](https://doi.org/10.1016/j.energy.2017.10.037)：PJM 长期小时负荷的温度、RH 和近期天气响应，明确讨论 acclimation，支持气候背景改变负荷敏感度的命题。
- Kholerdi et al. (2026), *Scientific Reports*, DOI [10.1038/s41598-026-68149-7](https://doi.org/10.1038/s41598-026-68149-7)：连续热浪、滞后天气与前期负荷共同进入负荷模型，支持持续暴露/热惯性候选。
- Wang et al. (2023), *Nature Communications*, 14, 6202, DOI [10.1038/s41467-023-41970-8](https://doi.org/10.1038/s41467-023-41970-8)：热浪应急需求响应实验降低峰值，支持 B1，但当前 EIA pilot 没有 DR 参与/调度字段。
- Jarvinen et al. (2024), *Sustainable Energy, Grids and Networks*, 38, 101313, DOI [10.1016/j.segan.2024.101313](https://doi.org/10.1016/j.segan.2024.101313)：建筑预冷模拟降低峰值，支持 B2，但当前没有建筑控制数据。
- NREL (2024), *End-Use Savings Shapes Measure*, [Technical Report 89340](https://www.nrel.gov/docs/fy24osti/89340.pdf)，以及 CPUC demand-response measurement protocol [链接](https://docs.cpuc.ca.gov/published/FINAL_DECISION/81979-01.htm)：热质量/预冷可能带来 post-event rebound，要求区分天气 relief 和行为/控制机制。

## 3. 形成机制候选清单

### F1：峰值放大—恢复中介（潜热/冷却负荷路径）

- **理论命题与路径：** 干燥背景在联合湿热事件中可能产生更大的负荷异常峰值；峰值越高，负荷回到基线所需时间越长。路径为 `climate background → peak_excess → recovery_hours`，其中 `peak_excess` 是中介，不将气候层直接系数衰减当作充分机制证据。
- **可观测假设：** H-F1a dry−humid 的 `peak_excess` 差为正；H-F1b `peak_excess → recovery` 为正；H-F1c bootstrap 间接效应 `climate → peak_excess → recovery` 为正且 CI 不跨零。
- **事前支持标准：** 中介间接效应至少 2.0 小时（约为主 dry−humid 差的有实际意义比例；阈值固定于主结果量级的半数以内），95% bootstrap CI 不跨 0，且直接效应在加入中介后按理论预期衰减。
- **主分析：** 事件级 two-equation mediation：`peak_excess ~ climate_tier + duration + wbt_peak + source_agreement + year`；`recovery_hours ~ climate_tier + peak_excess + duration + wbt_peak + pre_slope + source_agreement + year`，HC3/BA 聚类敏感性；10,000 次 BA/事件分层 bootstrap 间接效应。
- **稳健性（2—3 项）：** (i) 用峰值负荷相对基线和 log(peak load/baseline) 替代 `peak_excess`；(ii) 只用未删失事件；(iii) 以 ±10%/连续 2 小时替代恢复口径。支持需保持间接效应正向且量级相近。
- **反证标准：** 直接核查峰值测量质量；若精度足够但间接效应 95% 等效区间排除 ≥2h，且替代测量/样本仍排除，则为 F1 稳健反证；若 CI 宽，仅为未获支持。

### F2：气候适应/负荷敏感度路径

- **理论命题与路径：** 长期湿球背景和近期热湿暴露改变用户/设备的热适应与负荷敏感度；应表现为 `climate × intensity` 或 `climate × duration` 的响应斜率差。
- **可观测假设：** 干燥层中 `peak_excess` 对 WBT 严重度的边际斜率更大，或在相同 WBT 下恢复更慢；交互项应有明确方向。
- **主分析：** recovery 的交互回归（连续 `climate_wbt_mean × wbt_peak`、`climate_tier × intensity_wetbulb`），报告简单斜率和区间；另以 `peak_excess` 为机制结果检查 climate×intensity。
- **稳健性：** (i) 用 2001—2021 WBT 均值和 P90 两种背景测量；(ii) 用 NASA-only 与 GHCNh-confirmed exposure；(iii) 去除每个 BA 的 leave-one-out 方向检查。多重交互用 Holm 校正。
- **反证标准：** 如果源一致性达标、样本精度足够，且交互的等效性区间排除理论上有意义的斜率差（预先以 pooled slope 的 25% 为最小效应），可判定在本 pilot 范围内对 F2 关键预测形成稳健反证；否则保留为未获支持/暂不精确。

### F3：持续暴露/热惯性路径

- **理论命题与路径：** 事件持续时间、累计湿球超阈值暴露和峰前连续热湿小时通过建筑热储存与连续空调运行延长恢复：`duration/cumulative_exposure → recovery`。
- **可观测假设：** duration、累计 WBT excess 与 recovery 正相关；加入这些中介后 climate 差异应衰减。
- **主分析：** 构造 `cum_wbt_excess`、`wbt_excess_duration` 和 duration；在 recovery 模型中比较未控制/控制机制变量的效应，并用 bootstrap 间接效应。
- **稳健性：** (i) min duration 6/8/12 小时；(ii) WBT q75/q80 和连续累计暴露两种测量；(iii) 24 小时删失模型与未删失样本。
- **反证标准：** 先检查事件持续时间是否有足够变异和时间先后；若测量有效且等效区间排除至少 1 小时的中介效应，并在三种窗口中保持，才可判 F3 受到反证；普通 p>.05 不够。

### F4（竞争测量解释）：站点—格点误差造成的假异质性

- **命题：** dry/humid 差异可能只是 NASA 与地面站暴露不一致。若控制 `source_agreement` 或只取高一致性事件后差异消失，支持测量伪影而非实质机制。
- **主/稳健性：** 直接加入 source agreement、限制 ≥中位数一致性、GHCNh 窗口确认；若主差异仍正且显著，形成对“纯测量伪影”解释的反证。该候选与 F1—F3 分开报告，不将源融合本身称作科学机制。

## 4. 缓解机制候选清单

### B1：需求响应/激励

- **理论命题：** 直接 DR 会削低事件峰值并缩短峰后恢复；高 DR 参与条件下 dry−humid 差应减弱。
- **可检验性审查：** 当前六 BA demand-only 数据没有 DR 调度、参与率、激励或基线调整字段；普通 peak_hour/负荷斜率不是 DR 干预。已实际检索 EIA 相关字段但主下载只含 type=D，故 B1 暂不可检验，不写成未获支持或反证。
- **后续条件：** 需要 BA/州级 DR dispatch、ISO event log 或可靠的参与率数据；获得后主分析为 climate×DR 交互，稳健性为替代 DR 定义、排除事件和反事实时间窗。

### B2：预冷/建筑热储能

- **理论命题：** 预冷或较大的热容量把负荷移到峰前，降低峰值并缩短恢复；可观察为更低 `peak_excess`、更弱 dry−humid 差或峰前负荷提前上升。
- **可检验性审查：** 当前数据没有建筑端温度、HVAC 控制、预冷计划或建筑存量，`pre_slope` 只能作弱代理。不能将普通不显著当反证；暂不可检验。
- **后续条件：** 需要 EIA/DOE 建筑能耗或 utility DR/预冷日志；获得后主分析为 peak_excess mediation + climate×pre-cooling interaction，稳健性为不同提前窗口与建筑子样本。

### B3：峰后天气 relief（可直接检验）

- **理论命题与路径：** 峰后湿球快速下降、风增强或降水增加会减轻冷却需求，缩短恢复；这是保护性调节而非 DR 因果。
- **可观测假设：** `wbt_drop_6/12/24`、`wind_change`、`post_peak_precip` 与 recovery 负相关；在 climate×relief 交互中，足够 relief 应缩小 dry−humid 差。
- **主分析：** 从小时面板逐事件构造峰后 6/12/24 小时 WBT 下降、风速变化、降水累计；回归 recovery on climate + relief + duration + peak_excess + pre_slope + source agreement，报告 relief 主效应和 climate×relief 简单效应。
- **稳健性（2—3 项）：** (i) 6/12/24 小时 relief 窗口；(ii) NASA-only 与 GHCNh WBT relief；(iii) 去除删失事件/使用 ±10% recovery。支持需至少两个窗口方向一致且对 dry−humid 差有实质缓解（预先定义 ≥25% 的差异缩小）。
- **反证标准：** 若 relief 测量质量足够，且等效性区间排除至少 25% 的缓解效应并在替代窗口/源中稳定，则反证“天气 relief 是主要缓解通道”；普通不显著不够。

## 5. 执行顺序、记录和理论贡献判定

1. 先执行 F1→F2→F3，并同时做 F4 测量竞争解释；每个候选写入 `analysis/deepening/mechanism_results.csv` 和逐轮日志。
2. 形成机制类型达到稳健支持或稳健反证后，再执行 B3；B1/B2 保留暂不可检验状态，直到实际获得直接数据。
3. 每轮变更在 `analysis/deepening/exploration_log.md` 追加；不删除失败规格。主分析与稳健性代码放在 `analysis/deepening/mechanism_analysis.py`、`mechanism_robustness.py` 等可复现脚本中。
4. 理论贡献只在证据完成后判断：
   - F1/F3 若支持：**既有理论扩展**（把湿度/热惯性路径扩展到多 BA、小时峰后恢复过程）；
   - F2 若交互稳定：**理论边界识别**（适应机制只在特定气候背景/暴露强度成立）；
   - B3 若支持：**缓解机制的情境扩展/边界识别**；
   - 若任何候选达到稳健反证：明确被挑战的关键预测及反证范围；不把未获支持自动写成理论挑战；
   - 若证据仍不足：写“暂未形成明确理论贡献”，并列出直接数据缺口。

## 6. 执行中的方案变更与追加候选（2026-11-30，先于确认性重跑记录）

第一轮的 B3 天气 relief 回归出现了方向相反的交互，但普通不显著不能作为反证。根据原计划的等效性要求，追加以下冻结规则：

1. 将主 RQ1 的干−湿差 3.5618178 小时固定为外部参照；“有研究意义的缓解”定义为至少缩小其 25%，即 0.89045445 小时。B3 的低 relief→高 relief gap shrink 的 95% bootstrap 区间上界低于该界限，才可在 NASA 主测量的范围内反证“主要天气 relief 通道”；区间较宽则只能写未获支持/精度不足。
2. B3 主测量固定使用 NASA 湿球峰后 3、6、12 小时平均下降，6 小时为原计划主窗口，3/12 小时为时间窗稳健性；GHCNh 站点 6 小时下降和 ±10%/连续 2 小时结果作为独立测量/结果口径边界，不在区间宽时强行标为反证。
3. 第一轮 F2 的气候×强度交互显示稳定的条件斜率差。为回答“缓解”而不把普通分组显著性冒充机制，追加探索性 B4“冲击剂量削弱/强度阈值缓解”：固定检验 dry×peak WBT excess，预期交互为正（强度越高，干−湿恢复差越大），并用 NASA 均值 excess、GHCNh 峰值 excess、替代恢复口径和事件 bootstrap 检查。B4 是自然暴露条件的缓解边界，不是可识别的政策干预。
4. 为核查供需替代解释，实际获取 EIA-930 的 D、DF、NG、TI；这些字段用于质量与竞争解释检查，不把事后窗口变量升级为因果缓解机制。
5. 原计划写明 10,000 次中介 bootstrap；在当前容器中确认性重跑统一采用 3,000 次事件 bootstrap＋1,000 次 BA 内聚类 bootstrap，并在报告中保留这一执行偏差和随机种子。该改变只影响 Monte Carlo 精度，不改变估计式、样本或判定界限。
6. 初始 F2 峰前压力代理（`pre_slope`、`pre_volatility`）另做调整回归与 25%-pooled-SD 等效性核查；若区间未收窄则保留“未获支持且精度不足”，不把普通不显著写成反证。

