# RQ1 深入研究逐轮探索日志

本日志保留每一轮候选、失败结果、反证尝试和方案变更。所有效应均为事件级统计路径/调节证据，不是因果干预效应；原因是气候层是 BA 级暴露，且 pilot 没有完整 outage/dispatch 控制。

## Round 0：从已有结果确定机制类型

- 输入：`research_idea.md`、`research_result.md`、`data_inventory.md`。
- 已有 RQ1：2022--2025 年六个美国 BA 的复合湿热事件后，dry BA 的峰后负荷恢复比 humid BA 慢 3.5618 h（95% CI [1.0680, 6.0463]；置换 p=.00535）。未删失样本方向仍为正，但 NYIS 留一压力测试会反转，故只作六 BA pilot 的描述性关联。
- 类型判断：这是运行风险/恢复延迟，不是改善性结果；形成机制和缓解机制都有独立意义，按要求两类都做，先形成后缓解。
- 预先固定的实际意义界限：B3 主要缓解效应为至少缩小主差异的 25%，即 0.89045445 h；F1 间接效应至少 2 h；F3 反证若要排除至少 1 h 间接效应；F2 反证若要排除 pooled slope 的 25%。

## Round 1：文献候选、测量生产和第一轮检验

### 文献与候选

- F1 峰值放大—恢复中介：Maia-Silva, Kumar & Nateghi (2020) 的湿度/热应激—美国夏季负荷命题；路径为气候背景→峰值异常→恢复。
- F2 气候适应/敏感度：Wang & Bielicki (2018) 对长期近期天气 acclimation 的讨论；预测 climate×WBT 强度斜率差。
- F3 持续暴露/热惯性：Kholerdi et al. (2026) 的连续热浪与 lag/persistence；预测 duration/累计 WBT→恢复。
- F4 竞争测量解释：NASA 格点与 GHCNh 站点不一致导致假异质性；若高一致性或独立站点重建后差异消失才支持该解释。
- B1 需求响应、B2 预冷：Wang et al. (2023)、Jarvinen et al. (2024) 提供理论依据，但现有 BA 表没有 DR dispatch、参与率、建筑控制或预冷日志，先标记暂不可检验。
- B3 峰后天气 relief：NREL (2024) 和 CPUC 协议提示天气缓解与热质量 rebound 可能竞争；检验峰后 WBT 下降、风和降水。

### 数据与测量

- `analysis/deepening/mechanism_exploration.py` 从冻结事件表和 `hourly_multisource_panel.csv` 生成 `results/mechanism_event_features.csv`（358 事件），包含 `peak_excess`、duration、累计/均值 WBT excess、峰前 slope/volatility、NASA 3/6/12h WBT drop、GHCNh station WBT drop、风和降水。
- dry/humid 子样本为 131/107=238 事件；NASA/GHCNh 湿球小时匹配率沿用 0.94435066。峰值、持续时间和累计暴露的组间差分别为 0.1096（MW p<.001）、1.989 h（p=.0078）、9.659 °C·h（p=.00014）。峰前 slope/volatility 不显著，暂不能当作反证。

### 第一轮结果

- F1：`peak_excess` dry−humid=0.10957（MW p=3.72e−8）；控制 duration/WBT/source/year 后峰值→恢复路径为正；原始中介 bootstrap 间接效应 7.324 h，事件 CI [4.285,10.330]、BA 聚类 CI [4.156,10.300]。初步支持形成路径。
- F2：初始 `pre_slope` 和 `pre_volatility` 不支持，但这只是普通不显著；按日志规则不能叫反证，转入测量/精度核查。
- F3：duration 中介 1.539 h，CI [0.115,3.169]；cumulative WBT 中介 1.131 h，CI [−1.575,3.352]。后者未获支持，区间过宽，不是反证。
- F4：加入 source agreement、限制高一致性和 GHCNh 窗口的已有主结果仍为正；初步不支持“纯测量伪影”。
- B3：NASA 3/6/12 h WBT relief 的交互方向均与“缩小 dry gap”相反（交互约 +2.706、+2.221、+1.374）；但第一轮只看 p 值和普通区间，不能直接下反证结论，转入等效性检验。风变化/降水没有稳定预测力。

## Round 2：对未获支持候选的主动反证与独立测量

### F1 的测量/删失核查

- 用 `mechanism_robustness.py` 以 3,000 次事件＋1,000 次 BA 聚类 bootstrap 重跑：主 capped 间接 7.324 h，事件 CI [4.336,10.330]、聚类 CI [4.416,10.678]；±10%/连续 2 h 结果 9.315 h，CI [6.050,12.395]；log peak 测量 6.716 h，CI [3.583,9.984]。
- 未删失样本 n=147 的间接效应 1.829 h，事件 CI [−0.494,4.366]、聚类 CI [−0.478,4.296]。这暴露出删失/样本精度边界，不能写成 F1 反证；主 capped 与两个替代规格仍满足 ≥2 h 支持标准。

### F2 的“不是普通不显著”核查

- 对初始峰前代理做了直接调整回归和区间界定：`pre_slope` dry−humid=-.000715，CI [−.003696,.002265]；`pre_volatility`=-.002688，CI [−.007060,.001683]。以 pooled SD 的 25% 为意义界限，两者均未达到等效性；因此状态保留“未获支持且精度不足”，并转向更直接的 climate×intensity 预测，而不是把 p>.05 当反证。
- 主交互 `dry×wbt_excess_peak` 对恢复为 +2.666 h/°C，HC3 95% CI [0.734,4.599]，p=.00685；对 `peak_excess` 路径为 +0.02989，CI [0.00877,0.05101]，p=.00554。Holm 校正后的同族 p 仍 <.05。
- 用独立 2001--2021 NASA 背景均值和 P90（标准化）替代 dry 标签，背景×强度交互分别 −2.030（CI [−3.733,−0.327]，p=.0195）和 −2.231（CI [−4.007,−0.454]，p=.0138）；负号符合“长期较干背景对同一强度更敏感”的编码方向。
- 用冻结 NASA 峰时刻的 GHCNh 站点 WBT excess 替代强度，交互 +2.496 h，CI [1.199,3.792]，p=.00016。
- 留一 BA：剔除 CISO/ERCO/NYIS/SWPP 后交互仍为 +1.684、+3.337、+3.795、+5.350；方向全部一致，两个区间较宽但没有反向。结论为 F2 稳健支持/气候背景边界，不是由单一 BA 驱动。

### F3 的反证尝试

- duration 路径替代结果：capped 间接 1.539 h，CI [0.102,3.189]；±10%/连续 2 h 为 1.865 h，CI [0.589,3.067]；未删失为 0.295 h，CI [−0.956,1.919]。因此 duration 有 capped estimand 的支持，但对删失敏感，不能扩展成无条件因果热惯性。
- cumulative WBT 路径 capped CI [−1.460,3.626]，替代结果 CI [−0.152,4.347]，均无法排除 1 h meaningful effect；主动反证失败，状态保留“未获支持/精度不足”，不是反证。

### F4 测量伪影核查

- source agreement 控制、较高一致性事件、GHCNh 窗口确认均保留 dry>humid 的方向；但 NYIS 留一会反转，故只反证“纯测量误差足以解释全部差异”，不反证所有测量误差。

## Round 3：供需辅助数据与缓解候选追加

### EIA-930 辅助数据

- `analysis/acquire_eia_aux.py` 下载官方 D/DF/NG/TI，24 个 raw JSON；宽表 210,267 行，和冻结面板匹配率 99.9401%；事件峰值/窗口 358/358 匹配；D 与原负荷最大绝对差 0 MWh。
- dry/humid 的峰值绝对预测误差为 4.412%/5.419%（MW p=.0495），事件内均值 3.595%/5.848%（p=.00968）；峰值供需残差绝对值 1.745%/0.362%（p=.00940）。加入 peak excess 和年份后，气候差异仍接近 0（peak forecast-error model humid +0.640 h, p=.652；event model +0.048 h, p=.975；post6 +0.940 h, p=.508）。post6 预测误差与恢复的关联发生在结果之后，只作探索性替代解释，不能称缓解机制。
- 该轮没有发现具有时间顺序、精度和稳定性交互的 DR/供需缓解证据；没有把辅助变量的不显著写成反证。

### B3 等效性反证

- 以主 RQ1 差异 25%=0.89045 h 为 meaningful relief 界限，直接对低→高 relief 的 gap shrink 做 bootstrap 区间界定。
- NASA 3 h：shrink −3.686 h，95% CI [−7.276,−0.167]；6 h：−4.083，CI [−7.453,−0.571]；12 h：−2.991，CI [−6.446,0.562]。三个窗口的区间上界均低于 +0.89045 h，故排除了“至少缩小 25%”的主要天气 relief 通道；3/6 h 还稳定显示相反方向。
- GHCNh 6 h shrink −0.594，CI [−3.338,1.827]；±10%/连续 2 h shrink −0.583，CI [−2.949,2.001]。这些替代检查精度不足，不能把天气 relief 在所有测量/结果定义下宣称不存在；它们保留为范围边界。B3 的稳健反证严格限定为 NASA 主测量、24 h capped recovery 和“主要（≥25%）缓解”命题。

### B4 追加的自然剂量缓解候选

- 理论动机：热湿负荷对热应激强度具有非线性敏感度（Maia-Silva et al., 2020；Wang & Bielicki, 2018）。问题从“峰后天气是否 relief”转为“把峰值湿球暴露剂量压低是否使 dry gap 消失”，明确标记为追加的自然条件/缓解边界，不是政策因果干预。
- 主：dry×峰值 WBT excess +2.666 h/°C，95% CI [0.734,4.599]，p=.00685；四分位强度从 q25 到 q75 使 dry−humid gap 增加 4.784 h，bootstrap CI [1.224,8.309]。
- 稳健性 1（±10%/连续 2 h recovery）：交互 +1.975，CI [0.438,3.512]，gap 增加 3.544 h，CI [1.037,6.699]。
- 稳健性 2（NASA 事件平均 WBT excess）：交互 +3.110，CI [0.674,5.545]；±10% 结果 +2.316，CI [0.434,4.199]。
- 稳健性 3（GHCNh 峰值站点 WBT excess）：交互 +2.496，CI [1.199,3.792]，gap 增加 8.893 h，CI [4.105,13.987]。方向、量级和独立源均一致，支持“降低湿球冲击剂量是自然缓解边界”，但不等于已识别具体控制措施。

## Round 4：综合判定与保留的失败

- 形成机制：F1 峰值放大获得稳健统计中介支持；F2 气候适应/敏感度获得跨背景、独立站点和留一 BA 支持；F3 的 duration 路径仅对 capped estimand 支持，cumulative WBT 未获支持且未能等效反证；F4 仅反证纯测量伪影解释。峰前 slope/volatility 普通不显著，未作为反证。
- 缓解机制：B4 剂量削弱/强度边界获得稳健支持；B3 对“主要天气 relief 通道”在 NASA 主测量范围内形成等效性反证，但外部源/替代结果只能提供精度边界；B1/B2 暂不可检验。
- 所有未支持和暂不可检验候选均保留，不删除以改善结论。最终理论贡献按实际证据分别标为既有理论扩展、理论边界识别、限定范围的理论修正/挑战或暂未形成明确贡献。

## 可复核入口

- 计划：`analysis/deepening/research_plan.md`
- 特征与第一轮：`analysis/deepening/mechanism_exploration.py`、`analysis/deepening/results/mechanism_*.csv`
- 中介/交互稳健性：`analysis/deepening/mechanism_robustness.py`、`analysis/deepening/results/f1_f3_mediation_robustness.csv`、`f2_interaction_robustness.csv`、`f2_leave_one_ba.csv`、`b4_intensity_mitigation.csv`、`b3_relief_equivalence.csv`
- 峰前代理等效性：`analysis/deepening/results/f2_pre_stress_refutation.csv`
- EIA 辅助：`analysis/acquire_eia_aux.py`、`analysis/deepening/auxiliary_mechanism.py`、`data/processed/eia930_aux_event_features.csv`
