# 论文复现检查记录

以 [正文](results/reference/paper/main.tex) 和 [补充材料](results/reference/paper/supplementary_material.tex) 的编号与显示精度为准。正文编号图表及补充材料使用原时间对齐。摘要、正文第 4.5 节和讨论使用 UTC 校正。以下记录分别核对两个版本，单位、双侧/单侧检验和 bootstrap 口径随原规格保留。

状态定义：

- **已运行且一致**：重跑后与对应论文数值或存档产物一致，绘图同时说明核查到了数据还是画面。
- **已运行但不一致**：重跑后发现可定位的数值或显示差异。
- **仅整理未重跑**：保留已有数据、代码或产物，本轮没有重复执行该项分析。
- **因缺少条件未能检查**：明确列出缺失的数据或结果。

运行环境为 Linux、CPython 3.12.3，版本见 [requirements.txt](requirements.txt)。用复制的原始数据离线运行。底层数值 CSV 核查保留字段顺序、行顺序及空值位置。比较允许相对误差 1e−10 和绝对误差 1e−12，论文数值按对应表格或正文的显示精度核对。重跑产物保存在仓库内，逐文件差异见 [comparison.json](results/reproduced/comparison.json)。

## 命令与目录

均在仓库根目录运行。下表缩写仅指向如下完整命令和目录。

| 简写 | 命令或目录 |
| --- | --- |
| P | `python code/reproduce.py prepare` |
| L | `python code/reproduce.py statistics --alignment legacy` |
| U | `python code/reproduce.py statistics --alignment utc` |
| F | `python code/reproduce.py present --alignment legacy` |
| C | `python -B code/check_outputs.py` |
| I | `data/reproduced/`，每套面板的快照在 `data/reference/` 对应分支 |
| O | `results/reproduced/`，原有统计产物在 `results/reference/` 对应分支 |
| M | `results/reference/dsar/` |
| G | `results/reference/paper/build/`，正文及补充材料实际嵌入的图件 |

## 准备、模型与主结果

| 论文位置 | 数据及代码 | 命令 | 结果路径 | 状态及差异 |
| --- | --- | --- | --- | --- |
| 正文 §3.1，小时面板、气候与事件 | `data/raw/` 下 EIA/NASA 原始 JSON、24 个 GHCNh Parquet；`code/{acquire_data,acquire_climate_baseline,build_events}.py` | P、C | I 中 `common/` 和 `{legacy,utc}/{eia_nasa_hourly_panel,hourly_multisource_panel,climate_strata,compound_humid_heat_events}.csv` | **已运行且一致**。EIA 原对齐 210,335 个小时标签、UTC 210,383 个；NASA 210,384 个；连接 210,299／210,383 条。原站点湿球匹配率 94.435%。历史日资料 46,020 条，两版本均有 358 个事件。 |
| 正文 §3.1，HIFLD 空间核查 | HIFLD Control Areas；来源见 `data/SOURCES.md` | 查看来源说明 | `data/reference/common/hifld_spatial_inventory.json` | 读取原文件核实并记录 71 个面要素及校验值。**因缺少条件未能检查**（重做空间核查）。公开条目未明确所用快照的再分发条款，保留获取路径。统计流程使用固定代表点与站点，不依赖图层副本。 |
| 正文 §3.1，Form 930 辅助面板 | `data/raw/eia930_aux/`；`code/acquire_eia_aux.py` | P、C | I 中 `{legacy,utc}/eia930_aux_panel{,_wide}.csv` | **已运行且一致**。原长表 840,204 行、宽表 210,267 行。UTC 为 840,367、210,315。 |
| 正文 §3.3、§4.1，表 1 经典方法比较 | I 的 `legacy/compound_humid_heat_events.csv` 对应快照；M 中 `legacy/events.csv` 及 `model_run_metadata.json`；`code/model_compare.py` | F、C 仅制表 | M 中 `legacy/model_{validation,test}_metrics.csv`；O 中 `legacy/tables/table1_models.tex` | **仅整理未重跑**。冻结指标支持表中数值。159／90／109 个训练／验证／测试事件。完整 DSAR 验证和测试 MAE 3.916、4.494 小时，随机森林测试 RMSE 6.795 小时，低于 DSAR 的 7.057 小时。 |
| 正文表 2，DSAR 消融 | 同表 1；`code/model_compare.py` | F、C 仅制表 | M 中 `legacy/ablation_{validation_metrics,metrics}.csv`；O 中 `legacy/tables/table2_ablation.tex` | **仅整理未重跑**。冻结指标支持表中数值。验证三项 MAE 增量为 0.155、0.034、0.167 小时，以未舍入指标计算。2025 年无源一致性及无显式交互的 MAE 为 4.273、4.293，低于完整模型。 |
| 图 S1，DSAR 与随机森林误差 | M 中 `legacy/model_{test,event}_predictions.csv` 与测试指标；`code/presentation/supplementary_figures.py` | 可选 `python code/reproduce.py saved-dsar-figure`，本轮沿用原图 | G 中 `supplementary/figS1_dsar_errors.pdf` | **仅整理未重跑**。保存同一批 109 个事件的预测，原图按 66 个未删失、43 个右删失事件显示残差。模型与误差图沿用存档。 |
| 正文 §4.1，模型预测的干湿差 | I 中 `legacy/compound_humid_heat_events.csv`，M 中 `legacy/model_event_predictions.csv`；`code/main_analysis.py` | L、C | O 中 `legacy/dsar_main_contrast.csv` | **已运行且一致**。仅按事件编号合并已有预测。干组 59、湿组 77，差为 5.386677672 小时，显示为 5.387。 |
| 正文图 1、表 S1，原始气候组差 | I 中 `legacy/compound_humid_heat_events.csv`；`code/main_analysis.py`、`code/presentation/{prepare_data,render_figures,tables}.py` | L、F、C | O 中 `legacy/{main_group_summary,main_contrasts}.csv`、`figure_data/rq2_main.csv`、`figures/rq2_main_zh.pdf`、`tables/tableS1_groups.tex` | **已运行且一致**。干燥／过渡／湿润均值 14.870／13.300／11.308 小时，组差 3.562 [1.068, 6.046]；置换 p=0.00535，双侧秩检验 p=0.00811。 |
| 表 S2 与正文 §4.2 的 HC3 回归 | 同事件输入；`code/main_analysis.py`、`code/presentation/tables.py` | L、F、C | O 中 `legacy/main_regression.csv`、`legacy/tables/tableS2_adjusted.tex` | **已运行且一致**（表 S2）。峰值系数 35.207，每多 0.1 对应约 3.52 小时；湿润组系数 −0.710，p=0.707。**已运行但不一致**（正文 §4.2 的一处显示）。湿润组 HC3 SE 的实际值为 1.8868843，按三位小数应为 1.887，与 S2 一致，正文写为 1.886。 |
| 图 S2、表 S3A，稳健性 | I 中 `legacy/{hourly_multisource_panel,compound_humid_heat_events}.csv`；`code/robustness_validation.py`、`code/presentation/` | L、F、C | O 中 `legacy/robustness_*.csv`、`legacy/figures/rq2_robustness_zh.pdf`、`legacy/tables/tableS3_checks.tex` | **已运行且一致**。未删失、替代恢复和 NASA 湿球 q90 的组差 2.441、4.202、2.796 小时。S3A 使用 3,000 次重抽样和单侧秩检验，S1 对应未删失行的区间及 p 值采用另一口径。 |
| 图 S3、表 S3B–C，独立测量／留一年／留一平衡区 | 同 S3A；`code/robustness_validation.py`、`code/presentation/` | L、F、C | O 中 `legacy/independent_validation_results.csv`、`legacy/validation_*.csv`、`legacy/figures/rq2_validation_zh.pdf` | **已运行且一致**。站点窗口确认 7.511 [3.300, 11.748] 小时。站点独立重建、低源一致性、2025 年的区间跨零。剔除 NYIS 为 −2.120 [−5.086, 0.871] 小时。 |

## 机制、减缓与 UTC 复核

| 论文位置 | 数据及代码 | 命令 | 结果路径 | 状态及差异 |
| --- | --- | --- | --- | --- |
| 正文表 3、图 S4、表 S4，峰值与持续暴露路径 | I 中 `legacy/{hourly_multisource_panel,compound_humid_heat_events}.csv` 与 O 中 `legacy/robustness_tolerance_events.csv`；`code/deepening/{mechanism_exploration,mechanism_analysis,mechanism_robustness}.py`；`code/presentation/{tables,supplementary_figures}.py` | L、F、C | O 中 `legacy/mechanisms/{mechanism_event_features,mechanism_mediation,f1_f3_mediation_robustness}.csv`、`legacy/figures/supplementary/figS4_mediation_intervals.pdf`、`legacy/tables/{table3_formation,tableS4_mediation}.tex` | **已运行且一致**。峰值路径 7.324 [4.336, 10.330] 小时；持续时间 1.539 [0.102, 3.189]；累计暴露 1.131 [−1.460, 3.626]。保留未删失规格的跨零区间，以及累计暴露替代规格两种区间的不同。 |
| 正文表 3、图 S5、表 S5，强度交互及事件前压力 | 上一行输入与 I 中 `common/climate_baseline_2001_2021_summary.csv`；`code/deepening/{mechanism_exploration,mechanism_robustness}.py`、`code/presentation/` | L、F、C | O 中 `legacy/mechanisms/{f2_interaction_robustness,f2_leave_one_ba,f2_pre_stress_refutation}.csv`、`legacy/figures/rq3_interaction_zh.pdf`、`legacy/tables/tableS5_interactions.tex` | **已运行且一致**。原 NASA 主交互 2.666 小时/°C，Holm p=0.02216；站点估计 2.496。留一 CISO、SWPP 的 HC3 区间跨零，两个事件前压力代理的区间超出等效范围。 |
| 正文 §3.4、表 3，事件前趋势与纯气象错配 | I 中 `legacy/{compound_humid_heat_events,eia_nasa_hourly_panel,hourly_multisource_panel}.csv`；`code/{causal_check,robustness_validation}.py` | L、C | O 中 `legacy/causal_check.json`、`legacy/causal_pretrend_by_climate.csv`、`legacy/independent_validation_results.csv` | **已运行且一致**。原事件前斜率双侧秩检验 p=0.590（研究记录）；高一致性和站点窗口确认保留正向区间。因果识别因缺少足够的控制与空间设计退回描述性比较。 |
| 正文表 3、表 S6，供需诊断 | I 中 `legacy/{eia930_aux_panel_wide,hourly_multisource_panel,compound_humid_heat_events}.csv`；`code/deepening/auxiliary_mechanism.py`、`code/presentation/tables.py` | L、F、C | I 中 `legacy/eia930_aux_event_features.csv`；O 中 `legacy/mechanisms/eia930_aux_{group_contrasts,regressions}.csv`、`legacy/tables/tableS6_supply.tex` | **已运行且一致**。峰后 6 小时诊断的湿润组项 +0.940 小时（p=0.508），峰值异常项 40.658；356 条有效事件。 |
| 正文表 4、图 S6–S7、表 S7A–B，湿球剂量及缓解 | I 中 `legacy/{hourly_multisource_panel,compound_humid_heat_events}.csv` 及 O 中替代恢复事件；`code/deepening/{mechanism_exploration,mechanism_relief_fast,mechanism_robustness}.py`、`code/presentation/` | L、F、C | O 中 `legacy/mechanisms/{b4_intensity_mitigation,b3_relief_equivalence}.csv`、`legacy/figures/rq4_dose_zh.pdf`、`legacy/figures/supplementary/figS7_relief_bound.pdf`、`legacy/tables/{table4_mitigation,tableS7_mitigation}.tex` | **已运行且一致**。NASA 峰值剂量增幅 4.784 [1.224, 8.309]；6 小时 NASA 缩小量 −4.083 [−7.453, −0.571]。NASA 三主窗口排除 0.890 小时主要缓解，站点及替代恢复规格仍包含该界限。 |
| 表 S7C，风速和降水 | I 中 `legacy/{hourly_multisource_panel,compound_humid_heat_events}.csv`；`code/deepening/mechanism_exploration.py`、`code/presentation/tables.py` | L、F、C | O 中 `legacy/mechanisms/{mechanism_regressions,mechanism_correlations}.csv`、`legacy/tables/tableS7_mitigation.tex` | **已运行且一致**。保留湿润组风速交互 p=0.301 和全样本／未删失样本的低相关与非显著结果。 |
| 正文表 4，需求响应及建筑预冷 | 现有观测与数据来源说明 | 无 | `data/SOURCES.md`、`results/reference/legacy/mechanisms/mechanism_results.csv` | **因缺少条件未能检查**。缺干预调度与参与率、预冷和建筑控制记录，无法估计干预效应。 |
| 摘要、正文 §4.5，UTC 主比较、验证和留一 | I 中 `utc/{hourly_multisource_panel,compound_humid_heat_events}.csv`；`code/{main_analysis,robustness_validation}.py` | U、C | O 中 `utc/{main_contrasts,robustness_results,independent_validation_results,validation_leave_one_ba}.csv` | **已运行且一致**。干／湿均值 15.10／11.37，差 3.73 [1.30, 6.08] 小时，双侧置换 p=0.00315。2025 年 2.21 [−2.50, 6.73]；剔除 NYIS −1.34 [−4.10, 1.42]。 |
| 正文 §4.5，UTC 的 DSAR 锁定规则与测试缺口 | I 中 UTC 事件的存档；`code/model_compare.py` | 未运行 | M 中 `utc/validation_stop.json`；`results/reference/utc/eia_time_alignment_audit.md` | **仅整理未重跑**（验证）。完整 4.711、最优经典 4.847、去源一致性 4.551、去交互 4.556 小时。**因缺少条件未能检查**（2025 测试）。历史流程在验证规则处停止，无校正后的正式测试评分或输出，源产物无序列化权重。 |
| 正文 §4.5，UTC 路径与交互 | I 中 UTC 面板、长期气候汇总以及 O 中 UTC 替代恢复事件；`code/deepening/{mechanism_exploration,mechanism_analysis,mechanism_robustness}.py` | U、C | O 中 `utc/mechanisms/{f1_f3_mediation_robustness,f2_interaction_robustness}.csv` | **已运行且一致**。峰值路径 4.34 [1.32, 7.03]；未删失峰值路径和主持续时间路径区间跨零。NASA 及站点系数 2.32、1.68 小时/°C，Holm p=0.132、0.063，五项均大于 0.05。 |
| 正文 §4.5，UTC 供需 | I 中 UTC 面板和辅助宽表；`code/deepening/auxiliary_mechanism.py` | U、C | O 中 `utc/mechanisms/eia930_aux_regressions.csv` | **已运行且一致**。峰后 6 小时诊断的湿润组项 −0.16 [−3.00, 2.68] 小时，p=0.911。 |
| 正文 §4.5，UTC 剂量与缓解 | I 中 UTC 多源面板与事件；`code/deepening/{mechanism_exploration,mechanism_relief_fast,mechanism_robustness}.py` | U、C | O 中 `utc/mechanisms/{b4_intensity_mitigation,b3_relief_equivalence}.csv` | **已运行且一致**。NASA 峰值剂量 4.16 [0.31, 8.03] 小时，平均剂量区间跨零。三个 NASA 主窗口及替代恢复的区间上界低于原 0.890 小时界限，站点区间 [−0.66, 4.90] 仍覆盖界限。 |

## 图件、制表与交付边界

- **已运行且一致**（底层数据、显示数值）。77 个 CSV 的解析后数值逐项相同，最大观测数值差为 0。11 张表的 172 个含数值行集合与 TeX 相符，包括使用冻结指标生成的表 1–2。九组 UTC 显示值一致。§4.2 单一文字差异见上表，保留原稿。部分导出的 TeX 表格片段有列宽、顺序、表题或组合单元格的排版差别。
- **已运行且一致**（重绘内容）。七幅原对齐图已输出 PDF 和可编辑 SVG，核验对应统计量、标签和 PDF 页面尺寸。图 S1 沿用已有成图。**已运行但不一致**（像素级）。Poppler 以 144 dpi 栅格化时，五幅单轴图改变像素占比依次为图 1 0.177%、S2 0.578%、S3 0.784%、S5 0.568%、S6 1.173%；S4 相差一个像素，S7 像素一致。归档 PDF 保留论文实际用图。
- **已运行且一致**（编译和文本）。按 README 中的 XeLaTeX 命令各编译两遍。编译后的正文为 26 页，补充材料为 14 页，两份 PDF 的 `pdftotext` 输出分别与原 PDF 相同。编译以原嵌入图为输入。
- 安装说明所列 Python 依赖与实际环境一致，工作环境的 `pip check` 通过。本轮使用已有解释器执行，未另行联网重装依赖。
- 仓库外的两份目标 TeX、原始数据和既有数值产物已逐文件校验。核查期间，并行论文翻译流程更新了 `paper/scripts/figures.py` 的英文绘图逻辑；本任务使用此前复制的中文图件代码，未更新或回滚原脚本。仓库无指向原工作区的软链接。

代码仅在仓库副本内调整。两个 TeX 源文件、已有数值 CSV 和冻结原始文件保持原样。存档 JSON 中的路径字段改为仓库相对路径。UTC 数值快照来自原时间校正审计实际保留的产物，验证停止 JSON 从同一审计的数值记录提取。探索性旧模型、事件阈值搜索和图件早期数据独立保留。六区的结果受样本构成、代表点及单站覆盖限制，观察窗内未确认恢复的事件统一按 24 小时并保留删失标志。
