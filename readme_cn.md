# 复合湿热事件中的峰后电力负荷恢复

本研究衡量复合湿热事件中，小时用电需求在达到异常峰值后回到日历匹配基线所需的时间。样本覆盖美国六个电力平衡区（BA）在 2022–2025 年发生的 358 个事件。研究比较不同气候背景下的恢复时长，检验可能的形成机制和缓解条件，并评估结合格点与站点气象源一致性、负荷和气象动态特征的事件级机器学习方法 DSAR（动态源一致性恢复）。

存档论文的编号图表沿用原时间对齐，摘要、第 4.5 节和讨论采用 UTC 校正。原对齐把 EIA 的 UTC 标签当作当地时间进行了转换。校正后，干燥组与湿润组的平均恢复时长相差 3.73 小时（95% CI 1.30–6.08）。仅用 2025 年事件时区间跨零，剔除 NYIS 后点估计反向。校正后的峰值负荷异常间接路径仍为正，五项核心交互的 Holm 校正 p 值均大于 0.05。这些是入样事件和平衡区中的关联。

## 仓库结构

```text
data/
  raw/                        冻结的 EIA JSON、NASA POWER JSON 和 GHCNh Parquet
  reference/{common,legacy,utc}/
                              存档的历史气候、小时面板与事件输入
  reproduced/{common,legacy,utc}/
                              下列命令重新生成的数据
  SOURCES.md, VARIABLES.md    获取方式、引用、单位和事件规则
code/
  reproduce.py                数据准备、统计和图表导出入口
  acquire_*.py, build_events.py
                              原始文件处理和事件提取
  main_analysis.py, robustness_validation.py, causal_check.py
                              气候组差、稳健性与事件前路径核查
  deepening/                  机制、暴露、缓解和供需分析
  model_compare.py            历史方法比较和消融实现
  presentation/               绘图数据、可编辑绘图代码和 LaTeX 表格导出
  exploration/                早期事件和机制规格的记录
  check_outputs.py            核对重新生成的数值与存档
results/
  reference/{legacy,utc}/     存档的统计 CSV 与机制分析结果
  reference/dsar/{legacy,utc}/
                              已有模型输入、预测、指标和验证停止记录
  reference/figure_data/      图 1 及图 S2/S3/S5/S6 的存档绘图数据
  reference/paper/            中文 TeX、PDF 及 build/ 中的八幅嵌入图
  exploration/                被后续版本替代的统计和绘图产物
  reproduced/                 重新生成的统计、图、表与比较结果
requirements.txt
reproduction_report.md
```

## 运行环境

核查环境为 Linux 和 CPython 3.12.3。`requirements.txt` 的版本取自实际环境。使用 CPU 即可，离线流程将各分析的 BLAS 线程数设为 1。请预留数分钟，以及除 Python 依赖外约 1 GB 的空间，用于数据、存档结果和重新生成的产物。scikit-learn 和 XGBoost 用于可选的模型比较代码。无需外部模型或加速器。

在本仓库根目录运行：

```bash
python3.12 -m venv .venv
source .venv/bin/activate
mkdir -p .cache/tmp
TMPDIR="$PWD/.cache/tmp" python -m pip install --no-cache-dir -r requirements.txt
```

中文图件使用 AR PL SungtiL GB，补充材料中的分布图和区间图还使用 Liberation Serif。Debian/Ubuntu 对应软件包为 `fonts-arphic-gbsn00lp` 和 `fonts-liberation`。如需编译存档 TeX，还需 XeLaTeX、CTeX/Fandol 中文字体环境及两个源文件导入的宏包。统计和表格片段导出只需 Python。

## 数据与准备

- EIA Form 930 提供 2022–2025 年的小时实际负荷、日前预测、净发电和总净互联交换量（MWh）。按 UTC 对齐有 210,383 个可用 EIA 小时标签，连接 NASA 后保留 210,383 条平衡区小时记录。原对齐得到 210,299 条。
- NASA POWER v2.10.5 提供 2022–2025 年 210,384 条代表点小时记录（气温 °C、相对湿度 %、风速 m/s、降水 mm/h）及 2001–2021 年 46,020 条日气温和相对湿度记录。按历史 5–10 月日 Stull 湿球温度均值划分干燥（CISO、NYIS）、过渡（MISO、PJM）和湿润（SWPP、ERCO）组。
- NOAA NCEI GHCNh v1 提供 24 个站点年度文件，含气温、相对湿度、湿球温度及质量码。观测经筛选后向下取整至 UTC 小时，再取小时内中位数。每个平衡区使用一个固定站点和一个固定 NASA 代表点。
- HIFLD Control Areas 的 71 要素快照用于空间核查。公开条目未列出该副本的再分发条款，获取路径见来源说明。数值流程使用论文的代表点和站点对应关系。缺少需求响应和建筑预冷干预记录。

仓库已包含数值流程所需原始文件。[数据来源与引用](data/SOURCES.md)，[变量与样本定义](data/VARIABLES.md)。

准备前可核对冻结原始文件。如有缺失，EIA/NASA 下载须显式使用 `--download-missing`，其中 EIA 需要注册取得的 `EIA_API_KEY`。按来源说明中的 URL 下载缺失的 GHCNh Parquet 文件，放入 `data/raw/ghcnh/`。

```bash
(cd data/raw && sha256sum -c ../SHA256SUMS)
```

各区气温 q65、相对湿度 q40 和湿球温度 q75 阈值使用 2022–2023 年 5–10 月数据估计。事件要求三项阈值连续至少六小时同时达到，并随后有六个未达到联合阈值的观测。负荷基线为暖季未达到联合阈值的平衡区、月份、星期几和 UTC 小时匹配负荷中位数。恢复时间从异常峰值起算，取负荷首次连续三小时回到基线 ±5% 的首小时，观察上限 24 小时并保留删失标记。替代口径为 ±10%、连续两小时。小时源一致性为 `exp(-abs(NASA–站点湿球温度)/3)`，缺失时赋 0.5。事件前斜率和波动使用最多六个事件前观测。

## 复现顺序

| 命令 | 读取 | 输出 |
| --- | --- | --- |
| `python code/reproduce.py prepare` | 冻结的原始文件 | `data/reproduced/common/` 中的日气候基准，`data/reproduced/{legacy,utc}/` 中的小时面板、事件标签及辅助数据长表和宽表 |
| `python code/reproduce.py statistics` | 已准备的面板和事件标签，以及已有的原时间对齐 DSAR 预测 | `results/reproduced/{legacy,utc}/` 中的组差、稳健性、独立核查、回归与机制结果，以及 `data/reproduced/{legacy,utc}/` 中的辅助事件特征 |
| `python code/reproduce.py present --alignment legacy` | 原对齐统计 CSV 和已有模型指标 | `results/reproduced/legacy/{figure_data,figures,tables}/` 中的绘图输入、七幅 PDF/SVG 图和十一张 TeX 表格片段 |
| `python -B code/check_outputs.py` | 重跑和存档数据、表格片段、两份论文源文件 | `results/reproduced/comparison.json`。CSV、表格或 UTC 显示检查有差异时返回非零退出码。已知正文差异单列。 |

前三步也可通过 `python code/reproduce.py all` 一次运行。前两步可用 `--alignment legacy` 或 `--alignment utc` 选择一个版本。可用 `python code/reproduce.py saved-dsar-figure` 从已有 2025 年预测重画图 S1，无需训练。常规图表流程以存档图 S1 为论文参考图。

如需使用存档图编译两份论文副本，可运行：

```bash
mkdir -p .cache/{tex,tmp} results/reproduced/compiled
repo_root="$(pwd -P)"
export TEXMFVAR="$repo_root/.cache/tex" TEXMFCONFIG="$repo_root/.cache/tex" TEXMFCACHE="$repo_root/.cache/tex"
export TMPDIR="$repo_root/.cache/tmp" XDG_CACHE_HOME="$repo_root/.cache"
(
  cd results/reference/paper
  for manuscript in main supplementary_material; do
    for pass in 1 2; do
      xelatex -no-shell-escape -interaction=nonstopmode -halt-on-error \
        -output-directory=../../reproduced/compiled "$manuscript.tex" || exit
    done
  done
)
```

## 图、表和结果索引

中间一列的路径以 `results/reference/` 为起点，重跑统计文件在 `results/reproduced/` 对应分支使用相同文件名。论文副本位于 `results/reference/paper/`。

| 论文位置 | 存档结果或绘图输入 | 重新生成的图表 |
| --- | --- | --- |
| 正文表 1–2、图 S1 | `dsar/legacy/model_{validation,test}_metrics.csv`、`dsar/legacy/ablation_{validation_metrics,metrics}.csv`、`dsar/legacy/model_test_predictions.csv` | `tables/table1_models.tex`、`tables/table2_ablation.tex`，图 S1 可用已有数据绘制 |
| 正文图 1、表 S1–S2 | `legacy/main_group_summary.csv`、`legacy/main_contrasts.csv`、`legacy/main_regression.csv`、`figure_data/rq2_main.csv` | `figures/rq2_main_zh.pdf`、`tables/tableS1_groups.tex`、`tables/tableS2_adjusted.tex` |
| 图 S2–S3、表 S3 | `legacy/robustness_results.csv`、`legacy/independent_validation_results.csv`、`legacy/validation_leave_one_ba.csv` | `figures/rq2_{robustness,validation}_zh.pdf`、`tables/tableS3_checks.tex` |
| 正文表 3、图 S4、表 S4 | `legacy/mechanisms/f1_f3_mediation_robustness.csv`、`legacy/mechanisms/mechanism_mediation.csv` 及表 S3/S5/S6 证据 | `tables/table3_formation.tex`、`figures/supplementary/figS4_mediation_intervals.pdf`、`tables/tableS4_mediation.tex` |
| 图 S5、表 S5 | `legacy/mechanisms/f2_interaction_robustness.csv`、`legacy/mechanisms/f2_leave_one_ba.csv`、`legacy/mechanisms/f2_pre_stress_refutation.csv` | `figures/rq3_interaction_zh.pdf`、`tables/tableS5_interactions.tex` |
| 表 S6 | `legacy/mechanisms/eia930_aux_group_contrasts.csv`、`legacy/mechanisms/eia930_aux_regressions.csv` | `tables/tableS6_supply.tex` |
| 正文表 4、图 S6–S7、表 S7 | `legacy/mechanisms/{b4_intensity_mitigation,b3_relief_equivalence,mechanism_regressions,mechanism_correlations}.csv` | `tables/table4_mitigation.tex`、`figures/rq4_dose_zh.pdf`、`figures/supplementary/figS7_relief_bound.pdf`、`tables/tableS7_mitigation.tex` |
| 摘要、第 4.5 节和讨论 | `utc/main_contrasts.csv`、`utc/{robustness_results,independent_validation_results,validation_leave_one_ba}.csv`、`utc/mechanisms/`、`dsar/utc/validation_stop.json` | 统计目录中的 UTC 结果 |

## DSAR 产物

原模型在 159 个事件上训练（2022–2023 年），在 90 个事件上验证（2024 年），并报告锁定模型在 109 个事件上的表现（2025 年）。XGBoost 含 500 棵深度为 3 的树、学习率 0.02、子样本比例 0.85、L2 惩罚 5、绝对误差损失和随机种子 31。随机森林和梯度提升使用种子 11。参数、事件特征乘积项、指标和划分规则均见 `code/model_compare.py`。主 bootstrap 和置换种子为 20261130 和 20261131，各规格的 bootstrap 种子记录在 `code/deepening/` 中。

正文表 1–2 和 2024–2025 年预测组差使用已有指标或预测。本轮沿用已有 DSAR 拟合、经典方法比较和消融结果。UTC 复核中，完整模型的验证 MAE 高于两个消融配置，流程在 2024 年验证规则处停止。原始产物中没有校正后的测试指标和序列化模型权重。[模型存档说明](results/reference/dsar/README.md)。

## 检查与限制

两个时间对齐版本均已离线重建。核对的 77 个 CSV 与存档一致，11 张表的显示数值行与论文一致，UTC 部分九组显示数值也一致。原时间对齐的干湿组差为 3.562 小时（95% CI 1.068–6.046），已有 DSAR 预测得到 5.387 小时。正文将原时间对齐湿润组的 HC3 标准误写为 1.886，重跑值为 1.8868843，四舍五入后为表 S2 所示的 1.887。

已重绘七幅图并核对绘制数值与标签，轻微渲染差异见记录。两份存档论文均成功编译，提取的文本与存档 PDF 一致。图 S1、DSAR 训练、经典方法比较和消融沿用存档。HIFLD 空间核查和干预检验仍受前述条件限制。原始材料中未找到已确认的仓库级代码许可。[详细复现记录](reproduction_report.md)。
