"""Editable single-axis recipes for the reported RQ results."""
from __future__ import annotations

from pathlib import Path

from matplotlib.font_manager import FontProperties, findfont
from matplotlib.lines import Line2D
from matplotlib.text import Text


COLORS = {
    "ink": "#172936",
    "teal": "#0B6E69",
    "amber": "#D58A00",
    "slate": "#667784",
    "coral": "#B8474E",
    "pale": "#DCE8EA",
    "grid": "#E5ECEE",
}


def _text(ax, x, y, value, role="note", **kwargs):
    artist = ax.text(x, y, value, **kwargs)
    artist._research_role = role
    return artist


def _chinese_text(ax):
    font = findfont(FontProperties(family="AR PL SungtiL GB"), fallback_to_default=False)
    for text in ax.findobj(Text):
        if any("\u4e00" <= char <= "\u9fff" for char in text.get_text()):
            text.get_fontproperties().set_file(font)


def _with_labels(rows, labels):
    return [dict(row, label=labels[row["row_id"]]) for row in rows]


def _base(ax):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0, pad=5)
    ax.tick_params(axis="x", length=3, width=0.8, colors=COLORS["ink"])
    ax.grid(axis="x", color=COLORS["grid"], linewidth=0.65)
    ax.set_axisbelow(True)


def _legend(ax, items, loc="upper right"):
    handles = [Line2D([0], [0], marker="o", linestyle="none", markersize=5, color=color, label=label) for label, color in items]
    ax.legend(handles=handles, frameon=False, loc=loc, handletextpad=0.35, borderaxespad=0.2, labelspacing=0.25)


def _forest(ax, rows, value, low, high, label, xlabel, colors, xlim, bind, fid, annotation=None):
    ys = list(range(len(rows)))
    ax.axvline(0, color=COLORS["ink"], linewidth=0.8, zorder=0)
    for y, (row, color) in enumerate(zip(rows, colors)):
        container = ax.errorbar(
            row[value], y,
            xerr=[[row[value] - row[low]], [row[high] - row[value]]],
            fmt="o", color=color, ecolor=color, markersize=5.3,
            elinewidth=1.35, capsize=3.2, capthick=1.1, zorder=3,
        )
        bind(container.lines[0], f"{fid}:estimate:{row['row_id']}")
        for cap_index, cap in enumerate(container.lines[1]):
            bind(cap, f"{fid}:interval:{row['row_id']}:{cap_index}")
        for bar_index, bar in enumerate(container.lines[2]):
            bind(bar, f"{fid}:bar:{row['row_id']}:{bar_index}")
    ax.set_yticks(ys, [r[label] for r in rows])
    ax.invert_yaxis()
    ax.set_xlim(*xlim)
    ax.set_xlabel(xlabel)
    _base(ax)
    if annotation:
        _text(ax, 0.0, -0.18, annotation, transform=ax.transAxes, ha="left", va="top")


def render_figure(spec, project, root: Path, fig, ax, bind, load_data):
    """Render one of the project figures onto the supplied single axes."""
    rows = load_data(next(d for d in project["datasets"] if d["id"] == spec["dataset_id"]), root)
    fid = spec["id"]

    if fid == "rq2_main":
        groups = [r for r in rows if r["kind"] == "group"]
        contrast = next(r for r in rows if r["kind"] == "contrast")
        english = spec.get("language") == "en"
        if english:
            labels = {"dry": "Dry group", "transition": "Transitional group", "humid": "Humid group"}
            contrast_label = "Dry–humid difference\nin mean recovery duration"
            xlabel = "Post-peak recovery duration (hours)"
            unit = "h"
            note = (
                "Points in the first three rows represent group means.\n"
                "The interval is a 95% CI from a stratified event-level bootstrap."
            )
        else:
            labels = {"dry": "干燥组", "transition": "过渡组", "humid": "湿润组"}
            contrast_label = "干湿组恢复时长差"
            xlabel = "峰后恢复时长（小时）"
            unit = "小时"
            note = "点为组均值，组差区间为分层事件重抽样的 95% 置信区间。"
        ys = [0, 1, 2, 4]
        vals = [r["mean_recovery_h"] for r in groups] + [contrast["mean_recovery_h"]]
        colors = [COLORS["teal"], COLORS["slate"], COLORS["amber"], COLORS["coral"]]
        for y, value, color, rid in zip(ys, vals, colors, [r["row_id"] for r in groups] + [contrast["row_id"]]):
            line = ax.plot([0, value], [y, y], color=COLORS["pale"], linewidth=4, solid_capstyle="round", zorder=1)[0]
            bind(line, f"{fid}:range:{rid}")
            point = ax.scatter([value], [y], s=42, color=color, edgecolor="white", linewidth=0.8, zorder=3)
            bind(point, f"{fid}:value:{rid}")
        contrast_line = ax.errorbar(contrast["mean_recovery_h"], 4, xerr=[[contrast["mean_recovery_h"] - contrast["ci_low_h"]], [contrast["ci_high_h"] - contrast["mean_recovery_h"]]], fmt="none", ecolor=COLORS["coral"], elinewidth=1.4, capsize=3, zorder=2)
        for cap_index, cap in enumerate(contrast_line[1]):
            bind(cap, f"{fid}:contrast_ci:{cap_index}")
        for bar_index, bar in enumerate(contrast_line[2]):
            bind(bar, f"{fid}:contrast_ci_bar:{bar_index}")
        ax.set_yticks(ys, [labels[r["label"]] for r in groups] + [contrast_label])
        ax.set_xlabel(xlabel)
        ax.set_xlim(0, 19)
        ax.set_ylim(-0.75, 4.75)
        ax.invert_yaxis()
        _base(ax)
        estimate_label = (
            f"{contrast['mean_recovery_h']:.2f} {unit} "
            f"[{contrast['ci_low_h']:.2f}, {contrast['ci_high_h']:.2f}]"
        )
        _text(ax, contrast["ci_high_h"] + 0.25, 4, estimate_label, va="center", color=COLORS["coral"])
        _text(ax, 0.0, -0.18, note, transform=ax.transAxes, ha="left", va="top")
        if not english:
            _chinese_text(ax)
        return

    if fid == "rq2_robustness":
        labels = {
            "uncensored_only": "仅未删失事件",
            "tolerance_10pct_two_hours": "放宽基线带",
            "nasa_wetbulb_q90_only": "NASA 湿球第 90 百分位",
        }
        _forest(ax, _with_labels(rows, labels), "difference_h", "ci_low_h", "ci_high_h", "label", "干湿组恢复时长差（小时）", [COLORS["teal"]] * len(rows), (-0.5, 7.5), bind, fid, "正值表示干燥组恢复时长较长。")
        for y, row in enumerate(rows):
            _text(ax, row["ci_high_h"] + 0.18, y, f"p={row['p_one_sided']:.3g}", va="center")
        _chinese_text(ax)
        return

    if fid == "rq2_validation":
        labels = {
            "2025_time_out": "仅 2025 年",
            "ghcnh_station_only_exposure": "站点阈值重建",
            "ghcnh_window_confirmation_ge50pct": "站点联合阈值确认",
            "high_source_agreement": "高源一致性层",
            "low_source_agreement": "低源一致性层",
            **{f"leave_out_{ba}": f"剔除 {ba}" for ba in ("CISO", "ERCO", "MISO", "NYIS", "PJM", "SWPP")},
        }
        palette = [COLORS["amber"] if r["group"] == "independent" else COLORS["slate"] for r in rows]
        _forest(ax, _with_labels(rows, labels), "difference_h", "ci_low_h", "ci_high_h", "label", "干湿组恢复时长差（小时）", palette, (-6.5, 13), bind, fid, "独立检查与留一平衡区检查。横线为组内事件重抽样的 95% 置信区间。")
        _legend(ax, [("独立检查", COLORS["amber"]), ("留一平衡区", COLORS["slate"])], loc="upper right")
        for y, row in enumerate(rows):
            if row["status"] == "direction reversal":
                _text(ax, row["ci_low_h"] - 0.12, y, "反向", ha="right", va="center", color=COLORS["coral"])
        _chinese_text(ax)
        return


    if fid == "rq3_interaction":
        labels = {
            "F2_recovery_main": "主恢复方程",
            "F2_GHCNh_station_peak": "GHCNh 站点替代",
            **{f"F2_leave_out_{ba}": f"剔除 {ba}" for ba in ("CISO", "ERCO", "NYIS", "SWPP")},
        }
        palette = [COLORS["teal"] if r["group"] == "primary" else (COLORS["amber"] if r["group"] == "validation" else COLORS["slate"]) for r in rows]
        _forest(ax, _with_labels(rows, labels), "coef_h_per_c", "ci_low", "ci_high", "label", "湿球超阈值强度的干湿组斜率差（小时/摄氏度）", palette, (-1.5, 12), bind, fid, "正值表示湿球超阈值强度升高时，干燥组的恢复时长增量较大。")
        _legend(ax, [("主模型", COLORS["teal"]), ("站点替代", COLORS["amber"]), ("留一平衡区", COLORS["slate"])], loc="upper right")
        _chinese_text(ax)
        return


    if fid == "rq4_dose":
        labels = {
            "B4_NASA_peak_intensity": "NASA 峰值，主恢复口径",
            "B4_NASA_peak_intensity_tolerance10": "NASA 峰值，替代恢复",
            "B4_NASA_mean_intensity": "NASA 平均值",
            "B4_NASA_mean_intensity_tolerance10": "NASA 平均值，替代恢复",
            "B4_GHCNh_station_intensity": "GHCNh 站点峰时强度",
        }
        palette = [COLORS["teal"] if r["group"] == "primary" else (COLORS["amber"] if r["group"] == "validation" else COLORS["slate"]) for r in rows]
        _forest(ax, _with_labels(rows, labels), "gap_change_h", "ci_low_h", "ci_high_h", "label", "湿球强度从第 25 升至第 75 百分位的干湿组差变化（小时）", palette, (-1.5, 15), bind, fid, "正值表示较高湿热冲击剂量对应较大的干湿组恢复时长差。")
        _legend(ax, [("NASA 主恢复口径", COLORS["teal"]), ("替代恢复", COLORS["slate"]), ("GHCNh 站点", COLORS["amber"])], loc="upper right")
        _chinese_text(ax)
        return


    raise ValueError(f"Unknown figure recipe {fid}")
