"""Render Figure 1 and Figures S2, S3, S5, and S6 from regenerated CSVs."""

import csv
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
import numpy as np

from figures import render_figure
from figure_style import style_figure
from repo_paths import RESULTS

CONFIG = Path(__file__).resolve().parent
DATA = RESULTS / "figure_data"
OUT = RESULTS / "figures"


def read_config(filename):
    return json.loads((CONFIG / filename).read_text(encoding="utf-8"))


def load_data(dataset, root):
    with (root / dataset["path"]).open(encoding="utf-8", newline="") as stream:
        rows = [
            {column: (float(row[column]) if row[column] else None) if dtype == "number" else row[column]
             for column, dtype in dataset["columns"].items()}
            for row in csv.DictReader(stream)
        ]
    keys = [row[dataset["row_key"]] for row in rows]
    if not keys or len(keys) != len(set(keys)):
        raise ValueError(f"Missing or duplicate figure rows in {dataset['path']}")
    return rows


def place_legend(fig, ax, target, shifts):
    legend = ax.get_legend()
    if legend is None:
        return
    target_pixels = np.asarray(target) * fig.dpi / 72
    fig.canvas.draw()
    handles = legend.legend_handles
    first = handles[0]
    center = first.get_transform().transform(first.get_xydata())[1]
    dx, dy = target_pixels[0] - center
    box = ax.bbox.translated(dx, dy).transformed(fig.transFigure.inverted())
    legend.set_bbox_to_anchor(box, transform=fig.transFigure)
    for handle, (dx, dy) in zip(handles, shifts, strict=True):
        handle.set_xdata(handle.get_xdata() + dx)
        handle.set_ydata(handle.get_ydata() + dy)


def main():
    project = read_config("figure_spec.json")
    profile = read_config("style-profile.json")
    geometry = read_config("geometry.json")
    corrections = read_config("legend-correction.json")
    plt.rcParams.update({"pdf.fonttype": 42, "svg.fonttype": "none",
                         "font.family": profile["font_family"],
                         "mathtext.fontset": profile["notation"]["mathtext_fontset"]})
    OUT.mkdir(parents=True, exist_ok=True)
    for spec in project["figures"]:
        name = spec["id"]
        visual = spec["visual"]
        fig, ax = plt.subplots(figsize=(visual["width_mm"] / 25.4, visual["height_mm"] / 25.4))
        ax.set_position(geometry[name]["axes"])
        ax.tick_params(labelsize=visual["font_size"])
        render_figure(spec, project, DATA, fig, ax, lambda artist, gid: artist.set_gid(gid), load_data)
        style_figure(fig, profile, visual["font_size"])
        fig.canvas.draw()
        style_figure(fig, profile, visual["font_size"])
        place_legend(fig, ax, geometry[name]["legend_centers"], corrections.get(name, []))
        fig.savefig(OUT / f"{name}_zh.pdf", dpi=visual["export_dpi"],
                    metadata={"CreationDate": None, "ModDate": None})
        fig.savefig(OUT / f"{name}_zh.svg", dpi=visual["export_dpi"])
        plt.close(fig)


if __name__ == "__main__":
    main()
