"""Render comparable unique-gene coverage reports from one species pair."""

from pathlib import Path

import numpy as np
import pandas as pd

from .coverage import CLASSES

COLORS = ("#4477AA", "#896300", "#AA3377", "#228833")
SCOPES = ("candidate_graph", "selected_genes_original_class", "realized_projection")


def plot_coverage(paths, out, *, perspective="human", scope="selected_genes_original_class"):
    """Write count and fraction bars and one donut per input, as PDF and PNG."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch
    from matplotlib.ticker import PercentFormatter

    reports, labels, pairs = [], [], set()
    for path in paths:
        data = pd.read_csv(path, sep="\t")
        data = data.loc[(data.perspective == perspective) & (data.scope == scope)]
        if len(data) != len(CLASSES) or set(data.mapping_class) != set(CLASSES) or data.strategy.nunique() != 1:
            raise ValueError(f"Expected one complete mapping coverage report for {perspective}/{scope}: {path}")
        if data.source_species.nunique() != 1 or set(data.target_species) != {"human"}:
            raise ValueError("Invalid coverage species pair")
        pairs.add(data.source_species.iloc[0])
        data = data.set_index("mapping_class").loc[list(CLASSES)]
        values = pd.to_numeric(data.genes).to_numpy(dtype=float)
        total = values.sum()
        if (not np.isfinite(values).all() or (values < 0).any() or (values % 1).any() or total <= 0
                or not (data.denominator_genes == total).all()
                or not np.allclose(pd.to_numeric(data.fraction), values / total)):
            raise ValueError(f"Inconsistent coverage denominator: {path}")
        reports.append(values)
        label = data.strategy.iloc[0]
        folder = Path(path).parent.name
        labels.append(label if len(paths) == 1 else f"{label}\n{folder}")
    if len(pairs) != 1:
        raise ValueError("Compare one species pair at a time")
    counts = np.stack(reports)
    totals = counts.sum(axis=1)
    fractions = counts / totals[:, None]
    title = f"Human + {next(iter(pairs))} | {perspective.capitalize()} perspective"
    subtitle = scope.replace("_", " ").capitalize()
    legends = [Patch(facecolor=color, label=label) for color, label in zip(COLORS, CLASSES)]
    out = Path(out)
    out.mkdir(parents=True, exist_ok=False)

    def save(fig, name):
        for suffix in ("png", "pdf"):
            fig.savefig(out / f"{name}.{suffix}", dpi=170, bbox_inches="tight", facecolor="white")
        plt.close(fig)

    fig, axes = plt.subplots(2, 1, figsize=(max(6.4, 1.65 * len(labels)), 6.8), layout="constrained")
    for ax, values, ylabel in zip(axes, (counts, fractions), ("Distinct genes", "Fraction of mapped genes")):
        base = np.zeros(len(labels))
        for i, color in enumerate(COLORS):
            ax.bar(range(len(labels)), values[:, i], bottom=base, color=color, width=.68)
            base += values[:, i]
        ax.set_ylabel(ylabel)
        ax.set_xticks(range(len(labels)), labels if ax is axes[1] else [f"n = {int(t):,}" for t in totals])
        ax.spines[["top", "right"]].set_visible(False)
    axes[1].yaxis.set_major_formatter(PercentFormatter(1))
    axes[0].legend(handles=legends, loc="lower center", bbox_to_anchor=(.5, 1), ncol=4, frameon=False)
    fig.suptitle(title + "\n" + subtitle)
    save(fig, "mapping_coverage_stacked")

    cols = min(3, len(labels))
    rows = (len(labels) + cols - 1) // cols
    fig, axes = plt.subplots(rows, cols, figsize=(3.65 * cols + .5, 3.05 * rows + 1.2), squeeze=False)
    for ax, values, total, label in zip(axes.flat, counts, totals, labels):
        ax.pie(values, startangle=90, colors=COLORS, wedgeprops={"width": .36, "edgecolor": "white"},
               autopct=lambda p: f"{p:.0f}%" if p >= 6 else "", pctdistance=.82,
               textprops={"fontsize": 9, "color": "white", "weight": "bold"})
        ax.text(0, 0, f"{int(total):,}\ngenes", ha="center", va="center")
        ax.set_title(label, fontsize=10)
    for ax in list(axes.flat)[len(labels):]:
        ax.set_visible(False)
    fig.suptitle(title + "\n" + subtitle)
    fig.legend(handles=legends, loc="lower center", ncol=4, frameon=False, fontsize=8)
    fig.subplots_adjust(top=.84, bottom=.13)
    save(fig, "mapping_coverage_donuts")
