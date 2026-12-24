"""Plot source-peak support breadth without pooling panels or alignment states."""
from __future__ import annotations

import csv
from functools import lru_cache
import math
from pathlib import Path
import re


_FIELDS = "source scope cell_type panel breadth count total fraction".split()
_INK = "#10283C"
_MUTED = "#465C6B"
_RULE = "#DDE5E9"
_MARGIN = 18


def _categories(n):
    return [str(i) for i in range(1, n + 1)] + ["no_alignment", "unresolved"]


def _read_summary(path):
    groups = {}
    with Path(path).open(encoding="utf-8-sig", newline="") as stream:
        rows = csv.DictReader(stream, delimiter="\t")
        if sorted(rows.fieldnames or []) != sorted(_FIELDS):
            raise ValueError(f"Expected ATAC summary columns: {', '.join(_FIELDS)}")
        for row in rows:
            where = f"{path}:{rows.line_num}"
            if None in row or any(not value or not value.strip() for value in row.values()):
                raise ValueError(f"{where}: missing or extra field")
            source, scope = row["source"], row["scope"]
            panel = tuple(row["panel"].split(","))
            if (len(panel) < 2 or panel[0] != source or len(set(panel)) != len(panel)
                    or not all(re.fullmatch(r"[a-z][a-z0-9_.-]*", sp) for sp in panel)):
                raise ValueError(f"{where}: expected distinct lower-case panel species, source first")
            if scope not in ("same", "any"):
                raise ValueError(f"{where}: scope must be same or any")
            cell, breadth = row["cell_type"], row["breadth"]
            counts = groups.setdefault((source, scope, panel), {}).setdefault(cell, {})
            if breadth not in _categories(len(panel)) or breadth in counts:
                raise ValueError(f"{where}: invalid or duplicate breadth {breadth!r} for {cell}")
            if not all(re.fullmatch(r"[0-9]+", row[key]) for key in ("count", "total")):
                raise ValueError(f"{where}: expected nonnegative integer count and total")
            count, total = int(row["count"]), int(row["total"])
            if not total or count > total:
                raise ValueError(f"{where}: invalid total for {cell}")
            try:
                fraction = float(row["fraction"])
            except ValueError as exc:
                raise ValueError(f"{where}: invalid fraction") from exc
            # Allow rounding to six decimals; always render from the integer counts.
            if not (0 <= fraction <= 1 and math.isclose(fraction, count / total, abs_tol=5.01e-7)):
                raise ValueError(f"{where}: fraction does not match count/total for {cell}")
            counts[breadth] = count, total

    if not groups:
        raise ValueError("Empty ATAC summary")
    reports = {}
    for key, cells in groups.items():
        order = _categories(len(key[2]))
        records = []
        for cell, entries in cells.items():
            if set(entries) != set(order):
                raise ValueError(f"{key}, {cell}: incomplete breadth categories")
            counts = [entries[label][0] for label in order]
            total = sum(counts)
            if any(denominator != total for _, denominator in entries.values()):
                raise ValueError(f"{key}, {cell}: inconsistent total or sum of counts")
            records.append((cell, counts, total))
        reports[key] = sorted(records, key=lambda r: (-r[2], r[0]))
    return reports


def _palette(n):
    from matplotlib.colors import LinearSegmentedColormap, to_hex

    ramp = LinearSegmentedColormap.from_list(
        "support", ["#B9EFF4", "#65CEE5", "#228EC1", "#125595", "#092858"], N=n)
    return [to_hex(ramp(i)) for i in range(n)] + ["#D8D8D8", "#717171"]


def _percent(count, total):
    if count in (0, total):
        return f"{100 * count // total}%"
    pct = 100 * count / total
    if pct < .1:
        return "<0.1%"
    if pct > 99.9:
        return ">99.9%"
    return f"{pct:.1f}%"


@lru_cache(maxsize=4096)
def _width(text, size, bold=False):
    from matplotlib.font_manager import FontProperties
    from matplotlib.textpath import TextToPath

    font = FontProperties(family="DejaVu Sans", size=size, weight="bold" if bold else "normal")
    return TextToPath().get_text_width_height_descent(text, font, ismath=False)[0]


def _wrap(text, width, size, bold=False):
    """Wrap by printed width, including unbroken annotation identifiers."""
    lines, line = [], ""
    for word in text.split():
        candidate = (line + " " + word).strip()
        if _width(candidate, size, bold) <= width:
            line = candidate
            continue
        if line:
            lines.append(line)
        line = ""
        for char in word:
            if _width(line + char, size, bold) > width:
                lines.append(line)
                line = ""
            line += char
    return lines + [line]


def _text(ax, x, y, label, size=9, bold=False, align="left", color=_INK):
    ax.text(x, y, label, ha=align, va="center", fontsize=size, color=color,
            fontweight="bold" if bold else "normal", parse_math=False)


def _box(ax, x, y, width, height, color):
    from matplotlib.patches import Rectangle

    ax.add_patch(Rectangle((x, y), width, height, facecolor=color, edgecolor="none"))


def _canvas(key, colors, width, body_height):
    """Lay out in typographic points so SVG and raster share the same geometry."""
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure

    source, scope, panel = key
    scope_label = "Same cell type" if scope == "same" else "Any cell type"
    title = f"{source.capitalize()} ATAC peak support"
    subtitle = f"{scope_label} | Species (incl. source): " + ", ".join(panel)
    items = []
    y = _MARGIN
    for label, size, bold in ((title, 17, True), (subtitle, 10, False)):
        for line in _wrap(label, width, size, bold):
            items.append((y + size / 2, line, size, bold))
            y += size * 1.32
        y += 4

    legend = ["1 species (aligned, source only)"]
    legend += [f"{i} species" for i in range(2, len(panel) + 1)]
    legend += ["No alignment", "Unresolved"]
    x, y = 0, y + 8
    swatches = []
    for label, color in zip(legend, colors):
        length = 15 + _width(label, 9)
        if x + length > width:
            x, y = 0, y + 17
        swatches.append((x, y, label, color))
        x += length + 17
    top = y + 19
    height = top + body_height + _MARGIN
    fig = Figure(figsize=((width + 2 * _MARGIN) / 72, height / 72), facecolor="white")
    FigureCanvasAgg(fig)
    ax = fig.add_axes([0, 0, 1, 1], xlim=(-_MARGIN, width + _MARGIN), ylim=(height, 0))
    ax.set_axis_off()
    for y, line, size, bold in items:
        _text(ax, 0, y, line, size, bold, color=_INK if bold else _MUTED)
    for x, y, label, color in swatches:
        _box(ax, x, y - 5, 10, 10, color)
        _text(ax, x + 14, y, label)
    _box(ax, 0, top - 3, width, .8, _RULE)
    return fig, ax, top


def _stacked(key, records, colors):
    from matplotlib.colors import to_rgb
    from matplotlib.ticker import MaxNLocator

    maximum = records[0][2]
    names = [_wrap(cell, 151, 9.5) for cell, _, _ in records]
    heights = [max(29, 13 * len(lines) + 9) for lines in names]
    total_x = 165 + max(40, _width(f"{maximum:,}", 9.5, True))
    span = max(268, 5 * (_width(f"{maximum:,}", 8.5) + 6))
    starts = [total_x + 23, total_x + 23 + span + 43]
    width = starts[1] + span + 12
    fig, ax, top = _canvas(key, colors, width, 45 + sum(heights))
    _text(ax, 0, top + 15, "Cell type", 10, True)
    _text(ax, total_x, top + 15, "Total", 10, True, "right")
    ticks = MaxNLocator(nbins=4, integer=True).tick_values(0, maximum)
    for start, heading, scale, values in (
        (starts[0], "Peak count", maximum, ticks[ticks <= maximum]),
        (starts[1], "Proportion of source peaks", 100, range(0, 101, 25)),
    ):
        _text(ax, start, top + 15, heading, 10, True)
        for tick in values:
            x = start + span * tick / scale
            label = f"{tick:,.0f}" if start == starts[0] else f"{tick}%"
            _text(ax, x, top + 33, label, 8.5, align="center", color=_MUTED)
            _box(ax, x, top + 43, .55, sum(heights), _RULE)
    y = top + 43
    for (_, counts, total), lines, height in zip(records, names, heights):
        center = y + height / 2
        for j, line in enumerate(lines):
            _text(ax, 0, center + (j - (len(lines) - 1) / 2) * 13, line, 9.5)
        _text(ax, total_x, center, f"{total:,}", 9.5, True, "right")
        for start, scale in zip(starts, (maximum, total)):
            x = start
            for count, color in zip(counts, colors):
                if not count:
                    continue
                length = span * count / scale
                _box(ax, x, center - 10, length, 20, color)
                label = f"{count:,}" if start == starts[0] else _percent(count, total)
                if _width(label, 8.5, True) + 7 <= length:
                    r, g, b = to_rgb(color)
                    ink = _INK if .21 * r + .72 * g + .07 * b > .58 else "white"
                    _text(ax, x + length / 2, center, label, 8.5, True, "center", ink)
                x += length
        y += height
    return fig


def _donuts(key, records, colors):
    from matplotlib.patches import Wedge

    cols = min(3, len(records))
    widest = f"{records[0][2]:,}"
    radius = max(49, _width(widest, 11, True) / 1.15)
    count_width = max(41, _width(widest, 8.5))
    column = 2 * radius + 99 + count_width + 46
    gap = 23
    width = cols * column + (cols - 1) * gap
    names = [_wrap(cell, column - 4, 10, True) for cell, _, _ in records]
    body = max(2 * radius, 14 * len(colors))
    headings = [14 * max(map(len, names[i:i + cols])) for i in range(0, len(names), cols)]
    height = sum(headings) + len(headings) * (body + 35) - 13
    fig, ax, top = _canvas(key, colors, width, height)
    labels = _categories(len(key[2]))[:-2] + ["No alignment", "Unresolved"]
    for i, ((_, counts, total), lines) in enumerate(zip(records, names)):
        row, col = divmod(i, cols)
        x = col * (column + gap)
        if row and not col:
            top += headings[row - 1] + body + 35
            _box(ax, 0, top - 3, width, .65, _RULE)
        for j, line in enumerate(lines):
            _text(ax, x, top + 14 + j * 14, line, 10, True)
        cx, cy = x + radius, top + headings[row] + 18 + body / 2
        angle = -90
        for k, (label, count, color) in enumerate(zip(labels, counts, colors)):
            if count:
                end = angle + 360 * count / total
                ax.add_patch(Wedge((cx, cy), radius, angle, end, width=.35 * radius,
                                   facecolor=color, edgecolor="none"))
                angle = end
            line_y = cy + 14 * (k - (len(colors) - 1) / 2)
            left = x + 2 * radius + 13
            _box(ax, left, line_y - 4, 8, 8, color)
            _text(ax, left + 12, line_y, label, 8.5, color=_MUTED)
            _text(ax, x + column - 46, line_y, f"{count:,}", 8.5, align="right")
            _text(ax, x + column, line_y, _percent(count, total), 8.5, True, "right")
        _text(ax, cx, cy - 5, f"{total:,}", 11, True, "center")
        _text(ax, cx, cy + 9, "peaks", 8.5, align="center", color=_MUTED)
    return fig


def plot_atac(summary: Path, out: Path) -> None:
    """Write atac_SOURCE_SCOPE_{stacked,donuts}.{svg,png} to a new directory.

    Additional panels and pages receive numbered suffixes before the chart type.
    Groups are sorted by descending peak total, then by cell type.
    """
    import matplotlib as mpl

    reports = _read_summary(summary)
    out = Path(out)
    out.mkdir(parents=True, exist_ok=False)
    panel_numbers = {}
    with mpl.rc_context({"font.family": "DejaVu Sans", "text.usetex": False,
                         "svg.fonttype": "none", "svg.hashsalt": "heart-orthomap-atac"}):
        for key in sorted(reports):
            source, scope, panel = key
            prefix = f"atac_{source}_{scope}"
            number = panel_numbers.get(prefix, 0) + 1
            panel_numbers[prefix] = number
            if number > 1:
                prefix += f"_panel{number}"
            colors = _palette(len(panel))
            records = reports[key]
            for start in range(0, len(records), 24):
                stem = prefix if not start else f"{prefix}_page{start // 24 + 1}"
                for kind, chart in (("stacked", _stacked), ("donuts", _donuts)):
                    fig = chart(key, records[start:start + 24], colors)
                    try:
                        fig.savefig(out / f"{stem}_{kind}.svg", metadata={"Date": None})
                        fig.savefig(out / f"{stem}_{kind}.png", dpi=180)
                    finally:
                        fig.clear()
