#!/usr/bin/env python3
"""Render the manuscript figures and their accessibility registry.

Thin orchestrator: every plotted value comes from the package's own functions,
so a figure cannot disagree with the prose or with the probes.  The script also
writes ``output/figures/figure_registry.json``, which the rendering
infrastructure reads to attach alternative text to each body figure.

Exit codes:
    0   every figure and the registry were written
    1   a figure could not be produced
"""

from __future__ import annotations

import argparse
import itertools
import json
import math
import os
import shutil
import sys
from collections import Counter
from collections.abc import Iterable
from fractions import Fraction
from pathlib import Path

# Help and usage errors must not initialize Matplotlib or touch figure outputs.
if __name__ == "__main__":
    argparse.ArgumentParser(description=__doc__).parse_args()

os.environ.setdefault("MPLBACKEND", "Agg")

import matplotlib  # noqa: E402

matplotlib.use("Agg")

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from oph_fep_synergetics import geometry  # noqa: E402
from oph_fep_synergetics.analysis.registry import (  # noqa: E402
    CORRESPONDENCES,
    FEP_SYNERGETICS,
    KINDS,
    OPH_FEP,
    PAIRS,
    SYNERGETICS_OPH,
    THREE_WAY,
    by_key,
    by_pair,
    display_kind,
)
from oph_fep_synergetics.core import (  # noqa: E402
    candidate_laws,
    centroid_dynamics,
    constraint_screening,
    contrast_quotients,
    controls,
    free_energy,
    geometric_screening,
    invariants,
    jitterbug_inference,
    native_dynamics,
    network,
    planar_duality,
    quadratic_modes,
    repair,
    root_shells,
    sheaf,
    surface_duality,
    symmetry,
    weighted_duality,
)
from oph_fep_synergetics.core import federation as federation_model  # noqa: E402
from oph_fep_synergetics.core.carrier import (  # noqa: E402
    OPH_ORIENTED_FACES,
    IcosahedralCarrier,
    icosahedral_carrier,
)
from oph_fep_synergetics.geometry import jitterbug, lattice  # noqa: E402
from oph_fep_synergetics.manuscript_variables import as_dict, format_value  # noqa: E402

FIGURES: Path = ROOT / "output" / "figures"

# Okabe-Ito palette for data marks; small coloured type uses the darker text shades.
BLUE = "#0072B2"
VERMILLION = "#D55E00"
GREEN = "#009E73"
ORANGE = "#E69F00"
SKY = "#56B4E9"
PURPLE = "#CC79A7"
YELLOW = "#F0E442"
BLACK = "#000000"
INK = "#1B2A3A"  # text and edge colour: a near-black, not a data colour
GREY = "#6B7280"  # neutral for context, never a status

KIND_COLOURS = {
    "isomorphism": BLUE,
    "disagreement": VERMILLION,
    "complementarity": GREEN,
}
STATUS_MARKERS = {"exact": "o", "exact-on-domain": "s", "obstructed": "X"}

#: One colour, marker and glyph per programme. The front matter (the cover, the
#: five graphical-abstract panels and the Jitterbug poster) uses them for every
#: programme-specific mark. The hues are Okabe-Ito vermillion, blue and bluish
#: green; ``PROGRAMME_TEXT`` darkens each for small type on white (contrast at
#: least 5:1).
#: The marker repeats the colour, so a reader who cannot tell the hues apart
#: still tells the programmes apart.
PROGRAMMES = ("OPH", "FEP", "Synergetics")
PROGRAMME_COLOURS = {"OPH": VERMILLION, "FEP": BLUE, "Synergetics": GREEN}
PROGRAMME_TEXT = {"OPH": "#B34B00", "FEP": BLUE, "Synergetics": "#00785A"}
PROGRAMME_MARKERS = {"OPH": "D", "FEP": "o", "Synergetics": "^"}
PROGRAMME_GLYPHS = {"OPH": "◆", "FEP": "●", "Synergetics": "▲"}
ALT_TEXT: dict[str, str] = {}


def _counted(count: int, singular: str, plural: str) -> str:
    """Format a count with the singular or plural noun."""
    return f"{count} {singular if count == 1 else plural}"


def _enumerated(values: Iterable[object]) -> str:
    """Format a short bound sequence as "a, b and c" for alt text."""
    items = [format_value(item) for item in values]
    if len(items) < 3:
        return " and ".join(items)
    return ", ".join(items[:-1]) + " and " + items[-1]


def _style() -> None:
    plt.rcParams.update(
        {
            "figure.dpi": 200,
            "savefig.dpi": 250,
            "font.family": "DejaVu Sans",
            "font.size": 11,
            "text.color": INK,
            "axes.titlesize": 12,
            "axes.labelsize": 11,
            "axes.labelcolor": INK,
            "axes.edgecolor": "#718192",
            "axes.titlepad": 9,
            "axes.linewidth": 0.8,
            "xtick.direction": "out",
            "ytick.direction": "out",
            "xtick.major.size": 3.5,
            "ytick.major.size": 3.5,
            "axes.labelpad": 5,
            "legend.handlelength": 1.75,
            "hatch.linewidth": 0.7,
            "axes.axisbelow": True,
            "xtick.labelsize": 10,
            "ytick.labelsize": 10,
            "xtick.color": INK,
            "ytick.color": INK,
            "legend.fontsize": 10,
            "mathtext.default": "regular",
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.grid": True,
            "grid.color": "#C1CAD2",
            "grid.alpha": 0.75,
            "grid.linewidth": 0.55,
            "legend.frameon": False,
        }
    )


def _write_graphic(
    figure: plt.Figure,
    target: Path,
    *,
    crop: bool = False,
    title: str | None = None,
    **options: object,
) -> None:
    """Write matching web and print views. Measure the crop once on the raster canvas.

    The shared physical bounds keep the two formats at the same scale in the page.
    TrueType fonts preserve searchable labels and the PDF has no wall-clock date.
    """
    target.parent.mkdir(parents=True, exist_ok=True)
    if crop:
        figure.canvas.draw()
        bounds = figure.get_tightbbox(figure.canvas.get_renderer())
        options["bbox_inches"] = bounds.padded(plt.rcParams["savefig.pad_inches"])
    figure.savefig(target, **options)
    metadata = {
        "CreationDate": None,
        "Author": "Daniel Ari Friedman, Bernhard Mueller",
        "Title": title or target.stem,
    }
    with matplotlib.rc_context({"pdf.fonttype": 42}):
        figure.savefig(target.with_suffix(".pdf"), metadata=metadata, **options)


def _save(
    figure: plt.Figure, name: str, alt: str, *, facecolor: str = "white", tight: bool = True
) -> Path:
    """Write a figure and record its alternative text.

    ``tight=False`` keeps a layout drawn in physical units, which the tight
    layout would otherwise rescale.
    """
    FIGURES.mkdir(parents=True, exist_ok=True)
    target = FIGURES / name
    if tight:
        figure.tight_layout()
    _write_graphic(figure, target, crop=True, facecolor=facecolor)
    plt.close(figure)
    ALT_TEXT[name] = alt
    return target


# Body-figure panel titles: one size, one weight and one position, so that the
# letter of every panel reads the same across the paper.
PANEL_TITLE_SIZE = 12


def _panel_title(axis: plt.Axes, letter: str | None, title: str, **kwargs: object) -> None:
    """Title a body-figure panel as "A  Title", bold and flush with the axes' left edge.

    A figure with a single panel passes ``letter=None`` and keeps the same type.
    """
    text = f"{letter}  {title}" if letter else title
    axis.set_title(
        text, loc="left", fontsize=PANEL_TITLE_SIZE, fontweight="bold", color=INK, **kwargs
    )


def _count_text(number: int) -> str:
    """Write an integer as the figures print it: digit groups only from five digits on.

    A four-digit count stays as the prose prints it; a longer one is grouped in
    threes with thin spaces, never with commas.
    """
    return str(number) if abs(number) < 10_000 else f"{number:,}".replace(",", "\u2009")


def carrier_figure() -> Path:
    """Connect the carrier's labelled incidence with its Laplacian modes."""
    carrier, view = _carrier_view()
    flat = view[:, :2]
    figure, (left, right) = plt.subplots(1, 2, figsize=(10.2, 4.4))
    front_edges: set[tuple[int, int]] = set()
    for face in OPH_ORIENTED_FACES:
        polygon = view[list(face)]
        normal = np.cross(polygon[1] - polygon[0], polygon[2] - polygon[0])
        if normal @ polygon.mean(axis=0) < 0:
            normal = -normal
        if normal[2] <= 0:
            continue
        depth = normal[2] / np.linalg.norm(normal)
        left.fill(polygon[:, 0], polygon[:, 1], color=SKY, alpha=0.15 + 0.3 * depth, linewidth=0)
        front_edges.update(tuple(sorted((vertex, face[i - 1]))) for i, vertex in enumerate(face))
    for edge in carrier.edges:
        front = edge in front_edges
        x, y = flat[list(edge)].T
        left.plot(
            x,
            y,
            color=INK if front else GREY,
            lw=1.35 if front else 0.95,
            ls="-" if front else "--",
            zorder=3 if front else 2,
        )
    # Two-digit port numbers need the larger disc to stay inside it.
    left.scatter(
        flat[:, 0], flat[:, 1], s=300, color="white", edgecolor=INK, linewidth=1.25, zorder=4
    )
    for port, (x, y) in enumerate(flat):
        left.text(
            x,
            y,
            str(port),
            ha="center",
            va="center",
            fontsize=9.6,
            weight="bold",
            color=INK,
            zorder=5,
        )
    left.set_aspect("equal", adjustable="datalim")
    left.margins(0.10)
    left.set_axis_off()
    _panel_title(left, "A", "Icosahedral carrier")
    left.set_xlabel("")
    left.text(
        0.5,
        -0.035,
        f"{carrier.port_count} ports  ·  {carrier.seam_count} seams  ·  {carrier.face_count} faces",
        transform=left.transAxes,
        va="top",
        ha="center",
        color=INK,
    )

    marks, counts = np.unique(np.round(carrier.laplacian_spectrum(), 10), return_counts=True)
    lam1_value = carrier.spectral_gap()
    normalised = lam1_value / (2.0 * carrier.seam_count)
    for mark, count in zip(marks, counts, strict=True):
        first_mode = math.isclose(mark, lam1_value)
        color = VERMILLION if first_mode else BLUE
        right.vlines(mark, 0, count, color=color, linewidth=2.4)
        right.scatter(
            mark,
            count,
            marker="D" if first_mode else "o",
            color=color,
            edgecolor="white",
            linewidth=0.8,
            zorder=3,
            s=62,
        )
        right.annotate(
            f"{count} mode{'s' if count != 1 else ''}",
            (mark, count),
            textcoords="offset points",
            xytext=(0, 7),
            ha="center",
            fontsize=9.5,
            color=INK,
        )
    right.annotate(
        "",
        (0.0, 0.45),
        (lam1_value, 0.45),
        arrowprops={"arrowstyle": "<->", "color": VERMILLION, "lw": 1.25},
    )
    right.text(lam1_value / 2, 0.62, "first gap", color=VERMILLION, ha="center", fontsize=9.5)
    right.text(
        0.03,
        0.97,
        f"Normalised gap  {normalised:.6f}",
        transform=right.transAxes,
        va="top",
        fontsize=10.5,
        color=INK,
    )
    right.set_xticks(marks, ("0", r"$5-\sqrt{5}$", "6", r"$5+\sqrt{5}$"))
    right.set_yticks(range(int(counts.max()) + 1))
    right.set_xlabel("Laplacian eigenvalue")
    right.set_ylabel("Multiplicity")
    right.set_ylim(0, float(counts.max()) + 1.8)
    right.set_xlim(-0.85, float(marks.max()) + 0.85)
    _panel_title(right, "B", "Spectrum and first gap")

    return _save(
        figure,
        "fig_carrier.png",
        f"Panel A: the {carrier.port_count} labelled ports in the carrier's spectral embedding, "
        f"using foreground shading and dashed rear seams to show depth. The {carrier.seam_count} "
        f"seams bound {carrier.face_count} triangles. Each port meets {carrier.degree(0)} others. "
        "Panel B: the Laplacian spectrum, with the zero eigenvalue once, five minus root five "
        "three times, six five times and five plus root five three times. The first positive "
        f"mode is highlighted, and the normalised gap is {normalised:.6f}.",
    )


def _rotation(theta: float, phi: float) -> np.ndarray:
    about_x = np.array(
        [
            [1.0, 0.0, 0.0],
            [0.0, math.cos(theta), -math.sin(theta)],
            [0.0, math.sin(theta), math.cos(theta)],
        ]
    )
    about_y = np.array(
        [
            [math.cos(phi), 0.0, math.sin(phi)],
            [0.0, 1.0, 0.0],
            [-math.sin(phi), 0.0, math.cos(phi)],
        ]
    )
    return about_y @ about_x


def _edge_clearance(flat: np.ndarray, edges: np.ndarray) -> float:
    """The smallest distance from a port to an edge it does not belong to.

    Two edges that nearly coincide in the projection, or a port that sits on an
    edge, both drive this to zero, so maximising it picks a viewing angle with
    no doubled edges.
    """
    start = flat[edges[:, 0]]
    stop = flat[edges[:, 1]]
    direction = stop - start
    length_squared = np.einsum("ij,ij->i", direction, direction)
    if np.any(length_squared <= np.finfo(float).eps):
        return 0.0
    offset = flat[:, None, :] - start[None, :, :]
    fraction = np.clip(np.einsum("vej,ej->ve", offset, direction) / length_squared, 0.0, 1.0)
    nearest = start[None, :, :] + fraction[:, :, None] * direction[None, :, :]
    distance = np.linalg.norm(flat[:, None, :] - nearest, axis=2)
    own = (np.arange(flat.shape[0])[:, None] == edges[None, :, 0]) | (
        np.arange(flat.shape[0])[:, None] == edges[None, :, 1]
    )
    return float(np.min(np.where(own, np.inf, distance)))


def _clearest_view(points: np.ndarray, edges: np.ndarray) -> np.ndarray:
    """Rotate a solid to separate projected vertices from unrelated edges."""
    best_score = -1.0
    best_view = points
    for theta in np.linspace(0.0, math.pi, 36, endpoint=False):
        for phi in np.linspace(0.0, math.pi, 18, endpoint=False):
            view = points @ _rotation(theta, phi).T
            score = _edge_clearance(view[:, :2], edges)
            if score > best_score:
                best_score = score
                best_view = view
    return best_view


def _carrier_view() -> tuple[IcosahedralCarrier, np.ndarray]:
    """Return the carrier and its rotated spectral embedding, including depth."""
    carrier = icosahedral_carrier()
    eigenvalues, eigenvectors = np.linalg.eigh(carrier.laplacian())
    lam1 = 5.0 - math.sqrt(5.0)
    columns = [index for index, value in enumerate(eigenvalues) if abs(value - lam1) < 1e-9]
    if len(columns) != 3:
        raise RuntimeError(f"expected a three-dimensional lambda_1 eigenspace, got {len(columns)}")
    points = eigenvectors[:, columns] * math.sqrt(carrier.port_count)
    return carrier, _clearest_view(points, np.array(carrier.edges))


def _projected_carrier() -> tuple[IcosahedralCarrier, np.ndarray]:
    """Return the carrier and its planar spectral projection."""
    carrier, view = _carrier_view()
    return carrier, view[:, :2]


#: The fixed status vocabulary, in the order the figures list it.
STATUS_ORDER = ("exact", "exact-on-domain", "obstructed", "not-reproduced")


RegistryPiece = tuple[str, str, list[str], bool]  # kind, status, keys, continued

# Row heights of the registry table in units of one key row.
_KIND_ROW, _STATUS_ROW, _BLOCK_PAD, _KIND_GAP = 1.2, 1.08, 0.2, 0.5


def _flow_registry(
    order: tuple[tuple[str, str, list[str]], ...],
    capacity: float,
    *,
    smallest: int = 4,
) -> list[list[RegistryPiece]] | None:
    """Flow status blocks down columns of ``capacity`` rows, splitting a block if it must.

    A block continues at the top of the next column, with a continued kind and
    status row, only when both parts keep at least ``smallest`` keys.
    """
    columns: list[list[RegistryPiece]] = [[]]
    used = 0.0
    for kind, status, keys in order:
        remaining, continued = list(keys), False
        while remaining:
            column = columns[-1]
            opens = not column or column[-1][0] != kind
            overhead = (_KIND_GAP if column and opens else 0.0) + (_KIND_ROW if opens else 0.0)
            overhead += _STATUS_ROW + _BLOCK_PAD
            room = math.floor(capacity - used - overhead + 1e-9)
            if room >= len(remaining):
                column.append((kind, status, remaining, continued))
                used += overhead + len(remaining)
                remaining = []
            elif room >= smallest and len(remaining) - room >= smallest or not column and room >= 1:
                column.append((kind, status, remaining[:room], continued))
                remaining, continued = remaining[room:], True
                columns.append([])
                used = 0.0
            elif column:
                columns.append([])
                used = 0.0
            else:
                return None
    return columns


def _registry_column_height(column: list[RegistryPiece]) -> float:
    """Rows used by one column of the registry table."""
    total = 0.0
    for position, (kind, _status, keys, _continued) in enumerate(column):
        if not position or column[position - 1][0] != kind:
            total += _KIND_ROW + (_KIND_GAP if position else 0.0)
        total += _STATUS_ROW + len(keys) + _BLOCK_PAD
    return total


def _registry_columns(
    blocks: list[tuple[str, str, list[str]]],
    count: int = 3,
    footer: float = 1.9,
) -> list[list[RegistryPiece]]:
    """Pack the kind-and-status blocks into ``count`` balanced columns.

    Every block order is tried at every column height, and the layout with the
    least height wins, counting a split block as one extra row and the total
    line as extra height when no column has room beneath its keys. Ties keep the
    registry's kind-then-status order.
    """
    rows = sum(len(keys) for _, _, keys in blocks)
    lowest = rows / count
    highest = max(len(keys) for _, _, keys in blocks) + _KIND_ROW + _STATUS_ROW + _BLOCK_PAD
    best: tuple[float, tuple[int, ...]] | None = None
    chosen: list[list[RegistryPiece]] = []
    for order in itertools.permutations(range(len(blocks))):
        capacity = lowest
        while capacity <= highest + 1e-9:
            columns = _flow_registry(tuple(blocks[index] for index in order), capacity)
            if columns is not None and len(columns) <= count:
                heights = [_registry_column_height(column) for column in columns]
                table = max(heights)
                room = len(columns) < count or table - min(heights) >= footer
                splits = sum(piece[3] for column in columns for piece in column)
                score = (round(table + (0.0 if room else footer) + splits, 6), order)
                if best is None or score < best:
                    best, chosen = score, columns
                break
            capacity += 0.25
    return chosen


def registry_figure() -> Path:
    """List all registry keys under kind headings, one block per status."""
    blocks = []
    for kind in KINDS:
        entries = [entry for entry in CORRESPONDENCES if entry.kind == kind]
        statuses = sorted({entry.status for entry in entries}, key=STATUS_ORDER.index)
        for status in statuses:
            keys = sorted(entry.key for entry in entries if entry.status == status)
            blocks.append((kind, status, keys))
    columns = _registry_columns(blocks)
    kind_counts = Counter(entry.kind for entry in CORRESPONDENCES)
    status_counts = Counter((entry.kind, entry.status) for entry in CORRESPONDENCES)

    # Lay the table out in inches, so the row pitch follows the type size and
    # rows of monospaced keys cannot touch.
    size, pitch = 9.0, 9.0 / 72
    char = 0.602 * 10.0 / 72  # column measure allows space around the smaller keys
    marker_room, gap = 0.24, 0.30
    widths = [
        marker_room + char * (1 + max(len(key) for piece in column for key in piece[2]))
        for column in columns
    ]
    lefts = np.cumsum([0.0, *[width + gap for width in widths[:-1]]])
    width = float(lefts[-1] + widths[-1])
    heights = [_registry_column_height(column) * pitch for column in columns]
    table = max(heights)
    # The total sits beneath the shortest column, or beneath the table when no
    # column has room for it.
    spare = min(range(len(columns)), key=lambda index: heights[index])
    inset = table - heights[spare] >= 1.9 * pitch
    height = table + (0.05 if inset else 0.32)
    figure, axis = plt.subplots(figsize=(width + 0.1, height + 0.1))
    figure.subplots_adjust(left=0, right=1, bottom=0, top=1)
    axis.set_axis_off()
    axis.set_xlim(-0.05, width + 0.05)
    axis.set_ylim(height + 0.05, -0.05)

    # A kind heading spans every adjacent column that opens with that kind.
    heading_rows: dict[tuple[int, str], tuple[float, bool]] = {}
    for index, column in enumerate(columns):
        y = 0.0
        left, right = lefts[index], lefts[index] + widths[index]
        for position, (kind, status, keys, continued) in enumerate(column):
            colour = KIND_COLOURS[kind]
            marker = STATUS_MARKERS.get(status, "D")
            if not position or column[position - 1][0] != kind:
                y += _KIND_GAP * pitch if position else 0.0
                heading_rows[(index, kind)] = (y, continued)
                y += _KIND_ROW * pitch
            status_row = _STATUS_ROW * pitch
            axis.add_patch(
                matplotlib.patches.Rectangle(
                    (left, y),
                    widths[index],
                    status_row + (len(keys) + _BLOCK_PAD) * pitch,
                    facecolor=colour,
                    alpha=0.07,
                    linewidth=0,
                )
            )
            centre = y + 0.5 * status_row
            axis.scatter(
                left + 0.10,
                centre,
                marker=marker,
                s=34,
                facecolor="white",
                edgecolor=INK,
                linewidth=1.0,
                zorder=3,
            )
            label = (
                f"{status}, continued"
                if continued
                else f"{status}  ·  {status_counts[(kind, status)]}"
            )
            axis.text(
                left + marker_room,
                centre,
                label,
                va="center",
                fontsize=size,
                style="italic",
                color=INK,
            )
            y += status_row
            axis.hlines(y, left, right, color=colour, linewidth=0.9, alpha=0.7)
            # Short bands help the eye track long blocks of fixed-width identifiers.
            for first in range(5, len(keys), 10):
                count = min(5, len(keys) - first)
                axis.add_patch(
                    plt.Rectangle(
                        (left, y + first * pitch),
                        right - left,
                        count * pitch,
                        facecolor=INK,
                        alpha=0.045,
                        lw=0,
                    )
                )
            for row, key in enumerate(keys):
                centre = y + (row + 0.62) * pitch
                axis.scatter(
                    left + 0.10,
                    centre,
                    marker=marker,
                    s=30,
                    color=colour,
                    edgecolor=INK,
                    linewidth=0.45,
                    zorder=3,
                )
                axis.text(
                    left + marker_room,
                    centre,
                    key,
                    va="center",
                    fontsize=size,
                    family="monospace",
                    color=INK,
                )
            y += (len(keys) + _BLOCK_PAD) * pitch
    for (index, kind), (y, continued) in sorted(heading_rows.items()):
        if index and heading_rows.get((index - 1, kind), (None,))[0] == y == 0.0:
            continue  # drawn by the column to the left
        span = index
        while heading_rows.get((span + 1, kind), (None,))[0] == y == 0.0:
            span += 1
        right = lefts[span] + widths[span]
        axis.add_patch(
            matplotlib.patches.Rectangle(
                (lefts[index], y),
                right - lefts[index],
                (_KIND_ROW - 0.12) * pitch,
                facecolor=KIND_COLOURS[kind],
                alpha=0.22,
                linewidth=0,
            )
        )
        middle = y + 0.5 * (_KIND_ROW - 0.12) * pitch
        axis.text(
            lefts[index] + 0.06,
            middle,
            f"{display_kind(kind).capitalize()}, continued"
            if continued
            else display_kind(kind).capitalize(),
            weight="bold",
            va="center",
            color=INK,
            fontsize=size + 1,
        )
        if not continued:
            axis.text(
                right - 0.06,
                middle,
                str(kind_counts[kind]),
                weight="bold",
                va="center",
                ha="right",
                color=INK,
                fontsize=size + 1,
            )
    total_text = f"{len(CORRESPONDENCES)} executable comparisons"
    if inset:
        axis.text(
            lefts[spare],
            heights[spare] + 0.95 * pitch,
            total_text,
            va="center",
            weight="bold",
            color=INK,
            fontsize=size + 1,
        )
    else:
        axis.text(
            0.0, height - 0.11, total_text, va="center", weight="bold", color=INK, fontsize=size + 1
        )
    layout = "; ".join(
        ", then ".join(
            f"{display_kind(kind)} {status}{' continued' if continued else ''} ({len(keys)})"
            for kind, status, keys, continued in column
        )
        for column in columns
    )
    return _save(
        figure,
        "fig_registry.png",
        f"The {len(CORRESPONDENCES)} correspondences listed by registry key under shaded kind "
        f"headings: {_counted(kind_counts['isomorphism'], 'identification', 'identifications')}, "
        f"{_counted(kind_counts['disagreement'], 'disagreement', 'disagreements')} and "
        f"{_counted(kind_counts['complementarity'], 'complementarity', 'complementarities')}. "
        f"Within a kind the keys form one block per status, and a long block continues at the "
        f"top of the next column. The {len(columns)} columns hold, from left to right: {layout}. "
        "Every key carries a marker for its status, shown again in the status row that heads "
        "its block: a circle for exact, a square for exact-on-domain, and a cross for "
        "obstructed.",
        tight=False,
    )


def descent_figure() -> Path:
    """Show how often energy changes and where one unit can move at fixed energy."""
    census = controls.gated_descent_census()
    excursion = controls.mismatch_one_excursion(steps=6)
    figure, (left, right) = plt.subplots(1, 2, figsize=(10.7, 3.8))
    labels = ("Strict descent", "Zero descent", "No-op")
    values = [census["strict"], census["zero"], census["noop"]]
    total = sum(values)
    bars = left.barh(
        labels, values, color=[GREEN, ORANGE, "white"], height=0.54, edgecolor=INK, linewidth=0.8
    )
    for bar, hatch in zip(bars, ("", "//", ".."), strict=True):
        bar.set_hatch(hatch)
    for bar, value in zip(bars, values):
        left.annotate(
            f"{_count_text(value)}  ({value / total:.1%})",
            (value, bar.get_y() + bar.get_height() / 2),
            textcoords="offset points",
            xytext=(7, 0),
            va="center",
            fontsize=10,
            color=INK,
        )
    left.invert_yaxis()
    left.set_axisbelow(True)
    left.grid(False, axis="y")
    left.set_xlim(0, max(values) * 1.42)
    left.set_xlabel("Fair-coin repair attempts (count)")
    _panel_title(left, "A", f"{_count_text(total)} attempts on the load shell")

    ports = [state.index(1) for state in excursion]
    steps = np.arange(len(ports))
    energy = 0.5 * sum(value * value for value in excursion[0])
    right.plot(steps, ports, color=BLUE, linestyle=":", linewidth=1.55, zorder=2)
    right.scatter(steps, ports, s=58, color=BLUE, edgecolor="white", linewidth=1.1, zorder=3)
    right.set_xticks(steps)
    right.set_xlim(-0.35, len(steps) - 0.65)
    right.set_yticks(sorted(set(ports)))
    right.set_ylim(min(ports) - 0.55, max(ports) + 0.55)
    right.set_xlabel("Repair step")
    right.set_ylabel("Occupied port")
    _panel_title(right, "B", f"One unit moves at fixed energy {energy:g}")
    return _save(
        figure,
        "fig_descent.png",
        f"Panel A: counts and percentages for {values[0]} strict descents, {values[1]} zero "
        f"descents and {values[2]} no-ops, drawn as solid, striped and dotted bars, respectively, "
        f"out of {total} fair-coin repair attempts on the load "
        f"shell. Panel B: discrete steps of "
        f"a one-unit excursion visit ports {_enumerated(ports)} in order. Dotted segments "
        f"guide the eye between consecutive steps. The load energy remains {energy:g}.",
    )


def dstability_figure() -> Path:
    """Eigenvalue loci and the sign of the third Routh entry."""
    values = as_dict()
    samples = controls.D_STABILITY_SAMPLES
    onset = float(values["d_stability.routh_onset"])
    k4_third = float(controls.routh_first_column(4.0)[2])
    figure, (left, right) = plt.subplots(1, 2, figsize=(10.4, 4.1), width_ratios=(1.15, 1))
    spectra = {k: controls.d_stability_eigenvalues(k) for k in samples}
    reals = np.concatenate([spectra[k].real for k in samples])
    imag_max = max(float(np.abs(spectrum.imag).max()) for spectrum in spectra.values())
    x_limit = max(0.5, 2 * float(reals.max()))
    left.axvspan(0, x_limit, color=VERMILLION, alpha=0.08, linewidth=0)
    left.text(
        0.96,
        0.96,
        "Unstable side",
        transform=left.transAxes,
        ha="right",
        va="top",
        fontsize=10,
        color=VERMILLION,
    )
    cmap = plt.get_cmap("viridis")
    handles = []
    markers = ("o", "s", "^", "D", "v")
    for k, position, marker in zip(
        samples, np.linspace(0.14, 0.84, len(samples)), markers, strict=True
    ):
        colour = cmap(position)
        eigenvalues = spectra[k]
        stable = eigenvalues.real <= 1e-9
        left.scatter(
            eigenvalues.real[stable],
            eigenvalues.imag[stable],
            s=62,
            marker=marker,
            color=colour,
            edgecolor=INK,
            linewidth=0.7,
            zorder=3,
        )
        left.scatter(
            eigenvalues.real[~stable],
            eigenvalues.imag[~stable],
            s=85,
            marker="X",
            color=colour,
            edgecolor=INK,
            linewidth=0.9,
            zorder=3,
        )
        handles.append(
            plt.Line2D(
                [],
                [],
                marker=marker,
                linestyle="",
                color=colour,
                markeredgecolor=INK,
                markersize=7,
                label=f"{k:g}",
            )
        )
    handles.append(
        plt.Line2D(
            [],
            [],
            marker="X",
            linestyle="",
            color="white",
            markeredgecolor=INK,
            markersize=8,
            label="unstable",
        )
    )
    left.axvline(0.0, color=BLACK, linewidth=1.0, linestyle="--")
    left.set_xscale("symlog", linthresh=0.25)
    left.set_xlim(float(reals.min()) * 1.35, x_limit)
    left.set_ylim(-imag_max * 1.14, imag_max * 1.30)
    left.set_xticks([-6, -2, -0.5, 0, 0.25, 0.5])
    left.set_xticklabels(["−6", "−2", "−0.5", "0", "0.25", "0.5"])
    left.set_xlabel("Real part (symlog scale)")
    left.set_ylabel("Imaginary part")
    _panel_title(left, "A", r"Eigenvalues of $D_kA$")
    left.legend(
        handles=handles,
        loc="upper center",
        bbox_to_anchor=(0.5, -0.24),
        ncol=len(handles),
        title=r"Sampled couplings $k$",
        fontsize=10,
        title_fontsize=10.5,
        handletextpad=0.25,
        columnspacing=0.65,
    )

    grid = np.linspace(0.05, max(samples), 400)
    third = np.array([controls.routh_first_column(k)[2] for k in grid])
    right.fill_between(grid, 0, third, where=third >= 0, color=BLUE, alpha=0.12)
    right.fill_between(grid, 0, third, where=third <= 0, color=VERMILLION, alpha=0.12)
    right.plot(grid, third, color=INK, linewidth=2.0)
    right.axhline(0.0, color=BLACK, linewidth=0.9)
    right.axvline(onset, color=VERMILLION, linestyle="--", linewidth=1.1)
    right.annotate(
        r"$k = \sqrt{10}$",
        xy=(onset, 0.0),
        xytext=(onset + 0.3, 4),
        fontsize=10.5,
        color=VERMILLION,
        arrowprops={"arrowstyle": "->", "color": VERMILLION, "lw": 1.0},
    )
    right.scatter([4.0], [k4_third], color=VERMILLION, zorder=3, s=40)
    right.annotate(
        f"$k=4$ gives ${k4_third:g}$".replace("-", "−"),
        xy=(4.0, k4_third),
        xytext=(4.3, 1.35),
        fontsize=10,
        color=VERMILLION,
        arrowprops={"arrowstyle": "->", "color": VERMILLION, "lw": 1.0},
    )
    right.set_xlabel("Coupling $k$")
    right.set_ylabel("Third Routh entry")
    right.set_ylim(float(third.min()) * 1.12, float(third.max()) * 1.10)
    _panel_title(right, "B", "The third Routh entry changes sign")
    return _save(
        figure,
        "fig_dstability.png",
        "Two panels. Panel A: the eigenvalues of D sub k times A in the complex plane for "
        f"{len(samples)} couplings. The real axis uses a symmetric log scale to open the region "
        "near zero. Couplings use distinct colours and marker shapes on the stable side. The positive-real-part samples use "
        "cross markers on the shaded side. "
        "Panel B: the third Routh entry, twice the quantity ten minus k squared divided by "
        "the quantity k plus two, against the "
        f"coupling, crossing zero at {format_value(values['d_stability.routh_onset'])} and equal "
        f"to {format_value(values['d_stability.routh_k4_third'])} at k equal to four.",
    )


def mediator_figure() -> Path:
    """Compare the mediator feasibility threshold with an independent reduction control."""
    bound = as_dict()
    threshold = float(bound["mediator.threshold"])
    below = float(bound["mediator.epsilon_below"])
    margin_below = float(bound["mediator.margin_below"])
    figure, (left, right) = plt.subplots(1, 2, figsize=(10.6, 3.7))
    grid = np.linspace(0.0, 1.0, 200)
    margins = [controls.mediator_pairwise_margin(value) for value in grid]
    left.axvspan(0.0, threshold, color=VERMILLION, alpha=0.10, lw=0)
    left.axvspan(threshold, float(grid[-1]), color=GREEN, alpha=0.085, lw=0)
    left.text(
        0.025,
        0.95,
        "Pairwise form\nfails",
        transform=left.transAxes,
        va="top",
        fontsize=10,
        color=VERMILLION,
    )
    left.text(
        0.975,
        0.08,
        "Pairwise form\nexists",
        transform=left.transAxes,
        ha="right",
        fontsize=10,
        color=INK,
    )
    left.plot(grid, margins, color=BLUE, linewidth=2.0)
    left.axhline(0.0, color=BLACK, linewidth=0.9)
    left.axvline(threshold, color=VERMILLION, linestyle="--", linewidth=1.0)
    left.scatter(
        [below, threshold],
        [margin_below, 0.0],
        color=VERMILLION,
        edgecolor="white",
        linewidth=0.9,
        s=65,
        zorder=3,
    )
    fraction = Fraction(threshold).limit_denominator(100)
    left.annotate(
        f"$\\varepsilon={fraction}$",
        xy=(threshold, 0.0),
        xytext=(threshold + 0.1, -0.64),
        fontsize=10.5,
        color=VERMILLION,
        arrowprops={"arrowstyle": "->", "color": VERMILLION, "lw": 1.0},
    )
    left.annotate(
        f"$\\varepsilon={below:g}$\nmargin {margin_below:.1f}".replace("-", "−"),
        xy=(below, margin_below),
        xytext=(0.035, 0.75),
        fontsize=10,
        color=VERMILLION,
        arrowprops={"arrowstyle": "->", "color": VERMILLION, "lw": 1.0},
    )
    left.set_xlim(0, float(grid[-1]))
    left.set_xlabel(r"Mediator coupling $\varepsilon$")
    left.set_ylabel(r"Pairwise margin $3\varepsilon-1$")
    _panel_title(left, "A", "Mediator feasibility")

    reduction = controls.reduction_control()
    first = reduction["first_after"]
    second = reduction["second_after"]
    floor = reduction["worst_case_error_lower_bound"]
    midpoint = (first + second) / 2
    right.axhline(0, color=GREY, linewidth=1)
    for value, history, color in (
        (first, "First history", BLUE),
        (second, "Second history", VERMILLION),
    ):
        right.scatter(
            value, 0, s=110, marker="o", color=color, edgecolor="white", linewidth=1.0, zorder=3
        )
        right.text(value, -0.18, history, color=color, ha="center", fontsize=10, weight="bold")
        right.annotate(
            "",
            (value, 0.35),
            (midpoint, 0.35),
            arrowprops={"arrowstyle": "|-|", "color": color, "lw": 1.2},
        )
        right.text(
            (midpoint + value) / 2, 0.43, f"Error {floor:g}", ha="center", fontsize=10, color=color
        )
    right.scatter(
        midpoint, 0, s=110, marker="D", facecolor="white", edgecolor=INK, linewidth=1.3, zorder=3
    )
    right.text(midpoint, -0.18, "Shared prediction", ha="center", color=INK, fontsize=10)
    right.text(
        midpoint,
        0.75,
        f"True responses are {reduction['response_distance']:g} apart",
        ha="center",
        color=INK,
        fontsize=10.5,
    )
    margin = 0.22 * reduction["response_distance"]
    right.set_xlim(min(first, second) - margin, max(first, second) + margin)
    right.set_ylim(-0.4, 1)
    right.set_xticks([second, midpoint, first])
    right.set_yticks([])
    right.spines["left"].set_visible(False)
    right.grid(False)
    right.set_xlabel("Response to the same intervention")
    _panel_title(right, "B", "Two histories share one observation")
    return _save(
        figure,
        "fig_mediator.png",
        "Two panels. Panel A: the pairwise margin three epsilon minus one against epsilon, crossing "
        f"zero at the threshold {fraction}, with the point at epsilon equal to {below:g} marked at "
        f"{margin_below:.1f}. Panel B: a number line for the separate reduction control. Two "
        f"histories share an observation and produce responses {first:g} and {second:g} to the "
        f"same intervention. The best shared prediction lies at their midpoint and still "
        f"incurs absolute error {floor:g} on both histories.",
    )


def blanket_figure() -> Path:
    """The drift that a stationary law does not fix, and free entropy production."""
    bound = as_dict()
    q = float(bound["blanket.q"])
    drift = controls.blanket_dynamics_check(q)
    figure, (left, right) = plt.subplots(1, 2, figsize=(10.7, 3.85))
    names = ("Exterior", "Blanket", "Internal")
    values = [
        float(drift["mu_drift_external"]),
        float(drift["mu_drift_blanket"]),
        float(drift["mu_drift_internal"]),
    ]
    for index, value in enumerate(values):
        exterior = index == 0
        color = VERMILLION if exterior else BLUE
        left.hlines(index, 0, value, color=color, linewidth=2.4)
        left.scatter(
            value,
            index,
            s=76,
            color=color,
            marker="D" if exterior else "o",
            edgecolor="white",
            linewidth=0.8,
            zorder=3,
        )
        left.annotate(
            f"{value:+g}".replace("-", "−"),
            (value, index),
            textcoords="offset points",
            xytext=(7 if value >= 0 else -7, 0),
            ha="left" if value >= 0 else "right",
            va="center",
            fontsize=10.5,
            color=INK,
        )
    left.axvline(0.0, color=BLACK, linewidth=0.9)
    span = max(values) - min(values)
    left.set_xlim(min(values) - 0.30 * span, max(values) + 0.30 * span)
    left.set_yticks(range(len(names)), names)
    left.set_ylim(2.55, -0.65)
    left.grid(False, axis="y")
    left.set_xlabel(f"Coefficient in internal drift at $q={q:g}$")
    _panel_title(left, "A", "The exterior drives the interior")

    marks = [float(q) for q in bound["solenoidal.q_grid"]]
    grid = np.linspace(min(marks), max(marks), 200)
    production = [controls.solenoidal_check(value)["entropy_production"] for value in grid]
    right.fill_between(grid, 0, production, color=BLUE, alpha=0.12, linewidth=0)
    right.plot(grid, production, color=BLUE, linewidth=2.0)
    marked = [controls.solenoidal_check(value)["entropy_production"] for value in marks]
    right.scatter(
        marks,
        marked,
        marker="D",
        color=VERMILLION,
        edgecolor="white",
        linewidth=0.8,
        zorder=3,
        s=60,
    )
    for value, height in zip(marks, marked, strict=True):
        right.annotate(
            f"{height:.3g}",
            (value, height),
            textcoords="offset points",
            xytext=(-7, 8),
            ha="right",
            fontsize=10.5,
            color=VERMILLION,
        )
    right.set_xlim(-0.075 * max(marks), 1.14 * max(marks))
    right.set_ylim(-0.04 * max(marked), 1.13 * max(marked))
    right.set_xlabel("Solenoidal parameter $q$")
    right.set_ylabel(r"Entropy production $2q^2$")
    _panel_title(right, "B", "Entropy production varies at fixed density")
    return _save(
        figure,
        "fig_blanket.png",
        f"Panel A: three signed coefficients of the internal drift at q equal to "
        f"{format_value(bound['blanket.q'])}, namely {_enumerated(bound['blanket.drift'])}, "
        "in exterior, blanket and internal order. A diamond marks the direct exterior "
        "coefficient while the stationary law gives conditional independence of exterior "
        "and interior. Panel B: entropy production against the solenoidal parameter q, "
        "rising as two q squared, with the marked values "
        f"{_enumerated(bound['solenoidal.entropy_production'])} at q equal to "
        f"{_enumerated(bound['solenoidal.q_grid'])}.",
    )


def orbit_figure() -> Path:
    """The relaxation orbit and its radius against time."""
    samples, sample_dt = controls.two_node_relaxation_trajectory()
    radius = np.linalg.norm(samples, axis=1)
    measured = controls.two_node_relaxation_orbit()
    r_min = float(measured["min_radius"])
    r_max = float(measured["max_radius"])
    period = float(measured["period"])
    window = 5.0 * period
    sync = controls.two_node_sync_orbit(steps=math.ceil(window))
    sync_radius = np.linalg.norm(sync, axis=1)
    sync_floor = controls.two_node_orbit_min_radius()

    figure = plt.figure(figsize=(10.5, 5.0))
    grid = figure.add_gridspec(2, 2, width_ratios=(1.0, 1.35))
    left = figure.add_subplot(grid[:, 0])
    top = figure.add_subplot(grid[0, 1])
    bottom = figure.add_subplot(grid[1, 1])

    theta = np.linspace(0.0, 2.0 * math.pi, 400)
    for bound, fill, style in (
        (r_max, matplotlib.colors.to_rgba(SKY, 0.18), "--"),
        (r_min, left.get_facecolor(), "-"),
    ):
        left.fill(bound * np.cos(theta), bound * np.sin(theta), color=fill, lw=0, zorder=1)
        left.plot(
            bound * np.cos(theta),
            bound * np.sin(theta),
            color=GREY,
            linestyle=style,
            linewidth=1.1,
            zorder=2,
        )
    left.plot(samples[:, 0], samples[:, 1], color=BLUE, linewidth=1.8, zorder=3)
    arrow_step = round(0.025 * period / sample_dt)
    left.annotate(
        "",
        xy=samples[2 * arrow_step],
        xytext=samples[arrow_step],
        arrowprops={"arrowstyle": "-|>", "color": BLUE, "lw": 1.6},
        zorder=4,
    )
    left.scatter([0.0], [0.0], color=VERMILLION, s=67, marker="X", zorder=4)
    left.annotate(
        "Unstable\nfixed point",
        xy=(0.0, 0.0),
        xytext=(0.0, -0.33),
        ha="center",
        va="top",
        fontsize=10.5,
        color=VERMILLION,
        arrowprops={"arrowstyle": "-", "color": VERMILLION, "lw": 1.1, "shrinkB": 5},
    )
    left.set_aspect("equal")
    left.set_xlim(-1.17 * r_max, 1.17 * r_max)
    left.set_ylim(-1.17 * r_max, 1.17 * r_max)
    left.set_xlabel("x")
    left.set_ylabel("y")
    _panel_title(left, "A", "Relaxation orbit in the phase plane")

    times = np.arange(radius.size) * sample_dt
    keep = times <= window
    top.axhspan(r_min, r_max, color=SKY, alpha=0.18, lw=0)
    top.plot(times[keep], radius[keep], color=BLUE, linewidth=1.65)
    top.axhline(r_min, color=GREY, linewidth=0.9)
    top.axhline(r_max, color=GREY, linestyle="--", linewidth=0.9)
    arrow_y = r_min - 0.085
    top.annotate(
        "",
        xy=(period, arrow_y),
        xytext=(0.0, arrow_y),
        arrowprops={"arrowstyle": "|-|", "color": INK, "lw": 1.1, "shrinkA": 0, "shrinkB": 0},
    )
    top.text(
        period * 1.12,
        arrow_y,
        f"Full phase-plane return ≈ {period:.3f}",
        va="center",
        fontsize=10,
        color=INK,
    )
    top.set_xlim(0.0, window)
    top.set_ylim(r_min - 0.16, r_max + 0.08)
    top.set_yticks([r_min, r_max], [f"{r_min:.3f}", f"{r_max:.3f}"])
    top.set_xlabel("Continuous time $t$")
    top.set_ylabel("Radius")
    _panel_title(top, "B", "Continuous relaxation radius")

    steps = np.arange(sync_radius.size)
    show = steps <= window
    bottom.plot(
        steps[show],
        sync_radius[show],
        color=VERMILLION,
        marker="s",
        markersize=4.4,
        linestyle=":",
        linewidth=1.0,
        markeredgecolor=INK,
        markeredgewidth=0.4,
    )
    bottom.axhline(sync_floor, color=GREY, linestyle="--", linewidth=1.0)
    bottom.set_xlim(-0.5, window + 0.5)
    bottom.set_xlabel("Discrete iteration $n$")
    bottom.set_ylabel("Radius")
    _panel_title(bottom, "C", "Synchronous map radius")
    bottom.text(
        0.98,
        0.21,
        f"Post-transient floor {sync_floor:g}",
        transform=bottom.transAxes,
        ha="right",
        color=INK,
        fontsize=10,
    )
    return _save(
        figure,
        "fig_orbit.png",
        "Three panels. Panel A, left: the sampled continuous relaxation traces a loop around "
        "the marked "
        "unstable fixed point at the origin. An arrow shows the direction of time. The shaded "
        "annulus for the sampled radii "
        f"ranges from radius {r_min:.4f} to {r_max:.4f}. Panel B, top right: the continuous "
        "relaxation "
        f"radius over five full phase-plane periods, with a return-time estimate of {period:.3f} "
        "marked. The radius oscillates several times within each return. Panel C, bottom "
        f"right: samples of the synchronous clipped map by discrete iteration, showing a radius "
        f"floor of {sync_floor:g} after the transient.",
    )


def _plot_tetravolumes(
    axis: plt.Axes, volumes: dict[str, Fraction], *, icosahedron: float | None = None
) -> None:
    """Plot tetravolumes by position on a positive logarithmic axis."""
    entries = [
        (name.replace("_", " "), float(volume), str(volume), "o", BLUE)
        for name, volume in volumes.items()
    ]
    if icosahedron is not None:
        entries.append(
            ("carrier icosahedron", icosahedron, f"≈ {icosahedron:.4f}", "D", VERMILLION)
        )
    entries.sort(key=lambda entry: entry[1])
    for row, (_, value, label, marker, colour) in enumerate(entries):
        axis.axhline(row, color=GREY, linewidth=0.55, alpha=0.22, zorder=0)
        axis.scatter(
            value,
            row,
            s=60,
            marker=marker,
            color=colour,
            edgecolor="white",
            linewidth=0.65,
            zorder=3,
        )
        axis.annotate(
            label,
            (value, row),
            textcoords="offset points",
            xytext=(8, 0),
            va="center",
            color=INK,
            fontsize=10,
        )
    axis.set_xscale("log")
    axis.set_xlim(0.75, max(entry[1] for entry in entries) * 1.8)
    axis.set_yticks(range(len(entries)), [entry[0] for entry in entries], fontsize=10)
    axis.set_ylim(len(entries) - 0.35, -0.65)
    axis.set_xticks((1, 3, 10, 30, 100), ("1", "3", "10", "30", "100"))
    axis.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    axis.grid(False)
    axis.tick_params(axis="y", length=0)
    axis.spines["left"].set_visible(False)
    axis.set_xlabel("Tetravolume (log scale)")


def ivm_figure() -> Path:
    """IVM shell sizes and tetravolume ratios."""
    shells = list(range(0, 9))
    counts = [lattice.shell_count(index) for index in shells]
    cumulative = [lattice.cumulative_count(index) for index in shells]

    figure, (left, right) = plt.subplots(
        1, 2, figsize=(10.4, 4.15), gridspec_kw={"width_ratios": (1.6, 1.0)}
    )
    colours = [BLUE] * len(shells)
    colours[1] = VERMILLION
    bars = left.bar(shells, counts, color=colours, width=0.68, zorder=2)
    for bar, value in zip(bars, counts):
        left.annotate(
            str(value),
            (bar.get_x() + bar.get_width() / 2, value),
            textcoords="offset points",
            xytext=(0, 3),
            ha="center",
            fontsize=10,
            color=INK,
        )
    left.set_xticks(shells, [f"{k}\n{_count_text(total)}" for k, total in zip(shells, cumulative)])
    left.set_xlabel("Shell $k$ and cumulative sites through $k$")
    left.set_ylabel("Sites in shell")
    _panel_title(left, "A", r"Coordination shells  ·  $10k^2+2$ for $k\geq 1$")
    left.set_ylim(0, max(counts) * 1.16)
    left.grid(False, axis="x")
    left.annotate(
        f"{counts[1]} nearest neighbours",
        xy=(1, counts[1]),
        xytext=(0.03, 0.44),
        textcoords="axes fraction",
        color=INK,
        fontsize=10,
        arrowprops={"arrowstyle": "-", "color": VERMILLION, "linewidth": 0.9, "shrinkB": 14},
    )

    _plot_tetravolumes(right, geometry.derived_volume_ratios())
    _panel_title(right, "B", "Tetravolumes of IVM solids")
    return _save(
        figure,
        "fig_ivm.png",
        "Two panels. Panel A: the site count of each IVM shell, ten k squared plus two for "
        "shells "
        "one onward, as bars for shells zero to eight, with the cumulative count printed under "
        "each shell number. The first shell is highlighted as the twelve nearest neighbours. "
        "Panel B: tetravolume "
        "ratios as dots on a logarithmic scale, with the tetrahedron at one, the cube at three, the "
        "octahedron at four, the rhombic dodecahedron at six, the cuboctahedron at twenty and "
        "the truncated octahedron at ninety-six.",
    )


def subdivision_figure() -> Path:
    """The same quadratic sequence in three places."""
    frequencies = tuple(range(1, 7))
    vertices = [lattice.geodesic_vertex_count(value) for value in frequencies]
    faces = [lattice.geodesic_face_count(value) for value in frequencies]
    if (
        vertices != [lattice.goldberg_face_count(value) for value in frequencies]
        or vertices != [lattice.shell_count(value) for value in frequencies]
        or faces != [lattice.goldberg_vertex_count(value) for value in frequencies]
    ):
        raise ValueError("the plotted subdivision counts must coincide within each family")

    figure, axis = plt.subplots(figsize=(9.0, 4.15))
    for counts, marker, colour, style, offset, label in (
        (faces, "s", VERMILLION, "--", 9, r"$20f^2$   Geodesic faces = Goldberg vertices"),
        (
            vertices,
            "o",
            BLUE,
            "-",
            -13,
            r"$10f^2+2$   Geodesic vertices = Goldberg faces = IVM shell sites",
        ),
    ):
        # The labels identify both first endpoints where the markers would overlap.
        axis.plot(
            frequencies,
            counts,
            style,
            marker=marker,
            markersize=7,
            color=colour,
            markevery=slice(1, None),
            linewidth=1.9,
            markeredgecolor="white",
            label=label,
            zorder=3,
        )
        for value, count in zip(frequencies, counts):
            axis.annotate(
                str(count),
                (value, count),
                textcoords="offset points",
                xytext=(0, offset),
                ha="center",
                fontsize=10,
                color=INK,
            )
    axis.set_xticks(frequencies)
    axis.set_xlim(0.63, 6.37)
    axis.set_ylim(-62, max(faces) * 1.12)
    axis.set_yticks(np.arange(0, max(faces) * 1.12, 150))
    axis.set_xlabel("Subdivision frequency or IVM shell index $f$")
    axis.set_ylabel("Count")
    _panel_title(axis, None, "Geodesic and Goldberg counts exchange vertices and faces")
    axis.grid(False, axis="x")
    axis.legend(loc="upper left", fontsize=10)
    return _save(
        figure,
        "fig_subdivision.png",
        "A line chart against subdivision frequency from one to six. Geodesic vertex count, "
        "Goldberg face count and the IVM shell count coincide on ten f squared plus two, shown "
        "by solid circles. Geodesic face count and Goldberg vertex count coincide on twenty f "
        "squared, shown by dashed squares. Every plotted count is labelled.",
    )


# --- the front matter: the cover and the five graphical-abstract panels -----

#: Every panel is drawn on a canvas this many inches wide and saved uncropped,
#: so at the 7.5-inch text width every panel prints at one scale, 7.5/10.6, and
#: its type at the same sizes on every page.
GA_WIDTH = 10.6
#: The panels' type hierarchy, in canvas points. A panel heading is a body panel
#: title one step up: bold, ink and flush left, led by programme glyphs rather
#: than a letter, since no caption refers to a sub-panel. The note size is the
#: floor: at the common scale it prints at 7.4 pt.
GA_TYPE = {"panel": PANEL_TITLE_SIZE + 2.0, "heading": 12.5, "label": 11.5, "note": 10.5}
#: The panels' line weights, in canvas points.
GA_LINE = {"hair": 0.8, "regular": 1.3, "strong": 2.6}
GA_RULE = "#CBD5E1"
GA_MUTED = "#56606B"  # secondary text, 6.4:1 on white
#: In the front matter a claim's kind is told by lightness and outline, so that
#: colour stays with the programmes: (face, edge, glyph).
KIND_SHADES = {
    "isomorphism": (INK, INK, "■"),
    "disagreement": ("#A9B4C0", "#A9B4C0", "■"),
    "complementarity": ("white", INK, "□"),
}
#: The federation uses the same face and neighbour cues on the cover and in panel 4.
GOLDBERG_LIGHT = {
    "disc": "#F3F6F9",
    "rim": "#A2AFBD",
    "pentagon": "#5FBF9F",
    "hexagon": "#BFE6D8",
    "link": INK,
    "edge": INK,
    "OPH": VERMILLION,
    "FEP": BLUE,
}


def _rich_text(
    axis: plt.Axes,
    x: float,
    y: float,
    pieces: Iterable[tuple[str, dict]],
    *,
    align: str = "left",
    **common: object,
) -> float:
    """Set styled pieces side by side on one baseline and return the right end.

    Each piece pairs a string with its own text properties, so a heading can
    carry a programme's glyph in its colour. ``align`` places the whole run.
    """
    renderer = axis.figure.canvas.get_renderer()
    inverse = axis.transData.inverted()
    artists, cursor = [], x
    for content, style in pieces:
        artist = axis.text(cursor, y, content, ha="left", **{**common, **style})
        box = artist.get_window_extent(renderer)
        cursor = float(inverse.transform((box.x1, box.y0))[0])
        artists.append(artist)
    shift = {"left": 0.0, "center": (cursor - x) / 2.0, "right": cursor - x}[align]
    for artist in artists:
        artist.set_x(artist.get_position()[0] - shift)
    return cursor - shift


def _programme_pieces(
    programme: str,
    *,
    name: str | None = None,
    size: float,
    text: dict[str, str] = PROGRAMME_TEXT,
    marks: dict[str, str] = PROGRAMME_COLOURS,
) -> list[tuple[str, dict]]:
    """A programme's glyph in its colour, then its name in the matching text shade."""
    return [
        (PROGRAMME_GLYPHS[programme] + " ", {"color": marks[programme], "fontsize": size}),
        (name or programme, {"color": text[programme], "fontsize": size, "fontweight": "bold"}),
    ]


def _ga_canvas(height: float) -> tuple[plt.Figure, plt.Axes]:
    """A panel canvas with an overlay axis measured in inches from its lower left."""
    figure = plt.figure(figsize=(GA_WIDTH, height))
    overlay = figure.add_axes((0.0, 0.0, 1.0, 1.0), zorder=10)
    overlay.set_axis_off()
    overlay.set(xlim=(0.0, GA_WIDTH), ylim=(0.0, height))
    return figure, overlay


def _ga_axes(
    figure: plt.Figure, left: float, bottom: float, width: float, height: float
) -> plt.Axes:
    """An axis placed in inches on a panel canvas."""
    across, up = figure.get_size_inches()
    return figure.add_axes((left / across, bottom / up, width / across, height / up))


def _ga_heading(
    overlay: plt.Axes, x: float, y: float, text: str, programmes: Iterable[str] = ()
) -> None:
    """A panel heading led by the glyphs of the programmes it concerns."""
    size = GA_TYPE["panel"]
    pieces = [
        (PROGRAMME_GLYPHS[name] + " ", {"color": PROGRAMME_COLOURS[name]}) for name in programmes
    ]
    if pieces:
        pieces.append((" ", {}))
    _rich_text(
        overlay,
        x,
        y,
        [*pieces, (text, {"color": INK, "fontweight": "bold"})],
        fontsize=size,
        va="baseline",
    )


def _ga_rule(overlay: plt.Axes, x: float, bottom: float, top: float) -> None:
    overlay.vlines(x, bottom, top, color=GA_RULE, linewidth=GA_LINE["hair"])


def _save_panel(figure: plt.Figure, name: str, alt: str) -> Path:
    """Write a front-matter panel uncropped, so that it prints at the common scale."""
    FIGURES.mkdir(parents=True, exist_ok=True)
    target = FIGURES / name
    _write_graphic(figure, target, facecolor="white")
    plt.close(figure)
    ALT_TEXT[name] = alt
    return target


def _goldberg_front(
    axis: plt.Axes,
    level: int,
    highlight: int,
    rotation: np.ndarray,
    colours: dict[str, str],
    *,
    scale: float = 1.0,
) -> tuple[Counter, list[int]]:
    """Draw the front half of a federation's cell graph as a Goldberg polyhedron.

    A face is drawn when its centre, a triangulation vertex, faces the viewer,
    with its boundary links and cells. The chosen cell takes OPH's marker and
    its Goldberg neighbours, the cells that hold its Markov blanket, take FEP's.
    Returns the census of every face by its number of sides, front and back,
    and the neighbours.
    """
    points, cells = _cell_centres(level, rotation)
    boundaries = federation_model.goldberg_faces(level)
    graph = federation_model.cell_graph(level)
    axis.add_patch(
        plt.Circle(
            (0.0, 0.0),
            1.0,
            facecolor=colours["disc"],
            edgecolor=colours["rim"],
            linewidth=GA_LINE["hair"] * scale,
            zorder=0,
        )
    )
    links: set[tuple[int, int]] = set()
    shown: set[int] = set()
    for vertex, boundary in enumerate(boundaries):
        if points[vertex, 2] <= 0.0:
            continue
        outline = cells[list(boundary)]
        axis.fill(
            outline[:, 0],
            outline[:, 1],
            edgecolor="none",
            zorder=1,
            facecolor=colours["pentagon" if len(boundary) == 5 else "hexagon"],
            alpha=0.40 + 0.60 * float(points[vertex, 2]),
        )
        shown.update(boundary)
        links.update((min(a, b), max(a, b)) for a, b in zip(boundary, boundary[1:] + boundary[:1]))
    for a, b in sorted(links):
        axis.plot(
            cells[[a, b], 0],
            cells[[a, b], 1],
            color=colours["link"],
            linewidth=(1.0 if level == 0 else 0.7) * scale,
            zorder=2,
        )
    front = sorted(shown)
    axis.scatter(
        cells[front, 0],
        cells[front, 1],
        s=(16 if level == 0 else 7) * scale,
        color=colours["link"],
        linewidth=0,
        zorder=3,
    )
    neighbours = [other for _, other in graph[highlight]]
    for other in neighbours:
        axis.plot(
            cells[[highlight, other], 0],
            cells[[highlight, other], 1],
            color=colours["FEP"],
            linewidth=GA_LINE["strong"] * scale,
            solid_capstyle="round",
            zorder=4,
        )
    axis.scatter(
        cells[neighbours, 0],
        cells[neighbours, 1],
        marker=PROGRAMME_MARKERS["FEP"],
        s=70 * scale,
        facecolor=colours["FEP"],
        edgecolor=colours["edge"],
        linewidth=0.9,
        zorder=5,
    )
    axis.scatter(
        cells[highlight, 0],
        cells[highlight, 1],
        marker=PROGRAMME_MARKERS["OPH"],
        s=95 * scale,
        facecolor=colours["OPH"],
        edgecolor=colours["edge"],
        linewidth=0.9,
        zorder=6,
    )
    axis.set(xlim=(-1.04, 1.04), ylim=(-1.04, 1.04), aspect="equal")
    axis.set_axis_off()
    return Counter(len(boundary) for boundary in boundaries), neighbours


def _federation_rotation(level: int) -> tuple[int, np.ndarray]:
    """The drawn cell at ``level`` and a rotation that turns it towards the viewer.

    Level zero draws cell 0; each refinement draws the central child of the
    cell drawn before, so every level is centred on the same spot.
    """
    highlight = 0
    _, unrotated = _cell_centres(0, np.eye(3))
    neighbour = federation_model.cell_graph(0)[highlight][0][1]
    rotation = _facing(unrotated[highlight], unrotated[neighbour])
    for _ in range(level):
        highlight = 4 * highlight + 3
    return highlight, rotation


def _cover_solid(
    axis: plt.Axes,
    view: np.ndarray,
    faces: tuple[tuple[int, ...], ...],
    edges: tuple[tuple[int, int], ...],
    center: tuple[float, float],
    face_color: str,
    line_color: str,
    *,
    label_size: float | None = None,
) -> None:
    """Shade convex faces, distinguish foreground and rear edges, and number the vertices."""
    view = view + np.array([*center, 0.0])
    flat = view[:, :2]
    rgb = np.array(matplotlib.colors.to_rgb(face_color))
    light = np.array([-0.47, 0.56, 0.68])
    foreground_edges = set()
    foreground_ports = set()
    for face in faces:
        polygon = view[list(face)]
        normal = np.cross(polygon[1] - polygon[0], polygon[2] - polygon[0])
        normal /= np.linalg.norm(normal)
        if normal @ (polygon.mean(axis=0) - np.array([*center, 0.0])) < 0:
            normal = -normal
        if normal[2] <= 0:
            continue
        tint = 0.18 + 0.28 * max(0.0, float(normal @ light))
        axis.fill(
            polygon[:, 0], polygon[:, 1], color=(1 - tint) + tint * rgb, linewidth=0, zorder=2
        )
        foreground_edges.update(
            tuple(sorted((port, face[index - 1]))) for index, port in enumerate(face)
        )
        foreground_ports.update(face)

    for edge in edges:
        if edge in foreground_edges:
            continue
        start, end = flat[list(edge)].T
        axis.plot(
            start, end, color=line_color, alpha=0.45, linewidth=1.1, linestyle=(0, (2, 3)), zorder=3
        )
    for edge in sorted(foreground_edges):
        start, end = flat[list(edge)].T
        axis.plot(start, end, color=line_color, linewidth=1.6, solid_capstyle="round", zorder=5)
    for port, (x, y) in enumerate(flat):
        foreground = port in foreground_ports
        axis.scatter(
            x,
            y,
            s=470 if label_size else 46,
            color="white",
            edgecolor=line_color if foreground else GREY,
            linewidth=1.3,
            zorder=6,
        )
        if label_size:
            axis.text(
                x,
                y,
                str(port),
                ha="center",
                va="center",
                fontsize=label_size,
                color=INK,
                fontweight="bold",
                zorder=7,
            )


KIND_PLURALS = {
    "isomorphism": "identifications",
    "disagreement": "disagreements",
    "complementarity": "complementarities",
}


def _kind_phrases(counts: Counter) -> list[str]:
    """The non-zero kind counts of a ledger, one phrase each."""
    return [
        _counted(counts[kind], display_kind(kind), KIND_PLURALS[kind])
        for kind in KINDS
        if counts[kind]
    ]


def _pair_label(pair: str) -> str:
    """A registry pair as the programme names it joins, for prose and alt text."""
    return {
        OPH_FEP: "OPH–FEP",
        SYNERGETICS_OPH: "Synergetics–OPH",
        FEP_SYNERGETICS: "FEP–Synergetics",
        THREE_WAY: "three-way",
    }[pair]


def cover_figure() -> Path:
    """Summarise the paper on page 1: one cell read by each programme, and the registry."""
    kinds = Counter(entry.kind for entry in CORRESPONDENCES)
    grouped = by_pair()
    carrier, view = _carrier_view()
    spectrum = candidate_laws.one_load_role_spectra()["precision"]
    risks = by_key()["fresh-pair-reader-risk"].run().values
    glyphs = {Fraction(1, 2): "½", Fraction(1, 4): "¼"}
    link, phase = (glyphs.get(risks[key], str(risks[key])) for key in ("link_risk", "phase_risk"))
    dual = federation_model.geodesic_dual_census()["levels"]
    (blanket_size,) = set(federation_model.cell_blanket_census(0, "spread")["cell_blanket_sizes"])
    width, height = 13.5, 9.0
    secondary, rule = GA_MUTED, "#A5B0BC"
    # Three equal columns between the margins at 0.52 and 12.98 inches.
    dividers = (4.673, 8.827)
    centres = {"OPH": 2.597, "FEP": 6.75, "Synergetics": 10.903}
    visual_y = 4.98
    figure, axis = plt.subplots(figsize=(width, height))
    figure.subplots_adjust(left=0, right=1, top=1, bottom=0)
    axis.set_axis_off()
    axis.set(xlim=(0, width), ylim=(0, height), aspect="equal")

    axis.text(
        0.50,
        8.25,
        "One cell, three readings",
        va="center",
        color=INK,
        fontsize=30,
        fontweight="bold",
    )
    axis.text(
        0.53,
        7.77,
        f"Reciprocal Seam on OPH's {carrier.port_count}-port cell, Gaussian inference "
        "and geodesic federations",
        va="center",
        color=secondary,
        fontsize=15,
    )
    axis.hlines((7.46, 2.84, 1.50), 0.52, 12.98, color=rule, linewidth=0.85, alpha=0.5)
    axis.vlines(dividers, 1.66, 7.30, color=rule, linewidth=0.7, alpha=0.38)

    for programme, name, title in (
        ("OPH", "OBSERVER PATCH HOLOGRAPHY", "One twelve-port cell"),
        ("FEP", "FREE ENERGY PRINCIPLE", "A graph and a Gaussian"),
        ("Synergetics", "FULLER'S SYNERGETICS", "Geodesic federations"),
    ):
        _rich_text(
            axis,
            centres[programme],
            7.12,
            _programme_pieces(
                programme, name=name, size=14, text=PROGRAMME_TEXT, marks=PROGRAMME_COLOURS
            ),
            align="center",
            va="center",
        )
        axis.text(
            centres[programme],
            6.70,
            title,
            ha="center",
            va="center",
            color=INK,
            fontsize=19,
            fontweight="bold",
        )

    # OPH: the numbered carrier.
    _cover_solid(
        axis,
        view * (1.32 / np.linalg.norm(view[0])),
        carrier.faces,
        carrier.edges,
        (centres["OPH"], visual_y),
        VERMILLION,
        PROGRAMME_TEXT["OPH"],
        label_size=13.5,
    )

    # FEP: the carrier Laplacian's spectrum, which every role shares.
    chart = figure.add_axes((4.86 / width, 4.00 / height, 3.78 / width, 2.28 / height))
    chart.patch.set_alpha(0)
    chart.set_axis_off()
    tint = PROGRAMME_TEXT["FEP"]
    eigenvalues = [float(value) for value, _ in spectrum]
    for (value, count), position in zip(spectrum, eigenvalues, strict=True):
        chart.vlines(position, 0, count, color=tint, linewidth=3.4, zorder=2)
        chart.scatter(
            position,
            count,
            s=110,
            marker=PROGRAMME_MARKERS["FEP"],
            color=tint,
            edgecolor="white",
            linewidth=1.2,
            zorder=3,
        )
        chart.text(
            position,
            count + 0.55,
            str(count),
            ha="center",
            va="bottom",
            color=tint,
            fontsize=14,
            fontweight="bold",
        )
        chart.text(
            position, -0.55, _surd_text(value), ha="center", va="top", color=INK, fontsize=13.5
        )
    chart.hlines(0, -0.9, 8.1, color="#8AA0B4", linewidth=1.1)
    chart.set(xlim=(-0.9, 8.1), ylim=(-2.6, 6.5))
    axis.text(
        centres["FEP"],
        3.83,
        "Eigenvalues of L, with multiplicities",
        ha="center",
        va="center",
        color=secondary,
        fontsize=13.5,
    )

    # Synergetics: the 80-cell federation as a Goldberg polyhedron.
    level = 1
    highlight, rotation = _federation_rotation(level)
    sphere = figure.add_axes(
        (
            (centres["Synergetics"] - 1.36) / width,
            (visual_y - 1.36) / height,
            2.72 / width,
            2.72 / height,
        )
    )
    faces, _ = _goldberg_front(sphere, level, highlight, rotation, GOLDBERG_LIGHT, scale=1.35)
    if dict(sorted(faces.items())) != dual[level]["goldberg_face_sizes"]:
        raise ValueError("the drawn Goldberg faces must be the census faces")

    cells = [row["cells"] for _, row in sorted(dual.items())]
    frequencies = [row["frequency"] for _, row in sorted(dual.items())]
    stats = {
        "OPH": (
            f"{carrier.port_count} ports · {carrier.seam_count} internal seams",
            f"{len(federation_model.GATEWAY_RULES['spread'])} gateways to other observers",
        ),
        "FEP": (
            f"Proper Gaussian: Q = L + I/{carrier.port_count}",
            "One likelihood per reader and preparation",
        ),
        "Synergetics": (
            " · ".join(map(str, cells)) + " cells at f = " + ", ".join(map(str, frequencies)),
            f"{faces[5]} pentagons + {faces[6]} hexagons at f = {dual[level]['frequency']}",
        ),
    }
    findings = {
        "OPH": (
            "Reciprocal Seam",
            ("Double and vacancy: strict repair.", "Single and vacancy: quiet contact."),
        ),
        "FEP": (
            "Link and phase readers",
            (
                f"Link error {link} · joint phase error {phase}",
                "Equal prior odds, fresh prepared copies.",
            ),
        ),
        "Synergetics": (
            "Duals of geodesic spheres",
            ("In the proper Gaussian, the three", "external partners screen the cell."),
        ),
    }
    for programme in PROGRAMMES:
        cx = centres[programme]
        first, second = stats[programme]
        axis.text(cx, 3.42, first, ha="center", va="center", color=INK, fontsize=14)
        axis.text(cx, 3.10, second, ha="center", va="center", color=secondary, fontsize=13.5)
        finding, lines = findings[programme]
        axis.text(
            cx,
            2.47,
            finding,
            ha="center",
            va="center",
            color=PROGRAMME_TEXT[programme],
            fontsize=15.5,
            fontweight="bold",
        )
        for y_value, line in zip((2.09, 1.79), lines, strict=True):
            axis.text(cx, y_value, line, ha="center", va="center", color=INK, fontsize=13.5)

    total = sum(kinds.values())
    axis.text(
        0.52,
        1.14,
        f"{total} executable claims",
        va="center",
        color=INK,
        fontsize=17,
        fontweight="bold",
    )
    pairs = (OPH_FEP, SYNERGETICS_OPH, FEP_SYNERGETICS, THREE_WAY)
    axis.text(
        12.98,
        1.14,
        "  ·  ".join(f"{_pair_label(pair)} {len(grouped[pair])}" for pair in pairs),
        ha="right",
        va="center",
        color=secondary,
        fontsize=13.5,
    )
    start = 0.52
    shades = {"isomorphism": INK, "disagreement": "#9AAAB7", "complementarity": "white"}
    for kind in KINDS:
        count = kinds[kind]
        span = 12.46 * count / total
        face = shades[kind]
        axis.add_patch(
            matplotlib.patches.Rectangle(
                (start, 0.40),
                span - 0.05,
                0.16,
                facecolor=face,
                edgecolor=INK,
                linewidth=1.2,
                zorder=2,
            )
        )
        x_value, align = (12.93, "right") if kind == "complementarity" else (start, "left")
        axis.text(
            x_value,
            0.77,
            _counted(count, display_kind(kind), KIND_PLURALS[kind]),
            ha=align,
            va="center",
            color=INK,
            fontsize=13.5,
        )
        start += span

    filename = "fig_cover.png"
    FIGURES.mkdir(parents=True, exist_ok=True)
    target = FIGURES / filename
    _write_graphic(figure, target, dpi=260, facecolor="white", title="One cell, three readings")
    plt.close(figure)
    eigen_text = _enumerated(_surd_text(value) for value, _ in spectrum)
    multiplicity_text = _enumerated(count for _, count in spectrum)
    ALT_TEXT[filename] = (
        "The cover reads one finite cell in three columns, one per programme. Left, Observer "
        f"Patch Holography (OPH, vermillion): the icosahedral carrier with {carrier.port_count} "
        f"numbered ports, {carrier.seam_count} seams and {len(carrier.faces)} faces; solid and "
        "dashed lines show its front and rear seams. Reciprocal Seam gives a strict write for "
        "a double and vacancy, and a quiet contact for a single and vacancy, when both ends "
        "enroll. Centre, the Free Energy Principle (FEP, blue): a stem chart of the carrier "
        f"Laplacian's eigenvalues {eigen_text} with multiplicities {multiplicity_text}. "
        f"The proper Gaussian precision is Q = L + I/{carrier.port_count}. At equal prior odds "
        f"the link and joint phase readers have errors {risks['link_risk']} and "
        f"{risks['phase_risk']} on fresh prepared copies. Right, Fuller's Synergetics (green): "
        f"the {cells[level]}-cell federation as "
        f"a Goldberg polyhedron with {faces[5]} pentagonal and {faces[6]} hexagonal faces; one cell "
        "is a vermillion diamond and its three Goldberg neighbours are blue circles. Federations of "
        f"{_enumerated(cells)} cells are Goldberg duals of geodesic spheres at frequencies "
        f"{_enumerated(frequencies)}, and in the proper Gaussian each cell's Markov blanket is its {blanket_size} partner "
        f"ports. A bar divides the {total} executable claims into {kinds['isomorphism']} "
        f"identifications, {kinds['disagreement']} disagreements and {kinds['complementarity']} "
        "complementarities; by pair there are "
        + ", ".join(f"{len(grouped[pair])} {_pair_label(pair)}" for pair in pairs)
        + " claims."
    )
    return target


def ga_triangle_figure() -> Path:
    """Map where the claims sit and name one probe on each edge of the triangle."""
    height = 4.95
    figure, overlay = _ga_canvas(height)
    grouped = by_pair()
    entries = by_key()
    dual = federation_model.geodesic_dual_census()["levels"]
    cells = _enumerated(row["cells"] for _, row in sorted(dual.items()))
    examples = (
        (
            OPH_FEP,
            ("OPH", "FEP"),
            "fresh-pair-reader-risk",
            "Link and phase readings give different error rates.",
        ),
        (
            SYNERGETICS_OPH,
            ("Synergetics", "OPH"),
            "federation-geodesic-dual",
            f"Federations of {cells} cells are Goldberg duals.",
        ),
        (
            FEP_SYNERGETICS,
            ("FEP", "Synergetics"),
            "shell-vs-free-energy",
            "One coordination shell spans several Gaussian costs.",
        ),
        (
            THREE_WAY,
            PROGRAMMES,
            "reciprocal-field-gaussian",
            "An area-weighted field step preserves a Gaussian.",
        ),
    )
    for pair, _, key, _ in examples:
        if entries[key].pair != pair:
            raise ValueError(f"{key} belongs to {entries[key].pair}, expected {pair}")

    # The triangle: each edge is half one programme's colour and half the other's.
    vertices = {
        "OPH": np.array([2.20, 4.00]),
        "FEP": np.array([0.74, 1.47]),
        "Synergetics": np.array([3.66, 1.47]),
    }
    _ga_heading(overlay, 0.15, 4.66, "Where the claims sit")
    for pair, (first, second), _, _ in examples[:3]:
        start, end = vertices[first], vertices[second]
        middle = (start + end) / 2
        for a, b, programme in ((start, middle, first), (middle, end, second)):
            overlay.plot(
                (a[0], b[0]),
                (a[1], b[1]),
                color=PROGRAMME_COLOURS[programme],
                linewidth=3.4,
                solid_capstyle="butt",
                zorder=1,
            )
        overlay.text(
            *middle,
            str(len(grouped[pair])),
            ha="center",
            va="center",
            color=INK,
            fontsize=GA_TYPE["heading"],
            fontweight="bold",
            zorder=3,
            bbox={
                "facecolor": "white",
                "edgecolor": INK,
                "linewidth": 1.0,
                "boxstyle": "round,pad=0.28",
            },
        )
    for name, (x, y) in vertices.items():
        overlay.scatter(
            x,
            y,
            s=300,
            marker=PROGRAMME_MARKERS[name],
            color=PROGRAMME_COLOURS[name],
            edgecolor="white",
            linewidth=1.6,
            zorder=4,
        )
        top = name == "OPH"
        overlay.text(
            x,
            y + (0.25 if top else -0.25),
            name,
            ha="center",
            va="bottom" if top else "top",
            color=PROGRAMME_TEXT[name],
            fontsize=GA_TYPE["heading"],
            fontweight="bold",
        )
    centre = sum(vertices.values()) / 3
    for offset, name in zip((-0.19, 0.0, 0.19), PROGRAMMES, strict=True):
        overlay.text(
            centre[0] + offset,
            centre[1] + 0.40,
            PROGRAMME_GLYPHS[name],
            ha="center",
            va="center",
            color=PROGRAMME_COLOURS[name],
            fontsize=GA_TYPE["note"],
        )
    overlay.text(
        *centre + (0, 0.07),
        str(len(grouped[THREE_WAY])),
        ha="center",
        va="center",
        color=INK,
        fontsize=20,
        fontweight="bold",
    )
    overlay.text(
        *centre - (0, 0.24),
        "three-way",
        ha="center",
        va="center",
        color=INK,
        fontsize=GA_TYPE["label"],
    )
    overlay.text(
        2.20,
        0.68,
        f"{len(CORRESPONDENCES)} executable claims",
        ha="center",
        va="center",
        color=INK,
        fontsize=GA_TYPE["heading"],
        fontweight="bold",
    )
    overlay.text(
        2.20,
        0.36,
        "finite model  →  derivation  →  probe",
        ha="center",
        va="center",
        color=GA_MUTED,
        fontsize=GA_TYPE["note"],
    )
    _ga_rule(overlay, 4.50, 0.15, 4.80)

    # The ledger: each edge's kinds and one probe, with its kind and status.
    left, right = 4.78, 10.45
    _ga_heading(overlay, left, 4.66, "One probe on each edge")
    descriptions = []
    for row, (pair, names, key, result) in enumerate(examples):
        top = 4.16 - 1.09 * row
        counts = Counter(entry.kind for entry in grouped[pair])
        pieces = []
        for index, name in enumerate(names):
            if index:
                pieces.append(("  ·  " if len(names) > 2 else "  –  ", {"color": GA_MUTED}))
            pieces += _programme_pieces(name, size=GA_TYPE["heading"])
        _rich_text(overlay, left, top, pieces, va="baseline")
        overlay.text(
            right,
            top,
            _counted(len(grouped[pair]), "claim", "claims"),
            ha="right",
            va="baseline",
            color=INK,
            fontsize=GA_TYPE["heading"],
            fontweight="bold",
        )
        kind_pieces = []
        for kind, phrase in zip(
            (kind for kind in KINDS if counts[kind]), _kind_phrases(counts), strict=True
        ):
            _, edge, glyph = KIND_SHADES[kind]
            kind_pieces += [(glyph + " ", {"color": edge}), (phrase + "     ", {"color": INK})]
        _rich_text(overlay, left, top - 0.27, kind_pieces, va="baseline", fontsize=GA_TYPE["note"])
        overlay.text(left, top - 0.54, result, va="baseline", color=INK, fontsize=GA_TYPE["label"])
        entry = entries[key]
        _rich_text(
            overlay,
            left,
            top - 0.79,
            [
                (key, {"family": "DejaVu Sans Mono", "color": INK}),
                (f"   {display_kind(entry.kind)} · {entry.status}", {"color": GA_MUTED}),
            ],
            va="baseline",
            fontsize=GA_TYPE["note"],
        )
        if row < len(examples) - 1:
            overlay.hlines(top - 0.905, left, right, color=GA_RULE, linewidth=GA_LINE["hair"])
        descriptions.append(
            f"{_pair_label(pair)}: {len(grouped[pair])} claims, {', '.join(_kind_phrases(counts))}. "
            f"{result} Probe {key}, {display_kind(entry.kind)}, {entry.status}."
        )
    return _save_panel(
        figure,
        "fig_ga_triangle.png",
        "A triangle joins Observer Patch Holography (OPH, a vermillion diamond at the top), the Free "
        "Energy Principle (FEP, a blue circle at lower left) and Fuller's Synergetics (a green "
        "triangle at lower right). Each edge is drawn half in each programme's colour and carries "
        "its claim count: "
        + ", ".join(f"{len(grouped[pair])} on {_pair_label(pair)}" for pair, *_ in examples[:3])
        + f". The centre counts {len(grouped[THREE_WAY])} three-way claims, and together they "
        f"account for all {len(CORRESPONDENCES)} executable claims, each checked from a finite "
        "model through a derivation to a probe. A ledger beside the triangle gives, for each edge "
        "and for the three-way claims, the kinds of claim and one representative probe. "
        + " ".join(descriptions),
    )


def ga_carrier_figure() -> Path:
    """Show the Gaussian blanket, the three graph operators and Reciprocal Seam records."""
    carrier, view = _carrier_view()
    flat = view[:, :2]
    target = 0
    neighbours = invariants.markov_blanket(carrier, target)
    height = 5.0
    figure, overlay = _ga_canvas(height)

    # --- left: the carrier and the blanket of one port -----------------------
    _ga_heading(
        overlay, 0.15, 4.70, f"Port {target} and its Markov blanket", programmes=("OPH", "FEP")
    )
    drawing = _ga_axes(figure, 0.20, 1.52, 4.15, 2.90)
    front_edges = set()
    for face in carrier.faces:
        triangle = view[list(face)]
        a, b, c = triangle
        normal = np.cross(b - a, c - a)
        if normal[2] * (normal @ triangle.mean(axis=0)) > 0:
            drawing.fill(*triangle[:, :2].T, color=VERMILLION, alpha=0.07, linewidth=0, zorder=1)
            front_edges.update(tuple(sorted((index, face[i - 1]))) for i, index in enumerate(face))
    for edge in carrier.edges:
        foreground = edge in front_edges
        blanket_edge = target in edge
        drawing.plot(
            *flat[list(edge)].T,
            color=BLUE if blanket_edge else (INK if foreground else GREY),
            linewidth=GA_LINE["strong"] if blanket_edge else (1.0 if foreground else 0.9),
            linestyle="-" if foreground else (0, (3, 2.5)),
            alpha=1.0 if blanket_edge or foreground else 0.75,
            zorder=2.5 if blanket_edge else 2,
        )
    others = tuple(port for port in range(carrier.port_count) if port not in (target, *neighbours))
    groups = (
        ((target,), "D", VERMILLION, INK, f"port {target}"),
        (neighbours, "o", "#D6E9F6", BLUE, f"its blanket: {len(neighbours)} ports"),
        (others, "o", "white", GREY, "other ports"),
    )
    handles = []
    for members, marker, face, edge, label in groups:
        handles.append(
            drawing.scatter(
                *flat[list(members)].T,
                s=330 if marker == "D" else 370,
                marker=marker,
                color=face,
                edgecolor=edge,
                linewidth=1.5,
                label=label,
                zorder=3,
            )
        )
    for port, (x, y) in enumerate(flat):
        drawing.text(
            x,
            y,
            str(port),
            ha="center",
            va="center",
            fontsize=GA_TYPE["note"],
            fontweight="bold",
            color="white" if port == target else INK,
            zorder=4,
        )
    drawing.set_aspect("equal")
    drawing.set_axis_off()
    drawing.margins(0.06)
    overlay.legend(
        handles=handles,
        loc="center left",
        bbox_to_anchor=(0.15, 1.28),
        bbox_transform=overlay.transData,
        ncol=3,
        fontsize=GA_TYPE["note"],
        markerscale=0.6,
        handletextpad=0.25,
        columnspacing=0.8,
        borderaxespad=0.0,
    )

    cohomology = sheaf.cohomology_dimensions(sheaf.carrier_sheaf(carrier))
    group = symmetry.carrier_automorphisms(carrier)
    rotations = symmetry.rotation_subgroup(carrier)
    orientation_reversing = symmetry.reflection_subgroup(carrier)
    marginal = invariants.marginal_variance(carrier)
    blanket = invariants.blanket_sizes(carrier)
    precision = invariants.pairwise_precision(carrier)
    tree_number = invariants.spanning_tree_number(carrier)
    (blanket_size,) = set(blanket)
    (seam_precision,) = set(precision.values())
    ledger = (
        (
            ("Spanning trees", _count_text(tree_number), INK),
            ("Sheaf (H⁰, H¹)", f"({cohomology['h0']}, {cohomology['h1']})", INK),
        ),
        (("Automorphisms", str(len(group)), INK), ("Intrinsic variance", str(marginal), BLUE)),
        (
            ("Proper Gaussian blanket", str(blanket_size), BLUE),
            ("Seam precision", str(seam_precision).replace("-", "−"), BLUE),
        ),
    )
    for row, cells in enumerate(ledger):
        y = 0.86 - 0.30 * row
        for (label, value, colour), (start, end) in zip(
            cells, ((0.15, 2.32), (2.58, 4.40)), strict=True
        ):
            overlay.text(start, y, label, va="baseline", color=INK, fontsize=GA_TYPE["note"])
            overlay.text(
                end,
                y,
                value,
                ha="right",
                va="baseline",
                color=colour,
                fontsize=GA_TYPE["note"],
                fontweight="bold",
            )
    _ga_rule(overlay, 4.66, 0.15, 4.82)

    # Graph Laplacian, the diagonal shift in the proper model, and the fair-coin mean.
    left, right = 4.92, 10.45
    one_load = candidate_laws.one_load_role_spectra()
    shift = Fraction(1, carrier.port_count)
    spectra = {
        "laplacian": one_load["precision"],
        "proper": tuple((value + shift, count) for value, count in one_load["precision"]),
        "repair": one_load["repair"],
    }
    roles = (
        ("laplacian", "FEP", "L", "graph Laplacian", 6.57),
        ("proper", "FEP", f"L + I/{carrier.port_count}", "proper precision", 8.17),
        ("repair", "OPH", "I − L/60", "fair-coin mean", 9.84),
    )
    dimensions = [count for _, count in spectra["laplacian"]]
    if any([count for _, count in rows] != dimensions for rows in spectra.values()):
        raise ValueError("the operators must share the graph Laplacian's eigenspaces")
    _ga_heading(overlay, left, 4.70, "One graph, three operators")
    overlay.text(
        left,
        4.29,
        "Eigenspace",
        va="baseline",
        color=INK,
        fontsize=GA_TYPE["note"],
        fontweight="bold",
    )
    overlay.text(left, 4.05, "dimension", va="baseline", color=GA_MUTED, fontsize=GA_TYPE["note"])
    for _, programme, formula, name, x in roles:
        _rich_text(
            overlay,
            x,
            4.29,
            [
                (PROGRAMME_GLYPHS[programme] + " ", {"color": PROGRAMME_COLOURS[programme]}),
                (formula, {"color": PROGRAMME_TEXT[programme], "fontweight": "bold"}),
            ],
            align="center",
            va="baseline",
            fontsize=GA_TYPE["label"],
        )
        overlay.text(
            x, 4.05, name, ha="center", va="baseline", color=GA_MUTED, fontsize=GA_TYPE["note"]
        )
    overlay.hlines(3.94, left, right, color=GA_RULE, linewidth=GA_LINE["hair"])
    for row, dimension in enumerate(dimensions):
        y = 3.70 - 0.29 * row
        overlay.add_patch(
            matplotlib.patches.Rectangle(
                (left, y - 0.035), 0.11 * dimension, 0.13, facecolor=GREY, edgecolor="none"
            )
        )
        overlay.text(
            left + 0.11 * max(dimensions) + 0.12,
            y,
            str(dimension),
            va="baseline",
            color=INK,
            fontsize=GA_TYPE["label"],
        )
        for role, _, _, _, x in roles:
            overlay.text(
                x,
                y,
                _surd_text(spectra[role][row][0]),
                ha="center",
                va="baseline",
                color=INK,
                fontsize=GA_TYPE["label"],
            )
    overlay.text(
        left,
        2.52,
        "The three operators share the same eigenvectors.",
        va="baseline",
        color=GA_MUTED,
        fontsize=GA_TYPE["note"],
    )

    _ga_heading(overlay, left, 1.92, "Reciprocal Seam contact records")
    for y, contact, outcome in (
        (1.40, "Double + vacancy", "Strict write · two single stocks"),
        (0.95, "Single + vacancy", "Quiet · stock and flux retained"),
    ):
        overlay.text(left, y, contact, va="baseline", color=INK, fontsize=GA_TYPE["label"])
        overlay.text(
            right,
            y,
            outcome,
            ha="right",
            va="baseline",
            color=PROGRAMME_TEXT["OPH"],
            fontsize=GA_TYPE["note"],
            fontweight="bold",
        )
    overlay.text(
        left,
        0.35,
        "Both ends must enroll. A booked exchange has a separate receipt.",
        va="baseline",
        color=GA_MUTED,
        fontsize=GA_TYPE["note"],
    )

    role_text = "; ".join(
        f"{formula} ({name}) has " + _enumerated(_surd_text(value) for value, _ in spectra[role])
        for role, _, formula, name, _ in roles
    )
    return _save_panel(
        figure,
        "fig_ga_carrier.png",
        f"Left: the spectral projection of the icosahedral carrier with {carrier.port_count} "
        f"numbered ports and {carrier.seam_count} seams. Port {target} is a vermillion diamond, "
        f"and its neighbours {_enumerated(neighbours)}, blue circles joined to it by thick blue "
        "seams, form its Markov blanket in the proper Gaussian. Front seams are solid and rear "
        f"seams dashed. A ledger gives {tree_number} spanning trees, sheaf dimensions "
        f"{cohomology['h0']} and {cohomology['h1']} for H0 and H1, {len(group)} automorphisms of "
        f"which {len(rotations)} are rotations and {len(orientation_reversing)} reverse orientation, "
        f"the centred intrinsic port variance {marginal}, a proper Gaussian blanket of "
        f"{blanket_size} ports and seam precision {seam_precision}. Right: a table lists, on each "
        f"eigenspace of dimensions {_enumerated(dimensions)}, the eigenvalues of three operators "
        f"that share one eigenbasis: {role_text}. A double facing a vacancy produces a strict "
        "contact record. A single facing a vacancy produces a quiet record. Both ends must "
        "enroll. A booked exchange has a separate receipt.",
    )


def ga_descent_figure() -> Path:
    """Show fair-coin repair as the averaged SWAP comparison, its census and lattice costs."""
    carrier = icosahedral_carrier()
    kernel = candidate_laws.comparison_native_kernel_census()
    if kernel["entries_equal"] != kernel["kernel_entries"]:
        raise ValueError("the panel states that every kernel entry agrees")
    first, second = carrier.edges[0]
    one = tuple(1 if port == first else 0 for port in range(carrier.port_count))
    outcomes = sorted(
        {repair.native_repair(one, (first, second), coin=coin).after for coin in (0, 1)},
        reverse=True,
    )
    if [(state[first], state[second]) for state in outcomes] != [(1, 0), (0, 1)]:
        raise ValueError("the two coins must keep and exchange a single unit")
    loads = tuple(2 if port == first else 0 for port in range(carrier.port_count))
    example = repair.native_repair(loads, (first, second), coin=0)
    before = (example.before[first], example.before[second])
    after = (example.after[first], example.after[second])
    census = controls.gated_descent_census()
    height = 5.0
    figure, overlay = _ga_canvas(height)

    # --- left: one seam's two coins, the averaged kernel, the census ---------
    _ga_heading(overlay, 0.15, 4.70, "Fair-coin repair as a SWAP comparison", programmes=("OPH",))

    def seam(x: float, y: float, state: tuple[int, int]) -> None:
        overlay.plot((x, x + 0.62), (y, y), color=INK, linewidth=GA_LINE["regular"], zorder=2)
        for offset, load in zip((0.0, 0.62), state, strict=True):
            overlay.scatter(
                x + offset,
                y,
                s=250,
                marker="o",
                facecolor="white",
                edgecolor=INK,
                linewidth=1.2,
                zorder=3,
            )
            if load:
                overlay.scatter(x + offset, y, s=70, marker="o", color=VERMILLION, zorder=4)

    source = 3.80
    seam(0.55, source, (1, 0))
    overlay.text(
        0.86,
        source - 0.36,
        "one occupied end",
        ha="center",
        va="baseline",
        color=GA_MUTED,
        fontsize=GA_TYPE["note"],
    )
    for y_value, state, word in (
        (source + 0.40, (1, 0), "keep (I)"),
        (source - 0.40, (0, 1), "exchange (Sₑ)"),
    ):
        overlay.annotate(
            "",
            xy=(2.12, y_value),
            xytext=(1.40, source),
            arrowprops={
                "arrowstyle": "-|>",
                "color": INK,
                "linewidth": 1.0,
                "shrinkA": 4,
                "shrinkB": 4,
            },
        )
        overlay.text(
            1.70,
            (y_value + source) / 2 + (0.10 if y_value > source else -0.24),
            "½",
            ha="center",
            va="baseline",
            color=INK,
            fontsize=GA_TYPE["label"],
        )
        seam(2.32, y_value, state)
        overlay.text(3.15, y_value, word, va="center", color=INK, fontsize=GA_TYPE["label"])
    seams = carrier.seam_count
    overlay.text(
        0.15,
        2.95,
        f"Mean over the {seams} seams:  K = Σₑ (I + Sₑ) / {2 * seams}",
        va="baseline",
        color=INK,
        fontsize=GA_TYPE["label"],
    )
    (stay_adjacent,) = kernel["stay_adjacent"]
    (stay_separated,) = kernel["stay_separated"]
    (move,) = kernel["move_probabilities"]
    overlay.text(
        0.15,
        2.66,
        f"All {_count_text(kernel['entries_equal'])} entries of K agree on the "
        f"{kernel['binary_states']} binary states:",
        va="baseline",
        color=INK,
        fontsize=GA_TYPE["note"],
    )
    overlay.text(
        0.15,
        2.42,
        f"same pair: adjacent {stay_adjacent} · separated {stay_separated} · each move {move}",
        va="baseline",
        color=PROGRAMME_TEXT["OPH"],
        fontsize=GA_TYPE["note"],
    )

    labels = ("lower the load energy", "move at equal energy", "change nothing")
    values = (census["strict"], census["zero"], census["noop"])
    total = sum(values)
    shades = (VERMILLION, "#F4B48B", "#D9DEE4")
    overlay.text(
        0.15,
        1.88,
        f"{_count_text(total)} attempts on the total-two shell",
        va="baseline",
        color=INK,
        fontsize=GA_TYPE["heading"],
        fontweight="bold",
    )
    start, bar_width = 0.15, 4.55
    for value, shade in zip(values, shades, strict=True):
        span = bar_width * value / total
        overlay.add_patch(
            matplotlib.patches.Rectangle(
                (start, 1.46), span, 0.24, facecolor=shade, edgecolor="white", linewidth=0.8
            )
        )
        start += span
    for row, (label, value, shade) in enumerate(zip(labels, values, shades, strict=True)):
        y = 1.16 - 0.25 * row
        overlay.add_patch(
            matplotlib.patches.Rectangle(
                (0.15, y - 0.02), 0.16, 0.13, facecolor=shade, edgecolor="none"
            )
        )
        overlay.text(
            0.40,
            y,
            _count_text(value),
            va="baseline",
            color=INK,
            fontsize=GA_TYPE["note"],
            fontweight="bold",
        )
        overlay.text(
            0.98,
            y,
            f"{label} ({value / total:.1%})",
            va="baseline",
            color=INK,
            fontsize=GA_TYPE["note"],
        )
    overlay.text(
        0.15,
        0.18,
        f"Seam loads {before} → {after} lower the load energy by {example.energy_decrease}.",
        va="baseline",
        color=GA_MUTED,
        fontsize=GA_TYPE["note"],
    )
    _ga_rule(overlay, 4.98, 0.15, 4.82)

    # --- right: Gaussian costs on the IVM coordination shells ----------------
    _ga_heading(
        overlay, 5.25, 4.70, "Gaussian costs on lattice shells", programmes=("FEP", "Synergetics")
    )
    chart = _ga_axes(figure, 6.02, 0.72, 4.28, 3.52)
    evidence = by_key()["shell-vs-free-energy"].run().values
    levels_by_shell = evidence["free_energy_levels"]
    shared_levels = evidence["levels_shared_across_shells"]
    k_values = list(levels_by_shell)
    minima = [min(levels) for levels in levels_by_shell.values()]
    maxima = [max(levels) for levels in levels_by_shell.values()]
    chart.vlines(k_values, minima, maxima, color="#DCE3EA", linewidth=6, zorder=1)
    for level, shells in shared_levels.items():
        chart.hlines(
            level,
            min(shells),
            max(shells),
            color=INK,
            linestyle=":",
            linewidth=GA_LINE["regular"],
            zorder=2,
        )
        chart.annotate(
            f"{level:g}",
            (max(shells), level),
            xytext=(10, 0),
            textcoords="offset points",
            va="center",
            fontsize=GA_TYPE["note"],
            color=INK,
        )
    ordinary = [
        (k, level)
        for k, levels in levels_by_shell.items()
        for level in levels
        if level not in shared_levels
    ]
    shared = [(k, level) for level, shells in shared_levels.items() for k in shells]
    chart.scatter(
        [k for k, _ in ordinary],
        [level for _, level in ordinary],
        color=BLUE,
        s=38,
        marker=PROGRAMME_MARKERS["FEP"],
        zorder=4,
        label="cost on one shown shell",
    )
    chart.scatter(
        [k for k, _ in shared],
        [level for _, level in shared],
        facecolor="white",
        edgecolor=BLUE,
        marker=PROGRAMME_MARKERS["FEP"],
        s=80,
        linewidth=1.7,
        zorder=5,
        label="cost shared by shells",
    )
    chart.plot(
        k_values,
        maxima,
        color=GREEN,
        linestyle="--",
        linewidth=1.8,
        marker=PROGRAMME_MARKERS["Synergetics"],
        markersize=7,
        zorder=3,
        label="shell maximum 4k²",
    )
    chart.set_xticks(k_values)
    chart.set_xlim(min(k_values) - 0.35, max(k_values) + 0.62)
    chart.set_ylim(0, max(maxima) * 1.08)
    chart.tick_params(labelsize=GA_TYPE["note"])
    chart.set_xlabel("IVM coordination shell k", fontsize=GA_TYPE["label"])
    chart.set_ylabel("Gaussian KL (nats)", fontsize=GA_TYPE["label"])
    chart.grid(False, axis="x")
    chart.legend(loc="upper left", fontsize=GA_TYPE["note"], handletextpad=0.4, borderaxespad=0.2)
    outcome_text = " ".join(
        f"{value} {label}, {value / total:.1%}."
        for label, value in zip(labels, values, strict=True)
    )
    return _save_panel(
        figure,
        "fig_ga_descent.png",
        "Left: a seam with one occupied end, drawn as two ports with a vermillion unit on one, "
        "branches with probability one half each to keeping the unit and to exchanging it, so one "
        "draw of fair-coin repair is one half of the identity plus the seam's exchange. Averaged over "
        f"the {carrier.seam_count} seams this is OPH's SWAP comparison kernel: all "
        f"{kernel['entries_equal']} kernel entries agree on the {kernel['binary_states']} binary "
        f"states. The probability of keeping the same pair is {stay_adjacent} for adjacent ports "
        f"and {stay_separated} for separated ports, with probability {move} for each move. A stacked bar splits the "
        f"{total} enumerated attempts on the total-two shell: {outcome_text} In one strict "
        f"descent seam loads {before} become {after}, lowering the load energy by "
        f"{example.energy_decrease}. Right: distinct unit-covariance Gaussian KL values on each of "
        f"the first {len(k_values)} IVM coordination shells, blue circles, with grey bars spanning "
        f"each shell's range. Costs shared by several shells, {_enumerated(shared_levels)} nats, "
        "are open circles joined by dotted guides, and a dashed green curve with triangles joins "
        "the shell maxima at four k squared.",
    )


def ga_synergetics_figure() -> Path:
    """Relate IVM tetravolumes, the packing cell and the geodesic federations."""
    height = 5.0
    figure, overlay = _ga_canvas(height)
    ivm_volumes = geometry.derived_volume_ratios()
    icosahedron = geometry.icosahedron_tetravolume_exact()
    ico_volume = float(icosahedron["tetravolume"])
    coefficient = _surd_text(icosahedron["sqrt2_coefficient"])

    # --- left: tetravolumes on a logarithmic axis ----------------------------
    _ga_heading(overlay, 0.15, 4.70, "Tetravolumes", programmes=("Synergetics", "OPH"))
    chart = _ga_axes(figure, 1.92, 1.00, 1.66, 3.30)
    rows = [
        (name.replace("_", " "), float(volume), str(volume), "Synergetics")
        for name, volume in ivm_volumes.items()
    ]
    rows.append(("carrier icosahedron", ico_volume, f"≈ {ico_volume:.2f}", "OPH"))
    rows.sort(key=lambda row: row[1])
    for index, (_, value, label, programme) in enumerate(rows):
        chart.axhline(index, color=GA_RULE, linewidth=GA_LINE["hair"], zorder=0)
        chart.scatter(
            value,
            index,
            s=58,
            marker=PROGRAMME_MARKERS[programme],
            color=PROGRAMME_COLOURS[programme],
            edgecolor="white",
            linewidth=0.7,
            zorder=3,
        )
        chart.annotate(
            label,
            (value, index),
            textcoords="offset points",
            xytext=(7, 0),
            va="center",
            color=PROGRAMME_TEXT[programme] if programme == "OPH" else INK,
            fontsize=GA_TYPE["note"],
        )
    chart.set_xscale("log")
    chart.set_xlim(0.7, 900)
    chart.set_xticks((1, 10, 100), ("1", "10", "100"))
    chart.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    chart.set_yticks(range(len(rows)), [row[0] for row in rows])
    for tick, (_, _, _, programme) in zip(chart.get_yticklabels(), rows, strict=True):
        tick.set_color(PROGRAMME_TEXT["OPH"] if programme == "OPH" else INK)
    chart.set_ylim(len(rows) - 0.5, -0.6)
    chart.tick_params(axis="y", length=0, labelsize=GA_TYPE["note"])
    chart.tick_params(axis="x", labelsize=GA_TYPE["note"])
    chart.grid(False)
    chart.spines["left"].set_visible(False)
    chart.set_xlabel("tetravolume (log scale)", fontsize=GA_TYPE["note"])
    overlay.text(
        0.15,
        0.22,
        f"carrier icosahedron = √2·{coefficient}",
        va="baseline",
        color=PROGRAMME_TEXT["OPH"],
        fontsize=GA_TYPE["note"],
    )
    _ga_rule(overlay, 3.78, 0.15, 4.82)

    # --- middle: the IVM Voronoi cell and one tetrahedron of its volume -------
    middle = 5.18
    _ga_heading(overlay, 3.98, 4.70, "Packing", programmes=("Synergetics",))
    cell = lattice.voronoi_cell()
    density = geometry.packing_density()
    cell_volume = ivm_volumes["rhombic_dodecahedron"]
    cell_labels = ("vertices", "faces", "edges")
    cell_values = [int(density[label]) for label in cell_labels]
    faces = cell["faces"]
    edges = sorted(
        {
            tuple(sorted((vertex, face[index - 1])))
            for face in faces
            for index, vertex in enumerate(face)
        }
    )
    vertices = np.asarray(cell["vertices"], dtype=float)
    view = _clearest_view(vertices - vertices.mean(axis=0), np.array(edges))
    view /= max(np.linalg.norm(view, axis=1))
    flat = view[:, :2]
    solid = _ga_axes(figure, middle - 1.05, 1.82, 2.10, 2.42)
    front_edges, front_faces = set(), []
    for face in faces:
        polygon = view[list(face)]
        a, b, c = polygon[:3]
        normal = np.cross(b - a, c - a)
        if normal[2] * (normal @ polygon.mean(axis=0)) > 0:
            solid.fill(*polygon[:, :2].T, color=GREEN, alpha=0.12, linewidth=0, zorder=1)
            front_edges.update(
                tuple(sorted((vertex, face[i - 1]))) for i, vertex in enumerate(face)
            )
            front_faces.append((abs(normal[2]), face))
    for edge in edges:
        foreground = edge in front_edges
        solid.plot(
            *flat[list(edge)].T,
            color=GREEN if foreground else GREY,
            linewidth=1.6 if foreground else 0.9,
            linestyle="-" if foreground else (0, (3, 2.5)),
            alpha=1.0 if foreground else 0.7,
            zorder=2 if foreground else 1.5,
        )
    front_vertices = sorted({vertex for edge in front_edges for vertex in edge})
    rear_vertices = sorted(set(range(len(flat))) - set(front_vertices))
    solid.scatter(*flat[rear_vertices].T, s=20, facecolor="white", edgecolor=GREY, zorder=2)
    solid.scatter(*flat[front_vertices].T, s=30, facecolor="white", edgecolor=GREEN, zorder=3)
    _, example_face = max(front_faces, key=lambda item: item[0])
    triangle = flat[list(example_face[:3])]
    solid.fill(*triangle.T, color=ORANGE, alpha=0.55, linewidth=0, zorder=1.5)
    solid.plot(*triangle[[0, 2]].T, color=INK, linewidth=1.2, zorder=2.5)
    for x, y in triangle:
        solid.plot((0, x), (0, y), color=INK, linestyle=":", linewidth=1.3, zorder=2.5)
    solid.scatter(0, 0, s=30, marker="o", facecolor=INK, edgecolor="white", zorder=4)
    solid.set(xlim=(-1.08, 1.08), ylim=(-1.08, 1.08), aspect="equal")
    solid.set_axis_off()
    overlay.text(
        middle,
        1.52,
        "rhombic dodecahedron",
        ha="center",
        va="baseline",
        color=INK,
        fontsize=GA_TYPE["note"],
    )
    overlay.text(
        middle,
        1.27,
        ", ".join(f"{value} {name}" for name, value in zip(cell_labels, cell_values, strict=True)),
        ha="center",
        va="baseline",
        color=GA_MUTED,
        fontsize=GA_TYPE["note"],
    )
    overlay.text(
        middle,
        0.93,
        f"{cell_volume} tetravolumes, exact",
        ha="center",
        va="baseline",
        color=INK,
        fontsize=GA_TYPE["label"],
        fontweight="bold",
    )
    overlay.text(
        middle,
        0.62,
        f"density π/(3√2) ≈ {float(density['density']):.6f}",
        ha="center",
        va="baseline",
        color=INK,
        fontsize=GA_TYPE["note"],
    )
    _ga_rule(overlay, 6.58, 0.15, 4.82)

    # --- right: the first two federations as Goldberg polyhedra --------------
    left, right = 6.78, 10.45
    _ga_heading(overlay, left, 4.70, "Geodesic federations", programmes=("Synergetics", "OPH"))
    dual = federation_model.geodesic_dual_census()["levels"]
    (blanket_size,) = set(federation_model.cell_blanket_census(0, "spread")["cell_blanket_sizes"])
    drawn = {}
    for level, x in ((0, left + 0.02), (1, left + 1.92)):
        highlight, rotation = _federation_rotation(level)
        axis = _ga_axes(figure, x, 2.30, 1.72, 1.72)
        drawn[level], _ = _goldberg_front(
            axis, level, highlight, rotation, GOLDBERG_LIGHT, scale=0.85
        )
        row = dual[level]
        if dict(sorted(drawn[level].items())) != row["goldberg_face_sizes"]:
            raise ValueError("the drawn Goldberg faces must be the census faces")
        overlay.text(
            x + 0.86,
            4.16,
            f"f = {row['frequency']}: {row['cells']} cells",
            ha="center",
            va="baseline",
            color=INK,
            fontsize=GA_TYPE["note"],
            fontweight="bold",
        )
    columns = (
        ("f", left + 0.05, "left"),
        ("cells", left + 1.00, "right"),
        ("Goldberg faces", left + 2.48, "right"),
        ("IVM shell", right, "right"),
    )
    for name, x, align in columns:
        overlay.text(
            x, 1.96, name, ha=align, va="baseline", color=GA_MUTED, fontsize=GA_TYPE["note"]
        )
    overlay.hlines(1.88, left, right, color=GA_RULE, linewidth=GA_LINE["hair"])
    shell_counts = []
    for row_index, (level, row) in enumerate(sorted(dual.items())):
        frequency = row["frequency"]
        shell = geometry.shell_count(frequency)
        if shell != row["goldberg_faces"]:
            raise ValueError("Goldberg faces must equal the IVM shell count at each frequency")
        shell_counts.append(shell)
        sizes = row["goldberg_face_sizes"]
        y = 1.64 - 0.25 * row_index
        for (_, x, align), text in zip(
            columns,
            (
                str(frequency),
                str(row["cells"]),
                f"{sizes.get(5, 0)} + {sizes.get(6, 0)} = {row['goldberg_faces']}",
                str(shell),
            ),
            strict=True,
        ):
            overlay.text(
                x,
                y,
                text,
                ha=align,
                va="baseline",
                color=INK,
                fontsize=GA_TYPE["note"],
                fontweight="bold" if text == str(shell) and x == right else "normal",
            )
    _rich_text(
        overlay,
        left,
        0.58,
        [
            (PROGRAMME_GLYPHS["OPH"] + " ", {"color": VERMILLION}),
            ("one cell     ", {"color": INK}),
            (PROGRAMME_GLYPHS["FEP"] + " ", {"color": BLUE}),
            (f"its {blanket_size} Goldberg neighbours", {"color": INK}),
        ],
        va="baseline",
        fontsize=GA_TYPE["note"],
    )
    overlay.text(
        left,
        0.33,
        f"Gaussian blanket: {blanket_size} partner ports, one in each.",
        va="baseline",
        color=INK,
        fontsize=GA_TYPE["note"],
    )
    volumes_text = ", ".join(
        f"{name.replace('_', ' ')} {value}" for name, value in ivm_volumes.items()
    )
    cells = [row["cells"] for _, row in sorted(dual.items())]
    frequencies = [row["frequency"] for _, row in sorted(dual.items())]
    return _save_panel(
        figure,
        "fig_ga_synergetics.png",
        "Left: exact tetravolumes on a logarithmic axis, measured in regular tetrahedra whose edge "
        f"is the IVM nearest-neighbour distance, as green triangles: {volumes_text}. A vermillion "
        f"diamond marks the carrier icosahedron at its own edge length, root two times "
        f"{coefficient}, approximately {ico_volume:.4f}. Middle: the IVM Voronoi cell, a rhombic "
        "dodecahedron with rear edges dashed, with an amber triangle on one face joined to the "
        "cell centre by dotted segments to show one tetrahedron of the volume sum. It has "
        + ", ".join(f"{value} {name}" for name, value in zip(cell_labels, cell_values, strict=True))
        + f", exact tetravolume {cell_volume} and packing density "
        f"{float(density['density']):.6f}, pi over three root two. Right: the front halves of the "
        f"federations at frequencies {frequencies[0]} and {frequencies[1]}, with {cells[0]} and "
        f"{cells[1]} cells, drawn as Goldberg polyhedra with darker green pentagons and lighter "
        "green hexagons. One cell is a vermillion diamond and its three Goldberg neighbours are "
        "blue circles on thick blue links; at the second level the cell is the central triangle of "
        f"the first. A table lists, at frequencies {_enumerated(frequencies)}, the cells "
        f"{_enumerated(cells)}, the Goldberg faces as pentagons plus hexagons and the IVM shell "
        f"counts {_enumerated(shell_counts)}, which equal the face counts. In the proper Gaussian each cell's Markov "
        f"blanket is its {blanket_size} partner ports, one in each Goldberg neighbour.",
    )


def pair_triangles_figure() -> Path:
    """Give each scope the same comparison layout and highlight its edge."""
    figure, axes = plt.subplots(1, 3, figsize=(10.4, 4.45))
    pairs = (OPH_FEP, FEP_SYNERGETICS, SYNERGETICS_OPH)
    pair_edges = {
        OPH_FEP: ("OPH", "FEP"),
        FEP_SYNERGETICS: ("FEP", "Synergetics"),
        SYNERGETICS_OPH: ("Synergetics", "OPH"),
    }
    vertices = {
        "OPH": (0.50, 0.72),
        "FEP": (0.18, 0.48),
        "Synergetics": (0.82, 0.48),
    }
    status_names = {status: status for status in STATUS_ORDER}
    grouped = by_pair()
    descriptions = []
    for axis, pair in zip(axes, pairs):
        entries = grouped[pair]
        counts = Counter(entry.kind for entry in entries)
        statuses = Counter(entry.status for entry in entries)
        axis.set(xlim=(0.0, 1.0), ylim=(0.0, 0.9))
        axis.set_axis_off()
        first, second = pair_edges[pair]
        axis.text(
            0.5,
            0.9,
            f"{first} and {second}",
            va="top",
            ha="center",
            fontsize=13,
            color=INK,
            fontweight="bold",
        )
        for left_name, right_name in pair_edges.values():
            highlighted = pair_edges[pair] == (left_name, right_name)
            axis.plot(
                [vertices[left_name][0], vertices[right_name][0]],
                [vertices[left_name][1], vertices[right_name][1]],
                color=BLUE if highlighted else "#B8C2CC",
                linewidth=3.6 if highlighted else 1.4,
                solid_capstyle="round",
                zorder=1,
            )
        for name, (x_value, y_value) in vertices.items():
            selected = name in (first, second)
            axis.scatter(x_value, y_value, s=52, color=INK if selected else "#B8C2CC", zorder=3)
            offset = 0.065 if name == "OPH" else -0.066
            axis.text(
                x_value,
                y_value + offset,
                name,
                ha="center",
                va="center",
                fontsize=11,
                color=INK,
                fontweight="bold" if selected else "normal",
            )
        axis.text(
            0.50,
            0.555,
            str(len(entries)),
            ha="center",
            va="center",
            fontsize=17,
            fontweight="bold",
            color=INK,
            zorder=2,
        )
        # Preserve stable positions across the cards so zero counts are visible.
        for index, kind in enumerate(KINDS):
            y = 0.335 - 0.06 * index
            axis.text(
                0.40,
                y,
                str(counts[kind]),
                ha="right",
                va="center",
                fontsize=13,
                color=KIND_COLOURS[kind],
                fontweight="bold",
            )
            axis.text(
                0.43,
                y,
                display_kind(kind) if counts[kind] == 1 else KIND_PLURALS[kind],
                ha="left",
                va="center",
                color=INK,
                fontsize=10.5,
            )
        axis.hlines(0.177, 0.03, 0.97, color="#CBD5E1", linewidth=0.8)
        status_phrases = [
            f"{statuses[key]} {label}" for key, label in status_names.items() if statuses[key]
        ]
        axis.text(
            0.50,
            0.137,
            "  ·  ".join(status_phrases[:2])
            + ("\n" + "  ·  ".join(status_phrases[2:]) if len(status_phrases) > 2 else ""),
            ha="center",
            va="top",
            fontsize=10.5,
            color=INK,
        )
        kinds_text = ", ".join(f"{display_kind(kind)} {counts[kind]}" for kind in KINDS)
        descriptions.append(
            f"{first} and {second}: {len(entries)} claims, {kinds_text}, "
            f"with status counts of {', '.join(status_phrases)}."
        )
    three = grouped[THREE_WAY]
    three_kinds = Counter(entry.kind for entry in three)
    three_counts = [
        _counted(three_kinds[kind], display_kind(kind), KIND_PLURALS[kind]) for kind in KINDS
    ]
    figure.text(
        0.50,
        0.033,
        "  ·  ".join([f"{len(three)} three-way claims", *three_counts]),
        ha="center",
        va="bottom",
        fontsize=11,
        color=INK,
    )
    return _save(
        figure,
        "fig_pair_triangles.png",
        "Three triangles highlight the edge for each pair and display its claim total. Counts by "
        "kind and status are listed below each triangle, with zeros shown for claim kinds. "
        + " ".join(descriptions)
        + f" The footer reports {len(three)} three-way claims, with {_enumerated(three_counts)}.",
    )


def scope_matrix_figure() -> Path:
    """Align the two distributions and their shared total to one scope column."""
    grouped = by_pair()
    scopes = ("OPH and FEP", "FEP and Synergetics", "Synergetics and OPH", "Three-way")
    statuses = (*STATUS_MARKERS, "not-reproduced")
    columns = (
        "Identification",
        "Disagreement",
        "Complemen-\ntarity",
        "Exact",
        "Exact-on-\ndomain",
        "Obstructed",
        "Not-\nreproduced",
    )
    positions = (0.0, 1.27, 2.54, 4.0, 5.27, 6.54, 7.81)
    total_column = 9.05
    rows = [
        (
            Counter(entry.kind for entry in grouped[pair]),
            Counter(entry.status for entry in grouped[pair]),
            len(grouped[pair]),
        )
        for pair in PAIRS
    ]
    figure, axis = plt.subplots(figsize=(11.1, 4.15))
    axis.set(xlim=(-3.0, 9.7), ylim=(-1.62, 5.05))
    axis.set_axis_off()
    axis.text(
        -2.95, 4.03, "Scope", ha="left", va="center", fontsize=12, fontweight="bold", color=INK
    )
    axis.text(
        positions[1],
        4.74,
        "Claim kind",
        ha="center",
        va="center",
        fontsize=14,
        fontweight="bold",
        color=INK,
    )
    axis.text(
        np.mean(positions[3:]),
        4.74,
        "Evidence status",
        ha="center",
        va="center",
        fontsize=14,
        fontweight="bold",
        color=INK,
    )
    axis.text(
        total_column,
        4.03,
        "Total",
        ha="center",
        va="center",
        fontsize=12,
        fontweight="bold",
        color=INK,
    )
    for x, name in zip(positions, columns):
        axis.text(x, 4.03, name, ha="center", va="center", fontsize=10.5, color=INK)
    axis.hlines(3.59, -2.95, 9.55, color="#CBD5E1", linewidth=0.9)
    colourmap = matplotlib.colors.LinearSegmentedColormap.from_list(
        "registry_counts", ("#EEF4F8", "#8AC1E2")
    )
    highest = max(
        1,
        *(count for kinds, evidence, _ in rows for count in (*kinds.values(), *evidence.values())),
    )
    descriptions = []
    for y, scope, (kinds, evidence, total) in zip(reversed(range(len(rows))), scopes, rows):
        axis.text(
            -2.95, y, scope, ha="left", va="center", color=INK, fontsize=11.5, fontweight="bold"
        )
        counts = [kinds[kind] for kind in KINDS] + [evidence[status] for status in statuses]
        for x, count in zip(positions, counts):
            axis.add_patch(
                plt.Rectangle(
                    (x - 0.58, y - 0.38), 1.16, 0.76, color=colourmap(count / highest), linewidth=0
                )
            )
            axis.text(
                x,
                y,
                str(count),
                ha="center",
                va="center",
                fontsize=14,
                color=INK,
                fontweight="bold" if count else "normal",
            )
        axis.text(
            total_column,
            y,
            str(total),
            ha="center",
            va="center",
            fontsize=15,
            fontweight="bold",
            color=BLUE,
        )
        kinds_text = ", ".join(f"{display_kind(kind)} {kinds[kind]}" for kind in KINDS)
        evidence_text = ", ".join(f"{status} {evidence[status]}" for status in statuses)
        descriptions.append(
            f"{scope} has {total} claims, {kinds_text} by kind and {evidence_text} by status."
        )
    # The registry totals, read from the registry itself rather than summed from the
    # rows above, so that a claim outside the four scopes would show as a mismatch.
    kinds = Counter(entry.kind for entry in CORRESPONDENCES)
    evidence = Counter(entry.status for entry in CORRESPONDENCES)
    if sum(row[2] for row in rows) != len(CORRESPONDENCES):
        raise ValueError("every registered claim must belong to exactly one scope")
    axis.hlines(-0.58, -2.95, 9.55, color="#CBD5E1", linewidth=0.9)
    y = -1.08
    axis.text(
        -2.95, y, "All scopes", ha="left", va="center", color=INK, fontsize=11.5, fontweight="bold"
    )
    for x, count in zip(
        positions, [kinds[kind] for kind in KINDS] + [evidence[status] for status in statuses]
    ):
        axis.add_patch(
            plt.Rectangle(
                (x - 0.58, y - 0.36),
                1.16,
                0.72,
                facecolor="white",
                edgecolor="#A2AFBD",
                linewidth=0.9,
            )
        )
        axis.text(
            x,
            y,
            str(count),
            ha="center",
            va="center",
            fontsize=14,
            color=INK,
            fontweight="bold" if count else "normal",
        )
    axis.text(
        total_column,
        y,
        str(len(CORRESPONDENCES)),
        ha="center",
        va="center",
        fontsize=15,
        fontweight="bold",
        color=BLUE,
    )
    return _save(
        figure,
        "fig_scope_matrix.png",
        f"One matrix groups the {len(CORRESPONDENCES)} claims by kind and evidence status, "
        "with counts and totals aligned to one row per scope. Every cell shows its count. "
        + " ".join(descriptions)
        + f" A final row gives the registry totals: {len(CORRESPONDENCES)} claims, "
        + ", ".join(f"{display_kind(kind)} {kinds[kind]}" for kind in KINDS)
        + " by kind and "
        + ", ".join(f"{status} {evidence[status]}" for status in statuses)
        + " by status.",
    )


def _draw_wireframe(axis, vertices, edges, centre, radius, colour) -> None:
    """Draw the projected skeleton of a solid at a fixed visual radius."""
    points = np.asarray(vertices, dtype=float)
    projected = _clearest_view(points - points.mean(axis=0), np.array(edges))[:, :2]
    span = float(np.linalg.norm(projected, axis=1).max())
    placed = projected / span * radius + np.asarray(centre)
    for a, b in edges:
        axis.plot(placed[[a, b], 0], placed[[a, b], 1], color=colour, linewidth=1.3, zorder=2)
    axis.scatter(placed[:, 0], placed[:, 1], s=14, color=colour, zorder=3)


def network_figure() -> Path:
    """The carrier read as a network, with the geometry dual pair beside it.

    Four panels, each plotted only from executed package functions: the exact
    effective-resistance ladder and its lowest spectral contribution, the
    distance shells around a port, the subgraph census and the FCC dual pair.
    """
    carrier = icosahedral_carrier()
    adjacency = [[int(value) for value in row] for row in carrier.adjacency_matrix()]
    comparison = network.carrier_resistance_geometry()
    pair_shells = comparison["shells"]
    lowest = comparison["lowest_mode_variances"]
    kirchhoff = network.kirchhoff_index(adjacency)
    distribution = network.distance_distribution(adjacency)
    intersection = network.intersection_array(adjacency)
    census = network.subgraph_census(adjacency)
    face_count = len(carrier.faces)

    cell = geometry.voronoi_cell()
    volumes = geometry.derived_volume_ratios()
    cell_tetravolume = volumes["rhombic_dodecahedron"]
    cuboctahedron = geometry.cuboctahedron_signature()
    cuboctahedron_edge_count = len(geometry.cuboctahedron_edges())
    cuboctahedron_face_counts = geometry.cuboctahedron_faces()
    cuboctahedron_tetravolume = volumes["cuboctahedron"]
    volume_ratio = cuboctahedron_tetravolume / cell_tetravolume

    figure, axes = plt.subplots(2, 2, figsize=(10.4, 6.0))
    ladder_axis, shells_axis, census_axis, dual_axis = axes.ravel()

    # --- panel 1: the resistance ladder -----------------------------------
    positions = np.arange(len(pair_shells))
    resistances = [float(entry[1]) for entry in pair_shells]
    ladder_axis.bar(
        positions - 0.16,
        resistances,
        width=0.28,
        color=BLUE,
        label="Full variance (resistance)",
        zorder=2,
    )
    ladder_axis.bar(
        positions + 0.16,
        [float(value) for value in lowest],
        width=0.28,
        facecolor="white",
        edgecolor=VERMILLION,
        hatch="///",
        label=f"Lowest modes (chord² ÷ {comparison['chord_to_lowest_variance_factor']})",
        zorder=2,
    )
    for position, (_, resistance, _, _) in zip(positions, pair_shells):
        ladder_axis.text(
            position - 0.16,
            float(resistance) + 0.011,
            str(resistance),
            ha="center",
            va="bottom",
            fontsize=11,
            color=INK,
        )
    ladder_axis.set_xticks(
        positions,
        [f"$d={step}$\n{pairs} pairs" for step, _, _, pairs in pair_shells],
        fontsize=11,
    )
    ladder_axis.set_ylabel("Gaussian contrast variance", fontsize=11)
    ladder_axis.set_ylim(0.0, max(resistances) * 1.55)
    _panel_title(ladder_axis, "A", f"Contrast variance  ·  Kirchhoff index {kirchhoff}")
    ladder_axis.legend(loc="upper left", fontsize=10)
    ladder_axis.grid(False, axis="x")

    # --- panel 2: the shells around port 0 --------------------------------
    projected_carrier, flat = _projected_carrier()
    distances = network.graph_distances(adjacency)[0]
    shell_colours = {
        0: VERMILLION,
        1: BLUE,
        2: ORANGE,
        3: GREEN,
    }
    shell_markers = ("D", "o", "s", "H")
    for port in range(projected_carrier.port_count):
        for other in projected_carrier.neighbours(port):
            if other > port:
                shells_axis.plot(
                    [flat[port, 0], flat[other, 0]],
                    [flat[port, 1], flat[other, 1]],
                    color="#9AA9B8",
                    linewidth=0.9,
                    zorder=1,
                )
    for step in range(len(distribution)):
        members = [port for port in range(projected_carrier.port_count) if distances[port] == step]
        shells_axis.scatter(
            flat[members, 0],
            flat[members, 1],
            s=250,
            color=shell_colours.get(step, GREY),
            marker=shell_markers[step],
            edgecolor=INK,
            zorder=3,
            label=f"{step}: {distribution[step]}",
        )
    for port in range(projected_carrier.port_count):
        shells_axis.text(
            flat[port, 0],
            flat[port, 1],
            str(port),
            ha="center",
            va="center",
            fontsize=10,
            fontweight="bold",
            color="white" if distances[port] in (0, 1) else BLACK,
            zorder=4,
        )
    shells_axis.margins(x=0.09, y=0.09)
    shells_axis.set_aspect("equal")
    shells_axis.set_axis_off()
    shells_axis.legend(
        loc="upper center",
        bbox_to_anchor=(0.5, 0.02),
        ncol=4,
        fontsize=10,
        title=f"Distance: ports  ·  $b={intersection[0]}$, $c={intersection[1]}$",
        title_fontsize=10,
        markerscale=0.6,
        columnspacing=0.75,
    )
    _panel_title(shells_axis, "B", "Graph-distance shells of port 0")

    # --- panel 3: the subgraph census -------------------------------------
    census_names = {
        "triangles": "triangles",
        "pentagons": "induced $5$-cycles",
        "perfect_matchings": "perfect matchings",
        "hamiltonian_cycles": "Hamiltonian cycles",
    }
    census_labels = [census_names.get(key, key.replace("_", " ")) for key in census]
    census_positions = list(range(len(census)))
    census_values = list(census.values())
    census_axis.scatter(
        census_values,
        census_positions,
        s=65,
        color=BLUE,
        zorder=3,
        edgecolor="white",
        linewidth=0.7,
    )
    for position, count in zip(census_positions, census_values):
        census_axis.annotate(
            _count_text(count),
            (count, position),
            textcoords="offset points",
            xytext=(5, 0),
            ha="left",
            va="center",
            fontsize=11,
            color=INK,
        )
    census_axis.set_xscale("log")
    census_axis.axvline(face_count, color=VERMILLION, linestyle="--", linewidth=1.3)
    census_axis.text(
        face_count * 1.15,
        3.1,
        f"{face_count} faces",
        fontsize=10.5,
        color=VERMILLION,
        va="center",
    )
    census_axis.set_yticks(census_positions)
    census_axis.set_yticklabels(census_labels, fontsize=10.5)
    census_axis.set_ylim(len(census) - 0.55, -0.45)
    census_axis.set_xlim(8.0, max(census_values) * 4.0)
    census_axis.set_xlabel("Count (log scale)", fontsize=11)
    _panel_title(census_axis, "C", "Subgraph census")
    census_axis.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())

    # --- panel 4: the dual pair -------------------------------------------
    dual_axis.set_axis_off()
    _panel_title(dual_axis, "D", "FCC Voronoi cell and its dual")

    cell_edges = set()
    for face in cell["faces"]:
        for index, vertex in enumerate(face):
            following = face[(index + 1) % len(face)]
            cell_edges.add((min(vertex, following), max(vertex, following)))
    cuboctahedron_vertices = [geometry.to_xyz(site) for site in geometry.cuboctahedron_neighbors()]
    columns = (
        (
            -0.55,
            cell["vertices"],
            sorted(cell_edges),
            GREEN,
            "Voronoi cell",
            (
                cell["vertex_count"],
                f"{cell['face_count']} rhombi",
                cell["edge_count"],
                cell_tetravolume,
            ),
        ),
        (
            1.35,
            cuboctahedron_vertices,
            geometry.cuboctahedron_edges(),
            BLUE,
            "Cuboctahedron",
            (
                cuboctahedron["vertices"],
                f"{len(cuboctahedron_face_counts['triangles'])} triangles + "
                f"{len(cuboctahedron_face_counts['squares'])} squares",
                cuboctahedron_edge_count,
                cuboctahedron_tetravolume,
            ),
        ),
    )
    rows = (0.02, -0.21, -0.43, -0.65, -0.87)
    for label, y in zip(("Vertices", "Faces", "Edges", "Tetravolumes"), rows[1:], strict=True):
        dual_axis.text(-2.35, y, label, ha="left", va="center", fontsize=10.5, color=INK)
    for centre, vertices, edges, colour, name, entries in columns:
        _draw_wireframe(dual_axis, vertices, edges, (centre, 0.68), 0.50, colour)
        dual_axis.text(
            centre,
            rows[0],
            name,
            ha="center",
            va="center",
            fontsize=10.5,
            color=colour,
            fontweight="bold",
        )
        for y, entry in zip(rows[1:], entries, strict=True):
            dual_axis.text(
                centre, y, str(entry), ha="center", va="center", fontsize=10.5, color=INK
            )
    dual_axis.hlines(rows[0] - 0.11, -2.35, 2.35, color=GREY, linewidth=0.6, alpha=0.5)
    dual_axis.set_xlim(-2.4, 2.4)
    dual_axis.set_ylim(-1.24, 1.25)
    dual_axis.set_aspect("equal", adjustable="box")
    dual_axis.text(
        0.0,
        -1.12,
        f"Volume ratio (dual / Voronoi) = {volume_ratio}",
        ha="center",
        va="center",
        fontsize=10.5,
        color=INK,
    )

    return _save(
        figure,
        "fig_network.png",
        f"Four panels. A compares the full Gaussian contrast variance at the carrier's graph "
        f"distances, {_enumerated(str(entry[1]) for entry in pair_shells)}, with smaller hatched "
        f"bars for the lowest-mode contribution, approximately "
        f"{_enumerated(f'{float(value):.3f}' for value in lowest)}. The axis gives pair counts "
        "and the title gives "
        f"the Kirchhoff index {kirchhoff}. B labels the numbered carrier ports by graph distance "
        "from port zero using different marker shapes and colours. Its legend gives each shell "
        "count and the intersection array. C places the counts of triangles, induced five-cycles, "
        "matchings and Hamiltonian cycles on a log axis with a reference line at the face count. "
        "D projects the FCC Voronoi cell and its cuboctahedral dual and labels their vertices, "
        f"faces, edges and exact tetravolumes. The dual to Voronoi volume ratio is {volume_ratio}.",
    )


def vertex_shells_figure() -> Path:
    """The carrier's shells around a port against the IVM's lattice shells."""
    adjacency = [[int(value) for value in row] for row in icosahedral_carrier().adjacency_matrix()]
    carrier_shells = network.distance_distribution(adjacency)
    indices = (1, 2, 3)
    carrier_counts = carrier_shells[1:4]
    lattice_counts = tuple(lattice.shell_count(k) for k in indices)
    outward, homing = network.intersection_array(adjacency)
    figure, axis = plt.subplots(figsize=(8.8, 3.7))
    axis.hlines(
        indices, carrier_counts, lattice_counts, color=GREY, alpha=0.6, linewidth=1.5, zorder=2
    )
    for counts, marker, colour, alignment, offset, label in (
        (carrier_counts, "o", BLUE, "right", -8, "Carrier ports at graph distance $k$"),
        (lattice_counts, "s", GREEN, "left", 8, "IVM sites on coordination shell $k$"),
    ):
        axis.scatter(
            counts,
            indices,
            marker=marker,
            color=colour,
            s=85,
            edgecolor="white",
            linewidth=0.7,
            label=label,
            zorder=3,
        )
        for k, count in zip(indices, counts, strict=True):
            axis.annotate(
                str(count),
                (count, k),
                textcoords="offset points",
                xytext=(offset, 0),
                ha=alignment,
                va="center",
                fontsize=12,
                color=INK,
            )
    axis.set_xscale("log")
    axis.set_xticks([1, 2, 5, 10, 20, 50, 100], ["1", "2", "5", "10", "20", "50", "100"])
    axis.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    axis.set_xlim(0.7, max(lattice_counts) * 1.7)
    axis.set_yticks(indices, [f"$k={k}$" for k in indices], fontsize=11)
    axis.set_ylim(max(indices) + 0.51, min(indices) - 0.51)
    axis.set_xlabel("Number of ports or sites (log scale)")
    axis.grid(False, axis="y")
    _panel_title(axis, None, f"Carrier intersection array  ·  $b={outward}$, $c={homing}$", pad=33)
    axis.legend(loc="lower left", bbox_to_anchor=(0, 1.0), ncol=2, fontsize=10, borderaxespad=0.2)
    return _save(
        figure,
        "fig_vertex_shells.png",
        "Three rows match the graph-distance index and the lattice-shell index on a logarithmic "
        "count axis. Connected circles and squares show the two counts within each row. The "
        f"carrier's ports number {carrier_counts[0]}, {carrier_counts[1]} and {carrier_counts[2]} at "
        "graph distances one, two and three. The IVM lattice's shells hold "
        f"{lattice_counts[0]}, {lattice_counts[1]} and {lattice_counts[2]} sites at the same indices, "
        "and all three pairs differ. The "
        f"carrier is distance-regular with intersection array b = {outward}, c = {homing}, and "
        f"diameter {len(carrier_shells) - 1}.",
    )


def conjugation_figure() -> Path:
    """What Galois conjugation fixes (the counts) and what it moves (the volumes)."""
    values = as_dict()
    fixed = (
        ("spanning trees", int(values["carrier.tree_number"])),
        ("automorphisms", int(values["symmetry.group_order"])),
        ("sheaf obstructions", int(values["sheaf.h1"])),
        ("triangles", int(values["carrier.triangles"])),
    )
    exact = geometry.icosahedron_tetravolume_exact()
    volume = float(exact["tetravolume"])
    conjugate = float(exact["conjugate_tetravolume"])
    norm = exact["norm"]
    figure, (left, right) = plt.subplots(
        1, 2, figsize=(9.5, 3.95), gridspec_kw={"width_ratios": (1.2, 1.0)}
    )
    names = [name for name, _ in fixed]
    counts = [value for _, value in fixed]
    positions = np.arange(len(names))
    left.scatter(counts, positions, color=BLUE, s=85, edgecolor="white", linewidth=0.7, zorder=3)
    left.set_xscale("log")
    left.set_xlim(1.0, max(counts) * 8.0)
    left.set_yticks(positions, names, fontsize=11)
    left.set_ylim(len(names) - 0.5, -0.5)
    left.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    for row, count in zip(positions, counts):
        left.annotate(
            _count_text(count),
            (count, row),
            textcoords="offset points",
            xytext=(5, 0),
            ha="left",
            va="center",
            fontsize=10.5,
        )
    left.set_xlabel("Integer count (log scale)")
    _panel_title(left, "A", r"Integer counts fixed by $\sqrt{5}\mapsto-\sqrt{5}$")
    bars = right.barh(
        ("icosahedron", "conjugate"),
        (volume, conjugate),
        color=(BLUE, VERMILLION),
        height=0.32,
        zorder=2,
    )
    right.set_xlim(0.0, max(volume, conjugate) * 1.22)
    for bar, value in zip(bars, (volume, conjugate)):
        right.annotate(
            f"≈ {value:.5g}",
            (value, bar.get_y() + bar.get_height() / 2),
            textcoords="offset points",
            xytext=(5, 0),
            ha="left",
            va="center",
            fontsize=10.5,
        )
    right.set_ylim(1.57, -0.53)
    right.set_xlabel("Tetravolume")
    _panel_title(right, "B", "Tetravolume changes")
    right.grid(False, axis="y")
    right.text(
        0.38,
        0.51,
        f"Exact norm  ·  T · T\u2032 = {norm}",
        transform=right.transAxes,
        ha="center",
        va="center",
        fontsize=11,
        color=INK,
        bbox={"facecolor": "#F1F5F9", "edgecolor": SKY, "boxstyle": "round,pad=0.35"},
    )
    return _save(
        figure,
        "fig_conjugation.png",
        "Two panels. Panel A: points on a logarithmic axis for the counting invariants that "
        f"conjugating the square root of five fixes: the spanning-tree count {counts[0]}, the "
        f"automorphism group order {counts[1]}, the {counts[2]} sheaf obstructions and the "
        f"{counts[3]} triangles. Panel B: horizontal bars on a linear axis give the "
        "icosahedron's "
        f"tetravolume approximately {volume:.5g} and its conjugate approximately "
        f"{conjugate:.5g}. Their product is annotated as the exact norm {norm}.",
    )


def families_figure() -> Path:
    """The solids the phrase twelve-around-one can name, separated by their counts."""
    carrier = icosahedral_carrier()
    ico_adjacency = [[int(value) for value in row] for row in carrier.adjacency_matrix()]
    cubo_adjacency = lattice.cuboctahedron_adjacency()
    ico_degree = int(sum(ico_adjacency[0]))
    cubo_degree = int(sum(cubo_adjacency[0]))
    ico_edges = len(carrier.edges)
    cubo_edges = len(lattice.cuboctahedron_edges())
    cubo_faces = lattice.cuboctahedron_faces()
    cubo_triangles = len(cubo_faces["triangles"])
    cubo_squares = len(cubo_faces["squares"])
    ico_triangles = len(carrier.faces)
    ico_trees = invariants.spanning_tree_number(carrier)
    cubo_trees = invariants.spanning_tree_number_of_adjacency(cubo_adjacency)
    ico_volume = float(geometry.icosahedron_tetravolume_exact()["tetravolume"])
    cubo_volume = lattice.cuboctahedron_volume()
    cubo_root = math.isqrt(cubo_trees)
    figure, (left, right) = plt.subplots(
        1, 2, figsize=(9.6, 4.2), gridspec_kw={"width_ratios": (1.15, 1.0)}
    )
    names = ("Carrier", "Cuboctahedron")
    colours = (VERMILLION, BLUE)
    _, carrier_view = _carrier_view()
    cubo_vertices = [geometry.to_xyz(site) for site in lattice.cuboctahedron_neighbors()]
    columns = (2.95, 4.70)
    for x, vertices, edges, name, colour in zip(
        columns,
        (carrier_view, cubo_vertices),
        (carrier.edges, lattice.cuboctahedron_edges()),
        names,
        colours,
    ):
        _draw_wireframe(left, vertices, edges, (x, 3.48), 0.53, colour)
        left.text(x, 2.72, name, ha="center", color=INK, fontsize=11, fontweight="bold")
    rows = (
        ("Neighbours", ico_degree, cubo_degree),
        ("Edges", ico_edges, cubo_edges),
        ("Triangles", ico_triangles, cubo_triangles),
        ("Squares", 0, cubo_squares),
        ("Tetravolumes", f"≈ {ico_volume:.5g}", cubo_volume),
    )
    for y, (field, ico, cubo) in zip(np.linspace(2.21, 0.27, len(rows)), rows):
        left.hlines(y + 0.23, 0.08, 5.55, color=GREY, alpha=0.30, linewidth=0.7)
        left.text(0.10, y, field, color=INK, fontsize=11, va="center")
        for x, value in zip(columns, (ico, cubo)):
            left.text(x, y, str(value), color=INK, fontsize=11, va="center", ha="center")
    left.set(xlim=(0, 5.6), ylim=(0, 4.15), aspect="equal")
    left.set_axis_off()
    _panel_title(left, "A", "Incidence and volume")

    right.set_xscale("log")
    right.set_xlim(cubo_trees * 0.85, ico_trees * 1.8)
    right.set_ylim(1.55, -0.62)
    right.set_yticks((0, 1), names, fontsize=10.5)
    right.set_xticks((3e5, 1e6, 3e6), ("300k", "1M", "3M"))
    right.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    for value, label, row, colour, marker in (
        (ico_trees, _count_text(ico_trees), 0, colours[0], "o"),
        (cubo_trees, f"{_count_text(cubo_trees)} = ${cubo_root}^2$", 1, colours[1], "s"),
    ):
        right.scatter(
            value,
            row,
            color=colour,
            marker=marker,
            s=94,
            linewidth=0.75,
            edgecolor="white",
            zorder=3,
        )
        right.annotate(
            label,
            (value, row),
            textcoords="offset points",
            xytext=(0, 10),
            ha="right" if row == 0 else "left",
            va="bottom",
            fontsize=11,
            color=INK,
        )
    tree_ratio = Fraction(ico_trees, cubo_trees)
    right.text(
        0.51,
        0.52,
        f"Carrier / cuboctahedron = {tree_ratio}",
        transform=right.transAxes,
        ha="center",
        va="center",
        fontsize=11,
        color=INK,
        bbox={"facecolor": "white", "edgecolor": "none", "pad": 3},
    )
    _panel_title(right, "B", "Spanning trees of each graph")
    right.set_xlabel("Exact count (log scale)")
    return _save(
        figure,
        "fig_families.png",
        "Two panels. Panel A: wireframes and aligned counts compare the cuboctahedron with the "
        "carrier's "
        f"icosahedron: degree {cubo_degree} against {ico_degree}, edges {cubo_edges} against "
        f"{ico_edges}, triangles {cubo_triangles} against {ico_triangles}, and squares "
        f"{cubo_squares} against zero. The tetravolumes are {cubo_volume} and approximately "
        f"{ico_volume:.5g}, each in tetrahedral units at its own edge length. Panel B: the "
        f"spanning-tree counts are {ico_trees} for the carrier and {cubo_trees} for the "
        f"cuboctahedron, which is {cubo_root} squared, on a logarithmic axis. Their ratio "
        f"from carrier to cuboctahedron is {tree_ratio}.",
    )


def sandwich_figure() -> Path:
    """The surprise sandwich and the functionals that share the name free energy."""
    dictionary = by_key()["free-energy-dictionary"].run().values
    collision = by_key()["free-energy-name-collision"].run().values
    lower = float(dictionary["sandwich_lower"])
    upper = float(dictionary["sandwich_upper"])
    bayesian = float(dictionary["bayesian_surprise"])
    interface = float(collision["interface_energy_minimised_over_interior"])
    surprisal = float(collision["normalised_record_surprisal"])
    raw_potential = float(collision["unnormalised_record_potential"])
    minus = "−"

    def signed(value: float) -> str:
        return f"{value:.4g}".replace("-", minus)

    figure, (left, right) = plt.subplots(1, 2, figsize=(9.5, 3.65))
    span = upper - lower
    left.hlines(0.50, lower, upper, color=SKY, linewidth=8, zorder=1)
    left.vlines([lower, upper], 0.42, 0.58, color=BLUE, linewidth=2)
    left.scatter(
        bayesian,
        0.50,
        color=VERMILLION,
        marker="D",
        s=90,
        edgecolor="white",
        linewidth=1.1,
        zorder=3,
    )
    left.text(
        bayesian,
        0.36,
        f"Bayesian surprise\n{signed(bayesian)}",
        ha="center",
        va="top",
        fontsize=10.5,
        color=VERMILLION,
    )
    for value, name in ((lower, "Lower bound"), (upper, "Upper bound")):
        left.text(
            value,
            0.64,
            f"{name}\n{signed(value)}",
            ha="center",
            va="bottom",
            fontsize=10.5,
            color=BLUE,
        )
    left.set_xlim(lower - 0.25 * span, upper + 0.25 * span)
    left.set_ylim(0.0, 1.0)
    left.set_yticks([])
    left.spines["left"].set_visible(False)
    left.grid(False)
    left.set_xlabel("Information (nats)")
    _panel_title(left, "A", "Bounds on record-change surprise")

    entries = (
        ("normalised\nrecord surprisal", surprisal, GREEN),
        ("unnormalised\nrecord potential", raw_potential, BLUE),
        ("minimum\ninterface energy", interface, VERMILLION),
    )
    values = [value for _, value, _ in entries]
    right.axvline(0.0, color=BLACK, linewidth=0.8)
    for index, (_, value, color) in enumerate(entries):
        right.hlines(index, 0, value, color=color, linewidth=2)
        right.scatter(
            value,
            index,
            color=color,
            marker=("s", "D", "o")[index],
            s=66,
            edgecolor="white",
            linewidth=0.8,
            zorder=3,
        )
        right.annotate(
            signed(value),
            (value, index),
            ha="left" if value >= 0 else "right",
            va="center",
            fontsize=10,
            xytext=(7 if value >= 0 else -7, 0),
            textcoords="offset points",
        )
    right.set_xlim(min(values) * 1.9, max(values) * 1.47)
    right.set_yticks(range(len(entries)), [name.capitalize() for name, _, _ in entries])
    right.set_ylim(len(entries) - 0.45, -0.5)
    right.grid(False, axis="y")
    right.set_xlabel("Value in the carrier model")
    _panel_title(right, "B", "Three quantities at fixed records")
    return _save(
        figure,
        "fig_sandwich.png",
        "Two panels read from the executed probes. Panel A: the sandwich interval with "
        f"its lower bound {lower:.7g} and upper bound {upper:.7g}, and the record-change "
        f"Bayesian surprise {bayesian:.7g} marked inside it. Panel B: three values at fixed "
        "records on the carrier: "
        f"minimum interface energy {interface:.7g}, unnormalised record potential "
        f"{raw_potential:.7g}, and normalised record surprisal {surprisal:.7g}.",
    )


def schedule_figure() -> Path:
    """The centered contrast between two schedules, one exact fraction per step."""
    steps_list = list(range(1, 13))
    exact_values = [controls.affine_path_contrast_exact(steps=step) for step in steps_list]
    contrasts = [float(value) for value in exact_values]
    peak = int(np.argmax(contrasts))
    figure, axis = plt.subplots(figsize=(9.4, 3.8))
    axis.plot(
        steps_list,
        contrasts,
        color=BLUE,
        marker="o",
        linewidth=1.65,
        markeredgecolor="white",
        markeredgewidth=0.8,
        markersize=5.5,
        linestyle=":",
        zorder=2,
    )
    axis.scatter(
        [steps_list[peak], steps_list[-1]],
        [contrasts[peak], contrasts[-1]],
        marker="D",
        color=VERMILLION,
        s=73,
        edgecolor="white",
        linewidth=0.9,
        zorder=3,
    )
    axis.annotate(
        f"Peak  {contrasts[peak]:.3g}",
        (steps_list[peak], contrasts[peak]),
        textcoords="offset points",
        xytext=(12, 5),
        fontsize=10.5,
        color=VERMILLION,
    )
    axis.annotate(
        f"Step {steps_list[-1]} ≈ {contrasts[-1]:.5f}",
        (steps_list[-1], contrasts[-1]),
        ha="right",
        va="bottom",
        fontsize=10.5,
        color=VERMILLION,
        xytext=(steps_list[-1] - 0.25, 0.13),
        arrowprops={"arrowstyle": "-", "color": VERMILLION, "lw": 1.1},
    )
    axis.set_xticks(steps_list)
    axis.set_yscale("log")
    axis.set_yticks([0.02, 0.05, 0.10, 0.20, 0.50], ["0.02", "0.05", "0.10", "0.20", "0.50"])
    axis.minorticks_off()
    axis.set_ylim(0.015, max(contrasts) * 1.48)
    axis.grid(False, axis="x")
    axis.set_xlabel("Affine iteration step")
    axis.set_ylabel("Absolute contrast difference\n(log scale)")
    _panel_title(axis, None, "Full and half-damped schedules share a fixed point")
    return _save(
        figure,
        "fig_schedule.png",
        "The absolute difference between the full and the half-damped schedules' centered "
        "contrasts on a log scale, one point per step count from one to twelve. The schedules "
        f"share each fixed-point answer. The contrast difference peaks at step {steps_list[peak]} "
        f"and then falls to {contrasts[-1]:.7g}, exactly {exact_values[-1]} after twelve steps.",
    )


def _convex_hull(points: list[tuple[float, float]]) -> list[tuple[float, float]]:
    """Andrew's monotone chain; the hull of a finite planar point set, counter-clockwise."""
    unique = sorted(set(points))
    if len(unique) < 3:
        return unique

    def cross(origin, a, b):
        return (a[0] - origin[0]) * (b[1] - origin[1]) - (a[1] - origin[1]) * (b[0] - origin[0])

    lower: list[tuple[float, float]] = []
    for point in unique:
        while len(lower) >= 2 and cross(lower[-2], lower[-1], point) <= 0:
            lower.pop()
        lower.append(point)
    upper: list[tuple[float, float]] = []
    for point in reversed(unique):
        while len(upper) >= 2 and cross(upper[-2], upper[-1], point) <= 0:
            upper.pop()
        upper.append(point)
    return lower[:-1] + upper[:-1]


def shell_gauge_figure() -> Path:
    """Compare polyhedral coordination shells with spherical Gaussian KL levels."""
    bound = as_dict()
    window = 6
    shared_levels = tuple(int(level) for level in bound["shell.shared_free_energy_levels"])
    shell_range = range(1, int(bound["shell.gauge_checked_through"]) + 1)

    # --- left: the plane u3 = 0 of D3 coloured by the closed-form gauge -----
    slice_points: dict[tuple[int, int], int] = {}
    for site in geometry.sites_through_shell(window):
        halved = [int(value) // 2 for value in geometry.to_xyz(site)]
        if halved[2] == 0 and abs(halved[0]) <= window and abs(halved[1]) <= window:
            slice_points[(halved[0], halved[1])] = geometry.cuboctahedral_gauge(site)
    expected = sum(
        1
        for u1 in range(-window, window + 1)
        for u2 in range(-window, window + 1)
        if (u1 + u2) % 2 == 0
    )
    if len(slice_points) != expected:
        raise RuntimeError(
            f"expected {expected} lattice points in the slice, got {len(slice_points)}"
        )
    xs = np.array([point[0] for point in slice_points])
    ys = np.array([point[1] for point in slice_points])
    gauges = np.array(list(slice_points.values()))

    figure, (left, right) = plt.subplots(
        1, 2, figsize=(10.5, 5.05), gridspec_kw={"width_ratios": (1.0, 1.18)}
    )
    cmap = plt.get_cmap("viridis", window + 1)
    scatter = left.scatter(
        xs,
        ys,
        c=gauges,
        cmap=cmap,
        vmin=-0.5,
        vmax=window + 0.5,
        s=46,
        edgecolor="white",
        linewidth=0.6,
        zorder=4,
    )
    colourbar = figure.colorbar(scatter, ax=left, ticks=range(window + 1), fraction=0.046, pad=0.02)
    colourbar.set_label("Shell index $g(u)$")
    for k in range(1, window + 1):
        ring = [point for point, value in slice_points.items() if value == k]
        hull = _convex_hull([(float(a), float(b)) for a, b in ring])
        hull.append(hull[0])
        left.plot(
            [p[0] for p in hull],
            [p[1] for p in hull],
            color=GREY,
            linewidth=0.9,
            zorder=2,
            label="shell boundary $g=k$" if k == 1 else None,
        )
    demo_k = math.isqrt(min(shared_levels) // 4)
    theta = np.linspace(0.0, 2.0 * math.pi, 400)
    circles = (
        (2 * demo_k**2, VERMILLION, "-", f"$F={2 * demo_k**2}$"),
        (4 * demo_k**2, VERMILLION, ":", f"$F={4 * demo_k**2}$"),
        (max(shared_levels), BLUE, "--", f"Shared $F={max(shared_levels)}$"),
    )
    for level, colour, style, label in circles:
        radius = math.sqrt(level / 2.0)  # F = 2 |u|^2 on the halved lattice
        left.plot(
            radius * np.cos(theta),
            radius * np.sin(theta),
            color=colour,
            linestyle=style,
            linewidth=2.1,
            zorder=3,
            label=label,
        )
    left.set_aspect("equal")
    left.set_xlim(-window - 0.8, window + 0.8)
    left.set_ylim(-window - 0.8, window + 0.8)
    left.set_xticks(range(-window, window + 1, 2))
    left.set_yticks(range(-window, window + 1, 2))
    left.set_xlabel("$u_1$")
    left.set_ylabel("$u_2$")
    _panel_title(left, "A", "Shells and KL contours in the $u_3=0$ slice")
    left.grid(False)
    left.legend(
        loc="upper center",
        bbox_to_anchor=(0.5, -0.14),
        ncol=2,
        fontsize=10,
        handlelength=1.65,
        columnspacing=1.0,
    )

    # --- right: the range of F on each shell --------------------------------
    shared: dict[Fraction, set[int]] = {}
    per_shell: dict[int, list[Fraction]] = {}
    vertex_counts = []
    for k in shell_range:
        energies = [Fraction(geometry.squared_norm(site), 2) for site in geometry.generate_shell(k)]
        levels = sorted(set(energies))
        per_shell[k] = levels
        vertex_counts.append(sum(1 for value in energies if value == 4 * k * k))
        for level in levels:
            shared.setdefault(level, set()).add(k)
    ks = np.array(list(shell_range))
    lows = np.array([float(per_shell[k][0]) for k in shell_range])
    highs = np.array([float(per_shell[k][-1]) for k in shell_range])
    right.bar(
        ks,
        highs - lows,
        bottom=lows,
        width=0.46,
        color=SKY,
        alpha=0.30,
        zorder=1,
        label="Min–max span",
    )
    single_x, single_y, shared_x, shared_y = [], [], [], []
    for k in shell_range:
        for level in per_shell[k]:
            if len(shared[level]) > 1:
                shared_x.append(k)
                shared_y.append(float(level))
            else:
                single_x.append(k)
                single_y.append(float(level))
    right.scatter(single_x, single_y, s=6, color=BLUE, zorder=3, label="Unique to one shown shell")
    right.plot(
        shared_x,
        shared_y,
        linestyle="none",
        marker="_",
        markersize=8,
        markeredgewidth=1.15,
        color=VERMILLION,
        zorder=4,
        label="Shared by shown shells",
    )
    curve = np.linspace(ks.min() - 0.3, ks.max() + 0.3, 100)
    right.plot(
        curve,
        2.0 * curve**2,
        color=VERMILLION,
        linewidth=1.6,
        zorder=2,
        label="Lower bound $2k^2$",
    )
    right.plot(
        curve,
        4.0 * curve**2,
        color=BLACK,
        linewidth=1.6,
        linestyle="--",
        zorder=2,
        label="Maximum $4k^2$",
    )
    witness = max(shared_levels)
    witness_shells = sorted(shared[Fraction(witness)])
    right.hlines(
        witness,
        witness_shells[0],
        witness_shells[-1],
        color=BLUE,
        linestyle="--",
        linewidth=1.65,
        zorder=3,
    )
    right.annotate(
        f"$F={witness}$",
        (witness_shells[-1], witness),
        xytext=(9, -13),
        textcoords="offset points",
        color=BLUE,
        fontsize=10,
    )
    right.set_xticks(list(shell_range))
    right.set_xlim(0.45, shell_range[-1] + 0.60)
    right.set_xlabel("Coordination shell $k$")
    right.set_ylabel("Gaussian KL (nats)")
    _panel_title(right, "B", "Divergence at each coordination shell")
    right.legend(
        loc="upper left",
        fontsize=10,
        ncol=2,
        handlelength=1.5,
        columnspacing=0.8,
        handletextpad=0.5,
        borderaxespad=0.3,
    )
    right.grid(False, axis="x")
    if len(set(vertex_counts)) != 1:
        raise RuntimeError(f"the maximum 4k^2 is not attained at a constant count: {vertex_counts}")
    return _save(
        figure,
        "fig_shell_gauge.png",
        "Two panels compare coordination shells with unit-covariance Gaussian divergence. "
        "Left: the lattice points of "
        f"the face-centred cubic lattice D3 in the plane u3 equal to zero with both coordinates "
        f"between minus {window} and {window}, coloured by their closed-form coordination "
        "shell; the shell boundaries are drawn as nested squares in this slice, and three "
        f"circles are overlaid for the divergence levels {2 * demo_k**2:g}, "
        f"{4 * demo_k**2:g} and {max(shared_levels):g}, so a shell is a polyhedral surface and a "
        "divergence level is a sphere that crosses several shells. Right: for shells one to "
        "twelve, a vertical bar from the smallest to the largest divergence on the shell, a mark "
        "for every distinct level with horizontal ticks marking levels shared among the "
        "displayed shells, and the "
        f"curves two k squared and four k squared; the maximum four k squared is attained at "
        f"exactly {vertex_counts[0]} sites on every shell, the twelve vertices. An upper bound "
        f"on divergence bounds the shell index. A horizontal dashed line links the shells "
        f"{_enumerated(witness_shells)} at the same divergence {witness} shown on the left.",
    )


def extended_claims_figure() -> Path:
    """Show the checked repair, record, dual, and lattice comparisons."""
    figure, axes = plt.subplots(2, 2, figsize=(10.4, 6.0))
    repair_axis, records_axis, dual_axis, shell_axis = axes.ravel()

    entry = native_dynamics.first_entry_census()
    repair = native_dynamics.repair_distance_lumping_census()
    mean_wait = int(Fraction(entry["mean_attempts"]))
    steps = range(6 * mean_wait + 1)
    transition = tuple(
        tuple(Fraction(value, repair["attempts_per_state"]) for value in row)
        for row in repair["attempt_count_matrix"]
    )
    mass = (Fraction(1), *(Fraction(0) for _ in transition[1:]))
    trajectory = []
    for _ in steps:
        trajectory.append(mass)
        mass = tuple(
            sum(probability * chance for probability, chance in zip(mass, column, strict=True))
            for column in zip(*transition, strict=True)
        )

    colours = ("#CBD5E1", BLUE, SKY, GREEN)
    repair_axis.stackplot(
        steps,
        *np.asarray(trajectory, dtype=float).T,
        colors=colours,
        labels=("Doubled", "Distance 1", "Distance 2", "Distance 3"),
    )
    stationary_at = steps[-1] + 1.6 * mean_wait
    bottom = 0.0
    for value, colour in zip(repair["stationary_class_masses"], colours, strict=True):
        height = float(Fraction(value))
        repair_axis.bar(stationary_at, height, width=0.58 * mean_wait, bottom=bottom, color=colour)
        bottom += height
    repair_ticks = list(range(0, steps[-1] + 1, mean_wait))
    repair_axis.set_xticks(
        [*repair_ticks, stationary_at], labels=[*(str(step) for step in repair_ticks), "Stationary"]
    )
    repair_axis.set(
        xlim=(0, stationary_at + 0.75 * mean_wait),
        ylim=(0, 1),
        xlabel="Fair-coin repair attempts",
        ylabel="Probability",
    )
    _panel_title(repair_axis, "A", "Repair from a doubled load")
    repair_axis.set_yticks((0, 0.25, 0.5, 0.75, 1))
    repair_axis.grid(False, axis="x")
    repair_axis.legend(
        loc="upper center",
        bbox_to_anchor=(0.5, -0.24),
        ncol=4,
        fontsize=10,
        handlelength=1.4,
        columnspacing=1.0,
    )

    record_census = free_energy.carrier_grounded_forest_census()
    layouts = record_census["triple_layouts"]
    optimum = record_census["best_triple_determinant"]
    greedy = max(value for value, _ in record_census["greedy_triple_determinants"])
    low = min(row[2] for row in layouts)
    span = optimum - low
    records_axis.set_xlim((low - 0.11 * span) / 1e6, (optimum + 0.55 * span) / 1e6)
    records_axis.set_yticks(
        range(len(layouts)),
        labels=[
            f"{'–'.join(map(str, distances))}  ·  {count}" for distances, count, _, _ in layouts
        ],
    )
    for y, (_, _, value, _) in enumerate(layouts):
        colour, marker, suffix = GREY, "o", ""
        if value == optimum:
            colour, marker, suffix = BLUE, "o", "  optimum"
        elif value == greedy:
            colour, marker, suffix = VERMILLION, "D", "  best greedy"
        records_axis.scatter(value / 1e6, y, s=65, marker=marker, color=colour, zorder=3)
        records_axis.annotate(
            f"{_count_text(value)}{suffix}",
            (value / 1e6, y),
            xytext=(8, 0),
            textcoords="offset points",
            va="center",
            fontsize=10,
            color=INK,
        )
    records_axis.invert_yaxis()
    records_axis.set(xlabel="Grounded determinant (millions)", ylabel="Distances · record sets")
    _panel_title(records_axis, "B", "Which records reduce volume most?")
    records_axis.grid(False, axis="y")

    dual_census = planar_duality.planar_duality_census()
    for y, key in enumerate(("carrier", "ivm")):
        row = dual_census[key]
        (primal,), (dual,) = row["primal_resistances"], row["dual_resistances"]
        # Primal and dual keep the colours of the other primal-dual figures.
        for start, width, colour, ink in ((0, primal, BLUE, "white"), (primal, dual, ORANGE, INK)):
            dual_axis.barh(y, float(width), left=float(start), height=0.49, color=colour, zorder=2)
            dual_axis.text(
                float(start + width / 2),
                y,
                str(width),
                va="center",
                ha="center",
                color=ink,
                fontsize=13,
                fontweight="bold",
                zorder=3,
            )
    dual_axis.set_yticks(
        (0, 1), labels=("Icosahedron and\ndodecahedron", "FCC shell and\nVoronoi cell")
    )
    dual_axis.set(xlim=(0, 1.02), ylim=(1.6, -0.6), xlabel="Variance across an edge")
    dual_axis.set_xticks((0, 0.25, 0.5, 0.75, 1))
    _panel_title(dual_axis, "C", "Primal and dual edge variances")
    dual_axis.grid(False, axis="y")
    dual_axis.legend(
        handles=[
            plt.Rectangle((0, 0), 1, 1, color=colour, label=label)
            for colour, label in ((BLUE, "Primal"), (ORANGE, "Dual"))
        ],
        loc="upper center",
        bbox_to_anchor=(0.5, -0.24),
        ncol=2,
        fontsize=10,
    )

    shell = network.cuboctahedral_resistance_geometry()
    classes = shell["pair_classes"]
    full = [float(row[2]) for row in classes]
    lowest = [float(row[3]) for row in classes]
    rows = range(len(classes))
    shell_axis.hlines(list(rows), lowest, full, color="#A2AFBD", linewidth=1.4)
    shell_axis.scatter(full, list(rows), color=BLUE, s=62, label="Full variance", zorder=3)
    shell_axis.scatter(
        lowest,
        list(rows),
        color="white",
        edgecolor=VERMILLION,
        marker="D",
        s=64,
        linewidth=1.6,
        label="Lowest modes",
        zorder=3,
    )
    for y, (_, _, variance, projected, _) in enumerate(classes):
        for value, offset, align in ((projected, -7, "right"), (variance, 7, "left")):
            shell_axis.annotate(
                str(value),
                (float(value), y),
                xytext=(offset, 0),
                textcoords="offset points",
                ha=align,
                va="center",
                fontsize=10,
            )
    shell_axis.set_yticks(
        list(rows),
        labels=[f"{distance}  ·  {chord}  ({count})" for distance, chord, _, _, count in classes],
    )
    shell_axis.set(
        xlim=(0, max(full) + 0.13),
        ylim=(len(classes) - 0.52, -0.48),
        xlabel="Unit-precision contrast variance",
        ylabel="Steps · chord² (pairs)",
    )
    shell_axis.grid(False, axis="y")
    _panel_title(shell_axis, "D", "Cuboctahedral pair contrasts")
    shell_axis.legend(loc="upper center", bbox_to_anchor=(0.5, -0.24), ncol=2, fontsize=10)

    pair_details = ", ".join(
        f"graph distance {distance} and squared chord {chord}: {count} pairs "
        f"with variances {variance} and {projected}"
        for distance, chord, variance, projected, count in classes
    )
    dual_details = ", and ".join(
        f"the {name} pair contributes {row['primal_resistances'][0]} and {row['dual_resistances'][0]}"
        for name, row in dual_census.items()
    )
    return _save(
        figure,
        "fig_extensions.png",
        f"Panel A shows distance probabilities over {steps[-1]} fair-coin repair attempts from a "
        "doubled "
        "load, with the stationary distribution shown as a separate bar. First binary entry "
        "always occurs at distance one. The stationary law places positive mass on all three "
        f"binary distances, with masses {_enumerated(repair['stationary_class_masses'][1:])}. "
        f"Panel B compares the grounded determinants for all {record_census['triples_checked']} "
        f"three-record placements by sorted pair distances. The largest determinant is {optimum:,}. "
        f"Greedy extension of an optimal antipodal pair reaches {greedy:,}. "
        f"Panel C shows matched primal and dual edge variances: {dual_details}, summing to one "
        f"for each pair. Panel D compares full variance and lowest-mode variance by edge-length-two "
        f"cuboctahedral pair class: {pair_details}.",
    )


def three_way_figure() -> Path:
    """Compare the four paired tests using the exact census values."""
    figure, axes = plt.subplots(2, 2, figsize=(10.3, 6.0))
    repair_axis, dual_axis, mode_axis, plane_axis = axes.ravel()
    carrier_name, fcc_name = "Carrier", "FCC shell"
    shells = (carrier_name, fcc_name)

    repair = native_dynamics.repair_contrast_lumping_census()
    (carrier_pair,) = repair["carrier"]["distance_two_witnesses"]
    fcc_pairs = repair["cuboctahedron"]["distance_two_witnesses"]
    repair_rows = [
        (carrier_name, carrier_pair, BLUE, "o"),
        *((f"FCC · chord² {pair[1]}", pair, VERMILLION, "D") for pair in fcc_pairs),
    ]
    for y, (_, (_, _, _, _, probability), colour, marker) in enumerate(repair_rows):
        value = float(Fraction(probability))
        repair_axis.hlines(y, 0, value, color=colour, linewidth=1.7)
        repair_axis.scatter(value, y, marker=marker, color=colour, s=64, zorder=3)
        repair_axis.annotate(
            probability,
            (value, y),
            xytext=(8, 0),
            textcoords="offset points",
            va="center",
            fontsize=11,
            fontweight="bold",
        )
    repair_axis.set_yticks(range(len(repair_rows)), labels=[row[0] for row in repair_rows])
    repair_axis.set_xticks((0, 0.025, 0.05, 0.075, 0.10), labels=("0", "2.5%", "5%", "7.5%", "10%"))
    repair_axis.set(
        xlim=(0, 0.107),
        ylim=(len(repair_rows) - 0.5, -0.5),
        xlabel="Chance of adjacency in one attempt",
    )
    _panel_title(repair_axis, "A", "Repair from distance two")
    repair_axis.grid(False, axis="y")

    duality = weighted_duality.weighted_planar_duality_census()
    dual_rows = []
    for name, key in zip(shells, ("carrier", "ivm"), strict=True):
        row = duality[key]
        for policy, field in (
            ("reciprocal", "reciprocal_dual_variance"),
            ("copied", "copied_dual_variance"),
        ):
            dual_rows.append((f"{name} · {policy}", row["primal_variance"], row[field]))
    dual_positions = (0, 1, 2.35, 3.35)
    for y, (_, primal, dual) in zip(dual_positions, dual_rows, strict=True):
        segments = ((0, primal, BLUE, "white"), (primal, dual, ORANGE, INK))
        for left, fraction, colour, ink in segments:
            dual_axis.barh(
                y,
                float(fraction),
                left=float(left),
                height=0.58,
                color=colour,
                edgecolor="white",
                linewidth=0.5,
                zorder=2,
            )
            if fraction < Fraction(1, 4):  # too narrow for its label: write it after the bar
                dual_axis.annotate(
                    str(fraction),
                    (float(left + fraction), y),
                    xytext=(6, 0),
                    textcoords="offset points",
                    ha="left",
                    va="center",
                    color=INK,
                    fontsize=11,
                    fontweight="bold",
                    zorder=4,
                )
            else:
                dual_axis.text(
                    float(left + fraction / 2),
                    y,
                    str(fraction),
                    ha="center",
                    va="center",
                    color=ink,
                    fontsize=11,
                    fontweight="bold",
                    zorder=4,
                )
    dual_axis.axvline(1, color=INK, linewidth=1.15, linestyle="--", zorder=1)
    dual_axis.set_yticks(dual_positions, labels=[row[0] for row in dual_rows])
    dual_axis.set_xticks((0, 0.5, 1, 1.5))
    dual_axis.set(
        xlim=(0, 1.65), ylim=(3.85, -0.5), xlabel="Normalised variance at the changed seam"
    )
    _panel_title(dual_axis, "B", "Weighted primal–dual balance")
    dual_axis.grid(False, axis="y")
    dual_axis.legend(
        handles=[
            plt.Rectangle((0, 0), 1, 1, color=colour, label=label)
            for colour, label in ((BLUE, "Primal"), (ORANGE, "Dual"))
        ],
        loc="upper center",
        bbox_to_anchor=(0.5, -0.23),
        ncol=2,
    )

    modes = quadratic_modes.quadratic_mode_census()
    mode_values = [
        (modes[key]["variance"][0], modes[key]["variance"][2]) for key in ("carrier", "fcc")
    ]
    for index, (label, colour, shift, hatch) in enumerate(
        (("Diagonal", GREEN, -0.20, ""), ("Off-diagonal", PURPLE, 0.20, "/")),
    ):
        values = [row[index] for row in mode_values]
        positions = [group + shift for group in range(len(shells))]
        bars = mode_axis.bar(
            positions,
            [float(value) for value in values],
            width=0.34,
            color=colour,
            edgecolor=INK,
            linewidth=0.5,
            label=label,
            hatch=hatch,
        )
        mode_axis.bar_label(
            bars, labels=[str(value) for value in values], padding=3, fontsize=11, fontweight="bold"
        )
    mode_axis.set_xticks(range(len(shells)), labels=shells)
    mode_axis.set_yticks((0, 0.05, 0.10, 0.15))
    mode_axis.set(xlim=(-0.55, 1.55), ylim=(0, 0.194), ylabel="Variance of a unit coefficient")
    _panel_title(mode_axis, "C", "Gaussian quadratic modes")
    mode_axis.grid(False, axis="x")
    mode_axis.legend(loc="upper center", bbox_to_anchor=(0.5, -0.13), ncol=2)

    planes = geometric_screening.central_plane_blanket_census()
    plane_values = []
    for y, key in enumerate(("icosahedron", "cuboctahedron")):
        total = planes[key]["vertex_spanned_planes"]
        screened = planes[key]["screening_planes"]
        crossed = total - screened
        plane_values.append((screened, crossed))
        for left, count, colour, label in (
            (0, screened, BLUE, "screened"),
            (screened, crossed, VERMILLION, "crossed"),
        ):
            if count:
                plane_axis.barh(y, count, left=left, color=colour, height=0.48)
                plane_axis.annotate(
                    f"{count} {label}",
                    (left + count, y),
                    xytext=(7, 0),
                    textcoords="offset points",
                    va="center",
                    fontsize=11,
                    fontweight="bold",
                )
    plane_axis.set_yticks(range(len(shells)), labels=shells)
    plane_axis.set_xticks((0, 5, 10, 15))
    plane_axis.set(xlim=(0, 22), ylim=(1.55, -0.55), xlabel="Vertex-spanned central planes")
    _panel_title(plane_axis, "D", "Do central planes screen?")
    plane_axis.grid(False, axis="y")

    repair_details = " and ".join(
        f"chord squared {pair[1]} gives probability {pair[4]} and variance {pair[2]}"
        for pair in fcc_pairs
    )
    dual_details = ". ".join(
        f"{name} has primal variance {row['primal_variance']}, reciprocal dual "
        f"variance {row['reciprocal_dual_variance']} and copied dual variance "
        f"{row['copied_dual_variance']}, giving sums of one and {row['copied_variance_sum']}"
        for name, row in ((carrier_name, duality["carrier"]), (fcc_name, duality["ivm"]))
    )
    mode_details = " and ".join(
        f"{name} has {diagonal} and {mixed}"
        for name, (diagonal, mixed) in zip(shells, mode_values, strict=True)
    )
    plane_details = " and ".join(
        f"{name} has {screened} screening and {crossed} crossing planes"
        for name, (screened, crossed) in zip(shells, plane_values, strict=True)
    )
    return _save(
        figure,
        "fig_three_way.png",
        "Panel A compares pairs at graph distance two. In one repair attempt the carrier "
        f"pair reaches adjacency with probability {carrier_pair[4]} and has contrast variance "
        f"{carrier_pair[2]}. On the FCC shell, {repair_details}, with edge length two. "
        f"Panel B increases one primal conductance to {duality['carrier']['primal_weight']} "
        f"and compares normalised variances. {dual_details}. "
        "Panel C compares the variances of unit diagonal and hatched off-diagonal trace-free "
        f"quadratic coefficients, respectively. {mode_details}. "
        "Panel D counts vertex-spanned central planes. Screening means no seam crosses "
        f"between the strict halves. {plane_details}.",
    )


def repair_transfer_figure() -> Path:
    """Show which geometric summaries transfer repair dynamics."""
    figure, axes = plt.subplots(2, 2, figsize=(10.4, 6.05))
    cube_axis, fcc_axis, family_axis, lag_axis = axes.ravel()

    cube = contrast_quotients.distance_regular_repair_census()
    variance = tuple(map(Fraction, cube["resistances"]))
    distances = tuple(range(1, len(variance) + 1))
    cube_axis.plot(distances, list(map(float, variance)), color=BLUE, marker="o", linewidth=2.2)
    for distance, value in zip(distances, variance, strict=True):
        # Labels keep clear of the rising segments on either side of each point.
        if distance == distances[0]:
            offset, align, vertical = (8, -3), "left", "top"
        elif distance == distances[-1]:
            offset, align, vertical = (0, 9), "center", "bottom"
        else:
            offset, align, vertical = (-5, 7), "right", "bottom"
        cube_axis.annotate(
            str(value),
            (distance, float(value)),
            xytext=offset,
            textcoords="offset points",
            ha=align,
            va=vertical,
            color=BLUE,
            fontsize=12,
        )
    cube_axis.set_xticks(
        distances,
        [
            f"{distance}\n{size} pairs"
            for distance, size in zip(distances, cube["class_sizes"], strict=True)
        ],
    )
    cube_axis.set(
        xlim=(0.7, len(distances) + 0.3),
        ylim=(float(min(variance)) - 0.04, float(max(variance)) + 0.06),
        xlabel="Graph distance",
        ylabel="Gaussian contrast variance",
    )
    _panel_title(cube_axis, "A", "Distance fixes contrast on the 4-cube")

    fcc = contrast_quotients.periodic_fcc_contrast_census()
    witness_rates = tuple(Fraction(row[-1]) for row in fcc["witnesses"])
    for row_index, rate in enumerate(witness_rates):
        fcc_axis.barh(row_index, float(rate), height=0.42, color=VERMILLION)
        fcc_axis.scatter([float(rate)], [row_index], s=35, color=VERMILLION, zorder=3)
        fcc_axis.annotate(
            str(rate),
            (float(rate), row_index),
            xytext=(7, 0),
            textcoords="offset points",
            va="center",
            color=VERMILLION,
            fontsize=12,
        )
    fcc_axis.set_yticks(
        range(len(witness_rates)),
        [str(row[0]) for row in fcc["witnesses"]],
    )
    fcc_axis.set(
        xlim=(0, 1.37 * float(max(witness_rates))),
        ylim=(1.5, -0.5),
        xlabel=f"One-attempt probability of variance {fcc['target_variance']}",
        ylabel="Pair displacement mod 4",
    )
    fcc_axis.set_title(
        f"B  Equal variance {fcc['witnesses'][0][3]}, unequal FCC rates",
        loc="left",
        fontweight="bold",
    )

    family = tuple(contrast_quotients.bipartite_contrast_census(size) for size in (2, 3, 4))
    positions = np.arange(len(family))
    for field, label, colour, marker, offset in (
        ("stationary_next_target_given_collision", "Present only", BLUE, "o", -15),
        (
            "stationary_next_target_given_previous_target_and_collision",
            "Target at previous step",
            VERMILLION,
            "D",
            9,
        ),
    ):
        rates = tuple(Fraction(row[field]) for row in family)
        family_axis.plot(
            positions,
            list(map(float, rates)),
            color=colour,
            marker=marker,
            linewidth=2,
            label=label,
        )
        for position, rate in zip(positions, rates, strict=True):
            family_axis.annotate(
                str(rate),
                (position, float(rate)),
                xytext=(0, offset),
                textcoords="offset points",
                ha="center",
                color=colour,
                fontsize=11,
            )
    family_axis.set_xticks(
        positions,
        [f"$K_{{{left},{right}}}$" for left, right in (row["side_sizes"] for row in family)],
    )
    family_axis.set(
        xlim=(-0.3, len(family) - 0.7), ylim=(0.06, 0.20), ylabel="Probability of larger-side pair"
    )
    _panel_title(family_axis, "C", "Previous contrast changes the next step")
    family_axis.legend(loc="upper right", frameon=False, fontsize=10.5)

    lag = root_shells.root_shell_lag_census()
    defects = tuple(lag[key]["lag_two"] - lag[key]["lag_one"] ** 2 for key in ("unit", "weighted"))
    for row_index, (defect, colour) in enumerate(zip(defects, (BLUE, VERMILLION), strict=True)):
        lag_axis.barh(row_index, float(defect), height=0.42, color=colour)
        lag_axis.scatter([float(defect)], [row_index], s=35, color=colour, zorder=3)
        lag_axis.annotate(
            str(defect),
            (float(defect), row_index),
            xytext=(7, 0),
            textcoords="offset points",
            va="center",
            color=colour,
            fontsize=12,
        )
    lag_axis.set_yticks((0, 1), ("Uniform seams", "One weighted seam"))
    lag_axis.set(
        xlim=(0, 1.37 * float(max(defects))),
        ylim=(1.5, -0.5),
        xlabel=r"Lag-two covariance excess along the chord, $M_2-M_1^2$",
    )
    _panel_title(lag_axis, "D", "A weighted seam breaks closure")

    for axis in axes.ravel():
        axis.tick_params(axis="both", labelsize=11.5)
    for axis in (fcc_axis, lag_axis):
        axis.grid(False, axis="y")
        axis.grid(True, axis="x", alpha=0.24)

    cube_details = ". ".join(
        f"Distance {distance} has variance {value} for {size} pairs"
        for distance, value, size in zip(distances, variance, cube["class_sizes"], strict=True)
    )
    fcc_details = ". ".join(
        f"Displacement {offset} has distance {distance}, {common} common neighbours, variance {value} "
        f"and target probability {rate}"
        for offset, distance, common, value, rate in fcc["witnesses"]
    )
    family_details = ". ".join(
        f"For side sizes {row['side_sizes']}, the probability is {row['stationary_next_target_given_collision']} "
        f"with the current contrast alone and {row['stationary_next_target_given_previous_target_and_collision']} "
        "with the previous target also observed"
        for row in family
    )
    return _save(
        figure,
        "fig_repair_transfer.png",
        f"Panel A is the 4-cube contrast ladder. {cube_details}. "
        f"Panel B shows two pairs on the period-{fcc['period']} FCC graph and the chance of reaching "
        f"variance {fcc['target_variance']} in one attempt. {fcc_details}. "
        f"Panel C shows stationary next-step probabilities on complete bipartite graphs. {family_details}. "
        f"Panel D subtracts squared lag one from measured lag two in the seam direction of the 24-cell. "
        f"Uniform seams give {defects[0]}. Weighting one seam gives measured lag two "
        f"{lag['weighted']['lag_two']} and squared lag one {lag['weighted']['lag_one'] ** 2}, "
        f"an excess of {defects[1]}.",
    )


def centroid_memory_figure() -> Path:
    """Show common lag covariances and the conditional return witness."""
    figure, (lag_axis, return_axis) = plt.subplots(1, 2, figsize=(9.5, 3.65))
    census = centroid_dynamics.centroid_gaussian_census()
    shells = ("Carrier", "FCC shell")
    rows = (census["carrier"], census["cuboctahedron"])
    lags = np.arange(61)
    for row, name, colour, linestyle in zip(
        rows,
        shells,
        (BLUE, VERMILLION),
        ("-", "--"),
        strict=True,
    ):
        constant, radical = (float(Fraction(part)) for part in row["retention_parts"])
        retention = constant + radical * math.sqrt(5)
        lag_axis.plot(
            lags, retention**lags, color=colour, linestyle=linestyle, linewidth=2.2, label=name
        )
    lag_axis.set(
        xlim=(0, 60),
        ylim=(0, 1.02),
        xlabel="Lag (repair attempts)",
        ylabel="Lag covariance / variance",
    )
    lag_axis.set_xticks((0, 15, 30, 45, 60))
    lag_axis.set_yticks((0, 0.25, 0.5, 0.75, 1))
    _panel_title(lag_axis, "A", "Shared repair and Gaussian covariance")
    lag_axis.legend(loc="upper right")

    histories = (
        ("At zero", "next_target_given_zero", SKY, -0.19),
        ("At zero after target", "next_target_given_previous_target_and_zero", BLUE, 0.19),
    )
    for label, field, colour, shift in histories:
        values = [row[field] for row in rows]
        bars = return_axis.bar(
            [index + shift for index in range(len(shells))],
            [float(Fraction(value)) for value in values],
            width=0.32,
            color=colour,
            edgecolor=INK,
            linewidth=0.5,
            label=label,
        )
        return_axis.bar_label(bars, labels=values, padding=3, fontsize=11, fontweight="bold")
    return_axis.set_xticks(range(len(shells)), labels=shells)
    return_axis.set_yticks((0, 0.01, 0.02), labels=("0", "1%", "2%"))
    return_axis.set(xlim=(-0.55, 1.55), ylim=(0, 0.0255), ylabel="Probability in one attempt")
    _panel_title(return_axis, "B", "Return to the target centroid")
    return_axis.grid(False, axis="x")
    return_axis.legend(loc="upper center", bbox_to_anchor=(0.5, -0.16), ncol=2)

    alt_shells = ("carrier", "FCC shell")
    retention_details = " and ".join(
        f"{row['retention']} for the {name}" for name, row in zip(alt_shells, rows, strict=True)
    )
    return_details = " and ".join(
        f"{row['next_target_given_zero']} and "
        f"{row['next_target_given_previous_target_and_zero']} on the {name}"
        for name, row in zip(alt_shells, rows, strict=True)
    )
    return _save(
        figure,
        "fig_centroid_memory.png",
        "Panel A shows common normalised lag covariance for stationary repair and the matched "
        "sampled Ornstein–Uhlenbeck process. On each shell one curve shows both processes. "
        f"The covariance is alpha to the power of the lag, with retention alpha {retention_details}. "
        "Panel B shows the probability of returning to a nonzero target on the next attempt, "
        "conditioning on a current centroid of zero alone or additionally on being at the "
        f"target in the previous attempt. The probabilities are {return_details}, respectively.",
    )


def geometry_transfer_figure() -> Path:
    """Compare topology, quadratic symmetry and two aspects of Gaussian screening."""
    figure, axes = plt.subplots(2, 2, figsize=(10.3, 6.05))
    torus_axis, root_axis, sum_axis, record_axis = axes.ravel()

    torus = surface_duality.toroidal_duality_census()
    torus_cases = (
        ("Unit", torus["unit"]),
        ("Reciprocal", torus["reciprocal"]),
        ("Copied", torus["copied"]),
    )
    components = (
        ("Primal", "primal_diagonal", BLUE, "white"),
        ("Dual", "dual_diagonal", ORANGE, INK),
        ("Remainder", "remainder_diagonal", GREEN, INK),
    )
    positions = (0, 1.1, 2.2)
    for y, (_, case) in zip(positions, torus_cases, strict=True):
        left = Fraction(0)
        for _, field, colour, ink in components:
            value = case[field]
            start = left if value >= 0 else Fraction(0)
            midpoint = float(start + value / 2)
            torus_axis.barh(
                y,
                float(value),
                left=float(start),
                height=0.43,
                color=colour,
                edgecolor="white",
                linewidth=0.6,
                zorder=2,
            )
            if field == "remainder_diagonal" and value > 0:
                torus_axis.annotate(
                    str(value),
                    (midpoint, y),
                    xytext=(0, 10),
                    textcoords="offset points",
                    ha="center",
                    va="bottom",
                    fontsize=10.5,
                    fontweight="bold",
                )
            else:
                torus_axis.text(
                    midpoint,
                    y,
                    str(value).replace("-", "−"),
                    va="center",
                    ha="center",
                    color=ink,
                    fontsize=10.5,
                    fontweight="bold",
                    zorder=4,
                )
            if value > 0:
                left += value
    torus_axis.set_yticks(
        positions, labels=[f"{name} · rank {row['remainder_rank']}" for name, row in torus_cases]
    )
    torus_axis.axvline(0, color=INK, linewidth=1.0, zorder=3)
    torus_axis.axvline(1, color=GREY, linewidth=1.0, linestyle="--", zorder=1)
    torus_axis.set_xticks((-0.5, 0, 0.5, 1, 1.5))
    torus_axis.set(
        xlim=(-0.62, 1.62), ylim=(2.7, -0.63), xlabel="Normalised diagonal at the selected edge"
    )
    _panel_title(torus_axis, "A", "The torus leaves a remainder")
    torus_axis.grid(False, axis="y")
    torus_axis.legend(
        handles=[
            plt.Rectangle((0, 0), 1, 1, color=colour, label=label)
            for label, _, colour, _ in components
        ],
        loc="upper center",
        bbox_to_anchor=(0.5, -0.21),
        ncol=3,
    )

    quadratic = root_shells.root_shell_quadratics()
    dimensions = [case[0] for case in quadratic]
    variance_ratios = [case[5][0] / case[5][1] for case in quadratic]
    root_axis.axhline(1, color=GREY, linewidth=1.1, linestyle="--", zorder=1)
    root_axis.plot(
        dimensions, list(map(float, variance_ratios)), linewidth=1.6, color=BLUE, zorder=2
    )
    for dimension, ratio in zip(dimensions, variance_ratios, strict=True):
        isotropic = ratio == 1
        root_axis.scatter(
            dimension,
            float(ratio),
            marker="D" if isotropic else "o",
            facecolor="white" if isotropic else BLUE,
            edgecolor=BLUE,
            linewidth=1.5,
            s=58,
            zorder=3,
        )
        root_axis.annotate(
            str(ratio),
            (dimension, float(ratio)),
            xytext=(0, 8),
            textcoords="offset points",
            ha="center",
            va="bottom",
            fontsize=11,
            fontweight="bold",
        )
    root_axis.set_xticks(dimensions, labels=[rf"$D_{{{value}}}$" for value in dimensions])
    root_axis.set_yticks((0.5, 0.75, 1, 1.25))
    root_axis.set(
        xlim=(dimensions[0] - 0.38, dimensions[-1] + 0.38),
        ylim=(0.5, 1.46),
        xlabel="Root shell",
        ylabel="Diagonal / mixed variance",
    )
    _panel_title(root_axis, "B", "Quadratic variance reverses order")
    root_axis.grid(False, axis="x")

    screening = constraint_screening.fcc_sum_constraint_census()
    frequencies = (1, 2)
    plane_cases = (("Axis plane", "axis", BLUE, -0.19), ("Diagonal plane", "diagonal", SKY, 0.19))
    squared_correlations = {
        frequency: {
            key: screening[f"frequency_{frequency}_{key}"]["soft_canonical_correlation_squared"]
            for _, key, _, _ in plane_cases
        }
        for frequency in frequencies
    }
    for label, key, colour, shift in plane_cases:
        values = [squared_correlations[frequency][key] for frequency in frequencies]
        bars = sum_axis.bar(
            [frequency + shift for frequency in frequencies],
            list(map(float, values)),
            width=0.32,
            color=colour,
            edgecolor=INK,
            linewidth=0.5,
            label=label,
            hatch="/" if key == "diagonal" else "",
        )
        sum_axis.bar_label(
            bars,
            labels=[f"{float(value):.1%}" for value in values],
            padding=3,
            fontsize=10,
            fontweight="bold",
        )
    shell_labels = [
        f"{frequency} · {screening[f'frequency_{frequency}_axis']['site_count']} sites"
        for frequency in frequencies
    ]
    sum_axis.set_xticks(frequencies, labels=shell_labels)
    sum_axis.set_yticks((0, 0.25, 0.5, 0.75, 1), labels=("0", "25%", "50%", "75%", "100%"))
    sum_axis.set(
        xlim=(0.47, 2.53),
        ylim=(0, 1.08),
        xlabel="FCC boundary frequency and size",
        ylabel="Squared canonical correlation",
    )
    _panel_title(sum_axis, "C", "A noisy global sum couples the sides")
    sum_axis.grid(False, axis="x")
    sum_axis.legend(loc="upper center", bbox_to_anchor=(0.5, -0.22), ncol=2)

    record_sets = [
        (
            frequency,
            key,
            colour,
            screening[f"frequency_{frequency}_{key}"]["partition_sizes"][0],
            screening[f"frequency_{frequency}_{key}"]["site_count"],
        )
        for frequency in frequencies
        for _, key, colour, _ in plane_cases
    ]
    record_positions = (0, 1, 2.35, 3.35)
    for y, (_, _, colour, recorded, total) in zip(record_positions, record_sets, strict=True):
        share = float(Fraction(recorded, total))
        record_axis.barh(y, share, height=0.48, color=colour, edgecolor=INK, linewidth=0.5)
        record_axis.annotate(
            f"{recorded} of {total}",
            (share, y),
            xytext=(7, 0),
            textcoords="offset points",
            va="center",
            fontsize=11,
            fontweight="bold",
        )
    record_axis.set_yticks(
        record_positions,
        labels=[f"{frequency} · {key.capitalize()}" for frequency, key, *_ in record_sets],
    )
    record_axis.set_xticks((0, 0.15, 0.30, 0.45, 0.60), labels=("0", "15%", "30%", "45%", "60%"))
    record_axis.set(
        xlim=(0, 0.64),
        ylim=(3.85, -0.5),
        xlabel="Share of boundary sites on the plane",
        ylabel="Frequency · plane",
    )
    _panel_title(record_axis, "D", "How many sites does the plane record?")
    record_axis.grid(False, axis="y")

    torus_details = ". ".join(
        f"{name} has diagonal entries {_enumerated(row[field] for _, field, _, _ in components)} "
        f"and remainder rank {row['remainder_rank']}"
        for name, row in torus_cases
    )
    screening_details = ". ".join(
        f"Frequency {frequency} has axis and diagonal squared correlations "
        f"{_enumerated(squared_correlations[frequency][key] for _, key, _, _ in plane_cases)}, respectively"
        for frequency in frequencies
    )
    record_details = ". ".join(
        f"At frequency {frequency}, the axis and diagonal planes record "
        f"{_enumerated(recorded for level, _, _, recorded, _ in record_sets if level == frequency)} "
        f"of {screening[f'frequency_{frequency}_axis']['site_count']} sites, respectively"
        for frequency in frequencies
    )
    return _save(
        figure,
        "fig_geometry_transfer.png",
        "Panel A shows primal, dual and remainder diagonals at the same torus edge. "
        f"The weighted cases set the selected primal conductance to {torus['changed_weight']}. "
        f"{torus_details}. The remainder trace is {torus['unit']['remainder_trace']} in every case. "
        "Panel B shows the ratio of variances for unit diagonal and mixed trace-free quadratic "
        "coefficients. "
        f"For D root shells in dimensions {_enumerated(dimensions)} the ratios are "
        f"{_enumerated(variance_ratios)}, respectively. The ratio is one for the D4 root shell. "
        "Panel C shows how conditioning "
        "on a global sum with unit noise induces dependence across an FCC separating plane. "
        f"The diagonal-plane bars are hatched. {screening_details}. Panel D shows the share of boundary sites on "
        f"each separating plane. {record_details}.",
    )


def jitterbug_figure() -> Path:
    """Separate the moving bars, the convex hull, and the inference model."""
    figure = plt.figure(figsize=(10.4, 5.85))
    layout = figure.add_gridspec(3, 4, height_ratios=(2.2, 0.3, 2.3))
    ico = jitterbug.ICOSAHEDRON_PARAMETER
    half = Fraction(1, 2)
    landmarks = (
        (Fraction(1), "Cuboctahedron", "$t=1$"),
        (ico, "Regular icosahedral hull", r"$t=(\sqrt{5}-1)/2$"),
        (half, "Post-icosahedral hull", "$t=1/2$"),
        (Fraction(0), "Octahedral limit", "$t=0$ · paired joints"),
    )
    bars = jitterbug.jitterbug_rigid_edges()
    added = jitterbug.jitterbug_matching_edges()
    # A common oblique view separates the vertices from unrelated projected
    # edges across all four landmarks. Every panel uses bar length two.
    rotation = _rotation(math.radians(45), math.radians(35))
    pose_axes: list[plt.Axes] = []
    for column, (parameter, title, label) in enumerate(landmarks):
        axis = figure.add_subplot(layout[0, column])
        position = float(parameter)
        points = np.asarray(jitterbug.scaled_jitterbug_vertices(parameter))
        points, inverse = np.unique(points, axis=0, return_inverse=True)
        view = points @ rotation.T
        visible_bars = sorted({tuple(sorted((inverse[a], inverse[b]))) for a, b in bars})
        visible_diagonals = [(inverse[a], inverse[b]) for a, b in added] if 0 < position < 1 else []
        segments = [
            (float(view[[a, b], 2].mean()), a, b, colour, width, linestyle)
            for edges, colour, width, linestyle in (
                (visible_bars, BLUE, 1.75 if position else 2.45, "-"),
                (visible_diagonals, VERMILLION, 1.55, (0, (3.0, 2.0))),
            )
            for a, b in edges
        ]
        for depth, a, b, colour, width, linestyle in sorted(segments):
            axis.plot(
                view[[a, b], 0],
                view[[a, b], 1],
                color=colour,
                linewidth=width,
                linestyle=linestyle,
                solid_capstyle="round",
                alpha=0.94 if depth >= 0 else 0.48,
            )
        axis.scatter(
            view[:, 0],
            view[:, 1],
            color=INK,
            alpha=0.95,
            s=15 if position else 23,
            edgecolors="white",
            linewidths=0.45,
            zorder=4,
        )
        axis.set(xlim=(-2.04, 2.04), ylim=(-2.04, 2.04), aspect="equal")
        axis.set_title(f"{title}\n{label}", fontsize=11.5, linespacing=1.3, fontweight="bold")
        axis.set_axis_off()
        pose_axes.append(axis)

    legend_axis = figure.add_subplot(layout[1, :])
    legend_axis.set_axis_off()
    legend_axis.legend(
        handles=(
            plt.Line2D([], [], color=BLUE, linewidth=2.0, label="Persistent bars"),
            plt.Line2D(
                [],
                [],
                color=VERMILLION,
                linewidth=1.8,
                linestyle=(0, (3.0, 2.0)),
                label="Diagonals added by the convex hull",
            ),
            plt.Line2D(
                [], [], color=BLUE, alpha=0.48, linewidth=2.0, label="Paler strokes lie behind"
            ),
        ),
        loc="center",
        ncol=3,
        columnspacing=2.6,
        handlelength=2.4,
    )

    length_axis = figure.add_subplot(layout[2, :2])
    weight_axis = figure.add_subplot(layout[2, 2:])
    # The row of poses is panel A. Its letter stands above the letters of B and C,
    # on the first line of the pose titles, wherever the layout moves the axes.
    pose_axes[0].annotate(
        "A",
        xy=(0.0, 1.0),
        xycoords=matplotlib.transforms.blended_transform_factory(
            length_axis.transAxes, pose_axes[0].transAxes
        ),
        xytext=(0.0, plt.rcParams["axes.titlepad"] + 1.3 * 11.5),
        textcoords="offset points",
        ha="left",
        va="baseline",
        fontsize=PANEL_TITLE_SIZE,
        fontweight="bold",
        color=INK,
    )
    t_values = np.linspace(0, 1, 121)
    bar_a, bar_b = bars[0]
    diag_a, diag_b = added[0]

    def relative_diagonal(parameter: float) -> float:
        points = np.asarray(jitterbug.scaled_jitterbug_vertices(float(parameter)))
        return float(
            np.linalg.norm(points[diag_a] - points[diag_b])
            / np.linalg.norm(points[bar_a] - points[bar_b])
        )

    length_axis.plot(
        t_values,
        [relative_diagonal(parameter) for parameter in t_values],
        color=VERMILLION,
        linewidth=2.1,
    )
    length_axis.axhline(1, color=GREY, linestyle="--", linewidth=1.05)
    length_axis.axvline(float(ico), color=GREY, linestyle="--", linewidth=1.05)
    length_axis.scatter(
        [float(ico), float(half)],
        [1, relative_diagonal(half)],
        color=VERMILLION,
        edgecolors="white",
        linewidths=0.8,
        s=60,
        zorder=4,
    )
    length_axis.annotate(
        "Equal lengths",
        (float(ico), 1),
        xytext=(8, 9),
        textcoords="offset points",
        ha="left",
        fontsize=10,
    )
    length_axis.set(
        xlim=(1.025, -0.025),
        ylim=(0, 1.51),
        xlabel="Contraction parameter $t$",
        ylabel="Short diagonal / bar length",
    )
    length_axis.set_xticks(
        (1, float(ico), float(half), 0), labels=("$1$", r"$1/\varphi$", "$1/2$", "$0$")
    )
    length_axis.set_yticks((0, 0.5, 1, math.sqrt(2)), labels=("$0$", "$0.5$", "$1$", r"$\sqrt{2}$"))
    _panel_title(length_axis, "B", "Hull geometry")
    length_axis.grid(False, axis="x")

    # Truncate the visible curve before the pole and show its direction of growth.
    quarter = Fraction(1, 4)
    weight_parameters = (Fraction(1), ico, half, quarter)
    weights = [
        jitterbug_inference.jitterbug_coordinate_inference(parameter)["tuned_weight"]
        for parameter in weight_parameters
    ]
    weight_grid = [Fraction(step, 96) for step in range(21, 97)]
    weight_line = [
        jitterbug_inference.jitterbug_coordinate_inference(parameter)["tuned_weight"]
        for parameter in weight_grid
    ]
    weight_axis.plot(
        list(map(float, weight_grid)),
        list(map(float, weight_line)),
        color=GREEN,
        linewidth=2.1,
        label="Tuned",
    )
    inverse_square_grid = [float(parameter) for parameter in weight_grid[:-1]]
    weight_axis.plot(
        inverse_square_grid,
        [1 / relative_diagonal(t) ** 2 for t in inverse_square_grid],
        color=VERMILLION,
        linestyle="--",
        alpha=0.8,
        linewidth=1.65,
        label="Inverse-square",
    )
    weight_axis.axhline(1, color=GREY, linestyle=":", linewidth=1.5, label="Unit")
    weight_axis.scatter(
        list(map(float, weight_parameters)),
        list(map(float, weights)),
        color=GREEN,
        edgecolors="white",
        linewidths=0.8,
        s=55,
        zorder=4,
    )
    for parameter, value in zip(weight_parameters[1:3], weights[1:3], strict=True):
        weight_axis.annotate(
            format_value(value),
            (float(parameter), float(value)),
            xytext=(0, 9),
            textcoords="offset points",
            ha="center",
            va="bottom",
            fontsize=11,
            fontweight="bold",
        )
    weight_axis.text(
        0.52,
        0.80,
        r"$w_*\to\infty$ as $t\to0$",
        transform=weight_axis.transAxes,
        fontsize=10,
        color=GREEN,
    )
    weight_axis.set(
        xlim=(1.035, 0.19),
        ylim=(-0.15, 8.9),
        xlabel="Contraction parameter $t$",
        ylabel="Diagonal conductance",
    )
    weight_axis.set_xticks(
        list(map(float, weight_parameters)), labels=("$1$", r"$1/\varphi$", "$1/2$", "$1/4$")
    )
    weight_axis.set_yticks((0, 2, 4, 6, 8))
    _panel_title(weight_axis, "C", "Gaussian inference model")
    weight_axis.legend(loc="upper left", fontsize=10)
    weight_axis.grid(False, axis="x")

    return _save(
        figure,
        "fig_jitterbug.png",
        "Panel A: four views share one rotation, projection and scale. The cuboctahedron at t=1, "
        "regular icosahedral hull at t=1/phi, and post-icosahedral hull at t=1/2 each have "
        "twelve separate joints. At t=0 the joints meet in pairs at six octahedral vertices, "
        f"with two of the original {len(bars)} bars along each apparent octahedral edge. "
        f"In the regular and post-icosahedral views, {len(added)} dashed vermillion lines show "
        "diagonal edges added by the convex hull of the joints. Paler strokes lie behind the nearer "
        "ones. Panel B: the short diagonal divided by the fixed bar length falls from square root "
        "of two at t=1 "
        "to one at t=1/phi and then to zero at t=0. Panel C: with unit conductance on the bars, "
        "the "
        "tuned matching conductance gives Gaussian Markov coordinate lag covariances for the "
        "weighted repair. The tuned conductance w equals "
        f"1/t minus t and takes the values {_enumerated(weights)} at t=1, 1/phi, 1/2 and 1/4, "
        "respectively. It diverges as t approaches zero. The dashed inverse-square candidate "
        "coincides with the tuned weight at t=1/phi and t=1/2, while the dotted unit candidate "
        "coincides at t=1/phi.",
    )


def jitterbug_observation_figure() -> Path:
    """Plot two observable covariance obstructions and exact controls."""
    if __package__:
        from .jitterbug_observation_figure import draw_jitterbug_observation_limits
    else:
        from jitterbug_observation_figure import draw_jitterbug_observation_limits

    figure, alt = draw_jitterbug_observation_limits()
    return _save(figure, "fig_jitterbug_observation_limits.png", alt)


def readout_transfer_figure() -> Path:
    """Show exact motion and pairing controls on other finite graphs."""
    if __package__:
        from .readout_transfer_figure import draw_readout_transfer
    else:
        from readout_transfer_figure import draw_readout_transfer

    figure, alt = draw_readout_transfer()
    return _save(figure, "fig_readout_transfer.png", alt)


def _surd_text(value: object) -> str:
    """Write an element of Q(sqrt 5) as plain text with a true minus sign."""
    whole, surd = value.parts()
    if surd == 0:
        return str(whole).replace("-", "−")
    denominator = math.lcm(whole.denominator, surd.denominator)
    rational, root = int(whole * denominator), int(surd * denominator)
    radical = "√5" if abs(root) == 1 else f"{abs(root)}√5"
    if rational:
        body = f"{rational} {'−' if root < 0 else '+'} {radical}"
    else:
        body = ("−" if root < 0 else "") + radical
    return body if denominator == 1 else f"({body})/{denominator}"


def _grouped(number: int) -> str:
    """Group the digits of a long integer in threes with thin spaces."""
    return _count_text(number)


def _facing(direction: np.ndarray, up: np.ndarray) -> np.ndarray:
    """A rotation that turns ``direction`` towards the viewer and ``up`` to the top."""
    depth = np.asarray(direction, dtype=float)
    depth = depth / np.linalg.norm(depth)
    vertical = np.asarray(up, dtype=float) - (np.asarray(up, dtype=float) @ depth) * depth
    vertical = vertical / np.linalg.norm(vertical)
    return np.vstack((np.cross(vertical, depth), vertical, depth))


def _cell_centres(level: int, rotation: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Rotated triangulation vertices and the normalised centroids of its faces."""
    _, faces = federation_model.triangulation(level)
    points = np.array(federation_model.triangulation_points(level)) @ rotation.T
    centres = np.array([points[list(face)].sum(axis=0) for face in faces])
    return points, centres / np.linalg.norm(centres, axis=1)[:, None]


def _draw_goldberg_sphere(
    axis: plt.Axes, level: int, highlight: int, rotation: np.ndarray
) -> Counter:
    """Draw the front faces of one cell graph and one cell with its Goldberg neighbours.

    A Goldberg face is drawn when its centre, a triangulation vertex, faces the
    viewer; its boundary links and cells are drawn with it, so the picture is
    the front half of the Goldberg polyhedron. The returned census counts every
    face by its number of sides, front and back.
    """
    points, cells = _cell_centres(level, rotation)
    boundaries = federation_model.goldberg_faces(level)
    graph = federation_model.cell_graph(level)
    axis.add_patch(
        plt.Circle((0, 0), 1.0, facecolor="#F3F6F9", edgecolor="#A2AFBD", linewidth=0.8, zorder=0)
    )
    links: set[tuple[int, int]] = set()
    shown: set[int] = set()
    for vertex in range(len(boundaries)):
        if points[vertex, 2] <= 0.0:
            continue
        boundary = boundaries[vertex]
        outline = cells[list(boundary)]
        pentagon = len(boundary) == 5
        axis.fill(
            outline[:, 0],
            outline[:, 1],
            facecolor=ORANGE if pentagon else SKY,
            alpha=0.30 + 0.55 * points[vertex, 2],
            edgecolor="none",
            zorder=1,
        )
        if pentagon:
            axis.scatter(
                points[vertex, 0],
                points[vertex, 1],
                marker="p",
                s=70 if level else 85,
                facecolor="white",
                edgecolor=INK,
                linewidth=0.8,
                zorder=3,
            )
        shown.update(boundary)
        links.update((min(a, b), max(a, b)) for a, b in zip(boundary, boundary[1:] + boundary[:1]))
    for a, b in sorted(links):
        axis.plot(
            cells[[a, b], 0],
            cells[[a, b], 1],
            color=INK,
            linewidth=1.1 if level == 0 else 0.8,
            zorder=2,
        )
    front = sorted(shown)
    axis.scatter(cells[front, 0], cells[front, 1], s=18 if level == 0 else 8, color=INK, zorder=3)
    neighbours = [other for _, other in graph[highlight]]
    for other in neighbours:
        axis.plot(
            cells[[highlight, other], 0],
            cells[[highlight, other], 1],
            color=GREEN,
            linewidth=3.4 if level == 0 else 2.8,
            solid_capstyle="round",
            zorder=4,
        )
    axis.scatter(
        cells[neighbours, 0],
        cells[neighbours, 1],
        marker="D",
        s=100 if level == 0 else 66,
        facecolor=GREEN,
        edgecolor=INK,
        linewidth=0.9,
        zorder=5,
    )
    axis.scatter(
        cells[highlight, 0],
        cells[highlight, 1],
        marker="o",
        s=165 if level == 0 else 105,
        facecolor=VERMILLION,
        edgecolor=INK,
        linewidth=1.0,
        zorder=6,
    )
    axis.set_xlim(-1.03, 1.03)
    axis.set_ylim(-1.03, 1.03)
    axis.set_aspect("equal")
    axis.set_axis_off()
    return Counter(len(boundary) for boundary in boundaries)


def _perpendicular_basis(direction: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Two unit vectors completing ``direction`` to an orthonormal frame."""
    seed = np.array([1.0, 0.0, 0.0]) if abs(direction[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
    first = np.cross(direction, seed)
    first /= np.linalg.norm(first)
    return first, np.cross(direction, first)


def _in_plane_turn(angle: float) -> np.ndarray:
    return np.array(
        [
            [math.cos(angle), -math.sin(angle), 0.0],
            [math.sin(angle), math.cos(angle), 0.0],
            [0.0, 0.0, 1.0],
        ]
    )


def _view_of_port(
    port: np.ndarray, target: np.ndarray, edges: np.ndarray, points: np.ndarray
) -> np.ndarray:
    """Turn a carrier so ``port`` lies on its outline in the image direction ``target``.

    Among the viewing directions perpendicular to the port, the one that keeps
    projected ports clearest of unrelated seams is used.
    """
    first, second = _perpendicular_basis(port)
    turn = _in_plane_turn(math.atan2(target[1], target[0]) - math.pi / 2.0)
    best, best_score = np.eye(3), -1.0
    for phi in np.linspace(0.0, math.pi, 24, endpoint=False):
        rotation = turn @ _facing(math.cos(phi) * first + math.sin(phi) * second, port)
        score = _edge_clearance((points @ rotation.T)[:, :2], edges)
        if score > best_score:
            best, best_score = rotation, score
    return best


def _gateway_view(
    ports: np.ndarray, gateways: tuple[int, ...], edges: np.ndarray, turning: float
) -> np.ndarray:
    """View a cell near the axis of its gateway triangle, gateway zero at the top.

    The gateways lie on the outline when the cell is seen along that axis, but
    inner ports then hide behind outer ones, so the view tilts by up to thirty
    degrees to the clearest picture. ``turning`` is the sign of the turn from
    the first gateway to the second that the drawing must keep; a mirror image
    fixes it, since the drawing shows only the graph.
    """
    centre = ports[list(gateways)].sum(axis=0)
    centre /= np.linalg.norm(centre)
    first, second = _perpendicular_basis(centre)
    best, best_score = np.eye(3), -1.0
    for tilt in np.radians(np.arange(0.0, 31.0, 3.0)):
        for azimuth in np.radians(np.arange(0.0, 360.0, 10.0)):
            direction = math.cos(tilt) * centre + math.sin(tilt) * (
                math.cos(azimuth) * first + math.sin(azimuth) * second
            )
            view = _facing(direction, ports[gateways[0]])
            placed = (ports @ view.T)[:, :2]
            score = _edge_clearance(placed, edges)
            if score > best_score:
                best, best_score = view, score
    placed = (ports @ best.T)[:, :2]
    angles = [math.atan2(placed[gateway, 1], placed[gateway, 0]) for gateway in gateways[:2]]
    if math.copysign(1.0, math.sin(angles[1] - angles[0])) != math.copysign(1.0, turning):
        best = np.diag([-1.0, 1.0, 1.0]) @ best
    return best


def federation_figure() -> Path:
    """Draw the first two cell graphs as Goldberg spheres and one cell's port-level blanket."""
    dual = federation_model.geodesic_dual_census()["levels"]
    trees = federation_model.federation_tree_census()
    rule = "spread"
    blanket = federation_model.cell_blanket_census(0, rule)
    gateways = federation_model.GATEWAY_RULES[rule]
    board = federation_model.federation(0, rule)
    per_cell = federation_model.PORTS_PER_CELL
    carrier = icosahedral_carrier()
    highlight = 0
    neighbours = [other for _, other in federation_model.cell_graph(0)[highlight]]
    centre_child = 4 * highlight + 3  # the central triangle of the refined face
    if sorted(other for _, other in federation_model.cell_graph(1)[centre_child]) != [
        4 * highlight + corner for corner in range(3)
    ]:
        raise ValueError("the central child's neighbours must be its three corner siblings")

    _, unrotated = _cell_centres(0, np.eye(3))
    rotation = _facing(unrotated[highlight], unrotated[neighbours[0]])

    width, height = 10.4, 5.78
    figure = plt.figure(figsize=(width, height))

    def place(left: float, bottom: float, across: float, up: float) -> plt.Axes:
        return figure.add_axes((left / width, bottom / height, across / width, up / height))

    def heading(left: float, text: str) -> None:
        figure.text(
            left / width,
            5.58 / height,
            text,
            ha="left",
            va="bottom",
            fontsize=12,
            fontweight="bold",
            color=INK,
        )

    sphere_size, sphere_bottom = 2.95, 2.50
    level_axes = (
        place(0.10, sphere_bottom, sphere_size, sphere_size),
        place(3.40, sphere_bottom, sphere_size, sphere_size),
    )
    blanket_axis = place(6.66, 2.16, 3.66, 3.36)
    table_axis = place(0.02, 0.02, 10.36, 1.40)

    sizes = {}
    for letter, level, axis, cell in (
        ("A", 0, level_axes[0], highlight),
        ("B", 1, level_axes[1], centre_child),
    ):
        sizes[level] = _draw_goldberg_sphere(axis, level, cell, rotation)
        row = dual[level]
        if dict(sorted(sizes[level].items())) != row["goldberg_face_sizes"]:
            raise ValueError("the drawn Goldberg faces must be the census faces")
        faces = " + ".join(
            _counted(
                count,
                "pentagon" if size == 5 else "hexagon",
                "pentagons" if size == 5 else "hexagons",
            )
            for size, count in sorted(sizes[level].items())
        )
        heading(0.10 if level == 0 else 3.40, f"{letter}  Level {level}: {row['cells']} cells")
        axis.text(
            0.5,
            -0.015,
            f"{row['cell_links']} links  ·  {faces}",
            transform=axis.transAxes,
            ha="center",
            va="top",
            fontsize=10.5,
        )
    # The legend marks draw a face as the spheres do: an orange pentagon carries
    # a white pentagon mark, and a hexagon is blue.
    level_axes[0].legend(
        handles=[
            (
                plt.Line2D(
                    [],
                    [],
                    marker="p",
                    linestyle="",
                    markersize=17,
                    markerfacecolor=ORANGE,
                    markeredgecolor="none",
                    alpha=0.85,
                ),
                plt.Line2D(
                    [],
                    [],
                    marker="p",
                    linestyle="",
                    markersize=8,
                    markerfacecolor="white",
                    markeredgecolor=INK,
                    markeredgewidth=0.8,
                ),
            ),
            plt.Line2D(
                [],
                [],
                marker="h",
                linestyle="",
                markersize=16,
                markerfacecolor=SKY,
                markeredgecolor="none",
                alpha=0.85,
            ),
        ],
        labels=["pentagonal face", "hexagonal face"],
        handler_map={tuple: matplotlib.legend_handler.HandlerTuple(ndivide=1)},
        loc="upper center",
        bbox_to_anchor=(0.5, -0.085),
        ncol=1,
        fontsize=10.5,
        handletextpad=0.4,
        borderaxespad=0.0,
    )
    level_axes[1].legend(
        handles=[
            plt.Line2D(
                [],
                [],
                marker="o",
                linestyle="",
                markersize=11,
                markerfacecolor=VERMILLION,
                markeredgecolor=INK,
                label="chosen cell",
            ),
            plt.Line2D(
                [],
                [],
                marker="D",
                color=GREEN,
                linewidth=2.6,
                markersize=8,
                markerfacecolor=GREEN,
                markeredgecolor=INK,
                label="its Goldberg neighbours",
            ),
        ],
        loc="upper center",
        bbox_to_anchor=(0.5, -0.085),
        ncol=1,
        fontsize=10.5,
        handletextpad=0.4,
        borderaxespad=0.0,
    )

    # --- panel C: one cell's ports, gateways and blanket --------------------
    ports = np.array(federation_model.triangulation_points(0))
    edges = np.array(carrier.edges)
    _, centres = _cell_centres(0, rotation)
    offsets = [centres[other, :2] - centres[highlight, :2] for other in neighbours]
    turning = offsets[0][0] * offsets[1][1] - offsets[0][1] * offsets[1][0]
    centre_view = _gateway_view(ports, gateways, edges, turning)
    centre_points = ports @ centre_view.T
    partners = []
    for side, other in enumerate(neighbours):
        gateway = per_cell * highlight + gateways[side]
        (seam,) = [seam for seam in board.external if gateway in seam]
        partner = seam[0] if seam[1] == gateway else seam[1]
        if partner // per_cell != other:
            raise ValueError("each external seam must end in the neighbour on its side")
        partners.append(partner % per_cell)
    blanket_sizes = set(blanket["cell_blanket_sizes"])
    if blanket_sizes != {len(partners)}:
        raise ValueError("the drawn blanket must be the census blanket")
    (blanket_size,) = blanket_sizes

    radius, spacing, small = 1.36, 2.62, 0.46
    extent = np.zeros((0, 2))
    front: set[tuple[int, int]] = set()
    for face in carrier.faces:
        corners = centre_points[list(face)]
        normal = np.cross(corners[1] - corners[0], corners[2] - corners[0])
        if normal @ corners.mean(axis=0) < 0.0:
            normal = -normal
        if normal[2] > 0.0:
            front.update(
                (min(a, b), max(a, b))
                for a, b in ((face[0], face[1]), (face[1], face[2]), (face[0], face[2]))
            )
    for a, b in carrier.edges:
        seen = (a, b) in front
        blanket_axis.plot(
            centre_points[[a, b], 0] * radius,
            centre_points[[a, b], 1] * radius,
            color=INK if seen else GREY,
            linewidth=1.2 if seen else 0.8,
            linestyle="-" if seen else (0, (3, 2)),
            zorder=2,
        )
    for side, (other, partner) in enumerate(zip(neighbours, partners, strict=True)):
        start = centre_points[gateways[side], :2] * radius
        direction = start / np.linalg.norm(start)
        view = _view_of_port(ports[partner], -direction, edges, ports)
        local = (ports @ view.T)[:, :2] * small + direction * spacing
        for a, b in carrier.edges:
            blanket_axis.plot(
                local[[a, b], 0], local[[a, b], 1], color="#AEB9C4", linewidth=0.75, zorder=1
            )
        others = [port for port in range(carrier.port_count) if port != partner]
        blanket_axis.scatter(local[others, 0], local[others, 1], s=11, color="#8C99A6", zorder=2)
        blanket_axis.plot(
            [start[0], local[partner, 0]],
            [start[1], local[partner, 1]],
            color=GREEN,
            linewidth=2.6,
            linestyle=(0, (4, 2)),
            zorder=3,
        )
        blanket_axis.scatter(
            *local[partner],
            marker="D",
            s=250,
            facecolor=GREEN,
            edgecolor=INK,
            linewidth=1.0,
            zorder=5,
        )
        blanket_axis.text(
            *local[partner],
            str(partner),
            ha="center",
            va="center",
            fontsize=10,
            fontweight="bold",
            color="white",
            zorder=6,
        )
        middle = direction * spacing
        if direction[1] > 0.5:  # the upper neighbour is named beside its carrier
            blanket_axis.text(
                middle[0] + small + 0.12,
                middle[1],
                f"cell {other}",
                ha="left",
                va="center",
                fontsize=10.5,
                color=INK,
            )
        else:  # the lower neighbours are named beneath theirs
            blanket_axis.text(
                middle[0],
                middle[1] - small - 0.12,
                f"cell {other}",
                ha="center",
                va="top",
                fontsize=10.5,
                color=INK,
            )
        extent = np.vstack((extent, local))
    interior = [port for port in range(carrier.port_count) if port not in gateways]
    # Two-digit port numbers need the larger marks to stay inside them.
    blanket_axis.scatter(
        centre_points[interior, 0] * radius,
        centre_points[interior, 1] * radius,
        s=290,
        facecolor="white",
        edgecolor=INK,
        linewidth=1.1,
        zorder=4,
    )
    blanket_axis.scatter(
        centre_points[list(gateways), 0] * radius,
        centre_points[list(gateways), 1] * radius,
        marker="s",
        s=265,
        facecolor=VERMILLION,
        edgecolor=INK,
        linewidth=1.0,
        zorder=4,
    )
    for port in range(carrier.port_count):
        blanket_axis.text(
            *(centre_points[port, :2] * radius),
            str(port),
            ha="center",
            va="center",
            fontsize=9.7,
            fontweight="bold",
            color="white" if port in gateways else INK,
            zorder=5,
        )
    lowest = float(np.min(centre_points[:, 1])) * radius
    blanket_axis.text(
        0.0,
        lowest - 0.36,
        f"cell {highlight}",
        ha="center",
        va="center",
        fontsize=10.5,
        color=VERMILLION,
        fontweight="bold",
    )
    # Equal data units on both axes: the box is filled across, centred upright.
    # Equal data units on both axes: the drawing and its labels fill the box.
    left_edge, right_edge = float(extent[:, 0].min()) - 0.12, float(extent[:, 0].max()) + 0.12
    bottom_edge, top_edge = float(extent[:, 1].min()) - 0.42, float(extent[:, 1].max()) + 0.06
    scale = max((right_edge - left_edge) / 3.66, (top_edge - bottom_edge) / 3.36)
    middle_x = (left_edge + right_edge) / 2.0
    blanket_axis.set_xlim(middle_x - 1.83 * scale, middle_x + 1.83 * scale)
    blanket_axis.set_ylim(top_edge - 3.36 * scale, top_edge)
    blanket_axis.set_aspect("equal", adjustable="box")
    blanket_axis.set_axis_off()
    heading(6.66, "C  A cell's Gaussian blanket")
    blanket_axis.legend(
        handles=[
            plt.Line2D(
                [],
                [],
                marker="o",
                linestyle="",
                markersize=10,
                markerfacecolor="white",
                markeredgecolor=INK,
                label=f"{len(interior)} interior ports",
            ),
            plt.Line2D(
                [],
                [],
                marker="D",
                linestyle="",
                markersize=9,
                markerfacecolor=GREEN,
                markeredgecolor=INK,
                label=f"blanket: {blanket_size} partners",
            ),
            plt.Line2D(
                [],
                [],
                marker="s",
                linestyle="",
                markersize=10,
                markerfacecolor=VERMILLION,
                markeredgecolor=INK,
                label=f"{len(gateways)} own gateways",
            ),
            plt.Line2D(
                [], [], color=GREEN, linewidth=2.4, linestyle=(0, (4, 2)), label="external seam"
            ),
        ],
        loc="upper center",
        bbox_to_anchor=(0.5, 0.0),
        ncol=2,
        fontsize=10.5,
        handletextpad=0.4,
        columnspacing=0.9,
        borderaxespad=0.0,
    )

    # --- panel D: the exact counts by level -----------------------------------
    table_axis.set_axis_off()
    table_axis.set_xlim(0, 10.36)
    table_axis.set_ylim(0, 1.40)
    table_axis.text(
        0.08,
        1.30,
        "D  Exact counts by refinement level",
        ha="left",
        va="center",
        fontsize=12,
        fontweight="bold",
        color=INK,
    )
    columns = (  # header, x in inches, alignment
        ("Level\n(frequency)", 0.10, "left"),
        ("Cells", 1.70, "right"),
        ("Links", 2.55, "right"),
        ("Pentagons\n+ hexagons", 3.90, "right"),
        ("Ports", 4.80, "right"),
        ("Seams", 5.75, "right"),
        ("Port\ntriangles", 6.75, "right"),
        ("Spanning trees\ncell graph = triangulation", 10.30, "right"),
    )
    rows = []
    for level, row in sorted(dual.items()):
        census = federation_model.federation_census(federation_model.federation(level, rule))
        face_sizes = row["goldberg_face_sizes"]
        if level in trees["exact"]:
            pair = trees["exact"][level]
            if pair["cell_graph"] != pair["triangulation"]:
                raise ValueError("planar duality must give equal spanning-tree numbers")
            spanning = _grouped(pair["cell_graph"])
        else:
            spanning = "equal in float log-determinant"
        rows.append(
            (
                f"{level}  ($f$ = {row['frequency']})",
                row["cells"],
                row["cell_links"],
                f"{face_sizes.get(5, 0)} + {face_sizes.get(6, 0)}",
                row["ports"],
                row["seams"],
                census["faces"],
                spanning,
            )
        )
    # A column that reaches five digits groups every entry of four or more digits.
    for index in (1, 2, 4, 5, 6):
        grouped = max(values[index] for values in rows) >= 10_000
        for position, values in enumerate(rows):
            number = values[index]
            text = (
                f"{number:,}".replace(",", "\u2009") if grouped and number >= 1000 else str(number)
            )
            rows[position] = (*values[:index], text, *values[index + 1 :])
    for name, x, align in columns:
        table_axis.text(
            x,
            0.735,
            name,
            ha=align,
            va="bottom",
            fontsize=10.5,
            fontweight="bold",
            color=INK,
            linespacing=1.15,
        )
    table_axis.plot([0.05, 10.32], [0.70, 0.70], color=GREY, linewidth=0.8)
    for y, values in zip((0.56, 0.34, 0.12), rows, strict=True):
        for (_, x, align), value in zip(columns, values, strict=True):
            table_axis.text(x, y, value, ha=align, va="center", fontsize=10.5, color=INK)
    tree_text = " and ".join(
        str(trees["exact"][level]["cell_graph"]) for level in sorted(trees["exact"])
    )
    return _save(
        figure,
        "fig_federations.png",
        f"Panels A and B draw the front halves of the federation cell graphs at refinement levels "
        f"zero and one as Goldberg polyhedra on the sphere: {dual[0]['cells']} and "
        f"{dual[1]['cells']} cells, shown as dots, joined by {dual[0]['cell_links']} and "
        f"{dual[1]['cell_links']} links. Pentagonal faces are orange with a white pentagon at their "
        f"centre and hexagonal faces are blue: {sizes[0][5]} pentagons at level zero, and "
        f"{sizes[1][5]} pentagons with {sizes[1][6]} hexagons at level one. One cell is a vermillion "
        "circle and its three Goldberg neighbours are green diamonds joined to it by thick green "
        "links; at level one the chosen cell is the central triangle of the level-zero cell. Panel C "
        f"opens that level-zero cell at the port level: its {len(interior)} interior ports are white "
        f"circles, its {len(gateways)} gateway ports are vermillion squares, and dashed green "
        "external seams run from each gateway to one partner port, a green diamond, in each of the "
        "three neighbouring cells, which are drawn as faint complete carriers. These "
        f"{blanket_size} partner ports are the cell's blanket in the proper Gaussian. Panel D tabulates, for levels "
        "zero, one and two, the cells, links, pentagonal and hexagonal faces, ports, seams and port "
        f"triangles, and the spanning-tree numbers {tree_text} shared by each cell graph and its "
        "geodesic triangulation at the first two levels; at level two the two log-determinants "
        "agree in floating point.",
        tight=False,
    )


def jitterbug_poster_figure() -> Path:
    """Write the manuscript image and a standalone vector poster."""
    if __package__:
        from .jitterbug_poster import draw_jitterbug_poster
    else:
        from jitterbug_poster import draw_jitterbug_poster

    figure, alt = draw_jitterbug_poster(
        _rotation(math.radians(45), math.radians(35)),
        colours=PROGRAMME_COLOURS,
        text_colours=PROGRAMME_TEXT,
        glyphs=PROGRAMME_GLYPHS,
        ink=INK,
    )
    FIGURES.mkdir(parents=True, exist_ok=True)
    target = FIGURES / "fig_ga_jitterbug.png"
    _write_graphic(
        figure,
        target,
        dpi=300,
        title="Fuller's Jitterbug: From an FCC shell to paired octahedral sites",
    )
    shutil.copyfile(
        target.with_suffix(".pdf"), FIGURES / "OPH-FEP-Synergetics_Jitterbug_Poster.pdf"
    )
    plt.close(figure)
    ALT_TEXT[target.name] = alt
    return target


def reciprocal_readers_figure() -> Path:
    """Show the conditional signals and their decision value across preparation priors."""
    readings = by_key()["fresh-pair-reader-risk"].run().values
    figure, (signals, risks) = plt.subplots(
        1,
        2,
        figsize=(10.0, 3.85),
        layout="constrained",
        gridspec_kw={"width_ratios": [0.94, 1.16]},
    )

    for state, label, offset, marker, colour, fill in (
        ("coherent", "Coherent pair", 0.13, "o", BLUE, BLUE),
        ("dephased", "Dephased pair", -0.13, "s", INK, "white"),
    ):
        values = [readings[f"{reader}_{state}"] for reader in ("link", "phase")]
        ys = np.array([1, 0]) + offset
        signals.scatter(
            [float(value) for value in values],
            ys,
            s=67,
            marker=marker,
            edgecolor=colour,
            facecolor=fill,
            linewidths=1.6,
            label=label,
            zorder=3,
        )
        for value, y in zip(values, ys, strict=True):
            # Place the endpoint label inside the unit interval.
            right = value == 1
            signals.annotate(
                str(value),
                (float(value), y),
                xytext=(-9 if right else 9, 0),
                textcoords="offset points",
                ha="right" if right else "left",
                va="center",
                color=INK,
                fontsize=10,
            )
    signals.axhline(0.50, color=GA_RULE, lw=0.8)
    signals.grid(False, axis="y")
    signals.legend(loc="lower left", borderpad=0, labelspacing=0.3, handletextpad=0.45)
    signals.set(
        xlim=(-0.055, 1.055), ylim=(-0.88, 1.48), xlabel="Probability of a positive reading"
    )
    signals.set_xticks((0, 0.5, 1), ("0", "½", "1"))
    signals.set_yticks((1, 0), ("Link reader", "Phase reader"))
    _panel_title(signals, "A", "Signal given the preparation")

    curve = readings["prior_curve"]
    prior, link, phase = zip(*curve, strict=True)
    threshold = readings["phase_threshold"]
    equal = Fraction(1, 2)
    xs = np.array(prior, dtype=float)
    risks.fill_between(
        xs, np.array(phase, dtype=float), np.array(link, dtype=float), color="#D9E6EE", zorder=1
    )
    risks.axvline(float(threshold), color=GREY, linestyle=":", linewidth=1.15)
    risks.axvline(float(equal), color=GREY, linestyle=":", linewidth=1.15)
    for reader, ys, colour, linestyle, marker, offset, layer in (
        ("Link", link, INK, "--", "o", (8, 0), 3.5),
        ("Phase", phase, BLUE, "-", "s", (9, 7), 3),
    ):
        risks.plot(
            xs,
            [float(y) for y in ys],
            color=colour,
            linestyle=linestyle,
            linewidth=2.25,
            label=f"{reader} reader",
            zorder=layer,
        )
        risk = readings[f"{reader.lower()}_risk"]
        risks.scatter(
            float(equal),
            float(risk),
            s=50,
            marker=marker,
            facecolor="white",
            edgecolor=colour,
            linewidths=1.6,
            zorder=4,
        )
        risks.annotate(
            str(risk),
            (float(equal), float(risk)),
            xytext=offset,
            textcoords="offset points",
            ha="left",
            va="center",
            color=INK,
        )
    risks.set(
        xlabel="Prior probability of a coherent pair",
        ylabel="Minimum error",
        xlim=(-0.025, 1.025),
        ylim=(-0.024, 0.605),
    )
    risks.set_xticks(
        (0, float(threshold), float(equal), 1),
        ("0", f"{threshold}\nswitch", "1/2\nequal odds", "1"),
    )
    risks.set_yticks((0, 0.25, 0.5), ("0", "1/4", "1/2"))
    risks.grid(False, axis="x")
    risks.legend(loc="upper right", fontsize=9.5, borderpad=0, labelspacing=0.3)
    _panel_title(risks, "B", "Decision error across priors")
    alt = (
        f"Panel A. Filled circles represent coherent preparations and open squares dephased "
        f"controls. The link reader gives positive probability {readings['link_coherent']} "
        f"for both. The phase reader gives {readings['phase_coherent']} for the coherent pair "
        f"and {readings['phase_dephased']} for its dephased control. Panel B. The dashed link "
        f"risk and solid phase risk coincide up to coherent prior {threshold}. The shaded "
        f"vertical gap is the reduction in optimal error with the phase reader. At equal "
        f"prior odds the two marked risks are {readings['link_risk']} and {readings['phase_risk']}, "
        f"respectively. Both risks reach zero when the preparation is certain."
    )
    return _save_panel(figure, "fig_reciprocal_readers.png", alt)


def write_registry() -> Path:
    """Write the accessibility registry the renderer reads for figure alt text.

    A label is the file stem with underscores turned into hyphens, so that
    `fig_ga_triangle.png` is `fig:ga-triangle` and matches the `{#fig:ga-triangle}`
    label the manuscript writes under the same figure.
    """
    FIGURES.mkdir(parents=True, exist_ok=True)
    payload = {
        "schema_version": "1.2",
        "generator": "scripts/make_figures.py",
        "figures": [
            {
                "label": "fig:" + name.removeprefix("fig_").removesuffix(".png").replace("_", "-"),
                "filename": name,
                "alt_text": alt,
                "alt": alt,
            }
            for name, alt in sorted(ALT_TEXT.items())
        ],
    }
    target = FIGURES / "figure_registry.json"
    target.write_text(json.dumps(payload, indent=2, sort_keys=False) + "\n", encoding="utf-8")
    return target


def main() -> int:
    """Render every figure, then the registry, and print each written path."""
    _style()
    ALT_TEXT.clear()
    builders = (
        carrier_figure,
        registry_figure,
        descent_figure,
        dstability_figure,
        mediator_figure,
        blanket_figure,
        orbit_figure,
        ivm_figure,
        subdivision_figure,
        cover_figure,
        ga_triangle_figure,
        ga_carrier_figure,
        ga_descent_figure,
        ga_synergetics_figure,
        jitterbug_poster_figure,
        pair_triangles_figure,
        scope_matrix_figure,
        network_figure,
        vertex_shells_figure,
        conjugation_figure,
        families_figure,
        sandwich_figure,
        schedule_figure,
        shell_gauge_figure,
        extended_claims_figure,
        three_way_figure,
        centroid_memory_figure,
        repair_transfer_figure,
        geometry_transfer_figure,
        jitterbug_figure,
        jitterbug_observation_figure,
        readout_transfer_figure,
        federation_figure,
        reciprocal_readers_figure,
    )
    unrendered = {
        name
        for name, obj in globals().items()
        if name.endswith("_figure") and callable(obj) and obj not in builders
    }
    if unrendered:
        raise RuntimeError(f"figure builders missing from the builders tuple: {sorted(unrendered)}")
    for builder in builders:
        print(builder())
    print(write_registry())
    for suffix in (".png", ".pdf"):
        (FIGURES / f"fig_laplacian_roles{suffix}").unlink(missing_ok=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
