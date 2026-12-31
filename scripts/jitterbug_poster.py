"""Draw the Jitterbug graphical abstract from the verified geometry and model.

The programme colours, text shades and glyphs are passed in by
``scripts/make_figures.py``, which defines them once for the whole front
matter: the Jitterbug's fixed bars are Fuller's (Synergetics), the hull
diagonals that complete OPH's seam graph at the icosahedron are OPH's, and
Gaussian quantities are FEP's.
"""

from __future__ import annotations

from collections.abc import Iterable, Mapping
from fractions import Fraction

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import to_rgb
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch, Polygon, Rectangle

from oph_fep_synergetics.core.jitterbug_inference import jitterbug_contraction_census
from oph_fep_synergetics.core.jitterbug_motion import jitterbug_motion_defect
from oph_fep_synergetics.core.jitterbug_projection import jitterbug_pair_projection
from oph_fep_synergetics.core.pair_projection_transfer import (
    pair_projection_transfer_census,
    switching_pair_census,
)
from oph_fep_synergetics.core.readout_motion import moving_readout_census
from oph_fep_synergetics.geometry import jitterbug

PAPER = "#FFFFFF"
MUTED = "#465763"
RULE = "#CBD5E1"
HIGHLIGHT = "#EEF2F5"  # the box behind the pose the lower sections use
REPOSITORY = "https://github.com/docxology/OPH-FEP-Synergetics"
#: The smallest type on the poster. Panel 5 prints the poster at about three
#: quarters of its size, so 10 pt prints at about 7.5 pt.
SMALL = 10.0


def _pale(colour: str, amount: float = 0.78) -> tuple[float, float, float]:
    """Mix a colour with white."""
    return tuple(channel + (1.0 - channel) * amount for channel in to_rgb(colour))


def _pose(axis, parameter, rotation, bars, diagonals, colours, ink, *, highlight=()):
    """Draw the selected seams in a shared projection and scale."""
    points = np.asarray(jitterbug.scaled_jitterbug_vertices(parameter))
    if parameter == 0:
        # At the limit every edge carries two bars. Draw its geometry once.
        points, index = np.unique(points, axis=0, return_inverse=True)
        bars = sorted({tuple(sorted((index[a], index[b]))) for a, b in bars})
    view = points @ rotation.T
    if highlight:
        axis.add_patch(
            Polygon(
                view[list(highlight), :2],
                facecolor=_pale(colours["Synergetics"]),
                edgecolor="none",
                zorder=1,
            )
        )
    segments = [
        (view[[a, b], 2].mean(), a, b, colour, width, style)
        for edges, colour, width, style in (
            (bars, colours["Synergetics"], 1.65, "-"),
            (diagonals, colours["OPH"], 1.8, (0, (3, 2))),
        )
        for a, b in edges
    ]
    for depth, a, b, colour, width, style in sorted(segments):
        axis.plot(
            *view[[a, b], :2].T,
            color=colour,
            linewidth=width,
            linestyle=style,
            alpha=0.95 if depth > 0 or not bars else 0.43,
            solid_capstyle="round",
            zorder=2,
        )
    axis.scatter(*view[:, :2].T, s=12, color=ink, edgecolors=PAPER, linewidths=0.45, zorder=3)
    axis.set(xlim=(-2.07, 2.07), ylim=(-2.05, 2.05), aspect="equal")
    axis.set_axis_off()


def _run(figure, x, y, pieces: Iterable[tuple[str, dict]], *, align="left", **common) -> None:
    """Set styled pieces side by side on one baseline in figure coordinates."""
    renderer = figure.canvas.get_renderer()
    inverse = figure.transFigure.inverted()
    artists, cursor = [], x
    for content, style in pieces:
        artist = figure.text(cursor, y, content, ha="left", va="top", **{**common, **style})
        box = artist.get_window_extent(renderer)
        cursor = float(inverse.transform((box.x1, box.y0))[0])
        artists.append(artist)
    shift = {"left": 0.0, "right": cursor - x}[align]
    for artist in artists:
        artist.set_x(artist.get_position()[0] - shift)


def draw_jitterbug_poster(
    rotation,
    *,
    colours: Mapping[str, str],
    text_colours: Mapping[str, str],
    glyphs: Mapping[str, str],
    ink: str,
):
    """Return the poster figure and a text alternative for the manuscript.

    ``colours``, ``text_colours`` and ``glyphs`` map each programme (``OPH``,
    ``FEP``, ``Synergetics``) to its mark colour, its text shade and its glyph.
    """
    bars = jitterbug.jitterbug_rigid_edges()
    matching = jitterbug.jitterbug_matching_edges()
    triangles = jitterbug.jitterbug_rigid_triangles()
    golden = jitterbug.ICOSAHEDRON_PARAMETER
    half = Fraction(1, 2)
    carrier = jitterbug.jitterbug_snapshot(golden)
    post_ico = jitterbug.jitterbug_snapshot(half)
    limit = jitterbug.jitterbug_snapshot(0)
    inference = jitterbug_contraction_census()
    comparisons = {row["case"]: row for row in inference["continuation_samples"]}
    half_tuned = comparisons["half-tuned"]
    third_inverse_square = comparisons["third-inverse-square"]
    moving = jitterbug_motion_defect(Fraction(3, 5), half, Fraction(1, 3))
    reversing = jitterbug_motion_defect(Fraction(3, 5), half, Fraction(3, 5))
    pair = jitterbug_pair_projection(half_tuned["tuned_weight"])
    motion = moving_readout_census()
    controls = pair_projection_transfer_census()
    switched = switching_pair_census()
    square_past, square_present = controls["cycle4"]["return_probabilities"]
    rank = post_ico["vertex_count"] - half_tuned["nearest_only_nullity"]
    nullity = half_tuned["nearest_only_centered_nullity"]
    decay = inference["tuned_limit"]["mass_clock_covariance_decay_rate"]
    (shared_bar_weight,) = set(limit["bar_multiplicities"])

    figure = plt.figure(figsize=(8.5, 11), facecolor=PAPER)

    def text(x, y, content, size, *, colour=ink, weight="normal", align="left", **kwargs):
        return figure.text(
            x,
            y,
            content,
            fontsize=size,
            color=colour,
            fontweight=weight,
            ha=align,
            va="top",
            linespacing=1.24,
            **kwargs,
        )

    def column_rule(top, bottom):
        figure.add_artist(
            Line2D(
                [0.512, 0.512],
                [bottom, top],
                transform=figure.transFigure,
                color=RULE,
                linewidth=0.8,
            )
        )

    def rule(y):
        figure.add_artist(
            Line2D([0.049, 0.951], [y, y], transform=figure.transFigure, color=RULE, linewidth=0.9)
        )

    programmes = ("OPH", "FEP", "Synergetics")
    for index, programme in enumerate(programmes):
        figure.add_artist(
            Rectangle(
                (index / 3, 0.993),
                1 / 3,
                0.007,
                transform=figure.transFigure,
                facecolor=colours[programme],
                edgecolor="none",
            )
        )
    header = []
    for programme, name in (
        ("Synergetics", "SYNERGETICS"),
        ("OPH", "OBSERVER PATCH HOLOGRAPHY"),
        ("FEP", "FREE ENERGY PRINCIPLE"),
    ):
        header += [
            (glyphs[programme] + " ", {"color": colours[programme]}),
            (name + "     ", {"color": text_colours[programme], "fontweight": "bold"}),
        ]
    _run(figure, 0.050, 0.962, header, fontsize=SMALL)
    text(0.049, 0.931, "Fuller’s Jitterbug", 35, weight="bold")
    text(0.050, 0.874, "From an FCC shell to paired octahedral sites", 20, weight="bold")
    text(
        0.050,
        0.828,
        f"{len(triangles)} rigid triangles stay hinged at their corners while the {len(bars)} bars keep their length.\n"
        "The regular icosahedral hull has the same seam graph as observer patch holography (OPH).\n"
        r"The ratio $t$ compares each joint’s smaller in-plane coordinate magnitude to its larger one.",
        11.0,
        colour=MUTED,
    )

    rule(0.771)
    text(0.050, 0.756, "Four poses at the same bar length and scale", 15, weight="bold")
    legend = figure.add_axes((0.051, 0.693, 0.90, 0.030), facecolor=PAPER)
    legend.set_axis_off()
    legend.legend(
        handles=[
            Line2D([], [], color=colours["Synergetics"], linewidth=2, label="Fixed bar (Fuller)"),
            Rectangle(
                (0, 0), 1, 1, facecolor=_pale(colours["Synergetics"]), label="Same rigid triangle"
            ),
            Line2D(
                [],
                [],
                color=colours["OPH"],
                linewidth=2,
                linestyle=(0, (3, 2)),
                label="Hull diagonal (OPH seam)",
            ),
        ],
        loc="center left",
        ncol=3,
        bbox_to_anchor=(-0.012, 0.45),
        fontsize=10.2,
        frameon=False,
        columnspacing=2.2,
        handlelength=2.3,
    )

    landmarks = (
        (1, "Cuboctahedron", r"$t=1$", "FCC coordination shell"),
        (
            golden,
            "Regular icosahedron",
            r"$t=(\sqrt{5}-1)/2$",
            f"{carrier['hull_edge_count']} equal hull edges",
        ),
        (half, "After the icosahedron", r"$t=1/2$", "Diagonals shorter than bars"),
        (0, "Octahedral limit", r"$t=0$", f"{limit['vertex_count']} sites, two joints each"),
    )
    open_points = np.asarray(jitterbug.scaled_jitterbug_vertices(1)) @ rotation.T
    highlight = max(triangles, key=lambda face: float(open_points[list(face), 2].mean()))
    for index, (parameter, title, label, detail) in enumerate(landmarks):
        center = 0.156 + index * 0.230
        if parameter == half:
            figure.add_artist(
                FancyBboxPatch(
                    (center - 0.112, 0.479),
                    0.224,
                    0.200,
                    boxstyle="round,pad=0.007,rounding_size=0.010",
                    transform=figure.transFigure,
                    facecolor=HIGHLIGHT,
                    edgecolor="none",
                    zorder=-1,
                )
            )
        axis = figure.add_axes((center - 0.104, 0.554, 0.208, 0.138), facecolor="none")
        _pose(
            axis,
            parameter,
            rotation,
            bars,
            matching if 0 < float(parameter) < 1 else (),
            colours,
            ink,
            highlight=highlight if parameter else (),
        )
        text(center, 0.549, title, 10.6, align="center", weight="bold")
        text(center, 0.526, label, SMALL, align="center", colour=MUTED)
        text(center, 0.502, detail, SMALL, align="center", colour=MUTED)
        if index < len(landmarks) - 1:
            text(center + 0.115, 0.629, "→", 11, align="center", colour=MUTED)

    column_rule(0.422, 0.323)
    column_rule(0.274, 0.191)
    column_rule(0.146, 0.079)
    rule(0.463)
    text(0.050, 0.448, "Past the icosahedron, graph choice and weights matter", 14, weight="bold")
    text(0.050, 0.416, r"Two seam graphs at $t=1/2$", 10.8, weight="bold")
    comparison = figure.add_axes((0.052, 0.329, 0.143, 0.071), facecolor="none")
    _pose(comparison, half, rotation, (), matching, colours, ink)
    text(0.125, 0.329, "Nearest seams", SMALL, align="center", colour=text_colours["OPH"])
    text(
        0.205,
        0.391,
        f"Hull  ·  {post_ico['hull_edge_count']} seams, connected\n"
        f"Nearest  ·  {half_tuned['nearest_only_seams']} disjoint dimers\n"
        f"Precision rank {rank}, {nullity} extra null modes",
        SMALL,
        colour=MUTED,
    )

    text(0.540, 0.416, r"Tune the diagonal weight $w=1/t-t$", 10.8, weight="bold")
    text(
        0.540,
        0.391,
        "With unit bars, tuning closes coordinate\n"
        "lag covariances at each fixed pose.\n"
        rf"At $t=1/3$ it needs ${third_inverse_square['tuned_weight']}$."
        rf" Inverse-square gives ${third_inverse_square['closing_weight']}$.",
        SMALL,
        colour=MUTED,
    )

    rule(0.311)
    text(0.050, 0.297, "Jitterbug readouts and the paired limit", 12.6, weight="bold")
    text(0.050, 0.270, "Moving coordinates", 10.2, weight="bold", colour=text_colours["FEP"])
    text(
        0.050,
        0.250,
        f"Contraction leaves residual {moving}.\n"
        f"A hold gives zero, reversal gives {reversing}.\n"
        "Six fixed components recover the covariance.",
        SMALL,
        colour=MUTED,
    )
    text(0.540, 0.270, "Pair means and totals", 10.2, weight="bold", colour=text_colours["FEP"])
    text(
        0.540,
        0.250,
        rf"At $w=3/2$, hidden differences give precision $\!+{pair['pair_mean_opposite_precision']}$"
        "\n"
        rf"across opposite sites and odd lag defect ${pair['odd_lag_two_defect']}$."
        "\n"
        rf"At the paired limit, precision is ${shared_bar_weight}L_{{\rm oct}}$ and"
        "\n"
        rf"accelerated repair has coordinate lag factor $e^{{-{decay}s}}$.",
        SMALL,
        colour=MUTED,
    )

    rule(0.183)
    text(0.050, 0.170, "Beyond the linkage", 12.6, weight="bold")
    text(0.050, 0.144, "Changing readouts", 10.2, weight="bold", colour=text_colours["FEP"])
    text(
        0.050,
        0.124,
        f"A weighted square passes both local triple checks.\n"
        f"A longer lag leaves residual {motion['endpoint_defects'][0]}.\n"
        f"Switching tetrahedral pairs leaves {switched['lag_two_residual']}.",
        SMALL,
        colour=MUTED,
    )
    text(0.540, 0.144, "Fixed pair readouts", 10.2, weight="bold", colour=text_colours["FEP"])
    text(
        0.540,
        0.124,
        "Equal external degrees close all linear lags.\n"
        "Pair counts can still depend on the past. The\n"
        f"square's return probability changes {square_present} → {square_past}.",
        SMALL,
        colour=MUTED,
    )

    rule(0.071)
    text(
        0.050,
        0.060,
        "Daniel Ari Friedman · Bernhard Mueller  |  Observers, Blankets, and Screens",
        SMALL,
        weight="bold",
    )
    text(
        0.050,
        0.041,
        "Derivations and probes: the paper’s Jitterbug supplement",
        SMALL,
        colour=MUTED,
    )
    text(
        0.951,
        0.041,
        "github.com/docxology/OPH-FEP-Synergetics",
        SMALL,
        colour=text_colours["FEP"],
        align="right",
        url=REPOSITORY,
    )
    _run(
        figure,
        0.050,
        0.022,
        [
            ("Sources: ", {"color": MUTED}),
            (
                "Fuller, Synergetics, fig. 460.08",
                {"url": "https://rwgrayprojects.com/synergetics/s04/figs/f6008.html"},
            ),
            ("  ·  ", {"color": MUTED}),
            (
                "Stachel, The HEUREKA-Polyhedron",
                {"url": "https://www.geometrie.tuwien.ac.at/stachel/060_Heureka.pdf"},
            ),
        ],
        fontsize=SMALL,
        color=text_colours["FEP"],
    )

    alt = (
        f"Fuller's Jitterbug is a linkage of {len(triangles)} rigid triangles and {len(bars)} fixed bars, "
        "drawn as green struts, with the hull diagonals that complete OPH's seam graph as dashed "
        "vermillion lines. At a common scale, the FCC shell contracts through the regular icosahedral "
        f"OPH carrier to a highlighted pose at t=1/2 and then to {limit['vertex_count']} paired "
        f"octahedral sites. At t=1/2 the hull has {post_ico['hull_edge_count']} seams. The "
        f"nearest-only drawing shows {half_tuned['nearest_only_seams']} disjoint dimers, precision "
        f"rank {rank}, and {nullity} extra centred null modes. "
        "Matching repair and Gaussian coordinate lag covariance requires diagonal weight 1/t minus t, "
        f"including {half_tuned['tuned_weight']} at t=1/2. Inverse-square weighting fails at t=1/3. "
        f"Moving poses 3/5, 1/2 and 1/3 give normalised covariance residual {moving}. "
        f"Holding the middle pose gives zero and reversing to 3/5 gives {reversing}. "
        "Six fixed slots recover the lag covariance match. At matching conductance 3/2, "
        f"the opposite-site precision entry is positive {pair['pair_mean_opposite_precision']}, "
        f"and the odd pair-total lag defect is {pair['odd_lag_two_defect']}. "
        "The Gaussian limit on shared site values has precision "
        f"{shared_bar_weight} times the octahedral Laplacian. Pair totals freeze on the ordinary attempt clock. "
        f"The accelerated, averaged capacity-two repair has normalised coordinate lag covariance exp(-{decay}s). "
        "At finite weights the pair totals retain memory of which joints carry the loads. "
        "Transfer controls show that the weighted square passes both consecutive triple tests but "
        f"retains a longer residual {motion['endpoint_defects'][0]}. Switching fixed valid pairings "
        f"on the tetrahedron gives residual {switched['lag_two_residual']}. On an adjacent-pair "
        f"square external balance closes linear lags but the return probability changes from "
        f"{square_present} to {square_past} when the past is included. The derivations are in the "
        "paper's Jitterbug supplement."
    )
    return figure, alt
