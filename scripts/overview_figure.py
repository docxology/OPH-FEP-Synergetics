"""Draw the repository's lightweight SVG from the two Reciprocal Seam probes."""

from __future__ import annotations

from oph_fep_synergetics.core.reciprocal_observers import journal_census, reader_census


def render_overview() -> str:
    """Report the finite journal trace and equal-prior decision risks as accessible SVG."""
    journal = journal_census()
    counts = journal["level0_origin_counts"]
    readers = reader_census()
    desc = (
        f"At successive versions, home zero records {', '.join(map(str, counts))} "
        f"distinct origins. Its journal seals at version {journal['level0_seal']}. "
        f"With equal preparation priors, minimum classification error is "
        f"{readers['link_risk']} for the link reader and {readers['phase_risk']} "
        f"for the phase reader."
    )
    # Separate scales preserve the different units: a count of known origins
    # in the first panel, a probability of error in the second.
    x0, x1 = 68, 708
    y0, y1 = 224, 122
    points = [
        (x0 + i * (x1 - x0) / (len(counts) - 1), y0 - n / journal["level0_homes"] * (y0 - y1))
        for i, n in enumerate(counts)
    ]
    staircase = [f"M{points[0][0]:.1f},{points[0][1]:.1f}"]
    for x, y in points[1:]:
        staircase.append(f"H{x:.1f}V{y:.1f}")
    marks = []
    for version, ((x, y), n) in enumerate(zip(points, counts, strict=True)):
        marks.extend(
            (
                f'<circle cx="{x:.1f}" cy="{y:.1f}" r="4.5" fill="#096b72"/>',
                f'<text x="{x:.1f}" y="{y - 12:.1f}" class="value" text-anchor="middle">{n}</text>',
                f'<text x="{x:.1f}" y="{y0 + 23}" class="tick" text-anchor="middle">{version}</text>',
            )
        )
    bars = []
    origin, width = 242, 396
    for i, (label, key, colour) in enumerate(
        (("Link reader", "link_risk", "#576374"), ("Phase reader", "phase_risk", "#93530e"))
    ):
        risk = readers[key]
        y = 383 + i * 42
        length = float(risk) * width
        bars.extend(
            (
                f'<text x="50" y="{y + 7}" class="axis">{label}</text>',
                f'<rect x="{origin}" y="{y - 9}" width="{length:.1f}" height="17" fill="{colour}"/>',
                f'<text x="{origin + length + 12:.1f}" y="{y + 7}" class="value">{risk}</text>',
            )
        )
    return f'''<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 780 504" role="img" aria-labelledby="title desc">
  <title id="title">What reaches an observer, and what can it infer?</title>
  <desc id="desc">{desc}</desc>
  <style>
    text {{ font-family: "DejaVu Sans", Arial, sans-serif; fill: #1b2936; }}
    .heading {{ font-size: 24px; font-weight: 700; }}
    .axis {{ font-size: 19px; }}
    .value {{ font-size: 18px; font-weight: 700; }}
    .tick {{ font-size: 16px; fill: #435366; }}
  </style>
  <rect x="1" y="1" width="778" height="502" rx="12" fill="#fff" stroke="#c3cdd3"/>
  <text x="38" y="45" class="heading">How far do records travel?</text>
  <text x="38" y="76" class="axis">Distinct origins known to one home on the {journal["level0_homes"]}-home Goldberg graph</text>
  <path d="M{x0} {y0}H{x1}" fill="none" stroke="#9caab3"/>
  <path d="{" ".join(staircase)}" fill="none" stroke="#096b72" stroke-width="3"/>
  {" ".join(marks)}
  <text x="388" y="277" class="tick" text-anchor="middle">Local journal version</text>
  <path d="M38 293H742" stroke="#c3cdd3"/>
  <text x="38" y="330" class="heading">How well can a reader distinguish the preparations?</text>
  <text x="38" y="358" class="axis">Minimum error for a coherent or dephased pair at equal prior odds</text>
  {" ".join(bars)}
  <path d="M{origin} 449h{width}m-{width} -81v81" fill="none" stroke="#9caab3"/>
  <g class="tick" text-anchor="middle">
    <text x="{origin}" y="473">0</text><text x="{origin + width / 2}" y="473">½</text>
    <text x="{origin + width}" y="473">1</text>
  </g>
</svg>
'''
