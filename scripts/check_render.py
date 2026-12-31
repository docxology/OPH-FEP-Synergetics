#!/usr/bin/env python3
"""Check a rendered PDF against the front-matter and reference contract.

The manuscript makes six promises that only a rendered artefact can keep:

1. page 1 is the cover, pages 2 to 6 are the five panels of the graphical
   abstract, and the contents page follows the front matter;
2. each panel page carries its own figure caption, and the PDF includes every
   authored figure and table caption exactly once. The print build uses the
   vector companion for each figure and the cover;
3. every registry key appears in the printed text, which is what shows that the
   registry table is the registry rather than a summary of it;
4. the text margin is the narrow one the manuscript claims, measured from the
   PDF's own word bounding boxes rather than read back from the preamble;
5. numbered references, citations and manuscript tokens resolved, and the
   LaTeX log carries no overfull box;
6. the two plates and the short reproduction guide called out in the co-author
   revision each share a page with their explanatory text.

The layout and printed marker checks read the PDF. With no arguments, the
release check also requires the LaTeX log, its companion .aux file and the
figure accessibility registry. Passing only --pdf checks the PDF standalone;
pass --log as well to check a different release's companion files.
Nothing here computes project results: it is a check on the render, and it exits
non-zero when a promise is broken.
"""

from __future__ import annotations

import argparse
import json
import re
import shutil
import subprocess
import sys
from collections import Counter
from pathlib import Path

PROJECT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(PROJECT))
sys.path.insert(0, str(PROJECT / "src"))

from oph_fep_synergetics.analysis.registry import CORRESPONDENCES  # noqa: E402
from scripts.manuscript_refs import index_references, read_sections  # noqa: E402

DEFAULT_PDF = PROJECT / "output" / "pdf" / "OPH-FEP-Synergetics_combined.pdf"
DEFAULT_LOG = PROJECT / "output" / "pdf" / "_combined_manuscript.log"

#: The panels of the graphical abstract, in the order they must occupy pages.
PANELS = ("Panel 1", "Panel 2", "Panel 3", "Panel 4", "Panel 5")

#: The physical pages the five panels must occupy.
PANEL_PAGES = tuple(range(2, 2 + len(PANELS)))

OVERFULL = re.compile(r"Overfull \\[hv]box")
UNDEFINED_CITATION = re.compile(
    r"Citation [`'][^']+'[^\n]*undefined|There were undefined citations"
)
UNDEFINED_REFERENCE = re.compile(
    r"LaTeX Warning: (?:Reference[^\n]*\bundefined\b|There were undefined references)"
)
PRINTED_REFERENCE_PLACEHOLDER = re.compile(
    r"\[\?\]|\[@(?:sec|eq|fig|tbl|def|prop|thm|lem|cor|rmk|exa):[\w-]+\]"
    r"|\{#(?:fig|tbl):[\w-]+\}"
    r"|\b(?:section|equation|figure|table|definition|proposition|theorem|lemma|"
    r"corollary|remark|example)\s+\(?\?\?",
    re.IGNORECASE,
)
TOKEN = re.compile(r"\{\{[A-Z][A-Z0-9_]*\}\}")
CAPTION_LABEL = re.compile(r"(?m)^[ \t]*(Figure|Table)[ \t]+(\d+)[ \t]*:")
AUX_LABEL = re.compile(r"(?m)^\\newlabel\{((?:fig|tbl):[a-z0-9_-]+)\}\{\{(\d+)\}")


def pdf_text(pdf: Path) -> list[str]:
    """Return the layout text of each physical page, one entry per page."""
    binary = shutil.which("pdftotext")
    if binary is None:
        raise SystemExit("pdftotext is not on PATH; install poppler to check a render")
    completed = subprocess.run(
        [binary, "-layout", str(pdf), "-"],
        capture_output=True,
        check=True,
        text=True,
    )
    return completed.stdout.split("\f")[:-1]


def text_left_margin(pdf: Path, page: int) -> float | None:
    """Return the leftmost text coordinate on a page, in points, measured from the PDF.

    The margin is a promise about the layout, so it is measured on the artefact
    rather than read from the preamble: ``pdftotext -bbox`` reports the bounding
    box of every word, and the smallest x is where the text block starts.
    """
    binary = shutil.which("pdftotext")
    if binary is None:
        return None
    completed = subprocess.run(
        [binary, "-bbox", "-f", str(page), "-l", str(page), str(pdf), "-"],
        capture_output=True,
        check=True,
        text=True,
    )
    lefts = [float(value) for value in re.findall(r'xMin="([\d.]+)"', completed.stdout)]
    return min(lefts) if lefts else None


def caption_pages(pages: list[str]) -> dict[int, int]:
    """Return how many figure captions each physical page carries."""
    return {
        number: sum(kind == "Figure" for kind, _ in CAPTION_LABEL.findall(text))
        for number, text in enumerate(pages, start=1)
    }


def caption_inventory(pages: list[str], kind: str, expected: int) -> tuple[bool, str]:
    """Compare printed caption numbers with the sequence implied by the source."""
    counts = Counter(
        int(number)
        for page in pages
        for label, number in CAPTION_LABEL.findall(page)
        if label == kind
    )
    wanted = set(range(1, expected + 1))
    missing = sorted(wanted - counts.keys())
    unexpected = sorted(counts.keys() - wanted)
    repeated = sorted(number for number, count in counts.items() if count > 1)
    differences = [
        f"{name} {items}"
        for name, items in (
            ("missing", missing),
            ("unexpected", unexpected),
            ("repeated", repeated),
        )
        if items
    ]
    report = f"{kind.lower()} captions: {counts.total()}/{expected}"
    if differences:
        return False, f"{report} ({'; '.join(differences)})"
    return True, report


def panel_page_map(pages: list[str]) -> dict[str, int]:
    """Return the physical page each panel label first appears on."""
    found: dict[str, int] = {}
    for panel in PANELS:
        for number, text in enumerate(pages, start=1):
            if panel in text:
                found[panel] = number
                break
    return found


def contents_page(pages: list[str]) -> int | None:
    """Return the physical page holding the contents heading, if any."""
    for number, text in enumerate(pages, start=1):
        if re.search(r"^\s*Contents\s*$", text, re.M):
            return number
    return None


def missing_keys(text: str, keys: tuple[str, ...]) -> list[str]:
    """Return missing registry keys, accepting words wrapped across two lines."""
    unwrapped = re.sub(r"(?<=[a-z0-9-])\n[ \t]*(?=[a-z0-9-])", "", text)
    return [key for key in keys if key not in text and key not in unwrapped]


def log_findings(log_text: str) -> dict[str, object]:
    """Return the LaTeX log findings a render must not produce."""
    return {
        "overfull": len(OVERFULL.findall(log_text)),
        "undefined_citations": bool(UNDEFINED_CITATION.search(log_text)),
        "undefined_references": bool(UNDEFINED_REFERENCE.search(log_text)),
        "unresolved_tokens": TOKEN.findall(log_text),
    }


def check(
    pdf: Path = DEFAULT_PDF,
    log: Path | None = DEFAULT_LOG,
    *,
    keys: tuple[str, ...] = tuple(entry.key for entry in CORRESPONDENCES),
) -> tuple[bool, list[str]]:
    """Check a release render, or its standalone PDF when `log` is None."""
    lines: list[str] = []
    passed = True

    if not pdf.is_file():
        return False, [f"missing render: {pdf}"]
    pages = pdf_text(pdf)
    lines.append(f"pdf: {pdf} ({len(pages)} physical pages)")

    cover = pages[0] if pages else ""
    cover_ok = "Observers, Blankets, and Screens" in cover
    lines.append(f"cover on page 1: {'ok' if cover_ok else 'FAIL'}")
    passed &= cover_ok

    found = panel_page_map(pages)
    for panel, expected in zip(PANELS, PANEL_PAGES, strict=True):
        actual = found.get(panel)
        ok = actual == expected
        passed &= ok
        lines.append(f"{panel} on page {expected}: {'ok' if ok else f'FAIL (page {actual})'}")

    captions = caption_pages(pages)
    for panel, expected in zip(PANELS, PANEL_PAGES, strict=True):
        ok = captions.get(expected, 0) == 1
        passed &= ok
        lines.append(
            f"{panel} figure on page {expected}: {'ok' if ok else 'FAIL (expected one caption)'}"
        )
    references = index_references(read_sections(PROJECT / "docs/manuscript"))
    figure_labels = set(references.labels("fig"))
    table_labels = set(references.labels("tbl"))
    expected = {figure.label: figure.filename for figure in references.figures} | {
        "fig:cover": "fig_cover.png"
    }
    for kind, labels in (("Figure", figure_labels), ("Table", table_labels)):
        ok, report = caption_inventory(pages, kind, len(labels))
        lines.append(report)
        passed &= ok

    # These editorial groupings must survive repagination and figure renumbering.
    blocks = {
        "carrier plate and conclusion": (
            "graph distance organizes contrast variances",
            "Which part of the model agrees?",
            "the location of an equilibrium",
        ),
        "extensions plate and introduction": (
            "A doubled load gives an exact first-entry law",
            "connects the exact transition coefficients",
        ),
        "reader comparison instructions": (
            "Reproducing the reader comparison",
            "verify --key bridge-reader-obstruction",
            "when comparing the implementation with the cited source",
        ),
    }
    normalized_pages = [" ".join(page.split()) for page in pages]
    for name, phrases in blocks.items():
        matches = [
            index
            for index, page in enumerate(normalized_pages, 1)
            if all(phrase in page for phrase in phrases)
        ]
        ok = len(matches) == 1
        lines.append(f"{name} together: {f'page {matches[0]}' if ok else 'FAIL'}")
        passed &= ok

    registry_file = pdf.parent.parent / "figures" / "figure_registry.json"
    if log is not None:
        if registry_file.is_file():
            payload = json.loads(registry_file.read_text(encoding="utf-8"))
            entries = payload["figures"]
            observed = {entry["label"]: entry["filename"] for entry in entries}
            registry_ok = (
                len(entries) == len(observed)
                and expected == observed
                and all(entry.get("alt") for entry in entries)
            )
            lines.append(
                f"accessibility registry matches image declarations: {'ok' if registry_ok else 'FAIL'}"
            )
            passed &= registry_ok
        else:
            lines.append(f"accessibility registry: not found at {registry_file}")
            passed = False

    margin_page = min(PANEL_PAGES[-1] + 2, len(pages))
    margin = text_left_margin(pdf, margin_page)
    if margin is None:
        lines.append("left text margin: unavailable")
        passed = False
    else:
        margin_ok = margin <= 0.6 * 72
        passed &= margin_ok
        lines.append(
            f"left text margin on page {margin_page}: {margin:.1f} pt = {margin / 72:.3f} in "
            f"{'ok' if margin_ok else 'FAIL (wider than 0.6 in)'}"
        )

    contents = contents_page(pages)
    contents_ok = contents == PANEL_PAGES[-1] + 1
    lines.append(
        f"contents after the panels: {'ok (page %d)' % contents if contents_ok else 'FAIL'}"
    )
    passed &= contents_ok

    text = "\f".join(pages)
    absent = missing_keys(text, keys)
    lines.append(f"registry keys printed: {len(keys) - len(absent)}/{len(keys)}")
    if absent:
        lines.append("  absent: " + ", ".join(absent))
    passed &= not absent

    placeholders = PRINTED_REFERENCE_PLACEHOLDER.findall(text)
    lines.append(f"printed unresolved references or citations: {len(placeholders)}")
    passed &= not placeholders
    printed_tokens = sorted(set(TOKEN.findall(text)))
    lines.append(f"printed unresolved tokens: {len(printed_tokens)}")
    if printed_tokens:
        lines.append("  unresolved: " + ", ".join(printed_tokens))
    passed &= not printed_tokens

    if log is None:
        lines.append("log: not requested for the standalone PDF check")
    else:
        if log.is_file():
            log_text = log.read_text(encoding="utf-8", errors="replace")
            # LuaTeX wraps long filenames at its log line limit.
            print_sources = set(
                re.findall(r"<use \.\./figures/([^<>/]+\.pdf)>", "".join(log_text.splitlines()))
            )
            expected_sources = {Path(name).with_suffix(".pdf").name for name in expected.values()}
            missing = sorted(expected_sources - print_sources)
            lines.append(
                f"vector print sources: {len(expected_sources) - len(missing)}/{len(expected_sources)}"
            )
            if missing:
                lines.append("  missing vector figures: " + ", ".join(missing))
            passed &= not missing
            findings = log_findings(log_text)
            lines.append(
                "log: {overfull} overfull boxes, undefined citations {undefined_citations}, "
                "undefined references {undefined_references}, unresolved tokens {unresolved_tokens}".format(
                    **findings
                )
            )
            passed &= findings["overfull"] == 0
            passed &= not findings["undefined_citations"]
            passed &= not findings["undefined_references"]
            passed &= not findings["unresolved_tokens"]
        else:
            lines.append(f"log: not found at {log}")
            passed = False
        aux = log.with_suffix(".aux")
        if aux.is_file():
            labels = Counter(
                label for label, _ in AUX_LABEL.findall(aux.read_text(encoding="utf-8"))
            )
            mismatches = sorted((figure_labels | table_labels) ^ labels.keys())
            repeated = sorted(label for label, count in labels.items() if count > 1)
            aux_ok = not mismatches and not repeated
            lines.append(
                f"LaTeX figure and table targets: {sum(labels.values())}/{len(figure_labels | table_labels)}"
            )
            if mismatches or repeated:
                lines.append("  mismatched or repeated labels: " + ", ".join(mismatches + repeated))
            passed &= aux_ok
        else:
            lines.append(f"LaTeX aux: not found at {aux}")
            passed = False

    return passed, lines


def main(argv: list[str] | None = None) -> int:
    """Run the checks and print the report."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--pdf", type=Path, help="check this PDF standalone unless --log is given")
    parser.add_argument("--log", type=Path, help="check this log and its companion .aux file")
    arguments = parser.parse_args(argv)
    pdf = DEFAULT_PDF if arguments.pdf is None else arguments.pdf
    log = DEFAULT_LOG if arguments.pdf is None and arguments.log is None else arguments.log
    passed, lines = check(pdf, log)
    for line in lines:
        print(line)
    print("PASS" if passed else "FAIL")
    return 0 if passed else 1


if __name__ == "__main__":
    raise SystemExit(main())
