"""The manuscript as it is rendered: tokens, citations, labels and the registry table.

These are the gates the PDF render enforces indirectly. Each one is checked here
so that a defect is reported by the suite rather than by a failed LaTeX run.
"""

from __future__ import annotations

import json
import re
from pathlib import Path

import pytest

from oph_fep_synergetics.analysis.registry import CORRESPONDENCES
from oph_fep_synergetics.manuscript_variables import MANUSCRIPT_TOKENS
from scripts.manuscript_refs import formal_claim_ledger, index_references, read_sections
from scripts.render_docs import render_concordance

PROJECT = Path(__file__).resolve().parents[1]
MANUSCRIPT = PROJECT / "docs/manuscript"
SECTIONS = sorted(MANUSCRIPT.glob("[0-9]*.md"))

#: Tokens that are part of the published value set but are not inlined in the
#: prose. Each entry states why, and the set is asserted to be exact, so a token
#: cannot quietly stop being quoted.
UNUSED_TOKENS: dict[str, str] = {}

CODE_SPAN = re.compile(r"`[^`\n]*`")
TOKEN = re.compile(r"\{\{([A-Z][A-Z0-9_]*)\}\}")
CITATION = re.compile(r"@([A-Za-z][A-Za-z0-9_]*)")
REFERENCE_PREFIXES = ("sec", "eq", "fig", "tbl", "def", "prop", "thm", "lem", "cor", "rmk", "exa")
SECTION_HEADING = re.compile(r"# .+ \{#sec:[a-z0-9_-]+\}")


def _raw_text() -> str:
    """Every rendered section, exactly as the hydration step receives it."""
    return "\n".join(path.read_text(encoding="utf-8") for path in SECTIONS)


def _text_without_code_spans() -> str:
    """The same text with code spans removed.

    A citation inside backticks documents the syntax rather than resolving to an
    entry, which is how the manuscript shows `[@key]` and `[@sec:…]`.
    """
    return "\n".join(CODE_SPAN.sub("", path.read_text(encoding="utf-8")) for path in SECTIONS)


def _prose_lines(path: Path) -> list[str]:
    """The lines of a section that are not inside a fenced code block."""
    lines: list[str] = []
    in_fence = False
    for line in path.read_text(encoding="utf-8").splitlines():
        if line.startswith("```"):
            in_fence = not in_fence
            continue
        if not in_fence:
            lines.append(line)
    return lines


def test_the_section_files_are_the_ones_the_renderer_discovers():
    expected = {
        "00_00_graphical_abstract.md",
        "00_abstract.md",
        "01_introduction.md",
        "02_framework.md",
        "03_method.md",
        "04_correspondences.md",
        "05_disagreements.md",
        "06_complementarities.md",
        "06_finite_extensions.md",
        "08_00_scope.md",
        "07_00_three_way_limits.md",
        "07_01_transfer_criteria.md",
        "07_03_candidate_laws.md",
        "08_reproducibility.md",
        "90_ontology_concordance.md",
        "91_supplement_jitterbug.md",
        "92_supplement_records.md",
        "99_references.md",
    }
    assert {path.name for path in SECTIONS} == expected
    # The supplements follow every main-text chapter and the references close
    # the document, in the renderer's lexicographic order of numbered stems.
    names = [path.name for path in SECTIONS]
    supplement = names.index("91_supplement_jitterbug.md")
    assert all(name < "90" for name in names[: names.index("90_ontology_concordance.md")])
    assert names.index("90_ontology_concordance.md") < supplement < names.index("92_supplement_records.md") < names.index("99_references.md")
    assert names[-1] == "99_references.md"


def test_every_token_resolves_to_a_bound_value():
    used = set(TOKEN.findall(_raw_text()))
    assert used, "the manuscript quotes no bound value"
    assert used <= set(MANUSCRIPT_TOKENS)


def test_the_published_value_set_is_used_except_where_documented():
    used = set(TOKEN.findall(_raw_text()))
    assert set(MANUSCRIPT_TOKENS) - used - set(UNUSED_TOKENS) == set()
    assert set(UNUSED_TOKENS) <= set(MANUSCRIPT_TOKENS)


#: Literal numbers that are structure, citation metadata or layout rather than
#: claim values. Each pattern says what it excuses; any other number in the
#: manuscript must arrive as a {{TOKEN}} bound to a BoundValue.
LITERAL_ALLOWLIST = tuple(
    re.compile(pattern)
    for pattern in (
        r"\[@[^\]\n]*\]",                    # bracketed citations including source locators
        r"@[\w:-]+",                          # inline citations and cross-references
        r"(?:width|height)=\d+%",              # figure layout
        r"\\setcounter\{page\}\{\d+\}",       # page plumbing
        r"\bPR-01\b",                         # OPH's own premise label
        r"\bA3\b",                            # the root lattice's name
        r"Panel \d",                          # panel headings
        r"^\s*\d+\.\s",                       # ordered-list markers
        r"Items \d+ to \d+",                  # the contributions cross-reference
        r"\|\s*\d+\s*\|",                     # the adjacency table's port-index columns
        r"port\s+0\s+meets\s+ports\s+1,2,3,4,6",  # the common-labelling example's port labels
        r"2, ?1, ?1, ?0",                     # the neighbour-move generator tuple (2,1,1,0)
        r"\{#sec:[a-z0-9_-]+\}",              # section labels in headings
        r"\\binom\{13\}\{11\}",               # the shell-size formula's arguments
        r"\bCC BY-NC-SA 4\.0\b",
        r"\bCC BY 4\.0\b",
        r"\bApache-2\.0\b",
        r"\bMIT\b",
        r"10\.5281/zenodo\.\d+",              # DOIs
        r"\]\(https://[^\s)]+\)",            # link destinations are identifiers
        r"schema-\d",                         # FEP_Formal's roster schema version
    )
)

#: A math span that carries a letter or a command is a formula, not a value; a
#: digits-only span is a claim and must be a token instead.
def _numeric_fragments() -> list[str]:
    """Every numeric literal outside tokens, code, formulas and the allowlist."""
    fragments: list[str] = []
    for path in SECTIONS:
        fenced = False
        display_math = False
        math_carry = False
        for number, line in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
            stripped = line.strip()
            if stripped.startswith("```"):
                fenced = not fenced
                continue
            if fenced:
                continue
            if display_math:
                if "$$" in stripped:
                    display_math = False
                continue
            if stripped.startswith("$$"):
                display_math = True
                continue
            if math_carry:
                if line.count("$") % 2 == 1:
                    math_carry = False
                continue
            text = CODE_SPAN.sub("", line)
            if text.count("$") % 2 == 1:
                # an unclosed span: its tail is a formula continuing next line
                head, sep, _ = text.rpartition("$")
                text = head + sep
                math_carry = True
            pieces: list[str] = []
            for part in re.split(r"(\$[^$]*\$)", text):
                if len(part) > 1 and part.startswith("$") and part.endswith("$"):
                    if re.search(r"[A-Za-z\\]", part[1:-1]):
                        continue
                    pieces.append(f" {part[1:-1]} ")
                else:
                    pieces.append(part)
            text = TOKEN.sub(" ", "".join(pieces))
            for pattern in LITERAL_ALLOWLIST:
                text = pattern.sub(" ", text)
            for match in re.finditer(r"\d+(?:\.\d+)?", text):
                fragments.append(
                    f"{path.name}:{number}: {match.group(0)} :: {stripped[:70]}"
                )
    return fragments


def test_no_hard_coded_numbers_in_the_manuscript():
    """Every number the prose quotes arrives as a bound token; nothing is pasted."""
    fragments = _numeric_fragments()
    assert fragments == [], "\n".join(fragments[:25])


def test_every_citation_resolves_and_every_entry_is_cited():
    cited = {
        key for key in CITATION.findall(_text_without_code_spans()) if key not in REFERENCE_PREFIXES
    }
    bib = set(
        re.findall(
            r"^@[a-zA-Z]+\{([^,]+),",
            (MANUSCRIPT / "references.bib").read_text(encoding="utf-8"),
            re.M,
        )
    )
    assert cited == bib


def test_every_top_level_heading_carries_a_section_label():
    for path in SECTIONS:
        for line in _prose_lines(path):
            if line.startswith("# "):
                assert SECTION_HEADING.fullmatch(line), f"{path.name}: {line}"


def test_the_manuscript_status_notes_are_not_a_rendered_section():
    # The renderer treats any top-level *.md as a section, so the outline lives
    # under a name the discovery step excludes.
    assert (MANUSCRIPT / "MANUSCRIPT_STATUS.md").is_file()
    assert not (MANUSCRIPT / "OUTLINE.md").exists()


def test_config_is_token_free_and_enables_pdf_html():
    text = CODE_SPAN.sub("", (MANUSCRIPT / "config.yaml").read_text(encoding="utf-8"))
    assert not TOKEN.search(text)
    assert "pdf: true" in text
    assert "html: true" in text
    for fmt in ("slides", "docx", "epub"):
        assert f"{fmt}: false" in text


def test_the_registry_table_matches_the_registry_in_order():
    lines = (MANUSCRIPT / "03_method.md").read_text(encoding="utf-8").splitlines()
    header = next(
        index
        for index, line in enumerate(lines)
        if line.startswith("| Key | Kind | Status | Pair |")
    )
    rows: list[tuple[str, ...]] = []
    for line in lines[header + 2 :]:
        if not line.startswith("|"):
            break
        rows.append(tuple(cell.strip().strip("`") for cell in line.split("|")[1:5]))
    assert rows == [(entry.key, entry.kind, entry.status, entry.pair) for entry in CORRESPONDENCES]


def test_concordance_reports_provenance_for_each_caption_token():
    report = render_concordance().splitlines()
    figure = next(line for line in report if line.startswith("| `fig:laplacian-roles` |"))
    assert "`{{CANDIDATE_BARE_HOPPING_READ}}`: probe:bare-hopping-first-read:separated_read" in figure
    citation = "OPH model/candidate_laws/null_hopping/README.md (two-load discriminator table)"
    assert f"`{{{{CANDIDATE_BARE_HOPPING_PUBLISHED}}}}`: {citation}" in figure
    assert f"`{{{{CANDIDATE_REFERENCE_PUBLISHED}}}}`: {citation}" in figure
    table_caption_token = next(line for line in report if line.startswith("| `{{CARRIER_DEGREE}}` |"))
    assert "`02_framework.md`" in table_caption_token
    assert "book/44-appendix-a.md:45" in table_caption_token
    computed = next(line for line in report if line.startswith("| `{{SHELL_STRICT_DESCENT}}` |"))
    assert "gated_descent_census over the 78-state shell" in computed


def test_figure_links_match_the_accessibility_registry():
    references = index_references(read_sections(MANUSCRIPT))
    linked = {figure.label: figure.filename for figure in references.figures}
    assert len(references.figures) == len(linked) == 34, sorted(linked)
    assert set(linked) == set(references.labels("fig"))
    registry = PROJECT / "output" / "figures" / "figure_registry.json"
    if not registry.is_file():  # the figures are generated artefacts
        return
    payload = json.loads(registry.read_text(encoding="utf-8"))
    entries = {entry["label"]: entry for entry in payload["figures"]}
    # The cover is the one registry entry no section links: `config.yaml` places
    # it as the page-1 cover art through `paper.cover.image`, and its alt text
    # lives in the same registry so that the tagged render and the EPUB cover
    # share one source.
    registry_only = {"fig:cover": "fig_cover.png"}
    assert {label: entry["filename"] for label, entry in entries.items()} == linked | registry_only
    for label in [*linked, *registry_only]:
        assert entries[label]["alt"], label
    for filename in [*linked.values(), *registry_only.values()]:
        assert (registry.parent / filename).stat().st_size > 10_000, filename


def test_every_numbered_object_has_a_resolving_reference():
    references = index_references(read_sections(MANUSCRIPT))
    assert not references.problems(), "\n".join(references.problems())


def test_reference_index_handles_attribute_order_and_excludes_examples(tmp_path):
    sections = {
        "01_intro.md": """
# Introduction {#sec:intro}

::: {.proposition #prop:real}
The proposition.
:::

![Caption [@fig:picture; @prop:real].](../../output/figures/fig_picture.png){#fig:picture}

`[@fig:inline-example] {#prop:inline-example}` and <!-- [@prop:comment] {#prop:comment} -->

```markdown
[@fig:fenced-example] {#fig:fenced-example} {#prop:fenced-example}
```
""",
        "02_results.md": "See [@sec:intro; @fig:picture].",
    }
    references = index_references(sections)
    assert references.problems() == []
    assert references.figures[0].caption == "Caption [@fig:picture; @prop:real]."
    assert references.cited_by == {"prop:real": ("01_intro.md",), "sec:intro": ("02_results.md",),
                                   "fig:picture": ("02_results.md",)}
    manuscript = tmp_path / "docs" / "manuscript"
    manuscript.mkdir(parents=True)
    for filename, text in sections.items():
        (manuscript / filename).write_text(text, encoding="utf-8")
    assert formal_claim_ledger(tmp_path) == {"claims": [{
        "claim_id": "prop:real",
        "kind": "citation",
        "value": "prop:real",
        "source": "docs/manuscript/01_intro.md#prop:real",
        "artifact_path": "docs/manuscript/01_intro.md",
        "source_tier": "authored_formal_label",
    }]}

    invalid = "Another anchor {#prop:real}. See [@fig:missing; @prop:missing]."
    broken = index_references({**sections, "02_results.md": invalid})
    assert len(broken.problems()) == 4
    assert any(problem.startswith("duplicate label prop:real") for problem in broken.problems())
    assert any(problem.startswith("no target for fig:missing") for problem in broken.problems())
    assert any(problem.startswith("no in-text reference to fig:picture") for problem in broken.problems())
    (manuscript / "02_results.md").write_text(invalid, encoding="utf-8")
    with pytest.raises(ValueError, match=r"(?s)duplicate label prop:real.*no target for prop:missing"):
        formal_claim_ledger(tmp_path)
