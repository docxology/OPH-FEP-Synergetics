"""The generated documents stay in step with the registry they describe."""

from __future__ import annotations

import importlib.util
import json
import os
import re
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


def _load_renderer():
    spec = importlib.util.spec_from_file_location(
        "render_docs", ROOT / "scripts" / "render_docs.py"
    )
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_rendered_registry_document_is_current():
    renderer = _load_renderer()
    current = (ROOT / "docs" / "CORRESPONDENCES.md").read_text(encoding="utf-8")
    assert current == renderer.render_registry()
    keys = {entry.key for entry in renderer.CORRESPONDENCES}
    headings = re.findall(r"^## `([a-z0-9-]+)`$", current, re.M)
    index = re.findall(r"^\| \[`([a-z0-9-]+)`\]\(#\1\)", current, re.M)
    assert len(index) == len(headings) == len(keys)
    assert set(headings) == set(index) == keys
    for entry in renderer.CORRESPONDENCES:
        assert f"[`{entry.key}`](#{entry.key})" in current
        code = entry.probe.__code__
        path = Path("src", *entry.probe.__module__.split(".")).with_suffix(".py")
        assert f"[`{entry.probe.__name__}`](../{path.as_posix()}#L{code.co_firstlineno})" in current
        declaration = (ROOT / path).read_text().splitlines()[code.co_firstlineno - 1]
        assert entry.probe.__name__ in declaration


def test_rendered_values_document_is_current():
    renderer = _load_renderer()
    current = (ROOT / "docs" / "MANUSCRIPT_VALUES.md").read_text(encoding="utf-8")
    assert current == renderer.render_values()


def test_rendered_concordance_document_is_current():
    renderer = _load_renderer()
    current = (ROOT / "docs" / "CONCORDANCE.md").read_text(encoding="utf-8")
    assert current == renderer.render_concordance()


def test_rendered_ontology_supplement_is_current():
    renderer = _load_renderer()
    current = (ROOT / "docs/manuscript" / "90_ontology_concordance.md").read_text(encoding="utf-8")
    assert current == renderer.render_ontology()


def test_ontology_supplement_rejects_unresolved_evidence(tmp_path, monkeypatch):
    renderer = _load_renderer()
    original = renderer.ONTOLOGY_SOURCE.read_text(encoding="utf-8")
    source = tmp_path / "ontology.json"
    monkeypatch.setattr(renderer, "ONTOLOGY_SOURCE", source)
    for field, replacement, expected in (
        ("probes", ["typo-probe"], "typo-probe"),
        ("citations", ["typo-citation"], "typo-citation"),
        ("pinned_sources", [{"id": "oph", "symbol": "typo-identifier"}], "typo-identifier"),
    ):
        document = json.loads(original)
        document["groups"][0]["entries"][0][field] = replacement
        source.write_text(json.dumps(document), encoding="utf-8")
        with pytest.raises(ValueError, match=expected):
            renderer.render_ontology()
    document = json.loads(original)
    tested_entry = next(
        entry for group in document["groups"] for entry in group["entries"]
        if entry["relation"] == "model-correspondence"
    )
    tested_entry["probes"] = []
    source.write_text(json.dumps(document), encoding="utf-8")
    with pytest.raises(ValueError, match="requires an executable probe"):
        renderer.render_ontology()


def test_the_outline_names_every_registered_claim():
    renderer = _load_renderer()
    outline = (ROOT / "docs/manuscript" / "MANUSCRIPT_STATUS.md").read_text(encoding="utf-8")
    missing = [entry.key for entry in renderer.CORRESPONDENCES if f"`{entry.key}`" not in outline]
    assert missing == []


def test_every_claim_is_named_by_some_section():
    renderer = _load_renderer()
    text = renderer.render_concordance()
    assert "no section names it" not in text
    assert "**no**" not in text
    claims, _, objects = text.partition("\n## Figures\n")
    assert "90_ontology_concordance.md" not in claims
    assert "90_ontology_concordance.md" in objects


def test_check_mode_reports_stale_documents(tmp_path, monkeypatch, capsys):
    renderer = _load_renderer()
    monkeypatch.setattr(renderer, "OVERVIEW_DOC", tmp_path / "missing-overview.svg")
    monkeypatch.setattr(renderer, "REGISTRY_DOC", tmp_path / "missing-registry.md")
    monkeypatch.setattr(renderer, "VALUES_DOC", tmp_path / "missing-values.md")
    monkeypatch.setattr(renderer, "CONCORDANCE_DOC", tmp_path / "missing-concordance.md")
    monkeypatch.setattr(renderer, "ONTOLOGY_DOC", tmp_path / "missing-ontology.md")
    assert renderer.main(["--check"]) == 1
    captured = capsys.readouterr()
    assert "out of date" in captured.err
    assert not (tmp_path / "missing-registry.md").exists()


def test_write_mode_creates_missing_documents(tmp_path, monkeypatch, capsys):
    renderer = _load_renderer()
    target = tmp_path / "nested" / "registry.md"
    monkeypatch.setattr(renderer, "OVERVIEW_DOC", tmp_path / "overview.svg")
    monkeypatch.setattr(renderer, "REGISTRY_DOC", target)
    monkeypatch.setattr(renderer, "VALUES_DOC", tmp_path / "values.md")
    monkeypatch.setattr(renderer, "CONCORDANCE_DOC", tmp_path / "concordance.md")
    supplement = tmp_path / "ontology.md"
    monkeypatch.setattr(renderer, "ONTOLOGY_DOC", supplement)
    assert renderer.main([]) == 0
    assert (tmp_path / "overview.svg").read_text() == renderer.render_overview()
    assert target.is_file()
    assert target.read_text(encoding="utf-8") == renderer.render_registry()
    assert supplement.read_text(encoding="utf-8") == renderer.render_ontology()
    assert "wrote" in capsys.readouterr().out


def test_the_concordance_reports_no_uncited_formal_statement():
    """A stated proposition, definition or equation that no prose cites is a

    loose thread: the concordance renders it as '*never cited*', and this test
    fails when one appears.
    """
    renderer = _load_renderer()
    concordance = renderer.render_concordance()
    assert "never cited" not in concordance
    assert ("| `prop:ivm` | prop | [`02_framework.md`](manuscript/02_framework.md) | "
            "[`01_introduction.md`](manuscript/01_introduction.md)") in concordance


def test_format_probe_value_renders_containers_and_scalars():
    renderer = _load_renderer()
    assert renderer.format_probe_value({"a": 1, "b": (2, 3)}) == "a=1, b=(2, 3)"
    assert renderer.format_probe_value("plain") == "plain"


def test_registry_measurements_hide_only_insignificant_float_differences():
    fmt = _load_renderer().format_registry_measurement
    assert fmt("surprisal_drop_residual_nonzero_old", 2.78e-17) == "abs < 1e-9"
    assert fmt("surprisal_drop_residual_nonzero_old", 0.0) == "abs < 1e-9"
    assert fmt("pseudoinverse_diagonal", 0.19444444444444445) == "0.194444444"
    assert fmt("pseudoinverse_diagonal", 0.1944444444444445) == "0.194444444"
    assert fmt("residual", 2e-8) == "2e-08"
    assert fmt("probability", 2.78e-17) == "2.78e-17"
    name = "routes_max_radius_difference"
    assert fmt(name, 8.29928593e-9) == fmt(name, 8.29928659e-9) == "8.2993e-09"
    assert fmt(name, 8.30028659e-9) == "8.3003e-09"
    assert fmt("routes_min_radius_difference", 9.67538161e-10) == "9.67538161e-10"
    for name in ("opposite_sector_survival_deviation", "conditional_cross_covariance_max"):
        assert fmt(name, 2.9e-15) == fmt(name, 1.3e-15) == "abs < 1e-12"
        assert fmt(name, 1e-12) == "1e-12"
    assert fmt("float_log_differences", (0.0, 1.14e-13, 2e-12)) == (
        "(abs < 1e-12, abs < 1e-12, 2e-12)"
    )


def test_verification_guide_has_one_portable_name():
    docs = ROOT / "docs"
    names = [p.name for p in docs.iterdir() if p.name.casefold() == "verification.md"]
    assert names == ["verification.md"]
    guide = (docs / names[0]).read_text(encoding="utf-8")
    for heading in ("Quick checks", "Local CI", "Replay a reader comparison", "Render the manuscript"):
        assert f"## {heading}\n" in guide


def test_every_relative_link_in_the_guides_resolves():
    broken = []
    guides = [
        "README.md", "AGENTS.md", "docs/README.md", "docs/SCOPE.md",
        "docs/PROVENANCE.md", "docs/verification.md", "docs/manuscript/README.md",
        "docs/manuscript/MANUSCRIPT_STATUS.md",
    ]
    for relative_path in guides:
        guide = ROOT / relative_path
        text = guide.read_text(encoding="utf-8")
        links = re.findall(r"\]\(([^)]+)\)", text)
        assert links, f"{guide.name} should link somewhere"
        for link in links:
            if link.startswith(("http://", "https://", "#", "mailto:")):
                continue
            target = link.split("#", 1)[0]
            if not (guide.parent / target).exists():
                broken.append(f"{relative_path}: {link}")
    assert broken == []


def test_the_guides_name_the_project_commands():
    readme = (ROOT / "README.md").read_text(encoding="utf-8")
    for command in (
        "oph-fep-synergetics verify",
        "oph-fep-synergetics sources",
        "oph-fep-synergetics values",
        "scripts/render_docs.py",
    ):
        assert command in readme


def test_the_guides_agree_on_the_test_count(request):
    """Focused runs check the guides; the publication gate checks collection."""
    readme = (ROOT / "README.md").read_text(encoding="utf-8")
    verification = (ROOT / "docs" / "verification.md").read_text(encoding="utf-8")
    stated_counts = set(re.findall(r"\b([0-9]+) tests\b", verification))
    assert len(stated_counts) == 1, "verification.md must state one test count"
    assert set(re.findall(r"\b([0-9]+) tests\b", readme)) == stated_counts
    if os.environ.get("OPH_FEP_PUBLICATION_GATE") == "1":
        assert stated_counts == {str(request.session.testscollected)}


def test_release_metadata_agrees_with_the_package_and_manuscript():
    """Zenodo, CITATION.cff, pyproject and the manuscript config name one release."""
    zenodo = json.loads((ROOT / ".zenodo.json").read_text(encoding="utf-8"))
    cff = (ROOT / "CITATION.cff").read_text(encoding="utf-8")
    pyproject = (ROOT / "pyproject.toml").read_text(encoding="utf-8")
    config = (ROOT / "docs" / "manuscript" / "config.yaml").read_text(encoding="utf-8")

    version = re.search(r'^version = "([^"]+)"', pyproject, re.M).group(1)
    assert zenodo["version"] == version
    assert re.search(r'^version: "([^"]+)"', cff, re.M).group(1) == version
    assert re.search(r'^  version: "([^"]+)"', config, re.M).group(1) == version

    assert zenodo["license"] == "mit"
    assert re.search(r"^license: (\S+)", cff, re.M).group(1) == "MIT"

    zenodo_orcids = [creator["orcid"] for creator in zenodo["creators"]]
    cff_orcids = re.findall(r'orcid: "https://orcid.org/([0-9X-]+)"', cff)
    config_orcids = re.findall(r'orcid: "([0-9X-]+)"', config)
    assert zenodo_orcids == cff_orcids == config_orcids
    assert len(zenodo_orcids) == 2

    # A probe count in free-text metadata drifts silently; state none.
    for text in (zenodo["description"], cff):
        assert not re.search(r"\b\w+ executable probes", text, re.I), text


def test_manuscript_config_states_the_registry_size():
    from oph_fep_synergetics.analysis.registry import CORRESPONDENCES

    config = (ROOT / "docs" / "manuscript" / "config.yaml").read_text(encoding="utf-8")
    stated = int(re.search(r"^    entry_count: (\d+)$", config, re.M).group(1))
    assert stated == len(CORRESPONDENCES)
