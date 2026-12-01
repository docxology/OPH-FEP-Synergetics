"""The figure generator: coverage, the accessibility registry, and a render pass.

The generator is a thin orchestrator over the package's own functions, so the
figures cannot disagree with the probes. The checks here cover the properties the
suite can assert without a human looking at the images: every builder exists,
the labels and file names agree with the manuscript, and a sample of builders
really writes non-trivial PNG files.
"""

from __future__ import annotations

import json
from fractions import Fraction
from pathlib import Path

import pytest

pytest.importorskip("matplotlib", reason="the figures extra is not installed")

import scripts.make_figures as make_figures  # noqa: E402
from oph_fep_synergetics.geometry.exact import Surd5  # noqa: E402

EXPECTED_BUILDERS = (
    "carrier_figure",
    "registry_figure",
    "descent_figure",
    "dstability_figure",
    "mediator_figure",
    "blanket_figure",
    "orbit_figure",
    "ivm_figure",
    "subdivision_figure",
    "cover_figure",
    "ga_triangle_figure",
    "ga_carrier_figure",
    "ga_descent_figure",
    "ga_synergetics_figure",
    "jitterbug_poster_figure",
    "readout_transfer_figure",
    "pair_triangles_figure",
    "scope_matrix_figure",
    "network_figure",
    "shell_gauge_figure",
    "extended_claims_figure",
    "laplacian_roles_figure",
    "federation_figure",
)


def test_the_generator_has_every_builder_and_orchestrates_them():
    source = (Path(make_figures.__file__)).read_text(encoding="utf-8")
    for name in EXPECTED_BUILDERS:
        assert f"def {name}(" in source
    main_body = source.split("def main() -> int:")[1]
    for name in EXPECTED_BUILDERS:
        assert name in main_body


def test_a_sample_of_builders_writes_figures_and_the_registry(tmp_path, monkeypatch):
    monkeypatch.setattr(make_figures, "FIGURES", tmp_path)
    monkeypatch.setattr(make_figures, "ALT_TEXT", {})

    triangles = make_figures.pair_triangles_figure()
    written = [
        triangles,
        make_figures.registry_figure(),
        make_figures.descent_figure(),
        make_figures.ivm_figure(),
        make_figures.extended_claims_figure(),
        make_figures.three_way_figure(),
        make_figures.centroid_memory_figure(),
        make_figures.repair_transfer_figure(),
        make_figures.geometry_transfer_figure(),
        make_figures.jitterbug_figure(),
        make_figures.jitterbug_observation_figure(),
        make_figures.readout_transfer_figure(),
        make_figures.jitterbug_poster_figure(),
        make_figures.cover_figure(),
    ]
    for path in written:
        assert path.parent == tmp_path
        assert path.stat().st_size > 10_000

    payload = json.loads(make_figures.write_registry().read_text(encoding="utf-8"))
    assert payload["schema_version"]
    assert payload["generator"] == "scripts/make_figures.py"
    assert {entry["label"] for entry in payload["figures"]} == {
        "fig:registry",
        "fig:pair-triangles",
        "fig:descent",
        "fig:ivm",
        "fig:extensions",
        "fig:three-way",
        "fig:centroid-memory",
        "fig:repair-transfer",
        "fig:geometry-transfer",
        "fig:jitterbug",
        "fig:jitterbug-observation-limits",
        "fig:readout-transfer",
        "fig:ga-jitterbug",
        "fig:cover",
    }
    for entry in payload["figures"]:
        assert entry["filename"].endswith(".png")
        assert entry["alt_text"] == entry["alt"]
        assert len(entry["alt"]) > 60
        assert entry["alt"].endswith(".")
    cover = next(entry for entry in payload["figures"] if entry["label"] == "fig:cover")
    carrier = make_figures.icosahedral_carrier()
    assert f"{carrier.port_count} numbered ports" in cover["alt_text"]
    assert f"{carrier.seam_count} seams" in cover["alt_text"]
    assert "dashed lines" in cover["alt_text"]
    assert "cuboctahedral FCC shell" in cover["alt_text"]
    assert "full Gaussian contrast variance by graph distance" in cover["alt_text"]
    assert "lowest-mode variance" in cover["alt_text"]
    assert f"{len(make_figures.CORRESPONDENCES)} claims" in cover["alt_text"]
    centroid = next(entry for entry in payload["figures"] if entry["label"] == "fig:centroid-memory")
    assert all(value in centroid["alt"] for value in ("1/180", "1/60", "1/72", "1/48"))
    observations = next(entry for entry in payload["figures"] if entry["label"] == "fig:jitterbug-observation-limits")
    assert all(value in observations["alt"] for value in ("-841/75240", "841/125400", "4/7", "1/1089"))
    poster = next(entry for entry in payload["figures"] if entry["label"] == "fig:ga-jitterbug")
    assert all(value in poster["alt"].lower() for value in ("nearest", "octahedral", "gaussian", "repair"))
    transfer = next(entry for entry in payload["figures"] if entry["label"] == "fig:readout-transfer")
    assert all(value in transfer["alt"] for value in ("25/54", "4/35", "4/9", "11/20"))
    assert all(value in poster["alt"] for value in ("25/54", "4/9", "1/16", "1/8"))
    standalone = tmp_path / "OPH-FEP-Synergetics_Jitterbug_Poster.pdf"
    assert standalone.stat().st_size > 10_000
    assert standalone.read_bytes().startswith(b"%PDF-")
    height, width, _ = make_figures.plt.imread(triangles).shape
    assert 2 < width / height < 3
    height, width, _ = make_figures.plt.imread(written[-1]).shape
    assert width > height


def test_the_candidate_law_figures_draw_the_probe_values(tmp_path, monkeypatch):
    """The two candidate-law figures fit the page and name the values they plot."""
    monkeypatch.setattr(make_figures, "FIGURES", tmp_path)
    monkeypatch.setattr(make_figures, "ALT_TEXT", {})
    written = (make_figures.federation_figure(), make_figures.laplacian_roles_figure())
    for path in written:
        assert path.stat().st_size > 10_000
        height, width, _ = make_figures.plt.imread(path).shape
        # At full text width a figure stays inside 44% of the 10-inch text height.
        assert height / width < 0.58
    payload = json.loads(make_figures.write_registry().read_text(encoding="utf-8"))
    entries = {entry["label"]: entry["alt"] for entry in payload["figures"]}
    assert set(entries) == {"fig:federations", "fig:laplacian-roles"}
    federations = entries["fig:federations"]
    assert all(value in federations for value in (
        "20 and 80 cells", "30 and 120 links", "12 pentagons with 30 hexagons",
        "9 interior ports", "3 gateway ports", "These 3 partner ports",
        "5184000 and 3497104100935210106880000000",
    ))
    roles = entries["fig:laplacian-roles"]
    assert all(value in roles for value in (
        "(5 − √5)/2 (3)", "(55 + √5)/60 (3)", "9/10 (5)", "5 + √5 (3)",
        "0.459486341793", "0.007388114538", "6 (18)", "30 cage rings", "4.898979", "4.89898",
    ))
    assert make_figures._surd_text(Surd5(0, -1)) == "−√5"
    assert make_figures._surd_text(Surd5(Fraction(11, 12), Fraction(-1, 60))) == "(55 − √5)/60"


def test_the_registry_figure_lists_every_key_once_within_the_page(tmp_path, monkeypatch):
    """The registry table keeps every key, balances three columns and fits 44% of the page."""
    monkeypatch.setattr(make_figures, "FIGURES", tmp_path)
    monkeypatch.setattr(make_figures, "ALT_TEXT", {})
    entries = make_figures.CORRESPONDENCES
    blocks = [
        (kind, status, sorted(entry.key for entry in entries
                              if entry.kind == kind and entry.status == status))
        for kind in make_figures.KINDS for status in make_figures.STATUS_ORDER
        if any(entry.kind == kind and entry.status == status for entry in entries)
    ]
    columns = make_figures._registry_columns(blocks)
    assert len(columns) == 3
    listed = [key for column in columns for _, _, keys, _ in column for key in keys]
    assert sorted(listed) == sorted(entry.key for entry in entries)
    for column in columns:  # a continued block follows its own first part
        for kind, status, _, continued in column:
            assert not continued or any(
                piece[:2] == (kind, status) and not piece[3]
                for other in columns for piece in other
            )
    height, width, _ = make_figures.plt.imread(make_figures.registry_figure()).shape
    # At the full 7.5-inch text width the table stays inside 4.4 of the 10 inches.
    assert height / width < 4.4 / 7.5
    alt = json.loads(make_figures.write_registry().read_text(encoding="utf-8"))["figures"][0]["alt"]
    assert f"The {len(entries)} correspondences" in alt
    assert make_figures._count_text(4680) == "4680"
    assert make_figures._count_text(5184000) == "5 184 000"


def test_the_same_builder_is_byte_deterministic(tmp_path, monkeypatch):
    """A rebuilt figure is byte-identical, so the delivered copy stays identical."""
    monkeypatch.setattr(make_figures, "FIGURES", tmp_path)
    monkeypatch.setattr(make_figures, "ALT_TEXT", {})
    first = make_figures.descent_figure().read_bytes()
    second = make_figures.descent_figure().read_bytes()
    assert second == first
