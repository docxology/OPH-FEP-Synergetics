"""The figure generator: coverage, the accessibility registry, and a render pass.

The generator is a thin orchestrator over the package's own functions, so the
figures cannot disagree with the probes. The checks here cover the properties the
suite can assert without a human looking at the images: every builder exists,
the labels and file names agree with the manuscript, and a sample of builders
writes both a PNG and a matching vector PDF.
"""

from __future__ import annotations

import json
import runpy
import sys
from fractions import Fraction

import pytest

pytest.importorskip("matplotlib", reason="the figures extra is not installed")

import scripts.make_figures as make_figures  # noqa: E402
from oph_fep_synergetics.geometry.exact import Surd5  # noqa: E402


def test_help_and_invalid_flags_exit_without_initializing_matplotlib(monkeypatch, capsys):
    # Run the actual script entry point, even without the optional figure dependency.
    monkeypatch.setitem(sys.modules, "matplotlib", None)
    for flag, status in (("--help", 0), ("--unknown", 2)):
        monkeypatch.setattr(sys, "argv", [make_figures.__file__, flag])
        with pytest.raises(SystemExit) as exit_info:
            runpy.run_path(make_figures.__file__, run_name="__main__")
        assert exit_info.value.code == status
        output = capsys.readouterr()
        if status == 0:
            assert "usage:" in output.out
            assert not output.err
        else:
            assert "unrecognized arguments: --unknown" in output.err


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
        make_figures.reciprocal_readers_figure(),
        make_figures.jitterbug_poster_figure(),
        make_figures.cover_figure(),
    ]
    for path in written:
        assert path.parent == tmp_path
        assert path.with_suffix(".pdf").read_bytes().startswith(b"%PDF-")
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
        "fig:reciprocal-readers",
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
    assert all(
        text in cover["alt_text"]
        for text in (
            "strict write",
            "quiet contact",
            "both ends enroll",
            "Q = L + I/12",
            "errors 1/2 and 1/4",
            "47 identifications",
        )
    )
    assert (
        "eigenvalues 0, 5 − √5, 6 and 5 + √5 with multiplicities 1, 3, 5 and 3" in cover["alt_text"]
    )
    assert "Goldberg polyhedron with 12 pentagonal and 30 hexagonal faces" in cover["alt_text"]
    assert "Federations of 20, 80 and 320 cells" in cover["alt_text"]
    assert f"{len(make_figures.CORRESPONDENCES)} executable claims" in cover["alt_text"]
    centroid = next(
        entry for entry in payload["figures"] if entry["label"] == "fig:centroid-memory"
    )
    assert all(value in centroid["alt"] for value in ("1/180", "1/60", "1/72", "1/48"))
    observations = next(
        entry
        for entry in payload["figures"]
        if entry["label"] == "fig:jitterbug-observation-limits"
    )
    assert all(
        value in observations["alt"] for value in ("-841/75240", "841/125400", "4/7", "1/1089")
    )
    poster = next(entry for entry in payload["figures"] if entry["label"] == "fig:ga-jitterbug")
    assert all(
        value in poster["alt"].lower() for value in ("nearest", "octahedral", "gaussian", "repair")
    )
    transfer = next(
        entry for entry in payload["figures"] if entry["label"] == "fig:readout-transfer"
    )
    assert all(value in transfer["alt"] for value in ("25/54", "4/35", "4/9", "11/20"))
    assert all(value in poster["alt"] for value in ("25/54", "4/9", "1/16", "1/8"))
    readers = next(
        entry for entry in payload["figures"] if entry["label"] == "fig:reciprocal-readers"
    )
    assert all(
        value in readers["alt"] for value in ("prior 1/3", "equal prior odds", "1/2 and 1/4")
    )
    standalone = tmp_path / "OPH-FEP-Synergetics_Jitterbug_Poster.pdf"
    assert standalone.read_bytes() == (tmp_path / "fig_ga_jitterbug.pdf").read_bytes()
    assert standalone.stat().st_size > 10_000
    assert standalone.read_bytes().startswith(b"%PDF-")
    height, width, _ = make_figures.plt.imread(triangles).shape
    assert 2 < width / height < 3
    height, width, _ = make_figures.plt.imread(written[-1]).shape
    assert width > height


def test_the_graphical_abstract_panels_share_one_scale_and_name_their_values(tmp_path, monkeypatch):
    """Panels 1 to 4 print at one scale, keep one palette and name the probe values they draw."""
    monkeypatch.setattr(make_figures, "FIGURES", tmp_path)
    monkeypatch.setattr(make_figures, "ALT_TEXT", {})
    written = (
        make_figures.ga_triangle_figure(),
        make_figures.ga_carrier_figure(),
        make_figures.ga_descent_figure(),
        make_figures.ga_synergetics_figure(),
    )
    dpi = make_figures.plt.rcParams["savefig.dpi"]
    if dpi == "figure":
        dpi = make_figures.plt.rcParams["figure.dpi"]
    for path in written:
        height, width, _ = make_figures.plt.imread(path).shape
        # Every panel is saved uncropped at the common canvas width, so at the
        # 7.5-inch text width each prints at 7.5/10.6 and its smallest type,
        # the 10.5 pt note size, at 7.4 pt.
        assert width == round(make_figures.GA_WIDTH * dpi)
        assert height / width < 0.5
    assert min(make_figures.GA_TYPE.values()) * 7.5 / make_figures.GA_WIDTH >= 7.0
    assert set(make_figures.PROGRAMME_COLOURS) == set(make_figures.PROGRAMMES)
    assert len(set(make_figures.PROGRAMME_COLOURS.values())) == len(make_figures.PROGRAMMES)
    assert len(set(make_figures.PROGRAMME_MARKERS.values())) == len(make_figures.PROGRAMMES)
    payload = json.loads(make_figures.write_registry().read_text(encoding="utf-8"))
    entries = {entry["label"]: entry["alt"] for entry in payload["figures"]}
    assert set(entries) == {
        "fig:ga-triangle",
        "fig:ga-carrier",
        "fig:ga-descent",
        "fig:ga-synergetics",
    }
    assert all(
        value in entries["fig:ga-triangle"]
        for value in (
            "33 on OPH–FEP",
            "19 on Synergetics–OPH",
            "5 on FEP–Synergetics",
            "44 three-way claims",
            "fresh-pair-reader-risk, complementarity, exact-on-domain",
            "reciprocal-field-gaussian, complementarity, exact-on-domain",
            "federation-geodesic-dual, identification, exact",
            "shell-vs-free-energy, disagreement, obstructed",
        )
    )
    assert all(
        value in entries["fig:ga-carrier"]
        for value in (
            "(55 + √5)/60",
            "9/10",
            "5184000 spanning trees",
            "7/36",
            "strict contact record",
            "quiet record",
            "(61 − 12√5)/12",
            "73/12",
            "(61 + 12√5)/12",
            "L + I/12",
        )
    )
    assert all(
        value in entries["fig:ga-descent"]
        for value in (
            "4356 kernel entries agree on the 66 binary states",
            "13/15",
            "5/6",
            "1/60",
            "120 lower the load energy",
            "36 and 52 nats",
        )
    )
    assert all(
        value in entries["fig:ga-synergetics"]
        for value in (
            "(15 + 5√5)/2",
            "20 and 80 cells",
            "12, 42 and 162",
            "3 partner ports",
        )
    )


def test_the_federation_figure_draws_the_probe_values(tmp_path, monkeypatch):
    """The federation plate fits the page and names the Gaussian screening census."""
    monkeypatch.setattr(make_figures, "FIGURES", tmp_path)
    monkeypatch.setattr(make_figures, "ALT_TEXT", {})
    path = make_figures.federation_figure()
    assert path.stat().st_size > 10_000
    height, width, _ = make_figures.plt.imread(path).shape
    # At full text width the figure stays inside 44% of the 10-inch text height.
    assert height / width < 0.58
    payload = json.loads(make_figures.write_registry().read_text(encoding="utf-8"))
    entries = {entry["label"]: entry["alt"] for entry in payload["figures"]}
    assert set(entries) == {"fig:federations"}
    federations = entries["fig:federations"]
    assert all(
        value in federations
        for value in (
            "20 and 80 cells",
            "30 and 120 links",
            "12 pentagons with 30 hexagons",
            "9 interior ports",
            "3 gateway ports",
            "These 3 partner ports",
            "5184000 and 3497104100935210106880000000",
        )
    )
    assert make_figures._surd_text(Surd5(0, -1)) == "−√5"
    assert make_figures._surd_text(Surd5(Fraction(11, 12), Fraction(-1, 60))) == "(55 − √5)/60"


def test_the_registry_figure_lists_every_key_once_within_the_page(tmp_path, monkeypatch):
    """The registry table keeps every key, balances three columns and fits 44% of the page."""
    monkeypatch.setattr(make_figures, "FIGURES", tmp_path)
    monkeypatch.setattr(make_figures, "ALT_TEXT", {})
    entries = make_figures.CORRESPONDENCES
    blocks = [
        (
            kind,
            status,
            sorted(entry.key for entry in entries if entry.kind == kind and entry.status == status),
        )
        for kind in make_figures.KINDS
        for status in make_figures.STATUS_ORDER
        if any(entry.kind == kind and entry.status == status for entry in entries)
    ]
    columns = make_figures._registry_columns(blocks)
    assert len(columns) == 3
    listed = [key for column in columns for _, _, keys, _ in column for key in keys]
    assert sorted(listed) == sorted(entry.key for entry in entries)
    for column in columns:  # a continued block follows its own first part
        for kind, status, _, continued in column:
            assert not continued or any(
                piece[:2] == (kind, status) and not piece[3] for other in columns for piece in other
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
    path = make_figures.descent_figure()
    first_png = path.read_bytes()
    first_pdf = path.with_suffix(".pdf").read_bytes()
    make_figures.descent_figure()
    assert path.read_bytes() == first_png
    assert path.with_suffix(".pdf").read_bytes() == first_pdf
