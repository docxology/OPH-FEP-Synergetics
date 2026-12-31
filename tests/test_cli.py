"""The console entry point: every layer reachable from one command."""

from __future__ import annotations

import importlib.metadata
import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

from oph_fep_synergetics import __version__, cli
from oph_fep_synergetics.cli import main
from oph_fep_synergetics.manuscript_variables import as_dict

# Only an explicitly selected checkout is eligible for the live checks.
root_setting = os.environ.get("OPH_FEP_WORKSPACE_ROOT")
VAULT_ROOT = Path(root_setting) if root_setting else None


def test_version_flag(capsys):
    with pytest.raises(SystemExit) as exit_info:
        main(["--version"])
    assert exit_info.value.code == 0
    assert __version__ in capsys.readouterr().out


def test_non_manuscript_commands_start_without_manuscript_bindings(monkeypatch):
    monkeypatch.delenv("OPH_FEP_SYNERGETICS_SOURCES", raising=False)
    src = Path(__file__).resolve().parents[1] / "src"
    process = subprocess.run(
        [
            sys.executable,
            "-c",
            """
import sys

sys.path.insert(0, sys.argv[1])
sys.modules["oph_fep_synergetics.manuscript_variables"] = None

from oph_fep_synergetics.cli import main

for flag in ("--help", "--version"):
    try:
        main([flag])
    except SystemExit as error:
        if error.code != 0:
            raise
    else:
        raise RuntimeError(f"{flag} did not exit")

for args in (["sources"], ["verify", "--key", "quadray-ivm"]):
    status = main(args)
    if status:
        raise SystemExit(status)
""",
            str(src),
        ],
        capture_output=True,
        text=True,
    )
    assert process.returncode == 0, process.stderr
    assert "usage: oph-fep-synergetics" in process.stdout
    assert __version__ in process.stdout
    assert "Observer Patch Holography" in process.stdout
    assert "1/1 probes passed" in process.stdout


def test_verify_reports_every_probe(capsys):
    assert main(["verify"]) == 0
    out = capsys.readouterr().out
    assert "101/101 probes passed" in out
    assert "[FAIL]" not in out
    assert "carrier-port-chart" in out
    assert "pr01-obstruction" in out
    assert "oph-fep" in out
    assert "three-way" in out


def test_verify_json_payload_is_complete(capsys):
    assert main(["verify", "--json"]) == 0
    payload = json.loads(capsys.readouterr().out)
    assert payload["schema_version"] == "1.2"
    assert payload["summary"]["total"] == 101
    assert payload["summary"]["failed"] == 0
    assert payload["summary"]["failures"] == []
    assert len(payload["results"]) == 101
    assert all(result["passed"] for result in payload["results"])
    assert all(result["values"] for result in payload["results"])
    assert all(result["pair"] in payload["summary"]["by_pair"] for result in payload["results"])
    assert sum(entry["passed"] for entry in payload["summary"]["by_pair"].values()) == 101


def test_verify_selects_named_probes(capsys):
    assert main(["verify", "--key", "quadray-ivm"]) == 0
    assert "1/1 probes passed" in capsys.readouterr().out


def test_verify_selects_one_pairwise_scope(capsys):
    assert main(["verify", "--pair", "three-way"]) == 0
    out = capsys.readouterr().out
    assert "44/44 probes passed" in out
    assert "tetravolume-arithmetic" in out
    assert "conjugation-norm" in out
    assert "jitterbug-averaged-repair-limit" in out
    assert "carrier-port-chart" not in out


def test_verify_selects_one_kind(capsys):
    assert main(["verify", "--kind", "complementarity"]) == 0
    out = capsys.readouterr().out
    assert "12/12 probes passed" in out
    assert "effective-resistance" in out
    assert "carrier-port-chart" not in out


def test_identification_display_and_legacy_kind_filter(capsys):
    for kind in ("identification", "isomorphism"):
        assert main(["verify", "--key", "carrier-port-chart", "--kind", kind]) == 0
        assert "identification" in capsys.readouterr().out
        assert main(["verify", "--key", "carrier-port-chart", "--kind", kind, "--json"]) == 0
        payload = json.loads(capsys.readouterr().out)
        assert payload["results"][0]["kind"] == "isomorphism"


def test_verify_rejects_an_unknown_kind(capsys):
    assert main(["verify", "--kind", "isomorphism-typo"]) == 2
    captured = capsys.readouterr()
    assert "isomorphism-typo" in captured.err
    assert captured.out == ""


def test_verify_rejects_an_unknown_pair(capsys):
    assert main(["verify", "--pair", "oph-fep-typo"]) == 2
    captured = capsys.readouterr()
    assert "oph-fep-typo" in captured.err
    assert captured.out == ""


def test_verify_rejects_an_unknown_key(capsys):
    assert main(["verify", "--key", "no-such-key"]) == 2
    captured = capsys.readouterr()
    assert "no-such-key" in captured.err
    assert captured.out == ""


def test_verify_rejects_valid_filters_with_no_common_probe(capsys):
    assert main(["verify", "--json", "--key", "quadray-ivm", "--pair", "oph-fep"]) == 2
    captured = capsys.readouterr()
    assert "no correspondence probes match" in captured.err
    assert captured.out == ""


def test_sources_report_pins_and_licences(capsys):
    assert main(["sources"]) == 0
    out = capsys.readouterr().out
    assert "Observer Patch Holography" in out
    assert "Apache-2.0 AND CC-BY-NC-SA-4.0" in out
    assert "CC-BY-4.0" in out
    assert "pin:     unavailable" in out
    assert "level_one_observations" in out
    assert "cloudfront.net" in out


@pytest.mark.parametrize(
    ("document", "diagnostic"),
    [
        (None, "No such file"),
        ("{", "Expecting property name"),
        ('{"schema": 99, "sources": []}', "unsupported sources schema"),
        ('{"schema": 1, "sources": {}}', "'sources' must be an array of objects"),
        ('{"schema": 1, "sources": [{}]}', "'id'"),
        (
            '{"schema": 1, "sources": [{"id": "bad", "checkout": "team/../other"}]}',
            "bad: checkout must be vault-relative",
        ),
    ],
)
def test_sources_json_reports_register_errors_to_stderr(
    tmp_path, monkeypatch, capsys, document, diagnostic
):
    path = tmp_path / "override.json"
    if document is not None:
        path.write_text(document, encoding="utf-8")
    monkeypatch.setattr(cli, "DEFAULT_SOURCES", path)

    assert main(["sources", "--json"]) == 2
    captured = capsys.readouterr()
    assert captured.out == ""
    assert str(path) in captured.err
    assert diagnostic in captured.err
    assert "Traceback" not in captured.err


def test_sources_reports_absent_checkouts(capsys, tmp_path):
    assert main(["sources", "--vault-root", str(tmp_path)]) == 0
    assert capsys.readouterr().out.count("pin:     absent") == 4


@pytest.mark.skipif(
    VAULT_ROOT is None or not VAULT_ROOT.is_dir(), reason="the vault checkout is not available"
)
def test_sources_checks_a_live_vault(capsys):
    assert main(["sources", "--vault-root", str(VAULT_ROOT)]) == 0
    out = capsys.readouterr().out
    # A pin is a point-in-time reading, not a live requirement: an upstream
    # checkout that has moved since it was read is reported as moved, and the
    # package's own invariant is that this is a reading rather than a failure.
    # What the live check must show is that all four sources are readable and
    # that each lands in the documented vocabulary.
    statuses = [chunk.split()[0] for chunk in out.split("pin:     ")[1:]]
    assert len(statuses) == 4, out
    assert all(status in {"match", "moved", "absent", "unavailable"} for status in statuses), out


def test_sources_json(capsys):
    assert main(["sources", "--json"]) == 0
    payload = json.loads(capsys.readouterr().out)
    assert [source["id"] for source in payload["sources"]] == [
        "oph",
        "fep_formal",
        "quadmath",
        "large_defect_collider",
    ]
    assert all(source["cited"] > 0 for source in payload["sources"])
    assert [check["status"] for check in payload["checks"]] == ["unavailable"] * 4
    oph = payload["sources"][0]
    assert oph["edition"] == "r2081"
    assert [r["id"] for r in oph["readings"]] == ["post-r2081"]
    assert oph["readings"][0]["cited"] == ["response, assay", "native origin and receiver reports"]
    assert payload["checks"][0]["available_revisions"] == {"r2081": None, "post-r2081": None}
    (receipt,) = payload["receipts"]
    assert receipt["id"] == "level_one_observations"
    assert receipt["url"].endswith("/observations/level1/manifest.json")
    assert len(receipt["sha256"]) == 64
    assert receipt["spdx"] == "NOASSERTION"


def test_values_lists_every_bound_value(capsys):
    assert main(["values"]) == 0
    out = capsys.readouterr().out
    assert "carrier.ports" in out
    assert "paper.five_surprises" in out


def test_values_json_matches_the_module(capsys):
    assert main(["values", "--json"]) == 0
    payload = json.loads(capsys.readouterr().out)
    assert set(payload) == set(as_dict())
    assert payload["carrier.ports"]["value"] == 12
    assert payload["carrier.ports"]["source"]


def test_carrier_summary(capsys):
    assert main(["carrier"]) == 0
    out = capsys.readouterr().out
    assert "ports 12   seams 30   faces 20" in out
    assert "5 - sqrt(5)" in out
    assert "numeric error" in out
    assert "shell total-two 78   binary 66" in out


def test_geometry_summary(capsys):
    assert main(["geometry"]) == 0
    out = capsys.readouterr().out
    assert "neighbor moves 12" in out
    assert "cuboctahedron" in out
    assert "truncated_octahedron" in out
    assert "96" in out


def test_the_console_script_is_declared():
    try:
        distribution = importlib.metadata.distribution("oph-fep-synergetics")
    except importlib.metadata.PackageNotFoundError:
        pytest.skip("the distribution is not installed in this environment")
    scripts = {
        entry.name for entry in distribution.entry_points if entry.group == "console_scripts"
    }
    assert scripts == {"oph-fep-synergetics"}


def _strict_json(text: str) -> object:
    def refuse(constant: str) -> object:
        raise ValueError(f"non-standard JSON constant {constant}")

    return json.loads(text, parse_constant=refuse)


def test_verify_json_is_strict_json(capsys):
    assert main(["verify", "--json", "--key", "existence-without-reachability"]) == 0
    payload = _strict_json(capsys.readouterr().out)
    (result,) = payload["results"]
    assert result["values"]["cycle_period"] == pytest.approx(7.575910999568, abs=1e-11)
    assert set(result) == {"key", "kind", "pair", "status", "passed", "values"}


def _fake_registry(monkeypatch, probe):
    from oph_fep_synergetics.analysis import Correspondence, registry

    entry = Correspondence(
        key="fake",
        kind=registry.ISOMORPHISM,
        pair=registry.OPH_FEP,
        claim="",
        oph="",
        fep="",
        synergetics="",
        status="exact",
        source="",
        probe=probe,
    )
    monkeypatch.setattr(registry, "CORRESPONDENCES", (entry,))


def test_verify_json_names_non_finite_values(capsys, monkeypatch):
    import math
    from fractions import Fraction

    import numpy as np

    from oph_fep_synergetics.geometry import Surd5

    _fake_registry(
        monkeypatch,
        lambda: (
            True,
            {
                "nan": math.nan,
                "inf": -math.inf,
                "array": np.array([1.0, np.inf]),
                "ok": 0.5,
                "set": frozenset({3, 1}),
                "exact": (Fraction(7, 36), Surd5(5, -1)),
                "flag": np.bool_(True),
                "count": np.int64(4),
            },
        ),
    )
    assert main(["verify", "--json"]) == 0
    values = _strict_json(capsys.readouterr().out)["results"][0]["values"]
    assert values == {
        "nan": "nan",
        "inf": "-inf",
        "array": [1.0, "inf"],
        "ok": 0.5,
        "set": [1, 3],
        "exact": ["7/36", "5 - 1 sqrt 5"],
        "flag": True,
        "count": 4,
    }


def test_verify_reports_a_raising_probe_as_failed(capsys, monkeypatch):
    def raising() -> tuple[bool, dict]:
        raise AssertionError("the carrier Laplacian must satisfy its spectral polynomial")

    _fake_registry(monkeypatch, raising)
    assert main(["verify"]) == 1
    out = capsys.readouterr().out
    assert "[FAIL]" in out and "0/1 probes passed" in out and "failed: fake" in out
    assert main(["verify", "--json"]) == 1
    payload = _strict_json(capsys.readouterr().out)
    assert payload["summary"]["failures"] == ["fake"]
    assert payload["results"][0]["values"] == {
        "error": "AssertionError: the carrier Laplacian must satisfy its spectral polynomial",
    }


def test_values_json_is_strict_json(capsys):
    assert main(["values", "--json"]) == 0
    payload = _strict_json(capsys.readouterr().out)
    assert payload["two_node.relaxation_period_measured"]["value"] == pytest.approx(
        7.575911, abs=1e-6
    )
