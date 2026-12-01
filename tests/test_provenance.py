"""Source pins: what each cited program is, and whether the checkout moved."""

from __future__ import annotations

import json
import re
import subprocess
from pathlib import Path

import pytest

from oph_fep_synergetics.analysis import (
    DEFAULT_SOURCES,
    SOURCES_ENV,
    PinCheck,
    SourcePin,
    check_pins,
    head_of,
    load_sources,
)


def test_the_committed_pin_file_is_found():
    assert DEFAULT_SOURCES.is_file()
    assert DEFAULT_SOURCES.name == "sources.json"
    assert SOURCES_ENV == "OPH_FEP_SYNERGETICS_SOURCES"


def test_pins_record_the_three_cited_programs():
    pins = load_sources()
    assert [pin.id for pin in pins] == ["oph", "fep_formal", "quadmath"]
    by_id = {pin.id: pin for pin in pins}
    assert by_id["oph"].spdx == "Apache-2.0 AND CC-BY-NC-SA-4.0"
    assert by_id["fep_formal"].spdx == "CC-BY-4.0"
    assert by_id["quadmath"].spdx == "Apache-2.0"
    for pin in pins:
        assert len(pin.commit) == 40
        assert pin.branch
        assert pin.url.startswith("https://github.com/")
        assert pin.reuse_policy
        assert pin.short_commit == pin.commit[:12]


def test_ophs_licence_is_recorded_as_a_split():
    oph = {pin.id: pin for pin in load_sources()}["oph"]
    scopes = {term.scope: term for term in oph.terms}
    assert len(scopes) == 2
    assert any(term.spdx == "Apache-2.0" for term in oph.terms)
    assert any(term.spdx == "CC-BY-NC-SA-4.0" for term in oph.terms)
    assert all(term.evidence for term in oph.terms)
    assert "code/LICENSE" in {term.evidence for term in oph.terms}
    assert "Do not copy" in oph.reuse_policy or "do not reuse" in oph.reuse_policy


def test_every_cited_identifier_names_its_role():
    for pin in load_sources():
        assert pin.cited
        for cited in pin.cited:
            assert cited.kind
            assert cited.path
            assert cited.symbol
            assert cited.role
        # A later reading that leaves a pin in place says where it found every
        # cited identifier, so a kept pin is a reading and not an oversight.
        review = pin.raw.get("upstream_review")
        if review is not None:
            assert review["date"] and review["outcome"] and review["reason"]
            assert re.fullmatch(r"[0-9a-f]{40}", review["commit"])
            assert review["commit"] != pin.commit
            assert all(item.get("at_review") for item in pin.raw["cited_identifiers"])


def test_identifier_lookup_returns_the_named_entry():
    oph = {pin.id: pin for pin in load_sources()}["oph"]
    entry = oph.identifier("native")
    assert entry.path.endswith("native.py")
    assert entry.lines == "45-52"
    assert oph.raw["upstream_review"]["outcome"] == "pin kept"
    with pytest.raises(KeyError):
        oph.identifier("not-a-symbol")


def test_fep_formal_topics_are_pinned_exactly_where_they_are_used():
    """FEP_Formal asks for the exact topic identifiers used, so both directions are checked.

    A topic named in a registry source or an ontology pointer must be a cited
    identifier of the ``fep_formal`` pin, inside the sealed roster, and every
    pinned topic must be named by at least one of them.  Each pinned topic points
    at its semantic review record and states that record's disposition, because a
    conditional proxy does not support a claim the way a formalized row does.
    """
    from oph_fep_synergetics.analysis import CORRESPONDENCES
    from oph_fep_synergetics.manuscript_variables import MANUSCRIPT_VALUES

    pin = {pin.id: pin for pin in load_sources()}["fep_formal"]
    topics = {cited.symbol: cited for cited in pin.cited if re.fullmatch(r"fep-\d{3}", cited.symbol)}
    used = {topic for entry in CORRESPONDENCES for topic in re.findall(r"\bfep-\d{3}\b", entry.source)}
    concordance = Path(__file__).resolve().parents[1] / "data" / "ontology_concordance.json"
    ontology = json.loads(concordance.read_text(encoding="utf-8"))
    for group in ontology["groups"]:
        for entry in group["entries"]:
            used.update(
                pointer["symbol"] for pointer in entry.get("pinned_sources", []) if pointer["id"] == "fep_formal"
            )
    assert used == set(topics)
    assert sorted(topics) == [
        "fep-001", "fep-010", "fep-058", "fep-063", "fep-086",
        "fep-106", "fep-139", "fep-141", "fep-160", "fep-163",
    ]
    roster = next(value.value for value in MANUSCRIPT_VALUES if value.key == "fep_formal.topics")
    assert all(1 <= int(topic[4:]) <= roster for topic in topics)
    for cited in topics.values():
        assert cited.path == "config/theorem_maturity.yaml"
        assert re.fullmatch(r"\d+-\d+", cited.lines)
        assert re.search(r"\b(formalized|conditional_proxy|structural_proxy)\b", cited.role)


def test_opts_out_of_a_missing_pin_file():
    with pytest.raises(FileNotFoundError):
        load_sources(DEFAULT_SOURCES.parent / "missing.json")


def test_an_unsupported_schema_is_rejected(tmp_path):
    path = tmp_path / "sources.json"
    path.write_text(json.dumps({"schema": 99, "sources": []}), encoding="utf-8")
    with pytest.raises(ValueError):
        load_sources(path)


def test_without_a_vault_root_every_pin_is_unavailable():
    checks = check_pins(load_sources())
    assert len(checks) == 3
    assert all(check.status == "unavailable" for check in checks)
    assert all(check.observed is None for check in checks)
    assert not any(check.matched for check in checks)


def test_a_missing_checkout_is_absent(tmp_path):
    checks = check_pins(load_sources(), vault_root=tmp_path)
    assert all(check.status == "absent" for check in checks)


def _point_head_at_a_commit(checkout) -> str:
    """Create a repository with one resolvable commit, without an identity.

    The commit bytes are written straight through ``hash-object``, so nothing
    here reads or writes Git's configured author or committer identity.
    """
    subprocess.run(
        # An empty template directory keeps the fixture independent of the host's
        # Git templates (hook samples), which some sandboxes refuse to copy.
        ["git", "init", "-q", "--template=", "-b", "main", str(checkout)],
        check=True,
        stdin=subprocess.DEVNULL,
    )
    subprocess.run(
        ["git", "-C", str(checkout), "symbolic-ref", "HEAD", "refs/heads/main"],
        check=True,
        stdin=subprocess.DEVNULL,
    )
    tree = subprocess.run(
        ["git", "-C", str(checkout), "hash-object", "-t", "tree", "-w", "--stdin"],
        input="",
        capture_output=True,
        text=True,
        check=True,
    ).stdout.strip()
    payload = (
        f"tree {tree}\n"
        "author Fixture Test <fixture@example.invalid> 1000000000 +0000\n"
        "committer Fixture Test <fixture@example.invalid> 1000000000 +0000\n"
        "\n"
        "test fixture\n"
    )
    commit = subprocess.run(
        ["git", "-C", str(checkout), "hash-object", "-t", "commit", "-w", "--stdin"],
        input=payload,
        capture_output=True,
        text=True,
        check=True,
    ).stdout.strip()
    subprocess.run(
        ["git", "-C", str(checkout), "update-ref", "refs/heads/main", commit],
        check=True,
        stdin=subprocess.DEVNULL,
    )
    return commit


def test_a_matching_and_a_moved_checkout_are_distinguished(tmp_path):
    checkout = tmp_path / "quadmath"
    checkout.mkdir(parents=True)
    observed = _point_head_at_a_commit(checkout)
    assert head_of(checkout) == observed

    pin = SourcePin(
        id="quadmath",
        name="QuadMath",
        url="https://github.com/docxology/quadmath",
        checkout="quadmath",
        commit=observed,
        branch="main",
        spdx="Apache-2.0",
        reuse_policy="reuse with notice",
    )
    matched = check_pins((pin,), vault_root=tmp_path)[0]
    assert matched.status == "match"
    assert matched.matched is True

    moved_pin = SourcePin(
        id="quadmath",
        name="QuadMath",
        url="https://github.com/docxology/quadmath",
        checkout="quadmath",
        commit="0" * 40,
        branch="main",
        spdx="Apache-2.0",
        reuse_policy="reuse with notice",
    )
    moved = check_pins((moved_pin,), vault_root=tmp_path)[0]
    assert moved.status == "moved"
    assert moved.observed == observed
    assert moved.matched is False


def test_a_checkout_with_an_unreadable_head_is_unavailable(tmp_path):
    source = load_sources()[0]
    _point_head_at_a_commit(tmp_path)
    checkout = tmp_path / source.checkout
    (checkout / ".git").mkdir(parents=True)

    check = check_pins((source,), vault_root=tmp_path)[0]
    assert check.status == "unavailable"
    assert check.observed is None

    _point_head_at_a_commit(checkout)
    (checkout / ".git" / "HEAD").write_text("f" * 40 + "\n", encoding="utf-8")
    check = check_pins((source,), vault_root=tmp_path)[0]
    assert check.status == "unavailable"
    assert check.observed is None


def test_head_of_uses_the_checkout_instead_of_an_inherited_git_dir(tmp_path, monkeypatch):
    checkout = tmp_path / "checkout"
    checkout.mkdir()
    observed = _point_head_at_a_commit(checkout)
    monkeypatch.setenv("GIT_DIR", str(tmp_path / "unrelated-store"))

    assert head_of(checkout) == observed


def test_head_of_a_directory_that_is_not_a_repository_is_none(tmp_path):
    assert head_of(tmp_path) is None
    assert head_of(tmp_path / "does-not-exist") is None


def test_pin_check_matched_is_a_property_of_status():
    assert PinCheck("x", "path", "a", "a", "match").matched is True
    assert PinCheck("x", "path", "a", "b", "moved").matched is False
