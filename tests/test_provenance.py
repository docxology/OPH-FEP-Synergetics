"""Source pins: what each cited program is, and whether the checkout moved."""

from __future__ import annotations

import json
import re
import runpy
import subprocess
import tarfile
from dataclasses import replace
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
    provenance,
)


def test_the_committed_pin_file_is_found():
    assert DEFAULT_SOURCES.is_file()
    assert DEFAULT_SOURCES.name == "sources.json"
    assert SOURCES_ENV == "OPH_FEP_SYNERGETICS_SOURCES"


def test_pins_record_the_cited_programs():
    pins = load_sources()
    assert [pin.id for pin in pins] == ["oph", "fep_formal", "quadmath", "large_defect_collider"]
    by_id = {pin.id: pin for pin in pins}
    assert by_id["oph"].spdx == "Apache-2.0 AND CC-BY-NC-SA-4.0"
    assert by_id["fep_formal"].spdx == "CC-BY-4.0"
    assert by_id["quadmath"].spdx == "Apache-2.0"
    assert by_id["large_defect_collider"].spdx == "NOASSERTION"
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
            assert cited.lines and re.fullmatch(r"\d+(-\d+)?(, \d+(-\d+)?)*", cited.lines)
        symbols = [cited.symbol for cited in pin.cited]
        assert len(symbols) == len(set(symbols)), f"{pin.id} cites a symbol twice"


def test_identifier_lookup_returns_the_named_entry():
    oph = {pin.id: pin for pin in load_sources()}["oph"]
    entry = oph.identifier("native_event")
    assert entry.path == "model/candidate_laws/contrast_memory_spherical_v1/law.py"
    assert entry.lines == "29-33"
    assert oph.identifier("CELL_SEAMS").path == "model/executable_model/carrier.py"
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
    topics = {
        cited.symbol: cited for cited in pin.cited if re.fullmatch(r"fep-\d{3}", cited.symbol)
    }
    used = {
        topic for entry in CORRESPONDENCES for topic in re.findall(r"\bfep-\d{3}\b", entry.source)
    }
    concordance = Path(__file__).resolve().parents[1] / "data" / "ontology_concordance.json"
    ontology = json.loads(concordance.read_text(encoding="utf-8"))
    for group in ontology["groups"]:
        for entry in group["entries"]:
            used.update(
                pointer["symbol"]
                for pointer in entry.get("pinned_sources", [])
                if pointer["id"] == "fep_formal"
            )
    assert used == set(topics)
    assert sorted(topics) == [
        "fep-001",
        "fep-010",
        "fep-058",
        "fep-063",
        "fep-086",
        "fep-106",
        "fep-139",
        "fep-141",
        "fep-160",
        "fep-163",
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


@pytest.mark.parametrize("checkout", ["/outside", "../outside", "team/../outside", r"C:\outside"])
def test_rejects_unsafe_checkouts_before_observing_any_git(tmp_path, monkeypatch, checkout):
    pin = load_sources()[0]
    path = tmp_path / "sources.json"
    path.write_text(
        json.dumps({"schema": 1, "sources": [pin.raw | {"checkout": checkout}]}),
        encoding="utf-8",
    )
    diagnostic = rf"{re.escape(pin.id)}: checkout must be vault-relative"
    with pytest.raises(ValueError, match=diagnostic):
        load_sources(path)

    def unexpected_observation(checkout):
        pytest.fail(f"must reject the register before observing {checkout}")

    monkeypatch.setattr(provenance, "_read_checkout_head", unexpected_observation)
    with pytest.raises(ValueError, match=diagnostic):
        check_pins((pin, replace(pin, checkout=checkout)), vault_root=tmp_path)


def test_missing_packaged_register_does_not_fall_back_to_an_ancestor(tmp_path, monkeypatch):
    package = tmp_path / "site-packages" / "oph_fep_synergetics"
    monkeypatch.setattr(provenance, "__file__", str(package / "analysis" / "provenance.py"))
    monkeypatch.delenv(SOURCES_ENV, raising=False)
    external = tmp_path / "data" / "sources.json"
    external.parent.mkdir()
    external.write_bytes(DEFAULT_SOURCES.read_bytes())

    with pytest.raises(FileNotFoundError) as error:
        load_sources(provenance._default_sources())
    assert Path(error.value.filename) == package / "data" / "sources.json"


@pytest.mark.parametrize(
    ("installed_register", "diagnostic"),
    [
        ("packaged", None),
        ("external", "Expected the installed source register"),
        ("different", "differs from the committed archive"),
    ],
)
def test_local_ci_requires_the_archived_packaged_register(
    tmp_path, monkeypatch, installed_register, diagnostic
):
    scripts = Path(__file__).resolve().parents[1] / "scripts"
    monkeypatch.syspath_prepend(str(scripts))
    gate = runpy.run_path(str(scripts / "check_local_ci.py"))
    work = tmp_path / "gate"
    purelib = work / "venv" / "site-packages"
    bundled = purelib / "oph_fep_synergetics" / "data" / "sources.json"
    bundled.parent.mkdir(parents=True)
    archived = tmp_path / "external.json"
    archived.write_bytes(DEFAULT_SOURCES.read_bytes())
    bundled.write_bytes(
        b'{"schema": 1, "sources": []}'
        if installed_register == "different"
        else archived.read_bytes()
    )
    monkeypatch.setenv(SOURCES_ENV, str(archived))
    pdf = tmp_path / "placeholder.pdf"
    pdf.touch()
    archive = tmp_path / "source.tar"
    with tarfile.open(archive, "w") as snapshot:
        snapshot.add(archived, arcname="data/sources.json")
        snapshot.add(pdf, arcname=str(gate["PDF"]))

    def inspect_install(command, *, cwd, env, text):
        selected = archived if installed_register == "external" else bundled
        return json.dumps(["3.14.0", str(purelib), env.get(SOURCES_ENV, str(selected))])

    source_commands = []

    def run(command, *, cwd, env, **kwargs):
        if command[1:] == ("sources", "--json"):
            source_commands.append(env.get(SOURCES_ENV))

    monkeypatch.setattr(subprocess, "check_output", inspect_install)
    monkeypatch.setattr(subprocess, "run", run)
    if diagnostic is None:
        assert gate["check_version"]("3.14", archive, work) == "3.14.0"
        assert source_commands == [None]
    else:
        with pytest.raises(RuntimeError, match=diagnostic):
            gate["check_version"]("3.14", archive, work)
        assert not source_commands


def test_without_a_vault_root_every_pin_is_unavailable():
    checks = check_pins(load_sources())
    assert len(checks) == 4
    assert all(check.status == "unavailable" for check in checks)
    assert all(check.observed is None for check in checks)
    assert not any(check.matched for check in checks)


def test_a_missing_checkout_is_absent(tmp_path):
    checks = check_pins(load_sources(), vault_root=tmp_path)
    assert all(check.status == "absent" for check in checks)


def test_a_symlink_escaping_the_vault_is_unavailable_without_git(tmp_path, monkeypatch):
    external = tmp_path / "external"
    external.mkdir()
    observed = _point_head_at_a_commit(external)
    vault = tmp_path / "vault"
    vault.mkdir()
    (vault / "linked").symlink_to(external, target_is_directory=True)

    def unexpected_observation(checkout):
        pytest.fail(f"must not observe a checkout escaping the vault: {checkout}")

    monkeypatch.setattr(provenance, "_read_checkout_head", unexpected_observation)
    pin = SourcePin(
        id="linked",
        name="Linked source",
        url="https://github.com/example/linked",
        checkout="linked",
        commit=observed,
        branch="main",
        spdx="Apache-2.0",
        reuse_policy="reuse with notice",
    )
    check = check_pins((pin,), vault_root=vault)[0]
    assert check.status == "unavailable"
    assert check.observed is None
    assert check.available_revisions == {"primary": None}


def test_a_symlinked_component_inside_a_checkout_path_is_unavailable(tmp_path, monkeypatch):
    external = tmp_path / "external"
    external.mkdir()
    observed = _point_head_at_a_commit(external)
    vault = tmp_path / "vault"
    (vault / "team").mkdir(parents=True)
    (vault / "team" / "linked").symlink_to(external, target_is_directory=True)

    def unexpected_observation(checkout):
        pytest.fail(f"must not observe a checkout escaping the vault: {checkout}")

    monkeypatch.setattr(provenance, "_read_checkout_head", unexpected_observation)
    pin = SourcePin(
        id="linked",
        name="Linked source",
        url="https://github.com/example/linked",
        checkout="team/linked",
        commit=observed,
        branch="main",
        spdx="Apache-2.0",
        reuse_policy="reuse with notice",
    )
    check = check_pins((pin,), vault_root=vault)[0]
    assert check.status == "unavailable"
    assert check.observed is None


def test_the_level_one_receipt_is_registered_and_feeds_the_archive_values():
    from oph_fep_synergetics.analysis import load_receipts
    from oph_fep_synergetics.manuscript_variables.archived_observations import ARCHIVED_OBSERVATIONS

    receipts = load_receipts()
    (receipt,) = receipts
    assert receipt.id == "level_one_observations"
    assert receipt.url.startswith("https://")
    assert re.fullmatch(r"[a-f0-9]{64}", receipt.sha256)
    assert receipt.role
    assert receipt.spdx == "NOASSERTION"
    assert receipt.reuse_policy
    source = ARCHIVED_OBSERVATIONS["archive.contact_level"][1]
    assert receipt.url in source
    assert receipt.sha256 in source


def test_a_receipt_requires_a_full_sha256(tmp_path):
    from oph_fep_synergetics.analysis import load_receipts

    raw = json.loads(DEFAULT_SOURCES.read_text(encoding="utf-8"))
    raw["receipts"][0]["sha256"] = "not-a-digest"
    path = tmp_path / "bad-receipt.json"
    path.write_text(json.dumps(raw), encoding="utf-8")
    with pytest.raises(ValueError, match="SHA-256"):
        load_receipts(path)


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


def test_supplementary_revision_resolves_independently_of_live_head(tmp_path):
    target = tmp_path / "source"
    head = _point_head_at_a_commit(target)
    pin = replace(
        load_sources()[0],
        checkout="source",
        commit="0" * 40,
        readings=(provenance.SourceReading("supplement", head, "test"),),
    )
    check = check_pins((pin,), vault_root=tmp_path)[0]
    assert check.status == "moved"
    assert check.available_revisions == {"r2081": False, "supplement": True}


def test_schema_one_register_without_supplementary_fields(tmp_path):
    source = load_sources()[1].raw
    path = tmp_path / "legacy.json"
    path.write_text(json.dumps({"schema": 1, "sources": [source]}))
    (loaded,) = load_sources(path)
    assert loaded.edition == "primary"
    assert loaded.readings == ()
    assert loaded.revisions == {"primary": source["commit"]}


@pytest.mark.parametrize("problem", ["duplicate", "unknown", "invalid_commit"])
def test_invalid_revision_bindings_are_refused(tmp_path, problem):
    raw = load_sources()[0].raw
    if problem == "duplicate":
        raw["readings"][0]["id"] = raw["edition"]
    elif problem == "unknown":
        raw["cited_identifiers"][0]["reading"] = "unregistered"
    else:
        raw["readings"][0]["commit"] = "HEAD"
    path = tmp_path / "invalid.json"
    path.write_text(json.dumps({"schema": 1, "sources": [raw]}))
    with pytest.raises(ValueError, match="reading"):
        load_sources(path)
