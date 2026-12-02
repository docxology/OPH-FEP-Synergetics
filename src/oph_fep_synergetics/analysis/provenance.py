"""Source pins, licence terms and reuse policy for the three mapped programs.

The registry records what each source is, which commit was read, what its
licence permits, and which identifiers this package cites.  Nothing here
relicenses source material: the module reads the pins from ``data/sources.json``
and, when a checkout is reachable, reports whether the recorded commit still
matches that checkout.

A pin that has *moved* is reported as moved rather than as a failure.  A pin is
a point-in-time reading, not a claim about the source's present state.
"""

from __future__ import annotations

import json
import os
import subprocess
from dataclasses import dataclass, field
from pathlib import Path, PureWindowsPath

#: Environment variable that overrides the committed pin file.
SOURCES_ENV = "OPH_FEP_SYNERGETICS_SOURCES"


def _default_sources() -> Path:
    """Locate the committed pin file from either a source or an installed layout.

    Wheels bundle the repository's ``data/sources.json`` inside the package.
    The ancestor search also supports imports directly from a source checkout.
    """
    override = os.environ.get(SOURCES_ENV)
    if override:
        return Path(override)
    package = Path(__file__).resolve().parents[1]
    packaged = package / "data" / "sources.json"
    if not packaged.is_file() and package.parent.name == "src":
        return package.parent.parent / "data" / "sources.json"
    return packaged


#: The committed pin file, resolved at import time.
DEFAULT_SOURCES = _default_sources()


@dataclass(frozen=True)
class LicenceTerm:
    """One licence term applying to a declared scope of a source."""

    scope: str
    spdx: str
    evidence: str


@dataclass(frozen=True)
class CitedIdentifier:
    """One source identifier this package relies on, with the role it plays."""

    kind: str
    path: str
    symbol: str
    role: str
    lines: str | None = None


@dataclass(frozen=True)
class SourcePin:
    """A pinned source program and the terms under which it is cited."""

    id: str
    name: str
    url: str
    checkout: str
    commit: str
    branch: str
    spdx: str
    reuse_policy: str
    terms: tuple[LicenceTerm, ...] = ()
    cited: tuple[CitedIdentifier, ...] = ()
    raw: dict = field(default_factory=dict, repr=False)

    @property
    def short_commit(self) -> str:
        return self.commit[:12]

    def identifier(self, symbol: str) -> CitedIdentifier:
        """Return the cited identifier with this symbol, or raise ``KeyError``."""
        for entry in self.cited:
            if entry.symbol == symbol:
                return entry
        raise KeyError(f"{self.id} does not cite {symbol!r}")


@dataclass(frozen=True)
class PinCheck:
    """The outcome of comparing a recorded pin with a live checkout."""

    source_id: str
    checkout: str
    expected: str
    observed: str | None
    status: str

    @property
    def matched(self) -> bool:
        return self.status == "match"


def _source_records(record: dict, field: str, *, optional: bool = False) -> list[dict] | tuple[()]:
    if optional and field not in record:
        return ()
    value = record[field]
    if not isinstance(value, list) or not all(isinstance(item, dict) for item in value):
        raise TypeError(f"{field!r} must be an array of objects")
    return value


def _source_text(record: dict, field: str) -> str:
    value = record[field]
    if not isinstance(value, str):
        raise TypeError(f"{field!r} must be a string")
    return value


def _validate_checkout(source_id: str, checkout: str) -> None:
    # Windows path syntax also recognizes forward-slash absolute paths and
    # parent components, so a register can be validated on any host.
    path = PureWindowsPath(checkout)
    if not checkout or path.anchor or ".." in path.parts or "\0" in checkout:
        raise ValueError(f"{source_id}: checkout must be vault-relative without parent traversal: {checkout!r}")


def load_sources(path: Path | str = DEFAULT_SOURCES) -> tuple[SourcePin, ...]:
    """Read the committed source pins in declaration order."""
    document = json.loads(Path(path).read_text(encoding="utf-8"))
    if not isinstance(document, dict):
        raise TypeError("source register must be a JSON object")
    schema = document.get("schema")
    if type(schema) is not int or schema != 1:
        raise ValueError("unsupported sources schema")
    pins: list[SourcePin] = []
    for entry in _source_records(document, "sources"):
        source_id = _source_text(entry, "id")
        checkout = _source_text(entry, "checkout")
        _validate_checkout(source_id, checkout)
        licence = entry["license"]
        if not isinstance(licence, dict):
            raise TypeError(f"{source_id}: 'license' must be an object")
        terms = tuple(
            LicenceTerm(
                scope=_source_text(term, "scope"),
                spdx=_source_text(term, "spdx"),
                evidence=_source_text(term, "evidence"),
            )
            for term in _source_records(licence, "split", optional=True)
        )
        cited = tuple(
            CitedIdentifier(
                kind=_source_text(item, "kind"),
                path=_source_text(item, "path"),
                symbol=_source_text(item, "symbol"),
                role=_source_text(item, "role"),
                lines=_source_text(item, "lines") if item.get("lines") is not None else None,
            )
            for item in _source_records(entry, "cited_identifiers", optional=True)
        )
        pins.append(
            SourcePin(
                id=source_id,
                name=_source_text(entry, "name"),
                url=_source_text(entry, "url"),
                checkout=checkout,
                commit=_source_text(entry, "commit"),
                branch=_source_text(entry, "branch"),
                spdx=_source_text(licence, "spdx"),
                reuse_policy=_source_text(entry, "reuse_policy"),
                terms=terms,
                cited=cited,
                raw=entry,
            )
        )
    return tuple(pins)


def head_of(checkout: Path) -> str | None:
    """Return the commit at ``HEAD`` of a checkout, or ``None`` when unavailable."""
    observed, _ = _read_checkout_head(checkout)
    return observed


def _read_checkout_head(checkout: Path) -> tuple[str | None, str]:
    """Distinguish missing Git metadata from a failed observation of it."""
    try:
        (checkout / ".git").lstat()
    except (FileNotFoundError, NotADirectoryError):
        return None, "absent"
    except OSError:
        return None, "unavailable"

    # Git's repository selectors take precedence over -C. Read the indicated
    # checkout even when the caller is running from a different Git operation.
    env = os.environ.copy()
    for name in ("GIT_DIR", "GIT_WORK_TREE", "GIT_COMMON_DIR", "GIT_NAMESPACE"):
        env.pop(name, None)
    env["GIT_NO_LAZY_FETCH"] = "1"
    try:
        completed = subprocess.run(
            ["git", "-C", str(checkout), "--git-dir=.git", "rev-parse", "--verify", "-q", "HEAD^{commit}"],
            capture_output=True,
            text=True,
            timeout=30,
            stdin=subprocess.DEVNULL,
            env=env,
        )
    except (OSError, subprocess.SubprocessError):
        return None, "unavailable"
    observed = completed.stdout.strip()
    if completed.returncode != 0 or not observed:
        return None, "unavailable"
    return observed, "observed"


def check_pins(
    sources: tuple[SourcePin, ...] | None = None,
    *,
    vault_root: Path | str | None = None,
) -> tuple[PinCheck, ...]:
    """Compare each recorded pin with the live checkout beneath ``vault_root``.

    With no ``vault_root`` the check reports ``unavailable`` for every pin
    instead of guessing a location.
    All checkout paths must be vault-relative, even when no root is given.
    """
    pins = load_sources() if sources is None else sources
    for pin in pins:
        _validate_checkout(pin.id, pin.checkout)
    root = Path(vault_root) if vault_root is not None else None
    checks: list[PinCheck] = []
    for pin in pins:
        if root is None:
            checks.append(PinCheck(pin.id, pin.checkout, pin.commit, None, "unavailable"))
            continue
        observed, status = _read_checkout_head(root / pin.checkout)
        if observed is not None:
            status = "match" if observed == pin.commit else "moved"
        checks.append(PinCheck(pin.id, pin.checkout, pin.commit, observed, status))
    return tuple(checks)
