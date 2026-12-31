#!/usr/bin/env python3
"""Resolve the manuscript tokens and inject them into ``output/manuscript/``.

The rendering stage calls this script before Pandoc runs
(``infrastructure.rendering._manuscript_source.run_manuscript_variable_script``
looks for exactly this path).  All computation lives in
``oph_fep_synergetics.manuscript_variables``; all substitution lives in
``infrastructure.rendering.manuscript_injection``.

The script additionally fails when a token survives hydration.  The rendering
stage only warns about unresolved markdown tokens, so without this check a
mistyped token would ship verbatim into the PDF.

Stage 04 reads a claim ledger of the authored formal targets. Hydration
requires the manuscript's numbered objects and their references to resolve
before it publishes that ledger.

Exit codes:
    0   manuscript hydrated and evidence written
    1   a token or reference could not be resolved, or the infrastructure import failed
"""

from __future__ import annotations

import argparse
import json
import os
import re
import sys
from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(PROJECT_ROOT / "src"))

_TEMPLATE_ROOT = os.environ.get("TEMPLATE_REPO_ROOT")
if _TEMPLATE_ROOT:
    sys.path.insert(0, _TEMPLATE_ROOT)

TOKEN_RE = re.compile(r"\{\{([A-Z][A-Z0-9_]*)\}\}")


def main() -> int:
    """Write the token map, inject the manuscript tree, and verify hydration."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--allow-draft",
        action="store_true",
        help=(
            "accepted for parity with the template exemplars; this project's tokens are "
            "bound to values rather than to analysis outputs, so a draft mode changes nothing"
        ),
    )
    parser.parse_args()

    try:
        from infrastructure.core.files.secure_write import (
            atomic_write_text_confined,
            unlink_confined,
        )
        from infrastructure.rendering.manuscript_injection import write_resolved_manuscript_tree
    except ImportError as exc:  # pragma: no cover - depends on the caller's environment
        print(
            "cannot import the rendering infrastructure; run this script from the "
            f"docxology/template checkout with TEMPLATE_REPO_ROOT set ({exc})",
            file=sys.stderr,
        )
        return 1

    from manuscript_refs import formal_claim_ledger

    from oph_fep_synergetics.core.carrier import icosahedral_carrier
    from oph_fep_synergetics.geometry.solids import tetravolume_ratio_squared_exact
    from oph_fep_synergetics.manuscript_variables import as_tokens

    out_path = PROJECT_ROOT / "output" / "data" / "manuscript_variables.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    ledger_path = out_path.with_name("formal_claim_ledger.json")
    unlink_confined(PROJECT_ROOT, ledger_path)
    try:
        ledger = formal_claim_ledger(PROJECT_ROOT)
    except ValueError as exc:
        print(exc, file=sys.stderr)
        return 1

    tokens = as_tokens()
    out_path.write_text(json.dumps(tokens, indent=2, sort_keys=True) + "\n", encoding="utf-8")

    # The strict method table also prints exact formula components. Export
    # their numerical evidence separately from the string-valued render tokens.
    constant, sqrt5 = tetravolume_ratio_squared_exact()
    evidence = {
        "mean_repair_denominator": 2 * icosahedral_carrier().seam_count,
        "squared_tetravolume": {
            "constant": {"numerator": constant.numerator, "denominator": constant.denominator},
            "sqrt5_coefficient": {"numerator": sqrt5.numerator, "denominator": sqrt5.denominator},
        },
    }
    (out_path.parent / "exact_formula_evidence.json").write_text(
        json.dumps(evidence, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )

    resolved_root = write_resolved_manuscript_tree(PROJECT_ROOT, tokens)
    print(out_path)
    print(resolved_root)

    leftovers: dict[str, list[str]] = {}
    for section in sorted(Path(resolved_root).glob("*.md")):
        text = section.read_text(encoding="utf-8")
        found = sorted(set(TOKEN_RE.findall(text)))
        if found:
            leftovers[section.name] = found
    if leftovers:
        for name, keys in leftovers.items():
            print(f"unresolved token in {name}: {', '.join(keys)}", file=sys.stderr)
        return 1
    atomic_write_text_confined(PROJECT_ROOT, ledger_path, json.dumps(ledger, indent=2) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
