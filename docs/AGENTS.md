# Working on OPH-FEP-Synergetics documentation

- Use the [documentation index](README.md) to route readers to the scope,
  verification, and [source provenance](PROVENANCE.md) guides. Check claim
  summaries against the registry and source identifiers against [`data/sources.json`](../data/sources.json).
- Update the underlying source of generated correspondence, value, or
  concordance tables. Check their freshness with
  `.venv/bin/python scripts/render_docs.py --check` from the project root after
  installing the locked environment described in [verification](VERIFICATION.md).
- Follow the [local CI guide](VERIFICATION.md#local-ci) for the gate on a
  committed candidate. Record the check against the exact commit it ran on.

- Label native releases and archived observations with their source. Use a local probe key for independently generated controls.
