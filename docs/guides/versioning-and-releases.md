# Versioning and releases

## Identify the software

The planned development version is **2026.12.31**. A calendar version uses
`YYYY.MM.DD` for the first build on a date. An optional numeric suffix distinguishes later builds
that day. The version in
[pyproject.toml](../../pyproject.toml), the local package in
[uv.lock](../../uv.lock), the CLI, [CITATION.cff](../../CITATION.cff),
[CodeMeta](../../codemeta.json) and the [software deposit metadata](../../.zenodo.json)
matches the planned [changelog](../../CHANGELOG.md) entry. It carries no
publication date or DOI. Record the commit as well when comparing experiments.

```sh
.venv/bin/oph-fep-synergetics --version
git rev-parse HEAD
```

## Identify the paper

Daniel Ari Friedman and Bernhard Mueller published the coauthored preprint
*Observers, Blankets, and Screens*, v0.3.0, on December 11, 2026.
The [edition DOI](https://doi.org/10.5281/zenodo.25090846),
[GitHub release](https://github.com/docxology/OPH-FEP-Synergetics/releases/tag/v0.3.0)
and `preferred-citation` in [CITATION.cff](../../CITATION.cff) identify that
edition. The [preprint metadata](../releases/v0.3.0/zenodo-preprint.json)
preserve the tagged Zenodo submission fields. The [December 26 note](../releases/v0.3.0.md)
records documentation work after publication.

The [tracked PDF](../../output/pdf/OPH-FEP-Synergetics_combined.pdf) was
[rebuilt from later sources](https://github.com/docxology/OPH-FEP-Synergetics/pull/22).
The [rebuild configuration](../releases/v0.3.0/rebuilt-config.yaml) preserves
the published cover fields used on main before the calendar transition. The
[working configuration](../manuscript/config.yaml) now labels fresh renders as
unreleased drafts. The manuscript text, figures and published DOI are unchanged.

Run these commands from the repository root to compare its digest with the
tagged PDF, then use the first digest to verify the archived download.

```sh
pdf=output/pdf/OPH-FEP-Synergetics_combined.pdf
git show "v0.3.0:$pdf" | shasum -a 256
git show "HEAD:$pdf" | shasum -a 256
```

## Prepare a release

Keep changes in the planned entry until release. Check the software metadata,
regenerate affected documents and follow the [local Python 3.14 gate](../verification.md#local-ci)
on the exact candidate. Rebuild and check the paper when its inputs change.
For an authorized release, date the matching changelog heading and add release
notes under `docs/releases/`. Tags, publication and DOI deposits require
explicit maintainer approval. Preserve existing tags, releases and identifiers.
