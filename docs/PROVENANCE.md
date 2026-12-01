# Provenance and reuse

Three programs are read, cited and pinned. Nothing in this repository is
relicensed, and no source prose or data is copied.

## The pins

`data/sources.json` (schema 1) records one entry per source:

- `id`, `name`, `url`
- `checkout` — the path relative to the vault root where the source was read; the path is vault-relative and meaningless outside a vault root
- `commit`, `branch` — the exact reading
- `license` — an SPDX expression, with `split` terms when a repository licenses
  different scopes differently
- `reuse_policy` — what this project may and may not take
- `cited_identifiers` — every symbol this package relies on, as
  `kind` / `path` / `lines` / `symbol` / `role`
- `upstream_review` (optional) — a later reading of upstream `main` that left
  the pin in place: its date, branch and commit, the outcome and the reason.
  When it is present, every cited identifier carries an `at_review` field that
  says where that reading found it, or that it was removed

| id | source | licence |
| --- | --- | --- |
| `oph` | FloatingPragma's Observer Patch Holography | `Apache-2.0 AND CC-BY-NC-SA-4.0` |
| `fep_formal` | FEP_Formal | `CC-BY-4.0` |
| `quadmath` | QuadMath | `Apache-2.0` |

OPH's licence is a genuine split and is recorded as one:

- **Apache-2.0** covers the software, including the Lean development and the
  model code, evidenced at `code/LICENSE`.
- **CC BY-NC-SA 4.0** covers papers, documentation, figures, data and ledgers,
  evidenced at `LICENSE`.

That means: reimplement the software with attribution, do not copy paper, book,
documentation or figure text, and do not reuse the data or the ledgers. The
review of 2026-12-01 re-read `LICENSE` and `code/LICENSE` and found the split
unchanged; the CC BY-NC-SA scope no longer lists the `tracking/` ledgers, which
upstream removed.

FEP_Formal is CC BY 4.0: attribution is required, and the DOI and the exact
topic identifiers used must be cited.

QuadMath is Apache-2.0: reuse with notice and attribution is permitted. This
package nonetheless reimplements the constants it needs rather than vendoring
the source.

## Checking the pins

```
oph-fep-synergetics sources
oph-fep-synergetics sources --vault-root /path/to/vault
oph-fep-synergetics sources --json
```

With no `--vault-root` the command reports the pins and marks every check
`unavailable`: no location is guessed. A vault root is an ordinary local
directory beneath which the pinned checkouts live; with one given, each pin is
compared against the verified `HEAD` of its Git checkout and reported as follows.

| status | meaning |
| --- | --- |
| `match` | the checkout is at the pinned commit |
| `moved` | the checkout resolves to a different commit |
| `absent` | the checkout has no Git metadata at the specified path |
| `unavailable` | no vault root was given, or the checkout's Git metadata or `HEAD` could not be read |

**A moved pin is a reading, not a failure.** `check_pins` reports it as `moved`
and `verify` does not treat it as a broken claim. A pin records what was read on
a date; the source is free to move on.

Nothing in the check mutates the sources: it is one `rev-parse` per checkout,
with the repository's `stdin` closed.

## How a cited identifier is used

Each `cited_identifiers` entry names where in the source a convention came from
and what role it plays here. Examples from all three sources:

- `oph` / `model/observer/native.py:45-52` / `native` — the native seam law this
  package reimplements on exact integers.
- `oph` / `.../self_readback_repair_closure.py:93` / `ORIENTED_BASE_FACES` — the
  twenty oriented faces from which the carrier adjacency is *derived*, with the
  derivation asserted against its own consequence (the derived graph's triangles
  must be exactly those faces).
- `fep_formal` / `config/catalogue_metadata.yaml:3-6` / `schema_version, roster`
  — the metadata schema and topic range of the FEP reference catalogue.
- `fep_formal` / `config/theorem_maturity.yaml:11-27` / `fep-001` — the reviewed
  record of the variational bound and its equality case, cited for the FEP
  reading of the free-energy probes. A topic is cited by its semantic review
  record, which names the Lean theorem, its assumptions and its disposition;
  the role says how far the record reaches. Most rows are finite-carrier or
  scalar statements, so they ground the FEP reading of a Gaussian probe without
  proving it, and a `conditional_proxy` row is named as one. A test keeps the
  topics named by registry sources and ontology pointers equal to the pinned
  topics.
- `quadmath` / `src/quadmath/core/quadray.py:175` / `IVM_NEIGHBOR_MOVES` — the
  twelve neighbour moves, reconstructed as the sorted distinct permutations of
  `(2, 1, 1, 0)` and asserted to have squared distance eight.

The commit actually read is deliberately **not** restated in code or prose. It
lives in `data/sources.json`, is printed by `sources`, and a test fails if any
prefix of seven or more hex digits of a pinned commit appears anywhere in the
package. That prevents the drift that a hand-copied hash, full or abbreviated,
invites. Where a source content-addresses a file itself, as OPH did at the
pinned revision for the oriented faces in
`evidence/native_geometric_source_20260925/spec.json`, the code cites that
address rather than a commit. A content address fixes the bytes, not their
presence: upstream later deleted both that file and the file it addressed.

## Re-reading the pins

The pins are re-read against current upstream rather than remembered. Each
re-pin resolves the upstream `main` with `git ls-remote`, brings the local
checkout to it, and re-reads every cited identifier at the new commit: the file,
the line range, the symbol and the paraphrased role. A pin moves only when every
identifier still says what the package relies on, and the line ranges move with
it. The pins in `data/sources.json` were last moved this way on 2026-11-13; at
that reading every OPH file the package cites was unchanged except
`model/PREMISES.md`, whose PR-01 row was byte-identical, and the Lean citation
was corrected from three comment lines to the theorem itself
(`Primitives.lean:1198`).

The OPH pin was re-read against upstream `main` on 2026-12-01 and kept. The
pinned code was run again and agrees with this package: the native law on every
load vector of total at most four, the 78- and 66-state shells, the two-event
observer's `35/264` and `1/6`, and the oriented faces as an ordered list. Upstream
had since removed `model/observer/native.py`, `model/PREMISES.md`,
`model/common_source/NATIVE_FIELDS.md` and the `oph-physics-sim` evidence tree
with its `spec.json`, and had rewritten `docs/EMPIRICAL_STATUS.md`. Only
`demoCarrier_not_confluent` remains at its cited path. Four identifiers have
behaviourally identical successors elsewhere: the native seam event is
`native_event` in `model/candidate_laws/contrast_memory_spherical_v1/law.py`,
the oriented faces appear unchanged in
`evidence/source_net_causal_poset/build_causal_poset.py`, the thirty seams and
`L = 5I - A` are `CELL_SEAMS` and `Carrier.laplacian` in
`model/executable_model/carrier.py`, and the contrast-memory replay enumerates
the same two-load shell. The premise register, the field notes, the two-event
observer and the cited empirical-status line have none. A pin moves only when
every identifier still says what the package relies on, so the pin stays at the
revision where all thirteen were read. Its `upstream_review` block and the
`at_review` fields record the later reading, and `sources --vault-root` reports
the live checkout as `moved`.

OPH's framing changed with those removals. Upstream now treats the repair law
as the open problem and tests candidate laws on the same twelve-port carrier,
with Interval Echo as the main candidate and the Mamenas–Visser law beside it.
In those laws the native seam event is no longer a stochastic repair law: it is
the classical update inside a coherent contrast-memory write. The package's
claims about "the native law" are claims about the law at the pinned revision.

The FEP_Formal and QuadMath pins were re-read the same way on 2026-12-01. In
FEP_Formal the catalogue metadata and the semantic review file were unchanged,
the cited `AGENTS.md` sections were unchanged because every edit to that file
falls below them, and the licence and its concept DOI were unchanged. Ten topics that ground FEP readings
were added, each by its review record. In QuadMath the cited Python was
unchanged, and running it at the new commit reproduced the package's moves,
embedding, unit determinant, shell and cumulative counts and the six volumes.
The polyhedra table is now cited from the canonical chapter
`docs/chapters/03_quadray_methods.md`, because QuadMath declares
`docs/manuscript/` a generated projection, and the table now includes the
truncated octahedron row. Two QuadMath identifiers were added:
`cumulative_count`, which a manuscript value already named, and the Lean shell
enumeration `shellSites_card_target`, which checks the shell count through
shell eight and proves no general count.

## What this package does not take

- No source prose, in any form.
- No source data or ledgers, including OPH's retained evidence archives.
- No vendored source files; the geometry conventions are reimplemented.
- No claim that a source endorses any result here.

## Papers and unpublished sources

Besides the three pinned repositories, the manuscript cites two preprints of the
OPH programme and two unpublished texts.

The papers are OPH's synthesis paper, *Observers Who Read Their Universe into
Existence* (`mueller2026observers`, PhilPapers record
[MUEFOC](https://philpapers.org/rec/MUEFOC)), and *Agreement and Surprise: Local
Repair, Dynamics and the Limits of Equilibrium* (Bernhard Mueller, Pragma
Research Inc., preprint of 22 October 2026, PhilPapers record
[MUEAAS-2](https://philpapers.org/rec/MUEAAS-2)), which is the source of the
dynamical controls and the linear-Gaussian interface results. The theorem,
proposition and section numbers refer to the version of 22 October 2026.
The manuscript cites these results where they are stated and identifies the
additional checks performed here. The registry source field credits Mueller's
preprint where a probe reproduces one of its results or uses one of its
examples. The manuscript also cites Da Costa et al. for the stationary blanket
example and Hwang et al. and Lelièvre et al. for Gaussian diffusions with a common
stationary law. Three quantities that Mueller reports for the native law are
reproduced from OPH's public model at the pinned revision ([SCOPE.md](SCOPE.md)).

The manuscript cites no unpublished work. Both preprints are public and are
cited through their PhilPapers records. Every other bibliography entry is a
published work, an arXiv preprint, a public web page or repository, or a
DOI-registered deposit. The proposed
identifications and the
[four cautions](SCOPE.md#four-cautions-that-shape-the-results) are this
paper's own and carry no citation.

## The render pipeline

The manuscript renders through the `docxology/template` research monorepo
(Pandoc, LaTeX, the `formalism.lua` filter). This repository vendors none of
that infrastructure and refers to it only by template-relative paths; the
probes, the suite and the CLI need nothing from it.

## Licence of this project

The [MIT licence](../LICENSE) covers this project's code and manuscript prose.
Third-party works retain their own terms and receive attribution in the
manuscript.

## Editorial log

Three provenance corrections are recorded here because they changed what the
package claims:

1. An earlier draft of `core/carrier.py` described its adjacency table as
   transcribed from a Lean file that does not contain it. The adjacency is now
   derived from OPH's own oriented faces, and a probe asserts the derivation
   against the faces rather than against a prose claim.
2. The geometry docstrings carried a stale QuadMath commit. The commit is now
   named in one place only, and a test enforces that.
3. Two bibliography identifiers were wrong when checked against Crossref (the
   DOI of Biehl, Pollock and Kanai's critique, and the DOI and year of Da Costa
   et al.'s discrete-state synthesis); both were corrected, and every DOI in
   `docs/manuscript/references.bib` now resolves to the metadata the entry states.
