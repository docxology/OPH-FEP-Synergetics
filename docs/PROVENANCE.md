# Provenance and reuse

Three programs are read, cited and pinned, alongside one external archive
receipt. Nothing in this repository is relicensed, and no source prose or data
is copied.

## Trace one reading

Start with a probe key in the [correspondence registry](CORRESPONDENCES.md). Its source line names the upstream object used, and the linked implementation shows the construction performed here. In the [source register](../data/sources.json), inspect the matching `cited_identifiers` entry's `path`, `lines`, `symbol` and `role`. Resolve the revision through the source's primary `commit`, or through its named supplementary reading when the identifier sets `reading`.

For example, [journal-distance-closure](CORRESPONDENCES.md#journal-distance-closure) uses the OPH identifiers `journal renewal` and `observer_journal` at the primary r2081 reading. The local code reconstructs the graphs and compares synchronous record exchange with shortest-path distances. The [bridge experiment](CORRESPONDENCES.md#bridge-reader-obstruction) uses a later reading for the receiver assay. The [receiver supplement](manuscript/92_supplement_records.md) identifies that change of source and the synthetic chart used for its control.

## The pins

`data/sources.json` (schema 1) records one entry per Git source under
`sources`, and external receipt-based observations under `receipts`:

- `id`, `name`, `url`
- `checkout` — the path relative to the vault root where the source was read; the path is vault-relative and meaningless outside a vault root
- `commit`, `branch` — the primary reading, with an optional `edition` label
- `readings` — supplementary revisions of the same source. A citation with a `reading` field resolves to that named revision. All other citations resolve to the primary commit.
- `license` — an SPDX expression, with `split` terms when a repository licenses
  different scopes differently
- `reuse_policy` — what this project may and may not take
- `cited_identifiers` — every symbol this package relies on, as
  `kind` / `path` / `lines` / `symbol` / `role`

A `receipts` entry names an external observation that has no Git commit:

- `id`, `name`, `url` — the receipt identifier and its manifest URL
- `sha256` — the recorded digest of the manifest
- `role` — which bound values quote the receipt
- `license`, `reuse_policy` — the reuse terms; the receipt is read, not re-hosted

| id | source | licence |
| --- | --- | --- |
| `oph` | FloatingPragma's Observer Patch Holography | `Apache-2.0 AND CC-BY-NC-SA-4.0` |
| `fep_formal` | FEP_Formal | `CC-BY-4.0` |
| `quadmath` | QuadMath | `Apache-2.0` |
| `large_defect_collider` | Large Defect Collider archive | `NOASSERTION` (no licence file at the pinned commit) |

OPH's licence is a genuine split and is recorded as one:

- **Apache-2.0** covers the software, including the Lean development and the
  model code, evidenced at `code/LICENSE`.
- **CC BY-NC-SA 4.0** covers papers, documentation, figures, data and ledgers,
  evidenced at `LICENSE`.

The package reimplements finite constructions with attribution. The manuscript
cites selected published observations and links their evidence deposits.
`LICENSE` places `Lean/`, `code/`, `tools/`, `model/`, `schemas/` and every
other script and test suite under Apache-2.0, wherever it lives, and
`code/LICENSE`, `Lean/LICENSE` and `tools/LICENSE` carry the identical text. The
CC BY-NC-SA scope covers the papers, the book, `docs/`, the figures in `assets/`
and the evidence data in `evidence/`.

FEP_Formal is CC BY 4.0: attribution is required, and the DOI and the exact
topic identifiers used must be cited.

QuadMath is Apache-2.0: reuse with notice and attribution is permitted. This
package nonetheless reimplements the constants it needs rather than vendoring
the source.

The archive receipt behind the signed pulse checks is read at a pinned commit
of `muellerberndt/large-defect-collider`. Its commit contains no repository
licence file and GitHub reports no licence metadata, so the pin records the
licence as `NOASSERTION`; its reuse policy is citation only, and the receipt is
read rather than copied or reused.

The Level 1 observations are served from a versioned CloudFront prefix rather
than a checkout, so they have no commit to pin; the register records the
manifest URL and its SHA-256 as a `receipts` entry. The material files the
manifest names are not re-hosted here. Both forms of external observation —
Git pins under `sources` and digest receipts under `receipts` — are named in
[the source register](../data/sources.json) and printed by
`oph-fep-synergetics sources`.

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
| `unavailable` | no vault root was given, the checkout is unavailable or escapes the vault root, or its Git metadata or `HEAD` could not be read |

A checkout path must remain strictly beneath the resolved vault root; a
symlinked path component that would escape it is reported `unavailable` without
invoking Git.

**A moved pin is a reading, not a failure.** `check_pins` reports it as `moved`
and `verify` does not treat it as a broken claim. A pin records what was read on
a date; the source is free to move on.

The CLI also checks whether the checkout contains the commit object for each named reading. In JSON, `available_revisions` records a Boolean for a successful local lookup and `null` when the checkout or observation is unavailable. Historical object availability and live branch position answer separate questions. The reads run with Git lazy fetching disabled.

## How a cited identifier is used

Each `cited_identifiers` entry names where in the source a convention came from
and what role it plays here. Examples from all four sources:

- `oph` / `model/candidate_laws/contrast_memory_spherical_v1/law.py:29-33` /
  `native_event` — the historical port-load control this package reimplements on exact
  integers, by a second route that is checked against the first on every
  transition of the total-two shell.
- `oph` / `evidence/source_net_causal_poset/build_causal_poset.py:76-81` /
  `ORIENTED_FACES` — the twenty oriented faces from which the carrier adjacency
  is *derived*, with the derivation asserted against its own consequence (the
  derived graph's triangles must be exactly those faces) and against a second
  OPH table, `CELL_SEAMS` in `model/executable_model/carrier.py:22-26`.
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
invites.

## Re-reading the pins

The December 10, 2026 audit read each of the 64 previously cited excerpts at its
prior and selected revision. The OPH paper baseline is the tagged r2081 release.
The post-r2081 reading identifies the observed main commit ten commits later.
FEP_Formal and QuadMath use the observed December 10 default-branch revisions.

The audit relocated the OPH premise and empirical-status references and three
QuadMath coordinate references. It revised the candidate-role and premise
descriptions against their new source text. Each new citation names the symbol,
source location and behavior used. Full revision IDs live in the source register.
The Level 1 CloudFront receipt was recorded in the `receipts` section on
December 24, 2026.

### How OPH is read

The OPH reading centres on the r2081 Reciprocal Seam construction. Its twelve-port cells have three physical gateways. At a mutually enrolled blank seam, a strict double–vacancy service produces two correlated stock–link words. A quiet single–vacancy service keeps the stocks and flux. Missing mutual enrollment yields an abstention. Full exchange requires its own booking and receipt. A home's clock starts with its home reading and advances with committed records. [Reciprocal Seam and federations](manuscript/07_03_candidate_laws.md)

The manuscript cites the native preparations, reports and interventions as upstream observations. The independent package starts from generated graphs and specified preparations. It compares journal renewal with graph distance, evaluates the two matched readers' Born probabilities, checks the conserved form on oriented trivalent surfaces and tests a bridge receiver on a separate two-loop chart. The archive's full records and data are available from their publishers. [Reciprocal Seam supplemental data](https://zenodo.org/records/25034103) · [Post-release receiver comparison](manuscript/92_supplement_records.md)

The historical identifiers `native-repair-law` and `comparison-native-kernel` select the fair-coin port-load control. It chooses a seam uniformly, then applies its coin. The following earlier source comparisons establish its edge, enumeration and transition conventions.

The earlier December 1 comparison ran the following pure-Python checks. The December 10 source audit confirmed the cited functions at r2081:

- `CELL_SEAMS` equals the seams this package derives from `ORIENTED_FACES`, the
  twenty faces equal the triangles of `Carrier.faces`, `Carrier.laplacian` is
  `5I - A`, and `cell_checks` reports twelve ports, thirty seams, twenty faces
  and 120 automorphisms;
- every one of the sixty `rotations` maps `ORIENTED_FACES` onto itself with the
  same cyclic orientation;
- `native_event` and this package's `native_repair` give the same endpoint loads
  for every pair of loads up to six and both coins;
- the Mamenas–Visser native flight `exact_law` at transposition rate one half
  reproduces this package's binary kernel on all 66 two-marker words to
  rounding, including the `13/15` stay from two adjacent markers that its test
  asserts, and its one-marker step is `I - L/60`.

The Lean statements cited are read rather than rebuilt:
`selected_thirty_seam_repair` (the mean update `I - L/60` for uniformly selected
pair averaging), `confluence_of_commuting_enabled_moves` and
`demoCarrier_not_confluent` (confluence from commuting moves, and a
nonconfluent Boolean demonstration), and `fairSwap_eq_heatBath` with the
`FiniteConditionalRepair` bridge (a fair hold-or-exchange coin is conditional
resampling and does not raise relative entropy). Premises PR-01 and PR-07 are
read from the premise register and scored per candidate law in
`model/evaluation/EVIDENCE.md`. The two-event observer is stated in the OPH book
(`book/20-chapter-19.md:157-163`) and in *Agreement and Surprise*; the
package's enumeration is the evidence for its `35/264` and `1/6`.

The Reciprocal Seam probes compare journal renewal with graph distance,
the area-weighted field invariant with an independently assembled update,
and a declared phase measurement with its classical link measurement. The
post-release receiver experiment is identified separately because its source
first appears at that later commit and uses a unit-face step. A topology built
for this project supplies a bridge and a face-sharing positive control.

### FEP_Formal and QuadMath

In FEP_Formal the catalogue metadata, the semantic review file, the cited
`AGENTS.md` sections, the licence and its concept DOI were read at the pinned
commit, and each topic that grounds an FEP reading is cited by its review
record. In QuadMath, the earlier run of the cited Python reproduced
the package's moves, embedding, unit determinant, shell and cumulative counts
and the six volumes. The polyhedra table is cited from the canonical chapter
`docs/chapters/03_quadray_methods.md`, because QuadMath declares
`docs/manuscript/` a generated projection; the table includes the truncated
octahedron row. The Lean shell enumeration `shellSites_card_target` checks the
shell count through shell eight and proves no general count.
The present edition also cites the postprocessing theorem for finite-channel
decision losses, and both heat operators on QuadMath's finite IVM graph.
These additions ground the readout-information and truncated-lattice controls.

## Source observations and local calculations

The source publications and deposits hold the original reports and ledgers. The manuscript bindings attribute selected published values to their preparation and citation. The local probes construct their own finite inputs. Each probe reports measurements for those inputs, and the value table identifies the quantities derived from those measurements. [Manuscript values](MANUSCRIPT_VALUES.md)

## Paper sources

The r2081 executable-observer paper supplies the material-service and clock protocols. The consensus paper specifies maximal admitted journal dispatch. The matched birth-reader preparations, calibrated field readings and curved-spacetime realization are documented in the finite-sphere article and its data deposit. The later record-provenance experiment supplies the native Level 202 reports. [Release papers](https://github.com/FloatingPragma/observer-patch-holography/releases/tag/r2081) · [Finite-sphere article](https://philpapers.org/rec/MUEEUO) · [Supplemental data](https://zenodo.org/records/25034103)

Earlier sources establish the model conventions and the independent fair-coin comparisons.

These include OPH's synthesis paper, *Observers Who Read Their Universe into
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
stationary law. Three quantities that Mueller reports for the fair-coin control are
reproduced exactly; [SCOPE.md](SCOPE.md) names the source that states each protocol.

The [bibliography](manuscript/references.bib) gives the edition and locator for each paper, dataset and software source. The [scope guide](SCOPE.md#four-cautions-that-shape-the-results) explains how the project applies those conventions.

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
