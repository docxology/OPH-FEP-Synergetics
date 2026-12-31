# Verification

Run the registry probes to reproduce the scientific results. The test suite
checks that the code, documentation and rendered PDF agree with their stated
contracts.

## Quick checks

From the repository root, prepare the locked environment, then check the
tests, guide links, version metadata and listed manuscript sources.

```sh
uv sync --locked --python 3.14 --extra dev --extra figures
.venv/bin/python -m pytest -q
.venv/bin/python scripts/check_manuscript.py
```

The manuscript source check covers the entries in `docs/manuscript/config.yaml`.
Use the [manuscript gates](#the-manuscript-gates) to check the hydrated paper.
Record the commands and results against the tested revision. See the
[repository standard](repository-standard.md) and the [local publication gate](#local-ci).

Run the lint and type diagnostics separately with Python 3.14.

```sh
uv run --no-project --python 3.14 --with ruff==0.17.8 ruff check src tests scripts
uv run --no-project --python 3.14 --with numpy==2.5.4 --with mypy==2.5.0 python -m mypy src
```

The [CI workflow](../.github/workflows/ci.yml) runs Ruff, mypy over all of
`src/`, the test suite with a 90% coverage floor, and manuscript source
validation. The figures extra enables the figure tests. Poppler supplies
`pdftotext` for the tracked PDF test. Keep the NumPy version used for type
checking aligned with `uv.lock`.

The local publication gate remains required for the exact commit. It checks
source provenance, coverage, probe results and generated documents. Run the
lint and typing commands separately before submitting changes.

## Replay a reader comparison

Install the locked environment from the [repository guide](../README.md#run-the-comparisons). Use a single key to hold the preparations and prior fixed while comparing two instruments.

```sh
.venv/bin/oph-fep-synergetics verify --key fresh-pair-reader-risk --json
```

Within `results[0].values`, read the probabilities of a positive outcome before reading the decision errors. Exact rational values are strings in the JSON report.

| Instrument | Positive on coherent pair | Positive on dephased control | Minimum error, equal priors |
| --- | ---: | ---: | ---: |
| Link | `link_coherent = 1/2` | `link_dephased = 1/2` | `link_risk = 1/2` |
| Phase | `phase_coherent = 1` | `phase_dephased = 1/2` | `phase_risk = 1/4` |

The link reader gives each preparation the same likelihood for either outcome. Under the phase reader, a negative outcome identifies the dephased preparation. A positive outcome gives posterior probability `2/3` for the coherent preparation. Choosing “coherent” on a positive reading and “dephased” otherwise makes an error only on positive readings of the dephased control. Its prior probability `1/2` times its positive rate `1/2` gives `1/4`. The separately enumerated risks check the decision rule against every deterministic rule for the two outcomes. [Claim, implementation and measured values](CORRESPONDENCES.md#fresh-pair-reader-risk)

A second replay illustrates what a passing obstruction means.

```sh
.venv/bin/oph-fep-synergetics verify --key bridge-reader-obstruction --json
```

Read `bridge_remote_change = 0` alongside `bridge_local_change = 1`. The bridge perturbation is observable locally. The face-sharing control gives `same_face_first = -1/9`, showing the distant instrument can respond to a perturbation on its face. Together these checks establish indistinguishability for the two bridge preparations on the specified distant trace. [Receiver model and controls](manuscript/92_supplement_records.md) · [Measured values](CORRESPONDENCES.md#bridge-reader-obstruction)

## The registry

```
.venv/bin/oph-fep-synergetics verify
.venv/bin/oph-fep-synergetics verify --json
.venv/bin/oph-fep-synergetics verify --key <key> [--key <key> ...]
.venv/bin/oph-fep-synergetics verify --pair <pair>
.venv/bin/oph-fep-synergetics verify --kind <kind>
```

Each of the 101 entries carries an executable probe. Its return value
`(passed, values)` records both the verdict and the quantities checked.

Use `--kind identification` for the 47 identifications. The original `isomorphism` filter and schema 1.2 JSON value remain available to existing programs. The other kinds contain 42 disagreements and 12 complementarities.

The [Reciprocal Seam chapter](manuscript/07_03_candidate_laws.md) distinguishes the published service, journal and field observations from the local experiments. The finite probes test journal closure on generated Goldberg duals, joint reader likelihoods, area-weighted field evolution and the limits of its transfer. The binary port-load control and proper-Gaussian blanket calculations state their own sampling and precision assumptions.

Exit codes:

| code | meaning |
| --- | --- |
| `0` | every selected probe passed |
| `1` | at least one selected probe failed |
| `2` | a filter was unknown or the filters selected no probes |

When combining filters, the probes must match every specified filter.
To check both octahedral limits in the Jitterbug model, select their keys.

```sh
.venv/bin/oph-fep-synergetics verify \
  --key jitterbug-octahedral-gaussian-limit \
  --key jitterbug-averaged-repair-limit
```

To check the moving readout and finite-pair controls together, select their three keys.

```sh
.venv/bin/oph-fep-synergetics verify \
  --key jitterbug-moving-closure-obstruction \
  --key jitterbug-augmented-lag-realization \
  --key jitterbug-pair-projection-defect
```

## Local CI

Run the publication gate from the repository root after committing the candidate.
Install Git, uv and Poppler's `pdftotext`. uv can supply Python 3.14.

```sh
uv run --no-project --python 3.14 python scripts/check_local_ci.py
```

The script prints the commit SHA and checks its archived Git tree with a clean,
noneditable Python 3.14 install of the `dev` and `figures` extras from `uv.lock`.
The gate runs the installed `sources --json`
command outside the staged checkout, runs the full test suite with at least 90%
coverage, verifies all executable probes, and checks the generated documents.
It checks the guides' stated test count against the full collection; a
focused documentation run checks only that the guides agree with each other.
The tests include the committed PDF contract. The [manuscript build gate](#the-manuscript-gates)
checks a fresh render and its LaTeX log when rendering inputs change.

The exact commit must pass the Python 3.14 gate before publishing. Project CI
runs locally. GitHub's managed Dependabot runs independently.

The gate can install Python 3.14 and dependencies through uv. With Python 3.14
available and the cache populated, set `UV_OFFLINE=1` for an offline run:

```sh
UV_OFFLINE=1 uv run --no-project --python 3.14 python scripts/check_local_ci.py
```

The gate writes a receipt for the tested commit to
`output/local-ci/<commit>/3.14.json`; retain that receipt.

## Pre-push hook

Install the hook once per checkout from the repository root. Git runs it using
`python3` on `PATH`.

```sh
python3 scripts/local_ci_receipts.py --install
```

The installer puts an executable copy in the repository's default hooks
directory. It preserves unrelated hooks and asks for review when Git uses a
custom hooks path. Re-run the installer when the hook policy changes. Confirm writer ownership before installation and publication.

The gate writes `output/local-ci/<commit>/3.14.json` in the checkout where it
runs. The receipt records the full commit ID and the Python patch version.
The hook checks the object being sent to `refs/heads/main`, including when the
push uses an explicit SHA or a different local branch. The receipt must match
that object. Run the gate for each new commit in the checkout that will push.
Keep this ignored receipt with the tested worktree.

This is a client-side hook. Each clone installs its own copy, and the hook
checks pushes made from that clone. Managed Dependabot operates on GitHub.

## The suite

```
.venv/bin/python -m pytest tests/ -q
.venv/bin/python -m pytest tests/ -q --cov --cov-report=term-missing
```

636 tests. The suite runs offline from a fresh process and exercises the actual
scientific code paths.

| file | what it pins down |
| --- | --- |
| `test_carrier.py` | 12/30/20, five-regular, the derived port chart, the exact spectrum and gap, the 78/66 shell, the isomorphism witness, and the rejection cases |
| `test_repair.py` | conservation and the energy identity over all 4680 transitions, the odd-unit coin, the argument guards, the gated schedule reaching rest, and an ungated move that lowers nothing |
| `test_native_dynamics.py` | ungated confluence and nontermination, gated normal forms, binary-chain stationarity, gap and ensemble relaxation, equality of the conditional-variance forms, first binary entry, and the distance and contrast-variance quotients |
| `test_candidate_laws.py` | the registered averaged SWAP control and compatibility tests of earlier low-level calculations, including the contrast-write shadow and surviving coherences, free exchange and the Laplacian's three roles, the commuting-moves counterexample, sector conservation, the first-read enclosure, the scalar cage clock, and Green values |
| `test_federation.py` | the reconstructed Goldberg duals and their counts, gateway rules, Gaussian cell blankets, dual tree counts, the effect of labelling on port-graph tree counts, and seam symmetry orbits |
| `test_sheaf.py` | laplacians, coboundaries, global sections, harmonic extension (including the fully-clamped case), record injectivity, diffusion, and every constructor guard |
| `test_free_energy.py` | the KL closed forms, the Schur complement, the update-residual form of Bayesian surprise, the variational bound, rooted-forest enumeration for the record layouts, greedy clamping and the interior-free model |
| `test_planar_duality.py` | complementary Gaussian edge covariances from centred pseudoinverses and the dual graphs against exact geometric incidence |
| `test_weighted_duality.py` | all exact entries under reciprocal conductances, a copied-weight defect, and a separate weighted projector and resistance check |
| `test_quadratic_modes.py` | exact quadratic frame and precision factors, checked independently by rotating and evaluating explicit forms |
| `test_geometric_screening.py` | exact central-plane and separator counts, and residual conditional information checked through covariance conditioning |
| `test_centroid_dynamics.py` | full lag-covariance match and three-time event probabilities for the stationary centroid |
| `test_contrast_quotients.py` | exact four-cube quotient, complete bipartite resistance collisions and a periodic FCC Fourier check |
| `test_root_shells.py` | quadratic precision formula across dimensions and exact lag-two covariance leakage from one strengthened seam |
| `test_surface_duality.py` | toroidal harmonic periods and exact ranks under reciprocal and copied conductances |
| `test_constraint_screening.py` | exact FCC plane cuts, joint Gaussian hard and noisy sum conditioning, and a general weighted-graph witness |
| `test_jitterbug.py` | rigid triangles, supporting hulls, nearest-pair dimers, the sphere-contact threshold and graph construction at octahedral coalescence |
| `test_jitterbug_inference.py` | weighted precision invariants, exact coordinate projection, lag-defect controls and the hard Gaussian quotient |
| `test_readout_motion.py` | exact signed and zero moving residuals, the missed longer lag, and invariant-span controls |
| `test_pair_projection_transfer.py` | path marginals, pair balance, stationary count memory and switching pairings |
| `test_jitterbug_motion.py` | exact contraction, expansion, two holds, reversal and the six-slot covariance match |
| `test_jitterbug_projection.py` | exact finite Gaussian marginals, fair-coin repair lag defects and their common coupling |
| `test_jitterbug_repair.py` | finite-weight pair-load memory and exact averaged octahedral rates, balance and mean evolution |
| `test_controls.py` | the descent census, the Routh column in closed form, the Lyapunov pair and its determinant, the mediator threshold, the affine contrast as an exact rational, the orbits, the four-cycle trap, and the replicator potential |
| `test_geometry.py` | the twelve moves and their metric, the gauge, the exact xyz round-trip over shell sites, the shell sequence, the exact volumes, the vector equilibrium, and the subdivision identities |
| `test_geometry_guards.py` | the icosahedral adjacency matrix and every range guard |
| `test_invariants.py` | the reduced-Laplacian determinant in exact rationals, the spanning-tree number against the spectral product, the reciprocal spectrum sum, the GMRF precision and its independence pattern, Markov blankets, and the guesses the invariants reject |
| `test_network.py` | the Laplacian, distances and intersection array, exact pair resistances and their Kirchhoff index, the spectral chord comparison, the subgraph census, and isomorphism under relabelling |
| `test_lattice.py` | the cube's line graph and its isomorphism with the cuboctahedron, and the FCC site and interstice classes against a Cartesian nearest-site enumeration |
| `test_symmetry.py` | the automorphism group by exhaustive search, closure, orbit counts, the rotation/reflection split from the face orientations, eigenspace irreducibility, and the equivariance of the descent law |
| `test_solids.py` | oriented faces, the icosahedron's measured tetravolume against its closed form, its exact squared tetravolume, and rejection of an unoriented face list |
| `test_exact.py` | arithmetic and exact signs in `Q(sqrt 5)`, exact convex hulls and facet counts, the six-entry rational tetravolume table derived from vertex sets, the icosahedron's tetravolume in `sqrt 2 * Q(sqrt 5)` and its product 50 with its conjugate, and the two kissing arrangements compared exactly |
| `test_independent_routes.py` | the second route to every claim that used to be checked against itself: surface cohomology beside graph cohomology, the cuboctahedral gauge beside the breadth-first shells, the exact fixed-point set of the clipped map, the KKT minimiser beside the harmonic extension, energy minus entropy beside surprisal plus divergence, transition-level equivariance, the replicator's asymmetric negative control, and the reciprocal spectrum sum from an exact inverse |
| `test_registry.py` | the registry contract, the pairwise scopes, the selection commands, the status/kind vocabulary invariant, plus an exact-value assertion per probe |
| `test_provenance.py` | the pin file, the licence split, identifier lookup, and `match`/`moved`/`absent`/`unavailable` against a real temporary repository |
| `test_manuscript_variables.py` | every bound value, cross-checked against the function that produces it |
| `test_cli.py` | every subcommand, the JSON payloads, the exit codes, and the console-script declaration |
| `test_public_api.py` | that every exported name resolves, and that no prefix of a pinned commit appears anywhere in the package |
| `test_pre_push.py` | exact commit and Python receipt checks, destination filtering and safe hook installation |
| `test_docs.py` | current generated documents and ontology supplement, registry mentions in the main prose, working relative links, the stated test count, development and archived versions, numerical source bindings and their exact arithmetic |
| `test_manuscript.py` | the authored and generated sections the renderer discovers and the placement of the three supplements before the references, token and citation coverage, an explicit label on each top-level heading, registry table order, and correspondence between figure links and the accessibility registry when artefacts exist |
| `test_figures.py` | that every figure builder exists and is orchestrated, that a sample renders non-trivial PNGs plus a well-formed registry, and that the journal and reader figures fit within the figure height bound and name the probe values they plot (skipped without the `figures` extra) |
| `test_render_contract.py` | render diagnostics and the front matter, author attribution and ontology supplement in the tracked PDF |

The provenance test builds its own temporary repository by writing a commit
object directly with `hash-object`; it reads and writes no configured Git
identity.

## Coverage

`pyproject.toml` enforces `fail_under = 90` with branch coverage over
`src/oph_fep_synergetics`. The command above reports the current result and any
uncovered statements or branches. The local CI gate runs this command on Python 3.14.

```sh
uv lock --check
uv sync --locked --extra dev --extra figures
```

## Generated documents

```
.venv/bin/python scripts/render_docs.py
.venv/bin/python scripts/render_docs.py --check
```

`docs/CORRESPONDENCES.md`, `docs/MANUSCRIPT_VALUES.md` and `docs/CONCORDANCE.md`
are rendered from the registry, the manuscript value bindings and the text.
The value table distinguishes local measurements from archival readings by
their source. Each archival reading identifies its published preparation.
The concordance records which authored sections refer to each numbered
figure, table, equation and formal statement. Generated text does not count
towards that coverage. The figure concordance links the referring chapters
and reports the exact bound sources of values quoted in authored figure
captions. Consult `scripts/make_figures.py` for the plot data and encodings.
The ontology supplement is generated from `data/ontology_concordance.json`.
Its probe and source references are checked against the registry and source
register. `test_docs.py` checks that generated content is current. The
Jitterbug supplement, `docs/manuscript/91_supplement_jitterbug.md`, is
authored like the main chapters and is held to the same token, citation and
cross-reference checks.

The registry document rounds measured values for stable rendering across
numerical runtimes. The JSON verifier keeps the raw values and the probes keep
their original pass/fail tolerances.

## Reciprocal Seam controls

The reproducible field and observer checks use two independently generated Goldberg charts, a cuboctahedron, a bounded FCC lattice, and two joined synthetic faces. Run the following command for the six comparisons and their returned values.

```sh
oph-fep-synergetics verify --key journal-distance-closure --key fresh-pair-reader-risk \
    --key reciprocal-field-gaussian --key cuboctahedral-field-stability \
    --key bridge-reader-obstruction --key fcc-heat-mass-obstruction --json
```

The [receiver supplement](manuscript/92_supplement_records.md) cites the native detector reports. The local loop control measures a bridge flux and a separate receiver under a field perturbation.

## Live source pins

```
.venv/bin/oph-fep-synergetics sources --vault-root /path/to/vault
```

This command checks the source checkouts visible at the supplied vault root.
`test_cli.py` reads `OPH_FEP_WORKSPACE_ROOT` when set; it has no fallback to a
local vault layout, so the live test skips unless that variable is set.
A temporary-directory test independently exercises the `absent` result.

A `moved` result is reported as `moved`. It is a reading, not a failure.

## The manuscript gates

The `docxology/template` pipeline produces the PDF. Follow the build
instructions in the [README](manuscript/README.md) and install Poppler's
`pdftotext` for the render check. The suite checks the manuscript sources,
and the build also checks the generated figures, PDF and LaTeX log.

| gate | what it rejects |
| --- | --- |
| `test_every_token_resolves_to_a_bound_value` | a `{{TOKEN}}` no `BoundValue` publishes (the hydration script also exits 1) |
| `test_the_published_value_set_is_used_except_where_documented` | a bound value the prose never quotes; the documented exception set is asserted to be exact |
| `test_every_citation_resolves_and_every_entry_is_cited` | an undefined citation (also a hard render failure) and an uncited bibliography entry |
| authored numbered cross-references | missing prose references to numbered figures, tables, equations and formal statements, or references to absent labels |
| `test_every_top_level_heading_carries_a_section_label` | a heading the renderer would annotate, which it writes back into the source tree |
| `test_the_registry_table_lists_exactly_the_registered_keys` | a manuscript registry table that drifts from `analysis/registry.py` |
| `test_figure_links_match_the_accessibility_registry` | the wrong number of manuscript figure links or, after generating the figures, a missing registry entry or PNG |
| `test_figures.py` | a builder that is not orchestrated, or a registry entry without alt text |
| `test_render_contract.py` | PDF front matter, panel placement, the numbered figure and table caption inventories, registry keys, printed reference placeholders, the 0.6 in left-margin limit, and LaTeX log diagnostics |

The [tracked PDF](../output/pdf/OPH-FEP-Synergetics_combined.pdf) places the
cover on page 1, the five graphical abstract panels and their captions on
pages 2 to 6, and the contents on page 7. Page 6 is the Jitterbug poster.
Its measured left text margin is 0.500 in. The render check compares the
printed figure and table caption inventories with the manuscript and looks for every live
registry key in the extracted text. The cover is an unnumbered image.

Each figure builder writes a vector PDF for print and a PNG for HTML from the same Matplotlib figure. The tagged manuscript uses the print companion under the original accessibility label. The README chart is generated by `scripts/render_docs.py` from the journal history and reader risks.

The suite checks the tracked PDF on a fresh checkout. A local
`scripts/build.py` run also checks the LaTeX log for unresolved tokens,
overfull boxes and undefined citations or references. It matches each expected print figure against the vector files LuaTeX actually used. Rasterise the pages
that contain changed figures at page size and inspect text, markers and
legends for overlap. The figure registry binds each generated PNG to an
alternative description for the tagged PDF.

The figure-only build `.venv/bin/python scripts/make_figures.py` produces
the Jitterbug web PNG, the vector plate used on page 6 and the standalone poster at
`output/figures/OPH-FEP-Synergetics_Jitterbug_Poster.pdf`.

## Render the manuscript

The [canonical source](manuscript/README.md) lives under `docs/manuscript/`.
Use a disposable project checkout at `projects/working/OPH-FEP-Synergetics`
in [Template at commit `71637a295fbdd1dc996c330f67a230b35f719756`](https://github.com/docxology/template/tree/71637a295fbdd1dc996c330f67a230b35f719756).
The disposable checkout keeps the tracked PDF in your source checkout intact.
For the pre-CalVer build on main, use its original project revision and
[earlier Template commit](https://github.com/docxology/template/tree/87704feae0a4490ef7dad9c931d268e8c30273c2).

From the project checkout, use Python 3.14 and run:

```sh
uv sync --locked --python 3.14 --extra dev --extra figures
uv run --no-sync python scripts/render_docs.py --check
uv run --no-sync python scripts/build.py --template-root /path/to/template
```

The build computes the figures, resolves the numeric bindings, renders the
configured PDF and HTML, and runs the project PDF contract. Hydration writes
the exact formula components used by the method table to
`output/data/exact_formula_evidence.json` and the internal formal anchors to
`output/data/formal_claim_ledger.json` for Stage 04. Each ledger entry records
the declaration in its authored section. Hydration fails on unresolved
references or duplicate declarations before writing the ledger.

### Check numerical evidence

The [numerical claim ledger](../data/manuscript_claim_ledger.json) gives
source locations for mathematical constants, citation locators and page
references in the existing text. A section number identifies the cited
passage. It carries no measurement or experimental meaning.

Each entry applies only to the stated file and the SHA-256 of the trimmed
UTF-8 line. The count limits repeated uses on that line. If a line changes,
recheck the cited source, calculation or layout before updating its digest.
Run the documentation tests and repeat Stage 04. The claim ledger supplements
the formal labels and generated formula evidence. Computed quantities still
come from [bound values](MANUSCRIPT_VALUES.md).

### Validate the rendered manuscript

Prepare the Template environment first with `uv sync --locked`. The renderer needs
compatible Pandoc and pandoc-crossref, Poppler, and TeX with LuaLaTeX and
support for tagged PDFs.

Run the shared validation stage from the Template checkout:

```sh
uv run --no-sync python scripts/pipeline/stage_04_validate.py --project working/OPH-FEP-Synergetics
```

The replay labels the new render as an unreleased development draft.
It places the accessible PDF at `output/pdf/OPH-FEP-Synergetics_combined.pdf`
and the HTML at `output/web/index.html` in the disposable project. Stage 04
writes validation reports and rendered provenance under `output/reports/`.

The PDF check also verifies three page groupings from the co-author’s change notes. The carrier plate shares its page with the closing comparison, the extensions plate shares its page with its introduction, and the reader-reproduction subsection keeps its commands and provenance note together. These checks follow the text across changes in pagination.

To verify the PDF tracked by a particular Git commit, run the following from that checkout. The two SHA-256 values should agree for a checked-out, committed render. Comparing the Git blob avoids depending on a previous download or cached output.

```sh
paper=output/pdf/OPH-FEP-Synergetics_combined.pdf
git ls-files --error-unmatch -- "$paper"
git show "HEAD:$paper" | shasum -a 256
shasum -a 256 "$paper"
```

The tracked PDF is a later rebuild. Follow the [version guide](guides/versioning-and-releases.md#identify-the-paper) to extract the original bytes from Git. The version DOI identifies the v0.3.0 coauthor edition. Compare the released PDF and the Zenodo download against the digest of the tagged Git blob. [Edition DOI](https://doi.org/10.5281/zenodo.25090846) · [GitHub release](https://github.com/docxology/OPH-FEP-Synergetics/releases/tag/v0.3.0)

## Tolerances and platforms

The numerical contract behind the numbers is exactness by construction. Every counting claim
the registry calls exact is computed in Python integers and `fractions.Fraction`.
The volume table is computed in `fractions.Fraction`. The icosahedron's
tetravolume is `sqrt 2` times an exact coefficient in `Q(sqrt 5)`
(`geometry.exact.Surd5`); its squared tetravolume lies in `Q(sqrt 5)` itself.
A pass on an exact value means equality, not a tolerance. Floating-point
claims use NumPy float64 and are reported as measurements alongside the
closed form when available. Each probe sets its
own tolerance for a numerical comparison. Local CI has been verified on arm64
macOS. Last-bit floating-point values can differ across numerical libraries
without changing a probe verdict.

## The three source quantities

The `13/15` and `1/60` transition probabilities and the `35/264` port-zero
occupation from *Agreement and Surprise* are reproduced exactly. OPH states
both protocols: the one-attempt binary kernel is the Mamenas–Visser native
flight at transposition rate one half, whose test
(`model/candidate_laws/mamenas_visser/openwave/row_02/native_flight/test_native_flight.py`)
asserts the `13/15` stay, and the two-event observer is described in chapter 19
of the OPH book (`book/20-chapter-19.md`). `pr01-obstruction` enumerates the sixty draws out of
`(1, 1, 0, ..., 0)` and checks them against a seam count; `reduction-criterion`
enumerates the 264 paths and checks them against a case analysis.
[docs/SCOPE.md](SCOPE.md) states both protocols.
