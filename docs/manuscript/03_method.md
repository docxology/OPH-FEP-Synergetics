# Method: executable claims and their scope {#sec:method}

## The unit of work

Each registry entry names a mathematical object and the observation that can
decide a claim about it. For example, the pair reader returns a detector
outcome; the decision problem asks which preparation produced it. Reproducing
the detector probabilities and computing the best decision from them are
distinct checks [@sec:reciprocal-tests].

::: {#def:correspondence .definition}
A **correspondence** is a record $c = (\kappa, \rho, \sigma, \pi)$. The claim
$\kappa$ states the identification, obstruction or complementarity. The scope
$\rho$ names the programmes it relates, one of `oph-fep`, `fep-synergetics`,
`synergetics-oph` or `three-way`. The status $\sigma$ describes the claim's
domain or outcome. The executable probe $\pi$ computes named values and a
pass verdict from the checks specified for that entry.
:::

The registry records the kind of each claim as `isomorphism`, `disagreement`
or `complementarity`. The prose calls the first two kinds identifications and
obstructions, because a registered isomorphism is an identity between two
readings of one finite object and need not be a structure-preserving
bijection.

The same carrier supports comparisons in different scopes. Its icosahedral
symmetry connects OPH and Synergetics, while the conditional independence of
its Gaussian precision connects OPH and the FEP. Use
`oph-fep-synergetics verify --pair synergetics-oph` to select one scope, or
`oph-fep-synergetics verify --kind disagreement` to select the obstructions.

Named values let readers inspect the evidence behind a verdict and identify
which result moved when an implementation changes. The proof or derivation in
the text states the mathematical domain. The probe tests specific instances or
exhausts a declared finite domain. A passing obstruction probe reproduces the
counterexample to an identification. [@tbl:status] defines the four statuses.

| Status | Meaning |
|:-------|:--------|
| `exact` | the probe decides the claim on the declared finite object |
| `exact-on-domain` | the probe supports the identity on the explicitly named domain |
| `obstructed` | the probe exhibits the failure described by the claim |
| `not-reproduced` | the source states a result whose derivation this package has yet to reproduce |

: The status vocabulary. It is closed: a new status requires a new definition.
{#tbl:status}

## From a verdict to its evidence

A pass has a claim-specific meaning. For `journal-distance-closure`, it means
that the journal's origin set at each tested home and version matched an
independent shortest-path calculation. For `bridge-reader-obstruction`, the
predicted observation is a *failure to distinguish*: the two distant traces
coincide, the local flux changes, and a perturbation on a face incident to the
receiver produces a response. Those controls identify what the distant trace
can tell an observer [@sec:reciprocal-tests; @sec:post-release].

The same care applies to fixed points. A calculation can locate an equilibrium
whose trajectory from a specified initial condition never reaches it
[@prop:existence]. Consult the named values for the measured trajectory and
the stated update schedule before using the fixed point as a prediction.

## Reading a source without copying it

The three source programs are read at pinned commits, and the pins are data, not
prose: `data/sources.json` records the commit, the branch, the licence terms and,
for each borrowed identifier, the file, the line range and the symbol. The
command `oph-fep-synergetics sources --vault-root <root>` re-reads the live
checkouts and reports `match`, `moved`, `absent` or `unavailable` for each pin.

OPH applies different licences to different material. Its software, including
the Lean development and model code, is Apache-2.0. Its papers, book,
documentation, figures, data and ledgers are CC BY-NC-SA 4.0 [@oph]. This
package reimplements the software behaviour with attribution. It derives the
carrier adjacency from the vertex triples in OPH's software and checks the
resulting triangles against those triples and the resulting seams against OPH's
own seam list. The computations use the package's
own code and inputs.

FEP_Formal is CC BY 4.0 and is cited by DOI and by topic identifier
[@fepformal]. The catalogue is read through its machine-readable metadata
(`config/catalogue_metadata.yaml`), which is the schema-2 roster sealed at
`fep-001` through `fep-{{FEP_FORMAL_TOPICS}}`; the generated projection
`config/topics.yaml` is never authored or edited, because FEP_Formal declares it
a projection and regenerates it. A topic is cited by its review record in
`config/theorem_maturity.yaml`, which names the Lean theorem, its assumptions and
its disposition. Most cited topics are finite-state or scalar statements, so they
ground the FEP reading of a Gaussian probe without proving it, and the topics
recorded as conditional proxies are cited as such.

QuadMath is Apache-2.0 [@quadmath]. The constants this package needs are
reimplemented and the source is cited by symbol: the neighbour moves, the
embedding, the shell formula, the cumulative count and the tetravolume
convention. QuadMath's Lean enumeration checks the shell count on the first
shells and proves no general count, so the general formula rests on the FCC
coordination sequence [@conway1997lowdim] and on this package's own
enumeration. This paper quotes no QuadMath prose.

The provenance record identifies the OPH software containing the oriented face
list and the QuadMath revision examined for the lattice derivations. The
recorded revision gives readers the version to consult if a later checkout
moves. See `docs/PROVENANCE.md`.

## Finding a claim in the register

Use [@fig:scope-matrix] to select a pair of programmes and [@fig:ga-triangle]
for examples. Each row of the matrix counts the same claims twice, once by
kind and once by evidence status. The individual keys in [@tbl:registry] follow
the executable registry's order. Search for a key to find its row, then run
the same key as shown in [@sec:reproducibility].

By scope, {{REGISTRY_OPH_FEP}} claims relate OPH to the FEP,
{{REGISTRY_SYNERGETICS_OPH}} relate Synergetics to OPH,
{{REGISTRY_FEP_SYNERGETICS}} relate the FEP to Synergetics and
{{REGISTRY_THREE_WAY}} involve all three. The {{JITTERBUG_REGISTRY_ENTRIES}}
entries with keys beginning `jitterbug-` have their own statements and
proofs in [@sec:jitterbug].

![Within each scope, the kind counts and the status counts partition the same set of claims. Each row aligns counts by claim kind with
counts by evidence status and a shared scope total, and a final row gives the
registry totals. The matrix labels zeros explicitly and reads from the executable
registry.](../../output/figures/fig_scope_matrix.png){#fig:scope-matrix width=100%}

| Key | Kind | Status | Pair | What it tests |
|:-----------------------------------|:----------------|:-------------------|:-----------------|:-------------------------------|
| `carrier-port-chart` | isomorphism | `exact` | `synergetics-oph` | the triangles of the derived graph reproduce the vertex sets of the oriented faces, and its seams reproduce OPH's seam list |
| `spectral-gap` | isomorphism | `exact` | `oph-fep` | one matrix read two ways (mean-repair generator and precision): $\lambda_1 = 5-\sqrt{5}$, normalised gap $(5-\sqrt{5})/60$ |
| `shell-counts` | isomorphism | `exact` | `oph-fep` | the total-two load shell and its binary sub-shell, enumerated and checked against closed forms — the finite domain both oph-fep readings evaluate on |
| `native-repair-law` | isomorphism | `exact` | `oph-fep` | OPH's native seam event reimplemented by two routes, with its closed-form energy drop |
| `variational-equivalence` | isomorphism | `exact-on-domain` | `oph-fep` | harmonic extension, constrained (KKT) minimiser and perception flow coincide; free energy at the posterior equals the surprisal |
| `free-energy-dictionary` | isomorphism | `exact-on-domain` | `oph-fep` | Gaussian carrier prior gives normalised surprisal, and the residual quadratic equals the KL between posteriors |
| `sheaf-agreement` | isomorphism | `exact` | `oph-fep` | the cellular sheaf Laplacian is the carrier Laplacian |
| `certificate-species` | isomorphism | `exact` | `oph-fep` | the certificate species of the shell and its spectral gap |
| `tree-number` | isomorphism | `exact` | `oph-fep` | one determinant, two readings: {{CARRIER_TREE_NUMBER}} counts spanning trees and supplies the determinant factor in the grounded Gaussian interface integral |
| `gmrf-independence` | isomorphism | `exact` | `oph-fep` | off-diagonal entries of the proper precision give dependence on seams and blanket size {{GMRF_BLANKET_SIZE}}; centred intrinsic variance {{GMRF_MARGINAL_VARIANCE}} |
| `sheaf-cohomology` | isomorphism | `exact` | `oph-fep` | patch agreement is the global-section condition: $\dim H^0 = {{SHEAF_H0}}$, $\dim H^1 = {{SHEAF_H1}}$ on the graph; with the faces, Betti numbers {{SHEAF_SURFACE_BETTI}} |
| `icosahedral-symmetry` | isomorphism | `exact` | `synergetics-oph` | order {{SYMMETRY_GROUP_ORDER}}, transitive on ports, seams and faces, with {{SYMMETRY_ROTATIONS}} rotations and {{SYMMETRY_REFLECTIONS}} orientation-reversing symmetries |
| `eigenspace-irreducibility` | isomorphism | `exact` | `synergetics-oph` | the eigenspaces are the group's non-trivial real irreducibles: dimensions {{SYMMETRY_EIGENSPACE_DIMENSIONS}} forced by the group and established by the commutant test |
| `law-equivariance` | isomorphism | `exact` | `synergetics-oph` | every transition commutes with every automorphism; {{SYMMETRY_ORBITS}} orbits, {{SYMMETRY_OUTCOME_MULTISETS}} outcome multisets |
| `kl-lattice-metric` | isomorphism | `exact` | `fep-synergetics` | at unit covariance, the divergence of a neighbour displacement is four nats and a displacement of squared norm $8k^2$ gives $4k^2$ |
| `pr01-obstruction` | disagreement | `obstructed` | `oph-fep` | ungated repair does not terminate; the gate can give different normal forms |
| `free-energy-name-collision` | disagreement | `obstructed` | `oph-fep` | equal record marginals can carry different interior posterior responses |
| `mediator-obstruction` | disagreement | `obstructed` | `oph-fep` | pairwise boundary reduction needs a threshold |
| `stationary-blanket` | disagreement | `obstructed` | `oph-fep` | a stationary blanket can coexist with direct exterior-to-interior drift |
| `solenoidal-freedom` | disagreement | `obstructed` | `oph-fep` | stationary blankets leave entropy production free |
| `d-stability` | disagreement | `obstructed` | `oph-fep` | stability is not generic in the coupling |
| `schedule-path` | disagreement | `obstructed` | `oph-fep` | iteration schedules are not interchangeable |
| `reduction-criterion` | disagreement | `obstructed` | `oph-fep` | competing reduction criteria disagree |
| `existence-without-reachability` | disagreement | `obstructed` | `oph-fep` | existence of an equilibrium does not imply reachability |
| `directed-gradient` | disagreement | `obstructed` | `oph-fep` | direct and adjoint gradients differ |
| `four-cycle-local-minimum` | disagreement | `obstructed` | `oph-fep` | the four-cycle has spurious local minima |
| `cuboctahedron-vs-icosahedron` | disagreement | `obstructed` | `synergetics-oph` | twelve vertices is not one solid: tetravolume {{CUBOCTAHEDRON_TETRAVOLUME}} against ${{ICOSAHEDRON_TETRAVOLUME}}\ldots$ |
| `shell-vs-free-energy` | disagreement | `obstructed` | `fep-synergetics` | the coordination shell (a polyhedral norm) and the divergence (a Euclidean one) determine neither each other; levels {{SHELL_SHARED_FREE_ENERGY_LEVELS}} are shared |
| `quadray-ivm` | complementarity | `exact` | `synergetics-oph` | exact tetravolumes from vertex sets and tetrahedral and octahedral FCC hole classes from quadray residues |
| `equilibrium-propagation` | complementarity | `exact` | `oph-fep` | the free-minus-nudged contrast matches its closed form and tends to the loss gradient as the nudge vanishes |
| `replicator-potential` | complementarity | `exact` | `oph-fep` | symmetric payoffs give a Shahshahani gradient of half the mean payoff; the tested asymmetric payoff breaks that identity |
| `kissing-twelve` | complementarity | `exact` | `synergetics-oph` | both twelve-around-one arrangements attain the kissing number, with outer contacts in the cuboctahedron and gaps in the icosahedron |
| `icosahedron-tetravolume` | complementarity | `exact` | `synergetics-oph` | the carrier's solid is ${{ICOSAHEDRON_TETRAVOLUME}}\ldots$, squared exactly $175 + 75\sqrt{5}$ |
| `packing-density` | complementarity | `exact` | `synergetics-oph` | Voronoi cell ${{VORONOI_VERTICES}}/{{VORONOI_FACES}}/{{VORONOI_EDGES}}$, tetravolume six, density $\pi/(3\sqrt{2})$ |
| `tetravolume-arithmetic` | complementarity | `exact` | `three-way` | integer nats, a surd gap, and an integral table beside a non-integral carrier |
| `effective-resistance` | complementarity | `exact` | `oph-fep` | effective resistance {{RESISTANCE_ADJACENT}}, {{RESISTANCE_DISTANCE_TWO}}, {{RESISTANCE_ANTIPODAL}} by distance class, Kirchhoff index {{RESISTANCE_KIRCHHOFF_INDEX}} twice over |
| `two-record-resistance` | isomorphism | `exact` | `oph-fep` | the inverse effective resistance sets the Schur energy of a pair's record contrast |
| `vertex-shells` | disagreement | `obstructed` | `synergetics-oph` | shells {{CARRIER_SHELL_SIZES}} against the lattice's {{LATTICE_SHELL_SIZES}}; intersection array {{CARRIER_INTERSECTION_ARRAY}} |
| `subgraph-census` | isomorphism | `exact` | `synergetics-oph` | {{CARRIER_TRIANGLES}} triangles, {{CARRIER_PENTAGONS}} induced five-cycles, {{CARRIER_PERFECT_MATCHINGS}} perfect matchings and {{CARRIER_HAMILTONIAN_CYCLES}} Hamiltonian cycles |
| `angle-defect` | isomorphism | `exact` | `synergetics-oph` | OPH's derived chart is the icosahedron's triangulation, so the angular-defect accounting applies unchanged: $\pi/3$ at each port, $4\pi$ in total, which is $2\pi\chi$ |
| `twelve-around-one-families` | disagreement | `obstructed` | `synergetics-oph` | the phrase covers solids with {{CARRIER_TREE_NUMBER}} and ${{CUBOCTAHEDRON_SPANNING_TREES}} = {{CUBOCTAHEDRON_SPANNING_TREES_ROOT}}^2$ spanning trees |
| `dual-cells` | complementarity | `exact` | `synergetics-oph` | the cell and the cuboctahedron, ${{VORONOI_VERTICES}}/{{VORONOI_FACES}}/{{VORONOI_EDGES}}$ against ${{CUBOCTAHEDRON_VERTICES}}/{{CUBOCTAHEDRON_FACES}}/{{CUBOCTAHEDRON_EDGES}}$, volumes {{PACKING_CELL_TETRAVOLUME}} and {{CUBOCTAHEDRON_TETRAVOLUME}} |
| `conjugation-norm` | complementarity | `exact` | `three-way` | conjugation fixes the integer counts and moves the volume, whose norm is {{TETRAVOLUME_GALOIS_NORM}} |
| `repair-is-conditioning` | isomorphism | `exact-on-domain` | `oph-fep` | binary repair conditions the uniform binary reference and minimises free energy over the fibre. Conditioning the uniform total-two reference fails in {{CONDITIONING_OFF_SHELL_FAILURES}} doubled-state/seam cases |
| `binary-conditional-variance` | isomorphism | `exact-on-domain` | `oph-fep` | the binary repair Dirichlet form equals mean conditional variance over seam records |
| `carrier-spectral-chords` | isomorphism | `exact` | `fep-synergetics` | squared chords equal {{CHORD_VARIANCE_FACTOR}} times the lowest-mode contrast variance, with different embedding ranks for the full variance and the chords |
| `repair-first-entry` | isomorphism | `exact-on-domain` | `oph-fep` | doubled starts have a geometric first binary entry, with hazard {{ENTRY_HAZARD}}. Entry and stationarity have the same one-port marginals |
| `repair-distance-lumping` | isomorphism | `exact-on-domain` | `oph-fep` | graph distance gives an exact Markov chain with class sizes {{DISTANCE_CLASS_SIZES}} |
| `grounded-forest-precision` | isomorphism | `exact-on-domain` | `oph-fep` | grounded precision determinants count rooted forests and agree with contrast covariance minors on all record pairs and triples |
| `greedy-record-placement` | disagreement | `obstructed` | `oph-fep` | the best record pair cannot extend to a best triple under the conditional entropy criterion |
| `planar-dual-covariance` | isomorphism | `exact-on-domain` | `three-way` | matched primal and dual Gaussian edge covariances sum to the identity on both dual pairs |
| `cuboctahedral-spectral-chords` | isomorphism | `exact-on-domain` | `fep-synergetics` | on the FCC shell, squared chords equal {{FCC_CHORD_FACTOR}} times the lowest-mode contribution |
| `cuboctahedral-distance-split` | disagreement | `obstructed` | `fep-synergetics` | two pair types at the same graph distance have different full Gaussian contrast variances |
| `repair-contrast-quotient` | isomorphism | `exact-on-domain` | `three-way` | Gaussian contrast classes give an exact binary repair quotient on both shells |
| `repair-distance-counterexample` | disagreement | `obstructed` | `three-way` | merging the FCC middle classes leaves different transition rates for the same distance record |
| `reciprocal-dual-weights` | isomorphism | `exact-on-domain` | `three-way` | weighted dual projectors sum to identity at constant matched weight product |
| `copied-dual-weight-obstruction` | disagreement | `obstructed` | `three-way` | copying a nonuniform conductance pattern onto a dual breaks complementarity |
| `quadratic-even-field` | isomorphism | `exact-on-domain` | `three-way` | trace-free quadratics parameterise centred even fields |
| `quadratic-isotropy-obstruction` | disagreement | `obstructed` | `three-way` | equal linear isotropy leaves different quadratic variances on the FCC shell |
| `central-plane-screening` | disagreement | `obstructed` | `three-way` | cuboctahedral equators can screen while icosahedral equators leave dependence |
| `repair-centroid-memory` | disagreement | `obstructed` | `three-way` | matching Gaussian lag covariances leaves non-Markov centroid probabilities |
| `distance-regular-repair` | isomorphism | `exact-on-domain` | `three-way` | distance-regular graphs give the exact binary distance quotient, with variance as an equivalent record |
| `bipartite-contrast-collision` | disagreement | `obstructed` | `three-way` | equal resistance on a complete bipartite family can hide different one-step repair rates |
| `periodic-fcc-contrast-collision` | disagreement | `obstructed` | `three-way` | resistance, distance and common-neighbour counts fail to determine a repair quotient on a regular FCC graph |
| `linear-lag-closure` | isomorphism | `exact-on-domain` | `three-way` | invariance of the linear observation space is necessary and sufficient for Gaussian Markov covariance closure |
| `single-seam-lag-obstruction` | disagreement | `obstructed` | `three-way` | changing a single seam weight on the twenty-four-cell yields a rank-one lag-two defect |
| `surface-harmonic-covariance` | isomorphism | `exact-on-domain` | `three-way` | reciprocal edge weights leave a harmonic projector of rank twice the genus |
| `copied-surface-weight-obstruction` | disagreement | `obstructed` | `three-way` | copied weights can preserve the torus trace and break positivity |
| `root-shell-quadratic-precision` | isomorphism | `exact-on-domain` | `three-way` | the quadratic covariance is isotropic only in the four-dimensional member of the root-shell family |
| `fcc-plane-screen-transfer` | isomorphism | `exact-on-domain` | `three-way` | parity gives separating planes on FCC boundaries at all frequencies |
| `centered-gaussian-screen-obstruction` | disagreement | `obstructed` | `three-way` | conditioning on a total-field sum couples the strict sides of a seam cut |
| `jitterbug-rigid-motion` | isomorphism | `exact-on-domain` | `synergetics-oph` | fixed bars carry the cuboctahedral joints through the regular carrier hull |
| `jitterbug-graph-obstruction` | disagreement | `obstructed` | `synergetics-oph` | the icosahedral hull adds geometric seams to the fixed linkage |
| `jitterbug-weighted-precision` | isomorphism | `exact-on-domain` | `three-way` | weighting the short diagonals yields an exact Gaussian determinant and contrast family |
| `jitterbug-coordinate-closure` | isomorphism | `exact-on-domain` | `three-way` | a unique matching conductance preserves the coordinate modes at each fixed pose |
| `jitterbug-nearest-only-obstruction` | disagreement | `obstructed` | `three-way` | shortest-edge repair splits into dimers. Coalescence and graph construction depend on their order |
| `jitterbug-weight-policy-obstruction` | disagreement | `obstructed` | `three-way` | unit hull and inverse-square weights can each break Gaussian lag closure |
| `jitterbug-octahedral-gaussian-limit` | isomorphism | `exact-on-domain` | `three-way` | hard Gaussian equality within pairs adds the parallel bars in the octahedral precision |
| `jitterbug-pair-load-memory` | disagreement | `obstructed` | `three-way` | pair totals retain memory under stationary repair at finite matching weight |
| `jitterbug-averaged-repair-limit` | isomorphism | `exact-on-domain` | `three-way` | rapid within-pair repair yields a two-capacity octahedral generator on the accelerated clock |
| `jitterbug-moving-closure-obstruction` | disagreement | `obstructed` | `three-way` | posewise tuning leaves a signed covariance residual when the observation moves |
| `jitterbug-augmented-lag-realization` | isomorphism | `exact-on-domain` | `three-way` | six invariant slots realise the lag covariances under an arbitrary weight schedule |
| `jitterbug-pair-projection-defect` | disagreement | `obstructed` | `three-way` | finite pair means have a positive precision entry and pair totals have a lag-two defect |
| `moving-readout-history` | isomorphism | `exact-on-domain` | `three-way` | transported hidden components test each moving Gaussian covariance split |
| `consecutive-readout-obstruction` | disagreement | `obstructed` | `three-way` | consecutive covariance checks can miss an endpoint residual |
| `balanced-pair-transfer` | isomorphism | `exact-on-domain` | `three-way` | external equitability preserves marginal precision and linear lags |
| `pair-precision-sign-obstruction` | disagreement | `obstructed` | `three-way` | a site Laplacian can coexist with a lag defect on paired paths |
| `pair-count-lumpability-obstruction` | disagreement | `obstructed` | `three-way` | pair counts at interior loads require uniform cross-pair weights |
| `switching-pair-obstruction` | disagreement | `obstructed` | `three-way` | changing valid pair partitions can introduce memory |
| `comparison-native-kernel` | isomorphism | `exact-on-domain` | `oph-fep` | native repair on the binary two-load shell is the averaged sharp SWAP comparison, entry by entry |
| `contrast-write-classical-reduction` | isomorphism | `exact-on-domain` | `oph-fep` | tracing the contrast write over its memory leaves native repair, and coherence only within one signed contrast |
| `free-exchange-load-energy` | disagreement | `obstructed` | `oph-fep` | the free exchange conserves the load energy that native repair lowers on {{CANDIDATE_STRICT_BRANCHES}} branches |
| `exchange-laplacian-roles` | complementarity | `exact` | `three-way` | one Laplacian is the free Hamiltonian, the mean repair operator and the interface precision |
| `commuting-moves-obstruction` | disagreement | `obstructed` | `oph-fep` | {{CANDIDATE_GATED_NONCOMMUTING}} of {{CANDIDATE_GATED_PAIRS}} gated enabled pairs fail the commuting-moves hypothesis |
| `sector-service-freeze` | disagreement | `obstructed` | `oph-fep` | the Mamenas–Visser seam service preserves sector probabilities when outcomes are averaged, so opposite sectors stay opposite; recorded outcomes can still update beliefs |
| `bare-hopping-first-read` | isomorphism | `exact` | `synergetics-oph` | a rational Taylor enclosure bounds the first read before rounding; the result agrees with OPH's {{CANDIDATE_BARE_HOPPING_PUBLISHED}} to its printed precision |
| `cage-flat-band-clock` | isomorphism | `exact` | `three-way` | the cage rings span a flat band, and the clock swings at {{CANDIDATE_CAGE_CLOCK}} |
| `comparison-green-coulomb` | isomorphism | `exact` | `oph-fep` | the centred Gaussian covariance is the comparison Green number at each graph distance |
| `federation-geodesic-dual` | isomorphism | `exact` | `synergetics-oph` | the federation cell graphs are Goldberg duals with {{FEDERATION_FACES}} faces |
| `federation-cell-blanket` | isomorphism | `exact` | `three-way` | a cell's Markov blanket is its {{FEDERATION_BLANKET_SIZE}} external partner ports |
| `federation-dual-tree-number` | isomorphism | `exact` | `three-way` | each cell graph and its geodesic triangulation share a spanning-tree number and hence a grounded determinant, but not a full Gaussian normaliser |
| `gateway-labelling-obstruction` | disagreement | `obstructed` | `three-way` | two gateway rules with one cell graph give different Gaussian normalisers |
| `federation-seam-orbits` | disagreement | `obstructed` | `synergetics-oph` | federation seams are not one symmetry orbit, so equal-seam selection needs a reference |
| `journal-distance-closure` | isomorphism | `exact-on-domain` | `synergetics-oph` | journal arrival versions equal geodesic distances on the enrolled graph |
| `fresh-pair-reader-risk` | complementarity | `exact-on-domain` | `oph-fep` | link and phase readings induce different optimal decision risks |
| `reciprocal-field-gaussian` | complementarity | `exact-on-domain` | `three-way` | the field step preserves its centred Gaussian on the tested trivalent charts |
| `cuboctahedral-field-stability` | disagreement | `obstructed` | `three-way` | an alternating cuboctahedral face mode grows inside the trivalent stability interval |
| `bridge-reader-obstruction` | disagreement | `obstructed` | `three-way` | a bridge perturbation changes its local record while the distant receiver is blind |
| `fcc-heat-mass-obstruction` | disagreement | `obstructed` | `three-way` | conservative heat matches native repair, while symmetric normalization changes total mass |

: The {{REGISTRY_ENTRIES}} correspondences, in registry order:
{{REGISTRY_ISOMORPHISMS}} isomorphisms, {{REGISTRY_DISAGREEMENTS}}
disagreements and {{REGISTRY_COMPLEMENTARITIES}} complementarities, scoped
`oph-fep` {{REGISTRY_OPH_FEP}}, `synergetics-oph`
{{REGISTRY_SYNERGETICS_OPH}}, `fep-synergetics`
{{REGISTRY_FEP_SYNERGETICS}}, `three-way` {{REGISTRY_THREE_WAY}}. Every row is
executed by `oph-fep-synergetics verify`.
{#tbl:registry}
