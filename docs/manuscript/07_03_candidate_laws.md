# Candidate laws and federations of the executable model {#sec:candidate-laws}

OPH's executable model fixes one cell and three federations, and lets
several candidate laws act on them [@oph]. The cell is the carrier of
[@sec:framework] with the same thirty seams, now listed in OPH's own
labelling. The federations have {{FEDERATION_CELLS}} cells. This chapter
registers the parts of that model whose one-cell generators or federation
structure are finite and exactly computable. [@tbl:candidate-coverage]
lists the ten registered candidates and how each enters the registry.
The implementations below use independently generated inputs. OPH's candidate
register designates Reciprocal Seam as main and retains contrast memory as the
reference for shared seam dynamics. OpenWave's official Interval Echo model pin
and OPH's local assessment of Reciprocal Seam describe different review stages
[@ophrelease; @openwavecriteria].
[@tbl:ontology-candidate-laws] compares the terms the chapter uses.

| Candidate | OPH role | Finite object used here | Registry entries |
|:--------------------------|:--------------|:--------------------------------------|:---------------------------------|
| Interval Echo | experimental | the free exchange it inherits from contrast memory | `free-exchange-load-energy`, `exchange-laplacian-roles` |
| Contrast memory | reference | the seam write, the free exchange and the pair sector | `contrast-write-classical-reduction`, `free-exchange-load-energy` |
| Frame transport | experimental | none: its turn service acts on loads shared by two cells of a federation | none |
| Interval Echo with partition repair | experimental | none: its repair acts on surveyed regions of a federation | none |
| Interval Echo with published records | experimental | none: its archive and spherical material are supplied services | none |
| Mamenas–Visser law | experimental | the seam service and the comparison lemmas | `sector-service-freeze`, `comparison-native-kernel`, `comparison-green-coulomb` |
| Bare hopping | control | the pair sector at zero agreement energy | `bare-hopping-first-read` |
| Private record walk | experimental | none: its sign aperture is defined on the smallest federation | none |
| Reciprocal Seam | main | journal exchange, the field step, pair readers | [@sec:reciprocal-tests] |
| Scalar channel | second | the seam–wedge law and its cages | `cage-flat-band-clock` |

: The candidate laws in OPH's register and the finite objects this package
takes from each. The federation entries `federation-geodesic-dual`,
`federation-cell-blanket`, `federation-dual-tree-number`,
`gateway-labelling-obstruction` and `federation-seam-orbits` apply to every
law that runs on a federation, and `commuting-moves-obstruction` tests a
hypothesis of OPH's Lean confluence theorem on the moves of native repair.
{#tbl:candidate-coverage}

## Reciprocal Seam journals, fields and readers {#sec:reciprocal-tests}

**Which records arrive?** For `journal-distance-closure`, every enrolled origin
starts with a private reading. A home admits records from its neighbours'
preceding versions in local side order. Induction gives an interpretation of
each version: its origins are exactly the graph-distance ball of that radius.
The first empty comparison seals that home's journal after it has learned
its component. We independently compute shortest distances and the available
first-arrival sides, including ties.
On the smaller and larger Goldberg duals the journals seal at versions
{{RECIPROCAL_SMALL_SEAL}} and {{RECIPROCAL_LARGE_SEAL}}. Reversing the dispatch
order gives the same journals. An isolated home seals with only its own
reading. These statements concern the exchange of existing records; the
material-repair confluence questions in [@sec:pr01] concern a different update.

**Which reader identifies the preparation?** In `fresh-pair-reader-risk`,
the source prepares either a pure equal superposition or the mixture obtained
by discarding its off-diagonal entries. The link reader measures in the link
basis. Both preparations give it the same distribution. The phase reader
projects onto the prepared superposition: its positive outcome is certain
for the coherent pair and occurs half the time for the mixture.

Let $p$ be the prior probability of the coherent preparation and assign unit
loss to a wrong label. For each outcome $y$, choosing the label with larger
joint probability incurs the smaller of the two joint masses. Summing those
minima gives $R_{\rm link}(p)=\min\{p,1-p\}$ and
$R_{\rm phase}(p)=\min\{p,(1-p)/2\}$. The link reader always guesses the more probable
preparation and switches its guess at equal odds. The preferred guess after
a positive phase reading changes at
$p={{RECIPROCAL_PHASE_THRESHOLD}}$. At or below that prior the mixture is
a minimum-error guess on both phase outcomes. Above the threshold, a
positive phase reading favours the coherent preparation and a negative
reading selects the mixture. The phase reader has strictly lower risk when
$p>{{RECIPROCAL_PHASE_THRESHOLD}}$ and $p<1$. At certainty both readers
have zero error [@fig:reciprocal-readers].

At equal prior odds, the link and phase risks are {{RECIPROCAL_LINK_RISK}}
and {{RECIPROCAL_PHASE_RISK}}. A positive phase reading gives posterior
probability {{RECIPROCAL_PHASE_POSTERIOR}} for the coherent preparation.
The probe checks the decision by enumerating deterministic rules. It also
constructs a common way to obtain the link outcomes from the phase outcomes:
discard the observation and toss a fair coin. Reversing that construction
would require one postprocessor to turn identical link distributions into
distinct phase distributions [@fepformal; @ophrelease].

![The link and phase readers see the same pair through different measurements. A gives the positive-outcome probability conditional on each preparation. B gives minimum classification error as the coherent prior varies. Both readers give the same error from zero through {{RECIPROCAL_PHASE_THRESHOLD}}, where the phase decision changes. The marked equal-prior errors are {{RECIPROCAL_LINK_RISK}} for link and {{RECIPROCAL_PHASE_RISK}} for phase.](../../output/figures/fig_reciprocal_readers.png){#fig:reciprocal-readers width=95%}

**Which energy is conserved?** On an oriented Goldberg chart let $C$ be the
seam-by-face incidence, $D$ the vertex-by-seam boundary and $A$ the diagonal
matrix of face areas in the declared corner units. Then $DC=0$.
The two shears first update the face field $B'=B-h A^{-1} C^\top E$ and then
the seam field $E'=E+h C B'$. The declared step is {{RECIPROCAL_FIELD_STEP}}.
For the unsigned vertex-face incidence $T$, the identity
$18A-2C^\top C=T^\top T$ bounds the largest area-normalized eigenvalue by nine.
The modified energy $E^\top E+B^\top A B-h E^\top C B$ is therefore positive
at the declared step.
The probe `reciprocal-field-gaussian` checks the trivalent owner-face Gram
identity, preservation of divergence and of the modified quadratic energy.
If $H$ is the positive precision of that energy and $S$ the field step,
$S^\top H S=H$ implies $S H^{-1} S^\top=H^{-1}$. The centred Gaussian with covariance
$H^{-1}$ therefore remains invariant. A unit seam displacement gives
divergence {{RECIPROCAL_DISPLACED_KL}} nats to that invariant Gaussian both
before and after transport. A separate covariance pushforward checks this
consequence numerically. The conservation result depends on the face areas
and chosen step [@ophrelease].

The cuboctahedron tests the geometric assumption in
`cuboctahedral-field-stability`. Its triangles and squares form the two
classes of the dual graph. Alternating face amplitudes give the
area-normalized eigenvalue {{RECIPROCAL_FACE_EIGENVALUE}}. At step
{{RECIPROCAL_CONTROL_STEP}} the restricted update has unit determinant and
trace {{RECIPROCAL_MODE_TRACE}}. A real multiplier has magnitude greater
than one. The trivalent estimate therefore cannot certify stability or a
positive Gaussian precision on this chart.

**Which lattice update transports probability?** In
`fcc-heat-mass-obstruction` we put a marker at the centre of the finite FCC
ball with {{RECIPROCAL_FCC_SITES}} sites and {{RECIPROCAL_FCC_SEAMS}} seams.
Enumeration of every seam and both fair outcomes gives the conservative
heat matrix at coupling {{RECIPROCAL_HEAT_ALPHA}}. Its columns sum to one and
the uniform law is stationary. Symmetric degree normalization sends the
same unit central load to total mass {{RECIPROCAL_SYMMETRIC_MASS}}. Both
updates agree on a regular shell with coupling scaled to that graph's seam
count. Unequal vertex degrees explain the discrepancy [@quadmath].

The later bridge experiment changes the preparation and the observation site.
[@sec:post-release] gives the separate source reading and its controls.

## Native repair is the averaged SWAP comparison {#sec:comparison-kernel}

::: {#prop:comparison-kernel .proposition}
On the binary two-load shell, native repair, the native seam event at one uniformly
drawn seam with a fair coin, has the kernel $K=\lvert E\rvert^{-1}\sum_e\tfrac12(I+S_e)$, where
$S_e$ exchanges the loads at the two ends of $e$. All
{{CANDIDATE_KERNEL_ENTRIES}} entries agree. The kernel is symmetric and
doubly stochastic. It keeps an adjacent pair with probability
{{CANDIDATE_STAY_ADJACENT}}, keeps a separated pair with probability
{{CANDIDATE_STAY_SEPARATED}}, and moves to each reachable pair with
probability {{CANDIDATE_MOVE_PROBABILITY}}. On one load the same draw has
mean operator $I-L/(2\lvert E\rvert)$, with eigenvalue multiplicities
{{CANDIDATE_ONE_LOAD_MULTIPLICITIES}} in the order of [@prop:spectrum].
:::

A seam with one occupied end moves the unit on one coin and keeps it on the
other. A seam with zero or two units leaves the configuration alone. The
fair draw is therefore the lazy interchange on each seam. This is OPH's
Mamenas–Visser comparison lemma read on classical states: the two sharp
SWAP branches $(1\pm S)/2$ average an input $X$ to $\tfrac12(X+SXS)$
[@oph]. The `comparison-native-kernel` probe builds the native side from
the native seam event and the comparison side from port permutations alone. It
checks the one-load spectrum by exact nullities over $\mathbb{Q}(\sqrt5)$
and separately with a floating-point eigensolver. On the
{{CANDIDATE_DOUBLED_ROWS}} doubled configurations native repair splits the
double and an exchange cannot, so the identification holds on the binary
shell only. The FEP reading is the one of [@prop:conditioning]: the uniform
binary reference is stationary, and each draw resamples within the fibre
of its seam record.

## The contrast write records a prediction error {#sec:contrast-write}

OPH's reference law, contrast memory, stores loads in $\{0,1,2\}$ on the
ports and an eleven-state memory on each seam. Its write is the isometry
$W\lvert a,b\rangle=2^{-1/2}\sum_c\lvert c,a-b\rangle\lvert y_c\rangle$,
where $y_c$ is the outcome of the native seam event for coin $c$ [@oph].

::: {#prop:contrast-write .proposition}
Let $K_\ell=(\langle\ell\rvert\otimes I)W$ for the memory labels $\ell$.
The channel $\rho\mapsto\sum_\ell K_\ell\rho K_\ell^{\dagger}$ maps each
diagonal two-port input to the distribution of native repair on that seam. It maps
$\lvert x\rangle\langle x'\rvert$ to zero unless the load pairs $x$ and $x'$
have the same signed contrast.
:::

The `contrast-write-classical-reduction` probe finds
{{CANDIDATE_KRAUS_NONZERO}} nonzero Kraus operators. All
{{CANDIDATE_WRITE_BASIS_MATCHES}} basis inputs and all
{{CANDIDATE_WRITE_STATE_SEAM_PAIRS}} state–seam pairs of the total-two
shell agree with this package's native repair. Of the
{{CANDIDATE_INPUT_COHERENCES}} input coherences,
{{CANDIDATE_SURVIVING_COHERENCES}} survive, exactly those between load pairs
of equal contrast. [@prop:contrast-write] is the classical shadow of the
reference law: once the record is marginalised, native repair remains. The
FEP reading treats the signed contrast as the seam's prediction error. The
memory keeps that error, and coherence survives only within one value of
it.

## The free exchange conserves the load energy {#sec:free-exchange}

Contrast memory, Interval Echo and the bare-hopping control share the free
generator $\tfrac12\sum_e(I-S_e)$ and add an agreement energy $\kappa$
times $\sum_e(n_a-n_b)^2$ with a degree correction [@oph].

::: {#prop:free-exchange .proposition}
The free exchange $X=\sum_e(I-S_e)$ commutes with every symmetric function
of the loads, in particular with $\sum_v n_v^2$. On one load $X=L$. The
agreement term satisfies $\sum_e(n_a-n_b)^2=n^{\top}Ln$.
:::

On the total-two cell the `free-exchange-load-energy` probe checks
[@prop:free-exchange] for the commutator as an integer matrix and, separately, all
{{CANDIDATE_EXCHANGE_SWAPS}} swaps. Native repair lowers
$\tfrac12\sum_v n_v^2$ by one on {{CANDIDATE_STRICT_BRANCHES}} of its
{{CANDIDATE_NATIVE_BRANCHES}} branches, each of which splits a doubled
port. The free exchange is therefore not a descent of the native repair
energy. In the terms of a Helmholtz decomposition it acts within level
sets of the load energy, like a solenoidal flow, and the dissipative part is
native repair [@ao2004potential]. The agreement term takes the values
{{CANDIDATE_AGREEMENT_VALUES}} on {{CANDIDATE_AGREEMENT_COUNTS}} states.

The one-load case gives the complementarity `exchange-laplacian-roles`.
The same matrix $L$ is the free Hamiltonian $L/2$, with eigenvalue
multiplicities {{CANDIDATE_HAMILTONIAN_MULTIPLICITIES}}, the mean operator
of native repair in [@prop:comparison-kernel], and the interface precision of
[@sec:gmrf]. Panel A of [@fig:laplacian-roles] draws the three spectra over
one eigenbasis. OPH's degree correction makes the agreement energy
{{CANDIDATE_ONE_LOAD_AGREEMENT}} on every one-load state, so it shifts the
one-load spectrum and leaves its eigenvectors alone. On two loads the
exchange is the symmetric exclusion process of the carrier graph, a
projection of its interchange process [@caputo2010proof].

## Enabled moves of native repair do not commute {#sec:commuting-moves}

OPH's Lean theorem `confluence_of_commuting_enabled_moves` joins two
accepted schedules when every two enabled updates commute at every common
firing state [@oph]. Take a move to be a seam with a coin, enabled when it
changes the configuration.

::: {#prop:commuting-moves .proposition}
On the total-two shell, gated native repair has {{CANDIDATE_GATED_PAIRS}}
pairs of distinct moves that are enabled together, and
{{CANDIDATE_GATED_NONCOMMUTING}} of them do not commute. Without the gate
there are {{CANDIDATE_UNGATED_PAIRS}} such pairs, of which
{{CANDIDATE_UNGATED_NONCOMMUTING}} do not commute.
:::

With the gate, only a doubled port enables moves, on both coins of each of
its seams. Repairing one seam leaves the other seams at mismatch one, below
the gate, so every pair on distinct seams fails to commute. Without the
gate, two moves fail to commute when they move the same unit or move both
units onto a common neighbour, and at a doubled port only the coin pair
that sends both units outward commutes. The `commuting-moves-obstruction`
probe runs every pair and compares with these closed forms. By
[@prop:commuting-moves] the hypothesis of the Lean theorem fails on both rules, in line with the
nonconfluence of the gated rule in [@sec:pr01]. Bayesian updates on
conditionally independent data commute. Repairs that share a port do not,
so the attempt order is part of the model.

## The Mamenas–Visser service fixes sector labels {#sec:sector-service}

In the Mamenas–Visser law each port carries a six-level register split into
two rank-three sectors. The port generator places the golden icosahedral
frame in the first sector and its Galois conjugate in the second, and a
seam service applies the same two-sector Kraus family at both ends [@oph].

::: {#prop:sector-service .proposition}
On every seam, both seam terms of the service commute with the sector
projectors. With outcomes averaged over, a service of any contrast
preserves each endpoint's sector probabilities. An opposite-sector pair
therefore stays opposite with probability one.
:::

The `sector-service-freeze` probe checks [@prop:sector-service] through the
block structure on all
{{CANDIDATE_SERVICE_SEAMS}} seams exactly over $\mathbb{Q}(\sqrt5)$ and
measures the survival probability on {{CANDIDATE_SERVICE_RUNS}} seam and
contrast runs. The service still rotates states inside each sector. OPH
itself records PR-01 as failing for this law. A recorded outcome can
update posterior belief about an endpoint's sector without moving the
state to another sector. The service therefore cannot repair a sector
disagreement.

The same comparison lemmas state Green numbers on the cell [@oph].

::: {#prop:comparison-green .proposition}
The pseudo-inverse $L^{+}$, the covariance of the centred intrinsic
Gaussian field, takes one value per graph distance $d$, namely
{{CANDIDATE_GREEN_VALUES}} for $d$ from zero to three. For $d\ge1$ the value
is $1/(10d)-4/45$.
:::

The `comparison-green-coulomb` probe computes $L^{+}$ by an exact shifted
inversion and again from Lagrange eigenprojectors over $\mathbb{Q}(\sqrt5)$.
The distance shells have sizes {{CANDIDATE_DISTANCE_SHELLS}}, and the cuts
between consecutive shells carry {{CANDIDATE_CUT_MULTIPLICITIES}} seams.
Each cut carries one unit of current from an antipodal source to its sink.
The resistances of [@prop:resistance] are twice the differences between the
diagonal value and the off-diagonal values in [@prop:comparison-green].

## Two published example numbers {#sec:example-numbers}

OPH's candidate register gives one example number per law [@oph]. Two of
them are one-cell computations from the stated generators. This package
derives both and compares with the printed values only at the end.

::: {#prop:bare-hopping .proposition}
At zero agreement energy, put one unit at each end of the cell's emitter
seam with every memory blank. After one unit of exchange time under
$\tfrac12\sum_e(I-S_e)$ on the {{CANDIDATE_PAIR_STATES}} binary pairs, the
probability that no seam reads both its ends occupied is
approximately {{CANDIDATE_BARE_HOPPING_READ}} (rounded). The certified
error bound {{CANDIDATE_BARE_HOPPING_RADIUS}} applies to the unrounded
rational approximation, not to the displayed decimal.
:::

The `bare-hopping-first-read` probe establishes [@prop:bare-hopping] by
summing the Taylor series of the evolution in rationals and bounding the
tail using the generator's maximum absolute row sum. A float spectral
route agrees. OPH prints {{CANDIDATE_BARE_HOPPING_PUBLISHED}}.
Panel B of [@fig:laplacian-roles] follows the read over exchange time. The
curve is the float route, a measurement; the rational certificate
applies only at unit time.
At the reference law's agreement energy the same computation gives
{{CANDIDATE_REFERENCE_READ}}, and OPH prints
{{CANDIDATE_REFERENCE_PUBLISHED}}. The control's spectrum is not golden.
Twice the generator has a characteristic polynomial whose quadratic factors
have discriminants {{CANDIDATE_PAIR_DISCRIMINANTS}}, together with an
irreducible cubic. Only the first discriminant is five times a square, so
part of the pair spectrum leaves $\mathbb{Q}(\sqrt5)$ although the one-load
spectrum lies in it. The exact route is therefore a certified rational
enclosure rather than an exact sum over golden eigenvalues.

::: {#prop:cage-clock .proposition}
Let $C$ be the signed seam–wedge incidence of the cell with its
{{CANDIDATE_CAGE_WEDGES}} wedges, and $Q$ the unsigned port–seam incidence.
The cell has {{CANDIDATE_CAGE_RINGS}} four-port rings, each made of two
faces that share a seam. Their alternating profiles satisfy $Qe=0$ and
$CC^{\top}e=10e$, and they span the kernel of $Q$, of dimension
{{CANDIDATE_CAGE_FLAT_DIMENSION}}. For the scalar law with $m^2=1$ and
$c^2=1/2$ the seam level $m^2+10c^2$ is {{CANDIDATE_CAGE_FLAT_LEVEL}} on
this band. The squared clock frequency is {{CANDIDATE_CAGE_CLOCK_SQUARED}},
so the cage clock swings at {{CANDIDATE_CAGE_CLOCK}}.
:::

The identity $CC^{\top}=\operatorname{diag}(d_a+d_b)-Q^{\top}Q$ holds in
integers on any graph, and $Q$ has full rank on the non-bipartite carrier,
so the band has the dimension of [@prop:cage-clock]. The
`cage-flat-band-clock` probe checks these facts exactly and diagonalises
the full seam–wedge law as a float route. OPH's register prints
{{CANDIDATE_CAGE_PUBLISHED}}, a sampled mean, and its cage documentation
states the law value $2\sqrt6$ [@oph]. The rings are indexed by seams, as
the rhombic triacontahedron has one rhombus per icosahedron edge
[@fuller1975synergetics]. In the FEP reading the flat band is the null
space of the port-load readout, so no port observation informs it. Panel C
of [@fig:laplacian-roles] places the band among the seam levels. Since
$QQ^{\top}=5I+A=10I-L$ on the five-regular cell, the seam levels off the
band repeat the eigenvalues and multiplicities of $L$, so the cage law reads
the same Laplacian as the other candidates.

![Shared eigenvectors connect the exchange, repair and inference operators on one cell. A: on one load, the free-exchange Hamiltonian $L/2$, the mean native repair update $I-L/60$, which is also the averaged SWAP comparison, and the interface precision $L$ of the proper Gaussian share one eigenbasis. Stem heights give the multiplicities, {{CANDIDATE_HAMILTONIAN_MULTIPLICITIES}} for the Hamiltonian and {{CANDIDATE_ONE_LOAD_MULTIPLICITIES}} for the repair update. B: the bare-hopping first read, the probability that no seam reads both its ends occupied, against exchange time from one unit at each end of the emitter seam, at zero agreement energy (solid) and at the reference law's agreement energy (dashed). At unit time the rounded values {{CANDIDATE_BARE_HOPPING_READ}} and {{CANDIDATE_REFERENCE_READ}} (dots) meet OPH's printed {{CANDIDATE_BARE_HOPPING_PUBLISHED}} and {{CANDIDATE_REFERENCE_PUBLISHED}} (squares). C: the scalar law's squared seam levels $m^2+c^2\mu$, with the seam Gram eigenvalue $\mu$ on the top axis. The {{CANDIDATE_CAGE_FLAT_DIMENSION}}-dimensional cage band sits at {{CANDIDATE_CAGE_FLAT_LEVEL}}, so the cage clock is {{CANDIDATE_CAGE_CLOCK}} against the register's {{CANDIDATE_CAGE_PUBLISHED}}. Generated by `scripts/make_figures.py` from `core/candidate_laws.py`.](../../output/figures/fig_laplacian_roles.png){#fig:laplacian-roles width=100%}

The other example numbers are not attempted. Interval Echo's reunion ratio,
the Mamenas–Visser click fraction and the published-records ratio are
sampled measurements on supplied apparatus. Contrast memory's adjacency
loss and the private record walk run on the smallest federation, whose
labelled gateways are OPH data. [@prop:gateway-labelling] below shows that
such numbers depend on that labelling. The partition-repair slope and the
Reciprocal Seam count need regional surveys and refined slices. None of
them is fitted.

## Federations are Goldberg duals of geodesic spheres {#sec:federations}

OPH places one cell on each triangle of a midpoint-refined icosahedral
sphere, and its tests check that each released federation's cell graph is
the dual of that triangulation [@oph]. This package rebuilds the
construction from the carrier's own twenty faces.

::: {#prop:federation-dual .proposition}
At refinement level $k$, the cell graph is the Goldberg dual of the
frequency-$2^k$ geodesic icosahedron [@goldberg1937multisymmetric]. Its
cells, links and faces number {{FEDERATION_CELLS}},
{{FEDERATION_LINKS}} and {{FEDERATION_FACES}}. The faces are
{{FEDERATION_PENTAGONS}} pentagons and {{FEDERATION_HEXAGONS}} hexagons,
and each cell graph has {{FEDERATION_AUTOMORPHISMS}} automorphisms. The
port graphs have {{FEDERATION_PORTS}} ports, {{FEDERATION_SEAMS}} seams and
{{FEDERATION_PORT_FACES}} triangles, and they satisfy every local hypothesis
that OPH's federation checks count.
:::

The counts in [@prop:federation-dual] are those of [@prop:subdivision] at
frequencies one, two and four. The face counts are the IVM shell counts at the same frequencies,
and the level-zero cell graph is the dodecahedron dual to the cell itself.
The `federation-geodesic-dual` probe enumerates both graphs, counts their
automorphisms by search and compares with the closed forms.
[@fig:federations] draws the first two cell graphs and tabulates their
counts.

![Federation cell adjacency is a geodesic dual. The Gaussian blanket of a cell consists of the partner ports across its external seams. A and B draw the front halves of the cell graphs at refinement levels zero and one. The three federations have {{FEDERATION_CELLS}} cells and {{FEDERATION_LINKS}} links. Every cell graph has {{FEDERATION_PENTAGONS}} pentagonal faces, orange with pentagon marks, and its hexagonal faces, in blue, number {{FEDERATION_HEXAGONS}}. A chosen cell (vermillion) and its three Goldberg neighbours (green diamonds) are marked; at level one the chosen cell is the central triangle of the level-zero cell. C opens the level-zero cell under the gateway rule with three ports at mutual distance two. In the proper Gaussian with precision $L_F+I/n$ its gateways (squares) screen its interior ports, and its Markov blanket consists of the {{FEDERATION_BLANKET_SIZE}} partner ports (diamonds) across the external seams, one in each neighbour. D lists the exact counts. Each cell graph and its geodesic triangulation share the spanning-tree numbers {{FEDERATION_TREE_NUMBERS}} at the first two levels. Generated by `scripts/make_figures.py` from `core/federation.py`.](../../output/figures/fig_federations.png){#fig:federations width=100%}

::: {#prop:federation-blanket .proposition}
In the proper Gaussian with precision $L_F+I/n$ on a federation's port
graph, each cell's Markov blanket consists of its {{FEDERATION_BLANKET_SIZE}}
external partner ports, one in each of the cell's Goldberg neighbours. The
cell's own gateways screen its remaining ports from the rest of the
federation.
:::

[@prop:federation-blanket] follows because external seams form a matching
with three ports per cell. The `federation-cell-blanket` probe reads it from the precision's
support and measures the conditional cross-covariance with a float route,
on {{FEDERATION_BLANKET_CELLS}} cells in three runs. Blankets nest: twelve
ports per cell are screened by three ports, which lie in the three cells
across the triangle's sides, as panel C of [@fig:federations] shows.

::: {#prop:federation-trees .proposition}
The cell graph at each level has the spanning-tree number of its geodesic
triangulation. At the first two levels the common values are
{{FEDERATION_TREE_NUMBERS}}.
:::

Complementary edge sets match the spanning trees of a plane graph with
those of its dual, and Kirchhoff's theorem counts both as grounded
determinants [@kirchhoff1847auflosung]. The
first value is the carrier's own tree number from [@prop:tree], since the
dodecahedron and the icosahedron are dual. The `federation-dual-tree-number`
probe checks [@prop:federation-trees] by computing both counts exactly at the first two levels and compares
float log determinants at the third. The grounded Gaussian integrals
thus share the determinant factor $(\det L_{\mathrm{g}})^{-1/2}$.
Their full normalisers differ: the graphs have different vertex counts,
so their dimension factors $(2\pi)^{(\lvert V\rvert-1)/2}$ differ.

## The cell graph does not fix the port graph {#sec:gateway-labelling}

Which three ports of a cell carry external seams is a labelling choice. OPH
registers its labelled seam lists by digest, and its own tests swap two
gateway partners without changing any counted hypothesis [@oph].

::: {#prop:gateway-labelling .proposition}
Let one gateway rule use three ports of a cell at mutual distance two and
another the corners of one face. On the smallest federation both rules
give identical censuses and the same cell graph. The spanning-tree
numbers of their port graphs, each with {{FEDERATION_TREE_DIGITS}} digits,
stand in the ratio {{FEDERATION_TREE_RATIO}}. Their Kron-reduced cell
conductances are {{FEDERATION_KRON_CONDUCTANCES}}.
:::

The `gateway-labelling-obstruction` probe eliminates each cell's interior
ports exactly and assembles the gateway Schur complement
[@dorfler2013kron]. A float log determinant of the full grounded Laplacian
gives the second route. The Gaussian normaliser, and with it the model
evidence, therefore depends on data that neither the geodesic description
nor OPH's counted hypotheses fix.

::: {#prop:seam-orbits .proposition}
On every federation, under either rule, external seams lie on no triangle
and internal seams lie on two, so the seams do not form one symmetry
orbit. The cell-graph links already split into orbits of sizes
{{FEDERATION_LINK_ORBITS}} at the three levels.
:::

OPH's equal-seam selection theorem selects the uniform seam choice from a
transitive action on the moves [@oph]. [@prop:seam-orbits] shows that the
hypothesis fails on every federation. The `federation-seam-orbits` probe
counts common neighbours and triangles per seam, and computes the link
orbits from the enumerated automorphisms. On federations the uniform
attempt prior is therefore a supplied reference rather than a consequence
of symmetry. OPH's theorem states the same alternative.
