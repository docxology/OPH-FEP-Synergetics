# Reciprocal Seam and its geometry {#sec:candidate-laws}

Under OPH's Reciprocal Seam law, neighbours compare material loads, read
electric flux and pass records to one another. The journal preserves readings
under a fixed preparation. The field and pair readers test which source
differences those records resolve. The three federations in [@sec:federations]
are geometric examples. The CQG preparations include complete levels {{ARCHIVE_FIELD_LEVELS}},
with {{ARCHIVE_LEVEL_OWNER_COUNTS}} owners, respectively [@cqgsupplement].
[@tbl:ontology-candidate-laws] gives the terms used in these comparisons.

## Reciprocal Seam journals, fields and readers {#sec:reciprocal-tests}

**What does an enrolled contact record?** The strict and quiet branches
give different comparisons on a fixed preparation. In the released Level {{ARCHIVE_CONTACT_LEVEL}} run
(seed {{ARCHIVE_CONTACT_SEED}}) the observers in {{ARCHIVE_QUIET_PAIR}} record vacancy and single in reciprocal
order and both give the quiet verdict. The observers in {{ARCHIVE_STRICT_PAIR}} read double and
vacancy in reciprocal order and both record a strict write. Of the {{ARCHIVE_GATEWAYS}}
gateways, {{ARCHIVE_ENROLLED_GATEWAYS}} are mutually enrolled. Reading each enrollment once gives {{ARCHIVE_QUIET_SINGLE_VACANCY}}
quiet single–vacancy contacts and {{ARCHIVE_STRICT_DOUBLE_VACANCY}} strict double–vacancy contacts. The
[level manifest and receipts](https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/20261203-electric-seams-v1/observations/level1/manifest.json)
identify the archived preparation. The archive check reads paired receipts;
the quiet result for every binary input follows separately from the service
rule [@ophexecutable, sec. 3.2].

**Which records arrive?** For `journal-distance-closure`, every enrolled origin
starts with a private reading. A home admits records from its neighbours'
preceding versions in local side order. Induction gives an interpretation of
each version: its origins are exactly the graph-distance ball of that radius.
The first empty comparison seals that home's journal after it has learned its
component. The journal retains each home record with its origin and supplying
neighbour version. Comparing records across instruments also requires matching
the run and measurement context. For a fixed enrolled graph and fixed home
readings, the protected predecessor versions and slot order give the same
complete journals under every maximal admitted dispatch. The proof is by
induction on the version. Each commit writes its own slot and reads immutable
predecessors. If work remains, an unfinished owner at least next version can
advance, so a maximal schedule reaches the seal of every owner
[@ophconsensus, thm. 3.9; @cqgsupplement].

In a native control on {{ARCHIVE_JOURNAL_OWNERS}} owners, {{ARCHIVE_JOURNAL_SCHEDULES}} schedules give identical journals.
Switch the version lookup to the latest available neighbour record and the
terminal sets still agree, while observer {{ARCHIVE_JOURNAL_HOME}}'s first comparison contains {{ARCHIVE_JOURNAL_ASCENDING}}
origins under ascending priority and {{ARCHIVE_JOURNAL_DESCENDING}} under descending priority
([journal replay and control](https://github.com/FloatingPragma/observer-patch-holography/blob/42f54e442259800cb70ab63aee11ae0b5e8b0e8a/model/candidate_laws/reciprocal_seam/experiments/causal_order/VERSIONED_REPAIR.md)).
We independently compute shortest distances and the available first-arrival
sides, including ties, with synthetic home values on two independently built
fully enrolled cell graphs. On the smaller and larger Goldberg duals the
latest seals are at versions {{RECIPROCAL_SMALL_SEAL}} and
{{RECIPROCAL_LARGE_SEAL}}. Reversing the dispatch order gives the same
journals. An isolated home seals with only its own reading. This result
concerns the exchange of protected records. [@sec:pr01] studies reachability
under a fair-coin update on loads.

**Which reader identifies the preparation?** In `fresh-pair-reader-risk`,
the source prepares either a pure equal superposition or the mixture obtained
by discarding its off-diagonal entries. The link reader measures in the link
basis. Both preparations give it the same distribution. The phase reader
projects onto the prepared superposition: its positive outcome is certain
for the coherent pair and occurs half the time for the mixture.

The birth reader acts jointly on the stocks and link. In the written native
basis its phase hit projects onto the negative superposition. Our likelihood
calculation uses the positive superposition and the corresponding positive
projector. Changing the sign of the second basis word carries both the
preparation and effect into these coordinates. That change preserves the link
likelihoods and the dephased preparation. The echo, flags, pointer readout and
Born probability rule are premises of the declared measurement apparatus
[@cqgsupplement]. Readers compare separate prepared copies.

For a double on the left, take $f$ to be the outgoing flux from that endpoint
in units of $e/3$. A connected measurement distinguishes two stock–link words.
In one, the outgoing flux remains $f$ and the left stock carries the charge
of the original double. In the other, the charge moves to the right stock and
the outgoing flux becomes $f+3$. Both words preserve the difference between
each owner's charge and its outgoing flux sum. The joint phase reader
compares the two words within that same balance sector [@cqgsupplement].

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
Count repeated owner corners on merged faces in the unsigned matrix $T$.
The identity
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

The registered receiver comparison in [@cqgsupplement] switches on a unit kick
on one seam and compares the first readings on a disjoint seam sharing a face.
For source $s$ and receiver $j$, the two receiving owners record opposite
signs of $-h^2(CA^{-1}C^\top)_{js}$. On the registered Level {{ARCHIVE_PULSE_LEVEL}} chart,
the first owner of {{ARCHIVE_PULSE_SOURCE}} kicks its link to the second.
On receiving seam {{ARCHIVE_PULSE_RECEIVERS}}, the first owner reads a change
of ${{ARCHIVE_FORWARD_CHANGE}}$ towards the second, which reads
$+{{ARCHIVE_REVERSE_CHANGE}}$ in the reverse direction, in units of $e/3$.
All {{ARCHIVE_PULSE_COMPARISONS}} paired tests on levels {{ARCHIVE_FIELD_LEVELS}} give the predicted differences on
both reported backgrounds. The readout and its clock convention belong to
the declared apparatus [@cqgsupplement].

The cuboctahedron tests the geometric assumption in
`cuboctahedral-field-stability`. Its triangles and squares form the two
classes of the dual graph. Alternating face amplitudes give the
area-normalized eigenvalue {{RECIPROCAL_FACE_EIGENVALUE}}. At step
{{RECIPROCAL_CONTROL_STEP}} the restricted update has unit determinant and
trace {{RECIPROCAL_MODE_TRACE}}. A real multiplier has magnitude greater
than one. The trivalent estimate therefore cannot certify stability or a
positive Gaussian precision at that step. At the declared step
$h={{RECIPROCAL_FIELD_STEP}}$, the alternating mode instead has trace
$\operatorname{tr} S=2-{{RECIPROCAL_FACE_EIGENVALUE}}({{RECIPROCAL_FIELD_STEP}})^2=2/3$
and determinant one.

**Which lattice update transports probability?** In
`fcc-heat-mass-obstruction` we put a marker at the centre of the finite FCC
ball in a separate fair-coin control with {{RECIPROCAL_FCC_SITES}} sites and {{RECIPROCAL_FCC_SEAMS}} seams.
Enumeration of every seam and both fair outcomes gives the conservative
heat matrix at coupling {{RECIPROCAL_HEAT_ALPHA}}. Its columns sum to one and
the uniform law is stationary. Symmetric degree normalization sends the
same unit central load to total mass {{RECIPROCAL_SYMMETRIC_MASS}}. Both
updates agree on a regular shell with coupling scaled to that graph's seam
count. Unequal vertex degrees explain the discrepancy [@quadmath].

The bridge experiment changes the preparation and the observation site.
[@sec:post-release] gives the separate source reading and its controls.

## A fair-coin control on binary loads {#sec:comparison-kernel}

::: {#prop:comparison-kernel .proposition}
On the binary two-load shell, one uniform seam draw with a fair coin has the kernel $K=\lvert E\rvert^{-1}\sum_e\tfrac12(I+S_e)$, where
$S_e$ exchanges the loads at the two ends of $e$. All
{{CANDIDATE_KERNEL_ENTRIES}} entries agree. The kernel is symmetric and
doubly stochastic. It keeps the same configuration of an adjacent pair with probability
{{CANDIDATE_STAY_ADJACENT}}, keeps the same configuration of a separated pair with probability
{{CANDIDATE_STAY_SEPARATED}}, and moves to each reachable pair with
probability {{CANDIDATE_MOVE_PROBABILITY}}. On one load the same draw has
mean operator $I-L/(2\lvert E\rvert)$, with eigenvalue multiplicities
{{CANDIDATE_ONE_LOAD_MULTIPLICITIES}} in the order of [@prop:spectrum].
:::

A seam with one occupied end moves the unit on one coin and keeps it on the
other. A seam with zero or two units leaves the configuration alone on the
binary shell. The fair draw is therefore the lazy interchange on each seam.
The `comparison-native-kernel` probe builds the integer-update kernel from
the fair-coin seam event and the other kernel from port permutations alone. It
checks the one-load spectrum by exact nullities over $\mathbb{Q}(\sqrt5)$
and separately with a floating-point eigensolver. On the
{{CANDIDATE_DOUBLED_ROWS}} doubled configurations fair-coin repair splits the
double and an exchange cannot, so the identification holds on the binary
shell only. The FEP reading is the one of [@prop:conditioning]: the uniform
binary reference is stationary, and each draw resamples within the fibre
of its seam record.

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

To check [@prop:gateway-labelling], the `gateway-labelling-obstruction` probe eliminates each cell's interior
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
