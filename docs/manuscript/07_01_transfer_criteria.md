# Transfer criteria beyond the two shells {#sec:transfer-criteria}

The preceding comparisons use one OPH carrier and the first IVM shell.
Here we apply the same local seam rule, or the same Gaussian construction,
to other finite graphs and cellulations. The hypotheses below identify
which conclusions transfer. The larger close-packed examples use the
$D_3$ lattice of the IVM [@fuller1975synergetics]. The higher-dimensional
root shells and periodic square cellulation are mathematical comparison models.
[@tbl:ontology-transfer-beyond-shells] lists the assumptions under which
each transfer result holds.

The diagnostic depends on what is observed. For a discrete record, compare
the outgoing probabilities of fine states with the same record
[@sec:transfer-distance]. For a projected Gaussian, test covariance closure
and, when the readout changes, its dependence on earlier observations
[@sec:lag-closure-transfer; @sec:moving-readout-transfer]. For a proposed
screen, condition on the stated boundary and inspect the residual
cross-plane dependence [@sec:sum-constraint-transfer].

## Distance regularity, resistance and repair {#sec:transfer-distance}

On a finite, connected, simple graph with uniformly sampled seams and
a fair coin, binary repair moves one of the two units to a vacant
neighbour with probability $1/(2|E|)$ per directed hop. It waits on the
other draws. Thus a variance record is strongly lumpable exactly when,
for every source resistance class, all pairs have the same number of hops
into each other resistance class. This is the row-sum criterion
of [@kemeny1976finite, theorem 6.3.2]. In particular, a resistance class
that is a graph automorphism orbit meets this requirement. If a class
merges orbits, the aggregated rows must agree.

::: {.proposition #prop:distance-regular-repair}
For a finite connected regular graph, the fair binary repair kernel is
strongly lumpable by graph distance exactly when the graph is
distance-regular. On that domain, the unit intrinsic Gaussian contrast
variance is strictly increasing with graph distance and gives the same
quotient.
:::

Write $D_j$ for the distance matrices and $A=D_1$ for adjacency.
For distinct vertices $x,y$, the number of hops from $\{x,y\}$ to a
pair at distance $j>0$ is $(AD_j+D_jA)_{xy}$. The number of draws that
wait depends only on source distance: the total number of directed
hops from a pair is twice the degree, less two if that pair is adjacent.
If distance is strongly lumpable, each $AD_j+D_jA$ belongs to the span
of the distance matrices, including its diagonal, which is constant
by regularity. Its only possible terms have indices $j-1,j,j+1$.
The coefficient at $j+1$ is positive whenever that class exists,
since a geodesic gives a hop inward. Starting with $D_0=I$ and $D_1=A$,
induction makes each $D_j$ a polynomial in $A$. The two products now
commute, and the coefficients of $AD_j$ are the intersection numbers.
Conversely, those numbers give the requisite hop totals. Biggs's
potential representation makes the resistance increase strictly
from one distance class to the next [@biggs1993potential]. The
`distance-regular-repair` probe verifies [@prop:distance-regular-repair]
on the four-dimensional cube. The grounded Gaussian solve and the
intersection-number potential both give {{TRANSFER_CUBE_RESISTANCES}}
for the successive contrast variances.

::: {.proposition #prop:resistance-collision}
For every $m\ge 2$, equal Gaussian contrast variance on $K_{m,m+1}$
can conceal different one-step repair probabilities. The same failure
occurs on a regular periodic FCC graph even when the record also gives
graph distance and common-neighbour count.
:::

In the bipartite graph, the two parts have $m$ and $m+1$ vertices.
The within-part resistances are $2/(m+1)$ and $2/m$. The cross-part
resistance is also $2/(m+1)$, from $(m+(m+1)-1)/(m(m+1))$.
These formulas follow by decomposing the Laplacian into the mean-zero
subspaces on each part and the one-dimensional contrast between their
means. A pair in the smaller part cannot reach the larger-part class in
one hop. A cross-part pair can do so with probability $1/(2(m+1))$.
The `bipartite-contrast-collision` probe independently solves the
grounded systems and counts the fair-coin draws on several members of
this family.

For the periodic FCC example, use coordinates modulo four, keep the
even-sum vertices and join nearest-neighbour FCC steps. Its
{{TRANSFER_PERIODIC_FCC_VERTICES}} vertices have common degree
{{TRANSFER_PERIODIC_FCC_DEGREE}}. The two displacements
{{TRANSFER_PERIODIC_FCC_DISPLACEMENTS}} both have graph distance two and
four common neighbours.
Their common contrast variance is {{TRANSFER_PERIODIC_FCC_COLLISION}}.
Their one-attempt probabilities of reaching variance
{{TRANSFER_PERIODIC_FCC_TARGET}} are {{TRANSFER_PERIODIC_FCC_JUMPS}}.
The `periodic-fcc-contrast-collision` probe verifies
[@prop:resistance-collision] by comparing the full grounded resistance
table against a finite Fourier sum on the periodic group, then
enumerating the two-token hops.

The loss of the Markov property can persist under stationarity. In a
reversible chain let $r$ be the next-step probability of a target class
for a hidden state in the current observed class. The probability given
only that class is $\mathbb E[r]$. Adding a previous observation of the
target reweights the hidden current state by $r$ and gives
$\mathbb E[r^2]/\mathbb E[r]$. The latter is strictly larger when the
off-class rates vary. In the periodic FCC witness, the two stationary
probabilities are {{TRANSFER_PERIODIC_FCC_HISTORY}}.

## When a projected covariance closes {#sec:lag-closure-transfer}

Consider a fixed number $k$ of binary loads, with $0<k<n$ on a connected
$n$-vertex graph. Sample seam $e$ with probability $w_e/W$ for positive
weights and $W=\sum_e w_e$, then use a fair coin. Each update is an equal
mixture of identity and the transposition of the two endpoints. This is
a discrete version of the symmetric exclusion rule [@caputo2010proof].
Uniform binary configurations are stationary. Their centred load
covariance is $\tfrac{k(n-k)}{n(n-1)}(I-J/n)$. The mean vertex operator
is $P=I-L_w/(2W)$, with $L_w$ the weighted Laplacian.

::: {.proposition #prop:lag-closure-transfer}
Let $U$ have orthonormal columns in the centred vertex space. The
stationary lag covariance of the $U$-coordinates, divided by the common
lag-zero variance, is $M_j=U^\top P^jU$. It agrees at every nonnegative integer lag
with a stationary Gaussian Markov process on those coordinates exactly
when the column space of $U$ is invariant under $L_w$.
:::

The first assertion follows by iterating the conditional mean. A
Gaussian Markov process with unit stationary covariance and one-step
cross covariance $M_1$ must have $M_j=M_1^j$. In particular,
$$
M_2-M_1^2
= U^\top P(I-UU^\top)PU
= ((I-UU^\top)PU)^\top((I-UU^\top)PU).
$$
The matrix vanishes exactly when the observed space is invariant.
Then all lags agree, and a Gaussian recursion with transition $M_1$
and innovation covariance $I-M_1^2$ supplies a match. This criterion
concerns second moments. The three-time centroid witness in
[@prop:repair-centroid-memory] still distinguishes repair from its
Gaussian match even in the invariant case.

The `linear-lag-closure` probe checks [@prop:lag-closure-transfer] using
the geometric coordinates of the $D_4$ root shell, the regular
twenty-four-cell [@coxeter1973regular; @cohn2007d4]. Its unit seam weights give coordinate
retention {{TRANSFER_24CELL_UNIT_LAG}}. The `single-seam-lag-obstruction`
probe changes only one weight to {{TRANSFER_24CELL_WEIGHT}}. Along
that seam's chord direction, the observed lag-two covariance is
{{TRANSFER_24CELL_WEIGHTED_LAG_TWO}}. It exceeds the square of the
lag-one covariance by {{TRANSFER_24CELL_LAG_DEFECT}}. The defect has rank
one, as follows from the rank-one Laplacian update and its nonzero
components inside and outside the coordinate space. A fair-coin enumeration
of two occupied ports and a separate weighted vertex calculation agree
on the entire lag-two defect matrix. [@fig:repair-transfer] compares this
defect with the distance and resistance tests on the other graphs.

![Repair transfer to the four-dimensional cube (A), a periodic FCC graph (B), complete bipartite graphs (C) and the twenty-four-cell (D). The periodic FCC witness has two one-step rates {{TRANSFER_PERIODIC_FCC_JUMPS}} from the same variance class. The weighted twenty-four-cell has a nonzero two-lag defect {{TRANSFER_24CELL_LAG_DEFECT}}.](../../output/figures/fig_repair_transfer.png){#fig:repair-transfer width=100%}

## Moving observations require the whole recorded past {#sec:moving-readout-transfer}

The Jitterbug supplement observes the coordinates of one linkage while it
moves and finds a signed covariance residual [@sec:jitterbug-moving]. This
section asks the same question for any graph and schedule.

The fair repair model can change its seam weights between attempts while
keeping the same vertex labels and total binary load. The schedule is
prescribed independently of the repair outcomes. Each update is a
mixture of permutations, so the uniform load law persists from a uniform
start. Write $P_s=I-L_s/(2W_s)$ for the symmetric mean operator at
departure time $s$, with $W_s$ the positive sum of seam weights. On the
centred vertex space, set $K_{ij}=P_i\cdots P_{j-1}$. The columns of $U_i$
are independent centred readout directions at time $i$. Their
normalised cross-covariance is $C_{ij}=U_i^{\mathsf T}K_{ij}U_j$, where
normalisation divides by the scalar binary occupancy covariance.

::: {.proposition #prop:moving-readout-history}
For any finite observation schedule, there is a first-order Gaussian
Markov process with these readout covariances exactly when, for every
split $i<j<k$,
$$
C_{ik}-C_{ij}C_{jj}^{-1}C_{jk}
=U_i^{\mathsf T}K_{ij}(I-\Pi_j)K_{jk}U_k=0,
\qquad
\Pi_j=U_j(U_j^{\mathsf T}U_j)^{-1}U_j^{\mathsf T}.
$$
It suffices to test the next observation $k=j+1$ against every
preceding observation $i<j$. For a specified family of mean operators,
the smallest fixed invariant space containing all readout directions
is their span under all finite products of the operators.
:::

The identity in [@prop:moving-readout-history] follows by conditioning
on the middle Gaussian block. The residual is a matrix of inner
products between the transported past and future directions that are
orthogonal to the middle space. It can have either sign in a scalar
readout. The residual can also vanish when both hidden components are
nonzero if the components are orthogonal. At a consecutive split with a fixed space and a repeated symmetric
operator this product becomes the squared projection
in [@prop:lag-closure-transfer]. One sufficient condition for moving
readouts is that each $P_s$ transports the current observed span into
the next span. Then the entire transported past lies inside the current
observation and the corresponding hidden component vanishes.

A full centred Gaussian realisation uses transitions $P_s$ with
independent innovations of covariance $I-P_s^2$ and starts with
identity covariance, as in a time-dependent linear state-space model
[@kalman1960filtering]. Its projected law has the required covariances.
When all past blocks have zero conditional covariance with the next
block, joint Gaussianity makes the next block independent of the
recorded past given the present. This proves sufficiency even when an
innovation is singular. Starting from the span of the readouts and
repeatedly adjoining its image under each allowed operator gives the
fixed invariant space in [@prop:moving-readout-history]. Restricting
the Gaussian realisation to this space preserves all readout lags.
The minimum here is over fixed invariant spaces that contain the
readout directions for that operator family.

For an exact comparison, take a square with horizontal and vertical
seam weights that alternate between a ratio of one to two and its
reverse. Its horizontal, vertical and alternating-sign modes $x,y,z$
are mutually orthogonal. Choose signs so that $x$ is constant along
each horizontal edge and $y$ along each vertical edge, with $z$
their entrywise product. Divide all covariances by the common variance
of one sign mode. Holding the middle readout at $x$, the
`moving-readout-history` probe tests three terminal observations after
starting at $x+y$. Returning to $x+y$, choosing $x-y$, and choosing
$x+z$ give, respectively, {{READOUT_TRIPLE_DEFECTS}}. Both hidden
components have positive squared norms in each test. A basis change
within an invariant span preserves closure. A readout can change its span
and still close. Alternating $x+y$ with $4x+5y$ follows the direct
transport condition. Strengthening one
horizontal edge increases the minimum common invariant dimension
from the first to the second entry of {{READOUT_AUGMENTATION_DIMENSIONS}}.

::: {.proposition #prop:consecutive-readout-obstruction}
On that square, observing $(x+y,x,x,x+y)$ gives zero residual at each
consecutive triple and positive endpoint residual
{{READOUT_ENDPOINT_DEFECT}} through either interior split.
:::

The `consecutive-readout-obstruction` probe checks
[@prop:consecutive-readout-obstruction] by summing the weighted
transitions on the full binary microstates. Adjacent normalised
covariances are {{READOUT_ADJACENT_COVARIANCES}}. The end readouts share
both the $x$ and $y$ contributions. The intermediate readouts contain
$x$ alone, so the $y$ contribution can survive to the endpoint without
appearing in either shorter test. [@fig:readout-transfer] shows the
observation schedule and the residuals.

## Balanced pairs and the stronger count criterion {#sec:pair-readout-transfer}

The coalescing joint pairs of the Jitterbug are one instance of a pairing
[@sec:jitterbug-finite-projection]. Here the graph, its weights and the
pairing are arbitrary.

Partition a connected weighted graph into disjoint pairs of vertices
and use the orthonormal pair sums $U$ and differences $V$. The Gaussian
is centred over all vertices. In the mean coordinates keep the centred
site space, so the global constant is discarded in inverses. Put
$A=U^{\mathsf T}LU$, $B=V^{\mathsf T}LU$ and $H=V^{\mathsf T}LV$. The
centred marginal has precision $S=A-B^{\mathsf T}H^{-1}B$. Restricting
the field to equality within each pair instead gives $A$. Precision in
literal arithmetic pair means is twice the corresponding precision
in the orthonormal coordinates.

::: {.proposition #prop:balanced-pair-transfer}
At a fixed pair partition, the following are equivalent. Each
partner has equal total conductance to every other pair, the Gaussian
marginal and hard restriction have the same precision, and fair
binary repair admits a Gaussian match of all linear pair-total lags
on every nontrivial uniform load shell. When the conditions fail,
the Schur correction and the normalised lag-two defect have common
nullspace $\ker B$ on the centred site space.
:::

The balance condition in [@prop:balanced-pair-transfer] is the
external equitable partition condition for the weighted Laplacian
[@schaub2016graph, section II]. If $\delta_{ij}$ is the difference
between the partners' weighted degrees to pair $j$, the off-diagonal
entry $B_{ij}$ is $-\delta_{ij}/2$. Internal pair conductances cancel
and the diagonal follows from zero row sums. Thus $B=0$ is exactly
external equitability. Connectedness gives $H\succ0$. By
[@prop:lag-closure-transfer], the pair-total lag-two defect is
$\Delta=B^{\mathsf T}B/(4W^2)$. Both corrections vanish exactly with
$B$ and have kernel $\ker B$. Since $A-S=B^{\mathsf T}H^{-1}B$ and $H$ lies
between its extreme eigenvalues times the identity, they are also
comparable in positive semidefinite order:
$$
\frac{4W^2}{\lambda_{\max}(H)}\,\Delta
\preceq A-S \preceq
\frac{4W^2}{\lambda_{\min}(H)}\,\Delta .
$$
The static Schur correction and the dynamic lag defect therefore measure
the same hidden coupling, and the bounds coincide when $H$ is scalar, as
at the Jitterbug pairs of [@sec:jitterbug-finite-projection].
The `balanced-pair-transfer` probe checks the coupling, the independently
inverted marginal and the enumerated repair lags on both paths, the square
and the tetrahedral graph.

::: {.proposition #prop:pair-precision-sign-obstruction}
For a connected graph with consecutive pairs along a unit path,
a valid site Laplacian for the marginal can coexist with a nonzero
repair lag-two defect. A longer unit path with consecutive pairs
can instead have a positive precision entry between its endpoint
site means.
:::

For the shorter path in [@prop:pair-precision-sign-obstruction], the
endpoint precision entry is {{READOUT_PATH4_PRECISION}} and the trace
of the normalised lag defect is {{READOUT_PATH4_LAG_TRACE}}. The
two-site zero-row-sum precision is a conductance Laplacian. For the
longer path, the endpoint precision entry is {{READOUT_PATH6_PRECISION}}.
A positive off-diagonal entry implies a lag defect for any pair partition
in this model. When $B=0$, the marginal is $2A$, whose off-diagonals
are the negatives of the total conductances between pairs. The `pair-precision-sign-obstruction` probe checks both
marginals by exact covariance inversion on the full graph and both
repair defects by counting binary transitions.

::: {.proposition #prop:pair-count-lumpability}
For a fixed pair partition and $2\leq k\leq n-2$, the binary count
record is Markov from every initial law exactly when all weights in
each cross-pair block coincide, treating an absent edge as zero. The
same criterion holds for the stationary count process. With a
single token or single vacancy, external equitability suffices and
is necessary.
:::

For necessity in [@prop:pair-count-lumpability], place one token in
each of two chosen pairs and hold the same outside configuration
fixed. The probability that the source empties and the destination
fills is the weight of the unique occupied-to-vacant seam divided
by $2W$. Varying the chosen occupied labels while holding the pair
totals fixed tests every weight in that block. The row-sum condition
for strong lumpability [@kemeny1976finite, theorem 6.3.2] requires their
equality. Conversely a common cross-pair weight $\gamma_{ij}$ gives
the one-attempt transfer probability
$$
\frac{\gamma_{ij} r_i(2-r_j)}{2W}
$$
from pair $i$ into pair $j$, depending only on the totals $r_i,r_j$.
Within-pair moves leave those totals fixed. A token or vacancy alone
sees only the row sums to each other pair. At stationarity, reversibility
makes varying off-class transition probabilities visible in a
three-time return test, as in [@sec:transfer-distance]. For an
adjacently paired unit square the probabilities conditioned on past
and present, then on present alone, are {{READOUT_CYCLE4_HISTORY}}.
The unit complete graph on four labels gives the equal-probability
control in the `pair-count-lumpability-obstruction` probe. This square
closes every linear lag by [@prop:balanced-pair-transfer] while its
counts retain history.

::: {.proposition #prop:switching-pair-obstruction}
Changing pair partitions can break covariance closure and the
Markov property of the count record even when every fixed partition
is externally equitable and strongly lumpable.
:::

The `switching-pair-obstruction` probe checks
[@prop:switching-pair-obstruction] on the unit tetrahedral graph.
It observes one pairing, a different pairing after one attempt,
then the original pairing. Each fixed pairing of this graph has
constant cross-pair weights. The centred directions of the
two pair-total contrasts are orthogonal, and the centred vertex
retention is the same in every direction. Hence the adjacent
covariances vanish and the endpoint residual is
{{READOUT_SWITCH_LAG_DEFECT}}. For the return event with both tokens
in the original first pair, conditioning on that prior event and
a split middle count gives the first probability in
{{READOUT_SWITCH_HISTORY}}. Conditioning on the split alone gives
the second. The exact fair-coin enumeration checks both results.
[@fig:readout-transfer] separates the static sign and balance tests
from the history test under switching.

![Omitting earlier readouts can hide dependence. The controls use a weighted square, unit paths, an adjacently paired square and the unit tetrahedral graph. Panel A shows consecutive closure with a surviving endpoint residual. Panel B compares the sign of marginal precision with a two-step covariance defect. Panel C compares a stationary square count failure with a complete-graph control. Panel D shows that alternating between balanced tetrahedral pairings can recover information about the first observation.](../../output/figures/fig_readout_transfer.png){#fig:readout-transfer width=100%}

## Closed surfaces leave harmonic covariance {#sec:surface-harmonic-transfer}

Use a connected closed orientable cellulation of genus $g$ with simple
face boundaries, each edge in two distinct incident faces, and a connected
dual. Let $B$ be the vertex incidence and $C$ the consistently signed face
boundary matrix. Each positive primal weight $u_e$ and dual weight $v_e$
defines a Gaussian as in [@prop:reciprocal-dual-weights]. In common
edge coordinates let $P$ and $Q$ denote their conductance-normalised
contrast covariance projectors.

::: {.proposition #prop:surface-harmonic-transfer}
The remainder $H=I-P-Q$ is positive semidefinite exactly when $u_e v_e$
is constant over the edges. In that case $H$ is the harmonic projector
of rank $2g$. For general weights, let $k=\operatorname{rank}(PQ)$.
The trace of $H$ is $2g$ and its rank is $2g+2k$.
:::

The row spaces are orthogonal exactly when
$B\operatorname{diag}(\sqrt{u_ev_e})C^\top=0$.
Cancellation at each corner of a simple face propagates the weight
product across a face and then across the connected dual, as in
[@prop:reciprocal-dual-weights]. Conversely constant product gives
orthogonality by $BC^\top=0$. Euler's formula and connectedness give
$\dim\operatorname{im}P=|V|-1$, $\dim\operatorname{im}Q=|F|-1$, and
$|E|-\dim\operatorname{im}P-\dim\operatorname{im}Q=2g$.
For $x$ in the primal row space, $x^\top Hx=-\|Qx\|^2$. Thus positivity
forces orthogonality. The orthogonal complement of the two row spaces
is the space of harmonic edge forms [@eckmann1944harmonische; @degoes2016exterior].

In the general case, $Hx=0$ implies $x=Px+Qx$, and applying the two
projectors again gives $PQx=QPx=0$. The kernel is the direct sum of
$\operatorname{im}P\cap\ker Q$ and $\operatorname{im}Q\cap\ker P$.
Each loses $k$ dimensions relative to its row space. This gives the
rank formula in [@prop:surface-harmonic-transfer] and explains why the
trace alone cannot diagnose a covariance projector.

The `surface-harmonic-covariance` probe checks a doubly periodic square
grid with {{TRANSFER_TORUS_CELLS}} vertices, edges and faces, respectively.
For unit weights the remainder is the orthogonal projection onto constant
horizontal and vertical circulations. Its diagonal is
{{TRANSFER_TORUS_UNIT_RESIDUAL}}. The probe also solves independently for
circulations with prescribed periods when reciprocal weights vary.
The `copied-surface-weight-obstruction` probe compares the changed edge
under reciprocal and copied weights. The corresponding remainder
diagonals are {{TRANSFER_TORUS_RECIPROCAL_RESIDUAL}} and
{{TRANSFER_TORUS_COPIED_RESIDUAL}}. Copying leaves the trace unchanged,
doubles the remainder rank, and gives a negative direction.

## Quadratic variance across root shells {#sec:root-quadratic-transfer}

For each $d\ge 3$, the $D_d$ shell consists of $\pm e_i\pm e_j$ for
$i<j$. Edges have squared length two. The $D_3$ shell is the
cuboctahedral IVM comparison, and the $D_4$ shell is the
twenty-four-cell [@cohn2007d4]. Evaluate trace-free real quadratic
forms on the unit vertex directions with Frobenius coefficient norm.
Equip the vertices with the unit-seam intrinsic Gaussian precision.

::: {.proposition #prop:root-quadratic-transfer}
The quadratic observation space is invariant under the shell Laplacian.
On diagonal and off-diagonal trace-free forms, the Gaussian
coefficient precisions are $2d(d-2)$ and $8(d-2)$, respectively.
Their covariance is isotropic exactly at $d=4$.
:::

The squared coordinate sums are equal in all directions, so each
trace-free form evaluates to a centred field. For its fourth moments
the sums of $x_i^4$ and $x_i^2x_j^2$ on the unit directions are $d-1$
and one. Sign changes cancel the odd products. Thus the Gram
factors on Frobenius unit forms are $d-2$ and two.
A neighbour changes one element of the support and keeps the sign
on the shared coordinate. Summing the diagonal form over neighbouring
supports and using the trace-free condition gives Laplacian
eigenvalue $2d$. A mixed coordinate product has neighbour sum zero
by sign cancellation, so its eigenvalue is the vertex degree
$4(d-2)$. This proves invariance and [@prop:root-quadratic-transfer]
by pulling the Laplacian back through the evaluation map. Projection
and restriction have the same precision on that invariant space.
The `root-shell-quadratic-precision` probe enumerates the unit-direction
frames, adds the squared seam differences, and checks each Laplacian
eigenfield for the dimensions {{TRANSFER_ROOT_DIMENSIONS}}. At the
twenty-four-cell both variances are {{TRANSFER_24CELL_QUADRATIC_VARIANCE}}.

## What a plane screens depends on the constraint {#sec:sum-constraint-transfer}

In integer coordinates the frequency-$n$ FCC boundary has even
coordinate sum and $\max(\|x\|_\infty,\|x\|_1/2)=n$.
The central planes $x_1=0$ and $x_1+x_2+x_3=0$, together with their
images under signed coordinate permutations, separate the strict sides
of any connected induced FCC graph with vertices on both sides. A neighbour
changes one coordinate by at most one and the signed sum by at most
two. The latter has even parity, so a single move cannot join opposite
strict signs in either case. On the shell at frequency $n$, the
axis plane cuts out a square perimeter with $4n$ records, and the
diagonal plane cuts out a hexagon with $6n$ records. The square
and triangular shell facets each give a connected lattice grid, and
adjacent facets meet. Thus the `fcc-plane-screen-transfer` claim uses
the same scalar seam-screening criterion as [@prop:central-plane-blanket]
at every positive integer frequency. Its second-shell record counts
are {{TRANSFER_FCC_SECOND_PLANE_RECORDS}}.

::: {.proposition #prop:sum-constraint-transfer}
Let nonempty, clamped records separate two nonempty sides in the
grounded scalar Gaussian. A global sum constraint on the free field
reintroduces cross covariance of rank one, even though there is no
crossing seam. Conditioning on a noisy field sum gives finite
conditional mutual information; conditioning on the exact sum makes
it infinite.
:::

Let $K_A,K_B$ be the two grounded precision blocks,
$u_A=K_A^{-1}\mathbf 1$, $u_B=K_B^{-1}\mathbf 1$, and
$a=\mathbf 1^\top u_A$, $b=\mathbf 1^\top u_B$. The zero-sum intrinsic
field conditioned on the records is the grounded field subject to
the remaining sum constraint. Gaussian conditioning on a linear constraint
[@rue2005gaussian; @bolin2021sparse] gives the cross covariance
$-u_Au_B^\top/(a+b+\tau^2)$ for sum-noise variance $\tau^2$.
For $\tau^2>0$ the mutual information is
$$
I(A;B\mid S,\text{sum record})=\frac12\log
\frac{(a+\tau^2)(b+\tau^2)}{\tau^2(a+b+\tau^2)}.
$$
For the exact sum, the individual half-field covariances remain
nonsingular, while their joint law lies on a hyperplane. Relative
entropy to the product of the half-field marginals is therefore infinite.
The two sums carry the cross dependence; residuals after Gaussian
regression on each side's sum are independent across the cut.

The noisy-sum dependence can grow with shell frequency. For either
strict side $A$, Cauchy–Schwarz gives
$a\ge |A|^2/(\mathbf 1^\top K_A\mathbf 1)$. The denominator counts seams
from the side to the recorded plane. The plane has $O(n)$ records of
bounded degree while each side has $\Theta(n^2)$ sites. Thus
$a=b=\Omega(n^3)$ by antipodal symmetry. At fixed positive sum-noise
variance, the determinant ratio in the information formula is at least
$a/(2\tau^2)$, so the conditional mutual information diverges with
frequency despite the absence of crossing seams.

The `centered-gaussian-screen-obstruction` probe checks
[@prop:sum-constraint-transfer] on the first two FCC boundaries. On
the second, unit sum noise gives determinant ratios
{{TRANSFER_FCC_SECOND_SUM_RATIOS}} for the two plane families. Grounding
records without a sum constraint leaves their half-fields independent.
[@fig:geometry-transfer] shows how dependence under a noisy global sum
and the recorded share of boundary sites vary with plane and frequency.

![Dual weights, lattice symmetry and global constraints each affect a different Gaussian observable. A shows the torus remainder at the
strengthened edge, {{TRANSFER_TORUS_RECIPROCAL_RESIDUAL}} under reciprocal
weights and {{TRANSFER_TORUS_COPIED_RESIDUAL}} under copied weights. B compares
diagonal and mixed trace-free quadratic coefficient variances, which coincide
on the twenty-four-cell ($D_4$). C measures cross-plane dependence when
conditioning on a noisy global sum after grounding the plane sites. D gives the
fraction of sites recorded by each plane family and boundary frequency.](../../output/figures/fig_geometry_transfer.png){#fig:geometry-transfer width=100%}
