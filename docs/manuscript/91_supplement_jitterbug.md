# Supplement: Fuller's Jitterbug and the carrier graph {#sec:jitterbug}

This supplement collects every result about Fuller's Jitterbug. The main
text compares the icosahedral OPH carrier with the cuboctahedral first shell
of the IVM as two fixed twelve-vertex graphs ([@sec:cuboctahedron];
[@sec:three-way-limits]). The Jitterbug joins them by a continuous motion of
one hinged linkage, and so raises three questions that the fixed comparison
cannot. Which graph on the moving joints should a seam model use? Which
Gaussian precision follows the motion? When do Gaussian reductions and
repair dynamics on the same graph continue to agree? The answers are
{{JITTERBUG_REGISTRY_ENTRIES}} registry entries, of which
{{JITTERBUG_REGISTRY_IDENTIFICATIONS}} are identifications and
{{JITTERBUG_REGISTRY_OBSTRUCTIONS}} are obstructions, listed in
[@tbl:jitterbug-ledger]. Each has a formal statement below, a proof or proof
sketch, and an account of what its executable probe computes.

For the geometric construction, follow the fixed bars, changing hull and
nearest pairs from [@sec:jitterbug-rigid-path] into [@sec:jitterbug-graph].
For inference at a held pose, the model is the centred Gaussian with
weighted graph Laplacian as precision [@sec:framework]. Fair binary repair
samples a seam in proportion to its conductance [@sec:lag-closure-transfer].
At a moving pose, test the covariance criterion against the *history* of
readouts [@prop:lag-closure-transfer; @prop:moving-readout-history].
At coalescence, specify whether the observation is a pair mean or a
pair load and which clock is held fixed [@sec:jitterbug-octahedral-reductions].

The terminology concordance gives the programme-specific reading of the
linkage objects [@tbl:ontology-jitterbug-linkage]. The final sections relate
the results to the main text [@sec:jitterbug-connections] and state which
assumptions govern the limits [@sec:jitterbug-limits].

| Entry | Kind and scope | Statement | What the probe computes |
|:----------------------------------------------|:----------------------|:------------------|:----------------------------------|
| `jitterbug-rigid-motion` | identification, `synergetics-oph` | [@prop:jitterbug-rigid-motion] | exact census of the three landmark poses; isomorphism of the hull graphs with the IVM shell and the carrier |
| `jitterbug-graph-obstruction` | obstruction, `synergetics-oph` | [@prop:jitterbug-graph-obstruction] | bar, hull, nearest-pair and contact counts at four poses; a supporting-plane hull test; exact equality of diagonal and bar at the regular pose |
| `jitterbug-weighted-precision` | identification, `three-way` | [@prop:jitterbug-weighted-precision] | spectrum, tree weight and contrast variances of the full weighted Laplacian at four weights |
| `jitterbug-coordinate-closure` | identification, `three-way` | [@prop:jitterbug-lag-defect]; [@prop:jitterbug-coordinate-closure] | the lag-two defect against the weighted vertex operator; eigenvector and chord-factor checks at the tuned poses |
| `jitterbug-nearest-only-obstruction` | obstruction, `three-way` | [@prop:jitterbug-chord-classes]; [@prop:jitterbug-nearest-only-obstruction] | chord-class polynomials, dimer components, null directions, both orders of coalescence and the sphere-contact threshold |
| `jitterbug-weight-policy-obstruction` | obstruction, `three-way` | [@prop:jitterbug-weight-policy-obstruction] | tuned, unit-hull and inverse-square weights at three poses past regularity |
| `jitterbug-octahedral-gaussian-limit` | identification, `three-way` | [@prop:jitterbug-octahedral-gaussian-limit] | the hard quotient of the bar Laplacian, the octahedral spectrum and contrasts, and finite-weight pair-mean variances |
| `jitterbug-pair-load-memory` | obstruction, `three-way` | [@prop:jitterbug-pair-load-memory] | every labelled binary state, unequal exits within one pair-load fibre and the stationary return witness |
| `jitterbug-averaged-repair-limit` | identification, `three-way` | [@prop:jitterbug-averaged-repair-limit] | every entry of the averaged generator, detailed balance, the mean operator and the count covariance |
| `jitterbug-moving-closure-obstruction` | obstruction, `three-way` | [@prop:jitterbug-moving-closure] | enumerated two-step covariances for six pose schedules against the residual formula |
| `jitterbug-augmented-lag-realization` | identification, `three-way` | [@prop:jitterbug-augmented-lag] | invariance of the six slots under both kernels and the Gaussian two-step covariance identity |
| `jitterbug-pair-projection-defect` | obstruction, `three-way` | [@prop:jitterbug-pair-projection] | precision blocks, an independently inverted marginal and enumerated pair-total lags at three weights |

: The Jitterbug entries of the registry, in registry order. Every
identification has status `exact-on-domain` and every obstruction has
status `obstructed`. Run `oph-fep-synergetics verify --key` with an entry to
see the values its probe reports. {#tbl:jitterbug-ledger}

## Fuller's construction and why it matters here {#sec:jitterbug-motivation}

Fuller calls the cuboctahedron the *vector equilibrium*. Its radial vectors
and its edges have one common length, and its vertices are the first shell
of the close-packed IVM ([@sec:framework]). The Jitterbug is the same figure
built from its equilateral triangles alone, hinged at their shared vertices,
with the square openings left free. Twisting the triangles about their own
axes contracts the assembly. Fuller's illustration follows it from the open
cuboctahedron through a regular icosahedral configuration to an octahedral
limit, in which the triangles become the faces of an octahedron
[@fuller1975synergetics, §§460.01–460.08 and fig. 460.08]. Edmondson gives
an expository account of the transformation within Fuller's geometry
[@edmondson1987fuller].

The motion has also been studied as a mechanism. Verheyen classifies the
Jitterbug transformers and analyses their motions
[@verheyen1989jitterbug]. Stachel constructs this branch by dividing the
edges of an octahedron and rescaling so that the attached triangles remain
rigid [@stachel1994heureka, pp. 447–449]. Fuller also describes a
continuation past the octahedron, which Stachel analyses as a separate
motion [@fuller1979synergetics2, §938.14; @stachel1994heureka]. Only the
branch from the cuboctahedron to the octahedron is followed here.

The comparison in the main text explains why the Jitterbug needs separate
treatment. Sharing twelve vertices does not identify the cuboctahedral shell
with the carrier: the two solids differ in contact graph, spanning-tree
number, volume and symmetry ([@sec:cuboctahedron];
[@sec:three-way-limits]). The Jitterbug seems to
reconcile them, since both are poses of one linkage with the same labelled
joints. This supplement tests that reading. Geometry confirms it in one
sense, because the regular icosahedral pose has exactly the carrier's
incidence ([@prop:jitterbug-rigid-motion]). It fails in another, because the
linkage has only its bars, and the remaining carrier seams are hull edges
that no bar supplies ([@prop:jitterbug-graph-obstruction]). The later
results follow from taking that gap seriously. A seam model on the moving
joints must choose a graph and its conductances, and the choice decides
which Gaussian and repair statements survive the motion.

Four graphs on the same joints recur below. The *bars* are the sides of the
rigid triangles and keep their incidences throughout. The *hull edges* are
the edges of the convex hull of the joints at a given pose. The *nearest
pairs* are the pairs of distinct joints at minimum distance. The *contacts*
are the touching pairs when equal spheres are centred on the joints.
[@fig:jitterbug] draws the bars and the hull at a common bar length, and the
poster in [@fig:ga-jitterbug] summarises the whole supplement on one page.

The results divide the branch into six phases, listed by decreasing pose
parameter $t$ of [@def:jitterbug-linkage] with $\tau=(\sqrt5-1)/2$. They
organise the rest of the supplement.

- **Vector equilibrium, $t=1$.** The bars are at once the hull edges, the
  nearest pairs and the outer sphere contacts, and the tuned matching
  conductance is zero ([@prop:jitterbug-rigid-motion];
  [@prop:jitterbug-coordinate-closure]).
- **Twisting, $\tau<t<1$.** Each square opening folds along a short
  diagonal, which becomes a hull edge while it is still longer than every
  bar, and the outer spheres separate ([@prop:jitterbug-graph-obstruction]).
- **Regular icosahedron, $t=\tau$.** All hull edges have the bar length, the
  hull is the OPH carrier, and the tuned conductance is one, so the tuned
  seam model is the unit carrier ([@prop:jitterbug-rigid-motion];
  [@prop:jitterbug-coordinate-closure]).
- **Past regularity, $t<\tau$.** The diagonals are the only nearest pairs,
  the nearest-pair graph splits into dimers, and the unit hull loses lag
  closure ([@prop:jitterbug-nearest-only-obstruction];
  [@prop:jitterbug-weight-policy-obstruction]).
- **Contact of the diagonals, $t^2={{JITTERBUG_SPHERE_CONTACT_THRESHOLD_SQUARED}}$.**
  The outer spheres on each matching pair touch, and below this pose they
  overlap ([@sec:jitterbug-after-icosahedron]).
- **Octahedral limit, $t\to0$.** The matching pairs coalesce, the tuned
  conductance diverges, and the Gaussian and repair limits separate
  ([@sec:jitterbug-octahedral-reductions]). Moving readouts and finite pair
  means test the approach to this limit ([@sec:jitterbug-moving];
  [@sec:jitterbug-finite-projection]).

## The fixed-bar coordinates {#sec:jitterbug-rigid-path}

The joints are labelled once and keep their labels for the whole motion.
The definition fixes the coordinates, the rigid triangles and the candidate
extra seams.

::: {#def:jitterbug-linkage .definition}
Label the **joints** by triples $(i,\sigma,s)$ with an axis $i$ taken
cyclically from the three coordinate axes and signs $\sigma,s\in\{\pm1\}$.
At **pose** $t\in[0,1]$ the unscaled joint $(i,\sigma,s)$ has coordinate
zero on axis $i$, coordinate $\sigma$ on axis $i+1$ and coordinate $st$ on
axis $i+2$. For each sign triple $\epsilon$ the **rigid triangle**
$T_\epsilon$ consists of the joints $(i,\epsilon_{i+1},\epsilon_{i+2})$, one
for each axis $i$, and its sides are **bars**. The **short matching** pairs
each joint $(i,\sigma,s)$ with $(i,\sigma,-s)$. A **seam model** at a pose
gives every bar unit conductance and every matching pair a common
conductance $w\geq0$.
:::

There are {{JITTERBUG_RIGID_TRIANGLES}} rigid triangles and
{{JITTERBUG_RIGID_BARS}} bars. A joint $(i,\sigma,s)$ lies in $T_\epsilon$
exactly when $\epsilon_{i+1}=\sigma$ and $\epsilon_{i+2}=s$, so each joint
lies in two triangles, which share that joint and no bar. The pose $t$ is
the ratio of the smaller to the larger nonzero coordinate of every joint,
and the contraction runs from $t=1$ to $t=0$. For a chosen bar length
$\ell$ set
$$
a=\frac{\ell}{\sqrt{2(1+t^2-t)}},\qquad b=ta,\qquad 0\le t\le1,
$$
and multiply every unscaled joint by $a$. For each sign triple
$\epsilon=(\epsilon_x,\epsilon_y,\epsilon_z)$ the three scaled joints of
$T_\epsilon$ are $(0,\epsilon_y a,\epsilon_z b)$,
$(\epsilon_x b,0,\epsilon_z a)$ and $(\epsilon_x a,\epsilon_y b,0)$. Their
pairwise squared distances are $2(a^2+b^2-ab)=\ell^2$, so every triangle
stays equilateral with side $\ell$. Each joint of $T_\epsilon$ satisfies
$\epsilon\cdot x=a+b$, so the triangle lies in a plane with fixed normal
$\epsilon$ and has centroid $(a+b)\epsilon/3$. As the assembly contracts,
each triangle turns about its body-diagonal axis while its centroid slides
along that axis. A coordinate reflection exchanges this branch with the one
obtained by interchanging the cyclic convention.

All joints lie on one sphere about the origin, with squared radius
$R^2=a^2(1+t^2)$. The squared ratio of bar length to radius is
$$
\frac{\ell^2}{R^2}=2-\frac{2t}{1+t^2}.
$$
It equals {{KISSING_CUBOCTAHEDRON_EDGE_RATIO_SQUARED}} at the cuboctahedron
and $2-2\sqrt{5}/5\approx{{KISSING_ICOSAHEDRON_EDGE_RATIO_SQUARED}}$ at the
regular icosahedron, the two squared edge-to-radius ratios of the kissing
comparison in [@sec:quadray]. The linkage therefore moves from the touching
arrangement of close packing to the arrangement with gaps between the outer
spheres.

::: {.proposition #prop:jitterbug-rigid-motion}
The fixed-length linkage has {{JITTERBUG_RIGID_TRIANGLES}} rigid
triangles and {{JITTERBUG_RIGID_BARS}} labelled bars. Its initial joints
at $t=1$ form the cuboctahedral FCC shell up to scale. At
$t=(\sqrt5-1)/2$ their convex hull is a regular icosahedron, which has
the incidence of the OPH carrier. At $t=0$ the joint pairs coalesce
to the {{JITTERBUG_OCTAHEDRAL_JOINTS}} vertices of a regular octahedron
and the bars occupy {{JITTERBUG_OCTAHEDRAL_EDGES}} distinct edge
positions.
:::

At $t=1$ the unscaled joints are all vectors with one zero coordinate and
two coordinates of unit modulus. These are the twelve neighbour moves of the
FCC lattice up to scale, the vector equilibrium of [@sec:framework]. Every
bar has unscaled squared length two there, which is the minimum squared
distance on that shell, so the bar graph is the shell's neighbour graph.
The bars keep their incidences, so the bar graph is this cuboctahedral
graph at every pose. The parameter $\tau=(\sqrt5-1)/2$ satisfies
$\tau^2+\tau-1=0$. At $t=\tau$ the joints are the cyclic permutations of
$(0,\pm1,\pm\tau)$, the standard
golden-rectangle coordinates of a regular icosahedron up to reflection and
scale. At $t=0$ each joint lies at $\pm e_{i+1}$, so the joints
$(i,\sigma,\pm1)$ coincide in pairs at the six octahedral vertices and every
octahedral edge carries two bars.

The `jitterbug-rigid-motion` probe checks each landmark in
[@prop:jitterbug-rigid-motion] in exact arithmetic, using rationals at $t=1$
and $t=0$ and the quadratic field $\mathbb{Q}(\sqrt5)$ at $t=\tau$. It
derives the convex hull from the vertices by an exact facet computation and
confirms that every bar has length $\ell$ and that every rigid triangle,
with its outward orientation, is a hull facet. It then tests the hull graph
at $t=1$ for isomorphism with the IVM shell adjacency and the hull graph at
$t=\tau$ for isomorphism with OPH's derived carrier. At the octahedral limit
it records the coalesced vertices, the distinct bar positions and a
multiplicity of two for every bar position, and at all three landmarks it
records the triangular and square facets of the hull. The limit describes
coincidence of joints and of bars, not a new linkage.

## Bars, hull edges and nearest pairs {#sec:jitterbug-graph}

Every comparison below starts from the distances between labelled joints.
Because each joint is affine in $t$, every squared chord is a quadratic
polynomial in $t$, and only five polynomials occur.

::: {.proposition #prop:jitterbug-chord-classes}
Before scaling, every pair of distinct joints has one of the squared chords
$$
4t^2,\qquad 4,\qquad 4(1+t^2),\qquad 2(1+t^2-t),\qquad 2(1+t^2+t).
$$
The first three classes join joints with the same zero coordinate and the
last two join joints with different zero coordinates. The short matching is
exactly the first class and the bars are exactly the fourth.
:::

For joints with the same zero coordinate, flipping the small sign gives
$(2st)^2=4t^2$, flipping the large sign gives $(2\sigma)^2$ and flipping
both gives their sum $4(1+t^2)$. For joints $(i,\sigma,s)$ and
$(i+1,\sigma',s')$, the differences are $-s't$, $\sigma$ and
$st-\sigma'$ on the axes $i$, $i+1$ and $i+2$, giving squared chord
$2(1+t^2-s\sigma't)$. The two joints share the
nonzero slot $i+2$, and the chord is the shorter one exactly when the signs
in that slot agree. Each joint has two such partners on each neighbouring
axis, giving four bars per joint, which are the sides of its two triangles.
These cases exhaust all pairs. The `jitterbug-nearest-only-obstruction`
probe recovers each class polynomial from the joint coordinates at the two
ends of the branch and checks that the classes and their multiplicities
match the measured chords at every sampled pose. It also confirms that the
bar polynomial selects exactly the bars and the matching polynomial exactly
the short matching.

For $0<t<1$, the four joints that bounded the square opening towards the
positive $x$ axis are $(a,\pm b,0)$ and $(b,0,\pm a)$. They are now skew.
The plane $x+(1-t)z=a$ contains $(a,b,0)$, $(a,-b,0)$ and $(b,0,a)$, and
every other joint lies strictly on the side of the origin. The plane
$x-(1-t)z=a$ does the same for $(a,b,0)$, $(a,-b,0)$ and $(b,0,-a)$. The two
hull triangles therefore share the short diagonal from $(a,b,0)$ to
$(a,-b,0)$, which is a matching pair. Each rigid triangle is also a facet,
since a joint satisfies $\epsilon\cdot x\le a+b$ with equality only on
$T_\epsilon$. Sign changes and cyclic permutations give two new hull
triangles at each former opening. The rigid and new triangles have the bars
and the six diagonals as edges, and each edge lies in exactly two of them,
so together they close up into the whole boundary of the hull. Each joint
lies on exactly one diagonal.

::: {.proposition #prop:jitterbug-graph-obstruction}
At every interior point of the branch the convex hull includes the
fixed bar graph and a perfect matching of short diagonals. The short
diagonal reaches the bar length exactly at $t=(\sqrt5-1)/2$.
At that point all {{JITTERBUG_ICOSAHEDRAL_EDGES}} hull edges have the
same length, including {{JITTERBUG_MATCHING_EDGES}} absent from the
physical linkage.
:::

By [@prop:jitterbug-chord-classes], the squared ratio of diagonal to bar is
$2t^2/(1+t^2-t)$, and its difference from one has the sign of $t^2+t-1$. The
ratio is greater than one before the icosahedral configuration and less than
one after it. The matching is already present as hull edges before the
ratio reaches one, so the hull acquires the carrier's extra seams while they
are still longer than every bar. At the regular icosahedron all hull edges
are nearest pairs. Fuller identifies the additional connections needed to
brace this configuration [@fuller1979synergetics2, §938.13]. The fixed-bar
construction also differs from a central-sphere deformation: keeping the
outer spheres touching a fixed central sphere requires a
configuration-dependent rescaling [@kusner2018spheres, §5.5].

| Pose | Bars, hull edges, nearest pairs and outer contacts |
|:----------------------------------------|:-----------------------------------|
| cuboctahedron, $t=1$ | {{JITTERBUG_INCIDENCES_CUBOCTAHEDRON}} |
| contracting branch, $t=3/4$ | {{JITTERBUG_INCIDENCES_INTERMEDIATE}} |
| regular icosahedron, $t=\tau$ | {{JITTERBUG_INCIDENCES_ICOSAHEDRON}} |
| past regularity, $t=3/5$ | {{JITTERBUG_INCIDENCES_CONTRACTED}} |

: Edge counts of four graphs on the labelled joints at four poses, as
computed by the `jitterbug-graph-obstruction` probe. Outer contacts use the
sphere protocol of [@sec:jitterbug-after-icosahedron]. {#tbl:jitterbug-incidences}

[@tbl:jitterbug-incidences] shows the separation of the four graphs. The bar
graph never changes. The hull gains the diagonals as soon as the openings
twist and keeps them until the pairs coalesce. The nearest pairs follow the
bars, then coincide with the hull at the regular pose, then shrink to the
diagonals alone. Among these poses the outer spheres touch only at the
vector equilibrium, where they touch along the bars;
[@sec:jitterbug-after-icosahedron] finds a second contact pose between the
diagonals past regularity. The
`jitterbug-graph-obstruction` probe computes the four counts at each pose,
compares the exact hull with the bars together with the designated
diagonals, confirms the squared diagonal length $4t^2$, and checks that the
bar and diagonal lengths agree exactly in $\mathbb{Q}(\sqrt5)$ at the
regular pose.

![Fuller's Jitterbug keeps its bars fixed as hull-diagonal lengths and the covariance-preserving conductance change. A: the bars keep their incidences,
and dashed lines mark the hull diagonals. Beyond the regular icosahedron the
diagonals are shorter than the bars. B: the length ratio. C: the conductance
that preserves coordinate lag covariance against inverse-square weighting and
the dotted unit baseline.](../../output/figures/fig_jitterbug.png){#fig:jitterbug width=100%}

## Which seam precision follows the motion? {#sec:jitterbug-inference}

Keep unit conductance on the bars and assign conductance $w\ge0$ to each
matching pair, as in [@def:jitterbug-linkage]. This is a choice of seam
model, not a consequence of the linkage. Write
$L(w)=L_{\mathrm{B}}+wL_{\mathrm{M}}$ for the bar and matching Laplacians and
$W=24+6w$ for the total conductance. In the intrinsic scalar Gaussian the
precision on the centred vertex space is $L(w)$. For weighted fair binary
repair, sample each seam with probability proportional to its weight and
use a fair coin, so that the mean vertex operator is $P=I-L(w)/(2W)$. The
Gaussian and repair descriptions then share one Laplacian, as in
[@prop:lag-closure-transfer]. At $w=0$ the model is the shell's neighbour
graph and at $w=1$ it is the unit carrier.

Signed coordinate symmetries split the vertex fields. Central inversion
sends $(i,\sigma,s)$ to $(i,-\sigma,-s)$ and preserves the bars and the
matching, so the spaces of even and odd fields under it are invariant under
$L(w)$. The centred even fields are of two types.
Fields constant on each class of joints with the same zero coordinate have
no matching energy, and their trace-free part gives eigenvalue
{{JITTERBUG_EVEN_DIAGONAL_EIGENVALUE}} with multiplicity two. Fields of the
form $(i,\sigma,s)\mapsto d_i\sigma s$ change sign across every matching
pair, and their bar neighbours cancel, giving eigenvalue $4+2w$ with
multiplicity three. The odd fields are spanned by *slots*. For each spatial
axis, the large slot equals the large sign on the four joints whose large
coordinate lies on that axis and vanishes elsewhere, and the small slot is
defined in the same way from the small sign. Each slot has squared norm
four. Each axis contributes one small and one large slot, and $L(w)$ acts
on that pair, in the order small then large, by the same symmetric matrix
$$
K(w)=\begin{pmatrix}4+2w&-2\\-2&4\end{pmatrix}.
$$
The eigenvalues of $K(w)$ are $4+w\pm\sqrt{w^2+4}$, each occurring once per
axis.

::: {.proposition #prop:jitterbug-weighted-precision}
The matching-pair contrast variances for the bar-only network and the
unit-conductance icosahedral network are
{{JITTERBUG_MATCHING_VARIANCES}}, respectively. The centred precision
determinant increases by a factor of
{{JITTERBUG_PRECISION_RATIO}}. With bar-only precision it is constant
throughout the motion.
:::

The symmetry decomposition gives
$$
\det{}'L(w)=36(4+2w)^3(12+8w)^3 ,
$$
where $\det{}'$ is the product of the nonzero eigenvalues and
$12+8w=\det K(w)$. At $w=0$ the eigenvalues reduce to the cuboctahedral
spectrum and at $w=1$ to the carrier spectrum of [@prop:spectrum]. By the
weighted matrix-tree theorem [@kirchhoff1847auflosung], dividing by the
number of joints gives the conductance-weighted spanning-tree sum
$3(4+2w)^3(12+8w)^3$. It equals {{CUBOCTAHEDRON_SPANNING_TREES}} at $w=0$,
the cuboctahedral count, and {{CARRIER_TREE_NUMBER}} at $w=1$, the carrier
count of [@prop:tree]. Their quotient is the determinant ratio in
[@prop:jitterbug-weighted-precision].

Differentiating the log determinant with respect to $w$ gives the trace of
$L(w)^{+}L_{\mathrm{M}}$, which is the sum of the contrast variances across
the six matching pairs. They are equal by symmetry, so each variance is
$$
\frac{1}{4+2w}+\frac{4}{12+8w},
$$
which gives both values in [@prop:jitterbug-weighted-precision]. The
entropy decrease of the centred Gaussian from $w=0$ to $w=1$ is half the log
of the determinant ratio. The bar-only precision does not involve $t$, so
the determinant is constant along the motion when no matching conductance
is added. The `jitterbug-weighted-precision` probe assembles the weighted
Laplacian from the geometric edge lists at $w\in\{0,\tfrac12,1,2\}$. It
checks the spectrum through exact traces of integer matrix powers, which
determine the characteristic polynomial by Newton's identities, the tree
weight by a grounded cofactor, and the bar and matching contrasts by an
exact Green matrix.

The geometric coordinates are odd fields. Before scaling, the coordinate
field on one axis is the large slot plus $t$ times the small slot, with
coefficient vector $(t,1)$ in the small-then-large order. Its companion
$(1,-t)$ spans the rest of that axis block. The following proposition gives
the second moments of the coordinate readout under weighted fair repair for
every pose and every weight.

::: {.proposition #prop:jitterbug-lag-defect}
Fix a pose $0<t\le1$ and a weight $w\ge0$, and observe the summed
coordinates of the occupied joints under weighted fair repair on a uniform
binary load shell. Each coordinate has normalised lag-one covariance
$1-\kappa/(2W)$, where
$$
\kappa=4+\frac{2wt^2-4t}{1+t^2},
$$
and normalised lag-two defect
$$
\left(\frac{wt+t^2-1}{(1+t^2)\,W}\right)^2 .
$$
:::

In an axis block, write $b_t=(t,1)$ and $v_t=(1,-t)$. A short calculation
gives $K(w)b_t=\kappa b_t+2(wt+t^2-1)v_t/(1+t^2)$. By
[@prop:lag-closure-transfer], the lag-two defect is the squared norm of the
component of $Pb_t$ orthogonal to $b_t$, divided by the squared norm of
$b_t$. That component is $-(wt+t^2-1)v_t/((1+t^2)W)$, and $v_t$ and $b_t$
have the same norm. The lag-one covariance is the Rayleigh quotient of $P$
at $b_t$. Neither quantity depends on the binary load, because the centred
occupancy covariance of a uniform load shell is a multiple of the centred
projector. The `jitterbug-coordinate-closure` and
`jitterbug-weight-policy-obstruction` probes compare the defect in
[@prop:jitterbug-lag-defect] with the projection of the full weighted
vertex operator at every sampled pose and weight. The test suite also
recovers the defect from binary transition probabilities.

::: {.proposition #prop:jitterbug-coordinate-closure}
At each pose with distinct joints, $0<t\le1$, the geometric coordinate
readout has exactly Gaussian Markov lag covariances if and only if
$w=1/t-t$. The weight is zero at the cuboctahedron, is unit at the regular
icosahedron and rises without bound as the octahedral pairs coalesce.
With bar length two, the factors relating squared chord length to
lowest-mode contrast variance at the two landmarks are
{{JITTERBUG_CHORD_FACTORS}}, respectively.
:::

By [@prop:jitterbug-lag-defect] the defect vanishes exactly when
$wt+t^2-1=0$, that is $w=1/t-t$, and then $b_t$ is an eigenvector of $K(w)$
with eigenvalue $4-2t$. The other eigenvalue in the block is $4+2/t$. Both
the even eigenvalues and $4+2/t$ exceed $4-2t$ for $0<t\le1$, so at that
weight the geometric coordinates span the lowest positive eigenspace. At
every other weight the defect is positive, and [@prop:lag-closure-transfer]
then excludes a Gaussian Markov match of the same readout. Write
$c=4(1+t^2)$ for the common squared norm of the unscaled coordinate columns.
The lowest-mode contrast variance of a pair is its unscaled squared chord
divided by $c(4-2t)$. Rescaling to bar length two multiplies squared chords
by $2/(1+t^2-t)$, so the chord-to-variance factor is
$$
\frac{8(1+t^2)(4-2t)}{1+t^2-t}.
$$
At $t=1$ the tuned weight vanishes and the model is the shell graph, and at
$t=\tau$ it is the unit carrier. The two factors in
[@prop:jitterbug-coordinate-closure] are therefore those of the main text,
{{FCC_CHORD_FACTOR}} for the FCC shell in [@prop:fcc-spectral-geometry] and
{{CHORD_VARIANCE_FACTOR}} for the carrier in
[@prop:carrier-spectral-chords]. The tuned family interpolates between the
two spectral readings of chord length.

The `jitterbug-coordinate-closure` probe evaluates six cases: the
cuboctahedron with bars only, the pose $t=3/4$ with bars only, with the
tuned weight and with the unit hull, and the regular pose with bars only and
with the unit hull. In the three tuned cases it confirms that the
coordinates are eigenvectors of the weighted Laplacian, that the
chord factor holds for every pair of joints, and that the defect is zero. In
the three untuned cases it confirms a positive defect with the exact value
from [@prop:jitterbug-lag-defect]. The match is a statement about second
moments under the stated weighted protocol. Higher-order repair statistics
require separate comparisons, as [@sec:jitterbug-octahedral-reductions]
shows.

## Past the regular icosahedron {#sec:jitterbug-after-icosahedron}

Below $\tau$ the joints are still distinct and the hull keeps the carrier
incidence. The diagonals, which until now competed with the bars for
shortest distance, form the entire nearest-pair graph.

::: {.proposition #prop:jitterbug-nearest-only-obstruction}
For $0<t<\tau$, the numbers of hull and nearest-pair edges are
{{JITTERBUG_CONTRACTED_EDGE_COUNTS}}, respectively. The nearest-pair
graph consists of disjoint dimers. Fair repair on those seams preserves
each pair total, and a Gaussian using those seams leaves
{{JITTERBUG_CENTRED_NULLITY}} null directions after global centering.
Collapsing the nearest pairs and rebuilding nearest pairs after collapsing
give edge counts {{JITTERBUG_METRIC_FIRST_VS_COLLAPSE_FIRST_EDGES}},
respectively.
:::

By [@prop:jitterbug-chord-classes], the bars realise the smaller of the two
cross-axis chords, and the diagonal is shorter than the bar exactly when
$t^2+t-1<0$, that is, for $t<\tau$. The other same-axis chords are at least
four, the longer cross-axis chord exceeds the bar, and the diagonal's
squared chord $4t^2$ is smaller than four, so the diagonals are the unique
nearest pairs. They form a perfect matching, and the hull edge set is
unchanged from [@prop:jitterbug-graph-obstruction]. A Laplacian on disjoint
dimers has one zero mode per dimer, and global centering removes only one of
them. A fair repair attempt on a dimer seam either exchanges the two loads
of that dimer or leaves them in place, so every dimer total is conserved. At
the limit each dimer collapses
to a single site, so collapsing the nearest graph sends its edges to loops
and leaves no edge between distinct sites. Recomputing nearest pairs on the
distinct octahedral sites instead finds the octahedral edges, which are the
doubled bar positions. Contraction and metric graph construction therefore
do not commute.

The `jitterbug-nearest-only-obstruction` probe tests these claims at
$t=3/5$. It counts the hull and nearest-pair edges, finds the components of
the nearest graph, computes the centred null space, and applies both orders
of operation at the octahedral limit. It also checks on the enumerated
binary states that repair on the matching conserves every pair load.

Sphere contact imposes a different threshold. Centre spheres of radius $R/2$
at the joints and one of the same radius at the origin, so that every outer
sphere touches the central one. Two outer spheres touch when their squared
chord equals $R^2$, which is $1+t^2$ before scaling, and overlap when it is
smaller. By [@prop:jitterbug-chord-classes], the bars exceed the threshold
by $(1-t)^2$, so the outer spheres touch along the bars only at $t=1$, the
close-packed arrangement. Every chord other than the short flip stays above
the threshold on the open post-icosahedral branch. For the short flip the
squared margin is $3t^2-1$. Outer contacts therefore first occur at
$t^2={{JITTERBUG_SPHERE_CONTACT_THRESHOLD_SQUARED}}$, between the
{{JITTERBUG_THRESHOLD_CONTACT_COUNT}} matching pairs, and the same pairs
overlap below that point while the joints remain distinct. At $t=3/5$ and
$t=1/2$ the numbers of overlapping pairs are
{{JITTERBUG_SPHERE_OVERLAP_COUNTS}}, respectively. The probe evaluates the
sign of every chord's margin exactly at the threshold, where the parameter
is irrational. This extends the distance comparison of the
cuboctahedron-to-icosahedron sphere protocol [@kusner2018spheres, §5.5]. The
contact threshold, the regular pose and the coalescence of the pairs are
three different landmarks on the same branch.

Past the regular pose a seam model must choose weights for the diagonals.
Two rules suggest themselves: keep the unit hull of the carrier, or weight
each diagonal by the inverse square of its length relative to the bars.

::: {.proposition #prop:jitterbug-weight-policy-obstruction}
Past the regular pose, a unit-weight hull fails the coordinate lag
test. Inverse-square weighting closes at $t=1/2$ and fails at every
other strictly post-icosahedral pose. At $t=1/2$ the tuned weight is
{{JITTERBUG_HALF_POSE_WEIGHT}} and the normalised one-attempt
retention of a coordinate readout is {{JITTERBUG_HALF_POSE_RETENTION}}.
At the same pose the unit-weight hull defect is
{{JITTERBUG_UNIT_HULL_HALF_DEFECT}}. At $t=1/3$ the inverse-square
defect is {{JITTERBUG_INVERSE_SQUARE_THIRD_DEFECT}}.
:::

Both alternatives in [@prop:jitterbug-weight-policy-obstruction] keep the
bars at unit conductance. With $w=1$ the numerator in
[@prop:jitterbug-lag-defect] is $t^2+t-1$, which vanishes only at the
regular pose. From the chord ratio, inverse-square weighting gives
$w_{\mathrm{length}}=(1+t^2-t)/(2t^2)$. Its difference from the tuned weight
factors as $(2t-1)(t^2+t-1)/(2t^2)$, so it agrees with the tuning only at
$t=1/2$ and at the regular pose. At $t=1/3$ the inverse-square weight is
{{JITTERBUG_INVERSE_SQUARE_THIRD_WEIGHT}}. In contrast, the tuned weights
$w=1/t-t$ keep the coordinate space invariant at all distinct-joint poses.
The `jitterbug-weight-policy-obstruction` probe samples the tuned, unit and
inverse-square rules at $t=1/2$, the tuned and unit rules at $t=1/4$, and
the inverse-square rule at $t=1/3$. It checks each lag defect by projecting
the full weighted transition matrix, confirms the eigenvector and chord
factor at the tuned half-ratio pose, and confirms that inverse-square
weighting coincides with the tuning there.

## Moving poses and the missing coordinate {#sec:jitterbug-moving}

The closure in [@prop:jitterbug-coordinate-closure] compares repeated
attempts at a fixed geometry. An observer of the moving linkage would
instead read the coordinates while the pose changes. Consider three
observation times at poses $a,b,c$ with $0<t\leq1$ for each pose ratio $t$,
allowing repeats. Use one fair binary repair attempt at each departure pose,
first $a$ and then $b$. At each attempt the bars have unit conductance and
the matching uses the tuned weight $w(t)=1/t-t$ of that pose. Each repair
kernel preserves the uniform law on the two-token shell, so the same uniform
law holds at all three times when used initially. The protocol sets the
poses and attempt times independently of the repair outcomes.

::: {.proposition #prop:jitterbug-moving-closure}
Let $Y_t$ be the sum of the two occupied unscaled joint positions at pose $t$.
For the protocol above, write $C_{ij}$ for their cross-covariance divided by
{{JITTERBUG_MOVING_COVARIANCE_SCALE}}. The normalised Gaussian Markov
covariance residual at the middle pose is
$$
C_{02}-C_{01}C_{11}^{-1}C_{12}
=\rho(a)\sigma(b)\,\frac{(a-b)(c-b)}{1+b^2}\,I_3,
$$
where $\rho(t)=1-(4-2t)/(2W_t)$,
$\sigma(t)=1-(4+2/t)/(2W_t)$, and $W_t=24+6w(t)$.
It is strictly negative on the diagonal during strict contraction
$a>b>c>0$, and also during strict expansion $0<a<b<c$. A reversal
with unequal legs gives a positive diagonal residual. Holding either
leg fixed gives zero.
:::

[@prop:jitterbug-moving-closure] is an instance of
[@prop:moving-readout-history], with readouts $U_0=b_a$, $U_1=b_b$ and
$U_2=b_c$ in each axis block. The stationary covariance of the binary
occupancy vector is a quarter of the stated scale times the centred
projector, and a coordinate axis uses two disjoint slots, each of squared
norm four. In the axis block, tuned mean repair at pose $t$ has eigenvectors
$b_t$ and $v_t$ with eigenvalues $\rho(t)$ and $\sigma(t)$. Conditioning a
Gaussian on the middle coordinate removes the component along $b_b$, which
leaves $v_bv_b^{\mathsf T}/(1+b^2)$. The residual is therefore
$$
\rho(a)\,\sigma(b)\,\frac{(b_a^{\mathsf T}v_b)(v_b^{\mathsf T}b_c)}{1+b^2},
\qquad b_a^{\mathsf T}v_b=a-b,\quad v_b^{\mathsf T}b_c=c-b .
$$
Both retention factors are positive, so the sign is that of $(a-b)(c-b)$,
which gives every case of the proposition. For positions scaled to a fixed
bar length, the residual is multiplied by the positive scale factors of the
first and last poses. If the departure poses are held for $m$ and $n$
attempts, the factors become $\rho(a)^m$ and $\sigma(b)^n$, so the sign
persists for finite attempt counts, including zero. The residual comes from
the changing observation subspace, not from the repair rule: every kernel
in the protocol is individually tuned.

The `jitterbug-moving-closure-obstruction` probe enumerates all
{{JITTERBUG_MICROSTATE_COUNT}} binary states and both weighted transition
matrices. It uses six schedules: strict contraction, a frozen pose, a hold
on each leg, strict expansion and a reversal. It checks the uniform
stationarity of each kernel, the isotropy of every coordinate covariance,
and the residual formula against the enumerated covariances. At the three
post-icosahedral contraction poses {{JITTERBUG_MOVING_POSES}}, the normalised
residual is {{JITTERBUG_MOVING_DEFECT}}. Expansion through the same poses
gives {{JITTERBUG_EXPANDING_DEFECT}}. The reversal control gives
{{JITTERBUG_REVERSAL_DEFECT}}, and the frozen pose and both holds give zero.
A Gaussian process on the measured coordinates would require zero
conditional covariance between the endpoints given the middle observation.
[@fig:jitterbug-observation-limits] shows the signed test as the final pose
varies.

::: {.proposition #prop:jitterbug-augmented-lag}
Retaining both sign-supported slots for each of the three spatial axes
gives a fixed {{JITTERBUG_ODD_READOUT_DIMENSION}}-dimensional readout.
For any sequence of nonnegative closing weights, this readout admits a
Gaussian Markov process with the same linear lag covariances as fair repair.
Any fixed linear readout space that contains all three geometric coordinates
at two distinct poses must contain these six dimensions.
:::

Both the bar and matching kernels leave the six slots in
[@prop:jitterbug-augmented-lag] invariant, since each maps the pair of slots
of every axis into itself. After normalising their common stationary
covariance to the identity, the transition restricted to the slots is a
symmetric contraction $A_i$ at step $i$. A Gaussian recursion with
transition $A_i$ and independent innovations of covariance $I-A_i^2$
preserves the identity as its marginal covariance. Its cross-covariances are
the same products of the restricted transitions that compute the repair
cross-covariances. This is a time-dependent linear state-space
representation [@kalman1960filtering]. For the dimension bound, two
distinct poses give independent vectors $b_t$ and $b_{t'}$ in each axis
block, so a fixed space containing the coordinates at both poses contains
both slots of every axis. In the language of [@prop:moving-readout-history],
the six slots are therefore the smallest fixed invariant space containing
the coordinate readouts of any schedule with two distinct poses. The
`jitterbug-augmented-lag-realization` probe checks that the six-slot basis
is centred with isotropic covariance, that both constituent kernels preserve
its span, and that the two-step covariance identity holds for every schedule
of the moving probe. The agreement concerns second moments.

The normalised formulas also hold for any uniform fixed binary load with
$1\leq k\leq11$. The centred occupancy covariance scales by
$k(12-k)/(12\cdot11)$, and the linear mean repair is unchanged. The
enumerated probes use $k=2$.

## Two reductions at the octahedral limit {#sec:jitterbug-octahedral-reductions}

As $t$ tends to zero, the tuned weight $1/t-t$ diverges and the matching
pairs coalesce. Two different reductions describe the limit, one for the
Gaussian and one for repair. Let $D$ copy one value at each octahedral site
onto its pair of joints. The matching Laplacian is zero on the range of $D$
and acts as twice the identity on pair differences. Sending $w$ to infinity
confines the centred Gaussian to fields of the form $x=Du$.

::: {.proposition #prop:jitterbug-octahedral-gaussian-limit}
In the common site values $u$, the limiting Gaussian precision is
$2L_{\mathrm{oct}}$, where $L_{\mathrm{oct}}$ gives each octahedral
edge unit conductance. The full contrast variances for adjacent and
opposite sites are {{JITTERBUG_OCTAHEDRAL_FULL_CONTRASTS}}. In the
lowest coordinate modes the unit-bar squared chord factor is
{{JITTERBUG_OCTAHEDRAL_UNIT_BAR_CHORD_FACTOR}}.
:::

Each octahedral edge represents two bars between the corresponding pairs,
so $D^{\mathsf T}L_{\mathrm{B}}D=2L_{\mathrm{oct}}$. In the orthonormal
basis $D/\sqrt{2}$ the same restriction is $L_{\mathrm{oct}}$. The
octahedron's odd modes are its coordinate fields and its centred even modes
are the trace-free axis fields, so the limiting precision has eigenvalue
and multiplicity pairs {{JITTERBUG_OCTAHEDRAL_LIMIT_SPECTRUM}}. An adjacent
contrast has equal weight on the odd and even modes, while an opposite
contrast is purely odd, which gives both contrast variances. At finite
weight the pair averages have a well-defined marginal, found by eliminating
the pair differences rather than clamping them. In orthonormal pair
coordinates the marginal precision eigenvalue on each of the three odd
modes is $4-4/(4+2w)\to4$ as $w\to\infty$. The even block keeps eigenvalue
{{JITTERBUG_EVEN_DIAGONAL_EIGENVALUE}} on the two trace-free axis modes. In
this basis, Gaussian elimination shows that the limiting cross-covariance
and the pair-difference covariance vanish. Along the tuned branch the
matching contrast variance of [@sec:jitterbug-inference] vanishes in
proportion to $t$.

The `jitterbug-octahedral-gaussian-limit` probe checks the quotient against
the exact network matrices. It confirms $D^{\mathsf T}L_{\mathrm{B}}D$, that
the matching Laplacian is twice the within-pair projector, the spectrum and
zero row sums of the limiting precision, both contrast variances and their
lowest-mode parts, and the chord factor. It also checks the finite-weight
pair-mean variances at every post-icosahedral sample of
[@sec:jitterbug-after-icosahedron] against an exact twelve-vertex Green
matrix.

The Gaussian limit identifies joint values within each pair. A repair model
does not inherit that identification, because the bars keep their labelled
endpoints even after the positions coincide.

::: {.proposition #prop:jitterbug-pair-load-memory}
Projecting the labelled binary repair process to the pair loads at
any finite $w$ produces memory even in stationarity. At the tuned
half-ratio pose the chance of returning from a specified split
load to a specified double load is
{{JITTERBUG_STATIONARY_RETURN_PROBABILITIES_HALF_POSE}} when only the
current split load is given and when the previous double load is
also given, respectively.
:::

The two bars between adjacent pairs share an endpoint in one of the pairs.
To obtain the return witness in [@prop:jitterbug-pair-load-memory], choose
the adjoining pairs so that the shared endpoint lies in the first pair.
Given one token in each pair, only half of the compatible label states can
move to double occupancy in that first pair: the token in the first pair
must sit away from the shared endpoint. Each of those states moves with
probability $1/(2W)$, where $W=24+6w$ is the total conductance. Uniform
microstate stationarity gives $1/(4W)$ when only the current split is given.
By reversibility, knowing the previous double load selects exactly the label
states able to return, which gives $1/(2W)$, larger by a factor of
{{JITTERBUG_STATIONARY_RETURN_BIAS_FACTOR}}. A Gaussian limit on field values
therefore does not supply a finite-weight Markov quotient for pair loads.
The same conclusion follows from the general criterion
[@prop:pair-count-lumpability], since the cross-pair weights between
adjacent pairs are not all equal.

The `jitterbug-pair-load-memory` probe enumerates every labelled binary
state and the bar and matching attempt counts. It checks that the matching
conserves every pair load and that both kernels are symmetric. Within one
pair-load fibre at the half-ratio pose, the smallest and largest
one-attempt probabilities of entering a particular other fibre are
{{JITTERBUG_WITNESS_PROBABILITIES_HALF_POSE}}, so the pair loads are not a
strongly lumpable record. It then evaluates the stationary return witness.

A different scaling of time recovers a Markov description of the pair
loads.

::: {.proposition #prop:jitterbug-averaged-repair-limit}
On the clock $s=k/W$, the tuned limit gives a Markov generator on
{{JITTERBUG_PAIR_LOAD_COUNT}} pair-load states obtained from
{{JITTERBUG_MICROSTATE_COUNT}} binary label states. For neighbouring
sites with occupancies $n_i$ and $n_j$, the rate of moving one token
from $i$ to $j$ is $n_i(2-n_j)/4$. The mean operator is
$-L_{\mathrm{oct}}/2$, and the normalised coordinate covariance
decays exponentially at rate {{JITTERBUG_MASS_CLOCK_DECAY_RATE}}.
:::

On the clock in [@prop:jitterbug-averaged-repair-limit], within-pair
attempts dominate and mix the label arrangements uniformly at each fixed
vector of pair totals. Let $Q_{\mathrm{B}}$ and $Q_{\mathrm{M}}$ be the sums
of fair single-seam update operators minus the identity on the bars and
matching, respectively. Then the per-attempt operator is
$P=I+(Q_{\mathrm{B}}+wQ_{\mathrm{M}})/W$. The orthogonal projection $\Pi$
onto functions of pair totals averages uniformly within each fibre. On its
complement the limiting matching-only operator is a strict contraction,
because the matching updates connect each fibre and have self-transitions.
The off-diagonal blocks between these spaces are of order $W^{-1}$. Over
$k=\lfloor Ws\rfloor$ attempts the fast block contracts geometrically, and
the sum of its feedback into the slow block is of order $W^{-1}$. The
remaining slow block gives the semigroup with generator
$\Pi Q_{\mathrm{B}}\Pi$.

A fibre with pair loads $n$ has $\prod_i\binom{2}{n_i}$ label states. For
either bar between adjacent pairs, the probability of a token at its source
and a vacancy at its target, averaged within the fibre, is
$(n_i/2)(1-n_j/2)$. There are two such bars, and each fair update moves the
token with probability one half when its endpoints differ. This gives the
stated rate, whose distinct positive values are
{{JITTERBUG_POSITIVE_RATES}}. In the difference between flows in the two
directions the product $n_in_j$ cancels, giving the mean operator. The
`jitterbug-averaged-repair-limit` probe enumerates the microstate updates,
confirms that the matching moves connect every fibre and that the fibre
sizes follow the binomial product, and checks every entry of the generator
against this formula, together with detailed balance. Up to the clock
factor, the resulting process is symmetric partial exclusion with two slots
per site [@giardina2009duality, §3.2]. Its stationary pair-load
probabilities are proportional to the number of compatible binary states.
Their covariance equals {{JITTERBUG_CENTRED_COUNT_COVARIANCE}} times the
centred projector. The mean operator therefore determines all stationary
linear count lag covariances, with decay on each mode of $L_{\mathrm{oct}}$
at half its eigenvalue. A Gaussian Markov process can reproduce these
covariances with the same drift and matched stationary variance. The
occupancy distribution is discrete, and its covariance differs from the
static field covariance in [@prop:jitterbug-octahedral-gaussian-limit].

The single-attempt lag factor on the tuned coordinate modes is
$\rho(t)=1-(4-2t)/(2W)$. At fixed $k$, the correlation $\rho(t)^k$ tends to
one as $t$ tends to zero. For each fixed positive $t$, $\rho(t)^k$ decays to
zero as $k$ grows, so the two limits do not commute. Keeping $k/W$ fixed
instead gives $\exp(-2s)$, the same decay as the averaged octahedral
coordinate modes, because $tW$ tends to six while the retention loss
$1-\rho(t)$ is asymptotic to $t/3$. This separates a geometric endpoint, a
static precision limit and a limit of repair dynamics. [@fig:ga-jitterbug]
puts the geometric endpoint alongside the two model limits.

## Finite pair means and their hidden contrasts {#sec:jitterbug-finite-projection}

The limit in [@prop:jitterbug-octahedral-gaussian-limit] gives hard equality
within each closing pair. At finite weight one can instead observe the
arithmetic means of each pair's two field values. Let $U$ embed orthonormal
pair means and $V$ embed pair differences. Work on the centred label space
and write the precision blocks in these bases as $A=U^{\mathsf T}LU$,
$B=V^{\mathsf T}LU$ and $H=V^{\mathsf T}LV$. The finite Gaussian marginal
precision in orthonormal mean coordinates is $S=A-B^{\mathsf T}H^{-1}B$,
and the hard equality restriction has precision $A$. For the associated
fair repair, let $\Delta=B^{\mathsf T}B/(4W^2)$ be the normalised lag-two
covariance defect of pair totals, by [@prop:lag-closure-transfer]. By the
comparison in [@sec:pair-readout-transfer], the Schur correction $A-S$ and
$\Delta$ have the same nullspace and are bounded by each other through the
extreme eigenvalues of $H$. At the Jitterbug pairs $H$ is scalar, so the
two bounds coincide and the static and dynamic corrections are exactly
proportional.

::: {.proposition #prop:jitterbug-pair-projection}
For finite matching weight $w\geq0$, put $h=4+2w$ and let $\Pi_-$ project onto
the three odd opposite-site modes of the octahedron. The precision blocks
satisfy $A=L_{\mathrm{oct}}$, $H=hI$, and $B^{\mathsf T}B=4\Pi_-$.
The marginal precision in literal pair means is
$2L_{\mathrm{oct}}-(8/h)\Pi_-$. It has positive opposite-site entries
$4/h$. The normalised repair lag-two defect of pair totals is
$\Pi_-/W^2$, with $W=24+6w$.
:::

For [@prop:jitterbug-pair-projection], each unit octahedral edge represents
two bars, and their action on pair sums gives $A=L_{\mathrm{oct}}$ in the
orthonormal basis. The three odd modes couple with coefficient magnitude
two to their pair differences. The two centred even modes have no such
coupling. The hidden block has eigenvalue $h$ on all six difference modes:
for a normalised difference, its matching seam contributes $2w$ to the
quadratic form and each of the eight bars at its two joints contributes one
half, and differences of distinct pairs are orthogonal under $L$. Literal
means are $1/\sqrt{2}$ times the orthonormal coordinates, which doubles
precision. The odd projector has opposite-site
entry minus one half, so the finite marginal's zero-row-sum precision cannot
be realised with nonnegative octahedral edge conductances. Ordinary Kron
reduction removes selected vertex potentials and preserves the Laplacian
sign pattern [@dorfler2013kron]. Here the eliminated coordinates are
differences in a rotated mean-and-difference basis. The coupling $B$ does
not depend on $w$, because the matching conductances are internal to the
pairs and cancel in it. Its failure to vanish is the failure of external
equitability in [@prop:balanced-pair-transfer]: the two bars between
adjacent pairs leave one partner with both and the other with none.

At the tuned half-ratio pose, $w={{JITTERBUG_HALF_POSE_WEIGHT}}$, the
opposite-site entry is {{JITTERBUG_PAIR_MEAN_OPPOSITE_PRECISION}}.
Adjacent and opposite marginal variances are
{{JITTERBUG_PAIR_MEAN_CONTRAST_VARIANCES}}, compared with the hard-limit
values in [@prop:jitterbug-octahedral-gaussian-limit]. The odd lag-two
covariance defect at the same pose is {{JITTERBUG_PAIR_ODD_LAG_DEFECT}}. The
`jitterbug-pair-projection-defect` probe evaluates the closing weights
{{JITTERBUG_PAIR_PROJECTION_WEIGHTS}}. At each it checks the three blocks,
inverts the pair-mean covariance of the exact twelve-vertex Green matrix to
recover the marginal, and confirms the opposite-site entries. It aggregates
the two-step counts of all binary microstates to obtain the pair-total lags,
confirms that the scaled defect is an orthogonal projector of rank
{{JITTERBUG_LAG_DEFECT_RANK}}, and checks the common coupling
$2A-S_{\mathrm{lit}}=(8W^2/h)\,\Delta$, where $S_{\mathrm{lit}}$ is the
marginal in literal means. The static correction decays with inverse
closing weight, while the one-attempt clock lag defect decays with inverse
weight squared. The separate finite pair-load memory result is tested in
[@prop:jitterbug-pair-load-memory].

![The sign of the moving-readout residual depends on the pose schedule. Pair means and pair loads have distinct finite-weight reductions. A: with the two departure poses fixed, contraction gives a negative residual in the Gaussian Markov covariance identity. A hold gives zero, and reversal gives a positive residual. B: the finite pair-mean precision has a positive opposite-site entry and the pair-total lag covariance has a positive defect on odd opposite-site modes and zero on even modes. The highlighted conductance is the tuned weight at the middle pose.](../../output/figures/fig_jitterbug_observation_limits.png){#fig:jitterbug-observation-limits width=100%}

## Connections to the main text {#sec:jitterbug-connections}

The Jitterbug results bear on four parts of the main argument.

**Twelve around one.** The main text separates the cuboctahedral shell from
the carrier by contact graph, volume and spanning-tree number
([@sec:cuboctahedron]; [@sec:quadray]). The linkage explains how both arise
from one labelled set of joints without making them one object. The bars
carry the shell's graph through the whole motion, the hull acquires the
carrier's extra seams before they reach the bar length, and the outer
spheres touch along the bars only at the start
([@tbl:jitterbug-incidences]). The weighted tree sum moves from the shell's
count to the carrier's along the same family of seam models
([@prop:jitterbug-weighted-precision]).

**One Laplacian, two readings.** The main text reads one Laplacian as a
repair generator and as a Gaussian precision, and relates the carrier's
chords to its lowest modes ([@prop:carrier-spectral-chords];
[@prop:fcc-spectral-geometry]). Along the branch these readings stay aligned
for the coordinate modes only under the tuned conductance
([@prop:jitterbug-coordinate-closure]), whose landmark values reproduce
both chord factors of the main text. Standard weighting rules lose the
alignment ([@prop:jitterbug-weight-policy-obstruction]).

**Matched covariances are not matched processes.** On the fixed shells a
repair centroid matches every lag covariance of a Gaussian process and still
retains memory ([@prop:repair-centroid-memory]). The Jitterbug gives the same
lesson in three further forms: a moving readout breaks covariance closure
even when every kernel is tuned ([@prop:jitterbug-moving-closure]), a static
Gaussian reduction does not supply a Markov quotient for pair loads
([@prop:jitterbug-pair-load-memory]), and the Gaussian and repair limits at
the octahedral pose differ ([@prop:jitterbug-averaged-repair-limit]).

**Transfer beyond the linkage.** Each Jitterbug readout test is an instance
of a criterion in [@sec:transfer-criteria]. The posewise closure is
[@prop:lag-closure-transfer] applied to the coordinate readout, and the
moving residual is [@prop:moving-readout-history] for three observation
times. The pair projection fails the balance condition of
[@prop:balanced-pair-transfer], and the pair-load memory follows from
[@prop:pair-count-lumpability]. The tetrahedral control in
[@prop:switching-pair-obstruction] shows that changing the pairing can undo
an exact fixed-partition count quotient, which the Jitterbug's fixed pairing
does not test. [@fig:readout-transfer] shows the corresponding tests on other
graphs.

## Limits of the Jitterbug results {#sec:jitterbug-limits}

The results concern one branch of one linkage, from the vector equilibrium
to octahedral coalescence. Fuller's continuation past the octahedron and the
other Jitterbug transformers are not followed
[@fuller1979synergetics2, §938.14; @verheyen1989jitterbug]. The pose $t$ is
a label of configurations, not a physical time, and nothing here models the
mechanics of the assembly.

The seam models are comparison models. OPH defines its repair law on the
carrier, which appears only at the regular pose. The matching conductance,
the tuned weight $1/t-t$ and the alternative weighting rules are choices
made here to test which statements survive the motion. Neither OPH nor
Fuller prescribes them.

The covariance identities are second-moment statements.
[@prop:jitterbug-coordinate-closure] and [@prop:jitterbug-augmented-lag]
match linear lag covariances under weighted fair repair on a uniform binary
load shell. They do not make the observed readouts Markov, and the
three-time tests in [@sec:jitterbug-octahedral-reductions] show that higher
statistics can differ. The Gaussian side is a centred intrinsic scalar
field, so the FEP reading is confined to the linear-Gaussian corner of the
main text.

The octahedral statements depend on how the limit is taken. The Gaussian
result uses hard equality of common pair values for a centred scalar field.
The repair result uses the accelerated clock proportional to total attempt
weight, and at a fixed number of attempts the limit is different. The
enumerations use two tokens. The covariance formulas hold for every
nontrivial uniform binary load, while the memory witnesses are computed for
the stated load and pose.
