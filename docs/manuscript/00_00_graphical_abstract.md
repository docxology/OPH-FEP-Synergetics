---
figPrefix: [Figure, Figures]
tblPrefix: [Table, Tables]
secPrefix: [Section, Sections]
eqnPrefix: [Eq., Eqs.]
---

# Graphical abstract: claim scope and model evidence {#sec:graphical-abstract}

\setcounter{page}{2}

The registry compares executable models of Observer Patch Holography (OPH),
the Free Energy Principle (FEP) and Fuller's Synergetics. It holds
{{REGISTRY_ENTRIES}} claims, each paired with a probe that reports values
and a verdict. The claims include {{REGISTRY_ISOMORPHISMS}} identifications,
{{REGISTRY_DISAGREEMENTS}} obstructions and {{REGISTRY_COMPLEMENTARITIES}}
complementarities across `oph-fep` ({{REGISTRY_OPH_FEP}}),
`synergetics-oph` ({{REGISTRY_SYNERGETICS_OPH}}), `fep-synergetics`
({{REGISTRY_FEP_SYNERGETICS}}) and `three-way` ({{REGISTRY_THREE_WAY}}).

A journal can reach every origin in its connected component. Can its reader
identify the preparation that produced a record? The journal and detector tests
in [@sec:reciprocal-tests] give each question its own observable. In the panels,
vermillion diamonds denote OPH, blue circles denote FEP and green triangles
denote Synergetics.

## Panel 1 — scope of the executable claims {#sec:ga-triangle}

Read an edge for a comparison between two programmes and the centre for one
using all three. Each example names its registry key. For the carrier and
Gaussian comparisons, run `oph-fep-synergetics verify --pair oph-fep`.

![Each edge counts claims for one pair of programmes and gives a probe that can be rerun. Each edge is drawn half in the colour of each programme it joins. The ledger shades the kinds of claim, dark for identifications, grey for disagreements and open for complementarities, and names one probe with its kind and status.](../../output/figures/fig_ga_triangle.png){#fig:ga-triangle width=100%}

- `fresh-pair-reader-risk` compares two readers on separately prepared pairs.
- `federation-geodesic-dual` identifies OPH's federations with Goldberg duals
  of geodesic spheres.
- `shell-vs-free-energy` finds several Gaussian divergence levels on one
  coordination shell.
- `reciprocal-field-gaussian` checks an invariant Gaussian on trivalent charts.

[@tbl:registry] gives the scope of each claim. [@sec:candidate-laws] describes
Reciprocal Seam and its federations, and [@sec:transfer-criteria] checks analogous
results on other finite graphs, lattice shells and cellulations.

\clearpage

## Panel 2 — the carrier, its Laplacian and a Markov blanket {#sec:ga-carrier}

The icosahedral port chart has degree {{CARRIER_DEGREE}} and Laplacian spectral
gap {{CARRIER_LAMBDA1}}. The proper Gaussian precision $Q=L+I/12$ has the
same eigenvectors as $L$. In that Gaussian two ports are conditionally
dependent given the rest exactly when they share an edge. The separate
fair-coin mean update $I-L/60$ shares the eigenvectors too [@prop:comparison-kernel].

![The port chart and its Gaussian comparison. Neighbours in blue form the marked port's blanket in the shifted Gaussian. The table lists the eigenvalues of the graph Laplacian, the shifted precision and the mean fair-coin update. The inset distinguishes a strict Reciprocal Seam contact from a quiet one.](../../output/figures/fig_ga_carrier.png){#fig:ga-carrier width=100%}

The reduced Laplacian has determinant {{CARRIER_TREE_NUMBER}}. By the
matrix-tree theorem, it equals the carrier's spanning-tree count. The scalar
agreement sheaf has a {{SHEAF_H0}}-dimensional space of global sections and
{{SHEAF_H1}} independent cycle classes ([@prop:sheaf]; [@prop:cohomology]).
The coboundary has rank {{SHEAF_COBOUNDARY_RANK}} and the graph's Euler
characteristic is {{SHEAF_EULER_CHARACTERISTIC}}. Adding the oriented faces
fills the cycle space and gives the surface Euler characteristic
{{SHEAF_SURFACE_EULER_CHARACTERISTIC}}.

The carrier's automorphism group has order {{SYMMETRY_GROUP_ORDER}}, with
{{SYMMETRY_ROTATIONS}} rotations and {{SYMMETRY_REFLECTIONS}} orientation-reversing
symmetries. It acts on the {{SYMMETRY_CONFIGURATIONS}} total-two configurations
in {{SYMMETRY_ORBITS}} orbits, with {{SYMMETRY_OUTCOME_MULTISETS}} distinct
descent-outcome multisets. The proper Gaussian has seam precision
{{GMRF_PAIRWISE_PRECISION}} and a blanket of {{GMRF_BLANKET_SIZE}} neighbours
per port. The centred intrinsic field gives port variance
{{GMRF_MARGINAL_VARIANCE}}, exactly {{GMRF_MARGINAL_VARIANCE_EXACT}}.

\clearpage

## Panel 3 — a fair-coin comparison and lattice costs {#sec:ga-descent}

The fair-coin control selects a seam uniformly and draws an unbiased coin. On a seam with one occupied end the two coins keep or exchange the
unit, so each draw is the lazy interchange $\tfrac12(I+S_e)$, and the fair-coin kernel
is the averaged SWAP comparison of [@prop:comparison-kernel]. On the
{{SHELL_BINARY}} binary states all {{CANDIDATE_KERNEL_ENTRIES}} kernel entries
agree. An adjacent configuration is retained with probability {{CANDIDATE_STAY_ADJACENT}}, a
separated configuration with probability {{CANDIDATE_STAY_SEPARATED}}, and each
reachable move has probability {{CANDIDATE_MOVE_PROBABILITY}}.

![Fair-coin repair gives an averaged swap on binary loads. Lattice shells group Gaussian displacements with a range of costs. On a seam with one occupied end the fair coin keeps or exchanges the unit. Open circles and dotted guides mark costs that several shells share, and the dashed green curve joins the shell maxima.](../../output/figures/fig_ga_descent.png){#fig:ga-descent width=100%}

The total-two census holds {{SHELL_TOTAL_TWO}} states. Over
{{SHELL_TRANSITIONS}} attempts, {{SHELL_STRICT_DESCENT}} lower the load
energy, {{SHELL_ZERO_DESCENT}} move with the energy unchanged, and
{{SHELL_NOOP}} leave the state unchanged. Relabelling each state and its chosen oriented seam together leaves the census invariant.

Gaussian divergence at unit covariance is half the squared distance between
the means. One lattice step has squared length {{KL_STEP_SQUARED_DISTANCE}}
and costs {{KL_ONE_STEP}} nats. The shell maxima occur at squared norm $8k^2$
and cost $4k^2$. The plotted shells contain {{SHELL_FREE_ENERGY_LEVEL_COUNTS}}
distinct costs respectively, with shared levels {{SHELL_SHARED_FREE_ENERGY_LEVELS}}.
A coordination shell follows a polyhedral norm, while a level of Gaussian
divergence follows the Euclidean norm. A coordination shell can contain
several divergence values, and a single divergence value can occur on
several shells.

\clearpage

## Panel 4 — tetravolumes, packing and geodesic federations {#sec:ga-synergetics}

The IVM table measures volume in regular tetrahedra whose edge is the
nearest-neighbour distance. Its selected solids have integer tetravolumes
{{TETRAVOLUME_INTEGRAL_SOLIDS}}. The carrier's regular icosahedron, measured in
tetrahedra of its own edge length, has tetravolume
$(5/2)(3\sqrt{2} + \sqrt{10}) \approx {{ICOSAHEDRON_TETRAVOLUME}}$.

![The logarithmic scale compares solids measured in tetrahedral units. Joining a Voronoi face triangle to the cell centre gives one tetrahedron in its volume calculation. The two Goldberg polyhedra show the geodesic federations. One cell is a vermillion diamond and its Goldberg neighbours are blue circles. Their partner ports form a blanket in the specified Gaussian. The table compares the Goldberg face counts with the IVM shell counts.](../../output/figures/fig_ga_synergetics.png){#fig:ga-synergetics width=100%}

The IVM Voronoi cell is a rhombic dodecahedron with {{VORONOI_VERTICES}}
vertices, {{VORONOI_FACES}} faces and {{VORONOI_EDGES}} edges. Triangulating
its faces and joining them to the centre gives volume
{{PACKING_CELL_TETRAVOLUME}} in the IVM tetrahedral unit. Its inscribed ball
occupies {{PACKING_BALL_TETRAVOLUME}} tetravolumes, so the packing density is
{{PACKING_DENSITY}}, exactly $\pi/(3\sqrt{2})$. This packing attains the
three-dimensional maximum established by Hales [@hales2005kepler].
The carrier's tetravolume is $\sqrt{2}$ times an element of
$\mathbb{Q}(\sqrt{5})$, with square $175 + 75\sqrt{5} \approx
{{ICOSAHEDRON_TETRAVOLUME_SQUARED}}$.

OPH's federations place one cell on each triangle of a midpoint-refined
icosahedral sphere. At refinement level $k$ the cell graph is the Goldberg
dual of Fuller's frequency-$2^k$ geodesic icosahedron, so the federations have
{{FEDERATION_CELLS}} cells and {{FEDERATION_FACES}} faces, the IVM shell
counts at the same frequencies ([@prop:federation-dual]). Every level has
{{FEDERATION_PENTAGONS}} pentagons, with {{FEDERATION_HEXAGONS}} hexagons. In
the proper Gaussian each cell's Markov blanket is its
{{FEDERATION_BLANKET_SIZE}} partner ports, one in each neighbouring cell
([@prop:federation-blanket]).

\clearpage

## Panel 5 — Fuller's Jitterbug and the OPH carrier {#sec:ga-jitterbug}

![Fuller's hinged triangles pass the regular icosahedral OPH carrier on their way to paired octahedral sites. The geometric hull diagonals become the entire nearest-pair graph, while the hull stays connected. Tuned weights preserve coordinate lag covariances at fixed poses. Changing the pose on both legs introduces a covariance residual. At the limit the Gaussian restricts to common site values, and pair-load repair requires an accelerated clock. See the supplement in [@sec:jitterbug] and the transfer tests in [@fig:readout-transfer].](../../output/figures/fig_ga_jitterbug.png){#fig:ga-jitterbug height=85%}

\floatplacement{figure}{tbp}

\clearpage

\ophContentsPage
