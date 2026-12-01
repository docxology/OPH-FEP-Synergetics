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

OPH is read at its current executable model: one fixed twelve-port cell,
federations of such cells and candidate repair laws that act on them. The
panels map the claims, read the cell's Laplacian in several roles, compare
native repair with the averaged SWAP comparison and with Gaussian costs on
lattice shells, relate tetravolumes and packing to geodesic federations, and
trace the cell back to Fuller's Jitterbug. Every panel and the cover keep one
colour and marker per programme: vermillion diamonds for OPH, blue circles
for FEP and green triangles for Synergetics.

## Panel 1 — scope of the executable claims {#sec:ga-triangle}

Each edge of the triangle carries the number of claims for one pair of
programmes, and the centre counts the claims that use all three. For each
claim, specify the finite model, derive a comparison and check it with the
executable probe. Run `oph-fep-synergetics verify --pair` with the scope name
to check its entries.

![Pairwise claim totals and one representative probe on each edge. Each edge is drawn half in the colour of each programme it joins. The ledger shades the kinds of claim, dark for isomorphisms, grey for disagreements and open for complementarities, and names one probe with its kind and status.](../../output/figures/fig_ga_triangle.png){#fig:ga-triangle width=100%}

- `comparison-native-kernel` identifies native repair with the averaged SWAP
  comparison on the binary shell.
- `federation-geodesic-dual` identifies OPH's federations with Goldberg duals
  of geodesic spheres.
- `shell-vs-free-energy` finds several Gaussian divergence levels on one
  coordination shell.
- `exchange-laplacian-roles` reads one Laplacian as a Hamiltonian, a mean
  repair update and a precision.

[@tbl:registry] gives the scope of each claim. [@sec:candidate-laws] reads the
candidate laws and federations, and [@sec:transfer-criteria] checks analogous
results on other finite graphs, lattice shells and cellulations.

\clearpage

## Panel 2 — the carrier, its Laplacian and a Markov blanket {#sec:ga-carrier}

The icosahedral carrier has degree {{CARRIER_DEGREE}} and Laplacian spectral
gap {{CARRIER_LAMBDA1}}. The OPH model repairs the graph's seams, and a diagonal
shift of the Laplacian gives a proper Gaussian precision. In that Gaussian,
two ports are conditionally dependent given the rest exactly when they share a
seam. The same Laplacian $L$ is the free-exchange Hamiltonian $L/2$ on one
load and fixes the mean native repair update $I-L/60$, so the three operators
share one eigenbasis, with multiplicities {{CANDIDATE_ONE_LOAD_MULTIPLICITIES}}
([@prop:free-exchange]; [@prop:comparison-kernel]).

![The carrier, one Markov blanket and one Laplacian in three roles. The target port is a vermillion diamond, and its seam neighbours, blue circles, form its blanket in the proper Gaussian. Solid and dashed seams are front and rear. The table lists the eigenvalues of $L$, $L/2$ and $I-L/60$ on the shared eigenspaces, and below it two of OPH's printed numbers are recomputed. The ledger gives graph, sheaf, symmetry and Gaussian quantities.](../../output/figures/fig_ga_carrier.png){#fig:ga-carrier width=100%}

Two of OPH's printed example numbers follow from the same generators. The
bare-hopping first read is {{CANDIDATE_BARE_HOPPING_READ}}, which OPH prints
as {{CANDIDATE_BARE_HOPPING_PUBLISHED}} ([@prop:bare-hopping]). The cage clock
is {{CANDIDATE_CAGE_CLOCK}}, against the register's sampled
{{CANDIDATE_CAGE_PUBLISHED}} ([@prop:cage-clock]).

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

## Panel 3 — native repair, the SWAP comparison and lattice costs {#sec:ga-descent}

Native repair applies OPH's native seam event at a uniformly chosen seam with a
fair coin. On a seam with one occupied end the two coins keep or exchange the
unit, so each draw is the lazy interchange $\tfrac12(I+S_e)$, and native repair
is the averaged SWAP comparison of [@prop:comparison-kernel]. On the
{{SHELL_BINARY}} binary states all {{CANDIDATE_KERNEL_ENTRIES}} kernel entries
agree. An adjacent pair stays with probability {{CANDIDATE_STAY_ADJACENT}}, a
separated pair with probability {{CANDIDATE_STAY_SEPARATED}}, and each
reachable move has probability {{CANDIDATE_MOVE_PROBABILITY}}.

![Native repair as the averaged SWAP comparison, the outcomes of its attempts, and Gaussian costs on coordination shells. On a seam with one occupied end the fair coin keeps or exchanges the unit. Open circles and dotted guides mark costs that several shells share, and the dashed green curve joins the shell maxima.](../../output/figures/fig_ga_descent.png){#fig:ga-descent width=100%}

The total-two census holds {{SHELL_TOTAL_TWO}} states. Over
{{SHELL_TRANSITIONS}} attempts, {{SHELL_STRICT_DESCENT}} lower the load
energy, {{SHELL_ZERO_DESCENT}} move with the energy unchanged, and
{{SHELL_NOOP}} leave the state unchanged. The repair rule commutes with the
carrier symmetries, so the census is invariant under their action.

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

![Exact IVM tetravolumes and the carrier icosahedron's tetravolume on a logarithmic axis; the IVM Voronoi cell, where a face triangle joined to the cell centre shows one tetrahedron in the volume calculation; and the first two federations drawn as Goldberg polyhedra. One cell is a vermillion diamond and its Goldberg neighbours, which hold its Markov blanket, are blue circles. The table compares the Goldberg face counts with the IVM shell counts.](../../output/figures/fig_ga_synergetics.png){#fig:ga-synergetics width=100%}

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
