# Scope and limits {#sec:scope}

## What is verified

`oph-fep-synergetics verify` runs {{REGISTRY_ENTRIES}} probes and exits non-zero
if any fails. The `--pair` option selects a scope. Each probe reports the
computed values behind its verdict.

**Domain.** The relation between variational free energy, posterior divergence,
and evidence holds under the conditions in [@eq:vfe]. The quadratic record
formula, the equality of posterior mean and energy minimiser, and the
perception calculation use the linear-Gaussian model in [@sec:dictionary]
and [@prop:ve]. The conditioning result uses the uniform binary-shell
reference [@prop:conditioning]. Counterexamples probe the boundaries of
those assumptions.

**Size.** The carrier has {{CARRIER_PORTS}} ports, and the repair census is
exhaustive over the {{SHELL_TOTAL_TWO}} configurations of total load two. Other
obstructions use explicit control families. Extension to larger carriers or a
continuum is a separate question.

**Provenance.** *Agreement and Surprise* supplies dynamical controls, and the
OPH synthesis paper supplies context for the native model
[@mueller2026agreement; @mueller2026observers]. The registry distinguishes
source statements from values computed here. Commit pins and source
identifiers record the versions used for software comparisons.

**Arithmetic.** The spanning-tree determinant and grounded resistance solves
use rational arithmetic. The surface cohomology check uses exact incidence
ranks, alongside a tolerance-based numerical rank check for the scalar
sheaf. The symmetry and repair censuses use finite enumeration. Volumes are
derived from explicit coordinates in the rationals or in the quadratic field
$\mathbb{Q}(\sqrt{5})$, with a separate floating-point measurement for the
icosahedron. The eigenvalue locus, orbit and Gaussian free-energy calculations
report floating-point values, tolerances or residuals. The conjugation probe
illustrates the difference between the integer counts and the algebraic
volume [@sec:conjugation].

## Three source quantities and their protocols

The source states three numbers for native repair [@mueller2026agreement]. OPH
states each protocol as well [@oph], and the registry reproduces all three
exactly ([@tbl:reproduced]).

| Quantity | Protocol | OPH statement | Probe |
|:---------|:---------|:--------------|:------|
| {{PR01_STAY_PROBABILITY}} and {{PR01_HOP_PROBABILITY}} | one attempt, a uniform seam and a fair coin, from the configuration with one unit on each of two adjacent ports: staying put, and one particular hop | the Mamenas–Visser native flight runs the same kernel; its test asserts the stay | `pr01-obstruction` |
| {{FEEDBACK_PORT_ZERO_OCCUPATION}} | uniform binary source, two repair events, the second seam chosen from the first recorded current: the mean final load at port zero | the two-event observer of the OPH book | `reduction-criterion` |

: The source quantities, the protocols that determine them and where OPH
states each protocol. [@sec:pr01] and [@sec:mediator] report the values with
their controls. {#tbl:reproduced}

The status `not-reproduced` is reserved for a reported result whose derivation
the package has yet to reproduce. The current ledger contains reproduced
checks for all its entries.

## What the comparisons establish

Three patterns recur. Identities hold where the programmes are given the same
finite object and the same quadratic or counting structure: the carrier
Laplacian with its spectrum and determinants, Gaussian conditioning in
[@prop:ve], and exact conditioning on the binary shell in
[@prop:conditioning]. Identifications fail where a shared count or a shared
stationary law is taken to fix a richer structure. A vertex count does not
fix a solid, a stationary blanket does not fix the drift, and matched lag
covariances do not make an observed record Markov. Where the programmes
complement one another, each supplies a construction the others lack, and
none reduces to another.

The results concern relations between the specified mathematical models.
Empirical adequacy remains open. In particular, OPH's empirical status
document reports no laboratory dataset compared with the executable model's
records [@oph]. The contribution here is to bring established methods into one
executable comparison and report both agreements and obstructions with their
assumptions visible.

The pinned OPH release designates Reciprocal Seam as the main candidate.
We test journal exchange, components of the field step and specified
quantum readers [@sec:reciprocal-tests]. Earlier checks of the coherent
contrast write establish its classical shadow on diagonal loads and the
survival of selected coherences [@sec:candidate-laws]. These component
results leave the dynamics of the complete candidate and the empirical
interpretation of its apparatus open.

## What is not tested

Several parts of the three programmes lie outside this comparison. The finite readers and field charts cover selected components of the event algebra.
The complete dynamics and continuum limit remain open. Journal consensus and
native repair are checked under separate update rules [@sec:pr01; @sec:reciprocal-tests]. On the FEP side the
inference models are linear-Gaussian with quadratic energies, together with
one non-Gaussian boundary control and the finite Bayesian examples on the
binary shell. General nonlinear inference, path-integral formulations and
stochastic thermodynamics beyond the stated diffusion families are not
treated. From Synergetics the comparison uses quadray coordinates, the IVM,
the vector-equilibrium shell, the tetravolume table, subdivision counts and,
in the supplement in [@sec:jitterbug], the fixed-bar Jitterbug branch to
octahedral coalescence. Other Jitterbug continuations are not followed
[@stachel1994heureka], and [@sec:jitterbug-limits] states the limits of the
Jitterbug results. Equilibrium propagation enters as a scalar identity, and
no learning is implemented.

## Distinctions used in the comparisons

Four distinctions recur in the comparisons, and each result depends on
keeping them apart.

**Free energy.** At fixed records, name the minimum interface
energy, the unnormalised record potential, or the normalised record surprisal
that bounds variational free energy [@sec:collision].

**Repair rules.** OPH scores its PR-01 contract for each candidate law, and it
remains open for the contrast-memory reference law; native repair has no
consensus theorem of its own. The ungated and broken-seam relations
have different reachability properties [@prop:native-rewrite].

**Counting.** The cuboctahedron, rhombic dodecahedron, and icosahedron all have
twelve-fold features. Identifying a solid requires specifying the feature and
its incidence structure. Here, for example, the rhombic dodecahedron has
twelve faces while the carrier has twelve vertices [@sec:cuboctahedron].

**Scale.** The carrier's ports are the boundary coordinates of one local OPH
model. A Markov blanket specifies conditional independence in a distribution.
Extending either notion to a continuum or identifying the two requires
additional assumptions.

## How to challenge a result

A state-changing transition at $\lvert d\rvert = 1$ with nonzero energy drop
would contradict [@prop:census]. The termination and confluence claims have
their own test using the state-changing transition graph
[@prop:native-rewrite]. A feasible pairwise representation of the stated
mediator model below $\varepsilon = {{MEDIATOR_THRESHOLD}}$ would
contradict [@prop:mediator]. A drift in the stated solenoidal family whose
entropy production disagrees with the derived formula would contradict
[@prop:solenoid]. Stability of $D_k A$ at $k \geq \sqrt{10}$ would
contradict [@prop:dstability]. A lattice site whose breadth-first shell
differs from its cuboctahedral gauge would contradict [@def:coordination].
A repair transition that fails to commute with a carrier automorphism would
contradict [@prop:symmetry]. Each check refers to an explicit model, input and
comparison that a reader can recompute.
