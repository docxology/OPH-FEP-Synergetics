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

The results concern relations between specified finite models. Reciprocal Seam
supplies signed receipts and schedule-independent journals. The instruments in
this paper resolve designated alternatives under their stated preparations.
A physical identification requires a laboratory or astronomical measurement of
a specified premise of the finite implication, with a correspondence to the
same instrument and domain [@ophexecutable; @cqgsupplement]. Once its
hypotheses are established the implication gives its observable conclusion,
including a prediction below the premise instrument's direct resolution.

## Limits of the models

**OPH.** The CQG supplement supplies finite constructions and checks on the
same executable law. Its smooth curved realization preserves a recorded causal
order and the probabilities of an admitted measurement protocol. Several
geometries can realize those comparisons. A claim that curvature responds
to the field needs independently calibrated proper-area and stress readings
on the same regions [@cqgsupplement]. The fair-coin control's reachability
result in [@sec:pr01] concerns port loads. The record theorem in
[@sec:reciprocal-tests] concerns public journal writes.

**FEP.** The inference results concern linear-Gaussian models with quadratic
energies, a non-Gaussian boundary control and the finite Bayesian comparisons
on the binary shell and with the pair readers. The stationary-diffusion
controls assume the drifts and diffusion matrices specified in their
propositions. Equilibrium propagation enters through a scalar gradient
identity [@prop:ep].

**Synergetics.** The constructions use quadrays, the IVM, its vector-equilibrium
shell, tetrahedral volume units and geodesic subdivision. The Jitterbug
supplement follows the fixed-bar branch to octahedral coalescence
[@sec:jitterbug; @sec:jitterbug-limits]. Other continuations of the linkage
are described in [@stachel1994heureka].

## Distinctions used in the comparisons

Three distinctions recur in the comparisons, and each result depends on
keeping them apart.

**Free energy.** At fixed records, name the minimum interface
energy, the unnormalised record potential, or the normalised record surprisal
that variational free energy bounds from above [@sec:collision].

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
