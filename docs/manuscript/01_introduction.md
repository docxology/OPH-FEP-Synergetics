# Introduction {#sec:introduction}

## Three programmes, one comparison

Observer Patch Holography (OPH) investigates discrete reconstruction from local
patches. We use one cell of its carrier and its native seam event on integer loads
[@oph; @mueller2026observers]. The Free Energy Principle (FEP)
motivates a variational description of inference and a statistical account of
boundaries. We use a recognition density to bound record surprisal in a specified
generative model [@friston2010; @friston2013life; @parr2022active]. From
Fuller's Synergetics we use the close-packed isotropic vector matrix (IVM),
which is the face-centred cubic (FCC) lattice, and its tetrahedral unit of
volume [@fuller1975synergetics]. We work with the
quadray notation documented by Urner and implemented in QuadMath to
count lattice shells and compare solid volumes in this unit
[@urner1997quadrays; @quadmath].

Where two or three programmes refer to comparable finite objects, we state
their readings in mathematical terms and compute the quantities each predicts.
Agreement means equality under the stated correspondence. A counterexample
locates the failure of a proposed identification. A complementarity records
how a construction from one programme helps analyse another.

## What a correspondence is

A correspondence states a claim, identifies the programmes involved, and links
the claim to a probe and status [@def:correspondence]. The probe reports the
computed values. The status records an exact identity, an identity under
explicit assumptions, an obstruction, or a quantity whose source leaves its
reproduction underdetermined [@sec:method]. The results distinguish exact
arithmetic from numerical corroboration at a stated tolerance.

## Contributions

1. **Carrier and repair.** We derive the port chart from the oriented faces
   and check the closed-form spectrum [@prop:carrier; @prop:spectrum]. We
   compute the carrier's symmetry and cohomology [@prop:symmetry;
   @prop:cohomology] and derive network and surface invariants
   [@prop:tree; @prop:resistance; @prop:subgraph-census; @prop:defect]. The
   repair census covers every transition on the shell of total load two.
   Its reachability analysis distinguishes the ungated law from the
   broken-seam gate [@prop:census; @prop:native-rewrite].
2. **Inference on the carrier.** We reproduce the linear-Gaussian
   equivalence from *Agreement and Surprise* by comparing harmonic extension
   and the limit of predictive-coding perception with a constrained KKT solve
   [@mueller2026agreement, theorem 7, items 2–3]. The comparison is stated in
   [@prop:ve]. Two Gaussian chains share the record density and have
   different interior responses to the same record change [@sec:collision].
   On the binary load shell, with a uniform reference and a fair coin,
   native repair is Bayesian conditioning, and its random-seam Dirichlet
   form is the mean conditional variance
   [@prop:conditioning; @prop:binary-conditional-variance].
3. **Dynamical obstructions.** We check the mediator threshold, the solenoidal
   entropy production, and the stability onset in the stated families
   [@mueller2026agreement, propositions 8–10 and 15]. We report those checks
   in [@prop:mediator; @prop:solenoid; @prop:dstability]. We also enumerate
   the clipping regimes and measure the orbit in the two-node control
   [@prop:existence].
4. **Lattice and volume.** We derive the cuboctahedral coordination-shell
   gauge [@prop:ivm], tetrahedral and octahedral hole classes, and
   tetravolume table.
   We compare equal-covariance Gaussian divergence with lattice distance
   and relate the carrier's Euclidean chords to its lowest Gaussian
   modes [@prop:quadray-ivm; @prop:kl; @prop:carrier-spectral-chords].
   We also compute exact volumes for the carrier and the close-packing
   Voronoi cell [@prop:ico-volume; @prop:packing].
5. **Transfer and limits.** We compare binary repair on the carrier and FCC
   shell, where matching Gaussian lag covariances can coexist with observable
   memory [@sec:three-way-limits]. We derive transfer conditions for larger graphs
   and cellulations [@sec:transfer-criteria]. A supplement follows Fuller's
   Jitterbug from the FCC shell through the carrier to the octahedron, where
   the constrained Gaussian and accelerated repair reach different limits
   [@sec:jitterbug].
6. **Executable provenance.** The registry links each comparison to its
   probe. The source register records software commits and the identifiers
   used in each reimplementation [@sec:reproducibility].

[@sec:framework] defines the carrier, native repair, the Gaussian model and
the lattice conventions, and [@sec:method] defines a correspondence and its
statuses. [@sec:correspondences], [@sec:disagreements] and
[@sec:complementarities] report the identifications, obstructions and
complementarities on the carrier and the first lattice shell.
[@sec:finite-extensions] derives exact consequences for first passage,
coarse-graining, record placement and dual geometry. [@sec:three-way-limits]
and [@sec:transfer-criteria] compare the carrier with the FCC first shell and
with larger graphs and cellulations. [@sec:candidate-laws] reads OPH's
candidate laws on the cell and its Goldberg federations. In
[@sec:reciprocal-tests] versions of a journal count distance, a choice of
reader changes optimal risk, and the field step provides an invariant
Gaussian with a geometric stability control.
[@sec:scope] states the limits of the
comparison, and [@sec:reproducibility] describes how to rerun it. Three
supplements follow the main text. [@sec:ontology-concordance] compares what
shared terms name in each model, and [@sec:jitterbug] follows Fuller's
Jitterbug from the cuboctahedron through the carrier to the octahedron, with
a statement and proof for each of its registry entries. [@sec:post-release]
traces the later OPH changes and tests what a bridge receiver can distinguish.

## Scope of the comparison

The scope is mathematical verification of finite models. The identifications
under test are proposed here, and the dynamical controls follow
*Agreement and Surprise* [@mueller2026agreement]. We reproduce the source's
quantities for native repair, whose protocols OPH also states [@sec:scope].
OPH treats the choice of repair law as open and compares no laboratory dataset
with its model's records [@oph]; the empirical adequacy of the programmes is
not assessed here.

## Related work and positioning

The FEP literature distinguishes statistical and dynamical readings of a
Markov blanket. The statistical reading is a conditional-independence
structure [@pearl1988probabilistic]. Dynamical interpretations require
further assumptions [@bruineberg2022emperor; @biehl2021technical;
@aguilera2022particular], and recent formulations state the boundary as a
sparse coupling of the flow rather than as a property of the stationary
density alone [@friston2023simpler]. Bayesian mechanics gives the
stationary-process reading of the same mathematics
[@dacosta2021bayesian; @parr2020blankets]. In [@sec:stationary] an explicit
control tests how much a stationary blanket constrains the drift.

Variational free energy bounds surprisal and is tight exactly when the
recognition density is the posterior [@friston2007synthese;
@blei2017variational]. Discrete-state treatments give the categorical form
of the functional used on the binary shell [@dacosta2020discrete;
@sajid2021demystified]. Predictive coding performs perception as descent
on precision-weighted prediction error [@rao1999predictive;
@bogacz2017tutorial]. In a linear-Gaussian model its fixed point is the
posterior mean, which for a Laplacian precision is the harmonic extension of
the clamped values [@zhu2003semi]. Gaussian Markov random fields read
conditional independence from the zeros of the precision
[@dempster1972covariance; @rue2005gaussian], and cellular sheaves extend
the graph Laplacian to agreement constraints with general restriction maps
[@hansen2019sheaves].

One use of *screen* in the FEP literature interprets a Markov blanket as an
information boundary [@fields2022generic]. In OPH, a patch has a discrete
access boundary with records and local operations. We compare the carrier
graph with a Gaussian precision constructed on that graph and do not
identify the two boundaries.

Edmondson describes Synergetics' geometric conventions
[@edmondson1987fuller]. The class-I geodesic subdivision of the icosahedron
and its Goldberg dual exchange vertex and face counts
[@goldberg1937multisymmetric; @coxeter1971virus]. The subdivision is the
frequency-squared case of the triangulations used by Caspar and Klug
[@caspar1962physical].

The FCC lattice is isometric up to scale to the root lattice $A_3$
[@conway1999sphere]. Its kissing arrangement attains the three-dimensional
kissing number, whose maximality Schütte and van der Waerden first proved
rigorously [@schutte1953dreizehn], and its coordination sequence is $10k^{2}+2$
[@conway1997lowdim]. Effective resistance and the Kirchhoff index give the
network reading of the Gaussian contrast variances [@klein1993resistance].

Several standard tools recur: the algebraic connectivity of a graph
[@fiedler1973connectivity], Lyapunov stability [@khalil2002nonlinear],
energy landscapes in neural networks [@hopfield1982neural], the information
measures from which the surprises are built [@shannon1948communication;
@kullback1951information], and topological signal processing
[@ghrist2014elementary]. The comparison also draws on the wider
Markov-blanket and predictive-processing literature
[@kirchhoff2018blankets; @clark2013whatever; @friston2017process;
@friston2019particular]. We claim none of these tools. The registry places
them in one executable setting and records which identities hold, which
hold only under stated assumptions, and which mechanisms obstruct a
proposed match.
