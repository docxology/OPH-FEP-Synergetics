# Introduction {#sec:introduction}

## Three programmes, one comparison

Observer Patch Holography (OPH) investigates discrete reconstruction from local
patches. We follow what observers in OPH measure, record and compare
[@ophexecutable; @ophrelease]. One port chart also supplies the graph for our
Gaussian and fair-coin comparisons [@mueller2026observers]. The Free Energy Principle (FEP)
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
   fair-coin resampling equals Bayesian conditioning, and its random-seam Dirichlet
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
6. **Reciprocal Seam observations.** On independently generated Goldberg
   graphs we compare the record arriving at each local version with a
   shortest-path calculation. For a prepared pair we derive each reader's
   decision error as the prior varies. The field and lattice controls test
   the positivity and conservation assumptions behind a Gaussian or a
   probability interpretation [@sec:reciprocal-tests].
7. **Executable provenance.** Each comparison has a named probe. The source
   register records the software revisions and the identifiers used in the
   reimplementation [@sec:reproducibility].

## Reading paths

- **To follow a record from origin to decision**, start with the Reciprocal
  Seam experiments in [@sec:reciprocal-tests]. A journal's version tells
  which origins could have reached a home. A reader's outcome law tells
  which preparations the home can distinguish. The distant receiver in
  [@sec:post-release] tests what happens when an added seam flux is visible
  only at its source.
- **To compare the programmes on one object**, start from the port and seam
  definitions in [@sec:framework]. Read the carrier identities in
  [@sec:correspondences] alongside the counterexamples in
  [@sec:disagreements] and the geometric constructions in
  [@sec:complementarities]. The terminology concordance in
  [@sec:ontology-concordance] identifies the model behind each use of
  *blanket*, *shell* or *energy*.
- **To test a transfer**, follow the distance record from its exact carrier
  reduction in [@sec:finite-extensions] to the FCC shell in
  [@sec:three-way-limits] and the graph criterion in [@sec:transfer-criteria].
  For a continuous change of geometry, [@sec:jitterbug] varies the linkage
  pose and seam weights. [@sec:candidate-laws] instead builds federations
  from many fixed cells.
- **To check a claim**, use its registry key in [@sec:method] to repeat the
  probe in [@sec:reproducibility]. [@sec:scope] identifies which claims
  have exhaustive finite checks, domain assumptions or numerical tolerances.

## Scope of the comparison

The scope is mathematical verification of finite models. The identifications
under test are proposed here, and the dynamical controls follow
*Agreement and Surprise* [@mueller2026agreement]. We reproduce the source's
values for a fair-coin comparison on the port graph. OPH also constructs
a simulator in which local patches act as observers in a spherical federation.
By comparing their measurement records, the observers recover a shared causal
history that admits a curved four-dimensional spacetime description. With
calibrated, convergent regional measurements, each observer can also
reconstruct an effective quantum field on its accessible region of that spacetime, with three spatial
dimensions and one time dimension [@cqgpreprint].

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
