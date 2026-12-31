# OPH-FEP-Synergetics

**Observers, Blankets, and Screens** · Daniel Ari Friedman and Bernhard Mueller

**[Read the illustrated coauthor edition](output/pdf/OPH-FEP-Synergetics_combined.pdf)** · [Browse the evidence](docs/CORRESPONDENCES.md) · [Reproduce a result](docs/verification.md#replay-a-reader-comparison)

When does a shared record let two observers draw the same inference? On the studied Goldberg graphs, exchanging journals eventually brings every enrolled origin within reach. The measurement still matters. Both preparations give the link reader the same outcome distribution. With equal prior odds, the phase reader reduces the minimum classification error from one-half to one-quarter. [Journal closure](docs/CORRESPONDENCES.md#journal-distance-closure) · [Reader likelihoods](docs/CORRESPONDENCES.md#fresh-pair-reader-risk)

Reciprocal Seam first records the service at a mutually enrolled gateway. A double–vacancy preparation can produce a strict birth, while a single–vacancy preparation is quiet. The local fair-coin calculation is a separately specified port-load control. The paper compares these preparations and records across three programmes.

| Programme | Object used here | Question it lets us test |
| --- | --- | --- |
| Observer Patch Holography (OPH) | An icosahedral cell with twelve ports, booked seam services, enrolled neighbours and protected journals | Which records and quantities survive an update? |
| Free Energy Principle (FEP) | Inference with declared priors, likelihoods and conditional-independence assumptions | What can an observer infer from those records? |
| Fuller's Synergetics | Quadray coordinates, geodesic subdivisions and the cuboctahedral coordination shell of the isotropic vector matrix (IVM) | Which conclusions transfer when the geometry changes? |

![Two panels show how many distinct origins one home knows at each journal version on the 20-home Goldberg graph, and the minimum decision error of equal-prior link and phase readers.](docs/overview.svg)

## Follow a result

| Question | What the finite comparison establishes | Evidence |
| --- | --- | --- |
| When is harmonic extension an inference rule? | On the carrier with a proper Gaussian record prior, harmonic extension, an independent constrained solve and predictive-coding flow agree on the posterior interior mean. | [Variational equivalence](docs/CORRESPONDENCES.md#variational-equivalence) |
| Does the same field update work on a different shell? | The area-weighted step preserves the specified Gaussian on the trivalent charts. An alternating mode grows on the cuboctahedron at a step of 3/5. | [Preserved field](docs/CORRESPONDENCES.md#reciprocal-field-gaussian) · [Unstable mode](docs/CORRESPONDENCES.md#cuboctahedral-field-stability) |
| Can a distant receiver detect a changed seam? | In a synthetic two-face control, a bridge perturbation changes its local reading while leaving the distant trace unchanged. Perturbing a seam on the receiver's face gives a nonzero response. | [Bridge and face controls](docs/CORRESPONDENCES.md#bridge-reader-obstruction) |
| Does fair-coin repair conserve mass on a bounded lattice? | Uniform one-marker seam repair agrees with conservative heat on the first FCC ball. Symmetric normalization changes the total mass of a central impulse. | [FCC mass comparison](docs/CORRESPONDENCES.md#fcc-heat-mass-obstruction) |
| What happens when the Jitterbug's joints coalesce in pairs? | The endpoint preserves different observables according to which variables are kept and which clock is used. | [Fixed-bar linkage and proofs](docs/manuscript/91_supplement_jitterbug.md) |

The registry contains **101 executable probes** spanning 47 identifications, 42 disagreements and 12 complementarities. A passing obstruction reproduces a counterexample. Read the domain and controls before applying a result to another graph, prior or measurement. [Complete registry](docs/CORRESPONDENCES.md) · [Scope and assumptions](docs/SCOPE.md)

## Run the comparisons

From the repository root, install the locked package and run a single experiment. The examples use Python 3.14.

```sh
uv sync --locked --python 3.14 --extra dev --extra figures
.venv/bin/oph-fep-synergetics verify --key fresh-pair-reader-risk --json
```

The result reports `link_risk = 1/2`, `phase_risk = 1/4` and `phase_posterior_yes = 2/3`. Exact fractions appear as strings in JSON. The verification guide works through the posterior calculation and the independent decision-rule check. [Replay this experiment](docs/verification.md#replay-a-reader-comparison)

| Task | Command after activating the environment |
| --- | --- |
| Run every probe | `oph-fep-synergetics verify` |
| Select a scope and claim kind | `oph-fep-synergetics verify --pair three-way --kind disagreement` |
| Compare several specific tests | `oph-fep-synergetics verify --key fresh-pair-reader-risk --key bridge-reader-obstruction --json` |
| Inspect the upstream readings and their licences | `oph-fep-synergetics sources` |
| Trace numerical manuscript values | `oph-fep-synergetics values` |
| Check the generated reference documents | `python scripts/render_docs.py --check` |

The package requires Python 3.14 or newer and NumPy. The `dev` extra adds the test tools and `figures` adds Matplotlib. For a pip installation in an activated virtual environment, use `python -m pip install -e '.[dev,figures]'`. The lockfile supplies the environment used for verification.

## Read, build and cite

Development targets **2026.12.31**. This software version is unreleased.
To reproduce a development result, record the exact Git commit alongside
the CLI version. New manuscript builds carry the draft label.
The [version guide](docs/guides/versioning-and-releases.md)
explains how to retrieve the archived paper and identify the later PDF rebuild.

- **Read in order.** The [manuscript guide](docs/manuscript/README.md) links the graphical abstract, main argument, counterexamples and three supplements. The [concordance](docs/CONCORDANCE.md) finds the section that argues a particular claim.
- **Inspect the implementation.** Use the [documentation index](docs/README.md) to move between the mathematical modules, executable probes, manuscript values and figure builders.
- **Rebuild.** The [render procedure](docs/verification.md#render-the-manuscript) uses the pinned Template toolchain to generate the figures, tagged PDF and HTML. Only the [combined PDF](output/pdf/OPH-FEP-Synergetics_combined.pdf) is tracked under `output/`.
- **Test.** The publication gate runs 636 tests with a 90% coverage threshold, the installed CLI, the full probe registry and the generated documents on a clean archive of the candidate commit. [Verification and local CI](docs/verification.md#local-ci)
- **Cite.** Daniel Ari Friedman and Bernhard Mueller, *Observers, Blankets, and Screens*, v0.3.0. Cite the version DOI for the article and use the release tag to recover its source. [Version DOI](https://doi.org/10.5281/zenodo.25090846) · [GitHub v0.3.0](https://github.com/docxology/OPH-FEP-Synergetics/releases/tag/v0.3.0) · [Citation metadata](CITATION.cff) · [Edition history](CHANGELOG.md)

## Sources and reuse

The OPH baseline is the tagged r2081 paper release. The receiver supplement examines the later observer-provenance experiment alongside a local two-loop control. FEP_Formal and QuadMath have their own immutable readings. The source register records each cited file, line range, identifier, role and applicable revision. [Source register](data/sources.json) · [Reading and reuse guide](docs/PROVENANCE.md) · [Post-release supplement](docs/manuscript/92_supplement_records.md)

| Source | Terms and attribution |
| --- | --- |
| [Observer Patch Holography](https://github.com/FloatingPragma/observer-patch-holography) | Software under Apache-2.0. The paper, documentation, figures, data and ledgers carry CC BY-NC-SA 4.0. This project reimplements finite software behaviour and cites upstream identifiers. |
| [FEP_Formal](https://doi.org/10.5281/zenodo.19699233) | CC BY 4.0. The source register identifies the specific topic records used for the FEP readings. |
| [QuadMath](https://doi.org/10.5281/zenodo.16887791) | Apache-2.0. Quadray conventions and lattice arithmetic are used with attribution. |

This repository uses the [MIT licence](LICENSE). Contributions follow the [repository instructions](AGENTS.md).
