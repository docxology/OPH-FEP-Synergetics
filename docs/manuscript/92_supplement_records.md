# Supplement: Changes after the OPH paper release {#sec:post-release}

## From the paper release to the receiver experiment

The paper release and the subsequent development snapshot have separate source-register entries. [@tbl:release-delta] lists the intervening commits in order. The selected reproduction concerns the receiving instrument in the final change. The remaining entries identify the scope of the upstream work.

| Upstream change | Coverage in this edition |
|:----|:----|
| [Held-record comparison of recoil and identity](https://github.com/FloatingPragma/observer-patch-holography/commit/c06e79b9b99da7eaa0e08b7fba80d6527bf1d731) | Source history |
| [Clarification of the charge-loop observation labels](https://github.com/FloatingPragma/observer-patch-holography/commit/2f2f4ddabece1bfded4b5b516ea83164c84d2862) | Source history |
| [Stationary transitions in cap and endpoint comparisons](https://github.com/FloatingPragma/observer-patch-holography/commit/b106023a3d29d04e530925344d6f689f70684dd0) | Source history |
| [Specification of the clock preparation](https://github.com/FloatingPragma/observer-patch-holography/commit/7d062bef99c1f3130ca025a247b7812e29d92bbe) | Source history |
| [Binding, radiation work and exchange signs](https://github.com/FloatingPragma/observer-patch-holography/commit/d6db34a26b67afa040203704f464bb8ac57bdc99) | Source history |
| [Optical areas and transported clocks](https://github.com/FloatingPragma/observer-patch-holography/commit/614778a16414b0103a1a16b39d5bec276d825659) | Source history |
| [Exchange-calibrated energy intervals](https://github.com/FloatingPragma/observer-patch-holography/commit/3e92a859193ee0b0b828c4abdb83cf0915be37e3) | Source history |
| [Charged impulse, fractional charge and optical area](https://github.com/FloatingPragma/observer-patch-holography/commit/1aee7c426e73b1ce9ee967d9eaf7f5ec49b99814) | Source history |
| [Cross-solver impulse counts and test ownership](https://github.com/FloatingPragma/observer-patch-holography/commit/9ebc15868e49f36aa1cefab82087abe0ed04ce81) | Source history |
| [Radiation-quanta counting and the provenance of prepared records](https://github.com/FloatingPragma/observer-patch-holography/commit/fb6b60582afdddabdfadd140697fa510e84dd68c) | Independent bridge and face controls below |

: Changes from the tagged paper release to the frozen development reading. {#tbl:release-delta}

## Which detector sees the added flux?

The release fixes the journal, the area-weighted field and the fresh-pair
reader [@sec:reciprocal-tests]. A subsequent observer study tracks the
preparation and receiving seam of a reported outcome [@ophprovenance].
The probe `bridge-reader-obstruction` implements its unit-face update on
a synthetic chart of two hexagonal face loops connected by a bridge.

**Bridge preparation.** Add unit flux to the bridge. Its row of the
seam-by-face incidence $C$ vanishes, so the face update never receives this
increment. The local bridge reading changes by {{RECIPROCAL_BRIDGE_LOCAL}}.
The recurrence leaves the perturbation on the bridge at every step, hence a
receiver on either loop sees exactly the unperturbed trace.

**Face control.** Add the same flux on a seam of the receiver's face. The
first-step response is {{RECIPROCAL_FACE_FIRST}} in the chosen orientation.
This checks that the receiver responds to a perturbation along a face to
which it is coupled.

With only the distant trace as evidence, the unperturbed and bridge
preparations have equal likelihood on their common observation. Their
posterior odds equal their prior odds. The local bridge measurement
distinguishes them. This conclusion depends on the chart's incidences and
the specified readout.
