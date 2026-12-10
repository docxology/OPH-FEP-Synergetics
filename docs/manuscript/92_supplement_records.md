# Supplement: Changes after the OPH paper release {#sec:post-release}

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

The release fixes the journal, the
area-weighted field and the fresh-pair reader. A subsequent observer study
asks how the preparation and the receiving seam enter a reported outcome
[@ophprovenance]. For `bridge-reader-obstruction` we construct two hexagonal
face loops joined by a bridge and use the later study's unit-face update.
The bridge has a zero row in $C$. Adding unit flux there changes its local
reading by {{RECIPROCAL_BRIDGE_LOCAL}}, and leaves every other seam unchanged
at every step by the field recurrence. Adding the same flux to a seam on the
receiver's face gives first-step response {{RECIPROCAL_FACE_FIRST}} in the
chosen orientation. The positive control checks detector coupling. Two
preparations with indistinguishable distant traces yield unchanged prior
odds to that reader alone. This calculation uses a synthetic chart and
establishes a statement about finite inference and propagation.
