"""Source-bound values quoted by the manuscript.

Every entry carries the value the prose may quote, the exact form where the
source gives one, and the source that establishes it.  ``MANUSCRIPT_VALUES`` is
the single place a number enters the prose, so a change in the code or a re-pin
of a source shows up here rather than inside a sentence.

Where a value can be *derived* from the package it is derived rather than
restated: the registry counts are read from the registry, the tetravolume from
the polyhedron it measures, the packing density from the Voronoi cell.  A
transcribed copy is a number that can silently stop matching its source.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from fractions import Fraction

from ..analysis import registry as registry_module
from ..analysis.provenance import load_sources
from ..core import cohomology_dimensions, icosahedral_carrier
from ..core import controls as control_module
from ..core import invariants as invariant_module
from ..core import network as network_module
from ..core import symmetry as symmetry_module
from ..core.carrier import OPH_NEIGHBOURS
from ..core.sheaf import carrier_sheaf
from ..geometry import (
    angle_defects,
    cuboctahedron_adjacency,
    cuboctahedron_edges,
    cuboctahedron_faces,
    cumulative_count,
    derived_volume_ratios,
    generate_shell,
    icosahedron_tetravolume,
    packing_density,
    shell_count,
    squared_norm,
    tetravolume_galois_norm,
    tetravolume_ratio_squared_exact,
    voronoi_cell,
)
from .archived_observations import ARCHIVED_OBSERVATIONS


@dataclass(frozen=True)
class BoundValue:
    """One value the manuscript may quote, with its source."""

    key: str
    value: object
    source: str
    exact: str | None = None
    note: str | None = None


def _value(key: str) -> BoundValue:
    for entry in MANUSCRIPT_VALUES:
        if entry.key == key:
            return entry
    raise KeyError(key)


def as_dict() -> dict[str, object]:
    """Return the values keyed by identifier, for JSON projection."""
    return {entry.key: entry.value for entry in MANUSCRIPT_VALUES}


def format_value(value: object) -> str:
    """Format a bound value so that it reads naturally inside a sentence.

    Integers stay integers, floats use up to seven significant digits, sequences
    become parenthesised tuples, and mappings become ``name value`` pairs.
    The manuscript injects the formatted token rather than formatting numbers
    itself.
    """
    if isinstance(value, bool):
        return "yes" if value else "no"
    if isinstance(value, int):
        return str(value)
    if isinstance(value, float):
        return f"{value:.7g}"
    if isinstance(value, dict):
        return ", ".join(
            f"{str(key).replace('_', ' ')} {format_value(item)}" for key, item in value.items()
        )
    if isinstance(value, (tuple, list)):
        return "(" + ", ".join(format_value(item) for item in value) + ")"
    return str(value)


def token_for(key: str) -> str:
    """Return the ``TOKEN`` name a bound value is injected under."""
    return key.upper().replace(".", "_")


def as_tokens() -> dict[str, str]:
    """Return the manuscript token mapping, rejecting ambiguous token names."""
    entries_by_token: dict[str, BoundValue] = {}
    for entry in MANUSCRIPT_VALUES:
        token = token_for(entry.key)
        if token in entries_by_token:
            previous = entries_by_token[token].key
            raise ValueError(
                f"Manuscript token {token!r} collides for {previous!r} and {entry.key!r}"
            )
        entries_by_token[token] = entry
    return {token: format_value(entry.value) for token, entry in entries_by_token.items()}


def _carrier() -> object:
    return icosahedral_carrier()


def _registry_counts() -> dict[str, int]:
    """Count the registry by kind and by pairwise scope, from the registry itself."""
    counts = {"entries": len(registry_module.CORRESPONDENCES)}
    for kind in (
        registry_module.ISOMORPHISM,
        registry_module.DISAGREEMENT,
        registry_module.COMPLEMENTARITY,
    ):
        counts[kind] = sum(1 for entry in registry_module.CORRESPONDENCES if entry.kind == kind)
    for pair in registry_module.PAIRS:
        counts[pair] = sum(1 for entry in registry_module.CORRESPONDENCES if entry.pair == pair)
    return counts


def _shell_free_energy_levels() -> tuple[int, ...]:
    """Count the distinct values of ``||q||^2 / 2`` on each of the first five shells."""
    return tuple(len({squared_norm(site) for site in generate_shell(k)}) for k in range(1, 6))


def _shared_free_energy_levels() -> tuple[float, ...]:
    """Return the free-energy levels that occur on more than one of the first five shells."""
    shells: dict[float, set[int]] = {}
    for k in range(1, 6):
        for site in generate_shell(k):
            shells.setdefault(0.5 * float(squared_norm(site)), set()).add(k)
    return tuple(sorted(level for level, carriers in shells.items() if len(carriers) > 1))


def _network_adjacency() -> list[list[int]]:
    """Return the carrier's adjacency as exact integers for the network readings."""
    return [[int(value) for value in row] for row in icosahedral_carrier().adjacency_matrix()]


def _resistance_readings() -> dict[str, object]:
    """Read the resistance ladder, the pair counts and the Kirchhoff index."""
    adjacency = _network_adjacency()
    ladder = network_module.resistance_ladder(adjacency)
    return {
        "adjacent": str(ladder[0][1]),
        "distance_two": str(ladder[1][1]),
        "antipodal": str(ladder[2][1]),
        "pair_counts": tuple(pairs for _, _, pairs in ladder),
        "kirchhoff_index": int(network_module.kirchhoff_index(adjacency)),
    }


def _shell_readings() -> dict[str, object]:
    """Read the carrier's shells around a port against the lattice's own shells."""
    adjacency = _network_adjacency()
    shells = network_module.distance_distribution(adjacency)
    onward, back = network_module.intersection_array(adjacency)
    return {
        "carrier": shells[1:],
        "lattice": tuple(shell_count(step) for step in range(1, len(shells))),
        "diameter": len(shells) - 1,
        "intersection": "("
        + ", ".join(str(value) for value in onward)
        + "; "
        + ", ".join(str(value) for value in back)
        + ")",
    }


def _defect_readings() -> dict[str, object]:
    """Read the angle defect of the carrier's triangulation, in units of pi."""
    carrier = icosahedral_carrier()
    defects = angle_defects(carrier.faces, carrier.port_count)
    return {
        "per_port": str(defects["per_vertex"][0]),
        "total": str(defects["total"]),
        "euler_characteristic_times_two": defects["euler_characteristic_times_two"],
    }


def _cuboctahedron_readings() -> dict[str, int]:
    """Read the counts that separate the cuboctahedron from the carrier."""
    adjacency = [list(row) for row in cuboctahedron_adjacency()]
    faces = cuboctahedron_faces()
    return {
        "spanning_trees": invariant_module.spanning_tree_number_of_adjacency(adjacency),
        "triangles": len(faces["triangles"]),
        "squares": len(faces["squares"]),
        "edges": len(cuboctahedron_edges()),
        "matchings": network_module.subgraph_census(adjacency)["perfect_matchings"],
    }


def _conjugate_tetravolume() -> float:
    """Return the tetravolume of the solid whose squared volume is the conjugate.

    Conjugating ``sqrt 5`` in ``175 + 75 sqrt 5`` gives a positive square, and its
    root is the volume of the conjugate solid. The two volumes multiply to the
    exact norm 50, which is what makes the conjugation a usable check rather than
    a curiosity.
    """
    first, second = tetravolume_ratio_squared_exact()
    return math.sqrt(float(first) - float(second) * math.sqrt(5.0))


_COUNTS = _registry_counts()
_COHOMOLOGY = cohomology_dimensions(carrier_sheaf(icosahedral_carrier()))
_EQUIVARIANCE = symmetry_module.law_equivariance()
_ICOSAHEDRON = icosahedron_tetravolume()
_DENSITY = packing_density()
_CELL = voronoi_cell()
_IVM_VOLUMES = derived_volume_ratios()
_SHELL_LEVELS = _shell_free_energy_levels()
_SHARED_LEVELS = _shared_free_energy_levels()
#: The network readings each solve exact rational systems, so they are read once.
_RESISTANCE = _resistance_readings()
_SHELLS = _shell_readings()
_DEFECTS = _defect_readings()
_CUBOCTAHEDRON = _cuboctahedron_readings()
_CENSUS = network_module.subgraph_census(_network_adjacency())


def _measurement(value: object) -> float:
    """Read a numeric probe field without admitting flags or numeric strings."""
    if isinstance(value, bool) or not isinstance(value, (int, float, Fraction)):
        raise TypeError(f"expected a numeric measurement, got {type(value).__name__}")
    return float(value)


def _count(value: object) -> int:
    """An exact count must not be truncated from a floating measurement."""
    if type(value) is not int:
        raise TypeError(f"expected an integer count, got {type(value).__name__}")
    return value


def _series(value: object) -> tuple[object, ...] | list[object]:
    """Rows and ordered readings are returned as tuples or lists by the probes."""
    if not isinstance(value, (tuple, list)):
        raise TypeError(f"expected a probe series, got {type(value).__name__}")
    return value


def _table(value: object) -> dict[object, object]:
    """A keyed probe result must remain a table, including integer-indexed shells."""
    if not isinstance(value, dict):
        raise TypeError(f"expected a probe table, got {type(value).__name__}")
    return value


def _probe_values(key: str) -> dict[str, object]:
    """Run one registered probe; probe-derived values quote what verify reports."""
    result = registry_module.by_key()[key].run()
    if not result.passed:
        raise AssertionError(f"probe {key} failed while binding manuscript values")
    return dict(result.values)


def _chart_values() -> tuple[BoundValue, ...]:
    """The derived port chart, one bound value per port, for the adjacency table."""
    return tuple(
        BoundValue(
            f"carrier.chart_{index}",
            ", ".join(str(port) for port in row),
            "core/carrier.py OPH_NEIGHBOURS: the port chart derived from OPH's ORIENTED_FACES",
            None,
            note=f"the five neighbours of port {index}",
        )
        for index, row in enumerate(OPH_NEIGHBOURS)
    )


#: Probe outputs the prose quotes directly. Running the probes here keeps the
#: bound values and the verified values from drifting apart: a change in a
#: probe changes the prose at the next render or fails the suite.
_VE = _probe_values("variational-equivalence")
_FE = _probe_values("free-energy-dictionary")
_COLLISION = _probe_values("free-energy-name-collision")
_CERT = _probe_values("certificate-species")
_SPECTRUM = _probe_values("spectral-gap")
_PR01 = _probe_values("pr01-obstruction")
_BLANKET = _probe_values("stationary-blanket")
_SOLENODIAL = _probe_values("solenoidal-freedom")
_DSTAB = _probe_values("d-stability")
_MEDIATOR = _probe_values("mediator-obstruction")
_REDUCTION = _probe_values("reduction-criterion")
_FOURCYCLE = _probe_values("four-cycle-local-minimum")
_EP = _probe_values("equilibrium-propagation")
_REPLICATOR = _probe_values("replicator-potential")
_GMRF = _probe_values("gmrf-independence")
_EIGEN = _probe_values("eigenspace-irreducibility")
_EX = _probe_values("existence-without-reachability")
_KL = _probe_values("kl-lattice-metric")
_SHEAF_COHOMOLOGY = _probe_values("sheaf-cohomology")
_CONDITIONING = _probe_values("repair-is-conditioning")
_REPAIR_VARIANCE = _probe_values("binary-conditional-variance")
_CHORDS = _probe_values("carrier-spectral-chords")
_IVM_COSETS = _table(_probe_values("quadray-ivm")["quadray_cosets"])
_SHELL_ENERGY = _probe_values("shell-vs-free-energy")
_KISSING = _probe_values("kissing-twelve")
_ICOSA = _probe_values("icosahedron-tetravolume")


def _extension_values() -> tuple[BoundValue, ...]:
    """Bind the quantities used in the finite extensions chapter."""
    groups = (
        (
            "repair-first-entry",
            {
                "entry.hazard": "hazard_per_attempt",
                "entry.mean": "mean_attempts",
                "entry.variance": "variance_attempts",
                "entry.tv": "entry_to_stationary_total_variation",
                "entry.port_marginal": "entry_one_port_occupancy",
                "entry.support_ratio": "entry_to_stationary_support_ratio",
            },
        ),
        (
            "repair-distance-lumping",
            {
                "distance.class_sizes": "class_sizes",
                "distance.stationary_masses": "stationary_class_masses",
            },
        ),
        (
            "grounded-forest-precision",
            {
                "forest.pairs_checked": "pairs_checked",
                "forest.triples_checked": "triples_checked",
            },
        ),
        (
            "greedy-record-placement",
            {
                "forest.best_triple": "best_triple_determinant",
                "forest.worst_triple": "worst_triple_determinant",
                "forest.greedy_triple": "greedy_triple_determinant",
                "forest.entropy_ratio": "optimum_to_greedy_ratio",
            },
        ),
        (
            "planar-dual-covariance",
            {
                "dual.carrier_resistances": "carrier_resistances",
                "dual.ivm_resistances": "ivm_resistances",
                "dual.matrix_entries": "matrix_entries",
            },
        ),
        (
            "cuboctahedral-spectral-chords",
            {
                "fcc.chord_factor": "chord_to_lowest_variance_factor",
                "fcc.kirchhoff_index": "kirchhoff_index",
            },
        ),
        (
            "cuboctahedral-distance-split",
            {
                "fcc.distance_two_chords": "distance_two_chords",
                "fcc.distance_two_resistances": "distance_two_resistances",
            },
        ),
    )
    values = []
    for key, bindings in groups:
        evidence = _probe_values(key)
        for name, field in bindings.items():
            values.append(BoundValue(name, evidence[field], f"probe:{key}:{field}"))
    return tuple(values)


def _three_way_values() -> tuple[BoundValue, ...]:
    """Bind the measured quantities quoted in the three-way chapter."""
    groups = (
        (
            "repair-distance-counterexample",
            (
                "fcc_middle_variances",
                "fcc_common_neighbours",
                "fcc_inward",
                "fcc_stationary_inward",
                "fcc_history_inward",
            ),
        ),
        ("repair-contrast-quotient", ("fcc_attempts", "fcc_quotient", "fcc_stationary")),
        ("copied-dual-weight-obstruction", ("dual_changed_weight", "dual_copied_sums")),
        (
            "quadratic-even-field",
            (
                "carrier_quadratic_frame",
                "fcc_quadratic_frame",
                "carrier_quadratic_precision",
                "fcc_quadratic_precisions",
                "fcc_quadratic_eigenvalues",
            ),
        ),
        (
            "quadratic-isotropy-obstruction",
            (
                "fcc_diagonal_variance",
                "fcc_off_diagonal_variance",
                "fcc_quadratic_variance_ratio",
            ),
        ),
        (
            "central-plane-screening",
            (
                "carrier_planes",
                "carrier_cross_seams",
                "carrier_screen_ratio",
                "fcc_planes",
            ),
        ),
        ("repair-centroid-memory", ("carrier_centroid_probs", "fcc_centroid_probs")),
    )
    entries: list[BoundValue] = []
    for probe, fields in groups:
        evidence = _probe_values(probe)
        entries.extend(
            BoundValue(f"three.{field}", evidence[field], f"probe:{probe}:{field}")
            for field in fields
        )
    return tuple(entries)


def _transfer_values() -> tuple[BoundValue, ...]:
    """Bind the exact measurements quoted in the transfer chapter."""
    groups = (
        ("distance-regular-repair", ("cube_resistances",)),
        (
            "periodic-fcc-contrast-collision",
            (
                "periodic_fcc_vertices",
                "periodic_fcc_degree",
                "periodic_fcc_collision",
                "periodic_fcc_displacements",
                "periodic_fcc_target",
                "periodic_fcc_jumps",
                "periodic_fcc_history",
            ),
        ),
        ("linear-lag-closure", ("24cell_unit_lag",)),
        (
            "single-seam-lag-obstruction",
            (
                "24cell_weight",
                "24cell_weighted_lag_two",
                "24cell_lag_defect",
            ),
        ),
        ("surface-harmonic-covariance", ("torus_cells", "torus_unit_residual")),
        (
            "copied-surface-weight-obstruction",
            ("torus_reciprocal_residual", "torus_copied_residual"),
        ),
        ("root-shell-quadratic-precision", ("root_dimensions", "24cell_quadratic_variance")),
        ("fcc-plane-screen-transfer", ("fcc_second_plane_records",)),
        ("centered-gaussian-screen-obstruction", ("fcc_second_sum_ratios",)),
    )
    entries: list[BoundValue] = []
    for probe, fields in groups:
        evidence = _probe_values(probe)
        entries.extend(
            BoundValue(f"transfer.{field}", evidence[field], f"probe:{probe}:{field}")
            for field in fields
        )
    return tuple(entries)


def _readout_transfer_values() -> tuple[BoundValue, ...]:
    """Bind the finite motion and pair-projection transfer examples."""
    groups = (
        ("moving-readout-history", ("triple_defects", "augmentation_dimensions")),
        ("consecutive-readout-obstruction", ("endpoint_defect", "adjacent_covariances")),
        (
            "pair-precision-sign-obstruction",
            ("path4_precision", "path4_lag_trace", "path6_precision"),
        ),
        ("pair-count-lumpability-obstruction", ("cycle4_history",)),
        ("switching-pair-obstruction", ("switch_lag_defect", "switch_history")),
    )
    entries: list[BoundValue] = []
    for probe, fields in groups:
        evidence = _probe_values(probe)
        entries.extend(
            BoundValue(f"readout.{field}", evidence[field], f"probe:{probe}:{field}")
            for field in fields
        )
    return tuple(entries)


def _jitterbug_values() -> tuple[BoundValue, ...]:
    """Bind the measured quantities quoted for the Jitterbug linkage."""
    groups = (
        (
            "jitterbug-rigid-motion",
            (
                "rigid_triangles",
                "rigid_bars",
                "octahedral_joints",
                "octahedral_edges",
            ),
        ),
        ("jitterbug-graph-obstruction", ("icosahedral_edges", "matching_edges")),
        (
            "jitterbug-weighted-precision",
            ("matching_variances", "precision_ratio", "even_diagonal_eigenvalue"),
        ),
        ("jitterbug-coordinate-closure", ("chord_factors",)),
        (
            "jitterbug-nearest-only-obstruction",
            (
                "contracted_edge_counts",
                "centred_nullity",
                "metric_first_vs_collapse_first_edges",
                "sphere_contact_threshold_squared",
            ),
        ),
        (
            "jitterbug-weight-policy-obstruction",
            (
                "half_pose_weight",
                "half_pose_retention",
                "unit_hull_half_defect",
                "inverse_square_third_defect",
            ),
        ),
        (
            "jitterbug-octahedral-gaussian-limit",
            ("octahedral_full_contrasts", "octahedral_unit_bar_chord_factor"),
        ),
        ("jitterbug-pair-load-memory", ("stationary_return_probabilities_half_pose",)),
        (
            "jitterbug-averaged-repair-limit",
            (
                "microstate_count",
                "pair_load_count",
                "mass_clock_decay_rate",
                "centred_count_covariance",
            ),
        ),
        (
            "jitterbug-moving-closure-obstruction",
            (
                "moving_poses",
                "moving_covariance_scale",
                "moving_defect",
                "reversal_defect",
            ),
        ),
        ("jitterbug-augmented-lag-realization", ("odd_readout_dimension",)),
        (
            "jitterbug-pair-projection-defect",
            (
                "pair_mean_opposite_precision",
                "pair_mean_contrast_variances",
                "pair_odd_lag_defect",
            ),
        ),
    )
    # Supplement-only readings: a probe field quoted under a more specific key,
    # or one row of a probe's per-pose table (the ``:N`` source suffix).
    renamed = (
        ("jitterbug-graph-obstruction", "incidences_cuboctahedron", "incidence_counts", 0),
        ("jitterbug-graph-obstruction", "incidences_intermediate", "incidence_counts", 1),
        ("jitterbug-graph-obstruction", "incidences_icosahedron", "incidence_counts", 2),
        ("jitterbug-graph-obstruction", "incidences_contracted", "incidence_counts", 3),
        (
            "jitterbug-nearest-only-obstruction",
            "threshold_contact_count",
            "threshold_contact_count",
            None,
        ),
        (
            "jitterbug-nearest-only-obstruction",
            "sphere_overlap_counts",
            "sphere_overlap_counts",
            None,
        ),
        (
            "jitterbug-weight-policy-obstruction",
            "inverse_square_third_weight",
            "inverse_square_third_weight",
            None,
        ),
        (
            "jitterbug-octahedral-gaussian-limit",
            "octahedral_limit_spectrum",
            "pair_mean_spectrum",
            None,
        ),
        (
            "jitterbug-pair-load-memory",
            "witness_probabilities_half_pose",
            "witness_probabilities_half_pose",
            None,
        ),
        (
            "jitterbug-pair-load-memory",
            "stationary_return_bias_factor",
            "stationary_return_bias_factor",
            None,
        ),
        ("jitterbug-averaged-repair-limit", "positive_rates", "positive_rates", None),
        ("jitterbug-moving-closure-obstruction", "expanding_defect", "expanding_defect", None),
        ("jitterbug-pair-projection-defect", "pair_projection_weights", "sample_weights", None),
        ("jitterbug-pair-projection-defect", "lag_defect_rank", "lag_defect_rank", None),
    )
    entries: list[BoundValue] = []
    for probe, fields in groups:
        evidence = _probe_values(probe)
        entries.extend(
            BoundValue(f"jitterbug.{field}", evidence[field], f"probe:{probe}:{field}")
            for field in fields
        )
    for probe, key, field, row in renamed:
        evidence = _probe_values(probe)
        if row is None:
            entries.append(
                BoundValue(f"jitterbug.{key}", evidence[field], f"probe:{probe}:{field}")
            )
        else:
            entries.append(
                BoundValue(
                    f"jitterbug.{key}",
                    tuple(_series(_series(evidence[field])[row])),
                    f"probe:{probe}:{field}:{row}",
                    note="bars, hull edges, nearest pairs and outer sphere contacts",
                )
            )
    entries.extend(_jitterbug_registry_values())
    return tuple(entries)


def _jitterbug_registry_values() -> tuple[BoundValue, ...]:
    """Count the Jitterbug entries of the registry by kind, from the registry itself."""
    entries = [
        entry for entry in registry_module.CORRESPONDENCES if entry.key.startswith("jitterbug-")
    ]
    source = "analysis/registry.py: the entries whose keys begin with jitterbug-"
    return (
        BoundValue("jitterbug.registry_entries", len(entries), source),
        BoundValue(
            "jitterbug.registry_identifications",
            sum(entry.kind == registry_module.ISOMORPHISM for entry in entries),
            source,
        ),
        BoundValue(
            "jitterbug.registry_obstructions",
            sum(entry.kind == registry_module.DISAGREEMENT for entry in entries),
            source,
        ),
    )


def _reciprocal_values() -> tuple[BoundValue, ...]:
    """Bind the independently computed reciprocal comparisons to their probes."""
    fields = (
        (
            "journal-distance-closure",
            (
                ("small_seal", "level0_seal"),
                ("large_seal", "level1_seal"),
            ),
        ),
        (
            "fresh-pair-reader-risk",
            (
                ("link_risk", "link_risk"),
                ("phase_risk", "phase_risk"),
                ("phase_posterior", "phase_posterior_yes"),
                ("phase_threshold", "phase_threshold"),
            ),
        ),
        (
            "reciprocal-field-gaussian",
            (
                ("displaced_kl", "displaced_kl"),
                ("field_step", "step"),
            ),
        ),
        (
            "cuboctahedral-field-stability",
            (
                ("face_eigenvalue", "alternating_eigenvalue"),
                ("control_step", "step"),
                ("mode_trace", "mode_trace"),
            ),
        ),
        (
            "fcc-heat-mass-obstruction",
            (
                ("fcc_sites", "sites"),
                ("fcc_seams", "seams"),
                ("heat_alpha", "alpha"),
                ("symmetric_mass", "symmetric_mass"),
            ),
        ),
        (
            "bridge-reader-obstruction",
            (
                ("bridge_local", "bridge_local_change"),
                ("face_first", "same_face_first"),
            ),
        ),
    )
    entries: list[BoundValue] = []
    for probe, readings in fields:
        evidence = _probe_values(probe)
        for key, field in readings:
            entries.append(
                BoundValue(f"reciprocal.{key}", evidence[field], f"probe:{probe}:{field}")
            )
    return tuple(entries)


def _source_pin_values() -> tuple["BoundValue", ...]:
    """The number of identifiers each source pin cites, read from the pin file."""
    return tuple(
        BoundValue(
            f"sources.{pin.id}.cited_identifiers",
            len(pin.cited),
            f"data/sources.json, cited_identifiers of the {pin.name} pin",
            note="each identifier names a file, a line range and a symbol at the pinned commit",
        )
        for pin in load_sources()
    )


def _fair_coin_values() -> tuple[BoundValue, ...]:
    """Bind the fair-coin binary control to its retained probe."""
    kernel = _probe_values("comparison-native-kernel")
    rows = (
        (
            "candidate.kernel_entries",
            kernel["kernel_entries"],
            "comparison-native-kernel:kernel_entries",
        ),
        (
            "candidate.stay_adjacent",
            _series(kernel["stay_adjacent"])[0],
            "comparison-native-kernel:stay_adjacent:0",
        ),
        (
            "candidate.stay_separated",
            _series(kernel["stay_separated"])[0],
            "comparison-native-kernel:stay_separated:0",
        ),
        (
            "candidate.move_probability",
            _series(kernel["move_probabilities"])[0],
            "comparison-native-kernel:move_probabilities:0",
        ),
        (
            "candidate.doubled_rows",
            kernel["full_shell_rows_differing"],
            "comparison-native-kernel:full_shell_rows_differing",
        ),
        (
            "candidate.one_load_multiplicities",
            kernel["one_load_multiplicity_sequence"],
            "comparison-native-kernel:one_load_multiplicity_sequence",
        ),
    )
    return tuple(BoundValue(key, value, f"probe:{source}") for key, value, source in rows)


def _first_federation_count(reading: object) -> int:
    """Read a count from a successful registry probe, rejecting a malformed series."""
    if not isinstance(reading, tuple) or not reading or type(reading[0]) is not int:
        raise ValueError("expected a nonempty tuple starting with an integer federation count")
    return reading[0]


def _federation_values() -> tuple[BoundValue, ...]:
    """Bind the federation quantities quoted in the federation section."""
    dual = _probe_values("federation-geodesic-dual")
    blanket = _probe_values("federation-cell-blanket")
    trees = _probe_values("federation-dual-tree-number")
    gateway = _probe_values("gateway-labelling-obstruction")
    orbits = _probe_values("federation-seam-orbits")
    rows = (
        ("federation.cells", dual["cells"], "federation-geodesic-dual:cells"),
        ("federation.links", dual["cell_links"], "federation-geodesic-dual:cell_links"),
        ("federation.faces", dual["goldberg_faces"], "federation-geodesic-dual:goldberg_faces"),
        ("federation.hexagons", dual["hexagons"], "federation-geodesic-dual:hexagons"),
        (
            "federation.pentagons",
            _first_federation_count(dual["pentagons"]),
            "federation-geodesic-dual:pentagons:0",
        ),
        (
            "federation.automorphisms",
            _first_federation_count(dual["cell_graph_automorphisms"]),
            "federation-geodesic-dual:cell_graph_automorphisms:0",
        ),
        ("federation.ports", dual["ports"], "federation-geodesic-dual:ports"),
        ("federation.seams", dual["seams"], "federation-geodesic-dual:seams"),
        ("federation.port_faces", dual["faces"], "federation-geodesic-dual:faces"),
        (
            "federation.blanket_size",
            _first_federation_count(blanket["blanket_sizes_seen"]),
            "federation-cell-blanket:blanket_sizes_seen:0",
        ),
        ("federation.blanket_cells", blanket["cells"], "federation-cell-blanket:cells"),
        (
            "federation.tree_numbers",
            trees["cell_graph_tree_numbers"],
            "federation-dual-tree-number:cell_graph_tree_numbers",
        ),
        (
            "federation.tree_ratio",
            gateway["tree_ratio"],
            "gateway-labelling-obstruction:tree_ratio",
        ),
        (
            "federation.tree_digits",
            _first_federation_count(gateway["tree_number_digits"]),
            "gateway-labelling-obstruction:tree_number_digits:0",
        ),
        (
            "federation.kron_conductances",
            gateway["kron_conductances"],
            "gateway-labelling-obstruction:kron_conductances",
        ),
        (
            "federation.link_orbits",
            orbits["cell_link_orbit_sizes"],
            "federation-seam-orbits:cell_link_orbit_sizes",
        ),
    )
    return tuple(BoundValue(key, value, f"probe:{source}") for key, value, source in rows)


MANUSCRIPT_VALUES: tuple[BoundValue, ...] = (
    BoundValue("carrier.ports", 12, "OPH carrier (book/44-appendix-a.md:45)", "twelve"),
    BoundValue("carrier.seams", 30, "OPH carrier (book/44-appendix-a.md:45)", "thirty"),
    BoundValue("carrier.faces", 20, "OPH carrier (book/44-appendix-a.md:45)", "twenty"),
    BoundValue(
        "carrier.degree",
        5,
        "OPH carrier: 'Every port meets five triangles' (book/44-appendix-a.md:45)",
        "five",
    ),
    BoundValue(
        "carrier.lambda1",
        2.763932022500210,
        "OPH carrier Laplacian spectrum",
        "5 - sqrt(5)",
    ),
    BoundValue(
        "carrier.shell_gap",
        0.04606553370833684,
        "'Agreement and Surprise' Section 6.2: the spectral gap on the shell and the full carrier",
        "(5 - sqrt(5)) / 60",
    ),
    BoundValue(
        "shell.total_two",
        78,
        "OPH model/candidate_laws/contrast_memory_spherical_v1/replay.py:48-53 (cell) and the paper Section 6.2",
        "C(13, 11)",
    ),
    BoundValue(
        "shell.binary",
        66,
        "OPH model/candidate_laws/contrast_memory_spherical_v1/replay.py:48-53 (cell)",
        None,
    ),
    BoundValue(
        "shell.transitions",
        4680,
        "78 configurations x 30 seams x 2 coins",
        "78 * 30 * 2",
    ),
    BoundValue(
        "shell.strict_descent",
        120,
        "gated_descent_census over the 78-state shell",
        None,
        note="broken-seam repairs that strictly lower the quadratic energy",
    ),
    BoundValue(
        "shell.zero_descent",
        600,
        "gated_descent_census over the 78-state shell",
        None,
        note="mismatch-one moves that leave the quadratic energy unchanged; the executable content of PR-01",
    ),
    BoundValue(
        "shell.noop",
        3960,
        "gated_descent_census over the 78-state shell",
        None,
    ),
    BoundValue(
        "shell.multiplicities",
        (1, 2, 50, 52),
        "path_multiplicity_census; the paper's 'm in {1, 2, 50, 52}'",
        "{1, 2, 50, 52}",
        note="native transition multiplicities; the conditional surprisal of a path is a sum of log(60/m) terms",
    ),
    BoundValue(
        "schedule.affine_contrast",
        0.023040849975,
        "'Agreement and Surprise' Section 4.4",
        "921633999 / 40000000000",
        note="the centered-contrast difference between full and half-damped iteration after twelve steps",
    ),
    BoundValue(
        "d_stability.routh_k4",
        (1.0, 6.0, -2.0, 24.0),
        "'Agreement and Surprise' Section 4.1",
        "(1, 6, -2, 24)",
        note="the Routh first column at k = 4; two right-half-plane roots",
    ),
    BoundValue(
        "d_stability.lyapunov_determinant",
        4.2592592592592595,
        "'Agreement and Surprise' Proposition 10",
        "115 / 27",
    ),
    BoundValue(
        "two_node.relaxation_min_radius",
        0.84,
        "'Agreement and Surprise' Proposition 15: 'at distance at least 0.84'",
        None,
        note="the package reports a separate minimum over the sampled integration window",
    ),
    BoundValue(
        "two_node.relaxation_period",
        7.58,
        "'Agreement and Surprise' Proposition 15: 'period 7.58 in units of the relaxation time'",
        None,
        note="the package estimates the return time from a separate numerical trajectory",
    ),
    BoundValue(
        "two_node.sync_min_radius",
        _measurement(_EX["sync_map_min_radius"]),
        "two_node_orbit_min_radius",
        None,
        note="minimum over the synchronous sample after the discarded transient",
    ),
    BoundValue(
        "ivm.neighbor_moves",
        12,
        "QuadMath src/quadmath/core/quadray.py: IVM_NEIGHBOR_MOVES",
        "the distinct permutations of (2, 1, 1, 0)",
    ),
    BoundValue(
        "ivm.neighbor_squared_distance",
        8,
        "QuadMath src/quadmath/core/quadray.py: IVM_NEIGHBOR_MOVES under DEFAULT_EMBEDDING",
        None,
        note="center-to-neighbor distance 2*sqrt(2) in the scale-one embedding",
    ),
    BoundValue(
        "ivm.shell_counts",
        tuple(shell_count(k) for k in range(5)),
        "geometry/lattice.py shell_count",
        "1 for k = 0; 10k^2 + 2 for k >= 1",
    ),
    BoundValue(
        "ivm.cumulative_counts",
        tuple(cumulative_count(k) for k in range(5)),
        "geometry/lattice.py cumulative_count",
        None,
    ),
    BoundValue(
        "ivm.volume_ratios",
        {name: int(volume) for name, volume in _IVM_VOLUMES.items()},
        "geometry/exact.py derived_volume_ratios: exact volumes from explicit vertex sets",
        None,
        note="unit IVM tetrahedron = 1",
    ),
    BoundValue(
        "mediator.threshold",
        control_module.mediator_threshold_from_certificate(),
        "core/controls.py mediator_threshold_from_certificate; 'Agreement and Surprise' Proposition 8",
        "1/3",
        note="a pairwise representation of the reduced boundary exists exactly when epsilon >= 1/3",
    ),
    BoundValue(
        "mediator.printed_threshold",
        f"{float(control_module.mediator_threshold_from_certificate()):.7f}",
        "core/controls.py mediator_threshold_from_certificate, rounded to seven decimal places",
        note="the printed decimal lies strictly below the certified threshold",
    ),
    BoundValue(
        "directed_gradient.direct",
        (1.0, 0.0),
        "'Agreement and Surprise' Appendix B",
        "-J^{-1} c",
    ),
    BoundValue(
        "directed_gradient.adjoint",
        (1.0, 2.0),
        "'Agreement and Surprise' Appendix B",
        "-J^{-T} c",
    ),
    BoundValue(
        "fep_formal.topics",
        168,
        "FEP_Formal config/catalogue_metadata.yaml, roster fep-001 .. fep-168",
        "168",
    ),
    BoundValue(
        "paper.five_surprises",
        ("numerical", "bayesian", "surprisal", "critic", "meaningful"),
        "'Agreement and Surprise' Table 7",
        None,
        note="the probe evaluates a residual norm, divergence between clamped posteriors, and absolute record surprisal",
    ),
    BoundValue(
        "d_stability.routh_onset",
        3.1622776601683795,
        "'Agreement and Surprise' Section 4.1 characteristic polynomial, derived here",
        "sqrt(10)",
        note="the third Routh entry is 2(10 - k^2)/(k + 2), so for k > 0 stability holds exactly when k < sqrt(10)",
    ),
    BoundValue(
        "two_node.relaxation_min_radius_measured",
        _measurement(_EX["relaxation_min_radius"]),
        "two_node_relaxation_orbit, measured in this package",
        None,
        note="minimum over the finite post-transient relaxation sample",
    ),
    BoundValue(
        "two_node.relaxation_max_radius",
        _measurement(_EX["relaxation_max_radius"]),
        "two_node_relaxation_orbit, measured in this package",
        None,
        note="maximum over the finite post-transient relaxation sample",
    ),
    BoundValue(
        "two_node.relaxation_period_measured",
        _measurement(_EX["relaxation_period"]),
        "two_node_relaxation_orbit, measured in this package by RK4 at dt = 5e-4",
        None,
        note=(
            "mean interval between interpolated upward crossings of the positive x axis after "
            "40 time units of transient; within 1e-7 of the closed-form cycle of "
            "two_node_relaxation_cycle"
        ),
    ),
    BoundValue(
        "registry.entries",
        _COUNTS["entries"],
        "analysis/registry.py CORRESPONDENCES",
        str(_COUNTS["entries"]),
    ),
    BoundValue(
        "registry.isomorphisms",
        _COUNTS[registry_module.ISOMORPHISM],
        "analysis/registry.py CORRESPONDENCES",
        str(_COUNTS[registry_module.ISOMORPHISM]),
    ),
    BoundValue(
        "registry.disagreements",
        _COUNTS[registry_module.DISAGREEMENT],
        "analysis/registry.py CORRESPONDENCES",
        str(_COUNTS[registry_module.DISAGREEMENT]),
    ),
    BoundValue(
        "registry.complementarities",
        _COUNTS[registry_module.COMPLEMENTARITY],
        "analysis/registry.py CORRESPONDENCES",
        str(_COUNTS[registry_module.COMPLEMENTARITY]),
    ),
    BoundValue(
        "registry.oph_fep",
        _COUNTS[registry_module.OPH_FEP],
        "analysis/registry.py CORRESPONDENCES, pairwise scope oph-fep",
        None,
    ),
    BoundValue(
        "registry.fep_synergetics",
        _COUNTS[registry_module.FEP_SYNERGETICS],
        "analysis/registry.py CORRESPONDENCES, pairwise scope fep-synergetics",
        None,
    ),
    BoundValue(
        "registry.synergetics_oph",
        _COUNTS[registry_module.SYNERGETICS_OPH],
        "analysis/registry.py CORRESPONDENCES, pairwise scope synergetics-oph",
        None,
    ),
    BoundValue(
        "registry.three_way",
        _COUNTS[registry_module.THREE_WAY],
        "analysis/registry.py CORRESPONDENCES, pairwise scope three-way",
        None,
    ),
    BoundValue(
        "carrier.tree_number",
        invariant_module.spanning_tree_number(),
        "core/invariants.py, Kirchhoff: the exact reduced-Laplacian determinant",
        "5184000",
    ),
    BoundValue(
        "gmrf.marginal_variance",
        float(invariant_module.marginal_variance()),
        "core/invariants.py, the reciprocal spectrum summed exactly in the rationals",
        "7/36",
    ),
    BoundValue(
        "gmrf.blanket_size",
        invariant_module.blanket_sizes()[0],
        "core/invariants.py: the Markov blanket of a port is its neighbours",
        "five",
    ),
    BoundValue(
        "gmrf.pairwise_precision",
        min(invariant_module.pairwise_precision().values()),
        "core/invariants.py: every seam's pairwise precision entry",
        "-1",
    ),
    BoundValue(
        "sheaf.coboundary_rank",
        _COHOMOLOGY["coboundary_rank"],
        "core/sheaf.py cohomology_dimensions, the rank of the coboundary",
        None,
    ),
    BoundValue(
        "sheaf.h0",
        _COHOMOLOGY["h0"],
        "core/sheaf.py: the global sections of the carrier's scalar sheaf",
        "one",
    ),
    BoundValue(
        "sheaf.h1",
        _COHOMOLOGY["h1"],
        "core/sheaf.py: edge assignments modulo coboundaries",
        None,
    ),
    BoundValue(
        "sheaf.euler_characteristic",
        _COHOMOLOGY["euler_characteristic"],
        "core/sheaf.py: twelve nodes minus thirty edges",
        "12 - 30",
    ),
    BoundValue(
        "sheaf.surface_betti",
        tuple(_count(value) for value in _series(_SHEAF_COHOMOLOGY["surface_betti"])),
        "probe:sheaf-cohomology:surface_betti",
        "(1, 0, 1)",
        note="the constant sheaf on the two-complex: ports, seams and faces",
    ),
    BoundValue(
        "sheaf.surface_euler_characteristic",
        _count(_SHEAF_COHOMOLOGY["surface_euler_characteristic"]),
        "probe:sheaf-cohomology:surface_euler_characteristic",
        "12 - 30 + 20",
    ),
    BoundValue(
        "sheaf.face_coboundary_rank",
        _count(_SHEAF_COHOMOLOGY["face_coboundary_rank"]),
        "probe:sheaf-cohomology:face_coboundary_rank",
        None,
        note="the rank of the face-seam incidence, equal to the graph's cycle rank",
    ),
    BoundValue(
        "shell.gauge_checked_through",
        _count(_SHELL_ENERGY["gauge_checked_through_shell"]),
        "probe:shell-vs-free-energy:gauge_checked_through_shell",
        None,
        note="the closed-form gauge is checked against every breadth-first shell up to this index",
    ),
    BoundValue(
        "kissing.cuboctahedron_edge_ratio_squared",
        str(_KISSING["cuboctahedron_edge_over_radius_squared"]),
        "probe:kissing-twelve:cuboctahedron_edge_over_radius_squared",
        "1",
    ),
    BoundValue(
        "kissing.icosahedron_edge_ratio_squared",
        _measurement(_KISSING["icosahedron_edge_over_radius_squared_float"]),
        "probe:kissing-twelve:icosahedron_edge_over_radius_squared_float",
        "2 - 2 sqrt(5) / 5",
    ),
    BoundValue(
        "icosahedron.tetravolume_over_sqrt2",
        str(_ICOSA["exact_tetravolume_over_sqrt2"]),
        "probe:icosahedron-tetravolume:exact_tetravolume_over_sqrt2",
        "15/2 + 5/2 sqrt 5",
        note="computed in exact Q(sqrt 5) arithmetic from the icosahedron's exact vertices",
    ),
    BoundValue(
        "symmetry.group_order",
        len(symmetry_module.carrier_automorphisms()),
        "core/symmetry.py carrier_automorphisms, by exhaustive backtracking",
        "120",
    ),
    BoundValue(
        "symmetry.rotations",
        len(symmetry_module.rotation_subgroup()),
        "core/symmetry.py rotation_subgroup, from OPH's oriented faces",
        "60",
    ),
    BoundValue(
        "symmetry.reflections",
        len(symmetry_module.reflection_subgroup()),
        "core/symmetry.py reflection_subgroup",
        "60",
    ),
    BoundValue(
        "symmetry.configurations",
        len(icosahedral_carrier().shell_configurations(total=2)),
        "OPH shell configurations at total load two",
        "C(13, 11)",
    ),
    BoundValue(
        "symmetry.orbits",
        _EQUIVARIANCE["orbits"],
        "core/symmetry.py law_equivariance: orbits of configurations under the group",
        None,
    ),
    BoundValue(
        "symmetry.outcome_multisets",
        _EQUIVARIANCE["distinct_outcome_multisets"],
        "core/symmetry.py law_equivariance: distinct descent-outcome multisets",
        None,
    ),
    BoundValue(
        "icosahedron.tetravolume",
        _ICOSAHEDRON["tetravolume"],
        "geometry/solids.py icosahedron_tetravolume, measured from the oriented surface",
        "(5/2)(3 sqrt 2 + sqrt 10)",
    ),
    BoundValue(
        "icosahedron.tetravolume_squared",
        _ICOSAHEDRON["tetravolume_squared"],
        "geometry/solids.py, the measured square against the exact one",
        "175 + 75 sqrt 5",
    ),
    BoundValue(
        "icosahedron.faces_reoriented",
        _ICOSAHEDRON["faces_reoriented"],
        "geometry/solids.py orient_faces_outward: faces enumerated without an orientation",
        None,
    ),
    BoundValue(
        "icosahedron.degree",
        icosahedral_carrier().degree(0),
        "OPH carrier: every port meets five triangles",
        "five",
    ),
    BoundValue(
        "cuboctahedron.degree",
        max(sum(row) for row in cuboctahedron_adjacency()),
        "geometry/lattice.py cuboctahedron_adjacency: every vertex is four-valent",
        "four",
    ),
    BoundValue(
        "cuboctahedron.tetravolume",
        _measurement(_IVM_VOLUMES["cuboctahedron"]),
        "geometry/exact.py derived_volume_ratios: cuboctahedron",
        "20",
    ),
    BoundValue(
        "tetravolume.integral_solids",
        tuple(int(volume) for volume in _IVM_VOLUMES.values()),
        "geometry/exact.py derived_volume_ratios: the tetravolumes of the IVM's integral solids",
        "1, 3, 4, 6, 20, 96",
    ),
    BoundValue(
        "voronoi.vertices",
        _CELL["vertex_count"],
        "geometry/lattice.py voronoi_cell, the dual of the twelve neighbours",
        None,
    ),
    BoundValue(
        "voronoi.faces",
        _CELL["face_count"],
        "geometry/lattice.py voronoi_cell",
        None,
    ),
    BoundValue(
        "voronoi.edges",
        _CELL["edge_count"],
        "geometry/lattice.py voronoi_cell",
        None,
    ),
    BoundValue(
        "packing.density",
        _DENSITY["density"],
        "geometry/lattice.py packing_density, measured from the cell and the ball",
        "pi / (3 sqrt 2)",
    ),
    BoundValue(
        "packing.cell_tetravolume",
        _DENSITY["cell_tetravolume"],
        "geometry/lattice.py: the cell's volume in tetrahedra of the prime vector",
        "6",
    ),
    BoundValue(
        "packing.ball_tetravolume",
        _DENSITY["ball_tetravolume"],
        "geometry/lattice.py: the inscribed ball's volume in the same tetrahedra",
        "pi sqrt 2",
    ),
    BoundValue(
        "shell.free_energy_level_counts",
        _SHELL_LEVELS,
        "geometry.generate_shell: distinct values of half the squared norm per shell",
        None,
    ),
    BoundValue(
        "shell.shared_free_energy_levels",
        _SHARED_LEVELS,
        "geometry.generate_shell: free-energy levels carried by more than one shell",
        None,
    ),
    BoundValue(
        "kl.one_step",
        _measurement(_KL["one_step_kl"]),
        "probe:kl-lattice-metric:one_step_kl",
        None,
    ),
    BoundValue(
        "kl.step_squared_distance",
        _measurement(_KL["one_step_squared_distance"]),
        "probe:kl-lattice-metric:one_step_squared_distance",
        None,
    ),
    BoundValue(
        "kl.norm_sphere_1",
        _measurement(_table(_KL["norm_sphere_kl"])[1]),
        "probe:kl-lattice-metric:norm_sphere_kl:1",
        None,
    ),
    BoundValue(
        "kl.norm_sphere_2",
        _measurement(_table(_KL["norm_sphere_kl"])[2]),
        "probe:kl-lattice-metric:norm_sphere_kl:2",
        None,
    ),
    BoundValue(
        "kl.norm_sphere_3",
        _measurement(_table(_KL["norm_sphere_kl"])[3]),
        "probe:kl-lattice-metric:norm_sphere_kl:3",
        None,
    ),
    BoundValue(
        "kl.norm_sphere_4",
        _measurement(_table(_KL["norm_sphere_kl"])[4]),
        "probe:kl-lattice-metric:norm_sphere_kl:4",
        None,
    ),
    BoundValue(
        "resistance.adjacent",
        _RESISTANCE["adjacent"],
        "core/network.py resistance_ladder: exact rational solve of L x = e_i - e_j on a seam",
        "11/30",
    ),
    BoundValue(
        "resistance.distance_two",
        _RESISTANCE["distance_two"],
        "core/network.py resistance_ladder: ports at graph distance two",
        "7/15",
    ),
    BoundValue(
        "resistance.antipodal",
        _RESISTANCE["antipodal"],
        "core/network.py resistance_ladder: ports at graph distance three, across the carrier",
        "1/2",
    ),
    BoundValue(
        "resistance.pair_counts",
        _RESISTANCE["pair_counts"],
        "core/network.py resistance_ladder: how many port pairs each distance class holds",
        None,
    ),
    BoundValue(
        "resistance.kirchhoff_index",
        _RESISTANCE["kirchhoff_index"],
        "core/network.py kirchhoff_index: the 66 resistances summed, against 12 times 7/3",
        "28",
    ),
    BoundValue(
        "carrier.shell_sizes",
        _SHELLS["carrier"],
        "core/network.py distance_distribution: shells of ports around one port",
        None,
    ),
    BoundValue(
        "lattice.shell_sizes",
        _SHELLS["lattice"],
        "geometry.shell_count: the IVM's own shell sizes for the same radii",
        None,
    ),
    BoundValue(
        "carrier.diameter",
        _SHELLS["diameter"],
        "core/network.py graph_distances: the carrier's graph diameter",
        "three",
    ),
    BoundValue(
        "carrier.intersection_array",
        _SHELLS["intersection"],
        "core/network.py intersection_array: the standard array b_0, b_1, b_2; c_1, c_2, c_3",
        None,
    ),
    BoundValue(
        "carrier.triangles",
        _CENSUS["triangles"],
        "core/network.py subgraph_census: three-cycles, exactly the twenty faces",
        "twenty",
    ),
    BoundValue(
        "carrier.pentagons",
        _CENSUS["pentagons"],
        "core/network.py subgraph_census: induced five-cycles, the vertex links and the dual dodecahedron's faces",
        "twelve",
    ),
    BoundValue(
        "carrier.perfect_matchings",
        _CENSUS["perfect_matchings"],
        "core/network.py subgraph_census: perfect matchings of the custody graph",
        "125",
    ),
    BoundValue(
        "carrier.hamiltonian_cycles",
        _CENSUS["hamiltonian_cycles"],
        "core/network.py subgraph_census: labelled Hamiltonian cycles",
        None,
    ),
    BoundValue(
        "carrier.defect_per_port",
        _DEFECTS["per_port"],
        "geometry/solids.py angle_defects: the defect at a port, in units of pi",
        "1/3 pi",
    ),
    BoundValue(
        "carrier.total_defect",
        _DEFECTS["total"],
        "geometry/solids.py angle_defects: the total defect against 2 pi times chi",
        "4 pi",
    ),
    BoundValue(
        "cuboctahedron.spanning_trees",
        _CUBOCTAHEDRON["spanning_trees"],
        "core/invariants.py spanning_tree_number_of_adjacency: the cuboctahedron's own count",
        "576 squared",
    ),
    BoundValue(
        "families.tree_ratio",
        str(
            Fraction(
                invariant_module.spanning_tree_number(), _count(_CUBOCTAHEDRON["spanning_trees"])
            )
        ),
        "core/invariants.py: the icosahedron's spanning-tree number over the cuboctahedron's, exactly",
        "125/8",
    ),
    BoundValue(
        "cuboctahedron.spanning_trees_root",
        math.isqrt(_count(_CUBOCTAHEDRON["spanning_trees"])),
        "core/invariants.py: the square root of the cuboctahedron's spanning-tree count",
        None,
    ),
    BoundValue(
        "cuboctahedron.triangles",
        _CUBOCTAHEDRON["triangles"],
        "geometry/lattice.py cuboctahedron_faces: the eight triangles",
        "eight",
    ),
    BoundValue(
        "cuboctahedron.squares",
        _CUBOCTAHEDRON["squares"],
        "geometry/lattice.py cuboctahedron_faces: the six squares",
        "six",
    ),
    BoundValue(
        "cuboctahedron.matchings",
        _CUBOCTAHEDRON["matchings"],
        "core/network.py subgraph_census on the cuboctahedron",
        None,
    ),
    BoundValue(
        "dual.volume_ratio",
        str(_IVM_VOLUMES["cuboctahedron"] / _IVM_VOLUMES["rhombic_dodecahedron"]),
        "geometry/exact.py derived_volume_ratios: cuboctahedron divided by rhombic dodecahedron",
        "10/3",
    ),
    BoundValue(
        "tetravolume.galois_norm",
        str(tetravolume_galois_norm()),
        "geometry/solids.py tetravolume_galois_norm: T times its conjugate, exactly",
        "50",
    ),
    BoundValue(
        "icosahedron.tetravolume_conjugate",
        _conjugate_tetravolume(),
        "geometry/solids.py: the conjugate solid's tetravolume, from the conjugated square",
        None,
    ),
    BoundValue(
        "gmrf.reciprocal_spectrum_sum",
        str(invariant_module.reciprocal_spectrum_sum(icosahedral_carrier())),
        "core/invariants.py reciprocal_spectrum_sum: the exact sum of reciprocal eigenvalues",
        "7/3",
    ),
    BoundValue(
        "cuboctahedron.vertices",
        len(cuboctahedron_adjacency()),
        "geometry/lattice.py cuboctahedron_adjacency: the twelve neighbouring sites",
        "twelve",
    ),
    BoundValue(
        "cuboctahedron.edges",
        _CUBOCTAHEDRON["edges"],
        "geometry/lattice.py cuboctahedron_edges: the cube's line graph's edges",
        "twenty-four",
    ),
    BoundValue(
        "cuboctahedron.faces",
        _count(_CUBOCTAHEDRON["triangles"]) + _count(_CUBOCTAHEDRON["squares"]),
        "geometry/lattice.py cuboctahedron_faces: eight triangles and six squares",
        "fourteen",
    ),
    # --- probe-derived values: the prose quotes what the probes report ---
    BoundValue(
        "spectral.lambda_max",
        _measurement(_series(_SPECTRUM["spectrum"])[-1]),
        "probe:spectral-gap:spectrum:max",
        "5 + sqrt(5)",
    ),
    BoundValue(
        "certificate.second_eigenvalue",
        _measurement(_CERT["second_eigenvalue"]),
        "probe:certificate-species:second_eigenvalue",
        "1 - (5 - sqrt(5)) / 60",
    ),
    BoundValue(
        "certificate.infinity_norm",
        _measurement(_CERT["induced_infinity_norm"]),
        "probe:certificate-species:induced_infinity_norm",
        "1",
    ),
    BoundValue(
        "ve.iterations",
        _count(_VE["iterations"]),
        "probe:variational-equivalence:iterations",
        None,
        note="the perceive fixed-point iteration's steps to the harmonic extension",
    ),
    BoundValue(
        "ve.residual",
        _measurement(_VE["residual"]),
        "probe:variational-equivalence:residual",
        None,
    ),
    BoundValue(
        "ve.excess_residual",
        _measurement(_VE["excess_free_energy_at_posterior_residual"]),
        "probe:variational-equivalence:excess_free_energy_at_posterior_residual",
        "0",
    ),
    BoundValue(
        "fe.numerical",
        _measurement(_FE["numerical_surprise"]),
        "probe:free-energy-dictionary:numerical_surprise",
        None,
    ),
    BoundValue(
        "fe.bayesian",
        _measurement(_FE["bayesian_surprise"]),
        "probe:free-energy-dictionary:bayesian_surprise",
        None,
    ),
    BoundValue(
        "fe.surprisal",
        _measurement(_FE["surprisal"]),
        "probe:free-energy-dictionary:surprisal",
        None,
    ),
    BoundValue(
        "fe.variational",
        _measurement(_FE["variational_free_energy"]),
        "probe:free-energy-dictionary:variational_free_energy",
        None,
    ),
    BoundValue(
        "fe.sandwich_lower",
        _measurement(_FE["sandwich_lower"]),
        "probe:free-energy-dictionary:sandwich_lower",
        None,
    ),
    BoundValue(
        "fe.sandwich_upper",
        _measurement(_FE["sandwich_upper"]),
        "probe:free-energy-dictionary:sandwich_upper",
        None,
    ),
    BoundValue(
        "fe.interface",
        _measurement(_COLLISION["interface_energy_minimised_over_interior"]),
        "probe:free-energy-name-collision:interface_energy_minimised_over_interior",
        None,
    ),
    BoundValue(
        "fe.variational_at_posterior",
        _measurement(_COLLISION["variational_free_energy_at_posterior"]),
        "probe:free-energy-name-collision:variational_free_energy_at_posterior",
        None,
    ),
    BoundValue(
        "fe.record_potential",
        _measurement(_COLLISION["unnormalised_record_potential"]),
        "probe:free-energy-name-collision:unnormalised_record_potential",
        None,
    ),
    BoundValue(
        "fe.record_prior_precision",
        _measurement(_COLLISION["record_prior_precision"]),
        "probe:free-energy-name-collision:record_prior_precision",
        "1/2",
    ),
    BoundValue(
        "fe.normalised_record_offset",
        _measurement(_COLLISION["normalised_record_offset"]),
        "probe:free-energy-name-collision:normalised_record_offset",
        None,
    ),
    BoundValue(
        "fe.difference",
        _measurement(_COLLISION["difference"]),
        "probe:free-energy-name-collision:difference",
        None,
    ),
    BoundValue(
        "fe.model_constant",
        _measurement(_COLLISION["expected_model_constant"]),
        "probe:free-energy-name-collision:expected_model_constant",
        None,
    ),
    BoundValue(
        "fe.chain_contrast_records",
        _COLLISION["chain_control_contrast_records"],
        "probe:free-energy-name-collision:chain_control_contrast_records",
    ),
    BoundValue(
        "fe.chain_record_change_divergences",
        _COLLISION["chain_control_exact_record_change_divergences"],
        "probe:free-energy-name-collision:chain_control_exact_record_change_divergences",
    ),
    BoundValue(
        "pr01.coin_zero_current",
        _measurement(_PR01["coin_zero_current"]),
        "probe:pr01-obstruction:coin_zero_current",
        None,
    ),
    BoundValue(
        "pr01.coin_one_current",
        _measurement(_PR01["coin_one_current"]),
        "probe:pr01-obstruction:coin_one_current",
        None,
    ),
    BoundValue(
        "pr01.coin_zero_decrease",
        _measurement(_PR01["coin_zero_decrease"]),
        "probe:pr01-obstruction:coin_zero_decrease",
        "0",
    ),
    BoundValue(
        "pr01.coin_one_decrease",
        _measurement(_PR01["coin_one_decrease"]),
        "probe:pr01-obstruction:coin_one_decrease",
        "0",
    ),
    BoundValue(
        "pr01.walk_energy",
        _measurement(_PR01["excursion_energy"]),
        "probe:pr01-obstruction:excursion_energy",
        "1/2",
    ),
    BoundValue(
        "blanket.q",
        _measurement(_BLANKET["q"]),
        "probe:stationary-blanket:q",
        None,
    ),
    BoundValue(
        "blanket.drift",
        (
            _measurement(_BLANKET["mu_drift_external"]),
            _measurement(_BLANKET["mu_drift_blanket"]),
            _measurement(_BLANKET["mu_drift_internal"]),
        ),
        "probe:stationary-blanket:mu_drift:row",
        None,
    ),
    BoundValue(
        "gmrf.marginal_variance_exact",
        "7/36",
        "core/invariants.py marginal_variance: the exact variance of a port's deviation from the carrier mean, the diagonal of L^+",
        "7/36",
    ),
    BoundValue(
        "blanket.cross_drift",
        _measurement(_BLANKET["cross_drift_difference"]),
        "probe:stationary-blanket:cross_drift_difference",
        None,
    ),
    BoundValue(
        "solenoidal.q_grid",
        tuple(_measurement(q) for q in _series(_SOLENODIAL["q_grid"])),
        "probe:solenoidal-freedom:q_grid",
        None,
    ),
    BoundValue(
        "solenoidal.entropy_production",
        tuple(_measurement(value) for value in _series(_SOLENODIAL["entropy_production"])),
        "probe:solenoidal-freedom:entropy_production",
        None,
    ),
    BoundValue(
        "d_stability.real_stable",
        min(_measurement(x) for x in _series(_DSTAB["eigenvalue_real_parts"])),
        "probe:d-stability:eigenvalue_real_parts:min",
        None,
    ),
    BoundValue(
        "d_stability.real_unstable",
        max(_measurement(x) for x in _series(_DSTAB["eigenvalue_real_parts"])),
        "probe:d-stability:eigenvalue_real_parts:max",
        None,
    ),
    BoundValue(
        "d_stability.imag_unstable",
        float(
            abs(max((_measurement(x) for x in _series(_DSTAB["eigenvalue_imag_parts"])), key=abs))
        ),
        "probe:d-stability:eigenvalue_imag_parts:absmax",
        None,
    ),
    BoundValue(
        "d_stability.lyapunov_residual",
        _measurement(_DSTAB["lyapunov_residual"]),
        "probe:d-stability:lyapunov_residual",
        None,
    ),
    BoundValue(
        "d_stability.right_half_plane_count",
        _count(_DSTAB["right_half_plane_count"]),
        "probe:d-stability:right_half_plane_count",
        None,
    ),
    BoundValue(
        "d_stability.routh_k4_third",
        _measurement(_series(_DSTAB["routh_first_column_at_k4"])[2]),
        "probe:d-stability:routh_first_column_at_k4:2",
        "-2",
    ),
    BoundValue(
        "d_stability.samples",
        tuple(float(value) for value in control_module.D_STABILITY_SAMPLES),
        "core/controls.py D_STABILITY_SAMPLES: the eigenvalue-locus sample grid",
        None,
    ),
    BoundValue(
        "mediator.epsilon_below",
        _measurement(_MEDIATOR["below_threshold_epsilon"]),
        "probe:mediator-obstruction:below_threshold_epsilon",
        None,
    ),
    BoundValue(
        "mediator.margin_below",
        _measurement(_MEDIATOR["margin_below_threshold"]),
        "probe:mediator-obstruction:margin_below_threshold",
        None,
    ),
    BoundValue(
        "mediator.margin_at",
        _measurement(_MEDIATOR["margin_at_threshold"]),
        "probe:mediator-obstruction:margin_at_threshold",
        "0",
    ),
    BoundValue(
        "reduction.same_observation",
        _measurement(_REDUCTION["same_observation"]),
        "probe:reduction-criterion:same_observation",
        "1",
    ),
    BoundValue(
        "reduction.first_after",
        _measurement(_REDUCTION["first_after"]),
        "probe:reduction-criterion:first_after",
        None,
    ),
    BoundValue(
        "reduction.second_after",
        _measurement(_REDUCTION["second_after"]),
        "probe:reduction-criterion:second_after",
        None,
    ),
    BoundValue(
        "reduction.response_distance",
        _measurement(_REDUCTION["response_distance"]),
        "probe:reduction-criterion:response_distance",
        "2",
    ),
    BoundValue(
        "reduction.worst_case",
        _measurement(_REDUCTION["worst_case_error_lower_bound"]),
        "probe:reduction-criterion:worst_case_error_lower_bound",
        "1",
    ),
    BoundValue(
        "four_cycle.violations",
        _count(_FOURCYCLE["trap_violations"]),
        "probe:four-cycle-local-minimum:trap_violations",
        "2",
    ),
    BoundValue(
        "ep.closed_form",
        str(_EP["closed_form_contrast"]),
        "probe:equilibrium-propagation:closed_form_contrast",
        None,
        note="kept at full printed precision: the closed-form and relaxed contrasts differ in the eighth digit",
    ),
    BoundValue(
        "ep.relaxed",
        str(_EP["relaxed_contrast"]),
        "probe:equilibrium-propagation:relaxed_contrast",
        None,
        note="kept at full printed precision for the same reason",
    ),
    BoundValue(
        "ep.exact_gradient",
        _measurement(_EP["exact_gradient"]),
        "probe:equilibrium-propagation:exact_gradient",
        "-1.25",
    ),
    BoundValue(
        "ep.closed_form_error",
        _measurement(_EP["closed_form_error"]),
        "probe:equilibrium-propagation:closed_form_error",
        None,
    ),
    BoundValue(
        "ep.gradient_distance",
        _measurement(_EP["distance_to_gradient"]),
        "probe:equilibrium-propagation:distance_to_gradient",
        None,
    ),
    BoundValue(
        "replicator.rate",
        _measurement(_REPLICATOR["potential_rate_direct"]),
        "probe:replicator-potential:potential_rate_direct",
        None,
    ),
    BoundValue(
        "replicator.field_norm",
        _measurement(_REPLICATOR["field_norm"]),
        "probe:replicator-potential:field_norm",
        None,
    ),
    BoundValue(
        "gmrf.ordered_pairs",
        _count(_GMRF["pairwise_precision_entries"]),
        "probe:gmrf-independence:pairwise_precision_entries",
        None,
    ),
    BoundValue(
        "symmetry.eigenspace_dimensions",
        tuple(sorted(_count(value) for value in _series(_EIGEN["dimensions"]))[1:]),
        "probe:eigenspace-irreducibility:dimensions:sortedtail",
        None,
        note="the non-trivial eigenspace dimensions beside the trivial one",
    ),
    BoundValue(
        "pr01.stay_probability",
        str(_PR01["stay_probability"]),
        "probe:pr01-obstruction:stay_probability",
        None,
        note="one attempt (uniform seam, fair coin) from (1, 1, 0, ..., 0); 'Agreement and Surprise' Section 6.2 and OPH test_native_flight.py:52-77, the Mamenas-Visser native flight",
    ),
    BoundValue(
        "pr01.hop_probability",
        str(_PR01["hop_probability"]),
        "probe:pr01-obstruction:hop_probability",
        None,
        note="each neighbouring configuration, same attempt law",
    ),
    BoundValue(
        "pr01.ungated_normal_forms",
        _count(_PR01["ungated_normal_forms"]),
        "probe:pr01-obstruction:ungated_normal_forms",
        None,
    ),
    BoundValue(
        "pr01.gated_normal_forms",
        _count(_PR01["gated_normal_forms"]),
        "probe:pr01-obstruction:gated_normal_forms",
        None,
    ),
    BoundValue(
        "pr01.gated_normal_forms_per_doubled_state",
        _count(_PR01["gated_normal_forms_per_doubled_state"]),
        "probe:pr01-obstruction:gated_normal_forms_per_doubled_state",
        None,
    ),
    BoundValue(
        "pr01.hop_targets",
        _count(_PR01["hop_targets"]),
        "probe:pr01-obstruction:hop_targets",
        None,
    ),
    BoundValue(
        "feedback.port_zero_occupation",
        str(_REDUCTION["record_feedback_occupation"]),
        "probe:reduction-criterion:record_feedback_occupation",
        None,
        note="OPH's two-event record-controlled observer, book/20-chapter-19.md:157-163; 'Agreement and Surprise' Section 6.2",
    ),
    BoundValue(
        "feedback.control_occupation",
        str(_REDUCTION["selector_disconnected_occupation"]),
        "probe:reduction-criterion:selector_disconnected_occupation",
        None,
        note="selector disconnected; the independent selector with the same seam frequency gives the same value",
    ),
    BoundValue(
        "feedback.paths",
        _count(_REDUCTION["record_feedback_paths"]),
        "probe:reduction-criterion:record_feedback_paths",
        None,
    ),
    BoundValue(
        "conditioning.cases",
        _count(_CONDITIONING["cases"]),
        "probe:repair-is-conditioning:cases",
        None,
        note="66 binary configurations, both orientations of thirty seams",
    ),
    BoundValue(
        "conditioning.one_unit_cases",
        _count(_CONDITIONING["one_unit_cases"]),
        "probe:repair-is-conditioning:one_unit_cases",
        None,
    ),
    BoundValue(
        "conditioning.surprisal_one_unit",
        str(_CONDITIONING["surprisal_one_unit"]),
        "probe:repair-is-conditioning:surprisal_one_unit",
        None,
        note="natural logarithm; the datum has two of the 66 reference configurations in its fibre",
    ),
    BoundValue(
        "conditioning.surprisal_settled",
        str(_CONDITIONING["surprisal_settled"]),
        "probe:repair-is-conditioning:surprisal_settled",
        None,
    ),
    BoundValue(
        "conditioning.deterministic_excess",
        str(_CONDITIONING["deterministic_excess"]),
        "probe:repair-is-conditioning:deterministic_excess",
        None,
    ),
    BoundValue(
        "conditioning.off_shell_cases",
        _count(_CONDITIONING["off_shell_cases"]),
        "probe:repair-is-conditioning:off_shell_cases",
        None,
    ),
    BoundValue(
        "conditioning.off_shell_failures",
        _count(_CONDITIONING["off_shell_failures"]),
        "probe:repair-is-conditioning:off_shell_failures",
        None,
    ),
    BoundValue(
        "repair.variance_fibres",
        _REPAIR_VARIANCE["two_state_fibres"],
        "probe:binary-conditional-variance:two_state_fibres",
    ),
    BoundValue(
        "repair.variance_indicator",
        _REPAIR_VARIANCE["adjacent_indicator_energy"],
        "probe:binary-conditional-variance:adjacent_indicator_energy",
    ),
    BoundValue(
        "chord.variance_factor",
        _CHORDS["chord_to_lowest_variance_factor"],
        "probe:carrier-spectral-chords:chord_to_lowest_variance_factor",
    ),
    BoundValue(
        "chord.full_rank",
        _count(_series(_CHORDS["ranks"])[0]),
        "probe:carrier-spectral-chords:ranks",
    ),
    BoundValue(
        "chord.embedding_rank",
        _count(_series(_CHORDS["ranks"])[1]),
        "probe:carrier-spectral-chords:ranks",
    ),
    BoundValue(
        "ivm.coset_nearest_counts",
        _IVM_COSETS["nearest_counts"],
        "probe:quadray-ivm:quadray_cosets",
    ),
    BoundValue(
        "ivm.coset_squared_distances",
        _IVM_COSETS["minimum_squared_distances"],
        "probe:quadray-ivm:quadray_cosets",
    ),
    *_extension_values(),
    *_three_way_values(),
    *_transfer_values(),
    *_jitterbug_values(),
    *_readout_transfer_values(),
    *_fair_coin_values(),
    *_federation_values(),
    *_chart_values(),
    *_source_pin_values(),
    *_reciprocal_values(),
    *(BoundValue(key, value, source) for key, (value, source) in ARCHIVED_OBSERVATIONS.items()),
)

MANUSCRIPT_TOKENS: dict[str, str] = as_tokens()
