"""The source-bound values the manuscript may quote, checked against the code."""

from __future__ import annotations

import math
import re
from fractions import Fraction

import pytest

from oph_fep_synergetics.analysis.registry import CORRESPONDENCES, PAIRS, by_kind, by_pair
from oph_fep_synergetics.core import (
    affine_path_contrast_float,
    all_shell_configurations,
    binary_shell_configurations,
    cohomology_dimensions,
    d_stability_free_energy_form,
    gated_descent_census,
    icosahedral_carrier,
    path_multiplicity_census,
    path_multiplicity_values,
    routh_first_column,
    shell_gap,
)
from oph_fep_synergetics.core import invariants as invariant_module
from oph_fep_synergetics.core import symmetry as symmetry_module
from oph_fep_synergetics.core.sheaf import carrier_sheaf
from oph_fep_synergetics.geometry import (
    cuboctahedron_adjacency,
    cumulative_count,
    derived_volume_ratios,
    generate_shell,
    icosahedron_tetravolume,
    neighbor_moves,
    packing_density,
    shell_count,
    squared_norm,
    voronoi_cell,
)
from oph_fep_synergetics.manuscript_variables import MANUSCRIPT_VALUES, as_dict
from oph_fep_synergetics.manuscript_variables import values as manuscript_values
from oph_fep_synergetics.manuscript_variables.values import _value

# Numeric readings transcribed from the cited preparations in the coauthor edition.
EXPECTED_ARCHIVE = {
    "archive.field_levels": (1, 3, 4),
    "archive.level_owner_counts": (80, 1280, 5120),
    "archive.contact_level": 1,
    "archive.contact_seed": 2026120113,
    "archive.quiet_pair": (0, 16),
    "archive.strict_pair": (1, 3),
    "archive.gateways": 120,
    "archive.enrolled_gateways": 105,
    "archive.quiet_single_vacancy": 22,
    "archive.strict_double_vacancy": 3,
    "archive.journal_owners": 320,
    "archive.journal_schedules": 8,
    "archive.journal_home": 0,
    "archive.journal_ascending": 4,
    "archive.journal_descending": 317,
    "archive.pulse_level": 4,
    "archive.pulse_source": (0, 1024),
    "archive.pulse_receivers": (1, 3),
    "archive.forward_change": "-1/9",
    "archive.reverse_change": "1/9",
    "archive.pulse_comparisons": 48,
    "archive.receiver_level": 202,
    "archive.receiver_home": 0,
    "archive.journal_versions": 13,
    "archive.origin_reports": 194,
    "archive.changed_origins": 19,
    "archive.receiver_radius": 3000,
    "archive.resolved_sources": 4,
    "archive.strict_sources": 6,
}

EXPECTED_KEYS = {
    "reciprocal.small_seal",
    "reciprocal.large_seal",
    "reciprocal.link_risk",
    "reciprocal.phase_risk",
    "reciprocal.phase_posterior",
    "reciprocal.phase_threshold",
    "reciprocal.displaced_kl",
    "reciprocal.field_step",
    "reciprocal.face_eigenvalue",
    "reciprocal.control_step",
    "reciprocal.mode_trace",
    "reciprocal.fcc_sites",
    "reciprocal.fcc_seams",
    "reciprocal.heat_alpha",
    "reciprocal.symmetric_mass",
    "reciprocal.bridge_local",
    "reciprocal.face_first",
    "candidate.doubled_rows",
    "candidate.kernel_entries",
    "candidate.move_probability",
    "candidate.one_load_multiplicities",
    "candidate.stay_adjacent",
    "candidate.stay_separated",
    "federation.automorphisms",
    "federation.blanket_cells",
    "federation.blanket_size",
    "federation.cells",
    "federation.faces",
    "federation.hexagons",
    "federation.kron_conductances",
    "federation.link_orbits",
    "federation.links",
    "federation.pentagons",
    "federation.port_faces",
    "federation.ports",
    "federation.seams",
    "federation.tree_digits",
    "federation.tree_numbers",
    "federation.tree_ratio",
    "readout.adjacent_covariances",
    "readout.augmentation_dimensions",
    "readout.cycle4_history",
    "readout.endpoint_defect",
    "readout.path4_lag_trace",
    "readout.path4_precision",
    "readout.path6_precision",
    "readout.switch_history",
    "readout.switch_lag_defect",
    "readout.triple_defects",
    "blanket.cross_drift",
    "blanket.drift",
    "blanket.q",
    "carrier.chart_0",
    "carrier.chart_1",
    "carrier.chart_10",
    "carrier.chart_11",
    "carrier.chart_2",
    "carrier.chart_3",
    "carrier.chart_4",
    "carrier.chart_5",
    "carrier.chart_6",
    "carrier.chart_7",
    "carrier.chart_8",
    "carrier.chart_9",
    "carrier.defect_per_port",
    "carrier.degree",
    "carrier.diameter",
    "carrier.faces",
    "carrier.hamiltonian_cycles",
    "carrier.intersection_array",
    "carrier.lambda1",
    "carrier.pentagons",
    "carrier.perfect_matchings",
    "carrier.ports",
    "carrier.seams",
    "carrier.shell_gap",
    "carrier.shell_sizes",
    "carrier.total_defect",
    "carrier.tree_number",
    "carrier.triangles",
    "certificate.infinity_norm",
    "certificate.second_eigenvalue",
    "chord.embedding_rank",
    "chord.full_rank",
    "chord.variance_factor",
    "conditioning.cases",
    "conditioning.deterministic_excess",
    "conditioning.off_shell_cases",
    "conditioning.off_shell_failures",
    "conditioning.one_unit_cases",
    "conditioning.surprisal_one_unit",
    "conditioning.surprisal_settled",
    "cuboctahedron.degree",
    "cuboctahedron.edges",
    "cuboctahedron.faces",
    "cuboctahedron.matchings",
    "cuboctahedron.spanning_trees",
    "cuboctahedron.spanning_trees_root",
    "cuboctahedron.squares",
    "cuboctahedron.tetravolume",
    "cuboctahedron.triangles",
    "cuboctahedron.vertices",
    "d_stability.imag_unstable",
    "d_stability.lyapunov_determinant",
    "d_stability.lyapunov_residual",
    "d_stability.real_stable",
    "d_stability.real_unstable",
    "d_stability.right_half_plane_count",
    "d_stability.routh_k4",
    "d_stability.routh_k4_third",
    "d_stability.routh_onset",
    "d_stability.samples",
    "directed_gradient.adjoint",
    "directed_gradient.direct",
    "dual.volume_ratio",
    "ep.closed_form",
    "ep.closed_form_error",
    "ep.exact_gradient",
    "ep.gradient_distance",
    "ep.relaxed",
    "families.tree_ratio",
    "fe.bayesian",
    "fe.chain_contrast_records",
    "fe.chain_record_change_divergences",
    "fe.difference",
    "fe.interface",
    "fe.model_constant",
    "fe.normalised_record_offset",
    "fe.numerical",
    "fe.record_potential",
    "fe.record_prior_precision",
    "fe.sandwich_lower",
    "fe.sandwich_upper",
    "fe.surprisal",
    "fe.variational",
    "fe.variational_at_posterior",
    "feedback.control_occupation",
    "feedback.paths",
    "feedback.port_zero_occupation",
    "fep_formal.topics",
    "sources.oph.cited_identifiers",
    "sources.fep_formal.cited_identifiers",
    "sources.quadmath.cited_identifiers",
    "sources.large_defect_collider.cited_identifiers",
    "four_cycle.violations",
    "gmrf.blanket_size",
    "gmrf.marginal_variance",
    "gmrf.marginal_variance_exact",
    "gmrf.ordered_pairs",
    "gmrf.pairwise_precision",
    "gmrf.reciprocal_spectrum_sum",
    "icosahedron.degree",
    "icosahedron.faces_reoriented",
    "icosahedron.tetravolume",
    "icosahedron.tetravolume_conjugate",
    "icosahedron.tetravolume_over_sqrt2",
    "icosahedron.tetravolume_squared",
    "ivm.coset_nearest_counts",
    "ivm.coset_squared_distances",
    "ivm.cumulative_counts",
    "ivm.neighbor_moves",
    "ivm.neighbor_squared_distance",
    "ivm.shell_counts",
    "ivm.volume_ratios",
    "kissing.cuboctahedron_edge_ratio_squared",
    "kissing.icosahedron_edge_ratio_squared",
    "kl.norm_sphere_1",
    "kl.norm_sphere_2",
    "kl.norm_sphere_3",
    "kl.norm_sphere_4",
    "kl.one_step",
    "kl.step_squared_distance",
    "lattice.shell_sizes",
    "mediator.epsilon_below",
    "mediator.margin_at",
    "mediator.margin_below",
    "mediator.threshold",
    "mediator.printed_threshold",
    "packing.ball_tetravolume",
    "packing.cell_tetravolume",
    "packing.density",
    "paper.five_surprises",
    "pr01.coin_one_current",
    "pr01.coin_one_decrease",
    "pr01.coin_zero_current",
    "pr01.coin_zero_decrease",
    "pr01.hop_probability",
    "pr01.hop_targets",
    "pr01.gated_normal_forms",
    "pr01.gated_normal_forms_per_doubled_state",
    "pr01.ungated_normal_forms",
    "pr01.stay_probability",
    "pr01.walk_energy",
    "reduction.first_after",
    "reduction.response_distance",
    "reduction.same_observation",
    "reduction.second_after",
    "reduction.worst_case",
    "registry.complementarities",
    "registry.disagreements",
    "registry.entries",
    "registry.fep_synergetics",
    "registry.isomorphisms",
    "registry.oph_fep",
    "registry.synergetics_oph",
    "registry.three_way",
    "replicator.field_norm",
    "replicator.rate",
    "repair.variance_fibres",
    "repair.variance_indicator",
    "resistance.adjacent",
    "resistance.antipodal",
    "resistance.distance_two",
    "resistance.kirchhoff_index",
    "resistance.pair_counts",
    "schedule.affine_contrast",
    "sheaf.coboundary_rank",
    "sheaf.euler_characteristic",
    "sheaf.face_coboundary_rank",
    "sheaf.h0",
    "sheaf.h1",
    "sheaf.surface_betti",
    "sheaf.surface_euler_characteristic",
    "shell.binary",
    "shell.free_energy_level_counts",
    "shell.gauge_checked_through",
    "shell.multiplicities",
    "shell.noop",
    "shell.shared_free_energy_levels",
    "shell.strict_descent",
    "shell.total_two",
    "shell.transitions",
    "shell.zero_descent",
    "solenoidal.entropy_production",
    "solenoidal.q_grid",
    "spectral.lambda_max",
    "symmetry.configurations",
    "symmetry.eigenspace_dimensions",
    "symmetry.group_order",
    "symmetry.orbits",
    "symmetry.outcome_multisets",
    "symmetry.reflections",
    "symmetry.rotations",
    "tetravolume.galois_norm",
    "tetravolume.integral_solids",
    "two_node.relaxation_max_radius",
    "two_node.relaxation_min_radius",
    "two_node.relaxation_min_radius_measured",
    "two_node.relaxation_period",
    "two_node.relaxation_period_measured",
    "two_node.sync_min_radius",
    "ve.excess_residual",
    "ve.iterations",
    "ve.residual",
    "voronoi.edges",
    "voronoi.faces",
    "voronoi.vertices",
    "entry.hazard",
    "entry.mean",
    "entry.variance",
    "entry.tv",
    "entry.port_marginal",
    "entry.support_ratio",
    "distance.class_sizes",
    "distance.stationary_masses",
    "forest.pairs_checked",
    "forest.triples_checked",
    "forest.best_triple",
    "forest.worst_triple",
    "forest.greedy_triple",
    "forest.entropy_ratio",
    "dual.carrier_resistances",
    "dual.ivm_resistances",
    "dual.matrix_entries",
    "fcc.chord_factor",
    "fcc.kirchhoff_index",
    "fcc.distance_two_chords",
    "fcc.distance_two_resistances",
    "three.carrier_centroid_probs",
    "three.carrier_cross_seams",
    "three.carrier_planes",
    "three.carrier_quadratic_frame",
    "three.carrier_quadratic_precision",
    "three.carrier_screen_ratio",
    "three.dual_changed_weight",
    "three.dual_copied_sums",
    "three.fcc_attempts",
    "three.fcc_centroid_probs",
    "three.fcc_common_neighbours",
    "three.fcc_diagonal_variance",
    "three.fcc_history_inward",
    "three.fcc_inward",
    "three.fcc_middle_variances",
    "three.fcc_off_diagonal_variance",
    "three.fcc_planes",
    "three.fcc_quadratic_eigenvalues",
    "three.fcc_quadratic_frame",
    "three.fcc_quadratic_precisions",
    "three.fcc_quadratic_variance_ratio",
    "three.fcc_quotient",
    "three.fcc_stationary",
    "three.fcc_stationary_inward",
    "transfer.24cell_lag_defect",
    "transfer.24cell_quadratic_variance",
    "transfer.24cell_unit_lag",
    "transfer.24cell_weight",
    "transfer.24cell_weighted_lag_two",
    "transfer.cube_resistances",
    "transfer.fcc_second_plane_records",
    "transfer.fcc_second_sum_ratios",
    "transfer.periodic_fcc_collision",
    "transfer.periodic_fcc_degree",
    "transfer.periodic_fcc_displacements",
    "transfer.periodic_fcc_history",
    "transfer.periodic_fcc_jumps",
    "transfer.periodic_fcc_target",
    "transfer.periodic_fcc_vertices",
    "transfer.root_dimensions",
    "transfer.torus_cells",
    "transfer.torus_copied_residual",
    "transfer.torus_reciprocal_residual",
    "transfer.torus_unit_residual",
    "jitterbug.centred_count_covariance",
    "jitterbug.centred_nullity",
    "jitterbug.chord_factors",
    "jitterbug.contracted_edge_counts",
    "jitterbug.even_diagonal_eigenvalue",
    "jitterbug.half_pose_retention",
    "jitterbug.half_pose_weight",
    "jitterbug.icosahedral_edges",
    "jitterbug.inverse_square_third_defect",
    "jitterbug.mass_clock_decay_rate",
    "jitterbug.matching_edges",
    "jitterbug.matching_variances",
    "jitterbug.metric_first_vs_collapse_first_edges",
    "jitterbug.microstate_count",
    "jitterbug.moving_covariance_scale",
    "jitterbug.moving_defect",
    "jitterbug.moving_poses",
    "jitterbug.octahedral_edges",
    "jitterbug.octahedral_full_contrasts",
    "jitterbug.octahedral_joints",
    "jitterbug.octahedral_unit_bar_chord_factor",
    "jitterbug.odd_readout_dimension",
    "jitterbug.pair_load_count",
    "jitterbug.pair_mean_contrast_variances",
    "jitterbug.pair_mean_opposite_precision",
    "jitterbug.pair_odd_lag_defect",
    "jitterbug.precision_ratio",
    "jitterbug.reversal_defect",
    "jitterbug.rigid_bars",
    "jitterbug.rigid_triangles",
    "jitterbug.sphere_contact_threshold_squared",
    "jitterbug.stationary_return_probabilities_half_pose",
    "jitterbug.unit_hull_half_defect",
    "jitterbug.expanding_defect",
    "jitterbug.incidences_contracted",
    "jitterbug.incidences_cuboctahedron",
    "jitterbug.incidences_icosahedron",
    "jitterbug.incidences_intermediate",
    "jitterbug.inverse_square_third_weight",
    "jitterbug.lag_defect_rank",
    "jitterbug.octahedral_limit_spectrum",
    "jitterbug.pair_projection_weights",
    "jitterbug.positive_rates",
    "jitterbug.registry_entries",
    "jitterbug.registry_identifications",
    "jitterbug.registry_obstructions",
    "jitterbug.sphere_overlap_counts",
    "jitterbug.stationary_return_bias_factor",
    "jitterbug.threshold_contact_count",
    "jitterbug.witness_probabilities_half_pose",
}


def test_probe_derived_values_match_the_executed_probes():
    """A value whose source names a probe must be exactly what the probe reports."""
    from oph_fep_synergetics.analysis.registry import by_key

    derived = [entry for entry in MANUSCRIPT_VALUES if entry.source.startswith("probe:")]
    assert len(derived) >= 40
    components = {
        "chord.full_rank": 0,
        "chord.embedding_rank": 1,
        "ivm.coset_nearest_counts": "nearest_counts",
        "ivm.coset_squared_distances": "minimum_squared_distances",
    }
    for entry in derived:
        _, probe_key, name = entry.source.split(":", 2)
        result = by_key()[probe_key].run()
        assert result.passed, entry.key
        values = result.values
        if name.endswith(":min"):
            expected = min(values[name[:-4]])
        elif name.endswith(":row"):
            stem = name[:-4]
            expected = tuple(
                values[stem + suffix] for suffix in ("_external", "_blanket", "_internal")
            )
        elif name.endswith(":max"):
            expected = max(values[name[:-4]])
        elif name.endswith(":absmax"):
            expected = abs(max(values[name[:-7]], key=abs))
        elif re.search(r":\d+$", name):
            stem, _, index = name.rpartition(":")
            expected = values[stem][int(index)]
        elif name.endswith(":sortedtail"):
            expected = tuple(sorted(values[name[:-11]]))[1:]
        elif entry.key in components:
            expected = values[name][components[entry.key]]
        else:
            expected = values[name]
        if isinstance(entry.value, str) and isinstance(expected, str):
            # An exact algebraic value is carried as its exact spelling.
            assert entry.value == expected, entry.key
        elif isinstance(entry.value, str):
            assert float(entry.value) == expected, entry.key
        elif isinstance(entry.value, tuple):
            assert entry.value == tuple(expected), entry.key
        else:
            assert entry.value == expected, entry.key


def test_the_bound_value_set_is_exactly_the_documented_one():
    keys = {entry.key for entry in MANUSCRIPT_VALUES}
    assert keys == EXPECTED_KEYS | EXPECTED_ARCHIVE.keys()
    assert len(MANUSCRIPT_VALUES) == len(keys)
    for key, expected in EXPECTED_ARCHIVE.items():
        entry = _value(key)
        assert entry.value == expected, key
        assert re.search(r"/blob/[a-f0-9]{40}/|SHA-256 [a-f0-9]{64}", entry.source), key


def test_every_value_names_its_source():
    for entry in MANUSCRIPT_VALUES:
        assert entry.source
        assert entry.value is not None
        assert entry.exact is None or isinstance(entry.exact, str)
        assert entry.note is None or isinstance(entry.note, str)


def test_as_dict_projects_the_same_values():
    assert as_dict() == {entry.key: entry.value for entry in MANUSCRIPT_VALUES}


def test_as_tokens_reports_both_keys_that_normalize_to_the_same_name(monkeypatch):
    monkeypatch.setattr(
        manuscript_values,
        "MANUSCRIPT_VALUES",
        (
            manuscript_values.BoundValue("ivm.shell_count", 1, "first source"),
            manuscript_values.BoundValue("ivm_shell_COUNT", 2, "second source"),
        ),
    )
    with pytest.raises(
        ValueError, match=r"'IVM_SHELL_COUNT'.*'ivm\.shell_count'.*'ivm_shell_COUNT'"
    ):
        manuscript_values.as_tokens()


def test_value_lookup_by_key():
    assert _value("carrier.ports").value == 12
    with pytest.raises(KeyError):
        _value("carrier.not-a-value")


def test_carrier_values_match_the_executed_code():
    carrier = icosahedral_carrier()
    assert _value("carrier.ports").value == carrier.port_count
    assert _value("carrier.seams").value == carrier.seam_count
    assert _value("carrier.faces").value == carrier.face_count
    assert _value("carrier.degree").value == carrier.degree(0)
    assert _value("carrier.lambda1").value == pytest.approx(carrier.spectral_gap(), abs=1e-12)
    assert _value("carrier.shell_gap").value == pytest.approx(shell_gap(), abs=1e-18)


def test_shell_values_match_the_exhaustive_census():
    census = gated_descent_census()
    assert _value("shell.total_two").value == len(all_shell_configurations()) == 78
    assert _value("shell.binary").value == len(binary_shell_configurations()) == 66
    assert _value("shell.transitions").value == census["states"] * 30 * 2
    assert _value("shell.strict_descent").value == census["strict"]
    assert _value("shell.zero_descent").value == census["zero"]
    assert _value("shell.noop").value == census["noop"]
    assert tuple(_value("shell.multiplicities").value) == path_multiplicity_values()
    assert tuple(_value("shell.multiplicities").value) == tuple(sorted(path_multiplicity_census()))


def test_control_values_match_the_executed_controls():
    assert _value("schedule.affine_contrast").value == pytest.approx(
        affine_path_contrast_float(steps=12), abs=1e-18
    )
    assert tuple(_value("d_stability.routh_k4").value) == routh_first_column(4.0)
    assert _value("d_stability.lyapunov_determinant").value == pytest.approx(
        d_stability_free_energy_form()["determinant"], abs=1e-12
    )
    # The quoted source value is the nearest float to the exact determinant.
    assert _value("d_stability.lyapunov_determinant").value == float(
        d_stability_free_energy_form()["exact_determinant"]
    )
    assert _value("mediator.threshold").value == Fraction(1, 3)
    assert manuscript_values.as_tokens()["MEDIATOR_THRESHOLD"] == "1/3"
    printed_threshold = _value("mediator.printed_threshold").value
    assert printed_threshold == "0.3333333"
    assert Fraction(printed_threshold) < _value("mediator.threshold").value
    assert tuple(_value("directed_gradient.direct").value) == (1.0, 0.0)
    assert tuple(_value("directed_gradient.adjoint").value) == (1.0, 2.0)


def test_orbit_values_separate_the_source_bound_from_the_measured():
    radius = _value("two_node.relaxation_min_radius")
    period = _value("two_node.relaxation_period")
    radius_estimate = _value("two_node.relaxation_min_radius_measured")
    period_estimate = _value("two_node.relaxation_period_measured")
    synchronous_sample = _value("two_node.sync_min_radius")

    assert radius.value == 0.84
    assert period.value == 7.58
    assert all("Agreement and Surprise" in value.source for value in (radius, period))
    assert all(
        value.source.startswith("two_node_relaxation_orbit")
        for value in (radius_estimate, period_estimate)
    )
    assert radius_estimate.value >= radius.value
    # The source states two decimals; the measurement rounds to them.
    assert round(period_estimate.value, 2) == period.value
    assert period_estimate.value == pytest.approx(7.575911, abs=1e-6)
    assert synchronous_sample.value == 1.0
    assert synchronous_sample.source == "two_node_orbit_min_radius"


def test_ivm_values_match_the_geometry_module():
    assert _value("ivm.neighbor_moves").value == len(neighbor_moves())
    assert _value("ivm.neighbor_squared_distance").value == 8
    assert tuple(_value("ivm.shell_counts").value) == tuple(shell_count(k) for k in range(5))
    assert tuple(_value("ivm.cumulative_counts").value) == tuple(
        cumulative_count(k) for k in range(5)
    )
    assert _value("ivm.volume_ratios").value == derived_volume_ratios()


def test_paper_values_are_the_cited_ones():
    assert _value("fep_formal.topics").value == 168
    surprises = _value("paper.five_surprises")
    assert tuple(surprises.value) == (
        "numerical",
        "bayesian",
        "surprisal",
        "critic",
        "meaningful",
    )
    assert surprises.source.endswith("Table 7")


def test_registry_counts_are_derived_from_the_registry():
    assert _value("registry.entries").value == len(CORRESPONDENCES)
    kinds = by_kind()
    pairs = by_pair()
    for kind, key in (
        ("isomorphism", "registry.isomorphisms"),
        ("disagreement", "registry.disagreements"),
        ("complementarity", "registry.complementarities"),
    ):
        assert _value(key).value == len(kinds[kind])
    for pair in PAIRS:
        assert _value("registry." + pair.replace("-", "_")).value == len(pairs[pair])
    assert _value("registry.entries").value == sum(len(pairs[pair]) for pair in PAIRS)
    assert sum(
        _value(key).value
        for key in (
            "registry.isomorphisms",
            "registry.disagreements",
            "registry.complementarities",
        )
    ) == len(CORRESPONDENCES)
    jitterbug = [entry for entry in CORRESPONDENCES if entry.key.startswith("jitterbug-")]
    assert _value("jitterbug.registry_entries").value == len(jitterbug)
    assert _value("jitterbug.registry_identifications").value == sum(
        entry.kind == "isomorphism" for entry in jitterbug
    )
    assert _value("jitterbug.registry_obstructions").value == sum(
        entry.kind == "disagreement" for entry in jitterbug
    )
    assert _value("jitterbug.registry_identifications").value + _value(
        "jitterbug.registry_obstructions"
    ).value == len(jitterbug)


def test_invariant_values_match_the_executed_invariants():
    assert _value("carrier.tree_number").value == invariant_module.spanning_tree_number()
    assert _value("carrier.tree_number").value == 5_184_000
    assert invariant_module.tree_number_from_spectrum() == pytest.approx(5_184_000, abs=1e-4)
    assert float(invariant_module.marginal_variance()) == pytest.approx(7 / 36, abs=1e-15)
    assert _value("gmrf.marginal_variance").value == pytest.approx(7 / 36, abs=1e-15)
    assert set(invariant_module.blanket_sizes()) == {_value("gmrf.blanket_size").value} == {5}
    assert (
        set(invariant_module.pairwise_precision().values())
        == {_value("gmrf.pairwise_precision").value}
        == {-1}
    )


def test_sheaf_values_match_the_executed_chain_complex():
    dimensions = cohomology_dimensions(carrier_sheaf(icosahedral_carrier()))
    assert _value("sheaf.coboundary_rank").value == dimensions["coboundary_rank"] == 11
    assert _value("sheaf.h0").value == dimensions["h0"] == 1
    assert _value("sheaf.h1").value == dimensions["h1"] == 19
    assert _value("sheaf.euler_characteristic").value == dimensions["euler_characteristic"] == -18
    assert dimensions["h0"] - dimensions["h1"] == dimensions["euler_characteristic"]


def test_symmetry_values_match_the_executed_group():
    order = len(symmetry_module.carrier_automorphisms())
    rotations = len(symmetry_module.rotation_subgroup())
    reflections = len(symmetry_module.reflection_subgroup())
    assert _value("symmetry.group_order").value == order == 120
    assert _value("symmetry.rotations").value == rotations == 60
    assert _value("symmetry.reflections").value == reflections == 60
    assert rotations + reflections == order
    equivariance = symmetry_module.law_equivariance()
    assert _value("symmetry.orbits").value == equivariance["orbits"] == 4
    assert (
        _value("symmetry.outcome_multisets").value
        == equivariance["distinct_outcome_multisets"]
        == 3
    )
    assert (
        _value("symmetry.configurations").value
        == len(icosahedral_carrier().shell_configurations(total=2))
        == 78
    )


def test_geometry_values_match_the_executed_solids_and_cell():
    ico = icosahedron_tetravolume()
    assert _value("icosahedron.tetravolume").value == ico["tetravolume"]
    assert ico["tetravolume"] == pytest.approx(2.5 * (3 * math.sqrt(2) + math.sqrt(10)), abs=1e-12)
    assert _value("icosahedron.tetravolume_squared").value == pytest.approx(
        175 + 75 * math.sqrt(5), abs=1e-9
    )
    assert _value("icosahedron.faces_reoriented").value == ico["faces_reoriented"] == 10
    assert _value("icosahedron.degree").value == icosahedral_carrier().degree(0) == 5
    assert (
        _value("cuboctahedron.degree").value
        == max(sum(row) for row in cuboctahedron_adjacency())
        == 4
    )
    volumes = derived_volume_ratios()
    assert _value("cuboctahedron.tetravolume").value == volumes["cuboctahedron"] == 20
    assert not float(ico["tetravolume"]).is_integer()
    assert _value("tetravolume.integral_solids").value == tuple(volumes.values())
    assert _value("dual.volume_ratio").value == str(
        volumes["cuboctahedron"] / volumes["rhombic_dodecahedron"]
    )


def test_packing_values_match_the_executed_cell_and_density():
    cell = voronoi_cell()
    assert (
        (
            _value("voronoi.vertices").value,
            _value("voronoi.faces").value,
            _value("voronoi.edges").value,
        )
        == (cell["vertex_count"], cell["face_count"], cell["edge_count"])
        == (14, 12, 24)
    )
    assert cell["vertex_count"] - cell["edge_count"] + cell["face_count"] == 2
    density = packing_density()
    assert _value("packing.density").value == pytest.approx(density["density"], abs=1e-15)
    assert _value("packing.density").value == pytest.approx(math.pi / (3 * math.sqrt(2)), abs=1e-12)
    assert _value("packing.cell_tetravolume").value == pytest.approx(6.0, abs=1e-9)
    assert _value("packing.ball_tetravolume").value == pytest.approx(
        math.pi * math.sqrt(2), abs=1e-9
    )


def test_free_energy_and_kl_values_match_the_lattice():
    counts = tuple(
        len({0.5 * float(squared_norm(site)) for site in generate_shell(k)}) for k in range(1, 6)
    )
    assert _value("shell.free_energy_level_counts").value == counts == (1, 3, 4, 7, 7)
    carriage: dict[float, set[int]] = {}
    for k in range(1, 6):
        for site in generate_shell(k):
            carriage.setdefault(0.5 * float(squared_norm(site)), set()).add(k)
    shared = tuple(sorted(level for level, shells in carriage.items() if len(shells) > 1))
    assert _value("shell.shared_free_energy_levels").value == shared == (36.0, 52.0)
    assert (
        _value("kl.step_squared_distance").value == float(squared_norm(neighbor_moves()[0])) == 8.0
    )
    assert _value("kl.one_step").value == 0.5 * _value("kl.step_squared_distance").value == 4.0


def test_source_pin_counts_match_the_pin_file():
    import json
    from pathlib import Path

    raw = json.loads((Path(__file__).resolve().parents[1] / "data" / "sources.json").read_text())
    for source in raw["sources"]:
        bound = _value(f"sources.{source['id']}.cited_identifiers").value
        assert bound == len(source["cited_identifiers"])
    assert _value("sources.oph.cited_identifiers").value == 57


def test_candidate_law_values_match_the_executed_probes():
    from oph_fep_synergetics.analysis.registry import by_key

    kernel = by_key()["comparison-native-kernel"].run().values
    assert _value("candidate.kernel_entries").value == kernel["entries_equal"]
    assert _value("candidate.one_load_multiplicities").value == (1, 3, 5, 3)
    assert _value("candidate.stay_adjacent").value == "13/15"
    assert _value("federation.cells").value == (20, 80, 320)
    assert _value("federation.faces").value == tuple(shell_count(2**k) for k in range(3))
    assert _value("federation.tree_numbers").value[0] == invariant_module.spanning_tree_number()
    for key, count in (
        ("federation.pentagons", 12),
        ("federation.automorphisms", 120),
        ("federation.blanket_size", 3),
        ("federation.tree_digits", 143),
    ):
        value = _value(key).value
        assert type(value) is int and value == count
    for malformed in (None, (), [3], (True,), (3.0,)):
        with pytest.raises(ValueError, match="integer federation count"):
            manuscript_values._first_federation_count(malformed)
    for reader, invalid in (
        (manuscript_values._measurement, True),
        (manuscript_values._measurement, "5.25"),
        (manuscript_values._count, True),
        (manuscript_values._count, 3.5),
        (manuscript_values._series, "102"),
        (manuscript_values._table, [1, 2]),
    ):
        with pytest.raises(TypeError, match="expected"):
            reader(invalid)
