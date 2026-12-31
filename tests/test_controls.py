"""SC3: the obstruction and dynamics controls from 'Agreement and Surprise'.

Every asserted number is a value the source states literally (the rational
affine-path contrast, the Routh first column, the Lyapunov determinant, the
mediator threshold) or a structural invariant the source states qualitatively
(five transition multiplicities, the four-cycle trap, the solenoidal drift).
"""

from __future__ import annotations

import math
from fractions import Fraction

import numpy as np
import pytest

from oph_fep_synergetics.core import (
    D_STABILITY_A,
    affine_path_contrast_exact,
    affine_path_contrast_float,
    blanket_dynamics_check,
    conditioned_reference,
    contraction_displacement_bounds,
    d_stability_charpoly,
    d_stability_eigenvalues,
    d_stability_expected_charpoly,
    d_stability_free_energy_form,
    d_stability_matrix,
    d_stability_unstable,
    descent_classes_coexist,
    directed_gradient_control,
    equilibrium_propagation_identity,
    fibre_free_energy,
    four_cycle_local_minimum,
    gated_descent_census,
    logistic_embedding_checks,
    logistic_embedding_jacobian,
    lyapunov_form,
    mediator_expected,
    mediator_pairwise_decomposition,
    mediator_pairwise_margin,
    mediator_schur,
    mismatch_one_coin,
    mismatch_one_excursion,
    mismatch_one_moves,
    native_transition_probabilities,
    path_multiplicity_census,
    path_multiplicity_values,
    record_feedback_occupation,
    reduction_control,
    repair_conditioning_census,
    repair_datum,
    repair_entropy_identity,
    repair_kernel,
    replicator_potential_check,
    routh_first_column,
    solenoidal_check,
    surprise_sandwich,
    two_node_map,
    two_node_orbit_min_radius,
    two_node_relaxation_cycle,
    two_node_relaxation_jacobian,
    two_node_relaxation_orbit,
    two_node_relaxation_trajectory,
    two_node_sync_orbit,
)
from oph_fep_synergetics.core import controls as control_module

ONE_AT_ZERO = (1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0)


# ---------------------------------------------------------------------------
# 1. Descent on the gated domain, drift at mismatch one
# ---------------------------------------------------------------------------


def test_gated_census_classifies_every_transition():
    census = gated_descent_census()
    assert census == {"strict": 120, "zero": 600, "noop": 3960, "states": 78}
    assert census["strict"] + census["zero"] + census["noop"] == 78 * 30 * 2 == 4680


def test_strict_and_zero_descent_classes_coexist():
    assert descent_classes_coexist() is True


def test_mismatch_one_offers_two_moves_and_neither_descends():
    waits, swaps = mismatch_one_moves(ONE_AT_ZERO, 0, 1)
    assert waits.current == 1
    assert swaps.current == 0
    assert waits.energy_decrease == 0.0
    assert swaps.energy_decrease == 0.0
    assert waits.after != swaps.after
    assert waits.after == (0, 1) + (0,) * 10


def test_mismatch_one_coin_moves_the_unit_to_the_emptier_port():
    assert mismatch_one_coin(ONE_AT_ZERO, 0, 1) == 0
    assert mismatch_one_coin((0, 1) + (0,) * 10, 0, 1) == 1


def test_mismatch_one_excursion_travels_without_lowering_energy():
    walk = mismatch_one_excursion(steps=6)
    assert len(walk) == 7
    assert len(set(walk)) == 7
    for state in walk:
        assert sum(state) == 1
        assert sum(load * load for load in state) / 2.0 == 0.5
    for before, after in zip(walk, walk[1:]):
        assert before != after


def test_mismatch_one_excursion_needs_a_positive_step_count():
    with pytest.raises(ValueError):
        mismatch_one_excursion(steps=0)


# ---------------------------------------------------------------------------
# 2. The D-stability family
# ---------------------------------------------------------------------------


def test_d_stability_matrix_is_the_scaled_generator():
    assert np.allclose(
        D_STABILITY_A, np.array([[-1.0, 2.0, 0.0], [2.0, -1.0, 3.0], [0.0, -3.0, -1.0]])
    )
    for k in (0.5, 1.0, 2.0, 4.0, 7.0):
        assert np.allclose(d_stability_matrix(k), np.diag([k, 1.0, 1.0]) @ D_STABILITY_A)


def test_characteristic_polynomial_matches_its_closed_form():
    for k in (0.5, 1.0, 2.0, 4.0, 7.0):
        expected = np.array([1.0, k + 2.0, 10.0 - 2.0 * k, 6.0 * k])
        assert np.allclose(d_stability_charpoly(k), expected)
        assert np.allclose(d_stability_charpoly(k), d_stability_expected_charpoly(k))


def test_routh_first_column_matches_the_closed_form():
    assert routh_first_column(4.0) == (1.0, 6.0, -2.0, 24.0)
    for k in (0.5, 1.0, 2.0, 4.0, 7.0):
        expected = (1.0, k + 2.0, (10.0 - 2.0 * k) - 6.0 * k / (k + 2.0), 6.0 * k)
        assert np.allclose(routh_first_column(k), expected)


def test_d_stability_is_unstable_exactly_when_a_root_is_in_the_right_half_plane():
    for k in (0.5, 1.0, 2.0, 4.0, 7.0):
        eigenvalues = d_stability_eigenvalues(k)
        assert len(eigenvalues) == 3
        assert d_stability_unstable(k) == bool(np.any(eigenvalues.real > 0.0))
    assert d_stability_unstable(1.0) is False
    assert d_stability_unstable(4.0) is True
    assert sum(1 for value in d_stability_eigenvalues(4.0) if value.real > 0.0) == 2


def test_logistic_embedding_is_the_quadratic_field_and_its_jacobian():
    assert logistic_embedding_checks() == {"f_zero_norm": 0.0, "jacobian_error": 0.0}
    assert np.allclose(
        logistic_embedding_jacobian(),
        np.array([[-1.0, 2.0, 0.0], [2.0, -1.0, 3.0], [0.0, -3.0, -1.0]]),
    )


# ---------------------------------------------------------------------------
# 3. Solenoidal drift and the stationary blanket
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("q,entropy", [(0.5, 0.5), (1.5, 4.5)])
def test_solenoidal_field_is_stationary_and_produces_entropy(q, entropy):
    values = solenoidal_check(q)
    assert values["stationary_residual"] == 0.0
    assert abs(values["spectral_real"] + 1.0) < 1e-12
    assert abs(abs(values["spectral_imag"]) - q) < 1e-9
    assert abs(values["entropy_production"] - 2.0 * q * q) < 1e-12
    assert abs(values["entropy_production"] - entropy) < 1e-12


def test_stationary_blanket_rows_are_the_declared_drifts():
    values = blanket_dynamics_check(0.75)
    assert values["conditional_independence"] is True
    # Read from the dynamics: the exact stationary precision of the drift is H
    # for every solenoidal strength, including none.
    assert values["stationary_precision_is_h"] is True
    assert blanket_dynamics_check(0.0)["stationary_precision_is_h"] is True
    assert blanket_dynamics_check(-2.5)["cross_drift_difference"] == 5.0
    assert abs(values["mu_drift_external"] - 1.5) < 1e-12
    assert abs(values["mu_drift_blanket"] + 0.25) < 1e-12
    assert abs(values["mu_drift_internal"] + 2.0) < 1e-12
    assert abs(values["cross_drift_difference"] - 1.5) < 1e-12


# ---------------------------------------------------------------------------
# 4. The reduction criterion and the mediator
# ---------------------------------------------------------------------------


def test_reduction_control_reports_the_observation_split():
    values = reduction_control()
    assert values["same_observation"] == 1.0
    assert values["first_after"] == 1.0
    assert values["second_after"] == -1.0
    assert values["response_distance"] == 2.0
    assert values["worst_case_error_lower_bound"] == 1.0
    # The minimax route reproduces the half-distance floor for the dropped
    # record, and retaining the record removes the error entirely.
    assert values["dropped_record_minimax_error"] == 1.0
    assert values["retained_record_minimax_error"] == 0.0


def test_affine_path_contrast_matches_the_source_rational():
    exact = affine_path_contrast_exact(steps=12)
    assert isinstance(exact, Fraction)
    assert exact == Fraction(921633999, 40000000000)
    assert abs(float(exact) - 0.023040849975) < 1e-18
    assert abs(affine_path_contrast_float(steps=12) - float(exact)) < 1e-15
    shorter = affine_path_contrast_exact(steps=4)
    assert isinstance(shorter, Fraction)
    assert abs(float(shorter) - affine_path_contrast_float(steps=4)) < 1e-15


def test_mediator_schur_complement_matches_its_closed_form():
    for epsilon in (0.2, 1.0 / 3.0, 0.5, 1.0):
        assert np.allclose(mediator_schur(epsilon), mediator_expected(epsilon))


def test_mediator_exists_exactly_at_a_third():
    assert abs(mediator_pairwise_margin(1.0 / 3.0)) < 1e-15
    assert mediator_pairwise_margin(0.5) == 0.5
    assert abs(mediator_pairwise_margin(0.2) + 0.4) < 1e-15
    assert mediator_pairwise_decomposition(0.5) is not None
    assert np.allclose(mediator_pairwise_decomposition(0.5), mediator_schur(0.5))
    assert mediator_pairwise_decomposition(0.2) is None


def test_mediator_schur_complement_is_exact_by_elimination():
    for epsilon in (Fraction(0), Fraction(1, 5), Fraction(1, 3), Fraction(1, 2)):
        reduced = control_module.mediator_schur_exact(epsilon)
        signs = (1, 1, -1)
        assert reduced == tuple(
            tuple(Fraction(signs[i] * signs[j], 3) + epsilon * (i == j) for j in range(3))
            for i in range(3)
        )
        assert np.allclose(
            np.array(reduced, dtype=float), mediator_schur(float(epsilon)), atol=1e-15
        )
    with pytest.raises(ValueError, match="nonnegative"):
        control_module.mediator_schur_exact(Fraction(-1, 10))


def test_mediator_certificate_separates_below_the_threshold():
    below = control_module.mediator_pairwise_certificate(Fraction(1, 5))
    assert below == {"certificate_blocks_psd": True, "pairing": Fraction(-2, 5)}
    assert control_module.mediator_pairwise_certificate(Fraction(1, 3))["pairing"] == 0
    assert control_module.mediator_pairwise_certificate(1)["pairing"] == 2
    assert control_module.mediator_threshold_from_certificate() == Fraction(1, 3)


def test_mediator_exact_decomposition_exists_exactly_from_the_threshold():
    assert control_module.mediator_pairwise_decomposition_exact(Fraction(1, 5)) is None
    at = control_module.mediator_pairwise_decomposition_exact(Fraction(1, 3))
    assert at == {"unary": (0, 0, 0), "blocks_psd": True, "reconstructs": True}
    above = control_module.mediator_pairwise_decomposition_exact(Fraction(1, 2))
    assert above == {"unary": (Fraction(1, 6),) * 3, "blocks_psd": True, "reconstructs": True}


# ---------------------------------------------------------------------------
# 5. The two-node orbit: existence without reachability
# ---------------------------------------------------------------------------


def test_clipped_map_is_the_scaled_rotation_with_a_box():
    assert np.allclose(two_node_map([0.0, 0.0]), [0.0, 0.0])
    assert np.allclose(two_node_map([0.1, 0.2]), [-0.2, 0.6])
    assert np.allclose(two_node_map([0.25, -0.5]), [1.0, -0.5])
    assert np.allclose(two_node_map([1.0, 0.0]), [1.0, 1.0])
    assert np.allclose(two_node_map([4.0, -4.0]), [1.0, 0.0])


def test_synchronous_orbit_never_reaches_the_origin():
    assert two_node_orbit_min_radius(steps=500, skip=100) >= 0.99
    assert two_node_sync_orbit(steps=5).shape == (6, 2)


def test_relaxation_jacobian_has_the_stated_eigenvalues():
    assert np.allclose(two_node_relaxation_jacobian(), np.array([[1.0, -2.0], [2.0, 1.0]]))
    eigenvalues = np.linalg.eigvals(two_node_relaxation_jacobian())
    assert sorted(round(value.real, 9) for value in eigenvalues) == [1.0, 1.0]
    assert sorted(round(abs(value.imag), 9) for value in eigenvalues) == [2.0, 2.0]


#: The closed-form cycle, to the precision its scan-step check supports.
CYCLE_PERIOD = 7.575910999568
CYCLE_MIN_RADIUS = 0.840070779091
CYCLE_MAX_RADIUS = 1.053391228589


def test_relaxation_cycle_by_closed_form_flow():
    cycle = two_node_relaxation_cycle()
    assert cycle["period"] == pytest.approx(CYCLE_PERIOD, abs=1e-11)
    assert cycle["min_radius"] == pytest.approx(CYCLE_MIN_RADIUS, abs=1e-11)
    assert cycle["max_radius"] == pytest.approx(CYCLE_MAX_RADIUS, abs=1e-11)
    assert cycle["section_radius"] == pytest.approx(0.849527923452, abs=1e-11)
    assert cycle["closure_residual"] < 1e-13
    assert cycle["quarter_time_spread"] < 1e-12
    # The return map contracts by about 1/580 per turn, so the cycle attracts
    # and a measured transient decays by that factor every period.
    assert 0.0015 < cycle["return_map_slope"] < 0.0020
    # The source's two quantities, to the digits it states.
    assert cycle["min_radius"] >= 0.84
    assert round(cycle["period"], 2) == 7.58


def test_relaxation_cycle_does_not_depend_on_the_event_scan():
    coarse, fine = two_node_relaxation_cycle(scan=2e-3), two_node_relaxation_cycle(scan=2.5e-4)
    for key in ("period", "min_radius", "max_radius", "section_radius"):
        assert abs(coarse[key] - fine[key]) < 1e-12


@pytest.mark.parametrize("scan", (0.0, -1e-3, 0.05, math.nan))
def test_relaxation_cycle_rejects_an_invalid_scan(scan):
    with pytest.raises(ValueError, match="scan"):
        two_node_relaxation_cycle(scan=scan)


def test_relaxation_orbit_matches_the_closed_form_cycle():
    values = two_node_relaxation_orbit()
    assert values["min_radius"] > 0.84
    assert values["max_radius"] > values["min_radius"]
    assert values["section_crossings"] == 8
    assert abs(values["period"] - CYCLE_PERIOD) < 1e-8
    assert abs(values["min_radius"] - CYCLE_MIN_RADIUS) < 1e-8
    assert abs(values["max_radius"] - CYCLE_MAX_RADIUS) < 1e-8
    assert values["period_spread"] < 1e-6
    # The printed seven significant digits are those of the closed form.
    for key, exact in (
        ("period", CYCLE_PERIOD),
        ("min_radius", CYCLE_MIN_RADIUS),
        ("max_radius", CYCLE_MAX_RADIUS),
    ):
        assert f"{values[key]:.7g}" == f"{exact:.7g}"


@pytest.mark.parametrize(
    ("dt", "period_bound", "radius_bound"),
    ((2e-3, 2e-6, 2e-8), (1e-3, 2e-7, 3e-8), (5e-4, 1e-8, 1e-8)),
)
def test_relaxation_measurement_converges_under_step_halving(dt, period_bound, radius_bound):
    values = two_node_relaxation_orbit(dt=dt, steps=round(100.0 / dt), skip=round(40.0 / dt))
    assert abs(values["period"] - CYCLE_PERIOD) < period_bound
    assert abs(values["min_radius"] - CYCLE_MIN_RADIUS) < radius_bound
    assert abs(values["max_radius"] - CYCLE_MAX_RADIUS) < radius_bound


def test_relaxation_period_is_not_quantised_to_a_sample_stride():
    # A return-to-anchor search on samples every 0.005 time units reported 7.575;
    # the interpolated section crossing resolves the period below the step.
    values = two_node_relaxation_orbit(dt=2e-3, steps=50_000, skip=20_000)
    assert abs(values["period"] - CYCLE_PERIOD) < 2e-6
    assert round(values["period"], 3) == 7.576


def test_relaxation_transient_cut_controls_the_measured_minimum():
    short = two_node_relaxation_orbit(skip=round(10.0 / control_module.RELAXATION_DT))
    default = two_node_relaxation_orbit()
    assert abs(short["min_radius"] - CYCLE_MIN_RADIUS) > 1e-5
    assert abs(default["min_radius"] - CYCLE_MIN_RADIUS) < 1e-8


def test_relaxation_trajectory_samples_the_measured_window():
    samples, sample_dt = two_node_relaxation_trajectory()
    assert samples.shape == (12_000, 2)
    assert sample_dt == pytest.approx(0.005)
    radii = np.linalg.norm(samples, axis=1)
    measured = two_node_relaxation_orbit()
    assert measured["min_radius"] <= radii.min() < measured["min_radius"] + 1e-5
    assert measured["max_radius"] - 1e-5 < radii.max() <= measured["max_radius"]


@pytest.mark.parametrize(
    "parameters",
    (
        {"steps": 10, "skip": 20},
        {"dt": 0.0},
        {"dt": -1e-3},
        {"dt": math.inf},
        {"skip": -1},
        {"steps": 1, "skip": 0},
    ),
)
def test_relaxation_orbit_rejects_invalid_integration_parameters(parameters):
    with pytest.raises(ValueError, match="invalid integration parameters"):
        two_node_relaxation_orbit(**parameters)
    with pytest.raises(ValueError, match="invalid integration parameters"):
        two_node_relaxation_trajectory(**parameters)


def test_relaxation_orbit_needs_two_section_crossings():
    with pytest.raises(ValueError, match="fewer than two section crossings"):
        two_node_relaxation_orbit(dt=1e-3, steps=6_000, skip=0)


# ---------------------------------------------------------------------------
# 6. Carrier invariants of native repair
# ---------------------------------------------------------------------------


def test_path_multiplicities_are_the_stated_values():
    census = path_multiplicity_census()
    assert sorted(census) == [1, 2, 50, 52]
    assert path_multiplicity_values() == (1, 2, 50, 52)
    assert sum(multiplicity * count for multiplicity, count in census.items()) == 4680


def test_transition_probabilities_out_of_the_adjacent_pair():
    """From (1, 1, 0, ..., 0): 13/15 to stay and 1/60 for each of eight hops."""
    pair = (1, 1) + (0,) * 10
    kernel = native_transition_probabilities(pair)
    assert sum(kernel.values()) == 1
    assert kernel[pair] == Fraction(13, 15)
    hops = {target: mass for target, mass in kernel.items() if target != pair}
    assert len(hops) == 8
    assert set(hops.values()) == {Fraction(1, 60)}
    assert all(sorted(target) == sorted(pair) for target in hops)


def test_transition_probabilities_depend_on_the_configuration_class():
    """Non-adjacent pairs and doubled ports both stay with probability 5/6."""
    apart = [0] * 12
    apart[0] = apart[2] = 1
    kernel = native_transition_probabilities(tuple(apart))
    hops = [mass for target, mass in kernel.items() if target != tuple(apart)]
    assert kernel[tuple(apart)] == Fraction(5, 6)
    assert hops == [Fraction(1, 60)] * 10
    doubled = (2,) + (0,) * 11
    kernel = native_transition_probabilities(doubled)
    spread = [mass for target, mass in kernel.items() if target != doubled]
    assert kernel[doubled] == Fraction(5, 6)
    assert spread == [Fraction(1, 30)] * 5


def test_record_feedback_shifts_the_port_zero_occupation():
    """OPH's two-event observer: 35/264 with the record, 1/6 without it."""
    values = record_feedback_occupation()
    assert values["paths"] == 264
    assert values["occupation"] == Fraction(35, 264)
    assert values["case_analysis"] == values["occupation"]
    assert values["second_seam_mass"] == Fraction(5, 66)
    assert values["selector_disconnected"] == Fraction(1, 6)
    assert values["selector_independent"] == Fraction(1, 6)
    assert values["occupation"] < values["selector_disconnected"]


def test_four_cycle_trap_is_a_local_minimum():
    values = four_cycle_local_minimum()
    assert values["compatible_states"] == ((0, 0, 0, 0), (1, 1, 1, 1))
    assert values["compatible_violations"] == (0, 0)
    assert values["trap"] == (0, 0, 1, 1)
    assert values["trap_violations"] == 2
    assert values["flip_violations"] == (2, 2, 2, 2)
    assert values["is_local_minimum"] is True


# ---------------------------------------------------------------------------
# 7. Free-energy forms
# ---------------------------------------------------------------------------


def test_lyapunov_form_matches_the_stated_matrices():
    form = lyapunov_form(D_STABILITY_A)
    assert set(form) == {"P", "Q", "H"}
    expected_p = np.array([[11.0, 4.0, -8.0], [4.0, 5.0, -2.0], [-8.0, -2.0, 9.0]]) / 3.0
    expected_q = np.array([[0.0, 6.0, 4.0], [-6.0, 0.0, 13.0], [-4.0, -13.0, 0.0]]) / 3.0
    assert np.allclose(form["P"], expected_p)
    assert np.allclose(form["Q"], expected_q)
    assert np.allclose(form["P"], form["P"].T)
    assert np.allclose(form["Q"], -form["Q"].T)


def test_d_stability_free_energy_form_checks_out():
    values = d_stability_free_energy_form()
    assert values["P_matches_source"] is True
    assert values["Q_matches_source"] is True
    assert values["Q_is_antisymmetric"] is True
    assert values["scaled_is_unstable"] is True
    assert abs(values["determinant"] - 115.0 / 27.0) < 1e-12
    assert values["residual"] < 1e-12
    assert all(minor > 0.0 for minor in values["leading_minors"])
    assert abs(values["leading_minors"][-1] - values["determinant"]) < 1e-12
    assert values["exact_P_matches_source"] is True
    assert values["exact_Q_matches_source"] is True
    assert values["exact_leading_minors"] == (Fraction(11, 3), Fraction(13, 3), Fraction(115, 27))
    assert values["exact_determinant"] == Fraction(115, 27)
    assert np.allclose(np.array(values["exact_P"], dtype=float), values["P"], atol=1e-14)
    assert np.allclose(np.array(values["exact_Q"], dtype=float), values["Q"], atol=1e-14)


def test_exact_lyapunov_form_solves_the_equation():
    a = ((-1, 0), (1, -2))
    gamma = ((2, 0), (0, 1))
    p = control_module.lyapunov_form_exact(a, gamma=gamma)["P"]
    for i in range(2):
        for j in range(2):
            ap = sum(a[i][m] * p[m][j] for m in range(2))
            pa = sum(p[i][m] * a[j][m] for m in range(2))
            assert ap + pa == -2 * gamma[i][j]
    assert all(isinstance(value, Fraction) for row in p for value in row)


@pytest.mark.parametrize(
    ("matrix", "gamma", "message"),
    (
        (((1, 2),), None, "square"),
        (((-1, 0), (0, -1)), ((1, 0, 0), (0, 1, 0), (0, 0, 1)), "Gamma"),
        (((0, 1), (-1, 0)), None, "no unique solution"),
    ),
)
def test_exact_lyapunov_form_rejects_bad_input(matrix, gamma, message):
    with pytest.raises(ValueError, match=message):
        control_module.lyapunov_form_exact(matrix, gamma=gamma)


def test_exact_characteristic_polynomial_matches_the_closed_form():
    for k in (Fraction(1, 2), Fraction(1), Fraction(3), Fraction(4), Fraction(7)):
        coefficients = control_module.exact_charpoly_3x3(control_module.d_stability_exact_matrix(k))
        assert coefficients == (1, k + 2, 10 - 2 * k, 6 * k)
        assert control_module.routh_column_from_coefficients(coefficients) == routh_first_column(k)
    assert routh_first_column(Fraction(4)) == (1, 6, -2, 24)
    assert all(isinstance(value, Fraction) for value in routh_first_column(4))
    assert routh_first_column(4.0) == (1.0, 6.0, -2.0, 24.0)
    # The third Routh entry changes sign exactly at k^2 = 10.
    assert routh_first_column(Fraction(3))[2] > 0 > routh_first_column(Fraction(16, 5))[2]


def test_exact_inverse_inverts_and_refuses_a_singular_matrix():
    matrix = [[Fraction(2), Fraction(1)], [Fraction(1), Fraction(1)]]
    assert control_module._exact_inverse(matrix) == [[1, -1], [-1, 2]]
    with pytest.raises(ValueError, match="singular"):
        control_module._exact_inverse([[Fraction(1), Fraction(2)], [Fraction(2), Fraction(4)]])


def test_the_native_law_probe_cannot_pass_on_an_empty_shell(monkeypatch):
    from oph_fep_synergetics.analysis import by_key
    from oph_fep_synergetics.core.carrier import IcosahedralCarrier

    monkeypatch.setattr(IcosahedralCarrier, "shell_configurations", lambda self, total: ())
    result = by_key()["native-repair-law"].run()
    assert result.passed is False
    assert result.values["transitions"] == 0


def test_exact_d_stability_helpers_reject_bad_input():
    with pytest.raises(ValueError, match="3 x 3"):
        control_module.exact_charpoly_3x3(((1, 2), (3, 4)))
    with pytest.raises(ValueError, match="monic cubic"):
        control_module.routh_column_from_coefficients((2, 1, 1, 1))
    with pytest.raises(ValueError, match="singular"):
        routh_first_column(Fraction(-2))
    with pytest.raises(ValueError, match="positive"):
        control_module.d_stability_exact_matrix(0)


def test_directed_gradient_is_not_the_forward_response():
    values = directed_gradient_control()
    assert np.allclose(values["jacobian"], np.array([[-1.0, 2.0], [0.0, -1.0]]))
    assert np.allclose(values["direct"], [1.0, 0.0])
    assert np.allclose(values["adjoint"], [1.0, 2.0])
    assert not np.allclose(values["direct"], values["adjoint"])


def test_equilibrium_propagation_recovers_the_gradient_in_the_limit():
    values = equilibrium_propagation_identity()
    assert values["exact_gradient"] == -1.25
    assert values["closed_form_error"] < 1e-9
    assert abs(values["distance_to_gradient"] - values["expected_distance_to_gradient"]) < 1e-12
    assert 0.0 < values["distance_to_gradient"] < 1e-5
    assert values["exact_contrast_matches_closed_form"] is True
    # The exact route holds at any rational nudge, not only a small one.
    assert equilibrium_propagation_identity(nudge=0.5)["exact_contrast_matches_closed_form"] is True


def test_surprise_sandwich_brackets_the_bayesian_surprise(chain_model):
    interior = chain_model.blocks["L_xx"]
    gradient = chain_model.blocks["L_xo"] @ np.array([1.0, 2.0])
    bayesian = 0.5 * float(gradient @ np.linalg.solve(interior, gradient))
    values = surprise_sandwich(interior, gradient, bayesian)
    assert set(values) == {"bayesian_surprise", "lower_bound", "upper_bound", "inside"}
    eigenvalues = np.linalg.eigvalsh(interior)
    norm_squared = float(gradient @ gradient)
    assert abs(values["lower_bound"] - norm_squared / (2.0 * eigenvalues[-1])) < 1e-12
    assert abs(values["upper_bound"] - norm_squared / (2.0 * eigenvalues[0])) < 1e-12
    assert values["lower_bound"] <= bayesian <= values["upper_bound"]
    assert values["inside"] is True


def test_contraction_displacement_bounds_bracket_the_displacement():
    for rate, disagreement in ((0.5, 0.25), (0.25, 0.4), (0.75, 1.0)):
        values = contraction_displacement_bounds(rate, disagreement)
        assert abs(values["lower"] - disagreement / (1.0 + rate)) < 1e-12
        assert abs(values["upper"] - disagreement / (1.0 - rate)) < 1e-12
        assert values["lower"] <= values["upper"]
    at_zero = contraction_displacement_bounds(0.0, 0.3)
    assert abs(at_zero["lower"] - 0.3) < 1e-12
    assert abs(at_zero["upper"] - 0.3) < 1e-12


def test_replicator_field_is_a_mobility_gradient():
    values = replicator_potential_check()
    assert values["field_equals_mobility_gradient"] is True
    assert values["rates_agree"] is True
    assert values["field_norm"] > 0.0
    assert math.isclose(
        values["potential_rate_direct"], values["potential_rate_via_mobility"], rel_tol=1e-12
    )


def test_a_repair_keeps_its_datum_and_resamples_within_the_fibre():
    """One unit on the seam: the fair coin places it on either side with weight 1/2."""
    state = (1, 0, 0, 1) + (0,) * 8
    swapped = (0, 1, 0, 1) + (0,) * 8
    assert repair_datum(state, (0, 1)) == repair_datum(swapped, (0, 1)) == (1, (0, 1) + (0,) * 8)
    assert repair_kernel(state, (0, 1)) == {state: Fraction(1, 2), swapped: Fraction(1, 2)}
    assert repair_kernel(state, (1, 0)) == repair_kernel(swapped, (0, 1))
    settled = (1, 1) + (0,) * 10
    assert repair_kernel(settled, (0, 1)) == {settled: Fraction(1)}
    with pytest.raises(ValueError, match="distinct ports"):
        repair_datum(state, (0, 0))
    with pytest.raises(IndexError, match="outside the load vector"):
        repair_datum(state, (-1, 0))


def test_conditioning_the_reference_never_calls_the_law():
    """The conditional law is uniform on the reference states in the fibre."""
    reference = [(1, 0, 1), (0, 1, 1), (1, 1, 0), (2, 0, 0), (1, 0, 1)]
    assert conditioned_reference(reference, (1, 0, 1), (0, 1)) == {
        (1, 0, 1): Fraction(1, 2),
        (0, 1, 1): Fraction(1, 2),
    }
    assert conditioned_reference(reference, (1, 1, 0), (0, 1)) == {
        (1, 1, 0): Fraction(1, 2),
        (2, 0, 0): Fraction(1, 2),
    }
    assert conditioned_reference(reference, (0, 0, 2), (0, 1)) == {}


def test_every_binary_repair_is_the_conditioned_reference():
    census = repair_conditioning_census()
    assert census["binary_states"] == 66
    assert census["cases"] == 3960
    assert census["mismatches"] == 0
    assert census["fibre_sizes"] == {1: 2760, 2: 1200}
    assert census["non_idempotent"] == census["asymmetric"] == 0


def test_the_conditioning_identity_stops_at_the_binary_shell():
    census = repair_conditioning_census()
    assert census["off_shell_cases"] == 360
    assert census["off_shell_failures"] == 60
    assert census["off_shell_binary_reference_holds"] == 60
    assert census["off_shell_null_datum"] == 300
    doubled = (2,) + (0,) * 11
    assert repair_kernel(doubled, (0, 1)) == {(1, 1) + (0,) * 10: Fraction(1)}


def test_the_fibre_free_energy_is_minimised_by_the_fair_coin():
    """F at the repair's law is the surprisal; any other law on the fibre pays its divergence."""
    surprisal = math.log(33)
    assert fibre_free_energy((0.5, 0.5), 66) == pytest.approx(surprisal, abs=1e-12)
    assert fibre_free_energy((1.0,), 66) == pytest.approx(math.log(66), abs=1e-12)
    for weight in (0.0, 0.2, 0.4, 0.6, 0.8, 1.0):
        law = (weight, 1.0 - weight)
        divergence = sum(q * math.log(2.0 * q) for q in law if q > 0.0)
        assert fibre_free_energy(law, 66) - surprisal == pytest.approx(divergence, abs=1e-12)
        assert fibre_free_energy(law, 66) > surprisal
    with pytest.raises(ValueError):
        fibre_free_energy((0.5, 0.6), 66)
    with pytest.raises(ValueError):
        fibre_free_energy((1.5, -0.5), 66)
    with pytest.raises(ValueError, match="probability vector"):
        fibre_free_energy((1.0, math.nan), 66)
    for invalid_size in (0, 1.5, math.inf):
        with pytest.raises(ValueError, match="positive integer"):
            fibre_free_energy((1.0,), invalid_size)


def test_relative_entropy_to_the_reference_falls_by_the_divergence_from_the_image():
    values = repair_entropy_identity()
    assert values["seams"] == 30
    assert values["max_residual"] < 1e-12
    assert 0.0 <= values["smallest_drop"] <= values["largest_drop"]


# ---------------------------------------------------------------------------
# Guards: each control refuses input outside the domain it is defined on.
# ---------------------------------------------------------------------------


def test_mismatch_one_controls_refuse_other_mismatches():
    loads = (2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0)
    with pytest.raises(ValueError, match="mismatch one"):
        mismatch_one_moves(loads, 0, 1)
    with pytest.raises(ValueError, match="mismatch one"):
        mismatch_one_coin(loads, 0, 1)


def test_d_stability_and_routh_guards():
    with pytest.raises(ValueError, match="positive"):
        d_stability_matrix(0.0)
    with pytest.raises(ValueError, match="singular"):
        routh_first_column(-2.0)


def test_small_control_guards():
    with pytest.raises(ValueError, match="two-dimensional"):
        solenoidal_check(0.5, dimension=3)
    with pytest.raises(ValueError, match="positive"):
        affine_path_contrast_exact(steps=0)
    with pytest.raises(ValueError, match="nonnegative"):
        mediator_schur(-0.1)
    with pytest.raises(ValueError, match="square"):
        lyapunov_form(np.ones((2, 3)))
    with pytest.raises(ValueError, match="Gamma"):
        lyapunov_form(D_STABILITY_A, gamma=np.eye(2))
    with pytest.raises(ValueError, match="nudge"):
        equilibrium_propagation_identity(nudge=0.0)
    with pytest.raises(ValueError, match="steps"):
        equilibrium_propagation_identity(steps=0)
    with pytest.raises(ValueError, match="contraction rate"):
        contraction_displacement_bounds(1.0, 0.5)
    with pytest.raises(ValueError, match="disagreement"):
        contraction_displacement_bounds(0.5, -0.1)
    with pytest.raises(ValueError, match="symmetric"):
        replicator_potential_check(np.array([[0.0, 1.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]]))
    with pytest.raises(ValueError, match="probability vector"):
        replicator_potential_check(frequencies=(0.5, 0.5, 0.5))
