"""One-cell readings of OPH's current candidate laws (core/candidate_laws.py)."""

from __future__ import annotations

import math
from fractions import Fraction

import pytest

from oph_fep_synergetics.analysis.registry import by_key
from oph_fep_synergetics.core import candidate_laws as cl
from oph_fep_synergetics.core import icosahedral_carrier
from oph_fep_synergetics.geometry.exact import Surd5


def test_the_native_fair_kernel_is_the_averaged_swap_comparison():
    values = cl.comparison_native_kernel_census()
    assert values["binary_states"] == 66
    assert values["entries_equal"] == values["kernel_entries"] == 4356
    assert values["entry_census"] == {"1/60": 600, "5/6": 36, "13/15": 30}
    assert values["zero_entries"] + sum(values["entry_census"].values()) == 4356
    assert values["row_sums"] == values["column_sums"] == ("1",)
    assert values["symmetric"] is True
    # The identification is a statement about the binary shell: doubled loads split under
    # native repair and are merely exchanged by the comparison.
    assert values["full_shell_rows_differing"] == values["full_shell_doubled_rows"] == 12
    assert values["one_load_restriction_is_I_minus_L_over_60"] is True
    assert values["one_load_multiplicities"] == {
        "1": 1, "11/12 + 1/60 sqrt 5": 3, "9/10": 5, "11/12 - 1/60 sqrt 5": 3,
    }
    assert sum(values["one_load_multiplicities"].values()) == 12
    assert values["one_load_eigenvalue_float_error"] < 1e-12


def test_the_one_load_eigenvalues_are_the_carrier_spectrum_over_sixty():
    for value, shifted in ((Surd5(5, -1), Surd5(Fraction(11, 12), Fraction(1, 60))),
                           (Surd5(6), Surd5(Fraction(9, 10))),
                           (Surd5(5, 1), Surd5(Fraction(11, 12), Fraction(-1, 60)))):
        assert 1 - value * Fraction(1, 60) == shifted


def test_the_contrast_write_reduces_to_the_native_law_on_diagonal_inputs():
    values = cl.contrast_write_census()
    assert values["write_is_isometry"] is True
    assert values["kraus_family_complete"] is True
    assert (values["kraus_operators"], values["nonzero_kraus_operators"]) == (10, 10)
    assert values["basis_inputs_matching_native"] == values["load_states"] == 9
    assert values["state_seam_pairs_matching_native"] == values["state_seam_pairs"] == 78 * 30
    assert (values["input_coherences"], values["surviving_coherences"]) == (36, 5)
    assert values["surviving_pairs_share_contrast"] is True


def test_the_free_exchange_conserves_the_load_energy_that_repair_lowers():
    values = cl.free_exchange_census()
    assert values["commutes_with_sum_of_squares"] is True
    assert values["swaps_preserving_sum_of_squares"] == values["swaps"] == 2340
    assert values["native_branches"] == 4680
    assert values["native_energy_changes"] == {"-1": 120, "0": 4560}
    assert values["agreement_equals_quadratic_form"] == values["states"] == 78
    assert values["agreement_census"] == {8: 30, 10: 36, 20: 12}


def test_one_laplacian_serves_as_hamiltonian_repair_generator_and_precision():
    values = cl.exchange_role_census()
    assert values["one_load_exchange_is_laplacian"] is True
    assert values["hamiltonian_multiplicities"] == {
        "0": 1, "5/2 - 1/2 sqrt 5": 3, "3": 5, "5/2 + 1/2 sqrt 5": 3,
    }
    assert values["hamiltonian_float_error"] < 1e-12
    assert values["mean_repair_is_I_minus_L_over_60"] is True
    assert values["one_load_agreement_values"] == (6,)


def test_the_three_one_load_roles_share_the_laplacian_eigenspaces(monkeypatch):
    spectra = cl.one_load_role_spectra()
    monkeypatch.setitem(spectra, "precision", ())
    spectra = cl.one_load_role_spectra()
    laplacian = (Surd5(0), Surd5(5, -1), Surd5(6), Surd5(5, 1))
    assert [value for value, _ in spectra["precision"]] == list(laplacian)
    assert [value for value, _ in spectra["hamiltonian"]] == [value * Fraction(1, 2) for value in laplacian]
    assert [value for value, _ in spectra["repair"]] == [1 - value * Fraction(1, 60) for value in laplacian]
    for role, rows in spectra.items():
        assert tuple(count for _, count in rows) == (1, 3, 5, 3), role
    # The figure's multiplicities are the probes' own, read from separate matrices.
    assert tuple(count for _, count in spectra["hamiltonian"]) == (
        cl.exchange_role_census()["hamiltonian_multiplicity_sequence"]
    )
    assert tuple(count for _, count in spectra["repair"]) == (
        cl.comparison_native_kernel_census()["one_load_multiplicity_sequence"]
    )


def test_native_moves_violate_the_commuting_moves_hypothesis():
    values = cl.commuting_moves_census()
    observed = {key: values[key] for key in values["closed_forms"]}
    assert observed == values["closed_forms"] == {
        "gated_enabled_pairs": 540,
        "gated_noncommuting_pairs": 480,
        "ungated_enabled_pairs": 3000,
        "ungated_noncommuting_pairs": 1560,
    }
    assert values["gated_enabled_pairs"] == 12 * math.comb(10, 2)
    assert values["gated_noncommuting_pairs"] == 12 * math.comb(5, 2) * 4


def test_a_gated_move_at_a_binary_state_is_never_enabled():
    carrier = icosahedral_carrier()
    for state in carrier.binary_shell_configurations():
        for seam in carrier.edges:
            assert cl._move_result(state, seam, 0, gated=True) == state


def test_the_sector_service_keeps_opposite_sectors_opposite():
    values = cl.sector_service_census()
    assert values["seams"] == values["seams_with_block_diagonal_terms"] == 30
    assert values["seams_acting_in_both_sectors"] == 30
    assert values["service_runs"] == 120
    assert values["opposite_sector_survival_deviation"] < 1e-12
    assert values["within_sector_motion_min"] > 1e-4


def test_the_service_frames_are_galois_conjugates_in_the_carrier_labels():
    vertices = cl._labelled_golden_vertices()
    carrier = icosahedral_carrier()
    for a, b in carrier.edges:
        squared = sum(((x - y) * (x - y) for x, y in zip(vertices[a], vertices[b])), start=Surd5(0))
        assert squared == 4
    conjugate = [[c.conjugate() for c in vector] for vector in vertices]
    lengths = {sum((c * c for c in vector), start=Surd5(0)) for vector in conjugate}
    assert len(lengths) == 1 and next(iter(lengths)).b != 0


def test_the_bare_hopping_first_read_reproduces_the_published_table(monkeypatch):
    values = cl.null_hopping_census()
    monkeypatch.setitem(values["kappa_0"], "exact_enclosure", 0.0)
    monkeypatch.setitem(values["kappa_8"], "published_within_rounding", False)
    values = cl.null_hopping_census()
    zero, eight = values["kappa_0"], values["kappa_8"]
    assert f"{zero['exact_enclosure']:.12f}" == cl.BARE_HOPPING_PUBLISHED[0]
    assert f"{eight['exact_enclosure']:.12f}" == cl.BARE_HOPPING_PUBLISHED[8]
    for read in (zero, eight):
        assert read["published_within_rounding"] is True
        assert read["enclosure_radius"] < 1e-25
        assert read["float_route"] == pytest.approx(read["exact_enclosure"], abs=1e-12)
    assert by_key()["bare-hopping-first-read"].run().passed is True


def test_the_first_read_curve_starts_on_the_seam_and_meets_the_certified_value():
    times = (0.0, 0.5, 1.0, 2.0, 3.5)
    curve = cl.bare_hopping_read_curve(times)
    assert curve[0] == pytest.approx(0.0, abs=1e-12)  # the pair starts on one seam
    assert all(-1e-12 <= value <= 1.0 for value in curve)
    certified = cl.null_hopping_census()
    assert curve[2] == pytest.approx(certified["kappa_0"]["exact_enclosure"], abs=1e-12)
    assert curve[2] == certified["kappa_0"]["float_route"]
    (reference,) = cl.bare_hopping_read_curve((1.0,), kappa=8)
    assert reference == pytest.approx(certified["kappa_8"]["exact_enclosure"], abs=1e-12)
    # The agreement energy holds the pair together at every sampled time.
    assert max(cl.bare_hopping_read_curve(times, kappa=8)) < 0.02 < min(curve[1:])


def test_the_pair_spectrum_leaves_the_golden_field():
    values = cl.null_hopping_census()
    assert values["charpoly_degree"] == values["pair_states"] == 66
    assert values["factor_nullities_match"] is True
    assert values["quadratic_discriminants"] == (20, 48, 40, 8)
    assert values["golden_quadratic_factors"] == 1
    assert values["cubic_rational_roots"] == 0
    assert values["factor_root_float_error"] < 1e-9


def test_the_certified_enclosure_shrinks_with_more_terms():
    coarse = cl._certified_first_read(0, 30)
    fine = cl._certified_first_read(0, 70)
    assert fine["error_bound"] < coarse["error_bound"]
    assert abs(fine["separated"] - coarse["separated"]) <= coarse["error_bound"] + fine["error_bound"]
    assert fine["norm_bound"] == 10


def test_the_cage_flat_band_gives_the_clock_frequency():
    values = cl.cage_flat_band_census()
    assert (values["seams"], values["wedges"]) == (30, 120)
    assert values["line_graph_identity"] is True
    assert values["rings"] == values["rings_that_are_face_diamonds"] == 30
    assert values["ring_profiles_without_port_load"] == values["ring_profiles_at_ten"] == 30
    assert values["ring_profile_rank"] == values["unsigned_incidence_nullity"] == 18
    assert values["seam_gram_multiplicities"] == {"0": 1, "5 - 1 sqrt 5": 3, "6": 5, "5 + 1 sqrt 5": 3, "10": 18}
    assert (values["flat_level_squared"], values["clock_frequency_squared"]) == ("6", "24")
    assert values["clock_frequency"] == pytest.approx(2 * math.sqrt(6), abs=1e-15)
    assert values["float_clock_frequency"] == pytest.approx(values["clock_frequency"], abs=1e-12)
    assert values["float_levels_carried"] == (-2.449489742783, 2.449489742783)
    assert values["published_matches_to_its_digits"] is True


def test_the_cage_seam_levels_are_the_laplacian_spectrum_and_the_flat_band():
    rows = cl.cage_seam_levels()
    assert [(mu, level, count) for mu, level, count in rows] == [
        (Surd5(0), Surd5(1), 1),
        (Surd5(5, -1), Surd5(Fraction(7, 2), Fraction(-1, 2)), 3),
        (Surd5(6), Surd5(4), 5),
        (Surd5(5, 1), Surd5(Fraction(7, 2), Fraction(1, 2)), 3),
        (Surd5(10), Surd5(6), 18),
    ]
    assert sum(count for _, _, count in rows) == 30
    census = cl.cage_flat_band_census()
    assert str(rows[-1][1]) == census["flat_level_squared"]
    assert rows[-1][2] == census["ring_profile_rank"]
    assert cl.cage_seam_levels(Fraction(2), Fraction(1))[-1][1] == Surd5(12)


def test_the_comparison_green_numbers_are_the_centred_gaussian_covariance():
    values = cl.comparison_green_census()
    assert values["routes_agree"] is True
    assert values["single_value_per_distance"] is True
    assert values["green_by_distance"] == {0: "7/36", 1: "1/90", 2: "-7/180", 3: "-1/18"}
    assert values["coulomb_form_holds"] is True
    assert values["distance_shells"] == (1, 5, 5, 1)
    assert values["cut_multiplicities"] == (5, 10, 5)
    assert values["antipodal_cut_fluxes"] == ("1", "1", "1")
    assert values["resistances_by_distance"] == ("11/30", "7/15", "1/2")


def test_the_exact_rank_helpers_agree_on_a_singular_matrix():
    matrix = [[1, 2, 3], [2, 4, 6], [1, 0, 1]]
    assert cl._integer_rank(matrix) == 2
    assert cl._rank([[Fraction(x) for x in row] for row in matrix]) == 2
    assert cl._integer_rank([]) == 0 and cl._rank([]) == 0


@pytest.mark.parametrize(
    "key",
    [
        "comparison-native-kernel",
        "contrast-write-classical-reduction",
        "free-exchange-load-energy",
        "exchange-laplacian-roles",
        "commuting-moves-obstruction",
        "sector-service-freeze",
        "bare-hopping-first-read",
        "cage-flat-band-clock",
        "comparison-green-coulomb",
    ],
)
def test_candidate_law_probes_pass(key):
    result = by_key()[key].run()
    assert result.passed is True
    assert result.values


def test_candidate_law_probe_statuses():
    statuses = {
        key: (by_key()[key].kind, by_key()[key].pair, by_key()[key].status)
        for key in (
            "comparison-native-kernel", "contrast-write-classical-reduction", "free-exchange-load-energy",
            "exchange-laplacian-roles", "commuting-moves-obstruction", "sector-service-freeze",
            "bare-hopping-first-read", "cage-flat-band-clock", "comparison-green-coulomb",
        )
    }
    assert statuses == {
        "comparison-native-kernel": ("isomorphism", "oph-fep", "exact-on-domain"),
        "contrast-write-classical-reduction": ("isomorphism", "oph-fep", "exact-on-domain"),
        "free-exchange-load-energy": ("disagreement", "oph-fep", "obstructed"),
        "exchange-laplacian-roles": ("complementarity", "three-way", "exact"),
        "commuting-moves-obstruction": ("disagreement", "oph-fep", "obstructed"),
        "sector-service-freeze": ("disagreement", "oph-fep", "obstructed"),
        "bare-hopping-first-read": ("isomorphism", "synergetics-oph", "exact"),
        "cage-flat-band-clock": ("isomorphism", "three-way", "exact"),
        "comparison-green-coulomb": ("isomorphism", "oph-fep", "exact"),
    }


def test_run_all_lists_every_census():
    assert set(cl.run_all()) == {
        "comparison_native_kernel", "contrast_write", "free_exchange", "exchange_roles",
        "commuting_moves", "sector_service", "null_hopping", "cage_flat_band", "comparison_green",
    }
