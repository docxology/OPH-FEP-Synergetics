from fractions import Fraction
from itertools import product

from oph_fep_synergetics.core.reciprocal_observers import (
    _bridge_trace,
    _exchange,
    bridge_census,
    journal_census,
    reader_census,
)


def test_diamond_preserves_previous_versions_and_native_side_order():
    ports = ((1, 2), (0, 3), (0, 3), (2, 1), ())
    for order in (tuple(range(5)), (4, 2, 1, 0, 3)):
        journals = _exchange(ports, order)
        root = journals[3]
        assert [set(row) for row in root] == [{3}, {1, 2, 3}, {0, 1, 2, 3}, {0, 1, 2, 3}]
        assert root[2][0] == (0, 2, 0)   # Supplier 2 occupies side zero at home 3.
        assert root[1][1] == (1, 1, 1)
        assert root[1][2] == (2, 1, 0)
        assert journals[4] == [{4: (1, 0, None)}, {4: (1, 0, None)}]


def test_journals_match_graph_metric_and_dispatch_orders():
    values = journal_census()
    assert values["level0_origin_counts"] == (1, 4, 10, 16, 19, 20, 20)
    assert values["level0_homes"] == 20
    assert values["level1_homes"] == 80
    assert values["level0_min_seal"] == values["level0_seal"] == 6
    assert values["level1_min_seal"] == values["level1_seal"] == 12
    assert values["bfs_defects"] == values["schedule_defects"] == 0
    assert values["isolated_records"] == values["isolated_seal"] == 1
    assert values["connected_records"] == 4
    assert values["diamond_tie_side"] == 0
    assert values["tied_goldberg_pairs"] == 2320
    assert values["versions_checked"] == 20 * 7 + 80 * 13 + 4 * 4 + 2


def test_detector_probabilities_risks_and_posterior_from_equal_amplitudes():
    values = reader_census()
    # Squared basis amplitudes, equal mixing of basis preparations, and
    # squared overlap with the normalized coherent vector give these weights.
    half = Fraction(1, 2)
    assert values["link_coherent"] == values["link_dephased"] == half
    assert values["native_phase_hit"] == values["phase_coherent"] == 1
    assert values["single_basis_flip_hit"] == 0
    assert values["word_flux_changes"] == (0, 3)
    assert values["word_balance_changes"] == ((0, 0), (0, 0))
    assert values["phase_dephased"] == half
    assert values["link_risk"] == values["link_enumerated_risk"] == half
    assert values["phase_risk"] == values["phase_enumerated_risk"] == Fraction(1, 4)
    assert values["phase_threshold"] == Fraction(1, 3)
    curve = values["prior_curve"]
    assert [p for p, _, _ in curve] == [0, Fraction(1, 3), half, 1]
    # Compare each linear segment to an independent exhaustive decision rule.
    for left, right in zip(curve, curve[1:]):
        for weight in (Fraction(0), Fraction(1, 3), Fraction(1)):
            prior = (1 - weight) * left[0] + weight * right[0]
            for i, reader in enumerate(("link", "phase"), start=1):
                risks = []
                for choose_c_yes, choose_c_no in product((False, True), repeat=2):
                    c, d = values[f"{reader}_coherent"], values[f"{reader}_dephased"]
                    missed = (not choose_c_yes) * c + (not choose_c_no) * (1 - c)
                    false_alarm = choose_c_yes * d + choose_c_no * (1 - d)
                    risks.append(prior * missed + (1 - prior) * false_alarm)
                assert min(risks) == (1 - weight) * left[i] + weight * right[i]
    assert values["link_posterior_yes"] == half
    assert values["phase_posterior_yes"] == Fraction(2, 3)
    assert values["postprocessed_coherent"] == values["link_coherent"]
    assert values["postprocessed_dephased"] == values["link_dephased"]


def test_bridge_preparations_and_face_positive_control():
    values = bridge_census()
    assert values["steps"] == 4
    assert values["bridge_local_change"] == values["bridge_final_local_change"] == 1
    assert values["bridge_remote_change"] == values["recurrence_defect"] == 0
    assert values["same_face_first"] == Fraction(-1, 9)
    assert values["same_face_fourth"] == Fraction(-76, 243)
    assert _bridge_trace((0, 1), 2)[0] == [0, Fraction(-1, 9), Fraction(-7, 27)]
    assert _bridge_trace((7, 8), 2)[0] == [0, 0, 0]
