"""SC2: spectral and probabilistic invariants of the carrier's Laplacian."""

from __future__ import annotations

from fractions import Fraction

import numpy as np
import pytest

from oph_fep_synergetics.analysis.registry import by_key
from oph_fep_synergetics.core import (
    blanket_sizes,
    gmrf_precision,
    icosahedral_carrier,
    independence_matches_graph,
    independence_pattern,
    laplacian_determinant,
    laplacian_matrix,
    marginal_variance,
    markov_blanket,
    pairwise_precision,
    proper_precision,
    reciprocal_spectrum_sum,
    reduced_laplacian_determinant,
    spanning_tree_number,
    spanning_tree_number_of_adjacency,
    tree_number_from_spectrum,
)
from oph_fep_synergetics.core import carrier as carrier_module
from oph_fep_synergetics.geometry import cuboctahedron_adjacency


def test_spanning_tree_number_is_exact():
    assert spanning_tree_number() == 5184000


def test_reduced_laplacian_determinant_is_the_tree_number():
    assert reduced_laplacian_determinant() == 5184000


def test_tree_number_from_spectrum_matches_the_exact_count():
    assert tree_number_from_spectrum() == pytest.approx(5184000, rel=1e-6)
    values = by_key()["tree-number"].run().values
    assert values["closed_form_spectral_product_matches_count"] is True
    assert values["grounded_gaussian_log_integrals_agree"] is True


def test_reciprocal_spectrum_sum_is_seven_thirds():
    assert reciprocal_spectrum_sum() == Fraction(7, 3)


def test_marginal_variance_is_seven_thirty_sixths():
    assert marginal_variance() == Fraction(7, 36)


def test_marginal_variance_matches_the_pseudoinverse():
    carrier = icosahedral_carrier()
    pseudoinverse = np.linalg.pinv(carrier.laplacian())
    assert float(marginal_variance()) == pytest.approx(float(pseudoinverse[0][0]), abs=1e-9)
    assert float(np.trace(pseudoinverse)) == pytest.approx(7.0 / 3.0, abs=1e-9)


def test_gmrf_precision_is_the_carrier_laplacian():
    carrier = icosahedral_carrier()
    assert np.allclose(gmrf_precision(carrier), carrier.laplacian())


def test_proper_precision_shifts_only_the_diagonal():
    carrier = icosahedral_carrier()
    laplacian = carrier.laplacian()
    precision = proper_precision(carrier)
    assert np.allclose(precision, laplacian + (1.0 / 12.0) * np.eye(12), atol=1e-12)
    off_diagonal = ~np.eye(12, dtype=bool)
    assert np.allclose(precision[off_diagonal], laplacian[off_diagonal], atol=1e-12)
    assert np.all(np.linalg.eigvalsh(precision) > 0.0)


def test_independence_matches_the_proper_gaussian_graph():
    carrier = icosahedral_carrier()
    assert independence_matches_graph(carrier) is True
    assert (
        by_key()["gmrf-independence"].run().values["conditional_covariance_matches_seams"] is True
    )
    pair = (0, 3)
    assert pair[1] not in carrier.neighbours(pair[0])
    others = tuple(port for port in range(carrier.port_count) if port not in pair)

    def conditioned_pair(covariance):
        cross = covariance[np.ix_(pair, others)]
        conditioned = covariance[np.ix_(others, others)]
        return covariance[np.ix_(pair, pair)] - cross @ np.linalg.solve(conditioned, cross.T)

    proper = conditioned_pair(np.linalg.inv(proper_precision(carrier)))
    centered = conditioned_pair(np.linalg.pinv(carrier.laplacian()))
    assert proper[0, 1] == pytest.approx(0.0, abs=1e-12)
    # With the other ports fixed, centering fixes the sum of this pair.
    assert centered[0, 0] > 0.0
    assert centered[0, 1] == pytest.approx(-centered[0, 0], abs=1e-12)


def test_independence_pattern_is_symmetric_with_sixty_seams():
    pattern = independence_pattern()
    assert len(pattern) == 12
    assert all(len(row) == 12 for row in pattern)
    assert all(pattern[i][j] == pattern[j][i] for i in range(12) for j in range(12))
    assert all(pattern[i][i] is False for i in range(12))
    ordered = sum(1 for i in range(12) for j in range(12) if i != j and pattern[i][j])
    assert ordered == 60


def test_pairwise_precision_is_minus_one_on_every_seam():
    precision = pairwise_precision()
    assert len(precision) == 60
    assert all(value == -1 for value in precision.values())


def test_blanket_sizes_are_five_everywhere():
    assert blanket_sizes() == (5,) * 12


def test_markov_blanket_is_the_neighbourhood():
    carrier = icosahedral_carrier()
    for port in range(12):
        assert markov_blanket(carrier, port) == tuple(carrier.neighbours(port))


def test_carrier_module_is_ophs_labelled_carrier():
    carrier = icosahedral_carrier()
    assert [carrier.neighbours(port) for port in range(12)] == list(carrier_module.OPH_NEIGHBOURS)


def test_laplacian_determinant_of_a_single_edge_is_one():
    laplacian = laplacian_matrix([[0, 1], [1, 0]])
    assert laplacian == [[1, -1], [-1, 1]]
    assert laplacian_determinant(laplacian) == 1


def test_laplacian_determinant_of_a_triangle_is_three():
    triangle = [[0, 1, 1], [1, 0, 1], [1, 1, 0]]
    assert laplacian_determinant(laplacian_matrix(triangle)) == 3


def test_laplacian_determinant_of_the_carrier_is_the_tree_number():
    carrier = icosahedral_carrier()
    adjacency = [[int(value) for value in row] for row in carrier.adjacency_matrix()]
    assert laplacian_determinant(laplacian_matrix(adjacency)) == 5184000
    assert laplacian_determinant(laplacian_matrix(adjacency)) == spanning_tree_number()


def test_spanning_tree_number_of_adjacency_of_the_carrier():
    carrier = icosahedral_carrier()
    adjacency = [[int(value) for value in row] for row in carrier.adjacency_matrix()]
    assert spanning_tree_number_of_adjacency(adjacency) == 5184000


def test_spanning_tree_number_of_adjacency_of_the_cuboctahedron():
    assert spanning_tree_number_of_adjacency(cuboctahedron_adjacency()) == 331776
    assert spanning_tree_number_of_adjacency(cuboctahedron_adjacency()) == 576**2
