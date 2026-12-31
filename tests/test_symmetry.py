"""SC2: the icosahedral symmetry group of the carrier and what it fixes."""

from __future__ import annotations

from collections import Counter
from fractions import Fraction

import numpy as np
import pytest

from oph_fep_synergetics.core import (
    automorphism_group_is_closed,
    carrier_automorphisms,
    descent_outcome_multiset,
    eigenspace_characters,
    eigenspace_irreducibility,
    icosahedral_carrier,
    law_equivariance,
    orbit_sizes,
    reflection_subgroup,
    rotation_subgroup,
)
from oph_fep_synergetics.core import carrier as carrier_module


@pytest.fixture
def relabelled_carrier():
    reference = icosahedral_carrier()
    new_labels = (1, 2, 0, *range(3, reference.port_count))
    old_labels = tuple(new_labels.index(port) for port in range(reference.port_count))
    carrier = carrier_module.IcosahedralCarrier(
        vertices=tuple(reference.vertices[port] for port in old_labels),
        edges=tuple(
            sorted(tuple(sorted(new_labels[port] for port in seam)) for seam in reference.edges)
        ),
        faces=tuple(
            sorted(tuple(sorted(new_labels[port] for port in face)) for face in reference.faces)
        ),
    )
    return carrier, new_labels, old_labels


def test_carrier_has_one_hundred_and_twenty_automorphisms():
    group = carrier_automorphisms()
    assert len(group) == 120
    assert len(set(group)) == 120


def test_every_automorphism_preserves_adjacency():
    neighbours = carrier_module.OPH_NEIGHBOURS
    for permutation in carrier_automorphisms():
        for port in range(12):
            assert sorted(permutation[j] for j in neighbours[port]) == list(
                neighbours[permutation[port]]
            )


def test_the_identity_is_an_automorphism():
    assert tuple(range(12)) in carrier_automorphisms()


def test_automorphism_search_rejects_a_truncated_limit():
    with pytest.raises(AssertionError):
        carrier_automorphisms(limit=5)


def test_automorphism_group_is_closed():
    assert automorphism_group_is_closed() is True


def test_rotations_and_reflections_halve_the_group():
    rotations = rotation_subgroup()
    reflections = reflection_subgroup()
    group = set(carrier_automorphisms())
    assert len(rotations) == 60
    assert len(reflections) == 60
    assert set(rotations).isdisjoint(reflections)
    assert set(rotations) | set(reflections) == group


def test_relabelled_orientation_classes_conjugate_the_oph_classes(relabelled_carrier):
    carrier, new_labels, old_labels = relabelled_carrier
    rotations = set(rotation_subgroup(carrier))
    reflections = set(reflection_subgroup(carrier))
    assert len(rotations) == len(reflections) == 60
    assert rotations.isdisjoint(reflections)
    assert rotations | reflections == set(carrier_automorphisms(carrier))
    for actual, source in ((rotations, rotation_subgroup()), (reflections, reflection_subgroup())):
        assert actual == {
            tuple(new_labels[permutation[port]] for port in old_labels) for permutation in source
        }


def test_composition_stays_inside_the_rotation_subgroup():
    rotations = set(rotation_subgroup())
    reflections = set(reflection_subgroup())
    size = 12
    for left in rotation_subgroup():
        for right in rotation_subgroup():
            assert tuple(left[right[i]] for i in range(size)) in rotations
    for left in reflection_subgroup():
        for right in reflection_subgroup():
            assert tuple(left[right[i]] for i in range(size)) in rotations
    assert len(rotations) == 60
    assert len(reflections) == 60


def test_orbit_sizes_are_one_on_ports_seams_and_faces():
    assert orbit_sizes() == {"ports": 1, "seams": 1, "faces": 1}


def test_eigenspaces_are_irreducible_under_the_group():
    report = eigenspace_irreducibility()
    assert len(report) == 4
    assert sorted(entry["dim"] for entry in report.values()) == [1, 3, 3, 5]
    for entry in report.values():
        assert entry["irreducible"] is True
        assert entry["orbit_rank"] == entry["dim"]
        if "min_orbit_rank" in entry:
            assert entry["min_orbit_rank"] <= entry["orbit_rank"]


def test_probe_budget_bounds_real_orbit_rank_calculations(monkeypatch):
    rank = np.linalg.matrix_rank
    laplacian = icosahedral_carrier().laplacian()
    calls = Counter()

    def measure(orbit, *args, **kwargs):
        # Identify the eigenspace independently via the Rayleigh quotient.
        vector = orbit[0]
        eigenvalue = float((vector @ laplacian @ vector) / (vector @ vector))
        calls[round(eigenvalue, 6)] += 1
        return rank(orbit, *args, **kwargs)

    monkeypatch.setattr(np.linalg, "matrix_rank", measure)
    # Three nontrivial eigenspaces have 27 available seeds each.
    for options, count in (({"probes": 1}, 1), ({}, 4), ({"probes": 100}, 27)):
        calls.clear()
        report = eigenspace_irreducibility(**options)
        assert calls == {2.763932: count, 6.0: count, 7.236068: count}
        assert sorted(item["orbit_rank"] for item in report.values()) == [1, 3, 3, 5]


def test_probe_budget_requires_a_positive_integer():
    for probes in (0, -1):
        with pytest.raises(ValueError, match="probes"):
            eigenspace_irreducibility(probes=probes)
    for probes in (True, 1.5):
        with pytest.raises(TypeError, match="probes"):
            eigenspace_irreducibility(probes=probes)


def test_eigenspace_characters_decide_irreducibility_exactly():
    report = eigenspace_characters()
    assert {key: entry["dim"] for key, entry in report["eigenspaces"].items()} == {
        "0": 1,
        "5 - 1 sqrt 5": 3,
        "6": 5,
        "5 + 1 sqrt 5": 3,
    }
    assert all(
        entry["character_norm"] == 1 and entry["irreducible"] is True
        for entry in report["eigenspaces"].values()
    )
    # Burnside: orbits on ordered port pairs are the four distance classes.
    assert report["permutation_character_norm"] == Fraction(4)
    assert report["irreducible_constituents"] == 4
    assert report["projector_traces_sum_to_ports"] is True
    assert report["characters_sum_to_permutation_character"] is True
    assert report["group_order"] == 120


def test_exact_and_floating_eigenspace_routes_agree():
    exact = eigenspace_characters()["eigenspaces"]
    floating = eigenspace_irreducibility()
    assert sorted(entry["dim"] for entry in exact.values()) == sorted(
        entry["dim"] for entry in floating.values()
    )
    assert all(entry["irreducible"] for entry in floating.values())


def test_the_character_route_refuses_a_graph_off_the_spectral_polynomial():
    carrier = icosahedral_carrier()
    damaged = carrier_module.IcosahedralCarrier(carrier.vertices, carrier.edges[1:], carrier.faces)
    with pytest.raises(AssertionError, match="spectral polynomial"):
        eigenspace_characters(damaged)


def test_the_geometric_carrier_has_the_same_characters():
    report = eigenspace_characters(carrier_module.geometric_carrier())
    assert sorted(entry["dim"] for entry in report["eigenspaces"].values()) == [1, 3, 3, 5]
    assert report["permutation_character_norm"] == 4


def test_the_native_law_is_equivariant():
    assert law_equivariance() == {
        "invariant": True,
        "configurations": 78,
        "group_order": 120,
        "orbits": 4,
        "distinct_outcome_multisets": 3,
        "witness": None,
    }


def test_outcome_census_is_invariant_under_carrier_relabelling(relabelled_carrier):
    carrier, _, old_labels = relabelled_carrier
    reference = icosahedral_carrier()
    assert carrier.edges != reference.edges
    for configuration in reference.shell_configurations(total=2):
        moved = tuple(configuration[port] for port in old_labels)
        assert descent_outcome_multiset(moved, carrier) == descent_outcome_multiset(
            configuration, reference
        )
    assert law_equivariance(carrier) == law_equivariance(reference)


def test_descent_outcome_multiset_covers_sixty_transitions():
    carrier = icosahedral_carrier()
    for configuration in carrier.shell_configurations(total=2):
        outcomes = descent_outcome_multiset(configuration)
        assert set(outcomes) == {"strict", "zero", "noop"}
        assert all(isinstance(value, int) and value >= 0 for value in outcomes.values())
        assert sum(outcomes.values()) == 60


def test_the_census_totals_seventy_eight_times_sixty():
    carrier = icosahedral_carrier()
    totals = {"strict": 0, "zero": 0, "noop": 0}
    for configuration in carrier.shell_configurations(total=2):
        for key, value in descent_outcome_multiset(configuration).items():
            totals[key] += value
    assert sum(totals.values()) == 78 * 60 == 4680
