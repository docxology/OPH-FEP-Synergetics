"""OPH's federations rebuilt from the geodesic subdivision (core/federation.py)."""

from __future__ import annotations

from collections import Counter

import numpy as np
import pytest

from oph_fep_synergetics.analysis.registry import by_key
from oph_fep_synergetics.core import federation as fe
from oph_fep_synergetics.core import icosahedral_carrier
from oph_fep_synergetics.core.carrier import OPH_ORIENTED_FACES
from oph_fep_synergetics.geometry.subdivision import geodesic_subdivision_counts


def test_level_zero_is_the_carriers_own_triangulation():
    vertices, faces = fe.triangulation(0)
    assert vertices == 12
    assert faces == OPH_ORIENTED_FACES


@pytest.mark.parametrize("level", [0, 1, 2])
def test_refinement_counts_match_the_geodesic_closed_forms(level):
    vertices, faces = fe.triangulation(level)
    counts = geodesic_subdivision_counts(2**level)
    assert (vertices, len(faces)) == (counts["vertices"], counts["faces"])


def test_a_negative_level_is_rejected():
    with pytest.raises(ValueError):
        fe.triangulation(-1)


@pytest.mark.parametrize("level", [0, 1, 2])
def test_the_drawn_points_realise_the_triangulation_on_the_sphere(level):
    vertices, faces = fe.triangulation(level)
    points = np.array(fe.triangulation_points(level))
    assert points.shape == (vertices, 3)
    assert np.allclose(np.linalg.norm(points, axis=1), 1.0)
    sides = {
        tuple(sorted(pair))
        for face in faces
        for pair in ((face[0], face[1]), (face[1], face[2]), (face[2], face[0]))
    }
    lengths = [float(np.linalg.norm(points[a] - points[b])) for a, b in sides]
    others = [
        float(np.linalg.norm(points[a] - points[b]))
        for a in range(vertices)
        for b in range(a + 1, vertices)
        if (a, b) not in sides
    ]
    # Every side of the triangulation is shorter than every non-side chord.
    assert max(lengths) < min(others)
    # Every face turns the same way on the sphere, as the labels' orientation requires.
    turns = {
        bool(np.dot(np.cross(b - a, c - a), a + b + c) > 0)
        for a, b, c in (points[list(face)] for face in faces)
    }
    assert len(turns) == 1


@pytest.mark.parametrize("level", [0, 1, 2])
def test_goldberg_faces_are_closed_cycles_of_the_cell_graph(level):
    boundaries = fe.goldberg_faces(level)
    neighbours = [{other for _, other in row} for row in fe.cell_graph(level)]
    for boundary in boundaries:
        assert len(set(boundary)) == len(boundary)
        assert all(boundary[k - 1] in neighbours[cell] for k, cell in enumerate(boundary))
    # Each cell, a triangle, lies on three Goldberg faces.
    assert Counter(cell for boundary in boundaries for cell in boundary) == Counter(
        {cell: 3 for cell in range(len(neighbours))}
    )
    sizes = Counter(len(boundary) for boundary in boundaries)
    assert dict(sizes) == fe.geodesic_dual_census()["levels"][level]["goldberg_face_sizes"]


def test_every_cell_has_three_distinct_neighbours():
    for level in fe.LEVELS:
        for row in fe.cell_graph(level):
            assert [side for side, _ in row] == [0, 1, 2]
            assert len({other for _, other in row}) == 3


@pytest.mark.parametrize("rule", sorted(fe.GATEWAY_RULES))
def test_both_gateway_rules_meet_ophs_local_hypotheses(rule):
    census = fe.federation_census(fe.federation(0, rule))
    assert census == {
        "cells": 20,
        "ports": 240,
        "seams": 630,
        "external_seams": 30,
        "degrees": {5: 180, 6: 60},
        "port_degrees_five_or_six": True,
        "every_cell_complete": True,
        "external_seams_form_a_matching": True,
        "external_ports_per_cell": [3],
        "common_neighbours_of_internal_seam_ends": [2],
        "common_neighbours_of_external_seam_ends": [0],
        "most_common_neighbours_of_a_nonadjacent_pair": 2,
        "faces": 400,
    }


def test_the_census_of_all_levels_scales_with_the_cells():
    rows = fe.federation_levels_census()
    for level, row in rows.items():
        cells = 20 * 4**level
        assert row["cells"] == cells
        assert row["ports"] == 12 * cells
        assert row["seams"] == 30 * cells + 3 * cells // 2
        assert row["degrees"] == {5: 9 * cells, 6: 3 * cells}
        assert row["faces"] == 20 * cells


def test_an_unknown_gateway_rule_is_rejected():
    with pytest.raises(KeyError):
        fe.federation(0, "no-such-rule")


def test_the_cell_graph_is_the_goldberg_dual():
    rows = fe.geodesic_dual_census()["levels"]
    assert [rows[level]["cells"] for level in fe.LEVELS] == [20, 80, 320]
    assert [rows[level]["goldberg_face_sizes"] for level in fe.LEVELS] == [
        {5: 12},
        {5: 12, 6: 30},
        {5: 12, 6: 150},
    ]
    assert all(rows[level]["closed_forms_agree"] for level in fe.LEVELS)
    assert [rows[level]["ivm_shell_count"] for level in fe.LEVELS] == [12, 42, 162]
    assert [rows[level]["cell_graph_automorphisms"] for level in fe.LEVELS] == [120, 120, 120]
    assert [rows[level]["triangulation_automorphisms"] for level in fe.LEVELS] == [120, 120, 120]


def test_automorphisms_of_the_carrier_are_its_icosahedral_group():
    carrier = icosahedral_carrier()
    neighbours = [set(carrier.neighbours(port)) for port in range(12)]
    group = fe.automorphisms(neighbours)
    assert len(group) == 120
    assert tuple(range(12)) in group


def test_automorphisms_reject_a_disconnected_graph():
    with pytest.raises(ValueError):
        fe.automorphisms([{1}, {0}, {3}, {2}])


def test_dual_tree_numbers_coincide(monkeypatch):
    census = fe.federation_tree_census()
    monkeypatch.setitem(census["exact"][0], "cell_graph", 0)
    census = fe.federation_tree_census()
    assert census["exact"][0]["cell_graph"] == census["exact"][0]["triangulation"] == 5184000
    assert census["carrier_tree_number"] == 5184000
    assert census["exact"][1]["cell_graph"] == census["exact"][1]["triangulation"]
    assert census["level_two_float_log_difference"] < 1e-9


def test_spanning_tree_number_of_small_graphs():
    triangle = [{1, 2}, {0, 2}, {0, 1}]
    assert fe.spanning_tree_number(triangle) == 3
    square = [{1, 3}, {0, 2}, {1, 3}, {0, 2}]
    assert fe.spanning_tree_number(square) == 4


@pytest.mark.parametrize("rule", sorted(fe.GATEWAY_RULES))
def test_a_cells_blanket_is_its_three_partner_ports(rule, monkeypatch):
    values = fe.cell_blanket_census(0, rule)
    monkeypatch.setitem(values["cell_blanket_sizes"], 3, 0)
    values = fe.cell_blanket_census(0, rule)
    assert values["cell_blanket_sizes"] == {3: 20}
    assert values["cells_whose_blanket_lies_in_their_three_neighbours"] == 20
    assert values["interior_blanket_sizes"] == {3: 20}
    assert values["cells_whose_interior_is_screened_by_own_gateways"] == 20
    assert values["conditional_cross_covariance_max"] < 1e-10


def test_gateway_rules_change_the_port_tree_number(monkeypatch):
    values = fe.gateway_labelling_census(0)
    monkeypatch.setitem(values["spread"], "kron_conductance", "0")
    values = fe.gateway_labelling_census(0)
    assert values["censuses_identical"] is True
    assert values["contracted_cell_graphs_identical"] is True
    assert values["tree_numbers_differ"] is True
    assert values["spread"]["tree_number"] != values["face"]["tree_number"]
    assert values["spread"]["kron_conductance"] == "10/7"
    assert values["face"]["kron_conductance"] == "20/11"
    assert max(values[rule]["float_log_relative_error"] for rule in fe.GATEWAY_RULES) < 1e-12


def test_the_schur_route_agrees_with_direct_elimination_on_a_small_board():
    board = fe.federation(0, "spread")
    neighbours = board.neighbours()
    # Ground a non-gateway corner of the port graph directly; the count must not depend on the ground.
    assert fe._schur_tree_number(board) == fe.spanning_tree_number(neighbours)


def test_kron_reduction_of_a_cell_reproduces_the_effective_resistances():
    from fractions import Fraction

    spread, _ = fe._kron_reduction(fe.GATEWAY_RULES["spread"])
    face, _ = fe._kron_reduction(fe.GATEWAY_RULES["face"])
    # For three equal conductances c, the two-terminal resistance is 2 / (3 c).
    assert Fraction(2, 3) / -spread[0][1] == Fraction(7, 15)
    assert Fraction(2, 3) / -face[0][1] == Fraction(11, 30)


def test_no_federation_seam_set_is_one_orbit(monkeypatch):
    values = fe.seam_orbit_census()
    monkeypatch.setitem(values["seam_classes"]["spread"], "external 6-6 common 0", 0)
    values = fe.seam_orbit_census()
    assert values["seam_classes"]["spread"]["external 6-6 common 0"] == 30
    assert values["external_never_meets_internal_class"] is True
    assert values["triangles_separate_external_seams"] is True
    assert values["cell_link_orbits"] == {0: (30,), 1: (60, 60), 2: (60, 60, 60, 60, 120, 120)}


@pytest.mark.parametrize(
    "key",
    [
        "federation-geodesic-dual",
        "federation-cell-blanket",
        "federation-dual-tree-number",
        "gateway-labelling-obstruction",
        "federation-seam-orbits",
    ],
)
def test_federation_probes_pass(key):
    result = by_key()[key].run()
    assert result.passed is True
    assert result.values


def test_federation_probe_values(monkeypatch):
    level_zero = fe.geodesic_dual_census()["levels"][0]
    monkeypatch.setitem(level_zero["goldberg_face_sizes"], 5, 0)
    cell_degrees = level_zero["cell_degrees"]
    cell_degrees.append(4)
    try:
        result = by_key()["federation-geodesic-dual"].run()
    finally:
        cell_degrees.pop()
    assert result.passed is True
    dual = result.values
    assert dual["pentagons"] == (12, 12, 12)
    assert dual["cell_degrees"] == ((3,), (3,), (3,))
    assert dual["seams"] == (630, 2520, 10080)
    assert dual["oph_hypotheses_hold"] == (True, True, True)
    blanket = by_key()["federation-cell-blanket"].run().values
    assert blanket["runs"] == ("level 0 spread", "level 0 face", "level 1 spread")
    gateway = by_key()["gateway-labelling-obstruction"].run().values
    assert gateway["tree_ratio"] == "1196683881290399744/550329031716248441"
    assert gateway["interior_minors"] == (846720, 522720)
