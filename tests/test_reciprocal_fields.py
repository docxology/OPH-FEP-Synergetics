"""Exact controls for the finite field step, its Gaussian, and the FCC marker."""

from fractions import Fraction
from math import sqrt

import numpy as np
import pytest

from oph_fep_synergetics.core.federation import goldberg_faces
from oph_fep_synergetics.core.reciprocal_fields import (
    _incidences,
    cuboctahedral_field_control,
    fcc_heat_census,
    reciprocal_field_census,
)
from oph_fep_synergetics.geometry.exact import convex_facets, ivm_solid_vertices


def _loops(faces):
    """Build oriented cycles without using the operator implementation."""
    return [
        [((min(a, b), max(a, b)), 1 if a < b else -1) for a, b in zip(face, face[1:] + face[:1])]
        for face in faces
    ]


def _advance(loops, electric, magnetic, areas, h):
    magnetic = [
        b - h * sum(sign * electric[edge] for edge, sign in boundary) / area
        for b, area, boundary in zip(magnetic, areas, loops)
    ]
    electric = electric.copy()
    for b, boundary in zip(magnetic, loops):
        for edge, sign in boundary:
            electric[edge] += h * sign * b
    return electric, magnetic


def _energy(loops, electric, magnetic, areas, h):
    diagonal = sum(e**2 for e in electric.values()) + sum(a * b**2 for a, b in zip(areas, magnetic))
    cross = sum(
        b * sum(sign * electric[edge] for edge, sign in boundary)
        for b, boundary in zip(magnetic, loops)
    )
    return diagonal - h * cross


def test_mixed_area_quadratic_invariant_has_nonzero_cross_term():
    loops = _loops(goldberg_faces(1))
    areas = [Fraction(len(loop), 6) for loop in loops]
    assert set(areas) == {Fraction(5, 6), 1}
    # A sharp seam displacement gives exact nonzero KL to the invariant Gaussian.
    electric = {edge: Fraction(0) for loop in loops for edge, _ in loop}
    electric[loops[0][0][0]] = Fraction(1)
    magnetic = [Fraction(0)] * len(loops)
    h = Fraction(1, 3)
    new_e, new_b = _advance(loops, electric, magnetic, areas, h)
    assert _energy(loops, new_e, new_b, areas, h) / 2 == Fraction(1, 2)
    assert _energy(loops, new_e, new_b, areas, 0) != 1
    result = reciprocal_field_census()
    assert result["step"] == h
    assert result["face_counts"] == (12, 42)
    assert result["displaced_kl"] == Fraction(1, 2)
    assert all(
        result[name]
        for name in (
            "geometry_identity",
            "divergence_preserved",
            "precision_preserved",
            "gaussian_covariance_preserved",
            "gaussian_kl_preserved",
        )
    )


def test_actual_cuboctahedron_step_recovers_modal_trace_and_determinant():
    loops = _loops(convex_facets(ivm_solid_vertices()["cuboctahedron"]))
    magnetic_mode = [1 if len(loop) == 3 else -1 for loop in loops]
    areas = [Fraction(len(loop), 6) for loop in loops]
    electric_mode = {edge: 0 for loop in loops for edge, _ in loop}
    for b, loop in zip(magnetic_mode, loops):
        for edge, sign in loop:
            electric_mode[edge] += sign * b
    assert set(map(abs, electric_mode.values())) == {2}
    result = cuboctahedral_field_control()
    assert (result["triangle_faces"], result["square_faces"]) == (8, 6)
    assert result["alternating_eigenvalue"] == 12
    assert result["growing_mode"]
    for h, expected_trace in (
        (Fraction(3, 5), Fraction(-58, 25)),
        (Fraction(1, 3), Fraction(2, 3)),
    ):
        columns = []
        for e_start, b_start in ((1, 0), (0, 1)):
            new_e, new_b = _advance(
                loops,
                {s: e_start * e for s, e in electric_mode.items()},
                [b_start * b for b in magnetic_mode],
                areas,
                h,
            )
            e_values = {new_e[s] / e for s, e in electric_mode.items()}
            b_values = {v / b for v, b in zip(new_b, magnetic_mode)}
            assert len(e_values) == len(b_values) == 1
            columns.append((e_values.pop(), b_values.pop()))
        (a, c), (b, d) = columns
        assert a + d == expected_trace
        assert a * d - b * c == result["mode_determinant"] == 1
    assert result["mode_trace"] == Fraction(-58, 25)
    assert result["registered_step_trace"] == Fraction(2, 3)


def test_fcc_boundary_and_regular_control():
    result = fcc_heat_census()
    assert (result["sites"], result["seams"], result["degrees"]) == (13, 36, (5, 12))
    assert result["alpha"] == Fraction(1, 6)
    assert result["regular_alpha"] == Fraction(1, 12)
    assert result["native_matches_conservative"] and result["regular_control_matches"]
    assert result["uniform_stationary"] and result["kl_to_uniform_decreased"]
    assert result["native_mass"] == 1 and result["centre_retention"] == Fraction(5, 6)
    # Count neighbours directly from the cube's edge-midpoint coordinates.
    hull = np.array([p for p in np.ndindex((3, 3, 3)) if sum(abs(v - 1) for v in p) == 2]) - 1
    assert len(hull) == 12
    ring_degree = sum(np.sum((p - hull[0]) ** 2) == 2 for p in hull)
    assert ring_degree == 4
    outflow = len(hull) * float(result["alpha"]) / sqrt(len(hull) * (1 + ring_degree))
    assert outflow == pytest.approx(1 / sqrt(15))
    assert result["symmetric_mass"] == pytest.approx(float(result["centre_retention"]) + outflow)
    assert not result["symmetric_matches_native"]


def test_merged_face_counts_each_corner_and_cancels_reversed_seams():
    # A closed walk can revisit one owner and traverse the joining seam both ways.
    divergence, boundary, corners = _incidences(((0, 1, 2, 0, 3, 4, 5, 3),))
    assert tuple(corners[:, 0]) == (2, 1, 1, 2, 1, 1)
    assert sorted(map(abs, boundary[:, 0])) == [0, 1, 1, 1, 1, 1, 1]
    assert not np.any(divergence @ boundary)
