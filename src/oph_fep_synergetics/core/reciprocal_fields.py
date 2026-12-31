"""Finite field transport on oriented faces and native heat transport on FCC sites."""

from __future__ import annotations

from fractions import Fraction
from itertools import combinations
from math import lcm, log

import numpy as np

from ..geometry.exact import convex_facets, ivm_solid_vertices
from .federation import goldberg_faces
from .free_energy import gaussian_kl
from .repair import native_event


def _incidences(faces: tuple[tuple[int, ...], ...]) -> tuple[np.ndarray, ...]:
    """Outward divergence D, oriented boundary C, and owner-corner counts T."""
    loops = [list(zip(face, face[1:] + face[:1])) for face in faces]
    edges = sorted({tuple(sorted(pair)) for loop in loops for pair in loop})
    edge_index = {edge: i for i, edge in enumerate(edges)}
    n_vertices = 1 + max(max(face) for face in faces)
    divergence = np.zeros((n_vertices, len(edges)), dtype=int)
    boundary = np.zeros((len(edges), len(faces)), dtype=int)
    corners = np.zeros((n_vertices, len(faces)), dtype=int)
    for i, (a, b) in enumerate(edges):
        divergence[a, i], divergence[b, i] = 1, -1
    for j, loop in enumerate(loops):
        for a, b in loop:
            i = edge_index[min(a, b), max(a, b)]
            boundary[i, j] += 1 if a < b else -1
            corners[a, j] += 1
    return divergence, boundary, corners


def _chart_check(level: int) -> dict:
    """Check every matrix entry at h=1/3 using integer-scaled operators."""
    divergence, boundary, corners = _incidences(goldberg_faces(level))
    degrees = corners.sum(axis=0)
    seams, faces = boundary.shape
    edge_eye, face_eye = np.eye(seams, dtype=int), np.eye(faces, dtype=int)

    # Face area is degree / 6. At h=1/3 the lower shear coefficient is 2 / degree.
    scale = lcm(3, *map(int, degrees))
    scaled_lower = -(2 * scale // degrees)[:, None] * boundary.T
    scaled_upper = (scale // 3) * boundary
    step = np.block(
        [
            [scale**2 * edge_eye + scaled_upper @ scaled_lower, scale * scaled_upper],
            [scale * scaled_lower, scale**2 * face_eye],
        ]
    )
    # Six times the symmetric precision of the conserved quadratic form.
    precision = np.block([[6 * edge_eye, -boundary], [-boundary.T, np.diag(degrees)]])
    geometry_defect = 3 * np.diag(degrees) - 2 * boundary.T @ boundary - corners.T @ corners
    precision_defect = step.T @ precision @ step - scale**4 * precision
    div_readout = np.column_stack((divergence, np.zeros((len(divergence), faces), dtype=int)))

    # Independent inference route: push forward an actual mean and covariance
    # and evaluate both general Gaussian KLs. The reference is centred.
    q = precision / 6
    transition = step / scale**2
    root = np.linalg.solve(np.linalg.cholesky(q).T, np.eye(len(q)))
    covariance = root @ root.T
    pushed_root = transition @ root
    pushed_covariance = pushed_root @ pushed_root.T
    displaced = np.eye(1, len(q))[0]
    centre = np.zeros(len(q))
    kl_before = gaussian_kl(displaced, covariance, centre, covariance)
    kl_after = gaussian_kl(transition @ displaced, pushed_covariance, centre, covariance)
    exact_kl = Fraction(int(precision[0, 0]), 12)
    return {
        "geometry_identity": not np.any(geometry_defect),
        "divergence_preserved": bool(np.array_equal(div_readout @ step, scale**2 * div_readout)),
        "precision_preserved": not np.any(precision_defect),
        "gaussian_covariance_preserved": bool(
            np.allclose(pushed_covariance, covariance, rtol=0, atol=1e-12)
        ),
        "gaussian_kl_preserved": max(abs(kl_before - exact_kl), abs(kl_after - exact_kl)) < 1e-11,
        "displaced_kl": exact_kl,
        "faces": faces,
    }


def reciprocal_field_census() -> dict:
    """Check the modified field energy and its Gaussian on two trivalent surfaces.

    The corner Gram identity bounds the largest generalized face eigenvalue by
    nine. Completing the square in the energy then gives positive precision for
    |h| < 2/3. The calculations here use the declared step h=1/3.
    """
    base, refined = _chart_check(0), _chart_check(1)
    flags = (
        "geometry_identity",
        "divergence_preserved",
        "precision_preserved",
        "gaussian_covariance_preserved",
        "gaussian_kl_preserved",
    )
    return {
        **{key: bool(base[key] and refined[key]) for key in flags},
        "displaced_kl": base["displaced_kl"],
        "face_counts": (base["faces"], refined["faces"]),
        "step": Fraction(1, 3),
    }


def cuboctahedral_field_control() -> dict:
    """Extract the exact two-dimensional update on the alternating face mode."""
    vertices = ivm_solid_vertices()["cuboctahedron"]
    _, boundary, corners = _incidences(convex_facets(vertices))
    degrees = corners.sum(axis=0)
    alternating = np.where(degrees == 3, 1, -1)
    electric_mode = boundary @ alternating
    weighted_laplacian = boundary.T @ electric_mode
    # Extract the eigenvalue from one nonzero coordinate and verify every face.
    eigenvalue = Fraction(int(6 * weighted_laplacian[0]), int(degrees[0] * alternating[0]))
    if not np.array_equal(6 * weighted_laplacian, eigenvalue * degrees * alternating):
        raise ArithmeticError("the face pattern is not a generalized eigenvector")

    step = Fraction(3, 5)
    # In coordinates (E = x C v, B = y v), apply the magnetic shear first.
    modal = ((1 - step**2 * eigenvalue, step), (-step * eigenvalue, Fraction(1)))
    trace = modal[0][0] + modal[1][1]
    determinant = modal[0][0] * modal[1][1] - modal[0][1] * modal[1][0]
    return {
        "alternating_eigenvalue": eigenvalue,
        "step": step,
        "mode_trace": trace,
        "mode_determinant": determinant,
        "growing_mode": determinant == 1 and abs(trace) > 2,
        "triangle_faces": int(np.sum(degrees == 3)),
        "square_faces": int(np.sum(degrees == 4)),
        "registered_step_trace": 2 - Fraction(1, 3) ** 2 * eigenvalue,
    }


def _fcc_comparison(points: tuple) -> dict:
    """Compare the complete transition matrices on a ball or its outer shell."""
    distances = {
        (i, j): sum((a - b) ** 2 for a, b in zip(points[i], points[j]))
        for i, j in combinations(range(len(points)), 2)
    }
    shortest = min(distances.values())
    edges = [pair for pair, distance in distances.items() if distance == shortest]
    adjacency = np.zeros((len(points), len(points)), dtype=int)
    for i, j in edges:
        adjacency[i, j] = adjacency[j, i] = 1
    degrees = adjacency.sum(axis=0)
    offers = 2 * len(edges)
    alpha = Fraction(int(max(degrees)), offers)
    eye = np.eye(len(points), dtype=int)

    # Columns are starting sites. Count the actual fair-coin endpoint writes.
    counts = np.zeros_like(adjacency)
    for start in range(len(points)):
        for i, j in edges:
            for coin in (0, 1):
                if start in (i, j):
                    at_i, at_j = native_event(int(start == i), int(start == j), coin)
                    counts[i, start] += at_i
                    counts[j, start] += at_j
                else:
                    counts[start, start] += 1
    conservative_counts = offers * eye - np.diag(degrees) + adjacency
    symmetric = (1 - float(alpha)) * eye + float(alpha) * (
        adjacency / np.sqrt(np.outer(degrees, degrees))
    )
    distribution = counts[:, 0] / offers
    relative_entropy = sum(p * log(len(points) * p) for p in distribution if p)
    return {
        "sites": len(points),
        "seams": len(edges),
        "alpha": alpha,
        "native_matches_conservative": bool(np.array_equal(counts, conservative_counts)),
        "uniform_stationary": bool(np.all(counts.sum(axis=1) == offers)),
        "native_mass": Fraction(int(counts[:, 0].sum()), offers),
        "symmetric_mass": float(symmetric[:, 0].sum()),
        "symmetric_matches_native": bool(
            np.allclose(symmetric, counts / offers, rtol=0, atol=1e-15)
        ),
        "centre_retention": Fraction(int(counts[0, 0]), offers),
        "kl_to_uniform_decreased": bool(relative_entropy < log(len(points))),
        "degrees": tuple(sorted(set(map(int, degrees)))),
    }


def fcc_heat_census() -> dict:
    """Compare one-marker native repair and both QuadMath heat operators.

    The ball includes the central site and all twelve nearest FCC sites. The
    regular control uses only those twelve outer sites with its own coupling.
    """
    shell = ivm_solid_vertices()["cuboctahedron"]
    ball = _fcc_comparison(((0, 0, 0),) + shell)
    control = _fcc_comparison(shell)
    return {
        **ball,
        "regular_control_matches": control["native_matches_conservative"]
        and control["symmetric_matches_native"],
        "regular_alpha": control["alpha"],
    }
