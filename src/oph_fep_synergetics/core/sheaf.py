"""Cellular sheaves over a finite graph.

A cellular sheaf assigns a real vector space (a stalk) to every node and a
linear restriction map to every edge endpoint.  A global section is an
assignment on which every edge's two restrictions agree.  The sheaf Laplacian
``L = delta^T delta`` turns agreement into an energy, and harmonic extension
with clamped boundary values is exactly the linear-Gaussian perception flow of
the free-energy dictionary in :mod:`oph_fep_synergetics.core.free_energy`.

The implementation is deliberately small and explicit: dense matrices,
finite-dimensional stalks, and no topology beyond a graph.  That is enough to
state the three-way correspondence between OPH seams, FEP blankets, and
Synergetic cell complexes at the level of linear algebra.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from operator import index
from typing import Mapping, Sequence

import numpy as np

from .carrier import IcosahedralCarrier


@dataclass(frozen=True)
class EdgeRestriction:
    """The two linear restriction maps of one edge.

    An edge joins nodes ``u`` and ``v``.  ``map_u`` has shape
    ``(edge_dim, stalk_dim[u])`` and ``map_v`` has shape
    ``(edge_dim, stalk_dim[v])``.  Agreement on the edge means
    ``map_u z_u == map_v z_v``.
    """

    u: int
    v: int
    map_u: np.ndarray
    map_v: np.ndarray


class CellularSheaf:
    """A finite cellular sheaf on a graph."""

    def __init__(
        self,
        stalk_dims: Sequence[int],
        edges: Sequence[EdgeRestriction],
        *,
        node_names: Sequence[str] | None = None,
    ) -> None:
        self.stalk_dims = tuple(index(d) for d in stalk_dims)
        if not self.stalk_dims or any(d <= 0 for d in self.stalk_dims):
            raise ValueError("stalk dimensions must be positive")
        self.node_names = tuple(node_names) if node_names is not None else tuple(
            f"n{i}" for i in range(len(self.stalk_dims))
        )
        if len(self.node_names) != len(self.stalk_dims):
            raise ValueError("node_names must match the number of stalks")
        normalized: list[EdgeRestriction] = []
        for edge in edges:
            if edge.u == edge.v:
                raise ValueError("an edge joins two distinct nodes")
            if not (0 <= edge.u < len(self.stalk_dims) and 0 <= edge.v < len(self.stalk_dims)):
                raise IndexError("edge endpoint outside the node set")
            map_u = np.atleast_2d(np.array(edge.map_u, dtype=float, copy=True))
            map_v = np.atleast_2d(np.array(edge.map_v, dtype=float, copy=True))
            if map_u.ndim != 2 or map_v.ndim != 2:
                raise ValueError("edge restriction maps must be matrices")
            if map_u.shape[0] != map_v.shape[0]:
                raise ValueError("edge restriction maps must share an edge stalk")
            if map_u.shape[1] != self.stalk_dims[edge.u] or map_v.shape[1] != self.stalk_dims[edge.v]:
                raise ValueError("edge restriction map shape does not match its stalk")
            if not np.isfinite(map_u).all() or not np.isfinite(map_v).all():
                raise ValueError("edge restriction maps must be finite")
            map_u.setflags(write=False)
            map_v.setflags(write=False)
            normalized.append(EdgeRestriction(edge.u, edge.v, map_u, map_v))
        self.edges = tuple(normalized)
        self._laplacian = self._build_laplacian()
        self._laplacian.setflags(write=False)

    # -- identity and sizes -------------------------------------------------
    @property
    def node_count(self) -> int:
        return len(self.stalk_dims)

    @property
    def total_dim(self) -> int:
        return int(sum(self.stalk_dims))

    def offsets(self) -> tuple[int, ...]:
        offsets = [0]
        for dim in self.stalk_dims:
            offsets.append(offsets[-1] + dim)
        return tuple(offsets)

    def pack(self, vectors: Sequence[np.ndarray]) -> np.ndarray:
        if len(vectors) != self.node_count:
            raise ValueError("one vector per node is required")
        nodes = [np.asarray(v, dtype=float) for v in vectors]
        if any(vector.shape != (dim,) for vector, dim in zip(nodes, self.stalk_dims)):
            raise ValueError("each vector must match its stalk dimension")
        return np.concatenate(nodes)

    def unpack(self, vector: np.ndarray) -> tuple[np.ndarray, ...]:
        vector = np.asarray(vector, dtype=float)
        if vector.shape != (self.total_dim,):
            raise ValueError("packed vector has the wrong total dimension")
        offsets = self.offsets()
        return tuple(vector[offsets[i] : offsets[i + 1]] for i in range(self.node_count))

    # -- sheaf operators ----------------------------------------------------
    def coboundary(self, vector: np.ndarray) -> np.ndarray:
        """Return the stacked edge disagreements ``(delta z)_a``."""
        nodes = self.unpack(vector)
        pieces = [
            edge.map_v @ nodes[edge.v] - edge.map_u @ nodes[edge.u]
            for edge in self.edges
        ]
        return np.concatenate(pieces) if pieces else np.zeros(0)

    def laplacian(self) -> np.ndarray:
        """Return the sheaf Laplacian ``delta^T delta`` as a dense matrix.

        The matrix is assembled once at construction and returned as a cached
        read-only array.
        """
        return self._laplacian

    def _build_laplacian(self) -> np.ndarray:
        matrix = np.zeros((self.total_dim, self.total_dim), dtype=float)
        offsets = self.offsets()
        for edge in self.edges:
            u, v = edge.u, edge.v
            fu, fv = edge.map_u, edge.map_v
            su = slice(offsets[u], offsets[u + 1])
            sv = slice(offsets[v], offsets[v + 1])
            matrix[su, su] += fu.T @ fu
            matrix[sv, sv] += fv.T @ fv
            matrix[su, sv] -= fu.T @ fv
            matrix[sv, su] -= fv.T @ fu
        return matrix

    def energy(self, vector: np.ndarray) -> float:
        """Return ``0.5 * ||delta z||^2``."""
        disagreement = self.coboundary(vector)
        return 0.5 * float(disagreement @ disagreement)

    def global_section_basis(self, tolerance: float = 1e-9) -> np.ndarray:
        """Return an orthonormal basis of global sections as columns."""
        matrix = coboundary_matrix(self)
        _, singular_values, vectors = np.linalg.svd(
            matrix, full_matrices=matrix.shape[0] < matrix.shape[1]
        )
        rank = np.count_nonzero(singular_values > tolerance)
        return vectors[rank:].T

    def is_global_section(self, vector: np.ndarray, tolerance: float = 1e-9) -> bool:
        return float(np.linalg.norm(self.coboundary(vector))) <= tolerance

    # -- clamped boundary problems -----------------------------------------
    def _observed_stalks(
        self, observations: Mapping[int, Sequence[float]]
    ) -> dict[int, np.ndarray]:
        observed = {}
        for key, values in observations.items():
            node = index(key)
            if not 0 <= node < self.node_count:
                raise IndexError(f"observed node {node} is outside the sheaf")
            value = np.asarray(values, dtype=float)
            if value.shape != (self.stalk_dims[node],):
                raise ValueError(f"observation at node {node} has the wrong dimension")
            if not np.isfinite(value).all():
                raise ValueError(f"observation at node {node} must be finite")
            observed[node] = value
        return observed

    def harmonic_extension(
        self,
        observations: Mapping[int, Sequence[float]],
        *,
        tolerance: float = 1e-12,
    ) -> tuple[np.ndarray, ...]:
        """Solve for free stalks with the observed stalks clamped.

        This is the unique minimiser of the sheaf energy over assignments that
        agree with ``observations`` when the free block is positive definite.
        """
        observed = self._observed_stalks(observations)
        free = [node for node in range(self.node_count) if node not in observed]
        laplacian = self.laplacian()
        offsets = self.offsets()
        solution = np.zeros(self.total_dim, dtype=float)
        for node, value in observed.items():
            solution[offsets[node] : offsets[node + 1]] = value
        if not free:
            nodes = self.unpack(solution)
            if tolerance is not None and not self.is_global_section(solution, tolerance=tolerance):
                raise ValueError("the clamped assignment is not a global section")
            return nodes
        free_indices = [
            index
            for node in free
            for index in range(offsets[node], offsets[node + 1])
        ]
        observed_indices = [
            index
            for node in sorted(observed)
            for index in range(offsets[node], offsets[node + 1])
        ]
        l_ff = laplacian[np.ix_(free_indices, free_indices)]
        l_fo = laplacian[np.ix_(free_indices, observed_indices)]
        free_vector = np.linalg.solve(l_ff, -(l_fo @ solution[observed_indices]))
        solution[free_indices] = free_vector
        return self.unpack(solution)

    def record_injectivity(self, record_nodes: Sequence[int], *, tolerance: float = 1e-9) -> bool:
        """Whether records separate global sections.

        The interior block of the Laplacian is positive definite exactly when
        the coboundary restricted to the interior has full column rank.
        """
        records = {index(node) for node in record_nodes}
        if any(not 0 <= node < self.node_count for node in records):
            raise IndexError("record node outside the sheaf")
        interior = [node for node in range(self.node_count) if node not in records]
        if not interior:
            return True
        offsets = self.offsets()
        indices = [
            index
            for node in interior
            for index in range(offsets[node], offsets[node + 1])
        ]
        block = coboundary_matrix(self)[:, indices]
        return bool(np.linalg.matrix_rank(block, tol=tolerance) == len(indices))

    def diffuse(
        self,
        initial: np.ndarray,
        observations: Mapping[int, Sequence[float]],
        *,
        steps: int = 200,
        step_size: float = 0.1,
    ) -> np.ndarray:
        """Clamped sheaf diffusion: ``z <- z - eta L z`` with boundary values held."""
        if steps < 0:
            raise ValueError("steps must be nonnegative")
        state = np.asarray(initial, dtype=float).copy()
        if state.shape != (self.total_dim,):
            raise ValueError("initial vector has the wrong total dimension")
        offsets = self.offsets()
        clamped = [
            (slice(offsets[node], offsets[node + 1]), value)
            for node, value in self._observed_stalks(observations).items()
        ]
        for region, value in clamped:
            state[region] = value
        laplacian = self.laplacian()
        for _ in range(steps):
            state = state - step_size * (laplacian @ state)
            for region, value in clamped:
                state[region] = value
        return state


def linear_chain_sheaf(node_count: int, *, edge_weight: float = 1.0) -> CellularSheaf:
    """A scalar sheaf on a path with identity restrictions and equal weights."""
    if node_count < 1:
        raise ValueError("a chain needs at least one node")
    if not math.isfinite(edge_weight) or edge_weight < 0:
        raise ValueError("edge weight must be finite and nonnegative")
    restriction = np.array([[math.sqrt(edge_weight)]])
    edges = tuple(
        EdgeRestriction(
            u=i,
            v=i + 1,
            map_u=restriction,
            map_v=restriction,
        )
        for i in range(node_count - 1)
    )
    return CellularSheaf(stalk_dims=(1,) * node_count, edges=edges)


def carrier_sheaf(carrier: IcosahedralCarrier) -> CellularSheaf:
    """The scalar identity sheaf whose Laplacian is the carrier Laplacian."""
    edges = tuple(
        EdgeRestriction(u=a, v=b, map_u=np.array([[1.0]]), map_v=np.array([[1.0]]))
        for a, b in carrier.edges
    )
    return CellularSheaf(stalk_dims=(1,) * carrier.port_count, edges=edges)


# ---------------------------------------------------------------------------
# Cohomology of a sheaf
# ---------------------------------------------------------------------------


def coboundary_matrix(sheaf: CellularSheaf) -> np.ndarray:
    """Return the coboundary ``delta^0`` as one dense matrix.

    Row blocks are edges and column blocks are nodes, with ``-map_u`` on the
    edge's tail and ``+map_v`` on its head, so ``delta z`` is a single product
    and the rank of the map can be read from it.
    """
    offsets = sheaf.offsets()
    row_count = int(sum(edge.map_u.shape[0] for edge in sheaf.edges))
    matrix = np.zeros((row_count, sheaf.total_dim))
    row = 0
    for edge in sheaf.edges:
        block = edge.map_u.shape[0]
        matrix[row : row + block, offsets[edge.u] : offsets[edge.u + 1]] -= edge.map_u
        matrix[row : row + block, offsets[edge.v] : offsets[edge.v + 1]] += edge.map_v
        row += block
    return matrix


def coboundary_rank(sheaf: CellularSheaf, *, tolerance: float = 1e-9) -> int:
    """Return the rank of ``delta^0`` from a singular-value threshold."""
    return int(np.linalg.matrix_rank(coboundary_matrix(sheaf), tol=tolerance))


def exact_coboundary_rank(sheaf: CellularSheaf) -> int:
    """Return the rank of ``delta^0`` by Gaussian elimination over the rationals.

    Every stored entry is converted to the rational it represents, so for a
    sheaf with integer restriction maps -- the carrier's -- this is the exact
    rank, computed without the singular-value threshold of
    :func:`coboundary_rank`.
    """
    return _exact_rank(coboundary_matrix(sheaf).tolist())


def cohomology_dimensions(sheaf: CellularSheaf, *, tolerance: float = 1e-9) -> dict[str, object]:
    """Return the dimensions of ``H^0`` and ``H^1`` of a sheaf over a graph.

    ``H^0 = ker(delta^0)`` is the space of global sections -- the assignments on
    which every edge agrees -- and ``H^1 = C^1 / im(delta^0)`` is the space of
    edge assignments modulo coboundaries.  Their difference is the sheaf's Euler
    characteristic ``dim C^0 - dim C^1`` (total stalk dimension minus total edge
    dimension), which for scalar stalks is the graph's ``nodes - edges``: for the
    carrier's scalar identity sheaf ``12 - 30 = -18``, one global section (the
    constants) and nineteen independent edge-data directions that no node
    assignment realises -- the cokernel of the coboundary, of dimension equal to
    the cycle rank.  See :func:`surface_cohomology` for the same carrier with its
    faces, where all nineteen are filled.
    """
    matrix = coboundary_matrix(sheaf)
    rank = int(np.linalg.matrix_rank(matrix, tol=tolerance))
    h0 = sheaf.total_dim - rank
    h1 = int(matrix.shape[0] - rank)
    euler = sheaf.total_dim - int(matrix.shape[0])
    return {
        "nodes": sheaf.node_count,
        "edges": len(sheaf.edges),
        "total_dim": sheaf.total_dim,
        "edge_total_dim": int(matrix.shape[0]),
        "coboundary_rank": rank,
        "h0": h0,
        "h1": h1,
        "euler_characteristic": euler,
        "h0_minus_h1": h0 - h1,
        "laplacian_equals_coboundary_square": bool(
            np.allclose(matrix.T @ matrix, sheaf.laplacian())
        ),
    }


# ---------------------------------------------------------------------------
# The carrier as a closed surface: cohomology of the two-complex
# ---------------------------------------------------------------------------


def _exact_rank(rows: Sequence[Sequence[int]]) -> int:
    """Rank of an integer matrix by Gaussian elimination over the rationals."""
    from fractions import Fraction

    matrix = [[Fraction(value) for value in row] for row in rows]
    if not matrix:
        return 0
    rank = 0
    columns = len(matrix[0])
    for column in range(columns):
        pivot = next((r for r in range(rank, len(matrix)) if matrix[r][column] != 0), None)
        if pivot is None:
            continue
        matrix[rank], matrix[pivot] = matrix[pivot], matrix[rank]
        lead = matrix[rank][column]
        for r in range(len(matrix)):
            if r != rank and matrix[r][column] != 0:
                factor = matrix[r][column] / lead
                matrix[r] = [x - factor * y for x, y in zip(matrix[r], matrix[rank])]
        rank += 1
    return rank


def surface_cohomology(
    carrier: IcosahedralCarrier,
    oriented_faces: Sequence[Sequence[int]] | None = None,
) -> dict[str, object]:
    """Cohomology of the constant sheaf on the carrier's two-complex.

    The scalar identity sheaf of :func:`carrier_sheaf` lives on the seam graph,
    the carrier's one-skeleton, where ``dim H^1 = 19`` is the cycle rank and the
    Euler characteristic is ``12 - 30 = -18``.  Adding the twenty faces as
    two-cells, with ``delta^1`` the signed face-seam incidence, gives the
    cellular cochain complex of a triangulated sphere.  Its ranks are computed
    here in exact arithmetic: ``delta^1`` has rank ``19``, so every one of the
    nineteen graph obstructions is the boundary of a face, ``H^1`` of the
    surface vanishes, ``H^2`` is one-dimensional, and the Euler characteristic
    is ``12 - 30 + 20 = 2`` -- the same ``2`` the angle-defect count reaches by
    Gauss-Bonnet.  The two Euler characteristics are therefore not in conflict:
    ``-18`` belongs to the graph and ``2`` to the surface the graph triangulates.

    When ``oriented_faces`` is given (OPH's own oriented base faces), the probe
    also checks that their sum is a two-cycle -- every seam is traversed once in
    each direction -- which is exactly the statement that OPH's orientation is
    coherent and the oriented faces form a fundamental class.
    """
    seams = list(carrier.edges)
    seam_index = {seam: index for index, seam in enumerate(seams)}
    ports = carrier.port_count
    faces = [tuple(face) for face in (oriented_faces if oriented_faces is not None else carrier.faces)]
    delta0 = []
    for a, b in seams:
        row = [0] * ports
        row[a] -= 1
        row[b] += 1
        delta0.append(row)
    delta1 = []
    for face in faces:
        row = [0] * len(seams)
        for tail, head in ((face[0], face[1]), (face[1], face[2]), (face[2], face[0])):
            if (tail, head) in seam_index:
                row[seam_index[(tail, head)]] += 1
            else:
                row[seam_index[(head, tail)]] -= 1
        delta1.append(row)
    composite_vanishes = all(
        sum(delta1[f][s] * delta0[s][p] for s in range(len(seams))) == 0
        for f in range(len(faces))
        for p in range(ports)
    )
    rank0 = _exact_rank(delta0)
    rank1 = _exact_rank(delta1)
    h0 = ports - rank0
    h1 = len(seams) - rank0 - rank1
    h2 = len(faces) - rank1
    boundary_of_sum = [sum(delta1[f][s] for f in range(len(faces))) for s in range(len(seams))]
    return {
        "cells": (ports, len(seams), len(faces)),
        "delta0_rank": rank0,
        "delta1_rank": rank1,
        "delta1_after_delta0_vanishes": composite_vanishes,
        "h0": h0,
        "h1": h1,
        "h2": h2,
        "betti": (h0, h1, h2),
        "euler_characteristic": h0 - h1 + h2,
        "cell_euler_characteristic": ports - len(seams) + len(faces),
        "graph_cycle_rank": len(seams) - rank0,
        "faces_span_graph_cycles": rank1 == len(seams) - rank0,
        "oriented_faces_form_a_cycle": all(value == 0 for value in boundary_of_sum),
    }
