"""OPH's federated carriers and the geodesic subdivision of the icosahedron.

OPH's executable model fixes federations of ``20 * 4^k`` cells for
``k = 0, 1, 2`` (``model/executable_model/carrier.py``: ``federation``,
``federation_checks``).  Every cell is a complete copy of the twelve-port
carrier, and external seams join three ports of each cell to three ports of
three other cells.  OPH's own inventory places one cell on each triangle of a
fourfold-refined icosahedral sphere (``model/executable_model/
spherical_carrier.py``: ``SphericalCarrier.census``), and its regression test
``test_triangulation_hypothesis_on_every_released_federation``
(``model/experiments/seam_program/test_clocked_field.py``) checks that the
cell graph of each released federation is the dual of the midpoint-subdivided
icosahedron.

This module reimplements that construction from the Apache-2.0 code, starting
from the carrier's own twenty faces, and never reads OPH's federation arrays,
whose labelled gateway ports are data (CC BY-NC-SA 4.0).  Which three ports of
a cell are gateways is therefore a *rule* here, and two rules are supplied:
``"spread"`` uses three ports at mutual graph distance two and ``"face"`` the
three corners of one face.  The censuses separate the statements every valid
rule shares (counts, degrees, OPH's local hypotheses, Markov blankets) from
those the rule changes (the spanning-tree number of the port graph).

Exact arithmetic throughout: counts and determinants are integers or
``Fraction``; a float log-determinant or conditional covariance stands beside
an exact value only as a measurement.
"""

from __future__ import annotations

import math
from collections import Counter
from copy import deepcopy
from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache
from typing import Sequence, TypedDict

import numpy as np

from ..geometry.lattice import shell_count
from ..geometry.subdivision import geodesic_subdivision_counts, goldberg_dual_counts
from .carrier import OPH_ORIENTED_FACES, carrier_isomorphism, geometric_carrier, icosahedral_carrier

__all__ = [
    "GATEWAY_RULES",
    "Federation",
    "automorphisms",
    "cell_blanket_census",
    "cell_graph",
    "federation",
    "federation_census",
    "federation_tree_census",
    "gateway_labelling_census",
    "geodesic_dual_census",
    "goldberg_faces",
    "seam_orbit_census",
    "spanning_tree_number",
    "triangulation",
    "triangulation_points",
]

PORTS_PER_CELL = 12

#: Gateway rules: the cell ports that carry the external seams on the first,
#: second and third side of the cell's triangle.  ``"spread"`` uses ports at
#: mutual graph distance two, the triple type OPH's level-zero federation uses
#: most often; ``"face"`` uses the corners of the carrier face ``(0, 5, 1)``.
GATEWAY_RULES: dict[str, tuple[int, int, int]] = {"spread": (0, 2, 8), "face": (0, 1, 5)}

LEVELS: tuple[int, ...] = (0, 1, 2)


@lru_cache(maxsize=None)
def _refinement(
    level: int,
) -> tuple[int, tuple[tuple[int, int, int], ...], tuple[tuple[int, int], ...]]:
    """The refined triangulation with, for each added vertex, the side it bisects."""
    if level < 0:
        raise ValueError("the refinement level is a nonnegative integer")
    vertices = PORTS_PER_CELL
    faces = list(OPH_ORIENTED_FACES)
    parents: list[tuple[int, int]] = []
    for _ in range(level):
        midpoints: dict[tuple[int, int], int] = {}

        def midpoint(a: int, b: int) -> int:
            nonlocal vertices
            key = (min(a, b), max(a, b))
            if key not in midpoints:
                midpoints[key] = vertices
                parents.append(key)
                vertices += 1
            return midpoints[key]

        children: list[tuple[int, int, int]] = []
        for a, b, c in faces:
            ab, bc, ca = midpoint(a, b), midpoint(b, c), midpoint(c, a)
            children.extend(((a, ab, ca), (ab, b, bc), (ca, bc, c), (ab, bc, ca)))
        faces = children
    return vertices, tuple(faces), tuple(parents)


def triangulation(level: int) -> tuple[int, tuple[tuple[int, int, int], ...]]:
    """Return the vertex count and oriented faces after ``level`` midpoint refinements.

    Level zero is the carrier's own twenty faces.  Each refinement replaces a
    face ``(a, b, c)`` by its three corner triangles and the central one,
    ``(a, ab, ca), (ab, b, bc), (ca, bc, c), (ab, bc, ca)``, which keeps the
    orientation; this is the subdivision of OPH's ``_subdivide`` and of its
    triangulation test, reimplemented on labels alone.
    """
    vertices, faces, _ = _refinement(level)
    return vertices, faces


@lru_cache(maxsize=None)
def triangulation_points(level: int) -> tuple[tuple[float, float, float], ...]:
    """Unit vectors that realise :func:`triangulation` on the sphere, for drawing.

    Level zero carries the port labels onto the regular icosahedron of
    :func:`~oph_fep_synergetics.core.carrier.geometric_carrier` through the
    adjacency-preserving permutation of
    :func:`~oph_fep_synergetics.core.carrier.carrier_isomorphism`.  Each added
    vertex is the normalised midpoint of the side it bisects.  The positions
    are a layout: every count and identity in this module is combinatorial.
    """
    _, _, parents = _refinement(level)
    labelling = carrier_isomorphism(icosahedral_carrier(), geometric_carrier())
    if labelling is None:  # pragma: no cover - the carrier is the icosahedron
        raise AssertionError("the carrier is not the geometric icosahedron")
    geometric = geometric_carrier().vertices
    points = [np.array(geometric[labelling[port]], dtype=float) for port in range(PORTS_PER_CELL)]
    for a, b in parents:
        middle = points[a] + points[b]
        points.append(middle / np.linalg.norm(middle))
    return tuple((float(x), float(y), float(z)) for x, y, z in points)


@lru_cache(maxsize=None)
def goldberg_faces(level: int) -> tuple[tuple[int, ...], ...]:
    """For each triangulation vertex, the cells around it in cyclic order.

    The cells on the faces that meet a vertex ``v`` form one face of the
    Goldberg dual.  Orient each such face so that ``v`` comes first, as
    ``(v, x, y)``; the next face around ``v`` is the one that starts
    ``(v, y, ...)``, because consistently oriented neighbours traverse a
    shared side in opposite directions.  Consecutive cells are therefore
    linked in :func:`cell_graph`, and each boundary closes after as many cells
    as ``v`` has triangulation neighbours.
    """
    vertices, faces, _ = _refinement(level)
    around: list[dict[int, tuple[int, int]]] = [{} for _ in range(vertices)]
    for cell, face in enumerate(faces):
        for k, vertex in enumerate(face):
            around[vertex][face[(k + 1) % 3]] = (cell, face[(k + 2) % 3])
    boundaries = []
    for vertex in range(vertices):
        start = min(around[vertex])
        cell, following = around[vertex][start]
        boundary = [cell]
        while following != start:
            cell, following = around[vertex][following]
            boundary.append(cell)
        if len(boundary) != len(around[vertex]):  # pragma: no cover - a closed oriented surface
            raise AssertionError("the faces around a vertex do not form one cycle")
        boundaries.append(tuple(boundary))
    return tuple(boundaries)


def _sides(face: Sequence[int]) -> tuple[tuple[int, int], ...]:
    a, b, c = face
    return tuple((min(x, y), max(x, y)) for x, y in ((a, b), (b, c), (c, a)))


@lru_cache(maxsize=None)
def cell_graph(level: int) -> tuple[tuple[tuple[int, int], ...], ...]:
    """For each cell, its three ``(side, neighbouring cell)`` pairs in side order."""
    _, faces = triangulation(level)
    owners: dict[tuple[int, int], list[int]] = {}
    for cell, face in enumerate(faces):
        for side in _sides(face):
            owners.setdefault(side, []).append(cell)
    if any(len(cells) != 2 for cells in owners.values()):  # pragma: no cover - closed surface
        raise AssertionError("a side of the refined sphere is not shared by two cells")
    result = []
    for cell, face in enumerate(faces):
        result.append(
            tuple(
                (k, next(other for other in owners[side] if other != cell))
                for k, side in enumerate(_sides(face))
            )
        )
    return tuple(result)


def _cell_neighbours(level: int) -> list[set[int]]:
    return [{other for _, other in row} for row in cell_graph(level)]


def _triangulation_neighbours(level: int) -> list[set[int]]:
    vertices, faces = triangulation(level)
    neighbours: list[set[int]] = [set() for _ in range(vertices)]
    for face in faces:
        for a, b in _sides(face):
            neighbours[a].add(b)
            neighbours[b].add(a)
    return neighbours


@dataclass(frozen=True)
class Federation:
    """A labelled federation: ports ``12 k + j``, every cell complete."""

    level: int
    rule: str
    cells: int
    ports: int
    seams: tuple[tuple[int, int], ...]
    external: tuple[tuple[int, int], ...]

    def neighbours(self) -> list[set[int]]:
        adjacency: list[set[int]] = [set() for _ in range(self.ports)]
        for a, b in self.seams:
            adjacency[a].add(b)
            adjacency[b].add(a)
        return adjacency


@lru_cache(maxsize=None)
def federation(level: int, rule: str = "spread") -> Federation:
    """Build the federation at ``level`` with the named gateway rule.

    Cell ``k`` sits on face ``k`` of :func:`triangulation`.  Its side ``s``
    (in the face's side order) carries the external seam from its gateway port
    ``GATEWAY_RULES[rule][s]`` to the gateway of the neighbouring cell on that
    side, so the external seams form a matching with three ports per cell.
    """
    gateways = GATEWAY_RULES[rule]
    graph = cell_graph(level)
    carrier = icosahedral_carrier()
    internal = [
        (PORTS_PER_CELL * cell + a, PORTS_PER_CELL * cell + b)
        for cell in range(len(graph))
        for a, b in carrier.edges
    ]
    _, faces = triangulation(level)
    external = set()
    for cell, row in enumerate(graph):
        for side_index, other in row:
            side = _sides(faces[cell])[side_index]
            other_index = _sides(faces[other]).index(side)
            here = PORTS_PER_CELL * cell + gateways[side_index]
            there = PORTS_PER_CELL * other + gateways[other_index]
            external.add((min(here, there), max(here, there)))
    seams = tuple(sorted(internal + sorted(external)))
    return Federation(
        level=level,
        rule=rule,
        cells=len(graph),
        ports=PORTS_PER_CELL * len(graph),
        seams=seams,
        external=tuple(sorted(external)),
    )


class _FederationCensus(TypedDict):
    cells: int
    ports: int
    seams: int
    external_seams: int
    degrees: dict[int, int]
    port_degrees_five_or_six: bool
    every_cell_complete: bool
    external_seams_form_a_matching: bool
    external_ports_per_cell: list[int]
    common_neighbours_of_internal_seam_ends: list[int]
    common_neighbours_of_external_seam_ends: list[int]
    most_common_neighbours_of_a_nonadjacent_pair: int
    faces: int


def federation_census(board: Federation) -> _FederationCensus:
    """Count the hypotheses OPH's ``federation_checks`` states, on a built federation.

    The fields reimplement the behaviour of OPH's check: cell and port counts,
    the seam and external-seam counts, the port degree census, completeness of
    every cell in the shared labelling, the external matching with three ports
    per cell, the common-neighbour counts of internal and external seam ends,
    the largest common-neighbour count of a non-adjacent pair, and the faces.
    """
    carrier_seams = sorted(icosahedral_carrier().edges)
    neighbours = board.neighbours()
    degrees = Counter(len(row) for row in neighbours)
    external_ports = Counter(port for seam in board.external for port in seam)
    by_cell: dict[int, list[tuple[int, int]]] = {}
    for a, b in board.seams:
        if a // PORTS_PER_CELL == b // PORTS_PER_CELL:
            by_cell.setdefault(a // PORTS_PER_CELL, []).append(
                (a % PORTS_PER_CELL, b % PORTS_PER_CELL)
            )
    worst = 0
    for port in range(board.ports):
        two_step = Counter(
            far
            for near in neighbours[port]
            for far in neighbours[near]
            if far != port and far not in neighbours[port]
        )
        worst = max(worst, max(two_step.values(), default=0))
    ends = Counter(
        (len(neighbours[a] & neighbours[b]), a // PORTS_PER_CELL == b // PORTS_PER_CELL)
        for a, b in board.seams
    )
    per_cell = Counter(port // PORTS_PER_CELL for port in external_ports)
    faces = sum(1 for a, b in board.seams for c in neighbours[a] & neighbours[b] if c > b)
    return {
        "cells": board.cells,
        "ports": board.ports,
        "seams": len(board.seams),
        "external_seams": len(board.external),
        "degrees": dict(sorted(degrees.items())),
        "port_degrees_five_or_six": set(degrees) <= {5, 6},
        "every_cell_complete": len(by_cell) == board.cells
        and all(sorted(seams) == carrier_seams for seams in by_cell.values()),
        "external_seams_form_a_matching": max(external_ports.values()) == 1,
        "external_ports_per_cell": sorted(set(per_cell.values())),
        "common_neighbours_of_internal_seam_ends": sorted({k for k, inside in ends if inside}),
        "common_neighbours_of_external_seam_ends": sorted({k for k, inside in ends if not inside}),
        "most_common_neighbours_of_a_nonadjacent_pair": worst,
        "faces": faces,
    }


def automorphisms(neighbours: Sequence[set[int]]) -> list[tuple[int, ...]]:
    """Enumerate the automorphisms of a connected graph by breadth-first backtracking.

    Vertices are placed in breadth-first order; a vertex's image must be a
    neighbour of its parent's image of the same degree, and its placed
    neighbours must correspond exactly to the image's placed neighbours.  A
    completed bijection that preserves every edge is an automorphism because
    both edge sets have the same size.
    """
    size = len(neighbours)
    degree = [len(row) for row in neighbours]
    order = [0]
    parent = {0: -1}
    for vertex in order:
        for other in sorted(neighbours[vertex]):
            if other not in parent:
                parent[other] = vertex
                order.append(other)
    if len(order) != size:
        raise ValueError("the graph is not connected")
    image = [-1] * size
    preimage = [-1] * size
    found: list[tuple[int, ...]] = []

    def consistent(vertex: int, target: int) -> bool:
        for other in neighbours[vertex]:
            if image[other] >= 0 and image[other] not in neighbours[target]:
                return False
        for other in neighbours[target]:
            if preimage[other] >= 0 and preimage[other] not in neighbours[vertex]:
                return False
        return True

    def place(position: int) -> None:
        if position == size:
            found.append(tuple(image))
            return
        vertex = order[position]
        candidates = (
            range(size) if parent[vertex] < 0 else sorted(neighbours[image[parent[vertex]]])
        )
        for target in candidates:
            if preimage[target] >= 0 or degree[target] != degree[vertex]:
                continue
            if not consistent(vertex, target):
                continue
            image[vertex], preimage[target] = target, vertex
            place(position + 1)
            image[vertex], preimage[target] = -1, -1

    import sys

    limit = sys.getrecursionlimit()
    sys.setrecursionlimit(max(limit, 4 * size + 100))
    try:
        place(0)
    finally:
        sys.setrecursionlimit(limit)
    return found


def _grounded_determinant(neighbours: Sequence[set[int]]) -> int:
    """Kirchhoff's count: the grounded Laplacian determinant by fraction-free elimination."""
    size = len(neighbours)
    rows = [
        [(len(neighbours[i]) if i == j else -int(j in neighbours[i])) for j in range(1, size)]
        for i in range(1, size)
    ]
    n = size - 1
    previous = 1
    sign = 1
    for k in range(n - 1):
        if rows[k][k] == 0:
            swap = next((r for r in range(k + 1, n) if rows[r][k] != 0), None)
            if swap is None:
                return 0
            rows[k], rows[swap] = rows[swap], rows[k]
            sign = -sign
        head = rows[k][k]
        for i in range(k + 1, n):
            factor = rows[i][k]
            row_i, row_k = rows[i], rows[k]
            for j in range(k + 1, n):
                row_i[j] = (head * row_i[j] - factor * row_k[j]) // previous
            row_i[k] = 0
        previous = head
    return sign * rows[n - 1][n - 1]


def spanning_tree_number(neighbours: Sequence[set[int]]) -> int:
    """The spanning-tree number of a connected graph, exactly."""
    return _grounded_determinant(neighbours)


def _float_log_tree_number(neighbours: Sequence[set[int]]) -> float:
    size = len(neighbours)
    laplacian = np.zeros((size, size))
    for i, row in enumerate(neighbours):
        laplacian[i, i] = len(row)
        for j in row:
            laplacian[i, j] = -1.0
    sign, logdet = np.linalg.slogdet(laplacian[1:, 1:])
    if sign <= 0:  # pragma: no cover - connected graphs have positive minors
        raise AssertionError("grounded Laplacian is not positive definite")
    return float(logdet)


class _DualLevel(TypedDict):
    frequency: int
    cells: int
    cell_links: int
    cell_degrees: list[int]
    goldberg_faces: int
    goldberg_face_sizes: dict[int, int]
    euler_characteristic: int
    closed_forms_agree: bool
    ivm_shell_count: int
    ports: int
    seams: int
    external_seams: int
    ports_closed_form: int
    seams_closed_form: int
    cell_graph_automorphisms: int
    triangulation_automorphisms: int


class _DualCensus(TypedDict):
    levels: dict[int, _DualLevel]


def geodesic_dual_census() -> _DualCensus:
    """Identify OPH's cell graphs with Goldberg duals of geodesic icosahedra.

    For each level the census enumerates the cell graph built from the
    refined triangulation and compares it with the closed forms of
    :mod:`oph_fep_synergetics.geometry.subdivision` at frequency ``2^k``:
    cells are Goldberg vertices ``20 f^2``, external seams are the ``30 f^2``
    shared sides, and the ``10 f^2 + 2`` triangulation vertices are the
    Goldberg faces, twelve pentagons and the rest hexagons.  The automorphism
    groups of both graphs are counted by search.
    """
    return deepcopy(_geodesic_dual_census())


@lru_cache(maxsize=None)
def _geodesic_dual_census() -> _DualCensus:
    rows: dict[int, _DualLevel] = {}
    for level in LEVELS:
        frequency = 2**level
        vertices, faces = triangulation(level)
        cells = _cell_neighbours(level)
        primal = _triangulation_neighbours(level)
        cell_edges = sum(len(row) for row in cells) // 2
        dual_face_sizes = Counter(len(row) for row in primal)
        board = federation(level)
        geodesic = geodesic_subdivision_counts(frequency)
        goldberg = goldberg_dual_counts(frequency)
        rows[level] = {
            "frequency": frequency,
            "cells": len(cells),
            "cell_links": cell_edges,
            "cell_degrees": sorted({len(row) for row in cells}),
            "goldberg_faces": vertices,
            "goldberg_face_sizes": dict(sorted(dual_face_sizes.items())),
            "euler_characteristic": len(cells) - cell_edges + vertices,
            "closed_forms_agree": (
                goldberg["vertices"] == len(cells) == len(faces)
                and goldberg["edges"] == cell_edges == geodesic["edges"]
                and goldberg["faces"] == vertices == geodesic["vertices"]
            ),
            "ivm_shell_count": shell_count(frequency),
            "ports": board.ports,
            "seams": len(board.seams),
            "external_seams": len(board.external),
            "ports_closed_form": 12 * 20 * frequency**2,
            "seams_closed_form": 30 * 20 * frequency**2 + 30 * frequency**2,
            "cell_graph_automorphisms": len(automorphisms(cells)),
            "triangulation_automorphisms": len(automorphisms(primal)),
        }
    return {"levels": rows}


class _TreeCounts(TypedDict):
    cell_graph: int
    triangulation: int
    float_log_difference: float


class _TreeCensus(TypedDict):
    exact: dict[int, _TreeCounts]
    carrier_tree_number: int
    level_two_float_log_difference: float


def federation_tree_census() -> _TreeCensus:
    """Compare spanning-tree numbers of the cell graphs and their geodesic duals.

    Planar duality gives a dual pair the same spanning-tree number.  At level
    zero the cell graph is the dodecahedron and its dual the carrier's own
    icosahedron, so both count ``5184000``.  Exact counts are taken at levels
    zero and one; the level-two pair is compared through float log
    determinants only.
    """
    return deepcopy(_federation_tree_census())


@lru_cache(maxsize=None)
def _federation_tree_census() -> _TreeCensus:
    exact: dict[int, _TreeCounts] = {}
    for level in (0, 1):
        cells = _cell_neighbours(level)
        primal = _triangulation_neighbours(level)
        exact[level] = {
            "cell_graph": spanning_tree_number(cells),
            "triangulation": spanning_tree_number(primal),
            "float_log_difference": abs(
                _float_log_tree_number(cells) - _float_log_tree_number(primal)
            ),
        }
    level_two = abs(
        _float_log_tree_number(_cell_neighbours(2))
        - _float_log_tree_number(_triangulation_neighbours(2))
    )
    carrier = icosahedral_carrier()
    carrier_neighbours = [set(carrier.neighbours(port)) for port in range(12)]
    return {
        "exact": exact,
        "carrier_tree_number": spanning_tree_number(carrier_neighbours),
        "level_two_float_log_difference": level_two,
    }


def _laplacian_float(board: Federation) -> np.ndarray:
    laplacian = np.zeros((board.ports, board.ports))
    for a, b in board.seams:
        laplacian[a, a] += 1.0
        laplacian[b, b] += 1.0
        laplacian[a, b] -= 1.0
        laplacian[b, a] -= 1.0
    return laplacian


class _BlanketCensus(TypedDict):
    level: int
    rule: str
    cells: int
    cell_blanket_sizes: dict[int, int]
    cells_whose_blanket_lies_in_their_three_neighbours: int
    interior_blanket_sizes: dict[int, int]
    cells_whose_interior_is_screened_by_own_gateways: int
    conditional_cross_covariance_max: float


def cell_blanket_census(level: int = 0, rule: str = "spread") -> _BlanketCensus:
    """Read each cell's Markov blanket in the proper Gaussian on the port graph.

    The precision is the federation Laplacian plus ``I / n``.  Its off-diagonal
    support is the seam graph, so the blanket of a cell's twelve ports is the
    set of their neighbours outside the cell, and the blanket of its nine
    non-gateway ports is the set of their neighbours outside that set.  The
    exact route reads both from the precision's support; the float route
    inverts the precision and measures the conditional cross-covariance
    ``Sigma_CR - Sigma_CB Sigma_BB^(-1) Sigma_BR`` for every cell.
    """
    return deepcopy(_cell_blanket_census(level, rule))


@lru_cache(maxsize=None)
def _cell_blanket_census(level: int, rule: str) -> _BlanketCensus:
    board = federation(level, rule)
    neighbours = board.neighbours()
    graph = cell_graph(level)
    blanket_sizes: Counter[int] = Counter()
    blanket_in_distinct_neighbours = 0
    interior_sizes: Counter[int] = Counter()
    interior_is_own_gateways = 0
    gateways = set(GATEWAY_RULES[rule])
    for cell in range(board.cells):
        ports = set(range(PORTS_PER_CELL * cell, PORTS_PER_CELL * (cell + 1)))
        blanket = {other for port in ports for other in neighbours[port]} - ports
        blanket_sizes[len(blanket)] += 1
        owners = sorted(port // PORTS_PER_CELL for port in blanket)
        blanket_in_distinct_neighbours += int(owners == sorted(other for _, other in graph[cell]))
        interior = {port for port in ports if port % PORTS_PER_CELL not in gateways}
        interior_blanket = {other for port in interior for other in neighbours[port]} - interior
        interior_sizes[len(interior_blanket)] += 1
        interior_is_own_gateways += int(interior_blanket == ports - interior)
    precision = _laplacian_float(board) + np.eye(board.ports) / board.ports
    covariance = np.linalg.inv(precision)
    residual = 0.0
    for cell in range(board.cells):
        inside = list(range(PORTS_PER_CELL * cell, PORTS_PER_CELL * (cell + 1)))
        outside = sorted({other for port in inside for other in neighbours[port]} - set(inside))
        rest = sorted(set(range(board.ports)) - set(inside) - set(outside))
        cross = covariance[np.ix_(inside, rest)] - (
            covariance[np.ix_(inside, outside)]
            @ np.linalg.solve(
                covariance[np.ix_(outside, outside)], covariance[np.ix_(outside, rest)]
            )
        )
        residual = max(residual, float(np.max(np.abs(cross))))
    return {
        "level": level,
        "rule": rule,
        "cells": board.cells,
        "cell_blanket_sizes": dict(blanket_sizes),
        "cells_whose_blanket_lies_in_their_three_neighbours": blanket_in_distinct_neighbours,
        "interior_blanket_sizes": dict(interior_sizes),
        "cells_whose_interior_is_screened_by_own_gateways": interior_is_own_gateways,
        "conditional_cross_covariance_max": residual,
    }


def _exact_inverse(matrix: Sequence[Sequence[Fraction]]) -> list[list[Fraction]]:
    size = len(matrix)
    augmented = [
        list(row) + [Fraction(int(i == j)) for j in range(size)] for i, row in enumerate(matrix)
    ]
    for column in range(size):
        pivot = next(r for r in range(column, size) if augmented[r][column] != 0)
        augmented[column], augmented[pivot] = augmented[pivot], augmented[column]
        head = augmented[column][column]
        augmented[column] = [x / head for x in augmented[column]]
        for r in range(size):
            if r != column and augmented[r][column] != 0:
                factor = augmented[r][column]
                augmented[r] = [x - factor * y for x, y in zip(augmented[r], augmented[column])]
    return [row[size:] for row in augmented]


def _exact_determinant(matrix: Sequence[Sequence[Fraction]]) -> Fraction:
    rows = [list(row) for row in matrix]
    size = len(rows)
    determinant = Fraction(1)
    for column in range(size):
        pivot = next((r for r in range(column, size) if rows[r][column] != 0), None)
        if pivot is None:
            return Fraction(0)
        if pivot != column:
            rows[column], rows[pivot] = rows[pivot], rows[column]
            determinant = -determinant
        head = rows[column][column]
        determinant *= head
        for r in range(column + 1, size):
            entry = rows[r][column]
            if entry != 0:
                factor = entry / head
                rows[r] = [x - factor * y for x, y in zip(rows[r], rows[column])]
    return determinant


def _kron_reduction(gateways: Sequence[int]) -> tuple[list[list[Fraction]], Fraction]:
    """The cell Laplacian reduced onto its gateways, and the interior minor."""
    carrier = icosahedral_carrier()
    laplacian = [[Fraction(0)] * 12 for _ in range(12)]
    for a, b in carrier.edges:
        laplacian[a][a] += 1
        laplacian[b][b] += 1
        laplacian[a][b] -= 1
        laplacian[b][a] -= 1
    interior = [port for port in range(12) if port not in gateways]
    block = [[laplacian[i][j] for j in interior] for i in interior]
    inverse = _exact_inverse(block)
    reduced = [
        [
            laplacian[g][h]
            - sum(
                laplacian[g][interior[i]] * inverse[i][j] * laplacian[interior[j]][h]
                for i in range(len(interior))
                for j in range(len(interior))
            )
            for h in gateways
        ]
        for g in gateways
    ]
    return reduced, _exact_determinant(block)


def _schur_tree_number(board: Federation) -> int:
    """Spanning trees of the port graph through per-cell elimination of the interior ports.

    Grounding one gateway, the grounded Laplacian factors as the product of
    the twenty interior minors and the determinant of the gateway Schur
    complement: the Kron-reduced cells joined by the external matching.
    """
    gateways = GATEWAY_RULES[board.rule]
    reduced, interior_minor = _kron_reduction(gateways)
    gateway_ports = [PORTS_PER_CELL * cell + g for cell in range(board.cells) for g in gateways]
    index = {port: i for i, port in enumerate(gateway_ports)}
    size = len(gateway_ports)
    schur = [[Fraction(0)] * size for _ in range(size)]
    for cell in range(board.cells):
        for i, g in enumerate(gateways):
            for j, h in enumerate(gateways):
                schur[index[PORTS_PER_CELL * cell + g]][index[PORTS_PER_CELL * cell + h]] += (
                    reduced[i][j]
                )
    for a, b in board.external:
        schur[index[a]][index[a]] += 1
        schur[index[b]][index[b]] += 1
        schur[index[a]][index[b]] -= 1
        schur[index[b]][index[a]] -= 1
    grounded = [row[1:] for row in schur[1:]]
    value = interior_minor**board.cells * _exact_determinant(grounded)
    if value.denominator != 1:  # pragma: no cover - a tree count is an integer
        raise AssertionError("the Schur route did not return an integer")
    return int(value)


class _GatewayCounts(TypedDict):
    tree_number: int
    tree_number_digits: int
    float_log_relative_error: float
    interior_minor: int
    kron_conductance: str


class _GatewayCensus(TypedDict):
    spread: _GatewayCounts
    face: _GatewayCounts
    censuses_identical: bool
    contracted_cell_graphs_identical: bool
    tree_numbers_differ: bool
    tree_ratio: str


def gateway_labelling_census(level: int = 0) -> _GatewayCensus:
    """Compare two gateway rules on the same cell graph.

    Both rules satisfy every hypothesis OPH's ``federation_checks`` counts, and
    their cell graphs coincide.  The census then compares the port graphs'
    spanning-tree numbers, the normalising determinants of the grounded
    Gaussian, by the exact Schur route and by a float log determinant.
    """
    return deepcopy(_gateway_labelling_census(level))


@lru_cache(maxsize=None)
def _gateway_labelling_census(level: int) -> _GatewayCensus:
    result: dict[str, _GatewayCounts] = {}
    censuses = {}
    contracted = {}
    for rule in GATEWAY_RULES:
        board = federation(level, rule)
        censuses[rule] = federation_census(board)
        contracted[rule] = frozenset(
            (min(a, b) // PORTS_PER_CELL, max(a, b) // PORTS_PER_CELL) for a, b in board.external
        )
        trees = _schur_tree_number(board)
        neighbours = board.neighbours()
        float_log = _float_log_tree_number(neighbours)
        reduced, interior_minor = _kron_reduction(GATEWAY_RULES[rule])
        result[rule] = {
            "tree_number": trees,
            "tree_number_digits": len(str(trees)),
            "float_log_relative_error": abs(math.log(trees) - float_log) / math.log(trees),
            "interior_minor": int(interior_minor),
            "kron_conductance": str(-reduced[0][1]),
        }
    tree_numbers = [result[rule]["tree_number"] for rule in GATEWAY_RULES]
    a, b = tree_numbers
    return {
        "spread": result["spread"],
        "face": result["face"],
        "censuses_identical": censuses["spread"] == censuses["face"],
        "contracted_cell_graphs_identical": len(set(contracted.values())) == 1,
        "tree_numbers_differ": len(set(tree_numbers)) == len(tree_numbers),
        "tree_ratio": str(Fraction(max(a, b), min(a, b))),
    }


class _SeamOrbitCensus(TypedDict):
    seam_classes: dict[str, dict[str, int]]
    seam_triangle_counts: dict[str, dict[str, int]]
    external_never_meets_internal_class: bool
    triangles_separate_external_seams: bool
    cell_link_orbits: dict[int, tuple[int, ...]]


def seam_orbit_census() -> _SeamOrbitCensus:
    """Show that no federation's seams form one orbit of its symmetries.

    OPH's equal-seam selection theorem needs a move alphabet on which the
    symmetries act transitively.  On a federation an external seam joins two
    degree-six ports with no common neighbour while every internal seam has
    two common neighbours, so no graph automorphism maps one to the other,
    whatever the gateway rule.  A second route enumerates the triangles of the
    port graph and counts the triangles on each seam: none on an external
    seam, two on every internal one.  On the cell graphs, the edge orbits of
    the icosahedral symmetry are counted directly from the enumerated
    automorphisms.
    """
    return deepcopy(_seam_orbit_census())


@lru_cache(maxsize=None)
def _seam_orbit_census() -> _SeamOrbitCensus:
    classes = {}
    triangle_counts = {}
    for rule in GATEWAY_RULES:
        board = federation(0, rule)
        neighbours = board.neighbours()
        census: Counter[tuple[str, tuple[int, ...], int]] = Counter()
        for a, b in board.seams:
            kind = "external" if a // PORTS_PER_CELL != b // PORTS_PER_CELL else "internal"
            census[
                (
                    kind,
                    tuple(sorted((len(neighbours[a]), len(neighbours[b])))),
                    len(neighbours[a] & neighbours[b]),
                )
            ] += 1
        classes[rule] = {
            f"{kind} {ends[0]}-{ends[1]} common {common}": count
            for (kind, ends, common), count in sorted(census.items())
        }
        on_triangles: Counter[tuple[int, int]] = Counter()
        for a in range(board.ports):
            for b in neighbours[a]:
                if b <= a:
                    continue
                for c in neighbours[a] & neighbours[b]:
                    if c > b:
                        for seam in ((a, b), (a, c), (b, c)):
                            on_triangles[seam] += 1
        per_kind = Counter(
            (
                "external" if a // PORTS_PER_CELL != b // PORTS_PER_CELL else "internal",
                on_triangles[(a, b)],
            )
            for a, b in board.seams
        )
        triangle_counts[rule] = {
            f"{kind} on {count} triangles": number
            for (kind, count), number in sorted(per_kind.items())
        }
    orbits = {}
    for level in LEVELS:
        cells = _cell_neighbours(level)
        group = automorphisms(cells)
        edges = {(min(a, b), max(a, b)) for a, row in enumerate(cells) for b in row}
        seen: set[tuple[int, int]] = set()
        sizes = []
        for edge in sorted(edges):
            if edge in seen:
                continue
            orbit = {(min(g[edge[0]], g[edge[1]]), max(g[edge[0]], g[edge[1]])) for g in group}
            seen |= orbit
            sizes.append(len(orbit))
        orbits[level] = tuple(sorted(sizes))
    external_separated = all(
        not any(name.startswith("external") and not name.endswith("common 0") for name in table)
        and not any(name.startswith("internal") and not name.endswith("common 2") for name in table)
        for table in classes.values()
    )
    triangles_separate = all(
        set(table) == {"external on 0 triangles", "internal on 2 triangles"}
        for table in triangle_counts.values()
    )
    return {
        "seam_classes": classes,
        "seam_triangle_counts": triangle_counts,
        "external_never_meets_internal_class": external_separated,
        "triangles_separate_external_seams": triangles_separate,
        "cell_link_orbits": orbits,
    }


def federation_levels_census() -> dict[int, _FederationCensus]:
    """OPH's federation hypotheses on all three levels, under the spread rule."""
    return {level: federation_census(federation(level)) for level in LEVELS}
