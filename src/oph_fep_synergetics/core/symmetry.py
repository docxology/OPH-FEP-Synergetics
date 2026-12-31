"""The icosahedral symmetry group of the carrier, and what it fixes.

The carrier's adjacency has exactly ``120`` automorphisms.  They form a closed
group, act transitively on the twelve ports, on the thirty seams and on the
twenty faces, and split into the sixty rotations and the sixty reflections.  The
rotation subgroup is detected without coordinates: an automorphism is a rotation
when it maps OPH's *oriented* generating faces onto the oriented face set, and a
reflection when it reverses every orientation.

Two further results belong to the same object:

* the Laplacian's eigenspaces of dimensions ``3``, ``5`` and ``3`` are
  irreducible under the group, so the spectrum is an irreducible-group
  invariant rather than a numerical accident;
* the native seam event is equivariant with respect to the whole group: the
  multiset of descent outcomes out of a configuration is unchanged by every
  relabelling, so the census is a group invariant of the carrier.
"""

from __future__ import annotations

from collections.abc import Iterable
from fractions import Fraction
from itertools import product
from typing import TypedDict

import numpy as np

from ..geometry.exact import Surd5
from .carrier import (
    OPH_ORIENTED_FACES,
    IcosahedralCarrier,
    carrier_isomorphism,
    icosahedral_carrier,
)
from .repair import classify_native_outcome

__all__ = [
    "automorphism_group_is_closed",
    "carrier_automorphisms",
    "descent_outcome_multiset",
    "eigenspace_characters",
    "eigenspace_irreducibility",
    "law_equivariance",
    "orbit_sizes",
    "reflection_subgroup",
    "rotation_subgroup",
]


def _orientation(faces: Iterable[tuple[int, int, int]]) -> frozenset[tuple[int, int, int]]:
    """Return the canonical form of an oriented face list.

    A face's orientation is its cyclic order, so ``(1, 7, 8)`` and ``(7, 8, 1)``
    are the same orientation while ``(1, 8, 7)`` is the opposite one.  Each face
    is therefore rotated so that its smallest port leads, which makes set
    comparison decide orientation.  (The directed-edge set cannot: on a closed
    surface it already contains both directions of every edge, so reversing every
    face leaves it unchanged.)
    """
    canonical: list[tuple[int, int, int]] = []
    for face in faces:
        start = face.index(min(face))
        a, b, c = face[start:] + face[:start]
        canonical.append((a, b, c))
    return frozenset(canonical)


def carrier_automorphisms(
    carrier: IcosahedralCarrier | None = None,
    *,
    limit: int = 400,
) -> tuple[tuple[int, ...], ...]:
    """Return every adjacency-preserving permutation of the ports.

    The search is a backtracking extension that only places a port where its
    neighbourhood relation to the already-placed ports still matches, so the
    traversal is bounded by the group itself rather than by ``12!``.
    """
    carrier = carrier or icosahedral_carrier()
    neighbours = [set(carrier.neighbours(port)) for port in range(carrier.port_count)]
    found: list[tuple[int, ...]] = []

    def extend(images: list[int | None]) -> None:
        if len(found) > limit:
            return
        index = next((i for i, value in enumerate(images) if value is None), None)
        if index is None:
            found.append(tuple(value for value in images if value is not None))
            return
        used = {value for value in images if value is not None}
        for candidate in range(carrier.port_count):
            if candidate in used:
                continue
            if any(
                value is not None and (candidate in neighbours[value]) != (index in neighbours[i])
                for i, value in enumerate(images)
            ):
                continue
            images[index] = candidate
            extend(images)
            images[index] = None

    extend([None] * carrier.port_count)
    if len(found) > limit:
        raise AssertionError("the automorphism search did not terminate in the group")
    return tuple(found)


def automorphism_group_is_closed(carrier: IcosahedralCarrier | None = None) -> bool:
    """Whether the automorphisms are closed under composition."""
    carrier = carrier or icosahedral_carrier()
    group = carrier_automorphisms(carrier)
    members = set(group)
    size = carrier.port_count
    return all(
        tuple(left[right[i]] for i in range(size)) in members for left in group for right in group
    )


def orbit_sizes(carrier: IcosahedralCarrier | None = None) -> dict[str, int]:
    """Return the number of group orbits on ports, seams and faces.

    An orbit is the set of images of one cell under the whole group, so the count
    is how many distinct such sets exist.  All three counts are one here: the
    group is transitive on the twelve ports, on the thirty seams and on the
    twenty faces.
    """
    carrier = carrier or icosahedral_carrier()
    group = carrier_automorphisms(carrier)
    ports = {frozenset(permutation[i] for permutation in group) for i in range(carrier.port_count)}
    seams = {
        frozenset(frozenset((permutation[a], permutation[b])) for permutation in group)
        for a, b in carrier.edges
    }
    faces = {
        frozenset(frozenset(permutation[index] for index in face) for permutation in group)
        for face in carrier.faces
    }
    return {"ports": len(ports), "seams": len(seams), "faces": len(faces)}


def _orientation_class(
    carrier: IcosahedralCarrier | None, *, reversing: bool
) -> tuple[tuple[int, ...], ...]:
    reference = icosahedral_carrier()
    if carrier is None:
        carrier = reference
        faces = OPH_ORIENTED_FACES
    else:
        labels = carrier_isomorphism(reference, carrier)
        if labels is None:
            raise ValueError("carrier graph is not isomorphic to the OPH carrier")
        faces = tuple((labels[a], labels[b], labels[c]) for a, b, c in OPH_ORIENTED_FACES)

    # An isomorphism transports the coherent orientation, possibly reversing it
    # globally. Either choice gives the same preserving and reversing classes.
    target = _orientation(((a, c, b) for a, b, c in faces) if reversing else faces)
    return tuple(
        permutation
        for permutation in carrier_automorphisms(carrier)
        if _orientation((permutation[a], permutation[b], permutation[c]) for a, b, c in faces)
        == target
    )


def rotation_subgroup(carrier: IcosahedralCarrier | None = None) -> tuple[tuple[int, ...], ...]:
    """Return the automorphisms preserving the transported OPH face orientation."""
    return _orientation_class(carrier, reversing=False)


def reflection_subgroup(carrier: IcosahedralCarrier | None = None) -> tuple[tuple[int, ...], ...]:
    """Return the automorphisms reversing the transported OPH face orientation."""
    return _orientation_class(carrier, reversing=True)


def _commutant_dimension(basis: np.ndarray, group) -> int:
    """Count the dimensions of the space of matrices commuting with every group action.

    Each automorphism acts on the eigenspace basis as ``action = basis.T @ basis[perm]``;
    a real representation is irreducible exactly when the only matrices ``X`` with
    ``action @ X == X @ action`` for every group element are the scalars.  The
    commutator operators are stacked and the null-space dimension read off an SVD.
    """
    dim = basis.shape[1]
    stacked = np.empty((len(group) * dim * dim, dim * dim))
    row = 0
    for permutation in group:
        action = basis.T @ basis[list(permutation)]
        commutator = np.kron(np.eye(dim), action) - np.kron(action.T, np.eye(dim))
        stacked[row : row + dim * dim] = commutator.reshape(dim * dim, dim * dim)
        row += dim * dim
    singular_values = np.linalg.svd(stacked, compute_uv=False)
    tolerance = float(singular_values[0]) * 1e-8
    return int(np.sum(singular_values < tolerance))


def eigenspace_irreducibility(
    carrier: IcosahedralCarrier | None = None,
    *,
    probes: int = 4,
) -> dict[str, dict[str, int | bool]]:
    """Return, per eigenvalue, the dimension and whether the group acts irreducibly.

    Irreducibility is decided by the commutant: the representation is irreducible
    exactly when the only matrices commuting with every group action are the
    scalars, so the commutant is one-dimensional.  The orbit span of generic
    probe vectors is kept as an independent necessary check -- a cyclic action
    is implied by irreducibility, so a short orbit rank refutes it outright --
    and ``probes`` bounds how many deterministic seeds are tried per eigenspace.
    Supply a positive integer. Each nontrivial eigenspace uses the first
    ``probes`` seeds or the entire finite grid if it contains fewer seeds.
    """
    if isinstance(probes, bool) or not isinstance(probes, (int, np.integer)):
        raise TypeError("probes must be an integer")
    if probes < 1:
        raise ValueError("probes must be positive")
    carrier = carrier or icosahedral_carrier()
    group = carrier_automorphisms(carrier)
    laplacian = carrier.laplacian()
    eigenvalues, eigenvectors = np.linalg.eigh(laplacian)
    groups: dict[float, list[int]] = {}
    for index, value in enumerate(eigenvalues):
        groups.setdefault(round(float(value), 8), []).append(index)
    report: dict[str, dict[str, int | bool]] = {}
    for value, indices in sorted(groups.items()):
        dimension = len(indices)
        if dimension <= 1:
            report[f"{value:.6f}"] = {
                "dim": dimension,
                "orbit_rank": dimension,
                "commutant_dim": 1,
                "irreducible": True,
            }
            continue
        basis = eigenvectors[:, indices]
        commutant_dim = _commutant_dimension(basis, group)
        ranks: list[int] = []
        seeds = product((1.0, -0.5, 2.0), repeat=min(dimension, 3))
        for _, weights in zip(range(probes), seeds):
            seed = np.array(list(weights) + [0.0] * (dimension - len(weights)))[:dimension]
            if not np.any(seed):
                seed[0] = 1.0
            vector = basis @ seed
            orbit = np.array([vector[list(permutation)] for permutation in group])
            ranks.append(int(np.linalg.matrix_rank(orbit, tol=1e-7)))
        report[f"{value:.6f}"] = {
            "dim": dimension,
            "orbit_rank": max(ranks),
            "min_orbit_rank": min(ranks),
            "commutant_dim": commutant_dim,
            "irreducible": bool(commutant_dim == 1 and max(ranks) == dimension),
        }
    return report


class _Character(TypedDict):
    dim: int
    character_norm: Fraction
    irreducible: bool


class _EigenspaceCharacters(TypedDict):
    spectrum: tuple[tuple[Surd5, int], ...]
    eigenspaces: dict[str, _Character]
    dimensions: tuple[int, ...]
    projector_traces_sum_to_ports: bool
    characters_sum_to_permutation_character: bool
    permutation_character_norm: Fraction
    irreducible_constituents: int
    group_order: int


def eigenspace_characters(carrier: IcosahedralCarrier | None = None) -> _EigenspaceCharacters:
    """Decide irreducibility of each Laplacian eigenspace exactly, by characters.

    The integer Laplacian is checked to satisfy ``L (L - 6) (L^2 - 10 L + 20) = 0``,
    so its eigenvalues lie among ``0``, ``6`` and the roots ``5 +/- sqrt 5`` of the
    quadratic factor, which are checked in ``Q(sqrt 5)``.  The spectral projector
    onto each is the Lagrange polynomial ``prod (L - mu) / (lambda - mu)``
    evaluated exactly in that field, so its trace is the eigenspace dimension
    and ``chi(g) = trace(P_lambda Pi_g)`` is its character.  A real character
    belongs to an irreducible representation exactly when
    ``(1 / |G|) sum_g chi(g)^2 = 1``.

    The permutation character ``fix(g)`` gives a second, purely combinatorial
    count: ``(1 / |G|) sum_g fix(g)^2`` is the number of orbits on ordered
    port pairs, and it equals the number of irreducible constituents exactly
    when the permutation representation is multiplicity-free.  No floating
    point or singular-value threshold enters, unlike
    :func:`eigenspace_irreducibility`.
    """
    carrier = carrier or icosahedral_carrier()
    size = carrier.port_count
    adjacency = carrier.adjacency_matrix().astype(int).tolist()
    laplacian = [
        [(sum(adjacency[i]) if i == j else 0) - adjacency[i][j] for j in range(size)]
        for i in range(size)
    ]

    def multiply(left: list[list], right: list[list]) -> list[list]:
        return [
            [
                sum(
                    (left[i][k] * right[k][j] for k in range(size) if left[i][k] != 0),
                    0 * right[0][0],
                )
                for j in range(size)
            ]
            for i in range(size)
        ]

    def shifted(value: object) -> list[list]:
        return [
            [laplacian[i][j] - (value if i == j else 0) for j in range(size)] for i in range(size)
        ]

    square = multiply(laplacian, laplacian)
    quadratic = [
        [square[i][j] - 10 * laplacian[i][j] + (20 if i == j else 0) for j in range(size)]
        for i in range(size)
    ]
    annihilator = multiply(multiply(laplacian, shifted(6)), quadratic)
    if any(value != 0 for row in annihilator for value in row):
        raise AssertionError("the carrier Laplacian must satisfy its spectral polynomial")
    eigenvalues = (
        Surd5.of(0),
        Surd5(Fraction(5), Fraction(-1)),
        Surd5.of(6),
        Surd5(Fraction(5), Fraction(1)),
    )
    if any(value * value - 10 * value + 20 != 0 for value in eigenvalues[1::2]):
        raise AssertionError(
            "5 +/- sqrt 5 must be the roots of the quadratic factor"
        )  # pragma: no cover
    group = carrier_automorphisms(carrier)
    identity_trace = Surd5.of(0)
    characters: dict[str, tuple[Surd5, ...]] = {}
    report: dict[str, _Character] = {}
    for value in eigenvalues:
        others = [mu for mu in eigenvalues if mu != value]
        projector = [[Surd5.of(int(i == j)) for j in range(size)] for i in range(size)]
        scale = Surd5.of(1)
        for mu in others:
            projector = multiply(
                projector, [[Surd5.of(entry) for entry in row] for row in shifted(mu)]
            )
            scale = scale * (value - mu)
        projector = [[entry / scale for entry in row] for row in projector]
        dimension = sum((projector[i][i] for i in range(size)), Surd5.of(0))
        identity_trace = identity_trace + dimension
        character = tuple(
            sum((projector[i][permutation[i]] for i in range(size)), Surd5.of(0))
            for permutation in group
        )
        characters[str(value)] = character
        norm = sum((entry * entry for entry in character), Surd5.of(0)) / len(group)
        if not (dimension.is_rational() and dimension.a.denominator == 1 and norm.is_rational()):
            raise AssertionError(
                "a projector trace and a character norm must be rational"
            )  # pragma: no cover
        report[str(value)] = {
            "dim": int(dimension.a),
            "character_norm": norm.a,
            "irreducible": norm == 1,
        }
    fixed = [sum(1 for i in range(size) if permutation[i] == i) for permutation in group]
    return {
        "spectrum": tuple(
            (value, report[str(value)]["dim"]) for value in eigenvalues if report[str(value)]["dim"]
        ),
        "eigenspaces": report,
        "dimensions": tuple(entry["dim"] for entry in report.values()),
        "projector_traces_sum_to_ports": identity_trace == size,
        "characters_sum_to_permutation_character": all(
            sum((characters[key][index] for key in characters), Surd5.of(0)) == fixed[index]
            for index in range(len(group))
        ),
        "permutation_character_norm": Fraction(sum(count * count for count in fixed), len(group)),
        "irreducible_constituents": len(report),
        "group_order": len(group),
    }


def descent_outcome_multiset(
    configuration: tuple[int, ...], carrier: IcosahedralCarrier | None = None
) -> dict[str, int]:
    """Return how the two coin outcomes per seam divide for a configuration.

    Strict descents lower the seam energy, zero descents leave it unchanged with
    a changed configuration, and no-ops leave the configuration alone.  The
    classification is computed from the law itself on the supplied carrier's
    seams. The configuration is indexed by that carrier's port labels.
    """
    carrier = carrier or icosahedral_carrier()
    outcomes = {"strict": 0, "zero": 0, "noop": 0}
    for seam in carrier.edges:
        for coin in (0, 1):
            outcome = classify_native_outcome(configuration, seam, coin)
            outcomes[outcome["kind"]] += 1
    return outcomes


def law_equivariance(carrier: IcosahedralCarrier | None = None) -> dict[str, object]:
    """Whether the native outcome census is invariant under the whole automorphism group.

    Every configuration's outcome multiset is compared against the multiset of
    every relabelled configuration, so a single symmetry-breaking witness would
    make the result false.
    """
    carrier = carrier or icosahedral_carrier()
    group = carrier_automorphisms(carrier)
    configurations = carrier.shell_configurations(total=2)
    outcomes = {
        configuration: descent_outcome_multiset(configuration, carrier)
        for configuration in configurations
    }
    invariant = True
    witness: tuple[tuple[int, ...], tuple[int, ...]] | None = None
    for permutation in group:
        for configuration in configurations:
            moved = tuple(configuration[index] for index in permutation)
            if outcomes[configuration] != outcomes[moved]:
                invariant = False
                witness = (configuration, moved)
                break
        if not invariant:
            break
    orbits = {
        frozenset(tuple(configuration[index] for index in permutation) for permutation in group)
        for configuration in configurations
    }
    return {
        "invariant": invariant,
        "configurations": len(configurations),
        "group_order": len(group),
        "orbits": len(orbits),
        "distinct_outcome_multisets": len(
            {tuple(sorted(outcome.items())) for outcome in outcomes.values()}
        ),
        "witness": witness,
    }


def transition_equivariance(carrier: IcosahedralCarrier | None = None) -> dict[str, object]:
    """Whether every single native transition commutes with every automorphism.

    :func:`law_equivariance` compares outcome counts; this compares the
    transitions themselves.  For an automorphism ``pi`` acting by
    ``(pi . x)_i = x_{pi(i)}``, the oriented seam ``(a, b)`` of ``x`` corresponds
    to ``(pi^-1(a), pi^-1(b))`` of ``pi . x``, and equivariance says the repair
    of the moved configuration on the moved seam, with the same coin, is the
    moved result.  All automorphisms, all total-two configurations, both
    orientations of every seam and both coins are checked.
    """
    from .repair import native_repair

    carrier = carrier or icosahedral_carrier()
    group = carrier_automorphisms(carrier)
    configurations = list(carrier.shell_configurations(total=2))
    oriented = [(a, b) for a, b in carrier.edges] + [(b, a) for a, b in carrier.edges]
    table: dict[tuple[tuple[int, ...], tuple[int, int], int], tuple[int, ...]] = {}
    for configuration in configurations:
        for seam in oriented:
            for coin in (0, 1):
                table[(configuration, seam, coin)] = tuple(
                    native_repair(configuration, seam, coin).after
                )
    checks = 0
    for permutation in group:
        inverse = [0] * len(permutation)
        for index, image in enumerate(permutation):
            inverse[image] = index
        for configuration in configurations:
            moved = tuple(configuration[index] for index in permutation)
            for a, b in oriented:
                seam = (inverse[a], inverse[b])
                for coin in (0, 1):
                    after = table[(configuration, (a, b), coin)]
                    expected = tuple(after[index] for index in permutation)
                    if table[(moved, seam, coin)] != expected:
                        return {
                            "equivariant": False,
                            "checks": checks,
                            "witness": (permutation, configuration, (a, b), coin),
                        }
                    checks += 1
    return {"equivariant": True, "checks": checks, "witness": None}
