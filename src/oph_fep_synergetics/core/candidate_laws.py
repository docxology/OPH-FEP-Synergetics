"""Finite one-cell calculations for the earlier OPH comparison laws.

The earlier executable model (``model/executable_model``) fixes one cell, the
twelve-port carrier with the thirty seams of ``CELL_SEAMS``, and lets several
candidate laws act on it (``model/candidate_laws/CANDIDATE.md``).  This module
reimplements, with attribution and from the Apache-2.0 code only, the parts of
those laws whose one-cell generators are finite and exactly analysable:

* the fair-coin repair control on the binary shell and the sharp SWAP comparison
  ``rho -> (rho + S rho S) / 2`` of the Mamenas--Visser comparison lemmas
  (``ComparisonGreen.swap_branch_sum`` and ``measured_pair_mean``);
* the contrast write of the contrast-memory reference law
  (``contrast_memory_spherical_v1/law.py``: ``native_event``,
  ``_write_pattern``) and the classical channel left after tracing out the
  seam memory;
* the free exchange ``(1/2) sum_e (I - SWAP_e)`` shared by contrast memory,
  Interval Echo and the bare-hopping control (``sectors.PairSector``), with the
  bare-hopping first seam read after one exchange-time unit
  (``null_hopping/replay.py``: ``pair_readout``);
* the commuting-moves hypothesis of OPH's Lean confluence theorem
  (``Primitives.lean``: ``confluence_of_commuting_enabled_moves``) tested on the
  native moves;
* the Mamenas--Visser seam service (``mamenas_visser/candidate.py``:
  ``port_vectors``, ``generators``, ``seam_terms``, ``seam_unitary``) and the
  sector labels it cannot change;
* the scalar channel's seam--wedge law and its four-port cage
  (``scalar_channel/carrier.py``: ``load_source``;
  ``experiments/cage/construction.py``: ``incidences``, ``rings``,
  ``ring_profile``, ``line_graph_identity``);
* the comparison Green numbers ``1 / (10 d) - 4 / 45``
  (``ComparisonGreen.nonzero_hop``).

The coauthor edition registers the binary fair-coin kernel. The other
historical calculations remain callable for reproduction.
No OPH data, ledger or result file is read.  Counts, ranks, determinants and
probabilities are exact (``fractions.Fraction`` or
:class:`~oph_fep_synergetics.geometry.exact.Surd5`); where a float route stands
beside an exact one it is labelled as a measurement.
"""

from __future__ import annotations

import itertools
import math
from collections import Counter
from copy import deepcopy
from fractions import Fraction
from functools import lru_cache
from typing import Callable, Mapping, Sequence, TypeVar, overload

import numpy as np

from ..geometry.exact import Surd5, exact_icosahedron_vertices
from .carrier import IcosahedralCarrier, icosahedral_carrier
from .network import _isomorphism_backtrack
from .repair import native_event, native_repair

State = tuple[int, ...]
Field = TypeVar("Field", Fraction, Surd5)

__all__ = [
    "BARE_HOPPING_PUBLISHED",
    "CAGE_CLOCK_PUBLISHED",
    "bare_hopping_read_curve",
    "cage_flat_band_census",
    "cage_seam_levels",
    "comparison_green_census",
    "comparison_native_kernel_census",
    "commuting_moves_census",
    "contrast_write_census",
    "exchange_role_census",
    "free_exchange_census",
    "null_hopping_census",
    "one_load_role_spectra",
    "sector_service_census",
]

#: The bare-hopping control's published separated-pair first read after one
#: exchange-time unit from the adjacent pair ``(0, 1)``, at ``kappa = 0`` and,
#: for comparison, at the reference law's ``kappa = 8``.  Quoted with its
#: identifier (``model/candidate_laws/null_hopping/README.md``, two-load
#: discriminator table) so the probe can compare; the value is never used to
#: compute anything.
BARE_HOPPING_PUBLISHED: dict[int, str] = {0: "0.459486341793", 8: "0.007388114538"}

#: The scalar channel's cage clock frequency as the candidate register prints
#: it (``model/candidate_laws/CANDIDATE.md``, scalar channel row), in its
#: supplied reference units.  The register states a measured mean with a
#: standard error; the cage README states the law value ``2 sqrt 6``.
CAGE_CLOCK_PUBLISHED = "4.89898"


# ---------------------------------------------------------------------------
# Shared exact linear algebra
# ---------------------------------------------------------------------------


def _rank(matrix: Sequence[Sequence[Field]]) -> int:
    """Return the rank of a matrix over Q or Q(sqrt 5) by exact elimination."""
    rows = [list(row) for row in matrix]
    if not rows:
        return 0
    width = len(rows[0])
    rank = 0
    for column in range(width):
        pivot = next((r for r in range(rank, len(rows)) if rows[r][column] != 0), None)
        if pivot is None:
            continue
        rows[rank], rows[pivot] = rows[pivot], rows[rank]
        head = rows[rank][column]
        for r in range(rank + 1, len(rows)):
            entry = rows[r][column]
            if entry != 0:
                factor = entry / head
                rows[r] = [x - factor * y for x, y in zip(rows[r], rows[rank])]
        rank += 1
        if rank == len(rows):
            break
    return rank


def _integer_rank(matrix: Sequence[Sequence[int]]) -> int:
    """Return the rank over Q of an integer matrix by fraction-free elimination."""
    rows = [list(map(int, row)) for row in matrix]
    if not rows:
        return 0
    width = len(rows[0])
    rank = 0
    previous = 1
    for column in range(width):
        pivot = next((r for r in range(rank, len(rows)) if rows[r][column] != 0), None)
        if pivot is None:
            continue
        rows[rank], rows[pivot] = rows[pivot], rows[rank]
        head = rows[rank][column]
        for r in range(rank + 1, len(rows)):
            entry = rows[r][column]
            rows[r] = [(head * x - entry * y) // previous for x, y in zip(rows[r], rows[rank])]
        previous = head
        rank += 1
        if rank == len(rows):
            break
    return rank


_Entry = TypeVar("_Entry", int, Surd5)


def _matmul(
    left: Sequence[Sequence[_Entry]], right: Sequence[Sequence[_Entry]]
) -> list[list[_Entry]]:
    columns = list(zip(*right))
    return [
        [sum((a * b for a, b in zip(row, column)), start=0 * row[0]) for column in columns]
        for row in left
    ]


@overload
def _identity(size: int, one: int = 1) -> list[list[int]]: ...


@overload
def _identity(size: int, one: Surd5) -> list[list[Surd5]]: ...


def _identity(size: int, one: int | Surd5 = 1) -> Sequence[Sequence[int | Surd5]]:
    zero = one - one
    return [[one if i == j else zero for j in range(size)] for i in range(size)]


def _seams(carrier: IcosahedralCarrier) -> tuple[tuple[int, int], ...]:
    return carrier.edges


def _laplacian_integers(carrier: IcosahedralCarrier) -> list[list[int]]:
    size = carrier.port_count
    laplacian = [[0] * size for _ in range(size)]
    for a, b in carrier.edges:
        laplacian[a][a] += 1
        laplacian[b][b] += 1
        laplacian[a][b] -= 1
        laplacian[b][a] -= 1
    return laplacian


def _swap(state: State, a: int, b: int) -> State:
    swapped = list(state)
    swapped[a], swapped[b] = swapped[b], swapped[a]
    return tuple(swapped)


def _graph_distances(carrier: IcosahedralCarrier) -> list[list[int]]:
    size = carrier.port_count
    neighbours = [set(carrier.neighbours(port)) for port in range(size)]
    distances = []
    for source in range(size):
        row = [-1] * size
        row[source] = 0
        frontier = [source]
        while frontier:
            nxt = []
            for port in frontier:
                for other in neighbours[port]:
                    if row[other] < 0:
                        row[other] = row[port] + 1
                        nxt.append(other)
            frontier = nxt
        distances.append(row)
    return distances


#: The carrier's four Laplacian eigenvalues in Q(sqrt 5), with multiplicities.
_LAPLACIAN_EIGENVALUES: tuple[tuple[Surd5, int], ...] = (
    (Surd5.of(0), 1),
    (Surd5(Fraction(5), Fraction(-1)), 3),
    (Surd5.of(6), 5),
    (Surd5(Fraction(5), Fraction(1)), 3),
)


def _exact_multiplicities(
    matrix: Sequence[Sequence[Fraction]], eigenvalues: Sequence[Surd5]
) -> dict[str, int]:
    """Nullity of ``M - lambda I`` over Q(sqrt 5) for each proposed eigenvalue."""
    size = len(matrix)
    shifted_base = [[Surd5.of(entry) for entry in row] for row in matrix]
    result = {}
    for value in eigenvalues:
        shifted = [
            [entry - value if i == j else entry for j, entry in enumerate(row)]
            for i, row in enumerate(shifted_base)
        ]
        result[str(value)] = size - _rank(shifted)
    return result


# ---------------------------------------------------------------------------
# 1. The native fair kernel is the averaged SWAP comparison
# ---------------------------------------------------------------------------


def _native_kernel(states: Sequence[State], carrier: IcosahedralCarrier) -> list[list[Fraction]]:
    """Row-stochastic kernel of one uniform (seam, coin) native draw."""
    index = {state: i for i, state in enumerate(states)}
    seams = _seams(carrier)
    weight = Fraction(1, 2 * len(seams))
    kernel = [[Fraction(0)] * len(states) for _ in states]
    for i, state in enumerate(states):
        for seam in seams:
            for coin in (0, 1):
                kernel[i][index[native_repair(state, seam, coin).after]] += weight
    return kernel


def _comparison_kernel(
    states: Sequence[State], carrier: IcosahedralCarrier
) -> list[list[Fraction]]:
    """``(1/|E|) sum_e (I + S_e) / 2`` on classical states, built from permutations only."""
    index = {state: i for i, state in enumerate(states)}
    seams = _seams(carrier)
    weight = Fraction(1, 2 * len(seams))
    kernel = [[Fraction(0)] * len(states) for _ in states]
    for i, state in enumerate(states):
        for a, b in seams:
            kernel[i][i] += weight
            kernel[i][index[_swap(state, a, b)]] += weight
    return kernel


def _one_load_states(carrier: IcosahedralCarrier) -> tuple[State, ...]:
    size = carrier.port_count
    return tuple(tuple(1 if port == p else 0 for port in range(size)) for p in range(size))


def comparison_native_kernel_census() -> dict[str, object]:
    """Compare the native fair kernel with the averaged SWAP comparison.

    On the 66 binary configurations a seam with one occupied end moves the unit
    on one coin and keeps it on the other, and a seam with zero or two units is
    left alone, so the fair native draw is the lazy interchange
    ``(I + S_e) / 2`` averaged over seams.  The comparison side is built from
    port permutations alone, without the native seam event.  The one-load restriction
    is ``I - L / 60``; its spectrum is checked by exact nullities over
    Q(sqrt 5) and, separately, by a floating-point eigensolver.
    """
    return deepcopy(_comparison_native_kernel_census())


@lru_cache(maxsize=None)
def _comparison_native_kernel_census() -> dict[str, object]:
    carrier = icosahedral_carrier()
    states = carrier.binary_shell_configurations()
    native = _native_kernel(states, carrier)
    comparison = _comparison_kernel(states, carrier)
    size = len(states)
    entries_equal = sum(
        1 for i in range(size) for j in range(size) if native[i][j] == comparison[i][j]
    )
    census = Counter(entry for row in native for entry in row if entry != 0)
    seam_set = set(_seams(carrier))
    stays = {
        "adjacent": {
            native[i][i]
            for i, s in enumerate(states)
            if tuple(p for p in range(12) if s[p]) in seam_set
        },
        "separated": {
            native[i][i]
            for i, s in enumerate(states)
            if tuple(p for p in range(12) if s[p]) not in seam_set
        },
    }
    hops = {native[i][j] for i in range(size) for j in range(size) if i != j and native[i][j] != 0}
    row_sums = {sum(row) for row in native}
    column_sums = {sum(native[i][j] for i in range(size)) for j in range(size)}
    symmetric = all(native[i][j] == native[j][i] for i in range(size) for j in range(size))

    shell = carrier.shell_configurations(total=2)
    shell_native = _native_kernel(shell, carrier)
    shell_comparison = _comparison_kernel(shell, carrier)
    differing_rows = sum(1 for left, right in zip(shell_native, shell_comparison) if left != right)
    doubled_rows = sum(1 for state in shell if max(state) == 2)

    one_load = _one_load_states(carrier)
    restriction = _native_kernel(one_load, carrier)
    laplacian = _laplacian_integers(carrier)
    expected = [
        [(1 if i == j else 0) - Fraction(laplacian[i][j], 60) for j in range(12)] for i in range(12)
    ]
    eigenvalues = (
        Surd5.of(1),
        Surd5(Fraction(11, 12), Fraction(1, 60)),
        Surd5(Fraction(9, 10)),
        Surd5(Fraction(11, 12), Fraction(-1, 60)),
    )
    multiplicities = _exact_multiplicities(restriction, eigenvalues)
    measured = np.sort(np.linalg.eigvalsh(np.array(restriction, dtype=float)))
    predicted = np.sort(
        np.repeat(
            [float(value) for value in eigenvalues], [multiplicities[str(v)] for v in eigenvalues]
        )
    )
    return {
        "binary_states": size,
        "kernel_entries": size * size,
        "entries_equal": entries_equal,
        "entry_census": {str(value): count for value, count in sorted(census.items())},
        "stay_adjacent": tuple(str(value) for value in sorted(stays["adjacent"])),
        "stay_separated": tuple(str(value) for value in sorted(stays["separated"])),
        "move_probabilities": tuple(str(value) for value in sorted(hops)),
        "zero_entries": size * size - sum(census.values()),
        "row_sums": tuple(str(value) for value in sorted(row_sums)),
        "column_sums": tuple(str(value) for value in sorted(column_sums)),
        "symmetric": symmetric,
        "full_shell_rows_differing": differing_rows,
        "full_shell_doubled_rows": doubled_rows,
        "one_load_restriction_is_I_minus_L_over_60": restriction == expected,
        "one_load_multiplicities": multiplicities,
        "one_load_multiplicity_sequence": tuple(multiplicities.values()),
        "one_load_eigenvalue_float_error": float(np.max(np.abs(measured - predicted))),
    }


# ---------------------------------------------------------------------------
# 2. The contrast write traced over its memory is native repair
# ---------------------------------------------------------------------------

_SOURCE_LOADS: tuple[tuple[int, int], ...] = tuple((a, b) for a in range(3) for b in range(3))
_LABELS: tuple[tuple[int, int], ...] = tuple((c, d) for c in (0, 1) for d in range(-2, 3))


def _write_pattern() -> list[list[int]]:
    """The integer matrix ``sqrt(2) W`` (90 x 9), record index first, loads second."""
    pattern = [[0] * len(_SOURCE_LOADS) for _ in range(len(_LABELS) * len(_SOURCE_LOADS))]
    for column, (a, b) in enumerate(_SOURCE_LOADS):
        for coin in (0, 1):
            output = native_event(a, b, coin)
            row = _LABELS.index((coin, a - b)) * len(_SOURCE_LOADS) + _SOURCE_LOADS.index(output)
            pattern[row][column] += 1
    return pattern


def _kraus_patterns() -> list[list[list[int]]]:
    """``sqrt(2) K_l`` for each memory label ``l``: ``K_l = (<l| x I) W``."""
    pattern = _write_pattern()
    width = len(_SOURCE_LOADS)
    return [
        [pattern[label * width + output] for output in range(width)]
        for label in range(len(_LABELS))
    ]


def _reduced_channel(
    kraus: Sequence[Sequence[Sequence[int]]], i: int, j: int
) -> list[list[Fraction]]:
    """``sum_l K_l |i><j| K_l^T`` with ``K_l = pattern / sqrt 2``, exactly."""
    width = len(_SOURCE_LOADS)
    output = [[Fraction(0)] * width for _ in range(width)]
    for operator in kraus:
        for y in range(width):
            left = operator[y][i]
            if left == 0:
                continue
            for z in range(width):
                right = operator[z][j]
                if right:
                    output[y][z] += Fraction(left * right, 2)
    return output


def _native_seam_distribution(state: State, seam: tuple[int, int]) -> Counter:
    return Counter(native_repair(state, seam, coin).after for coin in (0, 1))


def contrast_write_census() -> dict[str, object]:
    """Trace the contrast write over the seam memory and compare with native repair.

    The write is the isometry ``W |a, b> = 2^(-1/2) sum_c |c, a - b> |y_c>``.
    Tracing out the eleven-state memory leaves the Kraus family
    ``K_l = (<l| x I) W``.  On a diagonal input the channel returns the
    fair-coin native distribution, which the second route reads from this
    package's :func:`~oph_fep_synergetics.core.repair.native_repair`; an
    off-diagonal input survives only between load pairs with the same signed
    contrast, the quantity the memory records.
    """
    return _contrast_write_census().copy()


@lru_cache(maxsize=None)
def _contrast_write_census() -> dict[str, object]:
    pattern = _write_pattern()
    width = len(_SOURCE_LOADS)
    gram = [
        [sum(pattern[r][i] * pattern[r][j] for r in range(len(pattern))) for j in range(width)]
        for i in range(width)
    ]
    isometry = all(gram[i][j] == (2 if i == j else 0) for i in range(width) for j in range(width))
    kraus = _kraus_patterns()
    nonzero_kraus = sum(1 for operator in kraus if any(any(row) for row in operator))
    completeness = [[Fraction(0)] * width for _ in range(width)]
    for operator in kraus:
        for i in range(width):
            for j in range(width):
                completeness[i][j] += Fraction(
                    sum(operator[y][i] * operator[y][j] for y in range(width)), 2
                )
    complete = all(
        completeness[i][j] == (1 if i == j else 0) for i in range(width) for j in range(width)
    )

    basis_matches = 0
    for i, (a, b) in enumerate(_SOURCE_LOADS):
        output = _reduced_channel(kraus, i, i)
        expected = _native_seam_distribution((a, b), (0, 1))
        diagonal = {_SOURCE_LOADS[y]: output[y][y] for y in range(width) if output[y][y] != 0}
        off_diagonal = any(output[y][z] != 0 for y in range(width) for z in range(width) if y != z)
        if not off_diagonal and diagonal == {
            loads: Fraction(count, 2) for loads, count in expected.items()
        }:
            basis_matches += 1

    carrier = icosahedral_carrier()
    shell = carrier.shell_configurations(total=2)
    lifted_matches = 0
    lifted_pairs = 0
    channel_rows = {i: _reduced_channel(kraus, i, i) for i in range(width)}
    for state in shell:
        for a, b in _seams(carrier):
            lifted_pairs += 1
            local = _SOURCE_LOADS.index((state[a], state[b]))
            output = channel_rows[local]
            predicted: dict[State, Fraction] = {}
            for y in range(width):
                if output[y][y] != 0:
                    after = list(state)
                    after[a], after[b] = _SOURCE_LOADS[y]
                    predicted[tuple(after)] = (
                        predicted.get(tuple(after), Fraction(0)) + output[y][y]
                    )
            native = _native_seam_distribution(state, (a, b))
            if predicted == {loads: Fraction(count, 2) for loads, count in native.items()}:
                lifted_matches += 1

    surviving = []
    for i, j in itertools.combinations(range(width), 2):
        output = _reduced_channel(kraus, i, j)
        if any(entry != 0 for row in output for entry in row):
            surviving.append((_SOURCE_LOADS[i], _SOURCE_LOADS[j]))
    same_contrast = sorted(
        (left, right)
        for left, right in itertools.combinations(_SOURCE_LOADS, 2)
        if left[0] - left[1] == right[0] - right[1]
    )
    return {
        "load_states": width,
        "memory_states": 1 + len(_LABELS),
        "write_is_isometry": isometry,
        "kraus_operators": len(kraus),
        "nonzero_kraus_operators": nonzero_kraus,
        "kraus_family_complete": complete,
        "basis_inputs_matching_native": basis_matches,
        "state_seam_pairs": lifted_pairs,
        "state_seam_pairs_matching_native": lifted_matches,
        "input_coherences": width * (width - 1) // 2,
        "surviving_coherences": len(surviving),
        "surviving_pairs_share_contrast": sorted(surviving) == same_contrast,
    }


# ---------------------------------------------------------------------------
# 3 and 4. The free exchange: load energy, and the roles of one Laplacian
# ---------------------------------------------------------------------------


def _exchange_generator(states: Sequence[State], carrier: IcosahedralCarrier) -> list[list[int]]:
    """``sum_e (I - S_e)`` on a set of load configurations closed under swaps."""
    index = {state: i for i, state in enumerate(states)}
    generator = [[0] * len(states) for _ in states]
    for i, state in enumerate(states):
        for a, b in _seams(carrier):
            j = index[_swap(state, a, b)]
            generator[i][i] += 1
            generator[j][i] -= 1
    return generator


def free_exchange_census() -> dict[str, object]:
    """Compare the free exchange with native repair on the 78-state two-load cell.

    The free generator ``sum_e (I - S_e)`` permutes loads, so it commutes with
    every symmetric function of them, in particular with ``sum n^2``: the
    commutator is computed as an integer matrix and, separately, every one of
    the 2340 swaps is checked.  Native repair lowers ``(1/2) sum n^2`` by one
    on each branch that splits a doubled load.  The agreement energy
    ``sum_e (n_a - n_b)^2`` equals ``n^T L n``, the carrier's quadratic form.
    """
    return deepcopy(_free_exchange_census())


@lru_cache(maxsize=None)
def _free_exchange_census() -> dict[str, object]:
    carrier = icosahedral_carrier()
    states = carrier.shell_configurations(total=2)
    generator = _exchange_generator(states, carrier)
    squares = [sum(load * load for load in state) for state in states]
    size = len(states)
    commutator_zero = all(
        generator[i][j] * squares[j] == squares[i] * generator[i][j]
        for i in range(size)
        for j in range(size)
    )
    swaps_preserving = sum(
        1
        for state in states
        for a, b in _seams(carrier)
        if sum(x * x for x in _swap(state, a, b)) == sum(x * x for x in state)
    )
    branch_changes: Counter[Fraction] = Counter()
    for state in states:
        for seam in _seams(carrier):
            for coin in (0, 1):
                step = native_repair(state, seam, coin)
                branch_changes[step.energy_after - step.energy_before] += 1
    laplacian = carrier.laplacian()
    agreement: Counter[int] = Counter()
    quadratic_matches = 0
    for state in states:
        direct = sum((state[a] - state[b]) ** 2 for a, b in _seams(carrier))
        vector = np.array(state, dtype=float)
        quadratic = float(vector @ laplacian @ vector)
        quadratic_matches += int(abs(quadratic - direct) < 1e-12)
        agreement[direct] += 1
    return {
        "states": size,
        "commutes_with_sum_of_squares": commutator_zero,
        "swaps": size * carrier.seam_count,
        "swaps_preserving_sum_of_squares": swaps_preserving,
        "native_branches": sum(branch_changes.values()),
        "native_energy_changes": {
            str(change): count for change, count in sorted(branch_changes.items())
        },
        "strict_branches": sum(count for change, count in branch_changes.items() if change < 0),
        "agreement_equals_quadratic_form": quadratic_matches,
        "agreement_census": dict(sorted(agreement.items())),
        "agreement_values": tuple(sorted(agreement)),
        "agreement_counts": tuple(agreement[value] for value in sorted(agreement)),
    }


def exchange_role_census() -> dict[str, object]:
    """Read one carrier Laplacian as a Hamiltonian, a repair generator and a precision.

    On one load the free exchange ``sum_e (I - S_e)`` is the carrier Laplacian
    ``L``, so the free generator of contrast memory, Interval Echo and the
    bare-hopping control is ``L / 2``.  The mean one-load operator of native repair
    is ``I - L / 60``.  The contrast-memory agreement term with OPH's degree
    correction, ``sum_e (n_a - n_b)^2 + sum_v (6 - d_v) n_v^2``, is ``6`` on
    every one-load state, so the agreement energy only shifts the one-load
    spectrum.  The spectrum of ``L / 2`` is checked by exact nullities over
    Q(sqrt 5) and by a floating-point eigensolver.
    """
    return deepcopy(_exchange_role_census())


@lru_cache(maxsize=None)
def _exchange_role_census() -> dict[str, object]:
    carrier = icosahedral_carrier()
    one_load = _one_load_states(carrier)
    exchange = _exchange_generator(one_load, carrier)
    laplacian = _laplacian_integers(carrier)
    hamiltonian = [[Fraction(entry, 2) for entry in row] for row in exchange]
    halves = tuple(Surd5(value.a / 2, value.b / 2) for value, _ in _LAPLACIAN_EIGENVALUES)
    multiplicities = _exact_multiplicities(hamiltonian, halves)
    repair = _native_kernel(one_load, carrier)
    mean_repair = all(
        repair[i][j] == (1 if i == j else 0) - Fraction(laplacian[i][j], 60)
        for i in range(12)
        for j in range(12)
    )
    degrees = [carrier.degree(port) for port in range(carrier.port_count)]
    agreement = {
        sum((state[a] - state[b]) ** 2 for a, b in _seams(carrier))
        + sum((6 - degrees[v]) * state[v] ** 2 for v in range(carrier.port_count))
        for state in one_load
    }
    measured = np.sort(np.linalg.eigvalsh(np.array(hamiltonian, dtype=float)))
    predicted = np.sort(
        np.repeat([float(v) for v in halves], [multiplicities[str(v)] for v in halves])
    )
    return {
        "one_load_exchange_is_laplacian": exchange == laplacian,
        "hamiltonian_multiplicities": multiplicities,
        "hamiltonian_multiplicity_sequence": tuple(multiplicities.values()),
        "hamiltonian_float_error": float(np.max(np.abs(measured - predicted))),
        "mean_repair_is_I_minus_L_over_60": mean_repair,
        "one_load_agreement_values": tuple(sorted(agreement)),
    }


def one_load_role_spectra() -> dict[str, tuple[tuple[Surd5, int], ...]]:
    """The one-load spectra of the carrier Laplacian's three roles, exactly.

    Each role sends a Laplacian eigenvalue ``lambda`` to its own eigenvalue: the
    interface precision ``L`` keeps it, the free-exchange Hamiltonian ``L / 2``
    halves it, and the mean native repair update ``I - L / 60`` takes
    ``1 - lambda / 60``.  Every multiplicity is an exact nullity over
    Q(sqrt 5) of the role's own matrix: the precision from the carrier's seams,
    the Hamiltonian from the one-load exchange generator, and the repair update
    from the kernel of the native seam event.  Rows follow the Laplacian
    eigenvalues in increasing order.
    """
    return _one_load_role_spectra().copy()


@lru_cache(maxsize=None)
def _one_load_role_spectra() -> dict[str, tuple[tuple[Surd5, int], ...]]:
    carrier = icosahedral_carrier()
    one_load = _one_load_states(carrier)
    matrices = {
        "precision": [[Fraction(entry) for entry in row] for row in _laplacian_integers(carrier)],
        "hamiltonian": [
            [Fraction(entry, 2) for entry in row] for row in _exchange_generator(one_load, carrier)
        ],
        "repair": _native_kernel(one_load, carrier),
    }
    maps = {
        "precision": lambda value: value,
        "hamiltonian": lambda value: value * Fraction(1, 2),
        "repair": lambda value: Surd5.of(1) - value * Fraction(1, 60),
    }
    spectra = {}
    for role, matrix in matrices.items():
        values = [maps[role](value) for value, _ in _LAPLACIAN_EIGENVALUES]
        nullities = _exact_multiplicities(matrix, values)
        spectra[role] = tuple((value, nullities[str(value)]) for value in values)
    return spectra


# ---------------------------------------------------------------------------
# 5. The commuting-moves hypothesis of the Lean confluence theorem
# ---------------------------------------------------------------------------


def _move_result(state: State, seam: tuple[int, int], coin: int, gated: bool) -> State:
    a, b = seam
    if gated and abs(state[a] - state[b]) < 2:
        return state
    return native_repair(state, seam, coin).after


def _move_census(gated: bool) -> tuple[int, int]:
    carrier = icosahedral_carrier()
    moves = [(seam, coin) for seam in _seams(carrier) for coin in (0, 1)]
    enabled_pairs = 0
    noncommuting = 0
    for state in carrier.shell_configurations(total=2):
        enabled = [move for move in moves if _move_result(state, *move, gated) != state]
        for first, second in itertools.combinations(enabled, 2):
            enabled_pairs += 1
            one = _move_result(_move_result(state, *second, gated), *first, gated)
            two = _move_result(_move_result(state, *first, gated), *second, gated)
            noncommuting += int(one != two)
    return enabled_pairs, noncommuting


def _move_closed_forms() -> dict[str, int]:
    """The same counts from the carrier's local structure, without running a move.

    A doubled port has five seams, each enabled on both coins.  Gated, the
    second repair at a shared port is switched off, so the four coin choices
    of two distinct seams never commute.  Ungated, a binary unit has one
    enabled coin per empty neighbour; two moves fail to commute when they move
    the same unit or move both units onto one common neighbour, and at a
    doubled port only the coin pair that sends both units outward commutes.
    """
    carrier = icosahedral_carrier()
    neighbours = [set(carrier.neighbours(port)) for port in range(12)]
    degree = 5
    gated_enabled = 12 * math.comb(2 * degree, 2)
    gated_noncommuting = 12 * math.comb(degree, 2) * 4
    ungated_enabled = 12 * math.comb(2 * degree, 2)
    ungated_noncommuting = 12 * math.comb(degree, 2) * 3
    for u, v in itertools.combinations(range(12), 2):
        free_u = len(neighbours[u] - {v})
        free_v = len(neighbours[v] - {u})
        ungated_enabled += math.comb(free_u + free_v, 2)
        ungated_noncommuting += math.comb(free_u, 2) + math.comb(free_v, 2)
        ungated_noncommuting += len((neighbours[u] & neighbours[v]) - {u, v})
    return {
        "gated_enabled_pairs": gated_enabled,
        "gated_noncommuting_pairs": gated_noncommuting,
        "ungated_enabled_pairs": ungated_enabled,
        "ungated_noncommuting_pairs": ungated_noncommuting,
    }


def commuting_moves_census() -> dict[str, object]:
    """Test the hypothesis of ``confluence_of_commuting_enabled_moves`` on native moves.

    A move is a (seam, coin) pair; it is enabled at a configuration when it
    changes it.  The theorem asks every two enabled moves to commute at every
    common firing state.  The census runs every pair on the 78-state shell, for
    the gated rule (repair only a broken seam) and the ungated one, and the
    closed forms count the same pairs from the carrier's degrees and common
    neighbours.
    """
    return deepcopy(_commuting_moves_census())


@lru_cache(maxsize=None)
def _commuting_moves_census() -> dict[str, object]:
    gated = _move_census(gated=True)
    ungated = _move_census(gated=False)
    return {
        "gated_enabled_pairs": gated[0],
        "gated_noncommuting_pairs": gated[1],
        "ungated_enabled_pairs": ungated[0],
        "ungated_noncommuting_pairs": ungated[1],
        "closed_forms": _move_closed_forms(),
    }


# ---------------------------------------------------------------------------
# 6. The Mamenas--Visser seam service and its two port sectors
# ---------------------------------------------------------------------------


def _labelled_golden_vertices() -> tuple[tuple[Surd5, Surd5, Surd5], ...]:
    """Exact icosahedron coordinates carried to the carrier's port labels."""
    carrier = icosahedral_carrier()
    vertices = exact_icosahedron_vertices()
    squared = [
        [sum(((x - y) * (x - y) for x, y in zip(p, q)), start=Surd5.of(0)) for q in vertices]
        for p in vertices
    ]
    nonzero = {value for row in squared for value in row if value != 0}
    shortest = min(nonzero, key=float)
    geometric = [{j for j in range(12) if squared[i][j] == shortest} for i in range(12)]
    ports = [set(carrier.neighbours(port)) for port in range(12)]
    order = list(range(12))

    def signature_ok(source: int, target: int) -> bool:
        return len(ports[source]) == len(geometric[target])

    def mapped_ok(source: int, target: int, mapping: Mapping[int, int]) -> bool:
        return all(
            (other in ports[source]) == (image in geometric[target])
            for other, image in mapping.items()
        )

    mapping = _isomorphism_backtrack(12, order, signature_ok, mapped_ok)
    if mapping is None:  # pragma: no cover - the carrier is the icosahedron
        raise AssertionError("the carrier is not the coordinate icosahedron")
    return tuple(
        (Surd5.of(x), Surd5.of(y), Surd5.of(z))
        for x, y, z in (vertices[mapping[port]] for port in range(12))
    )


def _hat(vector: Sequence[Surd5]) -> list[list[Surd5]]:
    x, y, z = (Surd5.of(c) * Fraction(1, 2) for c in vector)
    zero = Surd5.of(0)
    return [[zero, -z, y], [z, zero, -x], [-y, x, zero]]


def _block_diagonal(first: list[list[Surd5]], second: list[list[Surd5]]) -> list[list[Surd5]]:
    zero = Surd5.of(0)
    top = [row + [zero] * 3 for row in first]
    bottom = [[zero] * 3 + row for row in second]
    return top + bottom


def _service_generators() -> list[list[list[Surd5]]]:
    """``D_p = hat(v/2) (+) hat(w/2)`` with ``Q_p = 0``, ``w`` the Galois conjugate frame."""
    generators = []
    for vector in _labelled_golden_vertices():
        conjugate = [c.conjugate() for c in vector]
        generators.append(_block_diagonal(_hat(vector), _hat(conjugate)))
    return generators


def _seam_unitary(gamma: np.ndarray, commutator: np.ndarray, contrast: float) -> np.ndarray:
    """``exp(i theta (i s gamma + s^2 delta))`` with ``delta = (i/2) [D_a, D_b]``, ``theta = pi / 5``."""
    theta = math.pi / 5.0
    delta = 0.5j * commutator
    exponent = 1j * theta * (1j * contrast * gamma + contrast**2 * delta)
    hermitian = -1j * exponent
    hermitian = (hermitian + hermitian.conj().T) / 2.0
    values, vectors = np.linalg.eigh(hermitian)
    return (vectors * np.exp(1j * values)) @ vectors.conj().T


def sector_service_census() -> dict[str, object]:
    """Show that the Mamenas--Visser seam service cannot change a port's sector.

    The port generators are block diagonal in the two rank-three sectors, so
    both seam terms are; the exact route computes the seam terms over
    Q(sqrt 5) and checks that they commute with the sector projector.  The
    float route builds the seam unitary at several contrasts, applies the
    two-sector Kraus family at both endpoints of every seam, and measures the
    probability that an opposite-sector pair stays opposite.
    """
    return _sector_service_census().copy()


@lru_cache(maxsize=None)
def _sector_service_census() -> dict[str, object]:
    carrier = icosahedral_carrier()
    generators = _service_generators()
    zero = Surd5.of(0)
    exact_block_diagonal = 0
    both_blocks_active = 0
    floats = []
    for a, b in _seams(carrier):
        left, right = generators[a], generators[b]
        gamma = [[(x + y) * Fraction(1, 2) for x, y in zip(rl, rr)] for rl, rr in zip(left, right)]
        ab = _matmul(left, right)
        ba = _matmul(right, left)
        commutator = [[x - y for x, y in zip(r1, r2)] for r1, r2 in zip(ab, ba)]
        off_blocks = all(
            matrix[i][j] == zero
            for matrix in (gamma, commutator)
            for i in range(6)
            for j in range(6)
            if (i < 3) != (j < 3)
        )
        exact_block_diagonal += int(off_blocks)
        first_active = any(gamma[i][j] != zero for i in range(3) for j in range(3))
        second_active = any(gamma[i][j] != zero for i in range(3, 6) for j in range(3, 6))
        both_blocks_active += int(first_active and second_active)
        floats.append(
            (
                np.array([[float(x) for x in row] for row in gamma]),
                np.array([[float(x) for x in row] for row in commutator]),
            )
        )
    first = np.diag([1.0, 1.0, 1.0, 0.0, 0.0, 0.0])
    second = np.eye(6) - first
    rng_state = np.array([0.6, -0.3, 0.74, 0.0, 0.0, 0.0], dtype=complex)
    in_first = rng_state / np.linalg.norm(rng_state)
    other = np.array([0.0, 0.0, 0.0, 0.2, 0.9, -0.38], dtype=complex)
    in_second = other / np.linalg.norm(other)
    joint = np.kron(np.outer(in_first, in_first.conj()), np.outer(in_second, in_second.conj()))
    survival = []
    movement = []
    for numeric_gamma, numeric_commutator in floats:
        for contrast in (0.25, 0.5, 1.0, math.sqrt(2.0)):
            unitary = _seam_unitary(numeric_gamma, numeric_commutator, contrast)
            kraus = (unitary @ first, unitary @ second)
            after = sum(
                np.kron(k1, k2) @ joint @ np.kron(k1, k2).conj().T for k1 in kraus for k2 in kraus
            )
            projector = np.kron(first, second)
            survival.append(float(np.trace(projector @ after).real))
            moved = unitary @ in_first
            movement.append(1.0 - abs(np.vdot(in_first, moved)) ** 2)
    return {
        "seams": carrier.seam_count,
        "seams_with_block_diagonal_terms": exact_block_diagonal,
        "seams_acting_in_both_sectors": both_blocks_active,
        "service_runs": len(survival),
        "opposite_sector_survival_deviation": max(abs(1.0 - value) for value in survival),
        "within_sector_motion_min": float(min(movement)),
    }


# ---------------------------------------------------------------------------
# 7. The bare-hopping first seam read
# ---------------------------------------------------------------------------


def _pair_sector(
    carrier: IcosahedralCarrier,
) -> tuple[tuple[tuple[int, int], ...], list[list[int]], list[int]]:
    """Twice the exchange ``(1/2) sum_e (I - SWAP_e)`` on binary pairs, and the seam pairs."""
    pairs = tuple(itertools.combinations(range(carrier.port_count), 2))
    index = {pair: i for i, pair in enumerate(pairs)}
    seams = set(_seams(carrier))
    doubled = [[0] * len(pairs) for _ in pairs]
    for i, pair in enumerate(pairs):
        occupied = set(pair)
        for a, b in seams:
            if (a in occupied) != (b in occupied):
                doubled[i][i] += 1
                first, second = sorted(occupied ^ {a, b})
                doubled[index[first, second]][i] -= 1
    adjacent = [int(pair in seams) for pair in pairs]
    return pairs, doubled, adjacent


def _poly_eval(coefficients: Sequence[int], matrix: Sequence[Sequence[int]]) -> list[list[int]]:
    """Evaluate ``sum c_k M^k`` (coefficients from the constant term) on an integer matrix."""
    size = len(matrix)
    result = [[0] * size for _ in range(size)]
    power = _identity(size)
    for k, coefficient in enumerate(coefficients):
        if k:
            power = _matmul(power, matrix)
        if coefficient:
            for i in range(size):
                row_r, row_p = result[i], power[i]
                for j in range(size):
                    row_r[j] += coefficient * row_p[j]
    return result


#: The rational factorisation of the characteristic polynomial of twice the
#: bare-hopping pair generator, as (coefficients from the constant term,
#: multiplicity).  The probe verifies it by exact nullities.
_PAIR_FACTORS: tuple[tuple[tuple[int, ...], int], ...] = (
    ((0, 1), 1),
    ((-6, 1), 5),
    ((-8, 1), 5),
    ((-10, 1), 11),
    ((-12, 1), 5),
    ((20, -10, 1), 3),
    ((88, -20, 1), 1),
    ((90, -20, 1), 4),
    ((98, -20, 1), 4),
    ((-776, 280, -30, 1), 5),
)


def _certified_first_read(kappa: int, terms: int) -> dict[str, Fraction]:
    """Exact Taylor enclosure of the separated-pair first read at time one."""
    carrier = icosahedral_carrier()
    pairs, doubled, adjacent = _pair_sector(carrier)
    size = len(pairs)
    matrix = [
        [doubled[i][j] - (4 * kappa * adjacent[i] if i == j else 0) for j in range(size)]
        for i in range(size)
    ]
    start = pairs.index((0, 1))
    vector = [0] * size
    vector[start] = 1
    real = [Fraction(0)] * size
    imaginary = [Fraction(0)] * size
    factorial = 1
    for k in range(terms + 1):
        if k:
            vector = [
                sum(matrix[i][j] * vector[j] for j in range(size) if matrix[i][j])
                for i in range(size)
            ]
            factorial *= k
        scale = Fraction(1, factorial * 2**k)
        phase = k % 4  # (-i)^k is 1, -i, -1, i
        sign = 1 if phase in (0, 3) else -1
        target = real if phase in (0, 2) else imaginary
        for i in range(size):
            if vector[i]:
                target[i] += sign * scale * vector[i]
    norm_bound = Fraction(max(sum(abs(x) for x in row) for row in matrix), 2)
    tail = norm_bound ** (terms + 1) / math.factorial(terms + 1)
    tail /= 1 - norm_bound / (terms + 2)
    seam_states = [i for i, flag in enumerate(adjacent) if flag]
    on_seams = sum(
        (real[i] * real[i] + imaginary[i] * imaginary[i] for i in seam_states), Fraction(0)
    )
    error = (2 + tail) * tail
    separated = 1 - on_seams
    return {"separated": separated, "error_bound": error, "norm_bound": norm_bound}


def bare_hopping_read_curve(times: Sequence[float], kappa: int = 0) -> tuple[float, ...]:
    """The separated-pair first read at each exchange time, by the float spectral route.

    Two unit loads start on the seam ``(0, 1)`` of the 66 binary pairs and
    evolve under ``H = (1/2) sum_e (I - SWAP_e) - 2 kappa P_adjacent``, the
    generator of :func:`_certified_first_read`.  The value at time ``t`` is the
    probability that no seam reads both its ends occupied.  This is a
    measurement; at unit time the certified rational enclosure of
    :func:`null_hopping_census` is the exact route.
    """
    carrier = icosahedral_carrier()
    pairs, doubled, adjacent = _pair_sector(carrier)
    hamiltonian = np.array(doubled, dtype=float) / 2.0 - 2.0 * kappa * np.diag(adjacent)
    values, vectors = np.linalg.eigh(hamiltonian)
    start = np.zeros(len(pairs))
    start[pairs.index((0, 1))] = 1.0
    amplitudes = vectors.T @ start
    on_seams = np.array(adjacent, dtype=bool)
    reads = []
    for time in times:
        state = vectors @ (np.exp(-1j * values * float(time)) * amplitudes)
        reads.append(1.0 - float(np.sum(np.abs(state[on_seams]) ** 2)))
    return tuple(reads)


def _float_first_read(kappa: int) -> float:
    return bare_hopping_read_curve((1.0,), kappa)[0]


def null_hopping_census() -> dict[str, object]:
    """Reproduce the bare-hopping first read and locate the pair spectrum.

    Two unit loads start on the seam ``(0, 1)``; after one unit of exchange
    time every seam reads whether both its ends hold a unit.  The exact route
    sums the Taylor series of ``exp(-i H)`` in rationals and bounds the tail
    by the matrix's maximum row sum; the float route diagonalises ``H``.  The
    published table value is compared with the certified enclosure, never
    used to compute it.  Separately, the characteristic polynomial of ``2H``
    at ``kappa = 0`` is verified to factor over Q as recorded, by exact
    nullities of each factor evaluated at the matrix: quadratic factors with
    discriminants 48, 40 and 8 and an irreducible cubic put most of the pair
    spectrum outside Q(sqrt 5), although the one-load spectrum lies in it.
    """
    return deepcopy(_null_hopping_census())


@lru_cache(maxsize=None)
def _null_hopping_census() -> dict[str, object]:
    reads = {}
    for kappa, terms in ((0, 70), (8, 150)):
        certified = _certified_first_read(kappa, terms)
        value = float(certified["separated"])
        bound = float(certified["error_bound"])
        published = float(BARE_HOPPING_PUBLISHED[kappa])
        reads[kappa] = {
            "exact_enclosure": value,
            "enclosure_radius": bound,
            "float_route": _float_first_read(kappa),
            "published": BARE_HOPPING_PUBLISHED[kappa],
            "published_within_rounding": abs(value - published) <= bound + 5e-13,
        }
    carrier = icosahedral_carrier()
    _, doubled, _ = _pair_sector(carrier)
    size = len(doubled)
    factor_nullities = []
    for coefficients, multiplicity in _PAIR_FACTORS:
        degree = len(coefficients) - 1
        nullity = size - _integer_rank(_poly_eval(coefficients, doubled))
        factor_nullities.append((degree, multiplicity, nullity))
    degrees_match = all(nullity == degree * mult for degree, mult, nullity in factor_nullities)
    total_degree = sum(degree * mult for degree, mult, _ in factor_nullities)
    quadratic_discriminants = tuple(
        coefficients[1] ** 2 - 4 * coefficients[0] * coefficients[2]
        for coefficients, _ in _PAIR_FACTORS
        if len(coefficients) == 3
    )
    cubic = next(coefficients for coefficients, _ in _PAIR_FACTORS if len(coefficients) == 4)
    constant = abs(cubic[0])
    cubic_rational_roots = [
        root
        for divisor in range(1, constant + 1)
        if constant % divisor == 0
        for root in (divisor, -divisor)
        if sum(c * root**k for k, c in enumerate(cubic)) == 0
    ]
    eigenvalues = np.sort(np.linalg.eigvalsh(np.array(doubled, dtype=float)))
    roots = []
    for coefficients, multiplicity in _PAIR_FACTORS:
        polynomial_roots = np.roots(list(reversed(coefficients)))
        roots.extend(sorted(float(r.real) for r in polynomial_roots) * multiplicity)
    root_error = float(np.max(np.abs(np.sort(roots) - eigenvalues)))
    golden_discriminants = sum(
        1
        for disc in quadratic_discriminants
        if disc > 0 and disc % 5 == 0 and math.isqrt(disc // 5) ** 2 == disc // 5
    )
    return {
        "pair_states": size,
        "kappa_0": reads[0],
        "kappa_8": reads[8],
        "separated_read": f"{reads[0]['exact_enclosure']:.12f}",
        "reference_read": f"{reads[8]['exact_enclosure']:.12f}",
        "enclosure_radius": reads[0]["enclosure_radius"],
        "charpoly_degree": total_degree,
        "factor_nullities_match": degrees_match,
        "quadratic_discriminants": quadratic_discriminants,
        "golden_quadratic_factors": golden_discriminants,
        "cubic_rational_roots": len(cubic_rational_roots),
        "factor_root_float_error": root_error,
    }


# ---------------------------------------------------------------------------
# 8. The scalar channel's cages and their flat band
# ---------------------------------------------------------------------------


def _wedges(carrier: IcosahedralCarrier) -> tuple[tuple[int, int, int], ...]:
    """Ordered wedges ``(a, b, c)``: the seams ``ab`` and ``bc`` meeting at ``b``."""
    return tuple(
        (a, b, c)
        for b in range(carrier.port_count)
        for a, c in itertools.combinations(sorted(carrier.neighbours(b)), 2)
    )


def _ordered_pair(left: int, right: int) -> tuple[int, int]:
    return (left, right) if left <= right else (right, left)


def _incidences(carrier: IcosahedralCarrier) -> tuple[list[list[int]], list[list[int]]]:
    """Signed seam-by-wedge ``C`` and unsigned port-by-seam ``Q``."""
    seams = _seams(carrier)
    index = {seam: i for i, seam in enumerate(seams)}
    wedges = _wedges(carrier)
    signed = [[0] * len(wedges) for _ in seams]
    for w, (a, b, c) in enumerate(wedges):
        signed[index[_ordered_pair(a, b)]][w] += 1
        signed[index[_ordered_pair(b, c)]][w] -= 1
    unsigned = [[0] * len(seams) for _ in range(carrier.port_count)]
    for s, (a, b) in enumerate(seams):
        unsigned[a][s] = unsigned[b][s] = 1
    return signed, unsigned


def _rings(carrier: IcosahedralCarrier) -> tuple[tuple[int, int, int, int], ...]:
    """Every four-port cycle once, starting at its smallest port."""
    neighbours = [set(carrier.neighbours(port)) for port in range(carrier.port_count)]
    seen = set()
    for a in range(carrier.port_count):
        for b in neighbours[a]:
            for c in neighbours[b] - {a}:
                for d in neighbours[c] - {a, b}:
                    if a not in neighbours[d]:
                        continue
                    cycle = (a, b, c, d)
                    k = cycle.index(min(cycle))
                    first, second, third, fourth = (cycle * 2)[k : k + 4]
                    ring = (first, second, third, fourth)
                    seen.add(ring if ring[1] < ring[3] else (ring[0], ring[3], ring[2], ring[1]))
    return tuple(sorted(seen))


def _ring_profile(carrier: IcosahedralCarrier, ring: Sequence[int]) -> list[int]:
    index = {seam: i for i, seam in enumerate(_seams(carrier))}
    profile = [0] * carrier.seam_count
    for k in range(4):
        profile[index[_ordered_pair(ring[k], ring[(k + 1) % 4])]] = (-1) ** k
    return profile


def cage_flat_band_census() -> dict[str, object]:
    """Derive the scalar channel's cage clock on one cell.

    With ``C`` the signed seam-by-wedge incidence and ``Q`` the unsigned
    port-by-seam incidence, ``C C^T = diag(d_a + d_b) - Q^T Q`` in integers.  A
    ring of four ports carries the alternating profile ``e`` with ``Q e = 0``,
    so ``C C^T e = 10 e`` on the five-regular cell.  The law
    ``D = [[m, c C], [c C^T, -m]]`` with ``m = 1`` and ``c^2 = 1/2`` then acts on
    the pair ``(e, C^T e)`` as ``[[1, sqrt 5], [sqrt 5, -1]]``, whose levels
    differ by ``2 sqrt 6``.  The exact route checks the identities, the ring
    census and the flat band's dimension; the float route diagonalises the
    150-mode law and reads the spectral weights of a normalised ring profile.
    """
    return deepcopy(_cage_flat_band_census())


@lru_cache(maxsize=None)
def _cage_flat_band_census() -> dict[str, object]:
    carrier = icosahedral_carrier()
    signed, unsigned = _incidences(carrier)
    seams = _seams(carrier)
    degrees = [carrier.degree(port) for port in range(carrier.port_count)]
    gram = [[sum(x * y for x, y in zip(r1, r2)) for r2 in signed] for r1 in signed]
    unsigned_gram = [
        [
            sum(unsigned[p][s] * unsigned[p][t] for p in range(carrier.port_count))
            for t in range(len(seams))
        ]
        for s in range(len(seams))
    ]
    identity_holds = all(
        gram[s][t] == (degrees[a] + degrees[b] if s == t else 0) - unsigned_gram[s][t]
        for s, (a, b) in enumerate(seams)
        for t in range(len(seams))
    )
    rings = _rings(carrier)
    faces = set(carrier.faces)
    diamonds = 0
    for ring in rings:
        diagonals = [
            (ring[k], ring[k + 2])
            for k in range(2)
            if _ordered_pair(ring[k], ring[k + 2]) in set(seams)
        ]
        if len(diagonals) == 1:
            x, y = diagonals[0]
            others = [p for p in ring if p not in (x, y)]
            diamonds += int(all(tuple(sorted((x, y, o))) in faces for o in others))
    profiles = [_ring_profile(carrier, ring) for ring in rings]
    loadless = sum(
        1
        for profile in profiles
        if all(sum(unsigned[p][s] * profile[s] for s in range(len(seams))) == 0 for p in range(12))
    )
    eigen_ten = sum(
        1
        for profile in profiles
        if all(
            sum(gram[s][t] * profile[t] for t in range(len(seams))) == 10 * profile[s]
            for s in range(len(seams))
        )
    )
    profile_rank = _integer_rank(profiles)
    incidence_rank = _integer_rank(unsigned)
    gram_fractions = [[Fraction(x) for x in row] for row in gram]
    seam_eigenvalues = (
        Surd5.of(0),
        Surd5(Fraction(5), Fraction(-1)),
        Surd5.of(6),
        Surd5(Fraction(5), Fraction(1)),
        Surd5.of(10),
    )
    multiplicities = _exact_multiplicities(gram_fractions, seam_eigenvalues)
    mass, hop_squared = Fraction(1), Fraction(1, 2)
    flat_level_squared = mass * mass + hop_squared * 10
    clock_squared = 4 * flat_level_squared

    wedge_count = len(signed[0])
    law = np.zeros((len(seams) + wedge_count, len(seams) + wedge_count))
    incidence = np.array(signed, dtype=float) / math.sqrt(2.0)
    law[: len(seams), : len(seams)] = np.eye(len(seams))
    law[len(seams) :, len(seams) :] = -np.eye(wedge_count)
    law[: len(seams), len(seams) :] = incidence
    law[len(seams) :, : len(seams)] = incidence.T
    values, vectors = np.linalg.eigh(law)
    start = np.zeros(len(seams) + wedge_count)
    start[: len(seams)] = np.array(profiles[0], dtype=float) / 2.0
    weights = (vectors.T @ start) ** 2
    carried = values[weights > 1e-12]
    clock = float(carried.max() - carried.min())
    return {
        "seams": len(seams),
        "wedges": wedge_count,
        "line_graph_identity": identity_holds,
        "rings": len(rings),
        "rings_that_are_face_diamonds": diamonds,
        "ring_profiles_without_port_load": loadless,
        "ring_profiles_at_ten": eigen_ten,
        "ring_profile_rank": profile_rank,
        "unsigned_incidence_nullity": len(seams) - incidence_rank,
        "seam_gram_multiplicities": multiplicities,
        "flat_level_squared": str(flat_level_squared),
        "clock_frequency_squared": str(clock_squared),
        "clock_frequency": math.sqrt(float(clock_squared)),
        "float_levels_carried": tuple(
            round(float(v), 12) for v in sorted(set(np.round(carried, 12)))
        ),
        "float_clock_frequency": clock,
        "float_weight_on_two_levels": float(weights[weights > 1e-12].sum()),
        "published": CAGE_CLOCK_PUBLISHED,
        "published_matches_to_its_digits": f"{math.sqrt(float(clock_squared)):.5f}"
        == CAGE_CLOCK_PUBLISHED,
    }


@lru_cache(maxsize=None)
def cage_seam_levels(
    mass_squared: Fraction = Fraction(1), hop_squared: Fraction = Fraction(1, 2)
) -> tuple[tuple[Surd5, Surd5, int], ...]:
    """The scalar law's squared seam levels ``m^2 + c^2 mu`` with their multiplicities.

    ``mu`` runs over the eigenvalues of the seam Gram ``C C^T``, each with its
    exact nullity over Q(sqrt 5).  Because ``C C^T = 10 I - Q^T Q`` and
    ``Q Q^T = 5 I + A`` on the five-regular cell, the twelve modes that carry
    port load have the carrier Laplacian's eigenvalues, and the remaining
    eighteen, the kernel of ``Q``, sit at ``mu = 10``: the cage band.  Rows are
    ``(mu, m^2 + c^2 mu, multiplicity)`` with ``mu`` increasing.
    """
    signed, _ = _incidences(icosahedral_carrier())
    gram = [[Fraction(sum(x * y for x, y in zip(r1, r2))) for r2 in signed] for r1 in signed]
    eigenvalues = [value for value, _ in _LAPLACIAN_EIGENVALUES] + [Surd5.of(10)]
    nullities = _exact_multiplicities(gram, eigenvalues)
    return tuple(
        (value, Surd5(mass_squared) + value * hop_squared, nullities[str(value)])
        for value in eigenvalues
    )


# ---------------------------------------------------------------------------
# 9. The comparison Green numbers
# ---------------------------------------------------------------------------


def _pseudo_inverse_by_shift(laplacian: Sequence[Sequence[int]]) -> list[list[Fraction]]:
    """``L^+ = (L + J / n)^(-1) - J / n`` by exact Gauss--Jordan inversion."""
    size = len(laplacian)
    shift = Fraction(1, size)
    augmented = [
        [Fraction(laplacian[i][j]) + shift for j in range(size)]
        + [Fraction(int(i == j)) for j in range(size)]
        for i in range(size)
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
    return [[row[size + j] - shift for j in range(size)] for row in augmented]


def _pseudo_inverse_by_projectors(laplacian: Sequence[Sequence[int]]) -> list[list[Surd5]]:
    """``L^+ = sum_{lambda != 0} P_lambda / lambda`` with Lagrange projectors over Q(sqrt 5)."""
    size = len(laplacian)
    matrix = [[Surd5.of(entry) for entry in row] for row in laplacian]
    eigenvalues = [value for value, _ in _LAPLACIAN_EIGENVALUES]
    total = [[Surd5.of(0)] * size for _ in range(size)]
    for value in eigenvalues:
        if value == 0:
            continue
        projector = _identity(size, Surd5.of(1))
        for other in eigenvalues:
            if other == value:
                continue
            factor = [
                [
                    (entry - other if i == j else entry) / (value - other)
                    for j, entry in enumerate(row)
                ]
                for i, row in enumerate(matrix)
            ]
            projector = _matmul(projector, factor)
        total = [[t + p / value for t, p in zip(rt, rp)] for rt, rp in zip(total, projector)]
    return total


def comparison_green_census() -> dict[str, object]:
    """Check the comparison Green numbers against the carrier's pseudo-inverse.

    OPH's ``ComparisonGreen.nonzero_hop`` states that the Green number at hop
    radius ``d`` is ``1 / (10 d) - 4 / 45`` for ``d = 1, 2, 3``.  Here the
    Moore--Penrose inverse of the carrier Laplacian, which is the covariance of
    the centred intrinsic Gaussian field, is computed by an exact shifted
    inversion and, separately, by Lagrange eigenprojectors over Q(sqrt 5).
    """
    return deepcopy(_comparison_green_census())


@lru_cache(maxsize=None)
def _comparison_green_census() -> dict[str, object]:
    carrier = icosahedral_carrier()
    laplacian = _laplacian_integers(carrier)
    shifted = _pseudo_inverse_by_shift(laplacian)
    spectral = _pseudo_inverse_by_projectors(laplacian)
    routes_agree = all(Surd5(shifted[i][j]) == spectral[i][j] for i in range(12) for j in range(12))
    distances = _graph_distances(carrier)
    by_distance: dict[int, set[Fraction]] = {}
    for i in range(12):
        for j in range(12):
            by_distance.setdefault(distances[i][j], set()).add(shifted[i][j])
    coulomb = {d: Fraction(1, 10 * d) - Fraction(4, 45) for d in (1, 2, 3)}
    single_valued = all(len(values) == 1 for values in by_distance.values())
    green = {d: next(iter(values)) for d, values in sorted(by_distance.items())}
    shells = Counter(distances[0])
    layer_seams = Counter(
        tuple(sorted((distances[0][a], distances[0][b]))) for a, b in _seams(carrier)
    )
    cut_multiplicities = tuple(layer_seams[(d, d + 1)] for d in range(3))
    fluxes = tuple(
        cut_multiplicities[d] * ((green[d] - green[3 - d]) - (green[d + 1] - green[2 - d]))
        for d in range(3)
    )
    resistances = tuple(2 * (green[0] - green[d]) for d in (1, 2, 3))
    return {
        "routes_agree": routes_agree,
        "single_value_per_distance": single_valued,
        "green_by_distance": {d: str(value) for d, value in green.items()},
        "green_sequence": tuple(str(value) for _, value in sorted(green.items())),
        "coulomb_form_holds": all(green[d] == coulomb[d] for d in (1, 2, 3)),
        "distance_shells": tuple(shells[d] for d in range(4)),
        "cut_multiplicities": cut_multiplicities,
        "antipodal_cut_fluxes": tuple(str(value) for value in fluxes),
        "resistances_by_distance": tuple(str(value) for value in resistances),
    }


def run_all() -> dict[str, Callable[[], dict[str, object]]]:
    """The censuses of this module, keyed by name, for scripts and tests."""
    return {
        "comparison_native_kernel": comparison_native_kernel_census,
        "contrast_write": contrast_write_census,
        "free_exchange": free_exchange_census,
        "exchange_roles": exchange_role_census,
        "commuting_moves": commuting_moves_census,
        "sector_service": sector_service_census,
        "null_hopping": null_hopping_census,
        "cage_flat_band": cage_flat_band_census,
        "comparison_green": comparison_green_census,
    }
