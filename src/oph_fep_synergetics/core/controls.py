"""Exact controls that locate isomorphisms, disagreements and complements.

Each function is a small, self-contained mathematical experiment drawn from
the formal comparison of OPH, the FEP, and Synergetic geometry.  The controls
are deliberately exact where the source result is exact (integer arithmetic,
rational arithmetic, explicit matrices) and numerically checked where the
source statement is analytic.  They are the project's negative controls: a
bridge that cannot survive them is not a bridge.

The controls fall into nine groups:

1. **Descent versus drift** -- native repair strictly lowers the
   quadratic energy on broken seams, but admits zero-descent moves at
   mismatch one.  This bears on OPH's premise PR-01, not on this code.
2. **Law under-determination** -- compatible states do not select a law;
   D-stability and the solenoidal family exhibit the freedom.
3. **State sufficiency** -- a projection that drops a record fails the
   intervention test by a computable margin.
4. **Interface reduction** -- eliminating a mediator can create a genuinely
   three-way boundary term that no pairwise model represents below a stated
   precision.
5. **Existence without reachability** -- the clipped two-node map has exactly one
   equilibrium and a periodic orbit; the relaxation orbit's minimum radius and
   period are reported numerically, not proved.
6. **Carrier invariants of native repair** -- the transition multiplicities of
   the seventy-eight-state shell.
7. **Four-cycle local minimum** -- the local minimum of an independently defined
   discrepancy is not a shell object, but it is a control.
8. **Free-energy form and its boundaries** -- the Lyapunov form of a stable
   law, the directed-gradient boundary, the two-settle identity, the surprise
   sandwich, and the contraction displacement bounds.
9. **Repair as conditioning**: on the binary shell each native repair is the
   uniform reference conditioned on the datum the repair leaves visible, and
   that law minimises a variational free energy over the fibre of the datum.
"""

from __future__ import annotations

import itertools
import math
from fractions import Fraction
from numbers import Integral
from typing import Callable, Hashable, Iterator, Sequence, TypedDict

import numpy as np

from .carrier import icosahedral_carrier
from .repair import (
    RepairStep,
    classify_native_outcome,
    energy,
    mismatch,
    native_repair,
    predict_energy_decrease,
)

# ---------------------------------------------------------------------------
# 1. Descent on the gated domain, drift at mismatch one
# ---------------------------------------------------------------------------


def gated_descent_census() -> dict[str, int]:
    """Exhaustively classify every native move on the 78-state shell.

    Returns counts of strict-descent moves (broken seams), zero-descent moves
    (mismatch one), and no-op moves.  The quadratic decrease is checked against
    the closed form ``(d^2 - (|d| mod 2)) / 4``.
    """
    carrier = icosahedral_carrier()
    states = carrier.shell_configurations(total=2)
    strict = zero = noop = 0
    for state in states:
        for a, b in carrier.edges:
            difference = mismatch(state, a, b)
            for coin in (0, 1):
                outcome = classify_native_outcome(state, (a, b), coin)
                step = outcome["step"]
                if outcome["kind"] == "noop":
                    noop += 1
                    continue
                predicted = predict_energy_decrease(state, a, b)
                observed = step.energy_decrease
                if observed != predicted:
                    raise AssertionError(
                        f"energy decrease mismatch at {state} seam {(a, b)} coin {coin}"
                    )
                if outcome["kind"] == "strict":
                    strict += 1
                elif abs(difference) == 1:
                    zero += 1
                else:  # pragma: no cover - only |d| in {0,1,2} on this shell
                    raise AssertionError("unexpected zero-descent move")
    return {"strict": strict, "zero": zero, "noop": noop, "states": len(states)}


def mismatch_one_moves(
    loads: Sequence[int],
    a: int,
    b: int,
) -> tuple[RepairStep, RepairStep]:
    """The two outcomes of the native seam event at mismatch one, for coins ``0`` and ``1``.

    At ``|d| = 1`` the event either moves the odd unit (``|j| = 1``) or waits
    (``j = 0``), and the fair coin decides which.  Neither outcome changes the
    quadratic energy, because ``(d^2 - (|d| mod 2)) / 4`` vanishes at
    ``|d| = 1``.  This pair is the executable content of the "waits or swaps at
    mismatch one" reading of OPH's PR-01 obstruction.
    """
    if abs(mismatch(loads, a, b)) != 1:
        raise ValueError("this control is defined at mismatch one")
    return (native_repair(loads, (a, b), 0), native_repair(loads, (a, b), 1))


def mismatch_one_coin(loads: Sequence[int], a: int, b: int) -> int:
    """The coin that places the odd unit at the emptier of the two ports.

    The law's current is ``j = (d - (2c - 1)(|d| mod 2)) // 2``, so at ``|d| = 1``
    the coin that moves the unit from the fuller port to the emptier one depends
    on the seam's orientation: ``0`` when ``d > 0`` and ``1`` when ``d < 0``.
    A coin drawn independently of the orientation therefore waits half the time.
    """
    difference = mismatch(loads, a, b)
    if abs(difference) != 1:
        raise ValueError("this control is defined at mismatch one")
    return 0 if difference > 0 else 1


def mismatch_one_excursion(steps: int = 6) -> tuple[tuple[int, ...], ...]:
    """Walk one unit around the carrier with zero quadratic-energy change.

    Starts from the one-unit shell and repairs consecutive seams at mismatch
    one, always taking the coin that moves the odd unit to the emptier port,
    never stepping straight back, and preferring a port the walk has not yet
    visited.  Every visited state carries energy ``1/2``, so a schedule that
    applies the local rule without the broken-seam gate keeps moving while the
    load energy stays flat. This isolates the pathwise part of OPH's PR-01
    obstruction; ensemble relative entropy is a different quantity.
    """
    if steps < 1:
        raise ValueError("steps must be positive")
    carrier = icosahedral_carrier()
    state = [0] * carrier.port_count
    state[0] = 1
    visited = [tuple(state)]
    port = 0
    previous: int | None = None
    seen = {0}
    for _ in range(steps):
        fresh = [
            candidate
            for candidate in carrier.neighbours(port)
            if candidate not in seen and candidate != previous
        ]
        neighbour = (
            fresh[0]
            if fresh
            else next(candidate for candidate in carrier.neighbours(port) if candidate != previous)
        )
        step = native_repair(
            tuple(state), (port, neighbour), mismatch_one_coin(state, port, neighbour)
        )
        state = list(step.after)
        if state == list(step.before):  # pragma: no cover - the adapted coin moves
            raise AssertionError("the orientation-adapted coin must move the odd unit")
        visited.append(tuple(state))
        if energy(step.after) != energy(step.before):  # pragma: no cover - invariant
            raise AssertionError("mismatch-one move changed the quadratic energy")
        seen.add(neighbour)
        previous, port = port, neighbour
    return tuple(visited)


def descent_classes_coexist() -> bool:
    """Whether the shell census holds both strict descents and zero descents.

    The census covers each state on the total-load-two shell, each seam, and
    both coins. State-changing native repairs can either lower the load energy
    or leave it constant. The claim is about individual moves and load energy.
    """
    census = gated_descent_census()
    return census["strict"] > 0 and census["zero"] > 0


# ---------------------------------------------------------------------------
# 2. Compatible states do not select a law
# ---------------------------------------------------------------------------


D_STABILITY_A = np.array(
    [
        [-1.0, 2.0, 0.0],
        [2.0, -1.0, 3.0],
        [0.0, -3.0, -1.0],
    ]
)


def d_stability_matrix(k: float) -> np.ndarray:
    """Return ``D_k A`` for ``D_k = diag(k, 1, 1)``."""
    if k <= 0:
        raise ValueError("local gain k must be positive")
    return np.diag([k, 1.0, 1.0]) @ D_STABILITY_A


def d_stability_charpoly(k: float) -> np.ndarray:
    """Return the coefficients of ``det(z I - D_k A)``, highest power first."""
    return np.poly(d_stability_matrix(k))


def d_stability_expected_charpoly(k: float) -> tuple[float, ...]:
    """The closed form ``z^3 + (k+2) z^2 + (10-2k) z + 6k``."""
    return (1.0, k + 2.0, 10.0 - 2.0 * k, 6.0 * k)


def routh_first_column(k: float | Fraction) -> tuple:
    """The first column of the Routh array for the cubic characteristic polynomial.

    A float ``k`` gives floats; an ``int`` or ``Fraction`` gives exact rationals.
    """
    exact = isinstance(k, (int, Fraction)) and not isinstance(k, bool)
    coefficients = (1, k + 2, 10 - 2 * k, 6 * k)
    column = routh_column_from_coefficients(
        tuple(Fraction(value) for value in coefficients) if exact else coefficients
    )
    return column if exact else tuple(float(value) for value in column)


def routh_column_from_coefficients(coefficients: Sequence) -> tuple:
    """The Routh first column ``(1, a2, (a2 a1 - a0) / a2, a0)`` of a monic cubic."""
    if len(coefficients) != 4 or coefficients[0] != 1:
        raise ValueError("expected the coefficients of a monic cubic, highest power first")
    _, a2, a1, a0 = coefficients
    if a2 == 0:
        raise ValueError("Routh array is singular at this k")
    return (coefficients[0], a2, (a2 * a1 - a0) / a2, a0)


def exact_charpoly_3x3(matrix: Sequence[Sequence[Fraction | int]]) -> tuple[Fraction, ...]:
    """Coefficients of ``det(z I - M)`` for a 3 x 3 rational matrix, exactly.

    ``z^3 - tr(M) z^2 + E_2(M) z - det(M)``, with ``E_2`` the sum of the
    principal 2 x 2 minors and the determinant by cofactor expansion; no
    eigenvalue is computed.
    """
    m = [[Fraction(value) for value in row] for row in matrix]
    if len(m) != 3 or any(len(row) != 3 for row in m):
        raise ValueError("expected a 3 x 3 matrix")
    trace = m[0][0] + m[1][1] + m[2][2]
    minors = sum(
        (m[i][i] * m[j][j] - m[i][j] * m[j][i] for i, j in ((0, 1), (0, 2), (1, 2))), Fraction(0)
    )
    return (Fraction(1), -trace, minors, -_exact_determinant(m))


def _exact_determinant(matrix: Sequence[Sequence[Fraction]]) -> Fraction:
    """The determinant of a small rational matrix by Laplace expansion."""
    size = len(matrix)
    if size == 1:
        return Fraction(matrix[0][0])
    total = Fraction(0)
    for column in range(size):
        if matrix[0][column] == 0:
            continue
        minor = [list(row[:column]) + list(row[column + 1 :]) for row in matrix[1:]]
        total += (-1) ** column * matrix[0][column] * _exact_determinant(minor)
    return total


def d_stability_exact_matrix(k: Fraction | int) -> ExactMatrix:
    """``D_k A`` over the rationals, from the integer entries of ``A``."""
    k = Fraction(k)
    if k <= 0:
        raise ValueError("local gain k must be positive")
    scale = (k, Fraction(1), Fraction(1))
    return tuple(
        tuple(scale[i] * Fraction(int(value)) for value in row)
        for i, row in enumerate(D_STABILITY_A.tolist())
    )


#: The couplings the eigenvalue-locus figure samples: one probe value, the
#: onset's neighbourhood and one unstable coupling.
D_STABILITY_SAMPLES: tuple[float, ...] = (0.5, 1.0, 2.0, 4.0, 7.0)


def d_stability_eigenvalues(k: float) -> np.ndarray:
    return np.linalg.eigvals(d_stability_matrix(k))


def d_stability_unstable(k: float, *, tolerance: float = 1e-9) -> bool:
    """Whether the positive diagonal scaling destabilises the common rest."""
    return bool(np.any(np.real(d_stability_eigenvalues(k)) > tolerance))


def logistic_embedding_jacobian() -> np.ndarray:
    """The Jacobian at zero of the bounded-activation embedding of ``A``.

    With ``W = 4(A + I)`` and ``f(v) = -v + W sigma(v) + b`` for the logistic
    ``sigma``, the bias ``b = -W (1/2, 1/2, 1/2)^T`` makes ``f(0) = 0``, and
    ``sigma'(0) = 1/4`` gives ``Df(0) = -I + W / 4 = A``.  The D-stability
    control therefore occurs inside a bounded-activation neural family, with
    zero self-weights.
    """
    weight = 4.0 * (D_STABILITY_A + np.eye(3))
    return -np.eye(3) + 0.25 * weight


def logistic_embedding_checks() -> dict[str, float]:
    weight = 4.0 * (D_STABILITY_A + np.eye(3))
    bias = -weight @ np.full(3, 0.5)
    zero = np.zeros(3)
    sigma_zero = 0.5
    value = -zero + weight @ np.full(3, sigma_zero) + bias
    return {
        "f_zero_norm": float(np.linalg.norm(value)),
        "jacobian_error": float(np.linalg.norm(logistic_embedding_jacobian() - D_STABILITY_A)),
    }


def solenoidal_check(q: float, *, dimension: int = 2) -> dict[str, float]:
    """One stationary density, a family of laws indexed by the solenoidal part.

    For ``H = Gamma = I`` and ``Q = [[0, q], [-q, 0]]``, the diffusion
    ``dx = -(Gamma - Q) H x dt + sqrt(2 Gamma) dW`` has stationary law
    ``N(0, H^{-1})`` for every ``q``, spectrum ``-1 +/- i q``, and entropy
    production ``2 q^2``.
    """
    if dimension != 2:
        raise ValueError("this control is two-dimensional")
    h = np.eye(2)
    gamma = np.eye(2)
    q_matrix = np.array([[0.0, q], [-q, 0.0]])
    drift = -(gamma - q_matrix) @ h
    covariance = np.linalg.inv(h)
    residual = drift @ covariance + covariance @ drift.T + 2.0 * gamma
    eigenvalues = np.linalg.eigvals(drift)
    entropy_production = float(np.trace(q_matrix.T @ np.linalg.inv(gamma) @ q_matrix @ h))
    return {
        "stationary_residual": float(np.linalg.norm(residual)),
        "spectral_real": float(np.real(eigenvalues[0])),
        "spectral_imag": float(abs(np.imag(eigenvalues[0]))),
        "entropy_production": entropy_production,
    }


def blanket_dynamics_check(q: float) -> dict[str, float | bool]:
    """A stationary blanket that is not a dynamical interface.

    Orders the states as external ``eta``, blanket ``b`` and internal ``mu``.
    The precision has a zero ``(mu, eta)`` entry, so the stationary Gaussian
    makes ``mu`` and ``eta`` conditionally independent given ``b``.  The drift
    of ``mu`` is ``2 q eta + (q - 1) b - 2 mu``, so two states with equal
    ``(b, mu)`` and different ``eta`` have different internal motion whenever
    ``q != 0``.
    """
    h = np.array(
        [
            [2.0, 1.0, 0.0],
            [1.0, 2.0, 1.0],
            [0.0, 1.0, 2.0],
        ]
    )
    q_matrix = np.zeros((3, 3))
    q_matrix[0, 2] = -q
    q_matrix[2, 0] = q
    gamma = np.eye(3)
    drift = -(gamma - q_matrix) @ h
    row = drift[2]
    # The stationary law is read from the dynamics, not from the declared H:
    # the stationary covariance solves A S + S A^T = -2 Gamma, exactly, and the
    # zero (mu, eta) entry is looked for in its exact inverse.
    exact_q = Fraction(q)
    exact_h = [[Fraction(int(value)) for value in line] for line in h.tolist()]
    exact_skew = [[Fraction(0)] * 3 for _ in range(3)]
    exact_skew[0][2], exact_skew[2][0] = -exact_q, exact_q
    exact_drift = [
        [-sum(((i == m) - exact_skew[i][m]) * exact_h[m][j] for m in range(3)) for j in range(3)]
        for i in range(3)
    ]
    stationary_precision = _exact_inverse(lyapunov_form_exact(exact_drift)["P"])
    # Two states with equal blanket and internal values and external values one apart.
    first, second = np.array([1.0, 0.0, 0.0]), np.zeros(3)
    return {
        "conditional_independence": stationary_precision[0][2] == 0,
        "stationary_precision_is_h": stationary_precision == exact_h,
        "mu_drift_external": float(row[0]),
        "mu_drift_blanket": float(row[1]),
        "mu_drift_internal": float(row[2]),
        "cross_drift_difference": float(abs(row @ (first - second))),
    }


def _exact_inverse(matrix: Sequence[Sequence[Fraction]]) -> list[list[Fraction]]:
    """Gauss-Jordan inverse over the rationals."""
    size = len(matrix)
    work = [
        [Fraction(value) for value in row] + [Fraction(int(i == j)) for j in range(size)]
        for i, row in enumerate(matrix)
    ]
    for column in range(size):
        pivot = next((r for r in range(column, size) if work[r][column] != 0), None)
        if pivot is None:
            raise ValueError("the matrix is singular")
        work[column], work[pivot] = work[pivot], work[column]
        lead = work[column][column]
        work[column] = [value / lead for value in work[column]]
        for r in range(size):
            if r != column and work[r][column] != 0:
                factor = work[r][column]
                work[r] = [x - factor * y for x, y in zip(work[r], work[column])]
    return [row[size:] for row in work]


# ---------------------------------------------------------------------------
# 3. State sufficiency and the intervention test
# ---------------------------------------------------------------------------


def reduction_control() -> dict[str, float]:
    """Two histories with the same observed state and different interventions.

    ``x`` is observed, ``h`` is a retained hidden value, and
    ``F_u(x, h) = ((1-u)x + u h, h)`` for ``u in {0, 1}``.  At ``u=0`` both
    ``(0, 1)`` and ``(0, -1)`` are fixed with the same observed state; the
    intervention ``u=1`` sends their observed values to ``1`` and ``-1``.
    """

    def transition(state: tuple[float, float], u: int) -> tuple[float, float]:
        x, h = state
        return ((1.0 - u) * x + u * h, h)

    first = (0.0, 1.0)
    second = (0.0, -1.0)
    same_observation = first[0] == second[0]
    observed_after = (
        transition(first, 1)[0],
        transition(second, 1)[0],
    )
    distance = abs(observed_after[0] - observed_after[1])

    def minimax_error(summary: Callable[[tuple[float, float]], Hashable]) -> float:
        # The best predictor of the response from a summary is the midpoint of
        # the responses sharing that summary; its worst error is half their range.
        groups: dict[object, list[float]] = {}
        for history in (first, second):
            groups.setdefault(summary(history), []).append(transition(history, 1)[0])
        return max((max(group) - min(group)) / 2.0 for group in groups.values())

    return {
        "same_observation": 1.0 if same_observation else 0.0,
        "first_after": observed_after[0],
        "second_after": observed_after[1],
        "response_distance": distance,
        "worst_case_error_lower_bound": distance / 2.0,
        "dropped_record_minimax_error": minimax_error(lambda history: history[0]),
        "retained_record_minimax_error": minimax_error(lambda history: history),
    }


def affine_path_contrast_exact(*, steps: int = 12) -> Fraction:
    """The exact schedule-induced contrast difference.

    ``R_beta(x) = 0.4 x + 0.3 + beta`` is iterated from the free root ``1/2`` of
    ``R_0``.  Full iteration and half-damped iteration have the same globally
    attracting root for every ``beta``, so they preserve every answer, yet they
    change the centered contrast that a two-settle learner reads.  After twelve
    steps from the free root the difference is exactly
    ``921633999 / 40000000000`` (= 0.023040849975).
    """
    if steps < 1:
        raise ValueError("steps must be positive")
    beta = Fraction(1, 10)

    def endpoint(sign: int, damped: bool) -> Fraction:
        x = Fraction(1, 2)
        for _ in range(steps):
            target = Fraction(2, 5) * x + Fraction(3, 10) + sign * beta
            x = (x + target) / 2 if damped else target
        return x

    def contrast(damped: bool) -> Fraction:
        return (endpoint(1, damped) - endpoint(-1, damped)) / (2 * beta)

    return abs(contrast(True) - contrast(False))


def affine_path_contrast_float(*, steps: int = 12) -> float:
    return float(affine_path_contrast_exact(steps=steps))


# ---------------------------------------------------------------------------
# 4. Interface reduction
# ---------------------------------------------------------------------------


def mediator_schur(epsilon: float) -> np.ndarray:
    """The marginal record precision after eliminating a two-dimensional mediator.

    The mediator ``w`` meets three scalar records through ``x - w1``,
    ``y - w2`` and ``z - w1 - w2``; the records carry prior precision
    ``epsilon``.  The result is ``(1/3) v v^T + epsilon I`` with
    ``v = (1, 1, -1)``.
    """
    if epsilon < 0:
        raise ValueError("epsilon must be nonnegative")
    l_xx = np.array([[2.0, 1.0], [1.0, 2.0]])
    l_xo = np.array([[-1.0, 0.0, -1.0], [0.0, -1.0, -1.0]])
    l_oo = np.eye(3) * (1.0 + epsilon)
    return l_oo - l_xo.T @ np.linalg.solve(l_xx, l_xo)


def mediator_expected(epsilon: float) -> np.ndarray:
    vector = np.array([1.0, 1.0, -1.0])
    return (1.0 / 3.0) * np.outer(vector, vector) + epsilon * np.eye(3)


def mediator_pairwise_margin(epsilon: float) -> float:
    """The slack in the trace inequality ``1 + 3 epsilon >= 2``, i.e. ``3 epsilon - 1``.

    A pairwise representation gives each of the three pairs a positive
    semidefinite block with off-diagonal magnitude ``1/3``, so its two diagonal
    entries satisfy ``a_i a_j >= 1/9`` and therefore ``a_i + a_j >= 2/3``.
    Summing the three pairs puts at least two on the pairwise trace, against the
    mediator's ``1 + 3 epsilon``.  The trace inequality holds exactly when
    ``epsilon >= 1/3``, where this slack vanishes.
    """
    return 3.0 * epsilon - 1.0


#: The mediator's three seam terms over ``(w1, w2, x, y, z)``: ``x - w1``,
#: ``y - w2`` and ``z - w1 - w2``.  The records are the last three coordinates.
MEDIATOR_SEAMS: tuple[tuple[int, ...], ...] = (
    (-1, 0, 1, 0, 0),
    (0, -1, 0, 1, 0),
    (-1, -1, 0, 0, 1),
)

ExactMatrix = tuple[tuple[Fraction, ...], ...]


def mediator_schur_exact(epsilon: Fraction | int) -> ExactMatrix:
    """The reduced record precision in exact rationals, by elimination.

    The joint precision is assembled from the seam incidence vectors of
    :data:`MEDIATOR_SEAMS` plus ``epsilon`` on each record, and the two
    mediator coordinates are eliminated by exact Gaussian pivoting.  Neither
    the closed form of :func:`mediator_expected` nor the block solve of
    :func:`mediator_schur` is used.
    """
    epsilon = Fraction(epsilon)
    if epsilon < 0:
        raise ValueError("epsilon must be nonnegative")
    size = len(MEDIATOR_SEAMS[0])
    matrix = [[Fraction(0)] * size for _ in range(size)]
    for seam in MEDIATOR_SEAMS:
        for i in range(size):
            for j in range(size):
                matrix[i][j] += seam[i] * seam[j]
    for record in range(2, size):
        matrix[record][record] += epsilon
    for pivot in range(2):
        lead = matrix[pivot][pivot]
        if lead == 0:  # pragma: no cover - the mediator block is positive definite
            raise AssertionError("the mediator block must be invertible")
        for row in range(pivot + 1, size):
            factor = matrix[row][pivot] / lead
            matrix[row] = [a - factor * b for a, b in zip(matrix[row], matrix[pivot])]
    return tuple(tuple(matrix[i][2:]) for i in range(2, size))


class _MediatorCertificate(TypedDict):
    pairing: Fraction
    certificate_blocks_psd: bool


def mediator_pairwise_certificate(epsilon: Fraction | int) -> _MediatorCertificate:
    """A separating functional that rules out a pairwise representation.

    ``Y = 2 I - v v^T`` with ``v = (1, 1, -1)`` has nonnegative diagonal and
    every 2 x 2 principal block positive semidefinite, so ``<Y, B> >= 0`` for
    every positive semidefinite term on a pair of records and every
    nonnegative term on one record.  A pairwise representation of the reduced
    precision ``M`` would therefore force ``<Y, M> >= 0``; the pairing is
    computed here from :func:`mediator_schur_exact`, so a negative value is an
    exact certificate that no such representation exists.
    """
    vector = (1, 1, -1)
    certificate = tuple(
        tuple(Fraction(2 * (i == j) - vector[i] * vector[j]) for j in range(3)) for i in range(3)
    )
    blocks_psd = all(
        certificate[i][i] >= 0
        and certificate[i][i] * certificate[j][j] - certificate[i][j] ** 2 >= 0
        for i, j in itertools.combinations(range(3), 2)
    )
    reduced = mediator_schur_exact(epsilon)
    pairing = sum(
        (certificate[i][j] * reduced[i][j] for i in range(3) for j in range(3)), Fraction(0)
    )
    return {"certificate_blocks_psd": blocks_psd, "pairing": pairing}


def mediator_threshold_from_certificate() -> Fraction:
    """The ``epsilon`` at which the certificate's pairing vanishes.

    The pairing is affine in ``epsilon`` because the reduced precision is, so
    two exact evaluations give its slope and root.  The root is the threshold
    below which no pairwise representation exists.
    """
    at_zero = mediator_pairwise_certificate(0)["pairing"]
    slope = mediator_pairwise_certificate(1)["pairing"] - at_zero
    if slope <= 0:  # pragma: no cover - the prior raises the pairing
        raise AssertionError("the pairing must increase with the record prior")
    return -at_zero / slope


class _MediatorDecomposition(TypedDict):
    unary: tuple[Fraction, ...]
    blocks_psd: bool
    reconstructs: bool


def mediator_pairwise_decomposition_exact(epsilon: Fraction | int) -> _MediatorDecomposition | None:
    """An exact pairwise decomposition of the reduced precision, if one exists.

    Each pair of records receives the rank-one block carrying that pair's
    off-diagonal entry of :func:`mediator_schur_exact` with diagonal equal to its
    magnitude, and each record the remaining diagonal.  The construction is
    valid exactly when every remaining diagonal is nonnegative; the blocks'
    semidefiniteness and the reconstruction are checked entry by entry.
    """
    reduced = mediator_schur_exact(epsilon)
    total = [[Fraction(0)] * 3 for _ in range(3)]
    blocks_psd = True
    for i, j in itertools.combinations(range(3), 2):
        coupling = reduced[i][j]
        block = ((abs(coupling), coupling), (coupling, abs(coupling)))
        blocks_psd &= block[0][0] >= 0 and block[0][0] * block[1][1] - block[0][1] ** 2 >= 0
        for (a, b), value in (
            ((i, i), block[0][0]),
            ((i, j), coupling),
            ((j, i), coupling),
            ((j, j), block[1][1]),
        ):
            total[a][b] += value
    unary = tuple(reduced[i][i] - total[i][i] for i in range(3))
    if min(unary) < 0:
        return None
    for i in range(3):
        total[i][i] += unary[i]
    return {
        "unary": unary,
        "blocks_psd": blocks_psd,
        "reconstructs": tuple(tuple(row) for row in total) == reduced,
    }


def mediator_pairwise_decomposition(epsilon: float) -> np.ndarray | None:
    """Return a pairwise energy matrix reconstructing the mediator, if one exists."""
    if epsilon < 1.0 / 3.0 - 1e-12:
        return None
    diagonal = epsilon - 1.0 / 3.0
    result = np.zeros((3, 3))
    for i, j in itertools.combinations(range(3), 2):
        sign = -1.0 if {i, j} == {0, 2} or {i, j} == {1, 2} else 1.0
        block = np.array([[1.0 / 3.0, sign / 3.0], [sign / 3.0, 1.0 / 3.0]])
        result[np.ix_([i, j], [i, j])] += block
    result += diagonal * np.eye(3)
    return result


# ---------------------------------------------------------------------------
# 5. Existence without reachability
# ---------------------------------------------------------------------------


def _clip(value: np.ndarray) -> np.ndarray:
    return np.clip(value, -1.0, 1.0)


def two_node_map(
    state: Sequence[float] | np.ndarray[tuple[int, ...], np.dtype[np.float64]],
) -> np.ndarray:
    """The clipped two-node repair map from the review's Proposition 15."""
    x, y = (float(v) for v in state)
    return _clip(np.array([2.0 * x - 2.0 * y, 2.0 * x + 2.0 * y]))


def two_node_fixed_points() -> tuple[tuple[int, int] | tuple[Fraction, Fraction], ...]:
    """Every fixed point of the clipped two-node map, found by exact case analysis.

    ``R(x, y) = clip(2x - 2y, 2x + 2y)`` is piecewise linear: each coordinate is
    either its linear expression (when that lies in ``[-1, 1]``) or a clipped
    ``+-1``.  The nine regimes are solved exactly over the rationals and a
    solution is kept only when it is consistent with its own regime, so the
    result is the complete fixed-point set rather than a sample of it.  It is
    the origin alone, which is why existence of the agreement is settled and
    only reachability is in question.
    """
    found: set[tuple[Fraction, Fraction]] = set()
    # Rows of the linear map: first coordinate 2x - 2y, second 2x + 2y.
    rows = ((Fraction(2), Fraction(-2)), (Fraction(2), Fraction(2)))
    for regime in itertools.product((-1, 0, 1), repeat=2):
        # Unknowns are the free coordinates; a clipped coordinate is fixed at its sign.
        fixed = {index: Fraction(sign) for index, sign in enumerate(regime) if sign != 0}
        free = [index for index, sign in enumerate(regime) if sign == 0]
        # Equations: for a free coordinate i, v_i = row_i . v.
        if len(free) == 2:
            # (row - I) v = 0 with v free in both coordinates.
            a = rows[0][0] - 1
            b = rows[0][1]
            c = rows[1][0]
            d = rows[1][1] - 1
            determinant = a * d - b * c
            if determinant == 0:
                raise AssertionError("the unclipped map has a line of fixed points")
            candidate = (Fraction(0), Fraction(0))
        elif len(free) == 1:
            i = free[0]
            j = 1 - i
            coefficient = rows[i][i] - 1
            value = -rows[i][j] * fixed[j]
            if coefficient == 0:
                continue
            solution = value / coefficient
            candidate = (solution, fixed[j]) if i == 0 else (fixed[j], solution)
        else:
            candidate = (fixed[0], fixed[1])
        linear = tuple(rows[i][0] * candidate[0] + rows[i][1] * candidate[1] for i in range(2))
        consistent = True
        for i, sign in enumerate(regime):
            if sign == 0:
                consistent &= -1 <= linear[i] <= 1 and linear[i] == candidate[i]
            else:
                consistent &= sign * linear[i] >= 1 and candidate[i] == sign
        if consistent:
            found.add(candidate)
    return tuple(
        sorted(
            (int(x), int(y)) if x.denominator == y.denominator == 1 else (x, y) for x, y in found
        )
    )


def two_node_sync_orbit(
    *,
    steps: int = 500,
    start: tuple[float, float] = (0.1, 0.2),
) -> np.ndarray:
    """Iterate the synchronous clipped map and return the orbit."""
    if steps < 1:
        raise ValueError("steps must be positive")
    state = np.array(start, dtype=float)
    orbit = [state.copy()]
    for _ in range(steps):
        state = two_node_map(state)
        orbit.append(state.copy())
    return np.asarray(orbit)


def two_node_relaxation_jacobian() -> np.ndarray:
    """The Jacobian at the origin of ``xdot = R(x) - x`` (eigenvalues ``1 +/- 2i``)."""
    return np.array([[1.0, -2.0], [2.0, 1.0]])


def two_node_orbit_min_radius(*, steps: int = 500, skip: int = 100) -> float:
    orbit = two_node_sync_orbit(steps=steps)
    return float(np.min(np.linalg.norm(orbit[skip:], axis=1)))


def _relaxation_field(x: float, y: float) -> tuple[float, float]:
    """``R(x, y) - (x, y)`` for the clipped two-node map, in scalar arithmetic."""
    first = min(1.0, max(-1.0, 2.0 * x - 2.0 * y))
    second = min(1.0, max(-1.0, 2.0 * x + 2.0 * y))
    return first - x, second - y


def _validate_relaxation(dt: float, steps: int, skip: int) -> None:
    if not (math.isfinite(dt) and dt > 0.0) or steps <= 1 or skip < 0 or skip >= steps:
        raise ValueError("invalid integration parameters")


def _relaxation_states(
    start: tuple[float, float], dt: float, steps: int
) -> Iterator[tuple[float, float]]:
    """Classical RK4 for ``xdot = R(x) - x``: the state at ``0, dt, ..., steps dt``."""
    x, y = float(start[0]), float(start[1])
    yield x, y
    for _ in range(steps):
        k1 = _relaxation_field(x, y)
        k2 = _relaxation_field(x + 0.5 * dt * k1[0], y + 0.5 * dt * k1[1])
        k3 = _relaxation_field(x + 0.5 * dt * k2[0], y + 0.5 * dt * k2[1])
        k4 = _relaxation_field(x + dt * k3[0], y + dt * k3[1])
        x += (dt / 6.0) * (k1[0] + 2.0 * k2[0] + 2.0 * k3[0] + k4[0])
        y += (dt / 6.0) * (k1[1] + 2.0 * k2[1] + 2.0 * k3[1] + k4[1])
        yield x, y


#: The default relaxation measurement: RK4 at ``dt = 5e-4`` over 100 time units,
#: of which the first 40 (about five periods) are discarded as transient.
RELAXATION_DT = 5e-4
RELAXATION_STEPS = 200_000
RELAXATION_SKIP = 80_000


def two_node_relaxation_trajectory(
    *,
    start: tuple[float, float] = (0.1, 0.2),
    dt: float = RELAXATION_DT,
    steps: int = RELAXATION_STEPS,
    skip: int = RELAXATION_SKIP,
) -> tuple[np.ndarray, float]:
    """Sample the relaxation orbit as an ``(n, 2)`` array plus the sample step.

    This is the same integration :func:`two_node_relaxation_orbit` measures, so a
    figure drawn from it and the radii that function reports cannot disagree.  The
    synchronous clipped map is a different object and is not sampled here.
    """
    _validate_relaxation(dt, steps, skip)
    stride = max(1, steps // 20_000)
    first = -(-skip // stride) * stride
    samples = [
        state
        for index, state in enumerate(_relaxation_states(start, dt, steps))
        if index > first and (index - 1 - first) % stride == 0
    ]
    return np.asarray(samples, dtype=float), stride * dt


def _hermite_root(t0: float, t1: float, v0: float, v1: float, d0: float, d1: float) -> float:
    """The zero of the cubic Hermite interpolant of ``v`` on ``[t0, t1]``.

    ``v0 < 0 <= v1`` brackets the zero, and ``d0``, ``d1`` are the derivatives
    at the ends, so the interpolant matches the step to third order.
    """
    h = t1 - t0

    def value(s: float) -> float:
        s2, s3 = s * s, s * s * s
        return (
            (2 * s3 - 3 * s2 + 1) * v0
            + (s3 - 2 * s2 + s) * h * d0
            + (-2 * s3 + 3 * s2) * v1
            + (s3 - s2) * h * d1
        )

    low, high = 0.0, 1.0
    for _ in range(60):
        middle = 0.5 * (low + high)
        if value(middle) < 0.0:
            low = middle
        else:
            high = middle
    return t0 + 0.5 * (low + high) * h


class _RelaxationOrbit(TypedDict):
    section_crossings: int
    min_radius: float
    max_radius: float
    period: float
    period_spread: float


def two_node_relaxation_orbit(
    *,
    start: tuple[float, float] = (0.1, 0.2),
    dt: float = RELAXATION_DT,
    steps: int = RELAXATION_STEPS,
    skip: int = RELAXATION_SKIP,
) -> _RelaxationOrbit:
    """The periodic orbit of the two-node relaxation ``xdot = R(x) - x``, measured.

    Proposition 15's clipped map has the origin as its only equilibrium, and the
    relaxation Jacobian there has eigenvalues ``1 +/- 2i``, so the origin is a
    source and every nonconstant trajectory approaches a periodic orbit.  The
    source reports a minimum radius of at least ``0.84`` and a period of
    ``7.58`` relaxation time units for this control.  This function measures
    the orbit with classical RK4 and is a measurement, not a proof.

    After discarding ``skip`` steps, the least and greatest radius are read at
    every integration step.  The period is the mean interval between
    successive upward crossings of the positive ``x`` axis, each located at the
    root of the cubic Hermite interpolant of ``y`` over the step that brackets
    it, so the estimate is not quantised to the step or to a sample stride.
    ``period_spread`` is the range of the individual intervals, which exposes an
    unconverged transient.  :func:`two_node_relaxation_cycle` computes the same
    orbit by a route that shares no integration code, and the registry compares
    the two.  The field is only piecewise smooth, so RK4 loses its fourth order
    at the switching lines; the defaults put the measured period and radii
    within about ``1e-8`` of that route.

    The synchronous clipped map is a different object; :func:`two_node_sync_orbit`
    and :func:`two_node_orbit_min_radius` measure that one.
    """
    _validate_relaxation(dt, steps, skip)
    least, greatest = math.inf, 0.0
    crossings: list[float] = []
    previous: tuple[float, float] | None = None
    for index, state in enumerate(_relaxation_states(start, dt, steps)):
        if index < skip:
            continue
        radius = math.hypot(*state)
        least, greatest = min(least, radius), max(greatest, radius)
        if previous is not None and previous[1] < 0.0 <= state[1] and previous[0] > 0.0 < state[0]:
            crossings.append(
                _hermite_root(
                    (index - 1) * dt,
                    index * dt,
                    previous[1],
                    state[1],
                    _relaxation_field(*previous)[1],
                    _relaxation_field(*state)[1],
                )
            )
        previous = state
    intervals = [later - earlier for earlier, later in zip(crossings, crossings[1:])]
    if not intervals:
        raise ValueError("the integration window holds fewer than two section crossings")
    return {
        "min_radius": least,
        "max_radius": greatest,
        "period": sum(intervals) / len(intervals),
        "period_spread": max(intervals) - min(intervals),
        "section_crossings": len(crossings),
    }


# The closed-form route.  Each clipping regime of the relaxation is an affine
# system z' = M z + c whose flow has a closed form, so the orbit can be followed
# from switching line to switching line without a time-stepping integrator.


def _relaxation_regime(x: float, y: float) -> tuple[int, int]:
    """The clipping state of each coordinate: ``-1`` or ``1`` if clipped, else ``0``."""

    def side(value: float) -> int:
        return 1 if value > 1.0 else (-1 if value < -1.0 else 0)

    return side(2.0 * x - 2.0 * y), side(2.0 * x + 2.0 * y)


def _regime_constraints(regime: tuple[int, int], x: float, y: float) -> tuple[float, ...]:
    """Slacks that are nonnegative exactly while ``(x, y)`` stays in ``regime``."""
    slacks: list[float] = []
    for sign, linear in zip(regime, (2.0 * x - 2.0 * y, 2.0 * x + 2.0 * y)):
        if sign == 0:
            slacks.extend((1.0 - linear, 1.0 + linear))
        else:
            slacks.append(sign * linear - 1.0)
    return tuple(slacks)


def _regime_flow(
    regime: tuple[int, int], start: tuple[float, float], time: float
) -> tuple[float, float]:
    """The exact flow of the affine system of one clipping regime.

    A free first coordinate contributes the row ``(1, -2)`` and a free second
    one the row ``(2, 1)``; a clipped coordinate contributes ``-e_i`` and the
    constant ``sign_i``.  For a 2 x 2 matrix with half-trace ``tau`` and
    ``w^2 = tau^2 - det``, ``exp(M t) = e^{tau t} (C(t) I + S(t) (M - tau I))``
    with ``C, S = cosh(w t), sinh(w t) / w``, their trigonometric forms when
    ``w^2 < 0`` and ``1, t`` when ``w = 0``.
    """
    s1, s2 = regime
    a, b = (-1.0, 0.0) if s1 else (1.0, -2.0)
    c, d = (0.0, -1.0) if s2 else (2.0, 1.0)
    shift = (float(s1), float(s2))
    determinant = a * d - b * c
    rest = (
        -(d * shift[0] - b * shift[1]) / determinant,
        -(a * shift[1] - c * shift[0]) / determinant,
    )
    u = (start[0] - rest[0], start[1] - rest[1])
    tau = 0.5 * (a + d)
    w_squared = tau * tau - determinant
    if w_squared > 0.0:
        w = math.sqrt(w_squared)
        cosine, sine = math.cosh(w * time), math.sinh(w * time) / w
    elif w_squared < 0.0:
        w = math.sqrt(-w_squared)
        cosine, sine = math.cos(w * time), math.sin(w * time) / w
    else:
        cosine, sine = 1.0, time
    growth = math.exp(tau * time)
    return (
        rest[0] + growth * (cosine * u[0] + sine * ((a - tau) * u[0] + b * u[1])),
        rest[1] + growth * (cosine * u[1] + sine * (c * u[0] + (d - tau) * u[1])),
    )


#: The four half-axes in counter-clockwise order, each as the coordinate that
#: changes sign on arrival and the sign of the other coordinate there.
_RELAXATION_HALF_AXES: tuple[tuple[int, int, int], ...] = (
    (0, 1, -1),  # positive y axis: x falls through zero with y > 0
    (1, -1, -1),  # negative x axis: y falls through zero with x < 0
    (0, -1, 1),  # negative y axis: x rises through zero with y < 0
    (1, 1, 1),  # positive x axis: y rises through zero with x > 0
)


def _relaxation_quarter(
    start: tuple[float, float], target: tuple[int, int, int], *, scan: float
) -> tuple[tuple[float, float], float, float, float]:
    """Follow the exact flow from ``start`` to the next half-axis ``target``.

    Returns the arrival point, the elapsed time and the least and greatest
    radius on the way.  Within a regime the flow is sampled every ``scan``
    time units for a sign change of a slack or of the section coordinate, the
    event is bisected to machine precision on the closed form, and the next
    regime is read a short step along the field from the switching point.
    """
    crossing, other_sign, direction = target
    point = start
    elapsed = 0.0
    least = greatest = math.hypot(*start)
    for _ in range(64):
        field = _relaxation_field(*point)
        regime = _relaxation_regime(point[0] + 1e-9 * field[0], point[1] + 1e-9 * field[1])

        def arrived(p: tuple[float, float]) -> bool:
            return direction * p[crossing] >= 0.0 and other_sign * p[1 - crossing] > 0.0

        def left(p: tuple[float, float]) -> bool:
            return min(_regime_constraints(regime, *p)) < 0.0

        time = 0.0
        while True:
            later = _regime_flow(regime, point, time + scan)
            if arrived(later) or left(later):
                break
            time += scan
            if time > 50.0:  # pragma: no cover - the orbit switches within one period
                raise AssertionError("the closed-form flow left no regime")
        low, high = time, time + scan
        for _ in range(200):
            middle = 0.5 * (low + high)
            probe = _regime_flow(regime, point, middle)
            if arrived(probe) or left(probe):
                high = middle
            else:
                low = middle
            if high - low <= 1e-15 * max(1.0, high):
                break
        # The radius is smooth on the arc, so a golden-section search on a
        # bracket from a dense grid locates its least and greatest values.
        for sign in (1.0, -1.0):
            grid = [high * k / 64 for k in range(65)]
            best = min(
                range(65), key=lambda k: sign * math.hypot(*_regime_flow(regime, point, grid[k]))
            )
            a, b = grid[max(0, best - 1)], grid[min(64, best + 1)]
            ratio = (math.sqrt(5.0) - 1.0) / 2.0
            for _ in range(120):
                inner_a, inner_b = b - ratio * (b - a), a + ratio * (b - a)
                if sign * math.hypot(*_regime_flow(regime, point, inner_a)) < sign * math.hypot(
                    *_regime_flow(regime, point, inner_b)
                ):
                    b = inner_b
                else:
                    a = inner_a
            radius = math.hypot(*_regime_flow(regime, point, 0.5 * (a + b)))
            least, greatest = (
                (min(least, radius), greatest) if sign > 0 else (least, max(greatest, radius))
            )
        point = _regime_flow(regime, point, high)
        elapsed += high
        if arrived(point):
            snapped = list(point)
            snapped[crossing] = 0.0
            return (snapped[0], snapped[1]), elapsed, least, greatest
    raise AssertionError("the closed-form flow switched regimes too often")  # pragma: no cover


class _RelaxationTurn(TypedDict):
    times: tuple[float, ...]
    radius: float
    min_radius: float
    max_radius: float


def _relaxation_turn(radius: float, *, scan: float) -> _RelaxationTurn:
    """One counter-clockwise turn of the exact flow from ``(radius, 0)``."""
    point = (radius, 0.0)
    times: list[float] = []
    least, greatest = math.inf, 0.0
    for target in _RELAXATION_HALF_AXES:
        point, time, low, high = _relaxation_quarter(point, target, scan=scan)
        times.append(time)
        least, greatest = min(least, low), max(greatest, high)
    return {"radius": point[0], "times": tuple(times), "min_radius": least, "max_radius": greatest}


def two_node_relaxation_cycle(*, scan: float = 1e-3) -> dict[str, float]:
    """The relaxation limit cycle by exact piecewise-affine flow, without RK4.

    Each clipping regime of ``xdot = R(x) - x`` is affine, so its flow is a
    closed-form matrix exponential and the orbit can be followed from one
    switching line to the next, with each switching time bisected on the closed
    form.  The full-turn return map of the positive ``x`` axis is solved for
    its fixed point by the secant method; the period is the return time there,
    and the least and greatest radii are refined by golden-section search on
    each arc.  The field commutes with the quarter turn ``(x, y) -> (-y, x)``,
    so the four quarter times of the cycle agree; ``quarter_time_spread``
    reports how closely, as a check rather than an assumption.  The slope of
    the return map at the fixed point is its Floquet multiplier, which sets how
    fast a measured transient decays.

    Nothing here shares code with :func:`two_node_relaxation_orbit` except the
    clipped field, which picks the regime entered at a switching point.
    """
    if not (math.isfinite(scan) and 0.0 < scan <= 0.01):
        raise ValueError("the event scan step must lie in (0, 0.01]")

    def residual(radius: float) -> float:
        return float(_relaxation_turn(radius, scan=scan)["radius"]) - radius

    previous, current = 0.8, 0.9
    f_previous, f_current = residual(previous), residual(current)
    for _ in range(60):
        if f_current == f_previous:
            break
        previous, current = (
            current,
            current - f_current * (current - previous) / (f_current - f_previous),
        )
        f_previous, f_current = f_current, residual(current)
        if abs(f_current) < 1e-14:
            break
    turn = _relaxation_turn(current, scan=scan)
    times = turn["times"]
    step = 1e-6
    slope = (
        float(_relaxation_turn(current + step, scan=scan)["radius"])
        - float(_relaxation_turn(current - step, scan=scan)["radius"])
    ) / (2.0 * step)
    return {
        "section_radius": current,
        "closure_residual": abs(float(turn["radius"]) - current),
        "period": sum(times),
        "quarter_time_spread": max(times) - min(times),
        "min_radius": turn["min_radius"],
        "max_radius": turn["max_radius"],
        "return_map_slope": slope,
    }


# ---------------------------------------------------------------------------
# 6. Carrier invariants of native repair
# ---------------------------------------------------------------------------


def path_multiplicity_census() -> dict[int, int]:
    """Count native transitions by multiplicity over the seventy-eight states.

    Thirty seams and two coins give sixty transitions out of every
    configuration, so the uniform schedule reaches a target with probability
    ``m / 60`` where ``m`` is that target's multiplicity.  Over the whole shell
    the multiplicities are exactly ``{1, 2, 50, 52}``, and they sort the
    seventy-eight states into three classes:

    * the 30 binary states whose two units share a seam have eight hops of
      multiplicity ``1`` and a self-loop of multiplicity ``52``;
    * the 36 binary states whose two units share no seam have ten hops of
      multiplicity ``1`` and a self-loop of multiplicity ``50``;
    * the 12 states with both units on one port have five targets of
      multiplicity ``2`` (both coins move one unit across the same seam) and a
      self-loop of multiplicity ``50``.

    The census therefore holds 600 entries of multiplicity ``1``, 60 of ``2``,
    48 of ``50`` and 30 of ``52``.  The conditional surprisal of a path is a sum
    of ``log(60 / m)`` terms drawn from this set.
    """
    carrier = icosahedral_carrier()
    census: dict[tuple[tuple[int, ...], tuple[int, ...]], int] = {}
    for state in carrier.shell_configurations(total=2):
        for a, b in carrier.edges:
            for coin in (0, 1):
                outcome = classify_native_outcome(state, (a, b), coin)
                step = outcome["step"]
                key = (step.before, step.after)
                census[key] = census.get(key, 0) + 1
    counts: dict[int, int] = {}
    for multiplicity in census.values():
        counts[multiplicity] = counts.get(multiplicity, 0) + 1
    return dict(sorted(counts.items()))


def path_multiplicity_values() -> tuple[int, ...]:
    """The distinct native transition multiplicities, ``(1, 2, 50, 52)``."""
    return tuple(path_multiplicity_census())


def native_transition_probabilities(
    loads: Sequence[int],
) -> dict[tuple[int, ...], Fraction]:
    """The one-attempt transition law out of ``loads`` under the uniform schedule.

    One attempt draws one of the thirty seams uniformly and a fair coin: sixty
    equally likely draws, so a target reached by ``m`` of them has probability
    ``m / 60``.  The probability space is the set of draws and the only
    conditioning is on the start configuration.  On the binary shell this is
    the kernel of OPH's Mamenas-Visser native flight at transposition rate one
    half (``exact_law``, cited in ``data/sources.json``), whose test keeps two
    adjacent markers in place with probability ``13/15``.

    From ``(1, 1, 0, ..., 0)``, whose two units share a seam, the law stays put
    with probability ``52/60 = 13/15`` and reaches each of eight neighbouring
    configurations with probability ``1/60``.  Every one of the sixty draws has
    zero quadratic decrease there.
    """
    carrier = icosahedral_carrier()
    draws = 2 * len(carrier.edges)
    counts: dict[tuple[int, ...], int] = {}
    for a, b in carrier.edges:
        for coin in (0, 1):
            target = native_repair(loads, (a, b), coin).after
            counts[target] = counts.get(target, 0) + 1
    return {target: Fraction(count, draws) for target, count in counts.items()}


#: The two seams of OPH's two-event observer, as the OPH book describes it
#: (chapter 19, cited in ``data/sources.json``).
FEEDBACK_FIRST_SEAM: tuple[int, int] = (0, 1)
FEEDBACK_SECOND_SEAM: tuple[int, int] = (0, 5)


class _FeedbackOccupation(TypedDict):
    paths: int
    case_analysis: Fraction
    occupation: Fraction
    second_seam_mass: Fraction
    selector_disconnected: Fraction
    selector_independent: Fraction


def record_feedback_occupation() -> _FeedbackOccupation:
    """Port-zero occupation of OPH's two-event record-controlled observer.

    The protocol is the one the OPH book and 'Agreement and Surprise' state;
    this function enumerates it under native repair.  The source is uniform
    over the 66 binary configurations.  Event one repairs the seam
    ``(0, 1)`` with a fair coin and records the signed current.  The selector
    reads that record and nothing else: event two repairs ``(0, 5)`` when the
    first current is positive and ``(0, 1)`` otherwise, again with a fair coin.
    The readout is the mean final load at port zero over the 264 equally
    weighted paths.

    Two controls keep the native records and change only the selector.  With
    the selector disconnected, event two always repairs ``(0, 1)``.  With an
    independent selector, event two repairs ``(0, 5)`` with the same frequency
    ``5/66`` whatever the first record says.  Both give ``1/6``, the occupation
    of the uniform binary state, so the shift to ``35/264`` is caused by the
    retained record and by nothing in the action frequencies.

    ``case_analysis`` is a second route that enumerates nothing.  A positive
    first current needs the unit on port zero with port one empty and coin
    zero, which has probability ``(10/66) / 2 = 5/66``; port five then holds
    the other unit one time in ten and a fair coin returns it to port zero.
    The doubled seam contributes ``1/66`` and the remaining one-unit mass
    ``15/66`` ends on port zero half the time.
    """
    carrier = icosahedral_carrier()
    first, second = FEEDBACK_FIRST_SEAM, FEEDBACK_SECOND_SEAM
    seams = {tuple(sorted(edge)) for edge in carrier.edges}
    if first not in seams or second not in seams:  # pragma: no cover - chart invariant
        raise AssertionError("the observer's seams are not seams of the carrier")
    sources = carrier.binary_shell_configurations()
    paths = 0
    occupation = Fraction(0)
    second_seam_mass = Fraction(0)
    disconnected = Fraction(0)
    weight = Fraction(1, 4 * len(sources))
    after_first: list[tuple[int, ...]] = []
    for source in sources:
        for first_coin in (0, 1):
            step = native_repair(source, first, first_coin)
            after_first.append(step.after)
            chosen = second if step.current > 0 else first
            for second_coin in (0, 1):
                paths += 1
                occupation += weight * native_repair(step.after, chosen, second_coin).after[0]
                disconnected += weight * native_repair(step.after, first, second_coin).after[0]
                if chosen == second:
                    second_seam_mass += weight
    independent = Fraction(0)
    for state in after_first:
        for seam, seam_weight in ((second, second_seam_mass), (first, 1 - second_seam_mass)):
            for second_coin in (0, 1):
                independent += (
                    weight * seam_weight * native_repair(state, seam, second_coin).after[0]
                )
    binary = len(sources)
    one_unit_on_seam = 2 * (carrier.port_count - 2)
    positive_current = Fraction(one_unit_on_seam // 2, binary) / 2
    case_analysis = (
        positive_current * Fraction(1, carrier.port_count - 2) / 2
        + Fraction(1, binary)
        + (Fraction(one_unit_on_seam, binary) - positive_current) / 2
    )
    return {
        "paths": paths,
        "occupation": occupation,
        "case_analysis": case_analysis,
        "second_seam_mass": second_seam_mass,
        "selector_disconnected": disconnected,
        "selector_independent": independent,
    }


def four_cycle_local_minimum() -> dict[str, object]:
    """A compatible state and a non-compatible local minimum of a discrepancy.

    On a four-cycle with equality constraints the states ``0000`` and ``1111``
    are compatible, while ``0011`` violates two edges and every single-bit flip
    also violates two, so a rule accepting only strict decreases of the
    violation count stops there.  An energy-descent argument therefore needs a
    completeness argument before termination can imply agreement.
    """
    cycle = ((0, 1), (1, 2), (2, 3), (3, 0))

    def violations(state: tuple[int, ...]) -> int:
        return sum(1 for a, b in cycle if state[a] != state[b])

    trap = (0, 0, 1, 1)
    flips = tuple(
        tuple(1 - value if position == index else value for position, value in enumerate(trap))
        for index in range(4)
    )
    flip_counts = tuple(violations(state) for state in flips)
    return {
        "compatible_states": ((0, 0, 0, 0), (1, 1, 1, 1)),
        "compatible_violations": (violations((0, 0, 0, 0)), violations((1, 1, 1, 1))),
        "trap": trap,
        "trap_violations": violations(trap),
        "flip_violations": flip_counts,
        "is_local_minimum": all(count >= violations(trap) for count in flip_counts),
    }


# ---------------------------------------------------------------------------
# 7. Free-energy form and its boundaries
# ---------------------------------------------------------------------------


def lyapunov_form(
    matrix: np.ndarray,
    *,
    gamma: np.ndarray | None = None,
) -> dict[str, np.ndarray]:
    """Solve ``A P + P A^T = -2 Gamma`` and return ``P``, ``Q`` and ``H``.

    Proposition 10 writes a stable linear law as ``A = -(Gamma - Q) H`` with
    ``Gamma`` and ``H`` positive definite and ``Q`` antisymmetric; the
    admissible ``H^{-1}`` are exactly the ``P`` for which ``A P + P A^T`` is
    negative definite, an open convex cone.
    """
    matrix = np.asarray(matrix, dtype=float)
    if matrix.ndim != 2 or matrix.shape[0] != matrix.shape[1]:
        raise ValueError("A must be square")
    dimension = matrix.shape[0]
    gamma = np.eye(dimension) if gamma is None else np.asarray(gamma, dtype=float)
    if gamma.shape != (dimension, dimension):
        raise ValueError("Gamma must match A")
    generator = np.kron(np.eye(dimension), matrix) + np.kron(matrix, np.eye(dimension))
    p = np.linalg.solve(generator, (-2.0 * gamma).reshape(-1)).reshape(dimension, dimension)
    p = 0.5 * (p + p.T)
    q = 0.5 * (matrix @ p - p @ matrix.T)
    return {"P": p, "Q": q, "H": np.linalg.inv(p)}


def lyapunov_form_exact(
    matrix: Sequence[Sequence[Fraction | int]],
    *,
    gamma: Sequence[Sequence[Fraction | int]] | None = None,
) -> dict[str, ExactMatrix]:
    """Solve ``A P + P A^T = -2 Gamma`` over the rationals; return ``P`` and ``Q``.

    The unknowns are the entries ``p_ij``, ``i <= j``, of the symmetric ``P``,
    one linear equation per entry ``i <= j`` of the matrix identity, and the
    system is solved by exact Gauss-Jordan elimination.  ``Q`` is
    ``(A P - P A^T) / 2``.  This shares no code with :func:`lyapunov_form`,
    which solves the Kronecker system in floating point.
    """
    a = [[Fraction(value) for value in row] for row in matrix]
    size = len(a)
    if size == 0 or any(len(row) != size for row in a):
        raise ValueError("A must be square")
    g = (
        [[Fraction(int(i == j)) for j in range(size)] for i in range(size)]
        if gamma is None
        else [[Fraction(value) for value in row] for row in gamma]
    )
    if len(g) != size or any(len(row) != size for row in g):
        raise ValueError("Gamma must match A")
    unknowns = [(i, j) for i in range(size) for j in range(i, size)]
    column = {pair: index for index, pair in enumerate(unknowns)}

    def slot(i: int, j: int) -> int:
        return column[(i, j) if i <= j else (j, i)]

    rows: list[list[Fraction]] = []
    for i, j in unknowns:
        row = [Fraction(0)] * (len(unknowns) + 1)
        for m in range(size):
            row[slot(m, j)] += a[i][m]  # (A P)_ij
            row[slot(i, m)] += a[j][m]  # (P A^T)_ij
        row[-1] = -2 * g[i][j]
        rows.append(row)
    for pivot_column in range(len(unknowns)):
        pivot = next(
            (r for r in range(pivot_column, len(rows)) if rows[r][pivot_column] != 0), None
        )
        if pivot is None:
            raise ValueError("the Lyapunov equation has no unique solution for this A")
        rows[pivot_column], rows[pivot] = rows[pivot], rows[pivot_column]
        lead = rows[pivot_column][pivot_column]
        rows[pivot_column] = [value / lead for value in rows[pivot_column]]
        for r in range(len(rows)):
            if r != pivot_column and rows[r][pivot_column] != 0:
                factor = rows[r][pivot_column]
                rows[r] = [x - factor * y for x, y in zip(rows[r], rows[pivot_column])]
    p = [[rows[slot(i, j)][-1] for j in range(size)] for i in range(size)]
    ap = [
        [sum((a[i][m] * p[m][j] for m in range(size)), Fraction(0)) for j in range(size)]
        for i in range(size)
    ]
    q = tuple(tuple((ap[i][j] - ap[j][i]) / 2 for j in range(size)) for i in range(size))
    return {"P": tuple(tuple(row) for row in p), "Q": q}


#: Proposition 10's displayed ``3 P`` and ``3 Q`` for the three-node control.
D_STABILITY_SOURCE_P = ((11, 4, -8), (4, 5, -2), (-8, -2, 9))
D_STABILITY_SOURCE_Q = ((0, 6, 4), (-6, 0, 13), (-4, -13, 0))


class _StabilityForm(TypedDict):
    P: np.ndarray[tuple[int, ...], np.dtype[np.float64]]
    Q: np.ndarray[tuple[int, ...], np.dtype[np.float64]]
    P_matches_source: bool
    Q_is_antisymmetric: bool
    Q_matches_source: bool
    exact_P_matches_source: bool
    exact_Q_matches_source: bool
    scaled_is_unstable: bool
    determinant: float
    residual: float
    leading_minors: tuple[float, ...]
    exact_P: ExactMatrix
    exact_Q: ExactMatrix
    exact_determinant: Fraction
    exact_leading_minors: tuple[Fraction, ...]


def d_stability_free_energy_form() -> _StabilityForm:
    """Proposition 10's displayed ``P`` and ``Q`` for the three-node control.

    With ``Gamma = I`` the stable ``A`` admits the Helmholtz form with
    ``P = (1/3)[[11, 4, -8], [4, 5, -2], [-8, -2, 9]]``, whose leading minors are
    ``11/3``, ``13/3`` and ``115/27``, and
    ``Q = (1/3)[[0, 6, 4], [-6, 0, 13], [-4, -13, 0]]``.  The scaled matrix
    ``D_4 A`` is unstable and admits no such form at all.

    ``P``, ``Q``, the minors and the determinant are computed twice: in
    floating point from the Kronecker solve, and exactly by
    :func:`lyapunov_form_exact` with minors by cofactor expansion.
    """
    form = lyapunov_form(D_STABILITY_A)
    residual = float(
        np.linalg.norm(D_STABILITY_A @ form["P"] + form["P"] @ D_STABILITY_A.T + 2.0 * np.eye(3))
    )
    expected_p = np.array(D_STABILITY_SOURCE_P, dtype=float) / 3.0
    expected_q = np.array(D_STABILITY_SOURCE_Q, dtype=float) / 3.0
    exact = lyapunov_form_exact(d_stability_exact_matrix(1))
    exact_p, exact_q = exact["P"], exact["Q"]
    exact_minors = tuple(
        _exact_determinant([row[:size] for row in exact_p[:size]]) for size in range(1, 4)
    )
    return {
        "P": form["P"],
        "Q": form["Q"],
        "residual": residual,
        "P_matches_source": bool(np.allclose(form["P"], expected_p, atol=1e-12)),
        "Q_matches_source": bool(np.allclose(form["Q"], expected_q, atol=1e-12)),
        "leading_minors": tuple(
            float(np.linalg.det(form["P"][:size, :size])) for size in range(1, 4)
        ),
        "determinant": float(np.linalg.det(form["P"])),
        "Q_is_antisymmetric": bool(np.allclose(form["Q"], -form["Q"].T, atol=1e-12)),
        "scaled_is_unstable": d_stability_unstable(4.0),
        "exact_P": exact_p,
        "exact_Q": exact_q,
        "exact_P_matches_source": exact_p
        == tuple(tuple(Fraction(value, 3) for value in row) for row in D_STABILITY_SOURCE_P),
        "exact_Q_matches_source": exact_q
        == tuple(tuple(Fraction(value, 3) for value in row) for row in D_STABILITY_SOURCE_Q),
        "exact_leading_minors": exact_minors,
        "exact_determinant": exact_minors[-1],
    }


def directed_gradient_control() -> dict[str, np.ndarray]:
    """The forward response and the exact gradient of a directed network.

    For the stable Jacobian ``J = [[-1, 2], [0, -1]]`` and loss derivative
    ``c = (1, 0)``, the direct nudging response is ``-J^{-1} c = (1, 0)``, while
    the adjoint that carries generic parameter sensitivity is
    ``-J^{-T} c = (1, 2)``.  A directed network's forward response therefore need
    not carry its exact gradient, which is where the two-settle rule leaves the
    energy-based family.
    """
    jacobian = np.array([[-1.0, 2.0], [0.0, -1.0]])
    derivative = np.array([1.0, 0.0])
    return {
        "jacobian": jacobian,
        "direct": -np.linalg.solve(jacobian, derivative),
        "adjoint": -np.linalg.solve(jacobian.T, derivative),
    }


def equilibrium_propagation_identity(
    *,
    theta: float = 0.25,
    target: float = 1.5,
    nudge: float = 1e-6,
    steps: int = 200,
) -> dict[str, float]:
    """Two settled states give the loss gradient on a scalar energy-based model.

    For ``F(theta, beta, x) = E(theta, x) + beta C(x)`` with a differentiable
    stationary branch ``x^beta_theta``, the loss ``J(theta) = C(x^0_theta)``
    satisfies ``dJ/dtheta = lim (1/beta)(dE/dtheta(theta, x^beta) -
    dE/dtheta(theta, x^0))``.  The model here is ``E = (x - theta)^2 / 2`` with
    ``C = (x - target)^2 / 2``, whose stationary branch is
    ``x^beta = (theta + beta * target) / (1 + beta)``; the contrast is exactly
    ``(theta - target) / (1 + beta)`` and the exact gradient is ``theta - target``.
    Both the closed form and an actual relaxation to each settled state are
    reported.
    """
    if nudge <= 0.0:
        raise ValueError("the nudge must be positive")
    if steps < 1:
        raise ValueError("steps must be positive")

    def stationary(beta: float) -> float:
        return (theta + beta * target) / (1.0 + beta)

    def settle(beta: float) -> float:
        rate = 0.9 / (1.0 + beta)
        state = 0.0
        for _ in range(steps):
            gradient = (state - theta) + beta * (state - target)
            state -= rate * gradient
            if abs(gradient) < 1e-15:
                break
        return state

    def energy_derivative(state: float) -> float:
        return -(state - theta)

    exact = theta - target
    closed_form = exact / (1.0 + nudge)
    relaxed = (energy_derivative(settle(nudge)) - energy_derivative(settle(0.0))) / nudge

    # The same contrast in exact rationals, with each settled state found by a
    # Newton step on the stationarity condition, which is exact for this
    # quadratic total energy, rather than read off the stationary branch.
    def newton_settle(beta: Fraction) -> Fraction:
        theta_q, target_q = Fraction(theta), Fraction(target)
        slope = (0 - theta_q) + beta * (0 - target_q)  # dF/dx at x = 0
        return -slope / (1 + beta)  # d2F/dx2 = 1 + beta

    rational_nudge = Fraction(nudge)
    exact_contrast = (
        -(newton_settle(rational_nudge) - Fraction(theta))
        + (newton_settle(Fraction(0)) - Fraction(theta))
    ) / rational_nudge
    return {
        "closed_form_contrast": closed_form,
        "relaxed_contrast": relaxed,
        "exact_gradient": exact,
        "closed_form_error": abs(closed_form - relaxed),
        "distance_to_gradient": abs(exact - closed_form),
        "expected_distance_to_gradient": abs(exact) * nudge / (1.0 + nudge),
        "exact_contrast_matches_closed_form": exact_contrast
        == (Fraction(theta) - Fraction(target)) / (1 + rational_nudge),
    }


class _SurpriseSandwich(TypedDict):
    lower_bound: float
    upper_bound: float
    bayesian_surprise: float
    inside: bool


def surprise_sandwich(
    interior_block: np.ndarray,
    residual: np.ndarray,
    bayesian_surprise: float,
) -> _SurpriseSandwich:
    """Theorem 7 item 5: the Bayesian surprise is pinned by the update residual.

    With ``g`` the update residual at the old rest and ``L_xx`` the interior
    block, ``(1/2) g^T L_xx^{-1} g`` lies between ``||g||^2 / (2 lambda_max)``
    and ``||g||^2 / (2 lambda_min)`` for the extreme eigenvalues of ``L_xx``.
    """
    interior_block = np.asarray(interior_block, dtype=float)
    residual = np.asarray(residual, dtype=float)
    eigenvalues = np.linalg.eigvalsh(interior_block)
    smallest = float(eigenvalues[0])
    largest = float(eigenvalues[-1])
    norm_squared = float(residual @ residual)
    lower = norm_squared / (2.0 * largest)
    upper = norm_squared / (2.0 * smallest)
    value = float(bayesian_surprise)
    return {
        "bayesian_surprise": value,
        "lower_bound": lower,
        "upper_bound": upper,
        "inside": bool(lower <= value <= upper),
    }


def contraction_displacement_bounds(rate: float, disagreement: float) -> dict[str, float]:
    """Theorem 20: ``D / (1 + q) <= ||x* - x|| <= D / (1 - q)``.

    ``D`` is the disagreement ``||R(x, e') - x||`` at any state ``x`` under the
    new evidence, and ``q < 1`` is the contraction rate.  These bound the
    equilibrium displacement; they bound no trajectory length or propagation
    time.
    """
    if not 0.0 <= rate < 1.0:
        raise ValueError("the contraction rate must lie in [0, 1)")
    if disagreement < 0.0:
        raise ValueError("the disagreement must be nonnegative")
    return {
        "lower": disagreement / (1.0 + rate),
        "upper": disagreement / (1.0 - rate),
    }


def replicator_asymmetric_control(points: int = 25, seed: int = 7) -> dict[str, object]:
    """Compare the payoff-quadratic gradient for two fixed payoff matrices.

    For a symmetric payoff ``A`` the replicator field equals ``M(x) grad F`` with
    ``F = (1/2) x^T A x`` at every interior point. The control samples interior
    points with a fixed seed. Its ``asymmetric_not_gradient`` result means the
    selected asymmetric matrix fails the test against this particular ``F``
    at every sampled point.
    """
    rng = np.random.default_rng(seed)
    symmetric = np.array([[0.0, 1.0, -1.0], [1.0, 0.0, 2.0], [-1.0, 2.0, 0.0]])
    asymmetric = np.array([[0.0, 2.0, -1.0], [-1.0, 0.0, 1.0], [1.0, -2.0, 0.0]])
    states = rng.dirichlet(np.ones(3), size=points)

    def is_gradient(payoff: np.ndarray, state: np.ndarray) -> bool:
        mean = float(state @ payoff @ state)
        field = state * (payoff @ state - mean)
        mobility = np.diag(state) - np.outer(state, state)
        gradient = 0.5 * (payoff + payoff.T) @ state
        return bool(np.allclose(field, mobility @ gradient, atol=1e-12))

    def is_gradient_exact(payoff: np.ndarray, state: tuple[Fraction, ...]) -> bool:
        a = [[Fraction(int(value)) for value in row] for row in payoff.tolist()]
        image = [sum((a[i][j] * state[j] for j in range(3)), Fraction(0)) for i in range(3)]
        mean = sum((state[i] * image[i] for i in range(3)), Fraction(0))
        field = [state[i] * (image[i] - mean) for i in range(3)]
        gradient = [
            sum(((a[i][j] + a[j][i]) / 2 * state[j] for j in range(3)), Fraction(0))
            for i in range(3)
        ]
        flow = [
            state[i] * gradient[i]
            - state[i] * sum((state[j] * gradient[j] for j in range(3)), Fraction(0))
            for i in range(3)
        ]
        return field == flow

    # Exact interior points, in rationals: the identity and its failure are
    # decided without a tolerance.
    rational = (
        (Fraction(1, 3), Fraction(1, 3), Fraction(1, 3)),
        (Fraction(1, 2), Fraction(3, 10), Fraction(1, 5)),
        (Fraction(1, 7), Fraction(2, 7), Fraction(4, 7)),
        (Fraction(5, 8), Fraction(1, 4), Fraction(1, 8)),
    )
    return {
        "symmetric_points": points,
        "symmetric_all_gradient": all(is_gradient(symmetric, state) for state in states),
        "asymmetric_not_gradient": not any(is_gradient(asymmetric, state) for state in states),
        "exact_points": len(rational),
        "exact_symmetric_all_gradient": all(
            is_gradient_exact(symmetric, state) for state in rational
        ),
        "exact_asymmetric_not_gradient": not any(
            is_gradient_exact(asymmetric, state) for state in rational
        ),
    }


class _ReplicatorPotential(TypedDict):
    field_equals_mobility_gradient: bool
    rates_agree: bool
    field_norm: float
    potential_rate_direct: float
    potential_rate_via_mobility: float


def replicator_potential_check(
    payoff: np.ndarray | None = None,
    frequencies: tuple[float, float, float] = (0.5, 0.3, 0.2),
) -> _ReplicatorPotential:
    """Selection as a potential flow on the frequency simplex.

    For ``xdot_i = x_i ((A x)_i - x^T A x)`` with symmetric payoffs and
    ``F(x) = (1/2) x^T A x``, the field is ``M(x) grad F`` with
    ``M = diag(x) - x x^T``, so ``Fdot = sum_i x_i ((A x)_i - x^T A x)^2 >= 0``:
    the specified selection model climbs a potential.  Absent types stay absent
    without mutation, and a boundary rest point can still be invadable, which is
    why this is a comparison class rather than a shared mechanism.
    """
    if payoff is None:
        payoff = np.array([[0.0, 1.0, -1.0], [1.0, 0.0, 2.0], [-1.0, 2.0, 0.0]])
    payoff = np.asarray(payoff, dtype=float)
    if payoff.shape != (3, 3) or not np.allclose(payoff, payoff.T):
        raise ValueError("the control uses a symmetric three-type payoff")
    state = np.asarray(frequencies, dtype=float)
    if abs(float(state.sum()) - 1.0) > 1e-12 or np.any(state < 0.0):
        raise ValueError("frequencies must be a probability vector")
    mean = float(state @ payoff @ state)
    gradient = payoff @ state
    field = state * (gradient - mean)
    mobility = np.diag(state) - np.outer(state, state)
    direct_rate = float(sum(state[i] * (gradient[i] - mean) ** 2 for i in range(3)))
    return {
        "field_equals_mobility_gradient": bool(np.allclose(field, mobility @ gradient)),
        "potential_rate_direct": direct_rate,
        "potential_rate_via_mobility": float(gradient @ mobility @ gradient),
        "rates_agree": bool(abs(direct_rate - float(gradient @ mobility @ gradient)) < 1e-15),
        "field_norm": float(np.linalg.norm(field)),
    }


# ---------------------------------------------------------------------------
# 9. Repair as conditioning
# ---------------------------------------------------------------------------


def repair_datum(loads: Sequence[int], seam: tuple[int, int]) -> tuple[int, tuple[int, ...]]:
    """The datum a repair of ``seam`` leaves visible.

    A repair conserves the total load on its seam and touches no other port, so
    the pair (seam total, every load off the seam) is the same before and after.
    Loads are nonnegative integers and the seam joins two distinct ports.
    The configurations that share a datum form its fibre.
    """
    a, b = seam
    if a == b:
        raise ValueError("a seam joins two distinct ports")
    if a < 0 or b < 0 or a >= len(loads) or b >= len(loads):
        raise IndexError("seam port outside the load vector")
    rest = tuple(int(load) for port, load in enumerate(loads) if port not in (a, b))
    return int(loads[a]) + int(loads[b]), rest


def repair_kernel(
    loads: Sequence[int],
    seam: tuple[int, int],
) -> dict[tuple[int, ...], Fraction]:
    """The law of one native repair of ``seam`` under its fair coin."""
    kernel: dict[tuple[int, ...], Fraction] = {}
    for coin in (0, 1):
        target = native_repair(loads, seam, coin).after
        kernel[target] = kernel.get(target, Fraction(0)) + Fraction(1, 2)
    return kernel


def conditioned_reference(
    reference: Sequence[Sequence[int]],
    loads: Sequence[int],
    seam: tuple[int, int],
) -> dict[tuple[int, ...], Fraction]:
    """The uniform law on ``reference`` conditioned on the datum of ``loads``.

    The result is uniform on the distinct reference configurations in the fibre
    of the datum, and empty when the reference gives the datum no weight.
    Nothing here calls the repair law.
    """
    datum = repair_datum(loads, seam)
    fibre = dict.fromkeys(tuple(state) for state in reference if repair_datum(state, seam) == datum)
    return dict.fromkeys(fibre, Fraction(1, len(fibre))) if fibre else {}


def fibre_free_energy(weights: Sequence[float], reference_size: int) -> float:
    """``F[q] = E_q[ln q(s) - ln pi(s, o)]`` for a law ``q`` on one fibre.

    The joint weight of a reference configuration and its datum is
    ``pi(s, o) = 1 / reference_size`` on the fibre, so ``F[q]`` is the negative
    entropy of ``q`` plus ``ln(reference_size)``. The reference must be nonempty.
    """
    total = float(sum(weights))
    if not math.isclose(total, 1.0, rel_tol=0.0, abs_tol=1e-12) or any(
        weight < 0 for weight in weights
    ):
        raise ValueError("weights must be a probability vector")
    if not isinstance(reference_size, Integral) or reference_size < 1:
        raise ValueError("reference size must be a positive integer")
    normalizer = math.log(reference_size)
    return float(sum(weight * (math.log(weight) + normalizer) for weight in weights if weight > 0))


class _RepairConditioning(TypedDict):
    asymmetric: int
    binary_states: int
    cases: int
    mismatches: int
    non_idempotent: int
    off_shell_binary_reference_holds: int
    off_shell_cases: int
    off_shell_failures: int
    off_shell_null_datum: int
    fibre_sizes: dict[int, int]


def repair_conditioning_census() -> _RepairConditioning:
    """Every native repair on the binary shell against exact conditioning.

    For each of the 66 binary configurations and each oriented seam, the law of
    the repair (route one, from the native seam event) is compared with the uniform
    binary reference conditioned on the repair's datum (route two, from the
    reference and the datum alone).  They agree in all 3960 cases.  A seam that
    holds one unit has a fibre of two configurations and the repair resamples
    the unit's side with equal weights; every other seam has a fibre of one.

    The identity belongs to the binary shell.  With the uniform law on all 78
    configurations as reference it fails at each of the twelve doubled states on
    the five seams that meet the doubled port: the repair sends ``(2, 0)`` to
    ``(1, 1)`` with certainty, and conditioning would spread the weight over
    ``(2, 0)``, ``(1, 1)`` and ``(0, 2)``.  With the binary reference those sixty
    repairs are again its conditional law, and the other seams of a doubled
    state carry a datum the binary reference gives no weight.
    """
    carrier = icosahedral_carrier()
    binary = carrier.binary_shell_configurations()
    shell = carrier.shell_configurations(total=2)
    binary_set = set(binary)
    doubled = [state for state in shell if state not in binary_set]
    oriented = [seam for a, b in carrier.edges for seam in ((a, b), (b, a))]
    cases = mismatches = non_idempotent = asymmetric = 0
    fibre_sizes: dict[int, int] = {}
    for state in binary:
        for seam in oriented:
            kernel = repair_kernel(state, seam)
            conditional = conditioned_reference(binary, state, seam)
            cases += 1
            mismatches += kernel != conditional
            fibre_sizes[len(conditional)] = fibre_sizes.get(len(conditional), 0) + 1
            for target, weight in kernel.items():
                again = repair_kernel(target, seam)
                non_idempotent += again != kernel
                asymmetric += again.get(state) != weight
    off_cases = off_failures = off_binary_holds = off_null = 0
    for state in doubled:
        for seam in carrier.edges:
            kernel = repair_kernel(state, seam)
            off_cases += 1
            off_failures += kernel != conditioned_reference(shell, state, seam)
            within_binary = conditioned_reference(binary, state, seam)
            if not within_binary:
                off_null += 1
            elif kernel == within_binary:
                off_binary_holds += 1
    return {
        "binary_states": len(binary),
        "cases": cases,
        "mismatches": mismatches,
        "fibre_sizes": dict(sorted(fibre_sizes.items())),
        "non_idempotent": non_idempotent,
        "asymmetric": asymmetric,
        "off_shell_cases": off_cases,
        "off_shell_failures": off_failures,
        "off_shell_binary_reference_holds": off_binary_holds,
        "off_shell_null_datum": off_null,
    }


class _RepairEntropy(TypedDict):
    largest_drop: float
    max_residual: float
    smallest_drop: float
    seams: int


def repair_entropy_identity() -> _RepairEntropy:
    """Relative entropy to the reference under one repair, for a mixed state.

    A repair ``K`` is a conditional expectation of the uniform reference ``u``,
    so for every law ``p`` on the binary shell
    ``D(p || u) = D(p || pK) + D(pK || u)``: the relative entropy to the
    reference falls by exactly ``D(p || pK)``.  The check uses the fixed law
    ``p(x_i)`` proportional to ``i + 1`` over the 66 binary configurations in
    their enumeration order and every one of the thirty seams.
    """
    carrier = icosahedral_carrier()
    binary = carrier.binary_shell_configurations()
    index = {state: position for position, state in enumerate(binary)}
    size = len(binary)
    norm = size * (size + 1) // 2
    law = [Fraction(position + 1, norm) for position in range(size)]

    def divergence(first: Sequence[Fraction], second: Sequence[Fraction]) -> float:
        return float(
            sum(
                float(p) * (math.log(float(p)) - math.log(float(q)))
                for p, q in zip(first, second)
                if p > 0
            )
        )

    uniform = [Fraction(1, size)] * size
    worst = 0.0
    smallest_drop = math.inf
    largest_drop = 0.0
    for seam in carrier.edges:
        image = [Fraction(0)] * size
        for state, weight in zip(binary, law):
            for target, mass in repair_kernel(state, seam).items():
                image[index[target]] += weight * mass
        drop = divergence(law, image)
        residual = divergence(law, uniform) - divergence(image, uniform) - drop
        worst = max(worst, abs(residual))
        smallest_drop = min(smallest_drop, drop)
        largest_drop = max(largest_drop, drop)
    return {
        "seams": len(carrier.edges),
        "max_residual": worst,
        "smallest_drop": smallest_drop,
        "largest_drop": largest_drop,
    }
