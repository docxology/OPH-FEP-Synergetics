"""Finite journal, measurement and field-readout experiments for Reciprocal Seam.

The journals use the package's own Goldberg duals and side order. The bridge
experiment likewise uses a synthetic pair of oriented hexagons with unit face
weights. Neither construction needs stored upstream records.
"""

from __future__ import annotations

from collections import deque
from fractions import Fraction
from functools import lru_cache
from itertools import product
from typing import TypedDict

from .federation import cell_graph

Peers = tuple[tuple[int, ...], ...]
# Each journal keys its reading, arrival version and local supplier by origin.
# The local side is None precisely at the home origin.
Record = tuple[int, int, int | None]
Journal = list[dict[int, Record]]


def _exchange(peers: Peers, dispatch: tuple[int, ...]) -> list[Journal]:
    """Dispatch one eligible write at a time, keeping every version available."""
    history: list[Journal] = [[{i: (i % 3, 0, None)}] for i in range(len(peers))]
    sealed: set[int] = set()
    while len(sealed) < len(peers):
        for owner in dispatch:
            if owner in sealed:
                continue
            version = len(history[owner])
            if any(len(history[p]) < version and p not in sealed for p in peers[owner]):
                continue
            previous = history[owner][-1]
            records = previous.copy()
            for slot, peer in enumerate(peers[owner]):
                # A sealed peer's terminal catalogue also answers later reads.
                supplied = history[peer][min(version - 1, len(history[peer]) - 1)]
                for origin, (reading, _, _) in supplied.items():
                    records.setdefault(origin, (reading, version, slot))
            history[owner].append(records)
            if len(records) == len(previous):
                sealed.add(owner)
            break
    return history


def _distances(peers: Peers, start: int) -> dict[int, int]:
    distance = {start: 0}
    frontier = deque([start])
    while frontier:
        owner = frontier.popleft()
        for peer in peers[owner]:
            if peer not in distance:
                distance[peer] = distance[owner] + 1
                frontier.append(peer)
    return distance


class _JournalCheck(TypedDict):
    homes: int
    min_seal: int
    max_seal: int
    ties: int
    versions_checked: int
    bfs_defects: int
    schedule_defects: int
    home_zero_origin_counts: tuple[int, ...]


def _journal_check(peers: Peers) -> _JournalCheck:
    owners = tuple(range(len(peers)))
    histories = _exchange(peers, owners)
    reverse = _exchange(peers, owners[::-1])
    distances = [_distances(peers, origin) for origin in owners]
    defects = 0
    ties = 0
    comparisons = 0
    for home, history in enumerate(histories):
        expected = {}
        for origin in distances[home]:
            depths = distances[origin]
            depth = depths[home]
            suppliers = [slot for slot, peer in enumerate(peers[home]) if depths[peer] == depth - 1]
            ties += len(suppliers) > 1
            expected[origin] = (origin % 3, depth, min(suppliers) if suppliers else None)
        defects += len(history) != max(distances[home].values()) + 2
        for version, records in enumerate(history):
            predicted = {o: r for o, r in expected.items() if r[1] <= version}
            defects += records != predicted
            comparisons += 1
    return {
        "homes": len(peers),
        "home_zero_origin_counts": tuple(len(records) for records in histories[0]),
        "min_seal": min(len(h) - 1 for h in histories),
        "max_seal": max(len(h) - 1 for h in histories),
        "ties": ties,
        "versions_checked": comparisons,
        "bfs_defects": defects,
        "schedule_defects": sum(
            left != right for left, right in zip(histories, reverse, strict=True)
        ),
    }


@lru_cache(maxsize=1)
def _goldberg_journal_results() -> tuple[_JournalCheck, ...]:
    return tuple(
        _journal_check(tuple(tuple(peer for _, peer in row) for row in cell_graph(level)))
        for level in (0, 1)
    )


def journal_census() -> dict[str, int | tuple[int, ...]]:
    """Check every origin, arrival side, reading and version on two duals."""
    small, large = _goldberg_journal_results()
    # A diamond with an isolated vertex gives a tied route and a singleton.
    disconnected = ((1, 2), (0, 3), (0, 3), (2, 1), ())
    control = _journal_check(disconnected)
    restricted = _exchange(disconnected, tuple(range(len(disconnected))))
    tie_side = restricted[3][-1][0][2]
    if tie_side is None:
        raise ValueError("the record from owner 0 must have an arrival side at owner 3")
    return {
        "level0_origin_counts": small["home_zero_origin_counts"],
        "level0_homes": small["homes"],
        "level1_homes": large["homes"],
        "level0_seal": small["max_seal"],
        "level1_seal": large["max_seal"],
        "level0_min_seal": small["min_seal"],
        "level1_min_seal": large["min_seal"],
        "tied_goldberg_pairs": small["ties"] + large["ties"],
        "versions_checked": sum(run["versions_checked"] for run in (small, large, control)),
        "bfs_defects": sum(run["bfs_defects"] for run in (small, large, control)),
        "schedule_defects": sum(run["schedule_defects"] for run in (small, large, control)),
        "isolated_records": len(restricted[4][-1]),
        "isolated_seal": len(restricted[4]) - 1,
        "connected_records": len(restricted[0][-1]),
        "diamond_tie_side": tie_side,
    }


def _reader_risk(prior: Fraction, yes: tuple[Fraction, Fraction]) -> Fraction:
    """Minimum zero-one risk, summing the smaller joint mass for each outcome."""
    coherent, dephased = yes
    other = 1 - prior
    return min(prior * coherent, other * dephased) + min(
        prior * (1 - coherent), other * (1 - dephased)
    )


_ReaderMatrix = tuple[tuple[int | Fraction, ...], ...]


def _phase_coordinates(matrix: _ReaderMatrix, signs: tuple[int, int]) -> _ReaderMatrix:
    """Conjugate a two-word density or effect by the signed basis change."""
    return tuple(tuple(signs[i] * matrix[i][j] * signs[j] for j in range(2)) for i in range(2))


def _born_hit(state: _ReaderMatrix, effect: _ReaderMatrix) -> Fraction:
    return Fraction(sum(state[i][j] * effect[j][i] for i, j in product(range(2), repeat=2)))


def _charge_residual(left: int, right: int, outgoing: int) -> tuple[int, int]:
    """Charge minus signed outgoing seam flux, in units of e/3 at the two owners."""
    return left - outgoing, right + outgoing


def reader_census() -> dict:
    """Derive Born likelihoods and the exact binary decision curves from them."""
    half = Fraction(1, 2)
    native_density = ((half, -half), (-half, half))
    native_hit = ((half, -half), (-half, half))
    signs = (1, -1)
    coherent = _phase_coordinates(native_density, signs)
    phase_hit = _phase_coordinates(native_hit, signs)
    dephased = ((half, 0), (0, half))
    link_zero = ((1, 0), (0, 0))
    events = {"link": link_zero, "phase": phase_hit}
    result: dict[
        str,
        Fraction
        | tuple[int, int]
        | tuple[tuple[int, int], ...]
        | tuple[tuple[Fraction, Fraction, Fraction], ...],
    ] = {}
    result["native_phase_hit"] = _born_hit(native_density, native_hit)
    result["single_basis_flip_hit"] = _born_hit(coherent, native_hit)
    # A double carries charge -3 on the left. A transfer raises the left
    # charge by three, balanced by +3 in its signed outgoing reading.
    flux_changes = (0, 3)
    result["word_flux_changes"] = flux_changes
    # Subtract the initial balances: an arbitrary background flux cancels at both ends.
    result["word_balance_changes"] = tuple(
        _charge_residual(left + 3, right, change)
        for (left, right), change in zip(((-3, 0), (0, -3)), flux_changes, strict=True)
    )
    positive = {}
    breakpoints = {Fraction(0), Fraction(1)}
    for name, event in events.items():
        channels = []
        for label, state in (("coherent", coherent), ("dephased", dephased)):
            yes = _born_hit(state, event)
            result[f"{name}_{label}"] = yes
            channels.append((yes, 1 - yes))
        # MAP and exhaustive decision-rule enumeration are separate routes.
        joint = [[half * p for p in row] for row in channels]
        positive[name] = channels[0][0], channels[1][0]
        result[f"{name}_risk"] = _reader_risk(half, positive[name])
        # The MAP action can change only where the two joint masses cross.
        for coherent_likelihood, dephased_likelihood in zip(*channels, strict=True):
            total = coherent_likelihood + dephased_likelihood
            if total:
                breakpoints.add(dephased_likelihood / total)
        result[f"{name}_enumerated_risk"] = min(
            sum(
                (joint[state][y] for state, y in product(range(2), repeat=2) if rule[y] != state),
                Fraction(0),
            )
            for rule in product(range(2), repeat=2)
        )
        result[f"{name}_posterior_yes"] = joint[0][0] / (joint[0][0] + joint[1][0])
    phase_yes, dephased_yes = positive["phase"]
    result["phase_threshold"] = dephased_yes / (phase_yes + dephased_yes)
    result["prior_curve"] = tuple(
        (p, _reader_risk(p, positive["link"]), _reader_risk(p, positive["phase"]))
        for p in sorted(breakpoints)
    )
    # A reader-independent fair coin discards the phase outcome. Both
    # preparations must then produce the same two link probabilities.
    for label, yes in zip(("coherent", "dephased"), positive["phase"], strict=True):
        result[f"postprocessed_{label}"] = yes * half + (1 - yes) * half
    return result


def _bridge_trace(kick: tuple[int, int], steps: int) -> tuple[list[Fraction], list[Fraction]]:
    """Read the receiver and bridge under a staggered unit-area field update."""
    faces = (tuple(range(6)), tuple(range(6, 12)))
    cycles = [tuple(zip(face, face[1:] + face[:1], strict=True)) for face in faces]
    # Orient each boundary seam along its face. The connecting seam borders none.
    bridge = (0, 6)
    receiver = (1, 2)
    electric = {edge: Fraction(edge == kick) for loop in cycles for edge in loop}
    electric[bridge] = Fraction(bridge == kick)
    magnetic = [Fraction(0) for _ in cycles]
    remote = [electric[receiver]]
    local = [electric[bridge]]
    step = Fraction(1, 3)
    for _ in range(steps):
        for f, loop in enumerate(cycles):
            magnetic[f] += step * sum(electric[edge] for edge in loop)
        for f, loop in enumerate(cycles):
            for edge in loop:
                electric[edge] -= step * magnetic[f]
        remote.append(electric[receiver])
        local.append(electric[bridge])
    return remote, local


def bridge_census() -> dict[str, int | Fraction]:
    """Compare remote and local records of bridge and same-face preparations."""
    reference, local_reference = _bridge_trace((-1, -1), 4)
    bridge, local_bridge = _bridge_trace((0, 6), 4)
    face, _ = _bridge_trace((0, 1), 4)
    # Independent eliminated-field recurrence for the same-face receiver:
    # all six boundary seams get the same increment. A unit kick makes the
    # electric circulation 1+6y, where y is the un-kicked receiver's reading.
    h_squared = Fraction(1, 9)
    recurrence = [Fraction(0), -h_squared]
    while len(recurrence) < len(face):
        y = recurrence[-1]
        recurrence.append(2 * y - recurrence[-2] - h_squared * (1 + 6 * y))
    return {
        "steps": len(face) - 1,
        "bridge_local_change": local_bridge[0] - local_reference[0],
        "bridge_final_local_change": local_bridge[-1] - local_reference[-1],
        "bridge_remote_change": max(abs(a - b) for a, b in zip(bridge, reference, strict=True)),
        "same_face_first": face[1],
        "same_face_fourth": face[4],
        "recurrence_defect": max(abs(a - b) for a, b in zip(face, recurrence, strict=True)),
    }
