"""Published measurements from versioned external receipts, distinct from local probes."""

from fractions import Fraction

from ..analysis.provenance import bundled_sources_path, load_receipts, load_sources

_SOURCES = {pin.id: pin for pin in load_sources(bundled_sources_path())}
_RECEIPTS = {receipt.id: receipt for receipt in load_receipts(bundled_sources_path())}
_OPH = _SOURCES["oph"]
_ARCHIVE = _SOURCES["large_defect_collider"]

# The Level 1 observations are served from a versioned CloudFront prefix rather
# than a Git checkout, so they carry a manifest digest instead of a commit. The
# receipt is named in the source register; this package does not re-host or copy
# its material.
_LEVEL_ONE_RECEIPT = _RECEIPTS["level_one_observations"]
_LEVEL_ONE = f"{_LEVEL_ONE_RECEIPT.url} (SHA-256 {_LEVEL_ONE_RECEIPT.sha256})"
_JOURNAL = (
    f"{_OPH.url}/blob/{_OPH.revisions['r2081']}/model/candidate_laws/"
    "reciprocal_seam/experiments/causal_order/versioned_repair_results.json"
)
_PULSES = (
    f"{_ARCHIVE.url}/blob/{_ARCHIVE.commit}/docs/data/evidence/checks/signed_pulses_checks.json"
)
_RECEIVER = (
    f"{_OPH.url}/blob/{_OPH.revisions['post-r2081']}/model/candidate_laws/"
    "reciprocal_seam/openwave/experiments/native_record_provenance/readings.json"
)

# Count each undirected gateway once, matching the endpoint receipts by
# reversed loads, verdict and dependency depth. All strict pairs had loads (0,2).
_QUIET = {(0, 0): 4, (0, 1): 22, (1, 1): 53, (1, 2): 21, (2, 2): 2}
_STRICT, _ABSTAINED = 3, 15
_ENROLLED = sum(_QUIET.values()) + _STRICT
_PAIRS = _LEVEL_ONE + " material/rows.u8, paired via material/neighbors.u32 and reverse.u8"

_LEVELS = (1, 3, 4)
_FIRST_SEED, _LAST_SEED = 2026120113, 2026120128
_REGISTERED_FIELD = _PULSES + " records[level=4,seed=2026120113].probe"
# Loaded-background kick-on minus kick-off at the first receiver.
_FORWARD_CHANGE = Fraction(34, 45) - Fraction(13, 15)
# Initial and settled loads for the Level 202 primary material cut.
_STOCK_COUNTS = ((13, 10, 0), (0, 140, 0), (0, 9, 22))
_STRICT_SOURCES, _BLIND_SOURCES = 6, 2

ARCHIVED_OBSERVATIONS = {
    "archive.field_levels": (_LEVELS, _PULSES + " levels"),
    "archive.level_owner_counts": (
        tuple(20 * 4**level for level in _LEVELS),
        "Complete triangulations have 20·4^level owners; levels from " + _PULSES,
    ),
    "archive.contact_level": (1, _LEVEL_ONE + " run"),
    "archive.contact_seed": (_FIRST_SEED, _LEVEL_ONE + " seed"),
    "archive.quiet_pair": ((0, 16), _PAIRS + " owner/slot (0,0) and (16,2)"),
    "archive.strict_pair": ((1, 3), _PAIRS + " owner/slot (1,1) and (3,0)"),
    "archive.gateways": (_ENROLLED + _ABSTAINED, _PAIRS + " all paired verdicts"),
    "archive.enrolled_gateways": (_ENROLLED, _PAIRS + " positive matched dependency depth"),
    "archive.quiet_single_vacancy": (_QUIET[(0, 1)], _PAIRS + " quiet with unordered loads (0,1)"),
    "archive.strict_double_vacancy": (_STRICT, _PAIRS + " strict with unordered loads (0,2)"),
    "archive.journal_owners": (320, _JOURNAL + " owners"),
    "archive.journal_schedules": (8, _JOURNAL + " distinct_dispatches"),
    "archive.journal_home": (0, _JOURNAL + " origins_in_owner_zero_first_comparison"),
    "archive.journal_ascending": (4, _JOURNAL + " size of ascending first-comparison origin list"),
    "archive.journal_descending": (
        317,
        _JOURNAL + " size of descending first-comparison origin list",
    ),
    "archive.pulse_level": (_LEVELS[-1], _REGISTERED_FIELD),
    "archive.pulse_source": ((0, 1024), _REGISTERED_FIELD + ".sourceOwners"),
    "archive.pulse_receivers": ((1, 3), _REGISTERED_FIELD + ".receiverOwners"),
    "archive.forward_change": (
        str(_FORWARD_CHANGE),
        _REGISTERED_FIELD + ".loadedKicked[0] minus loaded[0]",
    ),
    "archive.reverse_change": (
        str(-_FORWARD_CHANGE),
        _REGISTERED_FIELD + ".loadedKicked[1] minus loaded[1]",
    ),
    "archive.pulse_comparisons": (
        len(_LEVELS) * (_LAST_SEED - _FIRST_SEED + 1),
        _PULSES + " seed_series × levels",
    ),
    "archive.receiver_level": (202, _RECEIVER + " level"),
    "archive.receiver_home": (0, _RECEIVER + " journal.observer_0_version_0_origin"),
    "archive.journal_versions": (
        12 - 0 + 1,
        _RECEIVER + " journal.origin_reports_versions_0_through_12",
    ),
    "archive.origin_reports": (
        sum(map(sum, _STOCK_COUNTS)),
        _RECEIVER + " journal.reported_by_settled_load_0_1_2",
    ),
    "archive.changed_origins": (
        sum(count for i, row in enumerate(_STOCK_COUNTS) for j, count in enumerate(row) if i != j),
        _RECEIVER + " journal.reported_by_settled_load_0_1_2 (off-diagonal total)",
    ),
    "archive.receiver_radius": (3000, _RECEIVER + " slice_manifest_sha256.3000"),
    "archive.resolved_sources": (
        _STRICT_SOURCES - _BLIND_SOURCES,
        _RECEIVER + " strict_primary_transfers minus unobservable_source_indices_at_all_ticks",
    ),
    "archive.strict_sources": (_STRICT_SOURCES, _RECEIVER + " length of strict_primary_transfers"),
}
