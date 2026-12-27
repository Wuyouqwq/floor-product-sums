"""Bounded archive regression checks, distinct from a full proof rerun."""

from decimal import Decimal, localcontext
import hashlib
import json

from math_ai import workspace as ws
from math_ai.frontier.audit_compact_frontier import audit_construction


def check_archive():
    prefix = "frontier/merged_m1000000000000/final_compact/"
    summary = json.loads(ws.read_text(prefix + "summary.json", archived=True))
    stored = json.loads(ws.read_text(prefix + "independent_exact_audit.json", archived=True))[
        "merged_audit"
    ]
    if sum(summary["platforms_by_kind"].values()) != summary["frontier_platform_count"]:
        raise ValueError("Platform counts do not sum to the total")
    for left, right in (("m_max", "m_max"), ("frontier_platform_count", "platform_count")):
        if summary[left] != stored[right]:
            raise ValueError(f"Stored summary mismatch: {left}")
    fixture = json.loads(
        (ws.project_root() / "tests/fixtures/frontier_samples.json").read_text(encoding="utf8")
    )
    entries = ws.catalog()["entries"]
    entry = entries.get(fixture["source"])
    if entry is None or entry["sha256"] != fixture["source_sha256"]:
        raise ValueError("Regression sample belongs to a different frontier")
    sample_rows = fixture["rows"]
    if len(sample_rows) < 20:
        raise ValueError("Regression fixture must contain at least 20 leading records")
    with ws.open_input(fixture["source"], encoding="utf8", archived=True) as stream:
        actual_prefix = []
        for _ in range(20):
            line = stream.readline()
            if not line:
                raise ValueError("Archived frontier ended before the 20-row prefix")
            actual_prefix.append(json.loads(line))
    if actual_prefix != sample_rows[:20]:
        raise ValueError("Archived frontier prefix differs from the regression sample")
    counts = {
        "saved_frontier_samples": len(sample_rows),
        "live_prefix_rows": len(actual_prefix),
        "external_rows": 0,
    }
    with localcontext() as context:
        context.prec = 180

        def validate(row, score_field):
            score, cost = audit_construction(row["construction"])
            if score != row[score_field] or score < row.get("range_end", 0):
                raise ValueError(f"Construction score mismatch: {row}")
            if abs(cost - Decimal(row["cost_decimal"])) > Decimal("1e-110"):
                raise ValueError(f"Construction cost mismatch: {row}")

        for row in sample_rows:
            validate(row, "candidate_score")
        external_key = fixture["external_source"]
        external_entry = entries.get(external_key)
        expected_sha = fixture["external_source_sha256"]
        if external_entry is None or external_entry["sha256"] != expected_sha:
            raise ValueError("External regression input belongs to a different archive")
        external_hash = hashlib.sha256()
        with ws.open_input(external_key, "rb", archived=True) as stream:
            for line in stream:
                external_hash.update(line)
                if line.strip():
                    validate(json.loads(line), "score")
                    counts["external_rows"] += 1
        if external_hash.hexdigest() != expected_sha:
            raise ValueError("External construction archive failed its SHA-256 check")
        if counts["external_rows"] != fixture["external_row_count"]:
            raise ValueError("External construction archive has an unexpected row count")
    if sample_rows[-1]["range_end"] != summary["m_max"]:
        raise ValueError("Saved final interval does not reach the cutoff")
    return {
        "status": "PASS",
        **counts,
        "precision_digits": 180,
        "m_max": summary["m_max"],
        "platforms_in_saved_summary": summary["frontier_platform_count"],
        "scope": "Construction regression and stored-summary consistency; not a complete mathematical proof rerun.",
    }
