"""Schedule validator for SPLiT solver results."""

from __future__ import annotations

import itertools
from typing import Any, Dict, List, Tuple


def _positive_blocks(blocks: List[Dict[str, Any]], tol: float) -> List[Dict[str, Any]]:
    out = []
    for i, row in enumerate(blocks or []):
        duration = float(row.get("duration_hours", 0.0) or 0.0)
        if duration <= tol:
            continue
        item = dict(row)
        item["_idx"] = i
        item["_atom"] = int(row.get("atom", row.get("slot", i)))
        item["_period"] = int(row.get("period", 0))
        item["_combo"] = str(row.get("combo_name", row.get("combo_id", row.get("combo_index", ""))))
        item["_start"] = float(row.get("start_hour", 0.0) or 0.0)
        item["_end"] = float(row.get("end_hour", item["_start"] + duration) or 0.0)
        item["_duration"] = duration
        out.append(item)
    return sorted(out, key=lambda r: (r["_start"], r["_end"], r["_idx"]))


def _switch_events(blocks: List[Dict[str, Any]]) -> List[Dict[str, Any]]:
    events = []
    for prev, cur in zip(blocks, blocks[1:]):
        if prev["_combo"] == cur["_combo"]:
            continue
        if prev["_atom"] == cur["_atom"]:
            kind = "internal"
            left = right = cur["_period"]
        elif prev["_period"] == cur["_period"]:
            kind = "atom_boundary"
            left = right = cur["_period"]
        else:
            kind = "shift_boundary"
            left = prev["_period"]
            right = cur["_period"]
        events.append({
            "kind": kind,
            "atom": cur["_atom"],
            "hour": cur["_start"],
            "left_period": int(left),
            "right_period": int(right),
            "from_combo": prev["_combo"],
            "to_combo": cur["_combo"],
        })
    return events


def _period_template(blocks: List[Dict[str, Any]]) -> Dict[int, int]:
    periods = {int(b["_period"]) for b in blocks}
    return {p: 0 for p in range(max(periods) + 1)} if periods else {}


def _cap_for(caps: List[int], p: int) -> int:
    if not caps:
        return 0
    return int(caps[min(max(p, 0), len(caps) - 1)])


def _within(counts: Dict[int, int], caps: List[int]) -> bool:
    return all(v <= _cap_for(caps, p) for p, v in counts.items())


def _attribute_switches(events: List[Dict[str, Any]], blocks: List[Dict[str, Any]], caps: List[int]) -> Tuple[Dict[int, int], bool]:
    base = _period_template(blocks)
    flexible = []
    for event in events:
        if event["kind"] in ("internal", "atom_boundary"):
            base[event["right_period"]] = base.get(event["right_period"], 0) + 1
        else:
            flexible.append(event)
    if not flexible:
        return base, _within(base, caps)
    if len(flexible) <= 24:
        best = None
        for choices in itertools.product([0, 1], repeat=len(flexible)):
            counts = dict(base)
            for event, choose_right in zip(flexible, choices):
                p = event["right_period"] if choose_right else event["left_period"]
                counts[p] = counts.get(p, 0) + 1
            if _within(counts, caps):
                return counts, True
            if best is None or max(counts.values(), default=0) < max(best.values(), default=0):
                best = counts
        return best or base, False
    counts = dict(base)
    for event in flexible:
        p = event["right_period"]
        if counts.get(p, 0) >= _cap_for(caps, p):
            p = event["left_period"]
        counts[p] = counts.get(p, 0) + 1
    return counts, _within(counts, caps)


def validate_schedule(
    blocks: List[Dict[str, Any]],
    required_volume: float,
    objective: float | None,
    switch_caps: List[int],
    volume_tol: float = 1e-6,
    cost_tol: float = 1e-5,
) -> Dict[str, Any]:
    positive = _positive_blocks(blocks, volume_tol)
    volume = 0.0
    cost = 0.0
    for block in positive:
        duration = block["_duration"]
        volume += duration * float(block.get("flow", 0.0) or 0.0)
        cost += duration * float(block.get("power", 0.0) or 0.0) * float(block.get("price", 0.0) or 0.0)

    events = _switch_events(positive)
    counts, cap_ok = _attribute_switches(events, positive, switch_caps)
    split_atoms = sorted({e["atom"] for e in events if e["kind"] == "internal"})
    volume_error = volume - float(required_volume)
    cost_error = None if objective is None else cost - float(objective)
    return {
        "delivered_volume": volume,
        "energy_cost": cost,
        "volume_error": volume_error,
        "cost_error": cost_error,
        "volume_ok": abs(volume_error) <= volume_tol,
        "cost_ok": True if cost_error is None else abs(cost_error) <= cost_tol,
        "actual_switches_total": len(events),
        "switches_by_period": {str(k): int(v) for k, v in sorted(counts.items())},
        "max_switches_in_any_period": max(counts.values(), default=0),
        "switch_cap_ok": cap_ok,
        "num_internal_split_atoms": len(split_atoms),
        "theorem_ok": len(split_atoms) <= 1,
    }
