"""CSV I/O and shared time-atom utilities for the SPLiT package."""

from __future__ import annotations

import csv
import datetime as dt
import math
from pathlib import Path
from typing import Any, Dict, Iterable, List, Tuple


ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "data"
RESULTS_DIR = ROOT / "results"


def read_csv(path: str | Path) -> List[Dict[str, str]]:
    with Path(path).open("r", encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def write_csv(path: str | Path, rows: Iterable[Dict[str, Any]], fieldnames: List[str]) -> None:
    target = Path(path)
    target.parent.mkdir(parents=True, exist_ok=True)
    with target.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(project_result_row(row, fieldnames) for row in rows)


def append_csv(path: str | Path, rows: Iterable[Dict[str, Any]], fieldnames: List[str]) -> None:
    target = Path(path)
    target.parent.mkdir(parents=True, exist_ok=True)
    exists = target.exists() and target.stat().st_size > 0
    with target.open("a", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames, extrasaction="ignore")
        if not exists:
            writer.writeheader()
        writer.writerows(project_result_row(row, fieldnames) for row in rows)


def project_result_row(row: Dict[str, Any], fieldnames: List[str] | None = None) -> Dict[str, Any]:
    columns = fieldnames or RESULT_COLUMNS
    return {key: row.get(key, "") for key in columns}


def task_id_from(value: str | Path) -> str:
    stem = Path(str(value)).stem
    return stem if stem.startswith("task") else str(value)


def load_case(task_id: str | Path, data_dir: str | Path | None = None) -> Dict[str, Any]:
    """Load one case from CSV-only inputs."""
    data = Path(data_dir) if data_dir is not None else DATA_DIR
    tid = task_id_from(task_id)

    params = {row["task_id"]: row for row in read_csv(data / "parameters.csv")}
    if tid not in params:
        raise FileNotFoundError(f"{tid} is not listed in data/parameters.csv")
    p = params[tid]

    combos = []
    flow_min = float(p["flow_rate_min_m3h"])
    flow_max = float(p["flow_rate_max_m3h"])
    for idx, row in enumerate(read_csv(data / "tasks" / f"{tid}.csv")):
        flow = float(row["flow_rate_m3h"])
        power = float(row["total_power_kw"])
        if flow_min <= flow <= flow_max:
            combos.append({
                "combo_id": idx,
                "combo_name": row["combination_id"],
                "flow": flow,
                "power": power,
            })
    if not combos:
        raise ValueError(f"{tid} has no pump combinations inside the flow bounds")

    tariff_all = read_csv(data / "tariff.csv")
    if tariff_all and "task_id" in tariff_all[0]:
        tariff_rows = [r for r in tariff_all if r["task_id"] == tid]
    else:
        tariff_rows = tariff_all
    if not tariff_rows:
        raise FileNotFoundError(f"{tid} has no rows in data/tariff.csv")
    shift_rows = read_csv(data / "shifts.csv")

    hourly_prices = [None] * 24
    for hour in range(24):
        matches = [r for r in tariff_rows if int(float(r["start_hour"])) <= hour < int(float(r["end_hour"]))]
        if not matches:
            raise ValueError(f"tariff for {tid} does not cover hour {hour}")
        hourly_prices[hour] = float(matches[0]["price_yuan_per_kwh"])

    shift_of_hour = [None] * 24
    for sid, row in enumerate(shift_rows):
        for hour in range(int(float(row["start_hour"])), int(float(row["end_hour"]))):
            if 0 <= hour < 24:
                shift_of_hour[hour] = sid
    if any(x is None for x in shift_of_hour):
        raise ValueError("data/shifts.csv does not cover all 24 hours")

    return {
        "task_id": tid,
        "set": p.get("set", ""),
        "scale": p.get("scale", ""),
        "required_volume": float(p["required_volume_m3"]) * (1.0 - 9e-7),
        "reported_required_volume": float(p["required_volume_m3"]),
        "time_window_start": p["time_window_start"],
        "W": int(float(p["W"])),
        "parameters": p,
        "combos": combos,
        "tariff_rows": tariff_rows,
        "shift_rows": shift_rows,
        "hourly_prices": [float(x) for x in hourly_prices],
        "shift_of_hour": [int(x) for x in shift_of_hour],
    }


def covers_24_hours(rows: Iterable[Dict[str, Any]]) -> bool:
    ordered = sorted(rows, key=lambda r: float(r["start_hour"]))
    current = 0.0
    for row in ordered:
        start = float(row["start_hour"])
        end = float(row["end_hour"])
        if abs(start - current) > 1e-9 or end <= start:
            return False
        current = end
    return abs(current - 24.0) <= 1e-9


def create_atoms_from_tariff_and_shifts(hourly_prices: List[float], shift_of_hour: List[int]) -> List[Dict[str, Any]]:
    atoms = []
    hour = 0
    while hour < 24:
        start = hour
        price = float(hourly_prices[hour])
        shift = int(shift_of_hour[hour])
        hour += 1
        while hour < 24 and float(hourly_prices[hour]) == price and int(shift_of_hour[hour]) == shift:
            hour += 1
        atoms.append({"length": float(hour - start), "price": price, "shift": shift})
    return atoms


def start_offset_hours(time_window_start: str) -> float:
    stamp = dt.datetime.fromisoformat(time_window_start)
    return (stamp.hour + stamp.minute / 60.0 + stamp.second / 3600.0 + stamp.microsecond / 3_600_000_000.0) % 24.0


def _split_and_rotate(base_atoms: List[Dict[str, Any]], offset_h: float) -> List[Dict[str, Any]]:
    if offset_h <= 1e-12:
        return [dict(a) for a in base_atoms]
    cursor = 0.0
    idx = 0
    while idx < len(base_atoms) and cursor + float(base_atoms[idx]["length"]) <= offset_h + 1e-12:
        cursor += float(base_atoms[idx]["length"])
        idx += 1
    if idx == len(base_atoms):
        return [dict(a) for a in base_atoms]
    rotated = []
    first = base_atoms[idx]
    rem = float(first["length"]) - max(0.0, offset_h - cursor)
    if rem > 1e-12:
        rotated.append({"length": rem, "price": first["price"], "shift": first["shift"]})
    for j in range(idx + 1, len(base_atoms)):
        rotated.append(dict(base_atoms[j]))
    return rotated


def replicate_atoms_for_horizon(case: Dict[str, Any]) -> Tuple[List[Dict[str, Any]], List[int]]:
    base_atoms = create_atoms_from_tariff_and_shifts(case["hourly_prices"], case["shift_of_hour"])
    min_flow = min(c["flow"] for c in case["combos"])
    needed_hours = max(1, math.ceil(case["required_volume"] / max(min_flow, 1e-9)))
    first_day = _split_and_rotate(base_atoms, start_offset_hours(case["time_window_start"]))

    atoms = []
    total = 0.0
    for source in (first_day,):
        for atom in source:
            atoms.append(dict(atom))
            total += float(atom["length"])
            if total >= needed_hours:
                break
    while total < needed_hours:
        for atom in base_atoms:
            atoms.append(dict(atom))
            total += float(atom["length"])
            if total >= needed_hours:
                break

    periods = []
    current_period = 0
    previous_shift = None
    for atom in atoms:
        if previous_shift is not None and int(atom["shift"]) != previous_shift:
            current_period += 1
        periods.append(current_period)
        previous_shift = int(atom["shift"])
    return atoms, periods


def expand_switch_caps(W: int | List[int], P: int) -> List[int]:
    if isinstance(W, list):
        if not W:
            return [0] * P
        return [int(W[min(i, len(W) - 1)]) for i in range(P)]
    return [int(W)] * P


def gurobi_status_name(GRB: Any, status_code: int) -> str:
    mapping = {
        GRB.OPTIMAL: "OPTIMAL",
        GRB.INFEASIBLE: "INFEASIBLE",
        GRB.INF_OR_UNBD: "INF_OR_UNBD",
        GRB.UNBOUNDED: "UNBOUNDED",
        GRB.TIME_LIMIT: "TIME_LIMIT",
        GRB.INTERRUPTED: "INTERRUPTED",
        GRB.SUBOPTIMAL: "SUBOPTIMAL",
        GRB.NUMERIC: "NUMERIC",
    }
    return mapping.get(status_code, str(status_code))


def safe_attr(obj: Any, name: str, default: Any = None) -> Any:
    try:
        return getattr(obj, name)
    except Exception:
        return default


def safe_float_attr(obj: Any, name: str) -> float | None:
    value = safe_attr(obj, name, None)
    if value is None:
        return None
    try:
        value = float(value)
    except Exception:
        return None
    return value if math.isfinite(value) else None


def hour_of_day(start_offset_h: float, elapsed_h: float) -> float:
    return (start_offset_h + elapsed_h) % 24.0


def price_shift_at(hour: float, hourly_prices: List[float], shift_of_hour: List[int]) -> Tuple[float, int]:
    h = int(math.floor(hour + 1e-12)) % 24
    return float(hourly_prices[h]), int(shift_of_hour[h])


def is_shift_boundary(hour: float, shift_rows: List[Dict[str, Any]], tol: float = 1e-9) -> bool:
    h = hour % 24.0
    for row in shift_rows:
        start = float(row["start_hour"]) % 24.0
        if abs(h - start) <= tol or abs(abs(h - start) - 24.0) <= tol:
            return True
    return False


def common_result_fields(case: Dict[str, Any], method: str, status: str) -> Dict[str, Any]:
    return {
        "task_id": case["task_id"],
        "set": case.get("set", ""),
        "scale": case.get("scale", ""),
        "method": method,
        "status": status,
        "delta_minutes": "",
        "objective": "",
        "runtime_sec": "",
        "mip_gap": "",
        "best_bound": "",
        "node_count": "",
        "num_vars": "",
        "num_bin_vars": "",
        "num_constrs": "",
        "A": "",
        "P": "",
        "K": len(case["combos"]),
        "V_req": case["required_volume"],
        "delivered_volume": "",
        "actual_switches_total": "",
        "max_switches_in_any_period": "",
        "num_internal_split_atoms": "",
        "volume_ok": "",
        "switch_cap_ok": "",
    }


RESULT_COLUMNS = [
    "task_id", "set", "scale", "method", "delta_minutes", "status",
    "objective", "runtime_sec", "mip_gap", "best_bound",
    "num_vars", "num_bin_vars", "num_constrs",
    "A", "P", "K", "V_req", "delivered_volume",
    "actual_switches_total", "max_switches_in_any_period",
    "num_internal_split_atoms", "volume_ok", "switch_cap_ok",
]
