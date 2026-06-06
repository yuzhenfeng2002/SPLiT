"""Time-indexed Gurobi MILP baseline."""

from __future__ import annotations

import datetime as dt
import math
from pathlib import Path
from typing import Any, Dict, List

try:
    import gurobipy as gp
    from gurobipy import GRB
except Exception:  # pragma: no cover
    gp = None
    GRB = None

from utils import (
    common_result_fields,
    expand_switch_caps,
    gurobi_status_name,
    hour_of_day,
    is_shift_boundary,
    load_case,
    price_shift_at,
    project_result_row,
    safe_attr,
    safe_float_attr,
    start_offset_hours,
)
from validator import validate_schedule


def solve_time_indexed_milp(
    task_id: str | Path,
    delta_minutes: float = 60.0,
    data_dir: str | Path | None = None,
    verbose: bool = False,
    time_limit: float | None = None,
    mip_gap: float | None = None,
    threads: int | None = None,
    seed: int = 1,
) -> Dict[str, Any]:
    """Solve one case with an exact-terminal-fraction time-indexed MILP."""
    if gp is None:
        raise RuntimeError("gurobipy is not available")

    case = load_case(task_id, data_dir)
    delta_minutes = float(delta_minutes)
    delta = delta_minutes / 60.0
    combos = case["combos"]
    K = len(combos)
    flows = [float(c["flow"]) for c in combos]
    powers = [float(c["power"]) for c in combos]
    min_flow = min(f for f in flows if f > 0)
    T = max(1, int(math.ceil((case["required_volume"] / min_flow) / delta - 1e-12)))

    start_offset = start_offset_hours(case["time_window_start"])
    slot_start = [t * delta for t in range(T)]
    slot_price = []
    slot_shift = []
    for h in slot_start:
        price, shift = price_shift_at(hour_of_day(start_offset, h), case["hourly_prices"], case["shift_of_hour"])
        slot_price.append(price)
        slot_shift.append(shift)

    period_of_slot = []
    current_p = 0
    prev_shift = None
    for shift in slot_shift:
        if prev_shift is not None and shift != prev_shift:
            current_p += 1
        period_of_slot.append(current_p)
        prev_shift = shift
    P = max(period_of_slot) + 1 if period_of_slot else 0
    caps = expand_switch_caps(case["W"], P)
    slots_in_period: List[List[int]] = [[] for _ in range(P)]
    for t, p in enumerate(period_of_slot):
        slots_in_period[p].append(t)
    first_slot = [min(xs) for xs in slots_in_period]
    interior_bdry = [xs[1:] for xs in slots_in_period]

    boundary_is_shift_boundary = [False] * P
    for p in range(1, P):
        t = first_slot[p]
        boundary_is_shift_boundary[p] = is_shift_boundary(hour_of_day(start_offset, slot_start[t]), case["shift_rows"])

    model = gp.Model(f"time_indexed_{case['task_id']}_{delta_minutes:g}min")
    model.Params.OutputFlag = 1 if verbose else 0
    if time_limit is not None:
        model.Params.TimeLimit = float(time_limit)
    if mip_gap is not None:
        model.Params.MIPGap = float(mip_gap)
    if threads is not None:
        model.Params.Threads = int(threads)
    model.Params.Seed = int(seed)

    x = model.addVars(T, K, vtype=GRB.BINARY, name="x")
    y = model.addVars(T, vtype=GRB.BINARY, name="y")
    y0 = model.addVars(T, vtype=GRB.BINARY, name="y0")
    rho = model.addVars(T, lb=0.0, ub=1.0, vtype=GRB.CONTINUOUS, name="rho")
    tau = model.addVars(T, K, lb=0.0, vtype=GRB.CONTINUOUS, name="tau")
    sigma = model.addVars(T, vtype=GRB.BINARY, name="sigma")
    eta = model.addVars(P, vtype=GRB.BINARY, name="eta")
    alpha = model.addVars(P, lb=0.0, ub=1.0, vtype=GRB.CONTINUOUS, name="alpha")

    model.setObjective(gp.quicksum(slot_price[t] * powers[k] * tau[t, k] for t in range(T) for k in range(K)), GRB.MINIMIZE)

    model.addConstr(y[0] == 1, name="first_slot_used")
    for t in range(1, T):
        model.addConstr(y[t] <= y[t - 1], name=f"used_prefix_{t}")
        model.addConstr(y[t] + y0[t - 1] <= 1, name=f"no_use_after_terminal_{t}")
    model.addConstr(gp.quicksum(y0[t] for t in range(T)) == 1, name="unique_terminal_slot")
    for t in range(T):
        model.addConstr(y0[t] <= y[t], name=f"terminal_implies_used_{t}")
        model.addConstr(rho[t] <= y0[t], name=f"rho_only_terminal_{t}")
        model.addConstr(gp.quicksum(x[t, k] for k in range(K)) == y[t], name=f"one_combo_if_used_{t}")
        model.addConstr(gp.quicksum(tau[t, k] for k in range(K)) == delta * (y[t] - y0[t]) + delta * rho[t], name=f"slot_runtime_{t}")
        for k in range(K):
            model.addConstr(tau[t, k] <= delta * x[t, k], name=f"runtime_selected_combo_{t}_{k}")

    model.addConstr(gp.quicksum(flows[k] * tau[t, k] for t in range(T) for k in range(K)) == case["required_volume"], name="exact_volume")

    model.addConstr(sigma[0] == 0, name="sigma0_zero")
    for t in range(1, T):
        for k in range(K):
            model.addConstr(sigma[t] >= x[t, k] - x[t - 1, k], name=f"detect_switch_{t}_{k}")
        model.addConstr(sigma[t] <= y[t], name=f"switch_only_if_used_{t}")

    if P > 0:
        model.addConstr(eta[0] == 0, name="eta0_zero")
        model.addConstr(alpha[0] == 0, name="alpha0_zero")
    for p in range(1, P):
        if boundary_is_shift_boundary[p]:
            bt = first_slot[p]
            model.addConstr(alpha[p] <= eta[p], name=f"alpha_le_eta_{p}")
            model.addConstr(alpha[p] <= sigma[bt], name=f"alpha_le_sigma_{p}")
            model.addConstr(alpha[p] >= eta[p] + sigma[bt] - 1, name=f"alpha_ge_eta_plus_sigma_minus_1_{p}")
        else:
            model.addConstr(alpha[p] == 0, name=f"alpha_zero_non_shift_boundary_{p}")
            model.addConstr(eta[p] == 0, name=f"eta_zero_non_shift_boundary_{p}")

    for p in range(P):
        expr = gp.quicksum(sigma[t] for t in interior_bdry[p])
        if p == 0:
            if P >= 2 and boundary_is_shift_boundary[1]:
                expr += alpha[1]
        elif p == P - 1:
            bt = first_slot[p]
            expr += sigma[bt] - alpha[p] if boundary_is_shift_boundary[p] else sigma[bt]
        else:
            bt = first_slot[p]
            expr += sigma[bt] - alpha[p] if boundary_is_shift_boundary[p] else sigma[bt]
            if boundary_is_shift_boundary[p + 1]:
                expr += alpha[p + 1]
        model.addConstr(expr <= caps[p], name=f"switch_cap_period_{p}")

    model.optimize()
    status = gurobi_status_name(GRB, model.Status)
    result = common_result_fields(case, "time_indexed_milp", status)
    result.update({
        "delta_minutes": delta_minutes,
        "runtime_sec": float(safe_attr(model, "Runtime", 0.0) or 0.0),
        "best_bound": safe_float_attr(model, "ObjBound"),
        "node_count": int(round(float(safe_attr(model, "NodeCount", 0) or 0))),
        "num_vars": int(safe_attr(model, "NumVars", 0) or 0),
        "num_bin_vars": int(safe_attr(model, "NumBinVars", 0) or 0),
        "num_constrs": int(safe_attr(model, "NumConstrs", 0) or 0),
        "A": T, "P": P, "K": K,
    })
    if model.SolCount == 0:
        return {"row": project_result_row(result), "blocks": []}

    base_time = dt.datetime.fromisoformat(case["time_window_start"])
    blocks = []
    for t in range(T):
        if y[t].X < 0.5:
            continue
        cursor = slot_start[t]
        for k in range(K):
            duration = float(tau[t, k].X)
            if duration <= 1e-9:
                continue
            start_h = cursor
            end_h = cursor + duration
            cursor = end_h
            combo = combos[k]
            blocks.append({
                "slot": t,
                "atom": t,
                "period": period_of_slot[t],
                "start_hour": start_h,
                "end_hour": end_h,
                "duration_hours": duration,
                "combo_index": k,
                "combo_name": combo["combo_name"],
                "flow": combo["flow"],
                "power": combo["power"],
                "price": slot_price[t],
                "start_time": (base_time + dt.timedelta(hours=start_h)).isoformat(),
                "end_time": (base_time + dt.timedelta(hours=end_h)).isoformat(),
            })

    objective = float(model.ObjVal)
    gap = None
    if model.IsMIP:
        try:
            gap = float(model.MIPGap)
        except Exception:
            gap = None
    diag = validate_schedule(blocks, case["required_volume"], objective, caps)
    result.update({
        "objective": objective,
        "energy_cost": diag["energy_cost"],
        "mip_gap": gap,
        "delivered_volume": diag["delivered_volume"],
        "overdelivery": diag["delivered_volume"] - case["required_volume"],
        "actual_switches_total": diag["actual_switches_total"],
        "max_switches_in_any_period": diag["max_switches_in_any_period"],
        "num_internal_split_atoms": diag["num_internal_split_atoms"],
        "theorem_ok": diag["theorem_ok"],
        "volume_ok": diag["volume_ok"],
        "cost_ok": diag["cost_ok"],
        "switch_cap_ok": diag["switch_cap_ok"],
    })
    return {"row": project_result_row(result), "blocks": blocks}


if __name__ == "__main__":
    import argparse
    from utils import RESULT_COLUMNS, append_csv

    parser = argparse.ArgumentParser()
    parser.add_argument("task_id")
    parser.add_argument("--delta", type=float, default=60.0)
    parser.add_argument("--out", default=str(Path(__file__).resolve().parents[1] / "results" / "case_results.csv"))
    parser.add_argument("--time-limit", type=float, default=60.0)
    args = parser.parse_args()
    solved = solve_time_indexed_milp(args.task_id, delta_minutes=args.delta, time_limit=args.time_limit)
    append_csv(args.out, [solved["row"]], RESULT_COLUMNS)
