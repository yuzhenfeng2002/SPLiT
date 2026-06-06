"""Exact atom-level Gurobi MILP."""

from __future__ import annotations

import datetime as dt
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
    load_case,
    project_result_row,
    replicate_atoms_for_horizon,
    safe_attr,
    safe_float_attr,
)
from validator import validate_schedule


def solve_atom_milp(
    task_id: str | Path,
    data_dir: str | Path | None = None,
    verbose: bool = False,
    time_limit: float | None = None,
    mip_gap: float | None = None,
    threads: int | None = None,
    seed: int = 1,
) -> Dict[str, Any]:
    """Solve one case with the continuous-time atom MILP."""
    if gp is None:
        raise RuntimeError("gurobipy is not available")

    case = load_case(task_id, data_dir)
    atoms, period_of_atom = replicate_atoms_for_horizon(case)
    combos = case["combos"]
    A, K = len(atoms), len(combos)
    P = max(period_of_atom) + 1 if period_of_atom else 0
    caps = expand_switch_caps(case["W"], P)

    lengths = [float(a["length"]) for a in atoms]
    prices = [float(a["price"]) for a in atoms]
    flows = [float(c["flow"]) for c in combos]
    powers = [float(c["power"]) for c in combos]

    atoms_in_period: List[List[int]] = [[] for _ in range(P)]
    for a, p in enumerate(period_of_atom):
        atoms_in_period[p].append(a)
    first_atom = [min(xs) for xs in atoms_in_period]
    interior_bdry = [xs[1:] for xs in atoms_in_period]

    model = gp.Model(f"atom_{case['task_id']}")
    model.Params.OutputFlag = 1 if verbose else 0
    if time_limit is not None:
        model.Params.TimeLimit = float(time_limit)
    if mip_gap is not None:
        model.Params.MIPGap = float(mip_gap)
    if threads is not None:
        model.Params.Threads = int(threads)
    model.Params.Seed = int(seed)

    y1 = model.addVars(A, vtype=GRB.BINARY, name="y1")
    y0 = model.addVars(A, vtype=GRB.BINARY, name="y0")
    rho = model.addVars(A, lb=0.0, ub=1.0, vtype=GRB.CONTINUOUS, name="rho")
    z = model.addVars(A, vtype=GRB.BINARY, name="z")
    xL = model.addVars(A, K, vtype=GRB.BINARY, name="xL")
    xR = model.addVars(A, K, vtype=GRB.BINARY, name="xR")
    tL = model.addVars(A, K, lb=0.0, vtype=GRB.CONTINUOUS, name="tL")
    tR = model.addVars(A, K, lb=0.0, vtype=GRB.CONTINUOUS, name="tR")
    sigma = model.addVars(A, vtype=GRB.BINARY, name="sigma")
    eta = model.addVars(P, vtype=GRB.BINARY, name="eta")
    alpha = model.addVars(P, lb=0.0, ub=1.0, vtype=GRB.CONTINUOUS, name="alpha")

    energy_expr = gp.quicksum(prices[a] * powers[k] * (tL[a, k] + tR[a, k]) for a in range(A) for k in range(K))
    model.setObjective(energy_expr, GRB.MINIMIZE)

    model.addConstr(y1[0] == 1, name="start_atom_reached")
    for a in range(1, A):
        model.addConstr(y1[a] <= y1[a - 1], name=f"reached_prefix_{a}")
        model.addConstr(y1[a] + y0[a - 1] <= 1, name=f"no_reach_after_terminal_{a}")
    model.addConstr(gp.quicksum(y0[a] for a in range(A)) == 1, name="unique_terminal")
    for a in range(A):
        model.addConstr(y0[a] <= y1[a], name=f"terminal_implies_reached_{a}")
        model.addConstr(rho[a] <= y0[a], name=f"rho_only_terminal_{a}")
        model.addConstr(z[a] <= y1[a], name=f"split_implies_reached_{a}")
    model.addConstr(gp.quicksum(z[a] for a in range(A)) <= 1, name="at_most_one_split")

    for a in range(A):
        model.addConstr(gp.quicksum(xL[a, k] for k in range(K)) == y1[a], name=f"choose_left_{a}")
        model.addConstr(gp.quicksum(xR[a, k] for k in range(K)) == y1[a], name=f"choose_right_{a}")
        for k in range(K):
            model.addConstr(xR[a, k] - xL[a, k] <= z[a], name=f"right_equals_left_unless_split_{a}_{k}")
            model.addConstr(tL[a, k] <= lengths[a] * xL[a, k], name=f"left_runtime_select_{a}_{k}")
            model.addConstr(tR[a, k] <= lengths[a] * xR[a, k], name=f"right_runtime_select_{a}_{k}")
        model.addConstr(
            gp.quicksum(tL[a, k] + tR[a, k] for k in range(K))
            == lengths[a] * (y1[a] - y0[a]) + lengths[a] * rho[a],
            name=f"atom_used_time_{a}",
        )
        model.addConstr(gp.quicksum(tR[a, k] for k in range(K)) <= lengths[a] * z[a], name=f"right_runtime_only_if_split_{a}")

    model.addConstr(
        gp.quicksum(flows[k] * (tL[a, k] + tR[a, k]) for a in range(A) for k in range(K)) == case["required_volume"],
        name="exact_volume",
    )

    model.addConstr(sigma[0] == 0, name="sigma0_zero")
    for a in range(1, A):
        for k in range(K):
            model.addConstr(sigma[a] >= xL[a, k] - xR[a - 1, k], name=f"detect_boundary_switch_{a}_{k}")
        model.addConstr(sigma[a] <= y1[a], name=f"boundary_switch_only_if_reached_{a}")

    if P > 0:
        model.addConstr(eta[0] == 0, name="eta0_zero")
        model.addConstr(alpha[0] == 0, name="alpha0_zero")
    for p in range(1, P):
        af = first_atom[p]
        model.addConstr(alpha[p] <= eta[p], name=f"alpha_le_eta_{p}")
        model.addConstr(alpha[p] <= sigma[af], name=f"alpha_le_sigma_{p}")
        model.addConstr(alpha[p] >= eta[p] + sigma[af] - 1, name=f"alpha_ge_eta_plus_sigma_minus_1_{p}")

    for p in range(P):
        expr = gp.quicksum(z[a] for a in atoms_in_period[p])
        expr += gp.quicksum(sigma[a] for a in interior_bdry[p])
        if p == 0:
            if P >= 2:
                expr += alpha[1]
        elif p == P - 1:
            expr += sigma[first_atom[p]] - alpha[p]
        else:
            expr += sigma[first_atom[p]] - alpha[p] + alpha[p + 1]
        model.addConstr(expr <= caps[p], name=f"switch_cap_period_{p}")

    model.optimize()
    status = gurobi_status_name(GRB, model.Status)
    result = common_result_fields(case, "atom_milp", status)
    result.update({
        "runtime_sec": float(safe_attr(model, "Runtime", 0.0) or 0.0),
        "best_bound": safe_float_attr(model, "ObjBound"),
        "node_count": int(round(float(safe_attr(model, "NodeCount", 0) or 0))),
        "num_vars": int(safe_attr(model, "NumVars", 0) or 0),
        "num_bin_vars": int(safe_attr(model, "NumBinVars", 0) or 0),
        "num_constrs": int(safe_attr(model, "NumConstrs", 0) or 0),
        "A": A, "P": P, "K": K,
    })
    if model.SolCount == 0:
        return {"row": project_result_row(result), "blocks": []}

    terminal_a = max(range(A), key=lambda a: y0[a].X)
    atom_starts = [0.0]
    for length in lengths:
        atom_starts.append(atom_starts[-1] + length)

    blocks = []
    base_time = dt.datetime.fromisoformat(case["time_window_start"])
    for a in range(terminal_a + 1):
        if y1[a].X < 0.5:
            continue
        used = lengths[a] * (1.0 - y0[a].X) + lengths[a] * rho[a].X
        if used <= 1e-9:
            continue
        cursor = 0.0
        for side, var in (("L", tL), ("R", tR)):
            for k in range(K):
                duration = float(var[a, k].X)
                if duration <= 1e-9:
                    continue
                start_h = atom_starts[a] + cursor
                cursor += duration
                end_h = atom_starts[a] + cursor
                combo = combos[k]
                blocks.append({
                    "atom": a,
                    "period": period_of_atom[a],
                    "start_hour": start_h,
                    "end_hour": end_h,
                    "duration_hours": duration,
                    "combo_index": k,
                    "combo_name": combo["combo_name"],
                    "flow": combo["flow"],
                    "power": combo["power"],
                    "price": prices[a],
                    "start_time": (base_time + dt.timedelta(hours=start_h)).isoformat(),
                    "end_time": (base_time + dt.timedelta(hours=end_h)).isoformat(),
                    "is_right_block": side == "R",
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
        "overdelivery": "",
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
    parser.add_argument("--out", default=str(Path(__file__).resolve().parents[1] / "results" / "case_results.csv"))
    parser.add_argument("--time-limit", type=float, default=60.0)
    args = parser.parse_args()
    solved = solve_atom_milp(args.task_id, time_limit=args.time_limit)
    append_csv(args.out, [solved["row"]], RESULT_COLUMNS)
