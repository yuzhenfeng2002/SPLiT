# SPLiT

This folder reproduces the numerical results reported for "**T**ime-of-Use **P**ump **S**cheduling with **S**witch **Li**mit and/or **P**enalty".

## Folder Layout

```text
SPLiT/
  data/
    parameters.csv       # case-level parameters
    shifts.csv           # three 8-hour shifts
    tariff.csv           # daily time-of-use tariff
    tasks/taskXXXX.csv   # pump-combination table for each case
  src/
    atom_milp.py         # exact atom-level MILP
    time_indexed_milp.py # time-indexed MILP baseline
    validator.py         # schedule-level validation routines
    utils.py             # CSV loader, atom builder, shared utilities
  results/
    case_results.csv     # one large CSV containing paper result rows
```

The instances are synthetic.

## Requirements

Use a Python environment with Gurobi installed and licensed. The experiments were run with `gurobipy`.

Example:

```bash
conda activate gurobi
cd SPLiT
```

If using another environment, make sure `python -c "import gurobipy"` succeeds.

## Input Data

Each case is identified by `taskXXXX`.

- `data/parameters.csv` gives `task_id`, scale, pump count, `K`, required volume, switch cap `W`, and horizon estimates.
- `data/tariff.csv` gives the common daily ToU tariff.
- `data/shifts.csv` gives the common shift partition.
- `data/tasks/taskXXXX.csv` gives the pump-combination table for that case.

The solver uses

```text
V_req = required_volume_m3 * (1 - 9e-7)
```

to match the numerical rows in `results/case_results.csv`.

## Reproduce The Paper Rows

The current paper rows are in:

```text
results/case_results.csv
```

To regenerate them from scratch, first preserve the existing file if desired:

```bash
cp results/case_results.csv /tmp/case_results_reference.csv
```

Then remove or overwrite `results/case_results.csv` and run the following commands. Every command appends one row to the same CSV.

```bash
rm results/case_results.csv

python src/atom_milp.py task2000 --time-limit 600
python src/time_indexed_milp.py task2000 --delta 60 --time-limit 600
python src/time_indexed_milp.py task2000 --delta 30 --time-limit 600
python src/time_indexed_milp.py task2000 --delta 15 --time-limit 600
python src/time_indexed_milp.py task2000 --delta 5  --time-limit 600

python src/atom_milp.py task3000 --time-limit 600
python src/time_indexed_milp.py task3000 --delta 60 --time-limit 600
python src/time_indexed_milp.py task3000 --delta 30 --time-limit 600
python src/time_indexed_milp.py task3000 --delta 15 --time-limit 600
python src/time_indexed_milp.py task3000 --delta 5  --time-limit 600

python src/atom_milp.py task4000 --time-limit 600
python src/time_indexed_milp.py task4000 --delta 60 --time-limit 900
python src/time_indexed_milp.py task4000 --delta 15 --time-limit 900

python src/atom_milp.py task5000 --time-limit 600
python src/time_indexed_milp.py task5000 --delta 60 --time-limit 900
python src/time_indexed_milp.py task5000 --delta 15 --time-limit 900
```

The regenerated file has the same schema as the distributed `case_results.csv`.

## Smoke Test

Run one exact atom MILP and one time-indexed MILP on a small validation instance:

```bash
python src/atom_milp.py task1000 --out /tmp/smoke_case_results.csv --time-limit 60
python src/time_indexed_milp.py task1000 --delta 60 --out /tmp/smoke_case_results.csv --time-limit 60
```

Both rows should have `status=OPTIMAL`, `volume_ok=True`, and `switch_cap_ok=True`. This keeps `results/` unchanged.

## Result Columns

`results/case_results.csv` contains:

- `task_id`, `set`, `scale`: case identifiers.
- `method`: `atom_milp` or `time_indexed_milp`.
- `delta_minutes`: slot length for the time-indexed MILP; blank for atom MILP.
- `status`: Gurobi solve status.
- `objective`: energy-cost objective.
- `runtime_sec`, `mip_gap`, `best_bound`: solver performance metrics.
- `num_vars`, `num_bin_vars`, `num_constrs`: model size.
- `A`, `P`, `K`: atoms or slots, periods, pump combinations.
- `V_req`, `delivered_volume`: target and delivered volume.
- `actual_switches_total`, `max_switches_in_any_period`: validated switch metrics.
- `num_internal_split_atoms`: number of atoms with a positive-duration internal split.
- `volume_ok`, `switch_cap_ok`: validation flags for newly generated rows.

Small runtime differences across machines are expected. Objective values and validation flags should match to numerical tolerance.
