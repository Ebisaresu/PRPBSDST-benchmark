# PRPBSDST Benchmark Instances

Benchmark instances, their generator, and reference results for the production-routing problem with backorders and sequence-dependent setup times (PRPBSDST) used in the computational experiments of:

> **TODO:** full problem name, paper citation (authors, title, journal, year, DOI), and the DOI of this dataset.

[日本語版 README](README.ja.md)

## Contents

| Path | Description |
|---|---|
| `instances/*.json` | 625 instances, one JSON file each |
| `instances/index.csv` | List of instances (name, seed, size, number of vehicles) |
| `results/results.csv` | Results of the three-phase method (3 settings) and the MIP formulation for every instance |
| `results/best_known.csv` | Best known upper bound, best lower bound, and relative gap for every instance |
| `generate_instances.py` | Instance generator (requires NumPy and HiGHS only) |

## Instance set

All combinations of 5 random seeds × number of items μ × number of periods t × number of customers n (625 instances).

| Parameter | Values |
|---|---|
| Random seed | 1, 2, 3, 4, 5 |
| Items μ | 5, 10, 15, 20, 25 |
| Periods t | 5, 10, 15, 20, 25 |
| Customers n | 10, 20, 30, 40, 50 |

File names follow `PRPBSDST_s{seed}_m{μ}_t{t}_n{n}.json` (e.g. `PRPBSDST_s1_m5_t5_n10.json`).

## File format

Each file is a single JSON object. Arrays are 0-indexed and map to the model indices as follows.

- Item i = 1..μ → index i−1 (except `setup_cost` and `setup_time`, where index 0 is the dummy item and index i is item i)
- Period j = 1..t → index j−1
- Site l = 0..n → index l (0 is the plant/depot, 1..n are customers), except in `demand`, where customer l is at index l−1

| Key | Shape | Symbol | Description |
|---|---|---|---|
| `name` | string | | Instance name |
| `generator_version` | string | | Generator version |
| `seed`, `num_items`, `num_periods`, `num_customers` | int | | Seed, μ, t, n |
| `num_vehicles` | int | \|K\| | Number of vehicles |
| `vehicle_capacity` | int | Q | Capacity of each vehicle (identical vehicles) |
| `production_capacity` | [t] | R_j | Production capacity (time) in period j |
| `production_cost` | [μ] | e_i | Unit production cost of item i |
| `unit_production_time` | [μ] | a_i | Unit production time of item i |
| `unit_volume` | [μ] | r_i | Unit volume of item i (storage capacity constraint) |
| `unit_weight` | [μ] | w_i | Unit weight of item i (vehicle capacity constraint) |
| `holding_cost` | [μ][n+1] | h_il | Unit inventory holding cost of item i at site l (0 = plant) |
| `backorder_cost` | [μ][n+1] | b_il | Unit backorder cost of item i at customer l (index 0 is unused) |
| `setup_cost` | [μ+1][μ+1] | c_ii' | Setup cost from item i to item i' (0 = dummy item) |
| `setup_time` | [μ+1][μ+1] | s_ii' | Setup time from item i to item i' (0 = dummy item) |
| `demand` | [μ][t][n] | d_ijl | Demand of item i at customer l in period j |
| `storage_capacity` | [n+1] | U_l | Storage capacity at customer l (index 0 is unused) |
| `coordinates` | [n+1][2] | | Site coordinates (0 = plant, at the center of a 100 × 100 square) |
| `travel_cost` | [n+1][n+1] | C_lm | Travel cost from site l to m (Euclidean distance rounded to an integer; symmetric, zero diagonal) |
| `ap_optimal_value` | number | z_AP | Optimal value of the assignment problem used to set R (for reference) |

### Reading an instance (Python)

```python
import json

inst = json.load(open("instances/PRPBSDST_s1_m5_t5_n10.json"))
d = inst["demand"]                       # d[i-1][j-1][l-1]
C = inst["travel_cost"]                  # C[l][m], 0 = plant
print(inst["num_vehicles"], inst["production_capacity"][0], d[0][0][0], C[0][1])
```

## Generation rules

Random numbers come from Python's standard `random` module (Mersenne Twister) seeded with the instance seed, drawn in the order below. Drawing them in a different order produces different instances, so a re-implementation must follow the order in `generate_instances.py`.

1. Coordinates (x, y) of sites 0..n, uniform on [0, 100]; afterwards the plant (site 0) is moved to the center (50, 50)
2. `C_lm` = Euclidean distance rounded with Python's `round` (round half to even)
3. `e_i` = randint(1, 10) × 0.01, for each item
4. `h_il` = randint(1, 10) × 0.01, for each item i and site l = 0..n
5. `b_il` = randint(1, 10) × 0.05, same order
6. `c_ii'` = randint(1, 50) × 0.1 for i, i' = 0..μ; 0 without drawing when i = i'
7. `s_ii'` = randint(1, 50), same order
8. `d_ijl` = randint(0, ⌊300 / n⌋), in the order item i → period j → customer l
9. `a_i = r_i = w_i = 1`, `Q = 1000`

Deterministic quantities (φ = 0.8, θ = 0.8, ρ = 0.8):

- Production capacity: `R_j = ⌈(Σ_ijl a_i·d_ijl + z_AP) / (t·φ)⌉`, identical in all periods.
  z_AP is the optimal value of an assignment problem over the nodes (i, j) (i = 0..μ, j = 0..t) that **maximizes** the total setup time s_ii' (each node has exactly one outgoing and one incoming arc). It is a worst-case allowance for setup time.
- Storage capacity: `U_l = Σ_ijl d_ijl / (t·n·θ)` for customers l = 1..n (average demand per customer per period divided by θ)
- Number of vehicles: `|K| = ⌈Σ_ijl d_ijl / (t·Q·ρ)⌉`

Decimal parameters are stored as their intended values (e.g. `3 × 0.1` is stored as `0.3`, not `0.30000000000000004`).

### Regenerating the instances

```bash
pip install -r requirements.txt
python generate_instances.py --jobs 20     # writes the 625 instances to instances/
python generate_instances.py --seeds 7 --items 30 --periods 10 --customers 60 --out my_instances   # other sizes
```

The assignment problem for z_AP is solved with the open-source solver [HiGHS](https://highs.dev/) as a 0-1 model with assignment constraints. In the experiments the same model was solved with Gurobi; since only the optimal value is used, both solvers give the same instances. For the largest size (μ = t = 25) the model has about 460,000 variables and takes about 25 seconds per instance. The output of `generate_instances.py` was checked to be identical, parameter by parameter, to the instances used in the experiments for all 625 instances.

## Reference results

`results/results.csv` has one row per instance and method.

| Column | Description |
|---|---|
| `instance`, `seed`, `num_items`, `num_periods`, `num_customers` | Instance |
| `method` | `TP-C1`, `TP-C2`, `TP-C3`: three-phase method with stopping rules 1–3 for phase 1; `MIP`: monolithic MIP formulation solved by Gurobi |
| `upper_bound` | Objective value of the best feasible solution found |
| `lower_bound`, `mip_gap` | Best lower bound and relative gap (MIP only) |
| `status` | `feasible` (three-phase method), `optimal` or `time_limit` (MIP) |
| `time_total` | Computation time in seconds. Three-phase method: `time_hcp` + `time_stage1` + `time_stage2` + `time_stage3` |
| `time_hcp`, `time_stage1`–`time_stage3` | Time of the clustering preprocessing (HCP) and of each phase (three-phase method only) |
| `production`, `inventory`, `backorder`, `setup`, `travel` | Breakdown of `upper_bound` by cost type |

Settings:

| Method | Stopping rule |
|---|---|
| TP-C1 | Phase 1: relative gap < 0.05 or 300 s |
| TP-C2 | Phase 1: relative gap < 0.03 or 600 s |
| TP-C3 | Phase 1: relative gap < 0.01 or 1200 s |
| (all TP) | Phase 2: relative gap < 0.03 or 600 s; phase 3: solved to optimality |
| MIP | Optimality or 3600 s |

Each time is the wall-clock time from building the model (including creating the solver environment) to the end of the solve.

`results/best_known.csv` gives, for every instance, the best upper bound over all methods (`best_upper_bound`, `best_upper_bound_method`), the MIP lower bound (`best_lower_bound`), `relative_gap = (best_upper_bound − best_lower_bound) / best_upper_bound`, and `proven_optimal` (the MIP proved optimality).

Environment: Intel Core Ultra 9 285K (24 cores), 60 GB RAM, Gurobi 13.0.3. Each run used 4 threads, with 6 runs in parallel.

## Not included

- The approximate delivery costs Δ computed by the three-phase method in its preprocessing (solution of the homogeneous clustering problem). They belong to the solution method, not to the problem data.
- Sets built inside the formulations (e.g. the arcs of the production sequencing network), which follow from μ and t.

## License

**TODO:** confirm. Proposed: data (`instances/`, `results/`) under CC BY 4.0, code (`generate_instances.py`) under the MIT License (see `LICENSE`).
