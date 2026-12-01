# Charging Smarter, Serving More

**Optimizing charging and dispatch for an electric robotaxi fleet in Manhattan.**
Term project for MIT 15.C57 *Optimization Methods* (Fall 2026).

[![Julia](https://img.shields.io/badge/Julia-1.10%2B-9558B2?logo=julia&logoColor=white)](https://julialang.org)
[![JuMP](https://img.shields.io/badge/modeling-JuMP-4063D8)](https://jump.dev)
[![Solver](https://img.shields.io/badge/solver-Gurobi%20%7C%20HiGHS-2a78d6)](#setup)
[![License: MIT](https://img.shields.io/badge/license-MIT-green)](LICENSE)

![Daily margin: today's rule vs rolling-horizon LP vs upper bound](docs/figures/headline.png)

An operator runs 150 electric robotaxis in Manhattan, with four charging depots. Every 10 minutes it decides which idle cars **serve** riders, **reposition** empty, **charge**, or **wait**. Charging takes cars off the road exactly when demand peaks, electricity prices move through the day, and each depot has a limited number of plugs and a capped grid connection.

We model this as a **linear program on a time-expanded network** built from 3.4 M real Uber/Lyft trips and NYISO electricity prices, then turn it into an executable **rolling-horizon policy** and test it in a minute-by-minute simulator against the rule operators use today.

**Interactive pages:** [replay one simulated day](https://aaronatlan.github.io/robotaxi-fleet-optimization/results/rolling_viz.html) · [the 29 demand zones](https://aaronatlan.github.io/robotaxi-fleet-optimization/results/zones_map.html) · [the model, step by step](https://aaronatlan.github.io/robotaxi-fleet-optimization/docs/model.html)

## Key results

| Policy (N = 150, mean of 5 simulated weekdays) | Margin / day | Riders served | Empty km |
|---|---:|---:|---:|
| Today's rule: nearest car, charge below 20%, never reposition | \$127,441 (± 977) | 66.9% | 3,035 |
| **Rolling-horizon LP** (replan every 10 min over 3 h) | **\$150,821** (± 591) | **79.1%** | 6,234 |
| Full-day LP, upper bound (fractional cars, demand known) | \$170,842 | 84.6% | 1,260 |

- **+18.3% daily margin (+\$23,380/day)**, positive on all 5 simulated days (+17.4% to +19.2%). The gap is about 25× the day-to-day standard deviation.
- **The value comes from serving riders, not from cheaper electricity.** Revenue +\$24,272, wear −\$704 (twice the empty km), electricity −\$188.
- **Charging moves to the night.** The rolling horizon charges 86% of its energy between midnight and 7 am, and only 3% during the peaks, against 43% for the rule.
- **About 54% of the gain promised by the LP survives** with whole cars, random riders and no foresight. The rest is the price of the fluid approximation.

![One simulated weekday: riders lost, energy charged and electricity price by hour](docs/figures/day_profile.png)

Full results, model versions and what changed between them: [`results/RESULTS.md`](results/RESULTS.md).

## How it works

```mermaid
flowchart LR
    A[TLC trip records<br/>3.4 M trips, Sep 2025] --> B[build_zones.jl<br/>29 demand-sized zones<br/>chosen by cross-validation]
    A --> C[build_tables.jl<br/>demand, fares, travel times,<br/>distances per 10-min slot]
    P[NYISO day-ahead prices] --> C
    B --> C
    C --> D[model_base.jl<br/>full-day LP<br/>~1 M variables]
    D -- duals = value of a car<br/>at each zone, time, battery --> E[rolling.jl<br/>3-hour LP, re-solved<br/>every 10 min]
    E --> F[simulator<br/>whole cars, Poisson riders,<br/>pickup times, plug queues]
    G[benchmarks.jl<br/>today's rule] --> F
    F --> H[margin, riders served,<br/>charging schedule]
```

**1. Zones.** Manhattan's 65 TLC zones (about 162,000 trips per weekday) are merged greedily into demand-sized zones (small in Midtown, large uptown), with adjacency, diameter and Central Park rules. The number of zones is picked by cross-validating demand on held-out days: **29 zones**.

<img src="docs/figures/zones_map.png" alt="Map of the 29 model zones and the 4 depots" width="360" align="right">

**2. Full-day LP.** A fluid model on a time-expanded network (zone × 10-min slot × 5 battery levels), over a cyclic day so that all energy used is recharged. Cars are counted as flows:

| Variable | Meaning |
|---|---|
| $s_{odtb}$ | cars at battery level $b$ serving a trip $o \to d$ in slot $t$ |
| $r_{odtb}$ | cars repositioning empty $o \to d$ |
| $c_{ktb}$ | cars charging at depot $k$ (one slot = one battery level) |
| $w_{otb}$ | cars waiting in zone $o$ |

$$\max \sum (f_{odt} - c_{\text{km}}\,\ell_{od})\,s_{odtb} \;-\; \sum c_{\text{km}}\,\ell_{od}\,r_{odtb} \;-\; \sum_t p_t\,E_t$$

subject to flow conservation with a fractional battery drop $\pi_{odb} = e\,\ell_{od}/\Delta E$, demand, plugs and power per depot, battery reserve, fleet size and a cyclic day. About 1 M variables, solved in ~15 s with Gurobi barrier. Full formulation and proofs: [`docs/model.html`](docs/model.html).

**3. From plan to policy.** The LP moves fractions of cars and knows the average demand. The **rolling horizon** re-solves a 3-hour LP every 10 minutes from the simulator's real state, applies only the first slot (rounded to whole cars by largest remainders), and values cars left at the end of the horizon with the **duals of the full-day LP**, so it does not drain batteries just before its horizon ends.

**4. Fair comparison.** Both policies run in the same simulator, on the same random riders (same seeds), with the same nearest-car dispatch, the same 10-minute maximum pickup and the same profit formula. Only fleet management (charging and repositioning) differs. Energy left in the batteries at the end of the day is settled at the average price, so neither policy can look cheaper by ending empty.

<br clear="right">

## Setup

Julia 1.10+ with JuMP. Gurobi is used when a license is found (free for academics) and is required for the rolling horizon (~300 LPs per simulated day). The base LP falls back to HiGHS.

```bash
julia --project -e 'using Pkg; Pkg.instantiate()'
bash scripts/download_data.sh                    # TLC trips + zones + NYISO prices, 2025-09 (~500 MB)
julia --project scripts/build_zones.jl           # 29 zones, results/zones_map.html
julia --project scripts/build_tables.jl          # model tables in data/processed/
julia --project scripts/test_toy.jl              # unit tests on a 3-zone instance
julia --project scripts/run_base.jl              # full-day LP
julia --project scripts/run_rolling.jl 150 1:5   # rule vs rolling horizon, 5 seeds (~20 min in parallel)
julia --project scripts/export_rolling_viz.jl 150 1   # results/rolling_viz.html
python3 scripts/make_figures.py                  # README figures
```

Every number in this README comes from these scripts with fixed seeds.

## Repository layout

```
src/
  model_base.jl         full-day LP (JuMP), data loading, toy instance, result summaries
  benchmarks.jl         minute-by-minute simulator, today's rule, LP-guided plan policy
  rolling.jl            rolling-horizon policy and the recorded simulation for the replay page
scripts/                data download, zone building, tables, runs, replay page, figures
docs/
  model.html            the formulation explained step by step (open in a browser)
  NOTATION.md           symbols and their Julia names
  figures/              README figures
results/
  RESULTS.md            results by model version
  rolling_viz.html      interactive replay of one simulated day
  zones_map.html        interactive zone map and cross-validation curve
data/                   raw/ and processed/ are not versioned; see data/README.md
```

## Data

| Source | Used for |
|---|---|
| [NYC TLC High-Volume FHV trip records](https://www.nyc.gov/site/tlc/about/tlc-trip-record-data.page) (Uber/Lyft) | demand $D_{odt}$, fares $f_{odt}$, travel times $\tau_{od}$, distances $\ell_{od}$ |
| TLC taxi zone lookup + shapefile | Manhattan zones, map |
| [NYISO](https://www.nyiso.com/energy-market-operational-data) day-ahead LBMP, zone N.Y.C. | electricity price $p_t$ |
| EPA / ev-database (Jaguar I-Pace) | 90 kWh battery, 0.25 kWh/km, ~104 kW DC peak |

Assumptions and column mapping: [`data/README.md`](data/README.md).

## Limitations

- TLC only records served trips, so demand is a lower bound, and observed fares include surge.
- Depot sites are provisional (four sites on the edge of Manhattan, 13 plugs each).
- The LP forecast is the mean demand; robustness to forecast errors (Bertsimas-Sim budgeted uncertainty) and depot sizing under a budget (MILP) are the next extensions.

## Team

Aaron Atlan ([@aaronatlan](https://github.com/aaronatlan)), Solal Abitbol ([@solal24](https://github.com/solal24)), Ismael Ameur ([@IsmaA24](https://github.com/IsmaA24)).

## References

- Rossi, Iglesias, Alizadeh, Pavone (2018). Interaction between electric autonomous mobility-on-demand and the power grid. *RSS*.
- Estandia, Schiffer, Rossi, Luke, Kara, Pavone (2021). On the interaction between autonomous mobility on demand systems and power distribution networks. *IEEE TCNS*. [arXiv:1905.00200](https://arxiv.org/abs/1905.00200)
- Paparella, Chauhan, Hofman, Salazar (2022). Electric autonomous mobility-on-demand: joint optimization of routing and charging infrastructure siting. [arXiv:2211.12363](https://arxiv.org/abs/2211.12363)
- Luke, Salazar, Rajagopal, Pavone (2021). Joint optimization of autonomous electric vehicle fleet operations and charging station siting. [PDF](https://par.nsf.gov/servlets/purl/10317909)
- Braverman, Dai, Liu, Ying (2019). Empty-car routing in ridesharing systems. *Operations Research*.
- Miao et al. (2016). Data-driven robust taxi dispatch under demand uncertainties. [arXiv:1603.06263](https://arxiv.org/abs/1603.06263)
- Bertsimas, Sim (2004). The price of robustness. *Operations Research*.
