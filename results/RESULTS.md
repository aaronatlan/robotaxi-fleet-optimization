# Results by model version

One entry per version of the model or data. Older numbers are kept so the effect of each change is visible.

**Common assumptions** unless stated otherwise: TLC month 2025-09 (weekdays, Labor Day excluded), market share $\alpha = 0.05$, 90 kWh battery, $e = 0.25$ kWh/km, $\eta = 0.9$, wear \$0.10/km, delivery charge \$0.10/kWh added to the NYISO price, 4 provisional depots × 1,500 kW. Simulations use 5 fixed seeds; ± is the standard deviation across seeds.

---

## V1 · Base LP, 67 raw TLC zones, 30-min slots

**Model:** the LP of [`docs/model.html`](../docs/model.html) (constraints 1 to 8), `src/model_base.jl`. 4 battery levels of 22.5 kWh.
**Size:** 1.16 M variables, 178 k constraints. Gurobi barrier without crossover: ~25-30 s. HiGHS: > 10 min.

| N | Profit/day | Served | Value of one more car | Trips/car |
|---|---:|---:|---:|---:|
| 100 | \$121,853 | 49.9% | \$793 | 40.5 |
| 150 | \$155,628 | 70.6% | \$565 | 38.2 |
| 200 | \$178,379 | 87.3% | \$332 | 35.4 |
| 250 | \$189,490 | 96.0% | \$152 | 31.2 |
| 300 | \$193,972 | 99.9% | \$15 | 27.0 |

- The dual value of a charger is \$0 everywhere: 40 plugs per depot never saturate.
- Hypothesis H1 (timing) shows up: almost no charging at 5-7 pm, hundreds of car-slots at night and midday.

## V2 · 29 demand-sized zones, 10-min slots, 5 battery levels

**What changed:** zones from `scripts/build_zones.jl` (threshold of 10,000 trip ends/day chosen by cross-validation), $T = 144$ slots of 10 min with travel times rounded up, $L = 5$ levels of 18 kWh so $q = 108$ kW (close to the Jaguar I-Pace DC peak). All o-d pairs are observed. Added the naive-rule simulator (`src/benchmarks.jl`).
**Size:** 958 k variables, Gurobi ~15 s.

| N | LP profit | Rule profit (simulated) | LP served | Rule served |
|---|---:|---:|---:|---:|
| 100 | \$144,300 | \$98,180 | 70.6% | 51.5% |
| 150 | \$181,100 | \$127,700 | 92.4% | 66.8% |
| 200 | \$193,400 | \$144,900 | 99.8% | 75.8% |
| 250 | \$193,700 | \$153,200 | 100% | 80.2% |
| 300 | \$193,800 | \$160,400 | 100% | 83.8% |

**Caveat:** this compares a *fluid* LP (fractions of cars, no randomness, no pickup time) to a *simulated* rule with whole cars. The LP does ~50 trips per car per day at N = 150, twice what real robotaxi fleets report. A large part of the +42% gap is the model, not the optimization. The fluid LP is an upper bound (fluid relaxation, cf. Braverman et al., *Operations Research* 2019), not a policy.

## V3 · LP-guided plan, simulated

**What changed:** the LP solution is now executed in the **same simulator** as the rule. At each slot, idle cars in zone $o$ reposition to $d$ with probability $r_{otd}/n_{ot}$ and each depot targets about $c_{kt}$ plugged cars. An **energy balance** is added to both simulations: the change in stored energy over the measured day is billed at the average price.

| N | Fluid LP (bound) | LP plan, simulated | Rule, simulated | Real gain |
|---|---:|---:|---:|---:|
| 100 | \$144,318 | \$102,238 (± 3,872) | \$97,904 (± 3,213) | +4.4% (≈ 1 sd) |
| 150 | \$181,073 | \$142,141 (± 1,800) | \$127,915 (± 2,944) | **+11.1%** |
| 200 | \$193,408 | \$165,464 (± 2,864) | \$145,683 (± 1,950) | **+13.6%** |
| 250 | \$193,712 | \$173,788 (± 3,332) | \$154,525 (± 3,159) | **+12.5%** |
| 300 | \$193,759 | \$177,391 (± 4,006) | \$161,816 (± 3,191) | **+9.6%** |

- **Real gain of optimization: +10 to +14%** once the fleet is large enough to reposition (N ≥ 150). It comes from repositioning (more trips served, at the cost of more empty km), not from electricity.
- **Cost of the fluid approximation: 20 to 30%.** The bound saturates at N ≈ 200 while real policies keep improving up to 300.

## V4 · Rolling horizon on the real state, with pickup time

**What changed:**
- **Policy:** instead of replaying a fixed plan, **replan every 10 min**: LP over the next 3 h ($H = 18$) from the simulator's real state (whole cars, battery in kWh, trips under way), mean demand as forecast, only first-slot decisions applied (charging, repositioning), rounded to whole cars. Cars at the end of the horizon are valued with the duals of the full-day LP. Code: `src/rolling.jl`, `scripts/run_rolling.jl`.
- **Pickup time in the LP:** served trips last $\tau^s = \lceil(\text{duration} + 3\text{ min})/\Delta t\rceil$.
- **Same simulator as the rule:** same riders, same dispatch, same energy balance. `simulate_policy_once(...; policy = :rule)` reproduces `simulate_once(inst, rule, s, nothing)` to the cent.

**Compute:** ~290 LPs of ~130 k variables per seed; Gurobi barrier on 1 core ≈ 1.8 s per LP, ~20 min for 5 seeds in parallel.

| Policy (N = 150) | Margin/day | sd | Served | Trips/car | Empty km | Electricity (balanced) |
|---|---:|---:|---:|---:|---:|---:|
| Full-day LP with pickup time (bound) | \$170,842 | | 84.6% | 45.7 | 1,260 | \$1,086 |
| **Rolling horizon, simulated** | **\$150,821** | ± 591 | **79.1%** | 42.4 | 6,234 | \$1,161 |
| Rule, simulated | \$127,441 | ± 977 | 66.9% | 35.9 | 3,035 | \$973 |

| Seed | Rule | Rolling horizon | Gain |
|---|---:|---:|---:|
| 1 | \$126,960 | \$150,389 | +18.5% |
| 2 | \$128,232 | \$151,440 | +18.1% |
| 3 | \$126,848 | \$151,156 | +19.2% |
| 4 | \$128,716 | \$151,097 | +17.4% |
| 5 | \$126,448 | \$150,022 | +18.6% |

- **Real gain: +18.3%** (+\$23,380/day), positive on all 5 days.
- **54% of the gain promised by the LP is kept** (bound \$170,842 with pickup time). The rest is fractional cars and perfect foresight.
- Compared with V3 (fixed plan replayed, +11.1% at N = 150), **replanning on the real state adds about 7 points** (adding pickup time to the LP also contributes; the two effects are not separated).
- Where it comes from: revenue +\$24,272, wear −\$704 (twice the rule's empty km), electricity −\$188. The value comes from riders served, not from the electricity bill.
- Timing: 86% of the energy is charged between midnight and 7 am (peak around 3 am), 3% during the peaks (7-10 am, 4-9 pm) against 43% for the rule. The gain is concentrated in the morning and midday; at 5-9 pm both policies lose about as many riders (the fleet is simply too small).
- Interactive replay of one day: [`rolling_viz.html`](rolling_viz.html).

**Next:** same runs at N = 100 and 200; daily downtime for cleaning and maintenance; hour-dependent travel times $\tau_{odt}$; sensitivity to pickup time and to a ±20% forecast error; robust (Bertsimas-Sim) version.
