# Compares, on the same simulated riders (same seeds) and with whole cars:
#   - the naive rule (src/benchmarks.jl);
#   - the rolling horizon (src/rolling.jl): the LP replans every 10 min over 3 h;
# and reports the full-day LP (upper bound: fractional cars, demand known in advance),
# recomputed with pickup time.
#
# Usage: julia --project scripts/run_rolling.jl [N] [seeds]     e.g. julia --project scripts/run_rolling.jl 150 1:5
#        seeds = "1:5" or "3" or "2,4". To go faster, run one seed per process in parallel
#        (each process writes its own files, suffixed by its seeds).
# Requires: scripts/build_zones.jl then scripts/build_tables.jl. Gurobi recommended (≈ 300 LPs per seed).
# Outputs (not versioned): data/processed/results_rolling/{summary,slots}.csv

include(joinpath(@__DIR__, "..", "src", "model_base.jl"))
include(joinpath(@__DIR__, "..", "src", "benchmarks.jl"))
include(joinpath(@__DIR__, "..", "src", "rolling.jl"))
using Gurobi, Printf

const ROOT = normpath(joinpath(@__DIR__, ".."))
const IN   = joinpath(ROOT, "data", "processed")
const OUT  = joinpath(IN, "results_rolling")
mkpath(OUT)

N      = length(ARGS) >= 1 ? parse(Float64, ARGS[1]) : 150.0
function parse_seeds(a)
    occursin(":", a) && return collect(parse(Int, split(a, ":")[1]):parse(Int, split(a, ":")[2]))
    return parse.(Int, split(a, ","))
end
seeds  = length(ARGS) >= 2 ? parse_seeds(ARGS[2]) : collect(1:5)
tag    = "N$(Int(N))_s" * join(seeds, "-")

const ENV_GRB = Gurobi.Env()
grb() = Gurobi.Optimizer(ENV_GRB)

inst = load_instance(IN, Params(N = N))
rule = RuleParams(seeds = seeds)
rp   = RollParams(seeds = seeds)
println("Instance: $(length(inst.zones)) zones, $(inst.T) slots, $(inst.L) levels, N = $N, seeds $(seeds)"); flush(stdout)

t0 = time()
V, full = terminal_values(inst, rp; optimizer = grb)
@printf("Full-day LP (with pickup time): profit %.0f \$, served %.1f %%, %.1f trips/car (%.0f s)\n",
        full.profit, 100 * full.served_share, full.served / N, time() - t0); flush(stdout)

t0 = time()
bench = simulate_rule(inst, rule)
@printf("Naive rule: profit %.0f \$ (± %.0f), served %.1f %%, %.1f trips/car (%.0f s)\n",
        bench.profit, bench.profit_sd, 100 * bench.served_share, bench.served / N, time() - t0); flush(stdout)

t0 = time()
roll = simulate_rolling(inst, rule, rp, V; optimizer = grb, verbose = true)
@printf("Rolling horizon: profit %.0f \$ (± %.0f), served %.1f %%, %.1f trips/car (%.0f s, of which LP %.0f s per seed)\n",
        roll.profit, roll.profit_sd, 100 * roll.served_share, roll.served / N, time() - t0, roll.lp_time)

for (i, s) in enumerate(seeds)
    @printf("  seed %d: rule %.0f \$  rolling horizon %.0f \$\n", s,
            simulate_once(inst, rule, s, nothing).profit, roll.runs[i].profit)
end

row(name, r) = (; policy = name, profit = r.profit, revenue = r.revenue, wear = r.wear, electricity = r.electricity,
                  served = r.served, demand = r.demand, served_share = r.served_share, empty_km = r.empty_km,
                  trips_per_car = r.served / N)
summary = DataFrame([row("lp_full_upper_bound", full), row("naive_rule", bench), row("rolling_horizon", roll)])
summary.N .= N
CSV.write(joinpath(OUT, "summary_$tag.csv"), summary)
slots = DataFrame(t = 1:inst.T, price = inst.p,
                  demand_rule = bench.slots.demand, served_rule = bench.slots.served, charging_rule = bench.slots.charging,
                  demand_roll = roll.slots.demand, served_roll = roll.slots.served, charging_roll = roll.slots.charging,
                  repo_roll = roll.slots.repo)
CSV.write(joinpath(OUT, "slots_$tag.csv"), slots)
println("Results in $OUT")
