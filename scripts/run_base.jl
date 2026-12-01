# Solves the base LP on the tables in data/processed and writes the results.
# Usage: julia --project scripts/run_base.jl
# Requires: julia --project scripts/build_tables.jl
# Assumptions (N, α, battery, depots...) live in Params (src/model_base.jl) and can be changed here.
# Outputs (not versioned): data/processed/results_base/{summary,slots,duals}.csv

include(joinpath(@__DIR__, "..", "src", "model_base.jl"))

const ROOT = normpath(joinpath(@__DIR__, ".."))
const IN   = joinpath(ROOT, "data", "processed")
const OUT  = joinpath(IN, "results_base")
mkpath(OUT)

par = Params()   # e.g. Params(N = 400.0, alpha = 0.03)
inst = load_instance(IN, par)

# Gurobi if a license is available (much faster), otherwise HiGHS
using Gurobi
optimizer = try
    Gurobi.Env()
    println("Solver: Gurobi")
    Gurobi.Optimizer
catch
    println("Solver: HiGHS (no Gurobi license found)")
    HiGHS.Optimizer
end

t0 = time()
m, v = build_base_model(inst; optimizer = optimizer)
t_build = time() - t0
println("Instance: $(length(inst.zones)) zones, $(inst.T) slots, $(inst.L) levels, $(length(inst.zk)) depots")
println("Model: $(num_variables(m)) variables, built in $(round(t_build, digits = 1)) s")
println("Demand: $(round(Int, sum(values(inst.D)))) trips per day (α = $(par.alpha)), fleet N = $(par.N)")

optimize!(m)
res = summarize(inst, m, v)

r2(x) = round(x, digits = 2)
println()
println("Profit            ", r2(res.profit), " \$/day")
println("  revenue         ", r2(res.revenue))
println("  wear            ", r2(res.wear))
println("  electricity     ", r2(res.electricity))
println("Trips served      ", r2(res.served), " / ", r2(res.demand), " (", r2(100 * res.served_share), " %)")
println("Empty km          ", r2(res.empty_km))
println("Value of one more car: ", r2(res.per_car), " \$/day")
println(res.duals)
println("Solved in ", r2(res.solve_time), " s")

summary = DataFrame(metric = ["profit", "revenue", "wear", "electricity", "served", "demand",
                              "served_share", "empty_km", "per_car", "solve_time", "N", "alpha", "L"],
                    value = [res.profit, res.revenue, res.wear, res.electricity, res.served, res.demand,
                             res.served_share, res.empty_km, res.per_car, res.solve_time, par.N, par.alpha, par.L])
CSV.write(joinpath(OUT, "summary.csv"), summary)
CSV.write(joinpath(OUT, "slots.csv"), res.slots)
CSV.write(joinpath(OUT, "duals.csv"), res.duals)
println("Results in $OUT")
