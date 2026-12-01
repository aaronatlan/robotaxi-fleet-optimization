# "Rolling horizon vs. naive rule" replay page: one simulated day replayed zone by zone,
# averages over seeds, where the gain comes from, and operating prescriptions.
#
# Usage: julia --project scripts/export_rolling_viz.jl [N] [seed] [--reuse]   e.g. julia --project scripts/export_rolling_viz.jl 150 1
#        --reuse: do not re-simulate, reuse data/processed/results_rolling/viz_data_N*_s*.json (to restyle the page)
# Requires: build_zones.jl, build_tables.jl, and the per-seed summaries of scripts/run_rolling.jl
#           (data/processed/results_rolling/summary_N150_s*.csv) for the averages.
# Output: results/rolling_viz.html (self-contained page) built from docs/viz/rolling_template.html

include(joinpath(@__DIR__, "..", "src", "model_base.jl"))
include(joinpath(@__DIR__, "..", "src", "benchmarks.jl"))
include(joinpath(@__DIR__, "..", "src", "rolling.jl"))
using Gurobi, Shapefile, Printf

const ROOT = normpath(joinpath(@__DIR__, ".."))
const IN   = joinpath(ROOT, "data", "processed")
POS  = filter(a -> !startswith(a, "--"), ARGS)
REUSE = "--reuse" in ARGS
N    = length(POS) >= 1 ? parse(Float64, POS[1]) : 150.0
SEED = length(POS) >= 2 ? parse(Int, POS[2]) : 1
JSONF = joinpath(IN, "results_rolling", "viz_data_N$(Int(N))_s$(SEED).json")

if !REUSE
const ENV_GRB = Gurobi.Env()
grb() = Gurobi.Optimizer(ENV_GRB)

inst = load_instance(IN, Params(N = N))
rule = RuleParams(); rp = RollParams()
println("Terminal values (full-day LP)..."); flush(stdout)
V, full = terminal_values(inst, rp; optimizer = grb)
println("Rule, seed $SEED..."); flush(stdout)
ru = simulate_policy_once(inst, rule, rp, V, SEED; policy = :rule)
println("Rolling horizon, seed $SEED (≈ 10 min)..."); flush(stdout)
ro = simulate_policy_once(inst, rule, rp, V, SEED; policy = :rolling, optimizer = grb, verbose = true)
@printf("Seed %d: rule %.0f \$, rolling horizon %.0f \$\n", SEED, ru.profit, ro.profit); flush(stdout)

# --------------------------------------------------------------- geometry (TLC zones -> model zones)
gdf = CSV.read(joinpath(IN, "zone_groups.csv"), DataFrame)
tlc2g = Dict(r.zone => r.group for r in eachrow(gdf))
gname = Dict(r.group => String(r.group_name) for r in eachrow(gdf))
gmembers = Dict(g => sort([String(r.name) for r in eachrow(gdf) if r.group == g]) for g in unique(gdf.group))
tab = DataFrame(Shapefile.Table(joinpath(ROOT, "data", "raw", "tlc", "shp", "taxi_zones", "taxi_zones.shp")))
tab = tab[[haskey(tlc2g, Int(z)) for z in tab.LocationID], :]
allxy = [(p.x, p.y) for g in tab.geometry for p in g.points]
x0, x1 = extrema(first.(allxy)); y0, y1 = extrema(last.(allxy))
H = 1000.0; sc = H / (y1 - y0); W = (x1 - x0) * sc
tx(x) = (x - x0) * sc; ty(y) = (y1 - y) * sc
paths = String[]; gsum = Dict{Int,Vector{Float64}}()
esc(s) = replace(s, "\\" => "\\\\", "\"" => "\\\"")
for r in eachrow(tab)
    g = tlc2g[Int(r.LocationID)]
    pts = [(p.x, p.y) for p in r.geometry.points]
    parts = vcat(Int.(r.geometry.parts) .+ 1, length(pts) + 1)
    d = join(("M" * join((@sprintf("%.1f,%.1f", tx(p[1]), ty(p[2])) for p in pts[parts[k]:parts[k+1]-1]), "L") * "Z"
              for k in 1:length(parts)-1), "")
    push!(paths, "{\"g\":$g,\"d\":\"$d\"}")
    # group center: vertex average weighted by approximate area (good enough to place a label)
    a = 0.0; cx = 0.0; cy = 0.0
    for k in 1:length(parts)-1, j in parts[k]:parts[k+1]-2
        (xa, ya), (xb, yb) = pts[j], pts[j+1]
        cr = xa * yb - xb * ya
        a += cr; cx += (xa + xb) * cr; cy += (ya + yb) * cr
    end
    if abs(a) > 0
        s = get!(gsum, g, zeros(3)); s[1] += abs(a) / 2; s[2] += cx / (3a) * abs(a) / 2; s[3] += cy / (3a) * abs(a) / 2
    end
end
zones_js = join((@sprintf("{\"id\":%d,\"name\":\"%s\",\"members\":\"%s\",\"x\":%.1f,\"y\":%.1f}", z, esc(gname[z]),
                          esc(join(gmembers[z], ", ")), tx(gsum[z][2] / gsum[z][1]), ty(gsum[z][3] / gsum[z][1]))
                 for z in inst.zones), ",")

# --------------------------------------------------------------- data
js(v::AbstractVector{<:Real}) = "[" * join((x isa Integer ? string(x) : @sprintf("%.3f", x) for x in v), ",") * "]"
js(v::AbstractVector{<:AbstractVector}) = "[" * join(js.(v), ",") * "]"
flows_js(fl) = "[" * join(("[" * join(("[$o,$d,$n]" for ((o, d), n) in f), ",") * "]" for f in fl), ",") * "]"
function policy_js(r)
    S, Z = r.slots, r.zones
    return """{"profit":$(r.profit),"revenue":$(r.revenue),"wear":$(r.wear),"electricity":$(r.electricity),
    "served":$(r.served),"demand":$(r.demand),"empty_km":$(r.empty_km),
    "s":{"demand":$(js(S.demand)),"served":$(js(S.served)),"revenue":$(js(S.revenue)),"cost":$(js(S.cost)),
         "energy":$(js(S.energy)),"serving":$(js(S.serving)),"repo":$(js(S.repo)),"charging":$(js(S.charging)),
         "queue":$(js(S.queue)),"waiting":$(js(S.waiting))},
    "z":{"idle":$(js(Z.idle)),"dem":$(js(Z.dem)),"srv":$(js(Z.srv)),"chg":$(js(Z.chg)),"que":$(js(Z.que)),
         "levels":$(js(Z.levels)),"flows":$(flows_js(Z.flows))}}"""
end

# Averages over seeds (summaries from run_rolling.jl)
sumfiles = filter(f -> occursin(Regex("^summary_N$(Int(N))_s\\d+\\.csv\$"), f), readdir(joinpath(IN, "results_rolling")))
seedrows = String[]
for f in sort(sumfiles)
    df = CSV.read(joinpath(IN, "results_rolling", f), DataFrame)
    s = parse(Int, match(r"_s(\d+)\.csv", f)[1])
    get_(p, c) = df[df.policy .== p, c][1]
    push!(seedrows, @sprintf("{\"seed\":%d,\"rule\":{\"profit\":%.2f,\"revenue\":%.2f,\"wear\":%.2f,\"electricity\":%.2f,\"served\":%.1f,\"demand\":%.1f,\"empty_km\":%.1f},\"roll\":{\"profit\":%.2f,\"revenue\":%.2f,\"wear\":%.2f,\"electricity\":%.2f,\"served\":%.1f,\"demand\":%.1f,\"empty_km\":%.1f}}",
        s, get_("naive_rule", :profit), get_("naive_rule", :revenue), get_("naive_rule", :wear), get_("naive_rule", :electricity),
        get_("naive_rule", :served), get_("naive_rule", :demand), get_("naive_rule", :empty_km),
        get_("rolling_horizon", :profit), get_("rolling_horizon", :revenue), get_("rolling_horizon", :wear), get_("rolling_horizon", :electricity),
        get_("rolling_horizon", :served), get_("rolling_horizon", :demand), get_("rolling_horizon", :empty_km)))
end
depots_js = join((@sprintf("{\"k\":%d,\"zone\":%d,\"name\":\"%s\",\"plugs\":%d}", k, inst.zk[k], esc(gname[inst.zk[k]]),
                           min(Int(floor(inst.M[k])), Int(floor(inst.P[k] / inst.q + 1e-9)))) for k in eachindex(inst.zk)), ",")

data = """{"meta":{"N":$(N),"alpha":$(Params().alpha),"T":$(inst.T),"slot_min":$(round(Int, 24*60/inst.T)),"L":$(inst.L),
"H":$(rp.H),"pickup":$(rp.pickup_min),"q":$(inst.q),"seed":$SEED,"month":"2025-09","W":$(round(W, digits=1)),"Hh":$H,
"depots":[$depots_js]},
"lp":{"profit":$(full.profit),"served":$(full.served),"demand":$(full.demand),"electricity":$(full.electricity),"revenue":$(full.revenue),"wear":$(full.wear)},
"price":$(js(inst.p)),
"zones":[$zones_js],
"paths":[$(join(paths, ","))],
"seeds":[$(join(seedrows, ","))],
"rule":$(policy_js(ru)),
"roll":$(policy_js(ro))}"""
write(JSONF, data)

else
    data = read(JSONF, String)
end

tpl = read(joinpath(ROOT, "docs", "viz", "rolling_template.html"), String)
out = joinpath(ROOT, "results", "rolling_viz.html")
write(out, replace(tpl, "__DATA__" => data))
println("Written: $out ($(round(filesize(out) / 1e6, digits=2)) MB)")
