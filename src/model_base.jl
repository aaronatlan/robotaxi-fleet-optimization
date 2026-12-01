# Base LP: robotaxi fleet on a time-expanded network (zone, time slot, battery level).
# Formulation: docs/model.html (constraints 1 to 8). Notation: docs/NOTATION.md.
#
#   inst = load_instance("data/processed", Params())   # or toy_instance() for testing
#   m, v = build_base_model(inst)
#   optimize!(m)
#   res = summarize(inst, m, v)

using JuMP, HiGHS, CSV, DataFrames

# ---------------------------------------------------------------------------
# Parameters that do not come from the data (assumptions)
# ---------------------------------------------------------------------------

Base.@kwdef struct Params
    alpha::Float64 = 0.05            # market share α
    N::Float64 = 300.0               # fleet size
    battery_kwh::Float64 = 90.0      # battery (Jaguar I-Pace ~90 kWh)
    L::Int = 5                       # battery levels, level 1 = reserve. With 10-min slots,
                                     # q = (battery/L)/Δt = 108 kW (close to the I-Pace DC peak, ~104 kW)
    e::Float64 = 0.25                # consumption (kWh/km)
    eta::Float64 = 0.9               # charging efficiency
    ckm::Float64 = 0.10              # wear ($/km)
    delivery::Float64 = 0.10         # delivery charge added to the NYISO price ($/kWh)
    depot_zones::Vector{Int} = [243, 246, 137, 13]   # PROVISIONAL depot sites (TLC zone ids)
    M::Vector{Float64} = fill(40.0, 4)               # chargers per depot
    P::Vector{Float64} = fill(1500.0, 4)             # grid connection per depot (kW)
    drop_empty_zones::Bool = true    # drop zones with no trips at all (islands)
end

# ---------------------------------------------------------------------------
# Instance: everything the model needs, already scaled
# ---------------------------------------------------------------------------

struct Instance
    zones::Vector{Int}
    T::Int
    L::Int
    dt::Float64                         # slot length (h)
    dE::Float64                         # energy of one level (kWh)
    q::Float64                          # charger power, q·dt = dE (kW)
    eta::Float64
    e::Float64
    ckm::Float64
    N::Float64
    p::Vector{Float64}                  # total electricity price per slot ($/kWh)
    zk::Vector{Int}                     # zone of each depot
    M::Vector{Float64}
    P::Vector{Float64}
    D::Dict{NTuple{3,Int},Float64}      # (o,d,t) -> trips (already × α)
    f::Dict{NTuple{3,Int},Float64}      # (o,d,t) -> average fare ($)
    tau::Dict{NTuple{2,Int},Int}        # (o,d) -> travel time in slots (≥ 1)
    dist::Dict{NTuple{2,Int},Float64}   # (o,d) -> km
    tau_min::Dict{NTuple{2,Int},Float64} # (o,d) -> travel time in minutes (for the simulator)
end

# Share of cars that drop one level on a trip o -> d started at level b
# (constraint 2). π = 0 from the reserve (constraint 6, keeps cars conserved).
crossing(inst::Instance, o, d, b) = b == 1 ? 0.0 : inst.e * inst.dist[(o, d)] / inst.dE

function check_instance(inst::Instance)
    @assert length(inst.p) == inst.T
    @assert length(inst.zk) == length(inst.M) == length(inst.P)
    for z in inst.zk
        z in inst.zones || error("Depot zone $z is not in the zone list")
    end
    # Constraint 2 is coded with β = 0 (a trip loses at most one level).
    # If this fails, use fewer levels (larger ΔE) or code the general β of docs/model.html.
    worst = maximum(inst.e * l for l in values(inst.dist))
    worst < inst.dE || error("A trip uses $(round(worst, digits=2)) kWh ≥ ΔE = $(inst.dE) kWh: β > 0 not supported")
    return inst
end

# ---------------------------------------------------------------------------
# Reading the tables written by scripts/build_tables.jl
# ---------------------------------------------------------------------------

function load_instance(dir::AbstractString, par::Params = Params())
    zdf = CSV.read(joinpath(dir, "zones.csv"), DataFrame)
    ddf = CSV.read(joinpath(dir, "demand.csv"), DataFrame)
    odf = CSV.read(joinpath(dir, "od.csv"), DataFrame)
    pdf = sort(CSV.read(joinpath(dir, "prices.csv"), DataFrame), :t)

    zones = par.drop_empty_zones ? zdf.zone[zdf.pickups_per_day .> 0] : collect(zdf.zone)
    zones = sort(Int.(zones))
    zset = Set(zones)

    # Depots: Params gives TLC zones. If the model zones are groups
    # (scripts/build_zones.jl), use the group that contains each TLC zone.
    depot_zones = par.depot_zones
    gfile = joinpath(dir, "zone_groups.csv")
    if isfile(gfile)
        gdf = CSV.read(gfile, DataFrame)
        tlc2group = Dict(r.zone => r.group for r in eachrow(gdf))
        depot_zones = [get(tlc2group, z, z) for z in par.depot_zones]
    end
    T = nrow(pdf)
    slot_min = 24 * 60 / T

    D = Dict{NTuple{3,Int},Float64}()
    f = Dict{NTuple{3,Int},Float64}()
    for r in eachrow(ddf)
        (r.o in zset && r.d in zset) || continue
        D[(r.o, r.d, r.t)] = par.alpha * r.d_trips
        f[(r.o, r.d, r.t)] = r.f
    end

    tau, dist, tau_min = complete_od(zones, odf, slot_min)

    dE = par.battery_kwh / par.L
    dt = slot_min / 60
    inst = Instance(zones, T, par.L, dt, dE, dE / dt, par.eta, par.e, par.ckm, par.N,
                    pdf.p .+ par.delivery, depot_zones, par.M, par.P, D, f, tau, dist, tau_min)
    return check_instance(inst)
end

# od.csv may only contain pairs with at least one trip. For the others (needed for repositioning),
# use the shortest path through known pairs (Floyd-Warshall on distance and duration).
function complete_od(zones, odf, slot_min)
    n = length(zones)
    idx = Dict(z => i for (i, z) in enumerate(zones))
    Dk = fill(Inf, n, n)
    Tm = fill(Inf, n, n)
    tau = Dict{NTuple{2,Int},Int}()
    dist = Dict{NTuple{2,Int},Float64}()
    tau_min = Dict{NTuple{2,Int},Float64}()
    for r in eachrow(odf)
        (haskey(idx, r.o) && haskey(idx, r.d)) || continue
        Dk[idx[r.o], idx[r.d]] = r.dist
        Tm[idx[r.o], idx[r.d]] = r.tau_min
        dist[(r.o, r.d)] = r.dist        # observed pairs: keep the medians from build_tables.jl
        tau[(r.o, r.d)] = r.tau
        tau_min[(r.o, r.d)] = r.tau_min
    end
    for k in 1:n, i in 1:n, j in 1:n
        if Dk[i, k] + Dk[k, j] < Dk[i, j]
            Dk[i, j] = Dk[i, k] + Dk[k, j]
            Tm[i, j] = Tm[i, k] + Tm[k, j]
        end
    end
    any(!isfinite, Dk) && error("Some zone pairs are not connected by any known trip")
    n_imputed = 0
    for i in 1:n, j in 1:n
        key = (zones[i], zones[j])
        haskey(dist, key) && continue
        dist[key] = Dk[i, j]
        tau_min[key] = Tm[i, j]
        tau[key] = max(1, ceil(Int, Tm[i, j] / slot_min))   # same rounding as build_tables.jl (up)
        n_imputed += 1
    end
    n_imputed > 0 && @info "od: $n_imputed pairs without trips filled by shortest path"
    return tau, dist, tau_min
end

# ---------------------------------------------------------------------------
# Small hand-made instance for testing (3 zones, 4 slots of 6 h, 3 levels)
# ---------------------------------------------------------------------------

function toy_instance(; N = 10.0, M = 3.0, P = 1e6)
    zones = [1, 2, 3]
    T, L = 4, 3
    dt = 6.0
    dE = 20.0
    D = Dict{NTuple{3,Int},Float64}()
    f = Dict{NTuple{3,Int},Float64}()
    for o in zones, d in zones, t in 1:T
        o == d && continue
        D[(o, d, t)] = t == 3 ? 6.0 : 2.0      # peak in slot 3
        f[(o, d, t)] = 20.0
    end
    tau = Dict((o, d) => 1 for o in zones, d in zones)
    dist = Dict((o, d) => (o == d ? 1.0 : 5.0 * abs(o - d)) for o in zones, d in zones)
    p = [0.10, 0.20, 0.40, 0.20]
    tau_min = Dict((o, d) => (o == d ? 8.0 : 12.0 * abs(o - d)) for o in zones, d in zones)
    inst = Instance(zones, T, L, dt, dE, dE / dt, 0.9, 0.25, 0.10, N, p,
                    [1], [M], [P], D, f, tau, dist, tau_min)
    return check_instance(inst)
end

# ---------------------------------------------------------------------------
# Model
# ---------------------------------------------------------------------------

function build_base_model(inst::Instance; optimizer = HiGHS.Optimizer, silent = false, ipm = true)
    (; zones, T, L, zk, D, f, tau, dist) = inst
    K = eachindex(zk)
    depot_zone_set = Set(zk)

    # Variable indices. Variables ruled out by constraint 6 are never created:
    # no trip from the reserve (6a), from the reserve only to a depot (6b),
    # no charging at the full level (6c). s is only created where there is demand.
    S_idx = [(o, d, t, b) for ((o, d, t), dem) in D if dem > 0 for b in 2:L]
    R_idx = [(o, d, t, b) for o in zones for d in zones if o != d
                          for t in 1:T for b in 1:L if b >= 2 || d in depot_zone_set]
    C_idx = [(k, t, b) for k in K for t in 1:T for b in 1:L-1]
    W_idx = [(o, t, b) for o in zones for t in 1:T for b in 1:L]

    m = Model(optimizer)
    silent && set_silent(m)
    # With HiGHS, dual simplex is very slow beyond ~10^6 columns (66 zones):
    # interior point + crossover (crossover gives back a basis, hence clean duals).
    if ipm && optimizer === HiGHS.Optimizer
        set_attribute(m, "solver", "ipm")
        set_attribute(m, "run_crossover", "on")
    elseif ipm && nameof(parentmodule(optimizer)) == :Gurobi
        # Barrier only: ~30 s on 66 zones, while crossover takes over 10 min (highly degenerate LP).
        # Barrier duals are still available (interior solution, no basis).
        set_attribute(m, "Method", 2)
        set_attribute(m, "Crossover", 0)
    end

    @variable(m, s[S_idx] >= 0)
    @variable(m, r[R_idx] >= 0)
    @variable(m, c[C_idx] >= 0)
    @variable(m, w[W_idx] >= 0)

    # Constraints 1 and 2: departures = arrivals at every node (o, t, b).
    nodes = W_idx
    out = Dict(nd => AffExpr(0.0) for nd in nodes)
    inn = Dict(nd => AffExpr(0.0) for nd in nodes)

    function add_trip!(x, o, d, t, b)
        add_to_expression!(out[(o, t, b)], x)
        ta = mod1(t + tau[(o, d)], T)
        π = crossing(inst, o, d, b)
        add_to_expression!(inn[(d, ta, b)], 1 - π, x)
        π > 0 && add_to_expression!(inn[(d, ta, b - 1)], π, x)
    end
    for i in S_idx
        add_trip!(s[i], i...)
    end
    for i in R_idx
        add_trip!(r[i], i...)
    end
    for (k, t, b) in C_idx
        add_to_expression!(out[(zk[k], t, b)], c[(k, t, b)])
        add_to_expression!(inn[(zk[k], mod1(t + 1, T), b + 1)], c[(k, t, b)])
    end
    for (o, t, b) in W_idx
        add_to_expression!(out[(o, t, b)], w[(o, t, b)])
        add_to_expression!(inn[(o, mod1(t + 1, T), b)], w[(o, t, b)])
    end
    @constraint(m, flow[nd in nodes], out[nd] == inn[nd])

    # Constraint 3: demand
    s_by_odt = Dict{NTuple{3,Int},Vector{VariableRef}}()
    for (o, d, t, b) in S_idx
        push!(get!(s_by_odt, (o, d, t), VariableRef[]), s[(o, d, t, b)])
    end
    odt = collect(keys(s_by_odt))
    @constraint(m, demand[i in odt], sum(s_by_odt[i]) <= D[i])

    # Constraints 4 and 5: chargers and power per depot
    charging(k, t) = sum(c[(k, t, b)] for b in 1:L-1)
    @constraint(m, chargers[k in K, t in 1:T], charging(k, t) <= inst.M[k])
    @constraint(m, power[k in K, t in 1:T], inst.q * charging(k, t) <= inst.P[k])

    # Constraint 7: fleet counted at the start of slot 1 (cars in a zone
    # + trips that left before midnight and have not arrived yet)
    in_transit = AffExpr(0.0)
    for (vars, idx) in ((s, S_idx), (r, R_idx))
        for (o, d, t, b) in idx
            t >= T - tau[(o, d)] + 2 && add_to_expression!(in_transit, vars[(o, d, t, b)])
        end
    end
    standing = sum(out[(o, 1, b)] for o in zones for b in 1:L)
    @constraint(m, fleet, standing + in_transit <= inst.N)

    # Objective: fares minus wear, minus empty-km wear, minus electricity
    E_coef = inst.q * inst.dt / inst.eta
    @objective(m, Max,
        sum((f[(o, d, t)] - inst.ckm * dist[(o, d)]) * s[(o, d, t, b)] for (o, d, t, b) in S_idx)
        - sum(inst.ckm * dist[(o, d)] * r[(o, d, t, b)] for (o, d, t, b) in R_idx)
        - sum(inst.p[t] * E_coef * c[(k, t, b)] for (k, t, b) in C_idx))

    vars = (; s, r, c, w, S_idx, R_idx, C_idx, W_idx, out, in_transit)
    return m, vars
end

# ---------------------------------------------------------------------------
# Results
# ---------------------------------------------------------------------------

function summarize(inst::Instance, m::Model, v)
    st = termination_status(m)
    st == MOI.OPTIMAL || error("The solver did not reach an optimum: $st")
    (; T, L, zk, D, f, dist) = inst
    K = eachindex(zk)
    E_coef = inst.q * inst.dt / inst.eta

    sv = Dict(i => value(v.s[i]) for i in v.S_idx)
    rv = Dict(i => value(v.r[i]) for i in v.R_idx)
    cv = Dict(i => value(v.c[i]) for i in v.C_idx)

    revenue  = sum(f[(o, d, t)] * x for ((o, d, t, b), x) in sv; init = 0.0)
    wear_s   = sum(inst.ckm * dist[(o, d)] * x for ((o, d, t, b), x) in sv; init = 0.0)
    wear_r   = sum(inst.ckm * dist[(o, d)] * x for ((o, d, t, b), x) in rv; init = 0.0)
    elec     = sum(inst.p[t] * E_coef * x for ((k, t, b), x) in cv; init = 0.0)
    served   = sum(values(sv); init = 0.0)
    demand   = sum(values(D))
    empty_km = sum(dist[(o, d)] * x for ((o, d, t, b), x) in rv; init = 0.0)

    # Per slot: cars charging, energy drawn, trips served and lost
    slots = DataFrame(t = 1:T, hour = [(t - 1) * inst.dt for t in 1:T], price = inst.p,
                      charging = zeros(T), energy_kwh = zeros(T), served = zeros(T), demand = zeros(T))
    for ((k, t, b), x) in cv
        slots.charging[t] += x
        slots.energy_kwh[t] += E_coef * x
    end
    for ((o, d, t, b), x) in sv
        slots.served[t] += x
    end
    for ((o, d, t), x) in D
        slots.demand[t] += x
    end
    slots.lost = slots.demand .- slots.served

    # Dual values: profit gain per day for one more charger, kW or car
    duals = DataFrame(depot = collect(K), zone = zk,
                      per_charger = [sum(shadow_price(m[:chargers][k, t]) for t in 1:T) for k in K],
                      per_kw = [sum(shadow_price(m[:power][k, t]) for t in 1:T) for k in K],
                      busiest_slot_charging = [maximum(sum(cv[(k, t, b)] for b in 1:L-1) for t in 1:T) for k in K])

    return (; profit = objective_value(m), revenue, wear = wear_s + wear_r, electricity = elec,
            served, demand, served_share = served / demand, empty_km,
            per_car = shadow_price(m[:fleet]), slots, duals,
            solve_time = solve_time(m))
end

# Check: the number of cars in the system is the same in every slot
# (proposition "fleet size is constant" in docs/model.html).
function fleet_by_slot(inst::Instance, v)
    (; T, L, zones, tau) = inst
    F = zeros(T)
    for t in 1:T
        F[t] = sum(value(v.out[(o, t, b)]) for o in zones for b in 1:L)
        for (vars, idx) in ((v.s, v.S_idx), (v.r, v.R_idx))
            for (o, d, t0, b) in idx
                # en route at the start of t: left before t, arrives after t
                lag = mod(t - t0, T)
                0 < lag < tau[(o, d)] && (F[t] += value(vars[(o, d, t0, b)]))
            end
        end
    end
    return F
end
