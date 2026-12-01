# Rolling horizon: the LP plans, the simulator executes with whole cars.
#
# Every 10 minutes of the simulated day:
#   1. read the real state of the fleet from the simulator (whole cars, battery in kWh, trips under way);
#   2. solve the LP over the next H slots (3 h by default) from that state, with the MEAN demand D_odt
#      as the forecast (the LP does not know the day's actual riders);
#   3. apply only the first-slot decisions, rounded to whole cars:
#      which cars charge (10 min = one level) and which reposition, and where to;
#   4. the simulator plays the 10 minutes: actual riders arrive minute by minute and are served by the
#      nearest idle car, exactly as in the naive rule (src/benchmarks.jl).
# Only fleet management (charging, repositioning) differs between the rule and the rolling horizon:
# same riders (same seeds), same dispatch, same profit formula. The gap therefore measures the value
# of optimization, with whole cars and no knowledge of the future.
#
# End of horizon: a car that ends the horizon in zone o, slot t, level b is worth V[o,t,b], the dual
# value of the flow constraint (1)-(2) of the full-day LP (src/model_base.jl). Without it, the LP would
# drain the batteries right before the end of its 3 hours.
#
# Pickup time: served trips last τ^s = ⌈(duration + pickup)/Δt⌉ (pickup = 3 min, like the rule's
# same_zone_eta); repositioning keeps τ (no rider to pick up).
#
#   include("src/model_base.jl"); include("src/benchmarks.jl"); include("src/rolling.jl")
#   inst = load_instance("data/processed", Params(N = 150.0))
#   rp = RollParams()
#   V, full = terminal_values(inst, rp; optimizer = ...)
#   res = simulate_rolling(inst, RuleParams(), rp, V; optimizer = ...)

using JuMP, Random

Base.@kwdef struct RollParams
    H::Int = 18                      # horizon length in slots (18 × 10 min = 3 h)
    pickup_min::Float64 = 3.0        # pickup time added to served trips in the LP (min)
    seeds::Vector{Int} = [1, 2, 3, 4, 5]
end

# Duration of served trips in slots, pickup time included
function serve_tau(inst::Instance, rp::RollParams)
    slot_min = 24 * 60 / inst.T
    return Dict(k => max(1, ceil(Int, (m + rp.pickup_min) / slot_min)) for (k, m) in inst.tau_min)
end

# Same instance with other durations (for the full-day LP with pickup time)
with_tau(inst::Instance, tau) = Instance(inst.zones, inst.T, inst.L, inst.dt, inst.dE, inst.q, inst.eta, inst.e,
    inst.ckm, inst.N, inst.p, inst.zk, inst.M, inst.P, inst.D, inst.f, tau, inst.dist, inst.tau_min)

# Value of a car at each node (zone, slot, level): duals of the full-day LP solved with
# pickup time. Also returns that LP (upper bound to compare against).
function terminal_values(inst::Instance, rp::RollParams; optimizer)
    inst_s = with_tau(inst, serve_tau(inst, rp))
    m, v = build_base_model(inst_s; optimizer = optimizer, silent = true)
    # Barrier without crossover (as in run_base.jl with Gurobi): ~20 s instead of ~7 min; duals are still available
    try
        set_attribute(m, "Method", 2); set_attribute(m, "Crossover", 0); set_attribute(m, "Threads", 2)
    catch
    end
    optimize!(m)
    full = summarize(inst_s, m, v)
    V = Dict(nd => shadow_price(m[:flow][nd]) for nd in v.W_idx)
    return V, full
end

# Demand by slot: t -> [(o, d), ...] with D > 0
function demand_by_slot(inst::Instance)
    Dt = Dict(t => Tuple{Int,Int}[] for t in 1:inst.T)
    for ((o, d, t), x) in inst.D
        x > 0 && push!(Dt[t], (o, d))
    end
    return Dt
end

# LP over slots t0 .. t0+H-1 from state `init`: (o, h, b) -> cars that become available in
# zone o at the start of relative slot h, at level b. Returns the slot-1 decisions.
function solve_horizon(inst::Instance, rp::RollParams, taus, V, Dt, t0::Int, init; optimizer, method = 2, threads = 1)
    (; zones, T, L, zk, D, f, dist, tau) = inst
    H = rp.H
    K = eachindex(zk)
    depots = Set(zk)
    tabs(h) = mod1(t0 + h - 1, T)
    S_idx = [(o, d, h, b) for h in 1:H for (o, d) in Dt[tabs(h)] for b in 2:L]
    R_idx = [(o, d, h, b) for o in zones for d in zones if o != d for h in 1:H for b in 1:L if b >= 2 || d in depots]
    C_idx = [(k, h, b) for k in K for h in 1:H for b in 1:L-1]
    W_idx = [(o, h, b) for o in zones for h in 1:H for b in 1:L]

    m = direct_model(optimizer())
    set_silent(m)
    # Small LP solved ~300 times per seed: barrier without crossover on a single core (~1.8 s). Measured:
    # dual simplex on 1 core ~29 s, default concurrent mode ~1.9 s but it takes every core,
    # which collapses throughput when several seeds run in parallel.
    try
        set_attribute(m, "Method", method); set_attribute(m, "Threads", threads)
        method == 2 && set_attribute(m, "Crossover", 0)
    catch
    end
    @variable(m, s[S_idx] >= 0)
    @variable(m, r[R_idx] >= 0)
    @variable(m, c[C_idx] >= 0)
    @variable(m, w[W_idx] >= 0)

    out = Dict(nd => AffExpr(0.0) for nd in W_idx)
    inn = Dict(nd => AffExpr(get(init, nd, 0.0)) for nd in W_idx)
    obj = AffExpr(0.0)
    # Arrival at (d, h', b): inside the horizon -> flow; beyond it -> terminal value V
    function arrive!(x, d, h2, b, π)
        if h2 <= H
            add_to_expression!(inn[(d, h2, b)], 1 - π, x)
            π > 0 && add_to_expression!(inn[(d, h2, b - 1)], π, x)
        else
            t2 = tabs(h2)
            val = (1 - π) * V[(d, t2, b)] + (π > 0 ? π * V[(d, t2, b - 1)] : 0.0)
            add_to_expression!(obj, val, x)
        end
    end
    for i in S_idx
        (o, d, h, b) = i
        add_to_expression!(out[(o, h, b)], s[i])
        arrive!(s[i], d, h + taus[(o, d)], b, crossing(inst, o, d, b))
        add_to_expression!(obj, f[(o, d, tabs(h))] - inst.ckm * dist[(o, d)], s[i])
    end
    for i in R_idx
        (o, d, h, b) = i
        add_to_expression!(out[(o, h, b)], r[i])
        arrive!(r[i], d, h + tau[(o, d)], b, crossing(inst, o, d, b))
        add_to_expression!(obj, -inst.ckm * dist[(o, d)], r[i])
    end
    E_coef = inst.q * inst.dt / inst.eta
    for i in C_idx
        (k, h, b) = i
        add_to_expression!(out[(zk[k], h, b)], c[i])
        arrive!(c[i], zk[k], h + 1, b + 1, 0.0)
        add_to_expression!(obj, -inst.p[tabs(h)] * E_coef, c[i])
    end
    for i in W_idx
        (o, h, b) = i
        add_to_expression!(out[(o, h, b)], w[i])
        arrive!(w[i], o, h + 1, b, 0.0)
    end
    @constraint(m, [nd in W_idx], out[nd] == inn[nd])
    sb = Dict{NTuple{3,Int},Vector{VariableRef}}()
    for (o, d, h, b) in S_idx
        push!(get!(sb, (o, d, h), VariableRef[]), s[(o, d, h, b)])
    end
    for ((o, d, h), xs) in sb
        @constraint(m, sum(xs) <= D[(o, d, tabs(h))])
    end
    for k in K, h in 1:H
        ch = sum(c[(k, h, b)] for b in 1:L-1)
        @constraint(m, ch <= inst.M[k])
        @constraint(m, inst.q * ch <= inst.P[k])
    end
    @objective(m, Max, obj)
    optimize!(m)
    termination_status(m) == MOI.OPTIMAL || error("Horizon LP not solved at slot $t0: $(termination_status(m))")
    c1 = Dict((k, b) => value(c[(k, 1, b)]) for k in K for b in 1:L-1)
    r1 = Dict((o, d, b) => value(r[(o, d, 1, b)]) for (o, d, h, b) in R_idx if h == 1)
    return c1, r1
end

# Rounding: xs (fractional) cars requested for each action, at most `cap` cars available.
# Largest remainders: take the integer part, then give the remaining cars to the largest fractions.
function int_alloc(xs::Vector{Float64}, cap::Int)
    tot = min(round(Int, sum(xs)), cap)
    y = floor.(Int, xs .+ 1e-9)
    while sum(y) > tot
        y[argmax(y)] -= 1
    end
    frac = xs .- y
    for i in sortperm(frac; rev = true)[1:max(tot - sum(y), 0)]
        y[i] += 1
    end
    return y
end

function simulate_rolling_once(inst::Instance, rule::RuleParams, rp::RollParams, V, seed::Int; optimizer, verbose = false)
    rng = MersenneTwister(seed)
    (; T, L, zones, zk, D, f, dist, tau_min, e, eta, ckm, p) = inst
    cap = inst.dE * inst.L
    q = inst.q
    slot_min = round(Int, 24 * 60 / T)
    DAY = 24 * 60
    slot(now) = div(mod(now, DAY), slot_min) + 1
    K = eachindex(zk)
    zone2k = Dict(zk[k] => k for k in K)
    n_plugs = [min(Int(floor(inst.M[k])), Int(floor(inst.P[k] / q + 1e-9))) for k in K]
    level(soc) = clamp(floor(Int, soc / inst.dE + 1e-9) + 1, 1, L)
    taus = serve_tau(inst, rp)
    Dt = demand_by_slot(inst)

    # Riders and initial cars: SAME draw as simulate_once in src/benchmarks.jl (same seed, same order)
    reqs = Tuple{Int,Int,Int,Float64}[]
    for day in 0:1, ((o, d, t), λ) in D
        for _ in 1:poisson(rng, λ)
            push!(reqs, (day * DAY + (t - 1) * slot_min + rand(rng, 0:slot_min-1), o, d, f[(o, d, t)]))
        end
    end
    sort!(reqs; by = first)
    wz = Dict(z => 0.0 for z in zones)
    for ((o, _, _), λ) in D
        wz[o] += λ
    end
    cum = cumsum([wz[z] for z in zones]); cum ./= cum[end]
    cars = [Car(zones[searchsortedfirst(cum, rand(rng))], cap * (0.3 + 0.7rand(rng)), :idle, 0, 0, 0)
            for _ in 1:round(Int, inst.N)]

    S = (; demand = zeros(T), served = zeros(T), energy = zeros(T),
           serving = zeros(T), repo = zeros(T), charging = zeros(T), waiting = zeros(T))
    revenue = 0.0; km_trip = 0.0; km_empty = 0.0; elec = 0.0
    measured(now) = now >= DAY
    lp_time = 0.0
    ri = 1
    soc_start = 0.0
    for now in 0:2DAY-1
        t = slot(now)
        now == DAY && (soc_start = sum(c.soc for c in cars))
        # 1. Trips that end now (served trips and repositioning)
        for c in cars
            (c.state === :serving || c.state === :repo) && c.until <= now || continue
            c.zone = c.dest
            c.state = :idle
        end
        # 2. Start of slot: charging sessions end, then horizon-LP decisions
        if mod(now, slot_min) == 0
            for c in cars
                c.state === :charging && (c.state = :idle)
            end
            init = Dict{NTuple{3,Int},Float64}()
            for c in cars
                if c.state === :idle
                    key = (c.zone, 1, level(c.soc))
                elseif c.until > now
                    h = div(c.until - now - 1, slot_min) + 2
                    h > rp.H && continue
                    key = (c.dest, h, level(c.soc))
                else
                    continue
                end
                init[key] = get(init, key, 0.0) + 1.0
            end
            t_lp = time()
            c1, r1 = solve_horizon(inst, rp, taus, V, Dt, t, init; optimizer = optimizer)
            lp_time += time() - t_lp
            # Apply the first slot, group by group (zone, level), in whole cars
            groups = Dict{Tuple{Int,Int},Vector{Int}}()
            for (i, c) in enumerate(cars)
                c.state === :idle && push!(get!(groups, (c.zone, level(c.soc)), Int[]), i)
            end
            plugs_used = zeros(Int, length(K))
            for ((z, b), ids) in groups
                sort!(ids; by = i -> cars[i].soc)                   # least charged first for charging
                acts = Tuple{Symbol,Int}[]; xs = Float64[]
                if haskey(zone2k, z) && b <= L - 1
                    push!(acts, (:charge, zone2k[z])); push!(xs, c1[(zone2k[z], b)])
                end
                for d in zones
                    d == z && continue
                    x = get(r1, (z, d, b), 0.0)
                    x > 1e-6 && (push!(acts, (:repo, d)); push!(xs, x))
                end
                isempty(acts) && continue
                y = int_alloc(xs, length(ids))
                lo, hi = 1, length(ids)
                for (a, n) in zip(acts, y)
                    for _ in 1:n
                        if a[1] === :charge
                            k = a[2]
                            plugs_used[k] < n_plugs[k] || break
                            c = cars[ids[lo]]; lo += 1
                            c.state = :charging; c.until = now + slot_min; plugs_used[k] += 1
                        else
                            d = a[2]
                            c = cars[ids[hi]]; hi -= 1
                            km = dist[(z, d)]
                            c.soc -= e * km
                            measured(now) && (km_empty += km)
                            c.state, c.dest = :repo, d
                            c.until = now + max(1, round(Int, tau_min[(z, d)]))
                        end
                    end
                end
            end
        end
        # 3. Charging: q/60 kWh per minute for plugged-in cars
        for c in cars
            c.state === :charging || continue
            add = min(q / 60, cap - c.soc)
            c.soc += add
            if measured(now)
                S.energy[t] += add / eta
                elec += p[t] * add / eta
            end
        end
        # 4. Riders of this minute: nearest idle car (same dispatch rule as the benchmark)
        while ri <= length(reqs) && reqs[ri][1] == now
            (_, o, d, fare) = reqs[ri]; ri += 1
            measured(now) && (S.demand[t] += 1)
            best, best_eta = 0, Inf
            for (i, c) in enumerate(cars)
                c.state === :idle || continue
                eta_i = c.zone == o ? rule.same_zone_eta : tau_min[(c.zone, o)]
                eta_i <= rule.max_eta || continue
                approach = c.zone == o ? 0.0 : dist[(c.zone, o)]
                c.soc - e * (approach + dist[(o, d)]) >= rule.min_soc_after * cap || continue
                if eta_i < best_eta || (eta_i == best_eta && c.soc > cars[best].soc)
                    best, best_eta = i, eta_i
                end
            end
            best == 0 && continue
            c = cars[best]
            approach = c.zone == o ? 0.0 : dist[(c.zone, o)]
            c.soc -= e * (approach + dist[(o, d)])
            c.state, c.dest = :serving, d
            c.until = now + round(Int, best_eta) + max(1, round(Int, tau_min[(o, d)]))
            if measured(now)
                S.served[t] += 1
                revenue += fare
                km_trip += dist[(o, d)]
                km_empty += approach
            end
        end
        # 5. Fleet snapshot
        if measured(now)
            for c in cars
                c.state === :serving  && (S.serving[t] += 1 / slot_min)
                c.state === :repo     && (S.repo[t] += 1 / slot_min)
                c.state === :charging && (S.charging[t] += 1 / slot_min)
                c.state === :idle     && (S.waiting[t] += 1 / slot_min)
            end
        end
        if verbose && mod(now, 3 * 60) == 0 && now > 0
            println("  seed $seed: $(div(now, 60)) h simulated out of 48, LP $(round(lp_time, digits=1)) s"); flush(stdout)
        end
    end
    wear = ckm * (km_trip + km_empty)
    # Energy balance (same rule as src/benchmarks.jl): energy missing from the batteries at the end of the
    # measured day is billed at the average price, extra energy is refunded.
    delta_kwh = soc_start - sum(c.soc for c in cars)
    elec_adj = delta_kwh / eta * (sum(p) / T)
    return (; slots = S, revenue, wear, electricity = elec + elec_adj, elec_paid = elec, delta_kwh,
            profit = revenue - wear - elec - elec_adj,
            served = sum(S.served), demand = sum(S.demand), empty_km = km_empty, lp_time)
end

function simulate_rolling(inst::Instance, rule::RuleParams, rp::RollParams, V; optimizer, verbose = false)
    runs = [simulate_rolling_once(inst, rule, rp, V, s; optimizer = optimizer, verbose = verbose) for s in rp.seeds]
    n = length(runs)
    avg(g) = sum(g(r) for r in runs) / n
    slots = map(k -> avg(r -> getfield(r.slots, k)), (; (k => k for k in keys(runs[1].slots))...))
    served, demand = avg(r -> r.served), avg(r -> r.demand)
    return (; slots, profit = avg(r -> r.profit), revenue = avg(r -> r.revenue), wear = avg(r -> r.wear),
            electricity = avg(r -> r.electricity), served, demand, served_share = served / demand,
            empty_km = avg(r -> r.empty_km), lp_time = avg(r -> r.lp_time),
            profit_sd = sqrt(sum((r.profit - avg(x -> x.profit))^2 for r in runs) / max(n - 1, 1)),
            seeds = rp.seeds, runs)
end

# ---------------------------------------------------------------------------
# Simulation recorded zone by zone (for the replay page, scripts/export_rolling_viz.jl)
# ---------------------------------------------------------------------------
# Same simulator for both policies, with the same riders (same seed):
#   policy = :rule    -> the naive rule, identical to simulate_once(inst, rule, seed, nothing) in src/benchmarks.jl (checked: same profit)
#   policy = :rolling -> the rolling horizon, identical to simulate_rolling_once above
# On top of the totals, records for the measured day (day 2), slot by slot:
#   idle[t][z]      idle cars in zone z at the start of the slot
#   dem, srv[t][z]  riders appearing / served, by origin zone
#   chg, que[t][k]  cars charging / queuing at depot k (average over the slot)
#   flows[t]        empty trips started during the slot: (o, d, count) (repositioning or to a depot)
#   levels[t][b]    cars per battery level at the start of the slot
function simulate_policy_once(inst::Instance, rule::RuleParams, rp::RollParams, V, seed::Int;
                              policy::Symbol = :rolling, optimizer = nothing, verbose = false)
    rng = MersenneTwister(seed)
    (; T, L, zones, zk, D, f, dist, tau_min, e, eta, ckm, p) = inst
    cap = inst.dE * inst.L
    q = inst.q
    slot_min = round(Int, 24 * 60 / T)
    DAY = 24 * 60
    slot(now) = div(mod(now, DAY), slot_min) + 1
    K = eachindex(zk)
    zone2k = Dict(zk[k] => k for k in K)
    zi = Dict(z => i for (i, z) in enumerate(zones))
    nZ = length(zones)
    n_plugs = [min(Int(floor(inst.M[k])), Int(floor(inst.P[k] / q + 1e-9))) for k in K]
    level(soc) = clamp(floor(Int, soc / inst.dE + 1e-9) + 1, 1, L)
    taus = serve_tau(inst, rp)
    Dt = demand_by_slot(inst)

    reqs = Tuple{Int,Int,Int,Float64}[]
    for day in 0:1, ((o, d, t), λ) in D
        for _ in 1:poisson(rng, λ)
            push!(reqs, (day * DAY + (t - 1) * slot_min + rand(rng, 0:slot_min-1), o, d, f[(o, d, t)]))
        end
    end
    sort!(reqs; by = first)
    wz = Dict(z => 0.0 for z in zones)
    for ((o, _, _), λ) in D
        wz[o] += λ
    end
    cum = cumsum([wz[z] for z in zones]); cum ./= cum[end]
    cars = [Car(zones[searchsortedfirst(cum, rand(rng))], cap * (0.3 + 0.7rand(rng)), :idle, 0, 0, 0)
            for _ in 1:round(Int, inst.N)]
    queue = [Int[] for _ in K]
    charging = [Int[] for _ in K]

    S = (; demand = zeros(T), served = zeros(T), energy = zeros(T), cost = zeros(T), revenue = zeros(T),
           serving = zeros(T), repo = zeros(T), charging = zeros(T), queue = zeros(T), waiting = zeros(T))
    Rz = (; idle = [zeros(Int, nZ) for _ in 1:T], dem = [zeros(Int, nZ) for _ in 1:T], srv = [zeros(Int, nZ) for _ in 1:T],
            chg = [zeros(length(K)) for _ in 1:T], que = [zeros(length(K)) for _ in 1:T],
            flows = [Dict{Tuple{Int,Int},Int}() for _ in 1:T], levels = [zeros(Int, L) for _ in 1:T])
    revenue = 0.0; km_trip = 0.0; km_empty = 0.0; elec = 0.0
    measured(now) = now >= DAY
    lp_time = 0.0
    nearest_depot(z) = argmin(k -> tau_min[(z, zk[k])], collect(K))
    flow!(now, o, d) = measured(now) && (fl = Rz.flows[slot(now)]; fl[(o, d)] = get(fl, (o, d), 0) + 1)
    ri = 1
    soc_start = 0.0
    for now in 0:2DAY-1
        t = slot(now)
        now == DAY && (soc_start = sum(c.soc for c in cars))
        # 1. Trips that end now
        for (i, c) in enumerate(cars)
            (c.state === :serving || c.state === :repo || c.state === :to_depot) && c.until <= now || continue
            c.zone = c.dest
            if policy === :rule
                if c.state === :to_depot
                    c.state = :queue
                    push!(queue[c.depot], i)
                elseif c.soc < rule.threshold * cap
                    k = nearest_depot(c.zone)
                    km = dist[(c.zone, zk[k])]
                    c.soc -= e * km
                    measured(now) && (km_empty += km)
                    flow!(now, c.zone, zk[k])
                    c.state, c.depot, c.dest = :to_depot, k, zk[k]
                    c.until = now + max(1, round(Int, tau_min[(c.zone, zk[k])]))
                else
                    c.state = :idle
                end
            else
                c.state = :idle
            end
        end
        # 2. Start of slot
        if mod(now, slot_min) == 0
            if policy === :rolling
                for c in cars
                    c.state === :charging && (c.state = :idle)
                end
            end
            if measured(now)
                for c in cars
                    c.state === :idle && (Rz.idle[t][zi[c.zone]] += 1)
                    Rz.levels[t][level(c.soc)] += 1
                end
            end
            if policy === :rolling
                init = Dict{NTuple{3,Int},Float64}()
                for c in cars
                    if c.state === :idle
                        key = (c.zone, 1, level(c.soc))
                    elseif c.until > now
                        h = div(c.until - now - 1, slot_min) + 2
                        h > rp.H && continue
                        key = (c.dest, h, level(c.soc))
                    else
                        continue
                    end
                    init[key] = get(init, key, 0.0) + 1.0
                end
                t_lp = time()
                c1, r1 = solve_horizon(inst, rp, taus, V, Dt, t, init; optimizer = optimizer)
                lp_time += time() - t_lp
                groups = Dict{Tuple{Int,Int},Vector{Int}}()
                for (i, c) in enumerate(cars)
                    c.state === :idle && push!(get!(groups, (c.zone, level(c.soc)), Int[]), i)
                end
                plugs_used = zeros(Int, length(K))
                for ((z, b), ids) in groups
                    sort!(ids; by = i -> cars[i].soc)
                    acts = Tuple{Symbol,Int}[]; xs = Float64[]
                    if haskey(zone2k, z) && b <= L - 1
                        push!(acts, (:charge, zone2k[z])); push!(xs, c1[(zone2k[z], b)])
                    end
                    for d in zones
                        d == z && continue
                        x = get(r1, (z, d, b), 0.0)
                        x > 1e-6 && (push!(acts, (:repo, d)); push!(xs, x))
                    end
                    isempty(acts) && continue
                    y = int_alloc(xs, length(ids))
                    lo, hi = 1, length(ids)
                    for (a, n) in zip(acts, y)
                        for _ in 1:n
                            if a[1] === :charge
                                k = a[2]
                                plugs_used[k] < n_plugs[k] || break
                                c = cars[ids[lo]]; lo += 1
                                c.state = :charging; c.until = now + slot_min; c.depot = k; plugs_used[k] += 1
                            else
                                d = a[2]
                                c = cars[ids[hi]]; hi -= 1
                                km = dist[(z, d)]
                                c.soc -= e * km
                                measured(now) && (km_empty += km)
                                flow!(now, z, d)
                                c.state, c.dest = :repo, d
                                c.until = now + max(1, round(Int, tau_min[(z, d)]))
                            end
                        end
                    end
                end
            end
        end
        # 3. Charging
        if policy === :rule
            for k in K
                while length(charging[k]) < n_plugs[k] && !isempty(queue[k])
                    i = popfirst!(queue[k]); cars[i].state = :charging; push!(charging[k], i)
                end
                done = Int[]
                for i in charging[k]
                    c = cars[i]
                    add = min(q / 60, cap - c.soc)
                    c.soc += add
                    if measured(now)
                        S.energy[t] += add / eta; elec += p[t] * add / eta; S.cost[t] += p[t] * add / eta
                    end
                    c.soc >= cap - 1e-9 && push!(done, i)
                end
                for i in done
                    cars[i].state = :idle; cars[i].zone = zk[k]
                end
                filter!(i -> !(i in done), charging[k])
            end
        else
            for c in cars
                c.state === :charging || continue
                add = min(q / 60, cap - c.soc)
                c.soc += add
                if measured(now)
                    S.energy[t] += add / eta; elec += p[t] * add / eta; S.cost[t] += p[t] * add / eta
                end
            end
        end
        # 4. Riders of this minute
        while ri <= length(reqs) && reqs[ri][1] == now
            (_, o, d, fare) = reqs[ri]; ri += 1
            if measured(now)
                S.demand[t] += 1; Rz.dem[t][zi[o]] += 1
            end
            best, best_eta = 0, Inf
            for (i, c) in enumerate(cars)
                c.state === :idle || continue
                eta_i = c.zone == o ? rule.same_zone_eta : tau_min[(c.zone, o)]
                eta_i <= rule.max_eta || continue
                approach = c.zone == o ? 0.0 : dist[(c.zone, o)]
                c.soc - e * (approach + dist[(o, d)]) >= rule.min_soc_after * cap || continue
                if eta_i < best_eta || (eta_i == best_eta && c.soc > cars[best].soc)
                    best, best_eta = i, eta_i
                end
            end
            best == 0 && continue
            c = cars[best]
            approach = c.zone == o ? 0.0 : dist[(c.zone, o)]
            c.soc -= e * (approach + dist[(o, d)])
            c.state, c.dest = :serving, d
            c.until = now + round(Int, best_eta) + max(1, round(Int, tau_min[(o, d)]))
            if measured(now)
                S.served[t] += 1; Rz.srv[t][zi[o]] += 1
                revenue += fare; S.revenue[t] += fare
                km_trip += dist[(o, d)]
                km_empty += approach
            end
        end
        # 5. Fleet snapshot (average over the minutes of the slot)
        if measured(now)
            for c in cars
                c.state === :serving && (S.serving[t] += 1 / slot_min)
                (c.state === :repo || c.state === :to_depot) && (S.repo[t] += 1 / slot_min)
                if c.state === :charging
                    S.charging[t] += 1 / slot_min
                    k = policy === :rule ? c.depot : c.depot
                    k > 0 && (Rz.chg[t][k] += 1 / slot_min)
                end
                if c.state === :queue
                    S.queue[t] += 1 / slot_min; Rz.que[t][c.depot] += 1 / slot_min
                end
                c.state === :idle && (S.waiting[t] += 1 / slot_min)
            end
        end
        if verbose && mod(now, 6 * 60) == 0 && now > 0
            println("  $policy seed $seed: $(div(now, 60)) h out of 48, LP $(round(lp_time, digits=1)) s"); flush(stdout)
        end
    end
    wear = ckm * (km_trip + km_empty)
    delta_kwh = soc_start - sum(c.soc for c in cars)          # energy balance, as in src/benchmarks.jl
    elec_adj = delta_kwh / eta * (sum(p) / T)
    return (; slots = S, zones = Rz, revenue, wear, electricity = elec + elec_adj, elec_paid = elec, delta_kwh,
            profit = revenue - wear - elec - elec_adj,
            served = sum(S.served), demand = sum(S.demand), empty_km = km_empty, km_trip, lp_time)
end
