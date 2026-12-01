# Minute-by-minute fleet simulator: whole cars, exact battery in kWh, random (Poisson) requests,
# pickup time to reach the rider, queues at the chargers.
# It evaluates two policies with exactly the same mechanics:
#
#   1. Naive rule (benchmark 1 of the interim report): simulate_rule(inst)
#      - each request gets the nearest idle car (≤ max_eta minutes away), otherwise it is lost;
#      - no repositioning: an idle car waits where it dropped off its rider;
#      - a car below 20% drives to the nearest depot and charges to 100%.
#
#   2. LP-guided policy: simulate_plan(inst, lp_plan(inst, m, v))
#      The fluid LP cannot be applied as is (it moves fractions of cars and uses mean demand).
#      It is used as a target, recomputed at every slot on the real state:
#      - trips: same dispatch as the rule (nearest idle car);
#      - repositioning: at the start of each slot, each idle car in zone o leaves for d
#        with probability r_otd / n_ot from the LP (random rounding);
#      - charging: at the start of each slot, depot k should have about c_kt cars plugged in
#        (LP target): send the most depleted idle cars, unplug the fullest ones if there are too many.
#        Same safeguard as the rule: below 20%, charging is mandatory.
#
# The day is simulated twice in a row and only the second day is measured (like the LP's cyclic day).
# Results are averaged over several fixed seeds.

using Random

Base.@kwdef struct RuleParams
    threshold::Float64 = 0.20        # mandatory charging below 20% battery
    max_eta::Float64 = 10.0          # a rider waits at most 10 min for the car to arrive
    same_zone_eta::Float64 = 3.0     # pickup time when the car is already in the zone (min)
    min_soc_after::Float64 = 0.05    # a car refuses a trip that would leave it below 5%
    seeds::Vector{Int} = [1, 2, 3, 4, 5]
    # LP-guided policy
    plan_release_soc::Float64 = 0.5  # never unplug a car below 50%
    plan_max_to_depot::Float64 = 20.0  # only send cars ≤ 20 min from the depot to charge
end

mutable struct Car
    zone::Int
    soc::Float64      # kWh
    state::Symbol     # :idle, :serving, :repo, :to_depot, :queue, :charging
    until::Int        # arrival minute of the current trip
    dest::Int
    depot::Int
end

# Poisson draw (Knuth), good enough for means of a few units
function poisson(rng, λ)
    λ <= 0 && return 0
    L, k, p = exp(-λ), 0, 1.0
    while true
        p *= rand(rng)
        p <= L && return k
        k += 1
    end
end

stoch_round(rng, x) = floor(Int, x) + (rand(rng) < x - floor(x) ? 1 : 0)

# Targets taken from an LP solution (src/model_base.jl): for each (zone, slot), repositioning
# destinations and their probabilities; for each (depot, slot), cars plugged in.
function lp_plan(inst::Instance, m, v)
    (; T, zk) = inst
    repo = Dict{NTuple{2,Int},Dict{Int,Float64}}()
    for i in v.R_idx
        x = value(v.r[i]); x < 1e-6 && continue
        (o, d, t, _) = i
        dd = get!(repo, (o, t), Dict{Int,Float64}())
        dd[d] = get(dd, d, 0.0) + x
    end
    # n_ot = cars present in zone o at the start of t (serving, leaving, waiting or charging).
    # The share repositioned to d is r_otd / n_ot: the cars the LP keeps for serving count too.
    n = Dict{NTuple{2,Int},Float64}()
    for (o, t, b) in v.W_idx
        n[(o, t)] = get(n, (o, t), 0.0) + value(v.out[(o, t, b)])
    end
    probs = Dict{NTuple{2,Int},Tuple{Vector{Int},Vector{Float64}}}()
    for ((o, t), dd) in repo
        tot = get(n, (o, t), 0.0)
        tot < 1e-9 && continue
        ds = collect(keys(dd))
        probs[(o, t)] = (ds, [dd[d] / tot for d in ds])
    end
    C = zeros(length(zk), T)
    for i in v.C_idx
        (k, t, _) = i
        C[k, t] += value(v.c[i])
    end
    return (; repo = probs, charge = C)
end

function simulate_once(inst::Instance, rp::RuleParams, seed::Int, plan)
    rng = MersenneTwister(seed)
    (; T, zones, zk, D, f, dist, tau_min, e, eta, ckm, p) = inst
    cap = inst.dE * inst.L
    q = inst.q
    slot_min = round(Int, 24 * 60 / T)
    DAY = 24 * 60
    slot(now) = div(mod(now, DAY), slot_min) + 1
    K = eachindex(zk)
    n_plugs = [min(Int(floor(inst.M[k])), Int(floor(inst.P[k] / q + 1e-9))) for k in K]

    # Requests for both days, sorted by minute
    reqs = Tuple{Int,Int,Int,Float64}[]          # (minute, o, d, fare)
    for day in 0:1, ((o, d, t), λ) in D
        for _ in 1:poisson(rng, λ)
            push!(reqs, (day * DAY + (t - 1) * slot_min + rand(rng, 0:slot_min-1), o, d, f[(o, d, t)]))
        end
    end
    sort!(reqs; by = first)

    # Cars placed according to demand at the start, battery between 30 and 100%
    wz = Dict(z => 0.0 for z in zones)
    for ((o, _, _), λ) in D
        wz[o] += λ
    end
    cum = cumsum([wz[z] for z in zones]); cum ./= cum[end]
    cars = [Car(zones[searchsortedfirst(cum, rand(rng))], cap * (0.3 + 0.7rand(rng)), :idle, 0, 0, 0)
            for _ in 1:round(Int, inst.N)]

    queue = [Int[] for _ in K]
    charging = [Int[] for _ in K]

    S = (; demand = zeros(T), served = zeros(T), energy = zeros(T),
           serving = zeros(T), repo = zeros(T), charging = zeros(T), waiting = zeros(T), queue = zeros(T))
    revenue = 0.0; km_trip = 0.0; km_empty = 0.0; elec = 0.0
    measured(now) = now >= DAY

    nearest_depot(z) = argmin(k -> tau_min[(z, zk[k])], collect(K))
    function send_to_depot!(c, k, now)
        km = dist[(c.zone, zk[k])]
        c.soc -= e * km
        measured(now) && (km_empty += km)
        c.state, c.depot, c.dest = :to_depot, k, zk[k]
        c.until = now + max(1, round(Int, tau_min[(c.zone, zk[k])]))
    end

    ri = 1
    soc_start = 0.0
    for now in 0:2DAY-1
        t = slot(now)
        now == DAY && (soc_start = sum(c.soc for c in cars))
        # 1. Trips that end now
        for (i, c) in enumerate(cars)
            (c.state === :serving || c.state === :to_depot || c.state === :repo) && c.until <= now || continue
            c.zone = c.dest
            if c.state === :to_depot
                c.state = :queue
                push!(queue[c.depot], i)
            elseif c.soc < rp.threshold * cap
                send_to_depot!(c, nearest_depot(c.zone), now)
            else
                c.state = :idle
            end
        end

        # 2. LP targets, at the start of each slot
        if plan !== nothing && mod(now, slot_min) == 0
            for k in K
                target = stoch_round(rng, plan.charge[k, t])
                # too many cars plugged in: unplug the fullest ones (above 50%)
                if length(charging[k]) > target
                    sort!(charging[k]; by = i -> -cars[i].soc)
                    while length(charging[k]) > target && cars[charging[k][1]].soc >= rp.plan_release_soc * cap
                        i = popfirst!(charging[k]); cars[i].state = :idle; cars[i].zone = zk[k]
                    end
                end
                # too few: send the most depleted idle cars that are close enough
                active = length(charging[k]) + length(queue[k]) +
                         count(c -> c.state === :to_depot && c.depot == k, cars)
                if active < target
                    cand = [i for (i, c) in enumerate(cars) if c.state === :idle && c.soc < 0.9cap &&
                            tau_min[(c.zone, zk[k])] <= rp.plan_max_to_depot]
                    sort!(cand; by = i -> cars[i].soc)
                    for i in cand[1:min(end, target - active)]
                        send_to_depot!(cars[i], k, now)
                    end
                end
            end
            # repositioning: each idle car follows the LP proportions for its zone
            for c in cars
                c.state === :idle || continue
                pr = get(plan.repo, (c.zone, t), nothing)
                pr === nothing && continue
                (ds, ps) = pr
                u = rand(rng); acc = 0.0; d = 0
                for j in eachindex(ds)
                    acc += ps[j]
                    if u < acc
                        d = ds[j]; break
                    end
                end
                d == 0 && continue
                km = dist[(c.zone, d)]
                c.soc - e * km < rp.threshold * cap && continue
                c.soc -= e * km
                measured(now) && (km_empty += km)
                c.state, c.dest = :repo, d
                c.until = now + max(1, round(Int, tau_min[(c.zone, d)]))
            end
        end

        # 3. Charging: plug in queued cars, each charger adds q/60 kWh per minute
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
                    S.energy[t] += add / eta
                    elec += p[t] * add / eta
                end
                c.soc >= cap - 1e-9 && push!(done, i)
            end
            for i in done
                cars[i].state = :idle; cars[i].zone = zk[k]
            end
            filter!(i -> !(i in done), charging[k])
        end

        # 4. Requests of this minute: nearest idle car
        while ri <= length(reqs) && reqs[ri][1] == now
            (_, o, d, fare) = reqs[ri]; ri += 1
            measured(now) && (S.demand[t] += 1)
            best, best_eta = 0, Inf
            for (i, c) in enumerate(cars)
                c.state === :idle || continue
                eta_i = c.zone == o ? rp.same_zone_eta : tau_min[(c.zone, o)]
                eta_i <= rp.max_eta || continue
                approach = c.zone == o ? 0.0 : dist[(c.zone, o)]
                c.soc - e * (approach + dist[(o, d)]) >= rp.min_soc_after * cap || continue
                if eta_i < best_eta || (eta_i == best_eta && c.soc > cars[best].soc)
                    best, best_eta = i, eta_i
                end
            end
            best == 0 && continue                       # lost trip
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

        # 5. Fleet snapshot (average over the minutes of the slot)
        if measured(now)
            for c in cars
                st = c.state
                (st === :serving) && (S.serving[t] += 1 / slot_min)
                (st === :repo || st === :to_depot) && (S.repo[t] += 1 / slot_min)
                (st === :charging) && (S.charging[t] += 1 / slot_min)
                (st === :queue) && (S.queue[t] += 1 / slot_min)
                (st === :idle) && (S.waiting[t] += 1 / slot_min)
            end
        end
    end
    wear = ckm * (km_trip + km_empty)
    # Energy balance: over one day, batteries do not necessarily end at the morning level.
    # A policy that ends lower has "borrowed" energy: bill it at the average price
    # (and refund it the other way), as the LP's cyclic day requires.
    delta_kwh = soc_start - sum(c.soc for c in cars)
    elec_adj = delta_kwh / eta * (sum(p) / T)
    return (; slots = S, revenue, wear, electricity = elec + elec_adj, elec_paid = elec, delta_kwh,
            profit = revenue - wear - elec - elec_adj,
            served = sum(S.served), demand = sum(S.demand), empty_km = km_empty)
end

function average_runs(runs, seeds)
    n = length(runs)
    avg(f) = sum(f(r) for r in runs) / n
    slots = map(k -> avg(r -> getfield(r.slots, k)), (; (k => k for k in keys(runs[1].slots))...))
    served, demand = avg(r -> r.served), avg(r -> r.demand)
    mp = avg(r -> r.profit)
    return (; slots, profit = mp, revenue = avg(r -> r.revenue), wear = avg(r -> r.wear),
            electricity = avg(r -> r.electricity), elec_paid = avg(r -> r.elec_paid), delta_kwh = avg(r -> r.delta_kwh),
            served, demand, served_share = served / demand,
            empty_km = avg(r -> r.empty_km),
            profit_sd = sqrt(sum((r.profit - mp)^2 for r in runs) / max(n - 1, 1)), seeds)
end

simulate_rule(inst::Instance, rp::RuleParams = RuleParams()) =
    average_runs([simulate_once(inst, rp, s, nothing) for s in rp.seeds], rp.seeds)

simulate_plan(inst::Instance, plan, rp::RuleParams = RuleParams()) =
    average_runs([simulate_once(inst, rp, s, plan) for s in rp.seeds], rp.seeds)
