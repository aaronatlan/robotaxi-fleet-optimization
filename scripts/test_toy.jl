# Tests of the base LP on the small instance (3 zones, 4 slots, 3 levels).
# Usage: julia --project scripts/test_toy.jl

include(joinpath(@__DIR__, "..", "src", "model_base.jl"))
using Test

@testset "Base LP, toy instance" begin
    inst = toy_instance()
    m, v = build_base_model(inst; silent = true)
    optimize!(m)
    res = summarize(inst, m, v)

    @test res.profit > 0
    @test res.served <= res.demand + 1e-6
    # Profit = revenue - wear - electricity
    @test isapprox(res.profit, res.revenue - res.wear - res.electricity; atol = 1e-6)

    # Conservation: the fleet is the same in every slot and does not exceed N
    F = fleet_by_slot(inst, v)
    @test maximum(F) - minimum(F) < 1e-6
    @test F[1] <= inst.N + 1e-6

    # Cyclic day: all the energy used for driving is recharged
    used = sum(inst.e * inst.dist[(o, d)] * value(v.s[i]) for (i, (o, d, _, b)) in zip(v.S_idx, v.S_idx); init = 0.0) +
           sum(b >= 2 ? inst.e * inst.dist[(o, d)] * value(v.r[i]) : 0.0 for (i, (o, d, _, b)) in zip(v.R_idx, v.R_idx); init = 0.0)
    stored = sum(inst.dE * value(v.c[i]) for i in v.C_idx; init = 0.0)
    @test isapprox(used, stored; rtol = 1e-6)

    # More cars cannot lower the profit, and the fleet dual is ≥ 0
    m2, v2 = build_base_model(toy_instance(N = 20.0); silent = true)
    optimize!(m2)
    @test objective_value(m2) >= res.profit - 1e-6
    @test res.per_car >= -1e-6

    # With the fleet short at the peak, charging should avoid the most expensive slot (t = 3)
    println("Profit ", round(res.profit, digits = 2), " | served ", round(res.served, digits = 2),
            " / ", round(res.demand, digits = 2), " | value of one more car ", round(res.per_car, digits = 2))
    println(res.slots)
end
