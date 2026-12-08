using Test
using MMIEF
include(joinpath(@__DIR__, "make_reference.jl"))   # REFERENCE_CONFIG

# Compare a short run, in which the pulse reaches the horizon, all three
# observers and the outer boundary, with output stored in reference/ by the
# 3+1 solver of tails_three_plus_one (branch reconstruction).
read_csv(path) = [parse.(Float64, split(line, ',')) for line in readlines(path)[2:end]]

@testset "Reference output" begin
    # The stored output comes from the 3+1 solver that projected the
    # Hamiltonian constraint through the Misner–Sharp mass. The current solver
    # integrates the constraint for a directly, a different discretisation of
    # the same equations, so in D = 4 it must agree to truncation error, not
    # round-off. The tolerances are relative to the largest reference value.
    data = run_evolution(Config(; REFERENCE_CONFIG...); verbose=false)
    series = read_csv(joinpath(@__DIR__, "reference", "series.csv"))
    final = read_csv(joinpath(@__DIR__, "reference", "final_state.csv"))
    rel(x, y) = maximum(abs.(x .- y))/maximum(abs, y)
    @test data.times == [row[1] for row in series]
    @info "D = 4 vs stored 3+1 reference (relative max differences)" f=rel(data.shifts, [row[2] for row in series]) signals=[rel(data.signals[j], [row[3+j] for row in series]) for j in 1:3] state=[rel(data.final_state[:, c], [row[1+c] for row in final]) for c in 1:5]
    @test rel(data.shifts, [row[2] for row in series]) < 1e-5
    for j in 1:3
        ref = [row[3+j] for row in series]
        @test maximum(abs, ref) > 1e-7          # the pulse reached this observer
        @test rel(data.signals[j], ref) < 1e-5
    end
    @test data.r == [row[1] for row in final]
    for c in 1:5
        @test rel(data.final_state[:, c], [row[1+c] for row in final]) < 1e-3   # Φ, Π differ by ~1.6e-4 at dr = 0.5
    end
end
