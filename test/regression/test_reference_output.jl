using Test
using MMIEF
include(joinpath(@__DIR__, "make_reference.jl"))   # REFERENCE_CONFIG

# Compare a short run, in which the pulse reaches the horizon, all three
# observers and the outer boundary, with output stored in reference/. The
# stored numbers come from the solver before the simplification (commit
# 24b98e9); they match bit for bit on the machine that wrote them, so the
# tolerance only allows for round-off differences between platforms.
read_csv(path) = [parse.(Float64, split(line, ',')) for line in readlines(path)[2:end]]

@testset "Reference output" begin
    data = run_evolution(Config(; REFERENCE_CONFIG...); verbose=false)
    series = read_csv(joinpath(@__DIR__, "reference", "series.csv"))
    final = read_csv(joinpath(@__DIR__, "reference", "final_state.csv"))
    close(x, y) = maximum(abs.(x .- y)) <= 1e-11*maximum(abs, y)
    @test data.times == [row[1] for row in series]
    @test close(data.shifts, [row[2] for row in series])
    @test close(data.masses_out, [row[3] for row in series])
    for j in 1:3
        ref = [row[3+j] for row in series]
        @test maximum(abs, ref) > 1e-7          # the pulse reached this observer
        @test close(data.signals[j], ref)
    end
    @test data.r == [row[1] for row in final]
    for c in 1:5
        @test close(data.final_state[:, c], [row[1+c] for row in final])
    end
end
