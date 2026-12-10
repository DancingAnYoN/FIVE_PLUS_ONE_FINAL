using Test
using MMIEF

const F128 = MMIEF.Grid.float_type(test_config(precision="Float128"))

# The solver is generic in the float type. Float128 must reproduce the Float64
# run to Float64 round-off (same scheme, same grid) and drive the vacuum
# residuals far below the Float64 floor.
@testset "Float128 evolution, D = 6" begin
    v=MMIEF.vacuum_rhs(dr=0.5,rmax=70.0,dimension=6,precision="Float128")
    @test v.maximum_rhs isa F128
    @test v.maximum_rhs < 1e-28
    @test abs(v.horizon_error) < 1e-28

    kw=(dimension=6,rmax=40.0,dr=0.5,cfl=0.2,tmax=2.0,pulse_r0=10.0,
        pulse_amplitude=1e-4,output_dt=0.5,snapshot_dt=1.0,observers=[20.0])
    d64=run_evolution(test_config(;kw...);verbose=false)
    d128=run_evolution(test_config(;kw...,precision="Float128");verbose=false)
    @test eltype(d128.final_state) == Float64
    @test d128.times ≈ d64.times
    @test maximum(abs.(d128.final_state .- d64.final_state)) < 1e-11
    @test maximum(abs.(d128.signals[1] .- d64.signals[1])) < 1e-15
    @test maximum(d128.ham_l2) < maximum(d64.ham_l2) + 1e-12

    @test nameof(F128) == :Float128
    @test_throws ErrorException MMIEF.Grid.check_config(test_config(precision="Float32"))
end
