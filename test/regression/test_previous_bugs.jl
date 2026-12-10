using Test
using MMIEF

@testset "Regression: no forbidden GLMakie core dependency" begin
    # Headless solver package does not import visualization.
    @test !isdefined(MMIEF,:GLMakie)
    @test isdefined(MMIEF,:Evolution)
    @test isdefined(MMIEF,:Integrators)
end

@testset "Regression: vacuum horizon shift" begin
    # One RK4 step of a vacuum run must leave f and the horizon mass unchanged.
    p=test_config(rmax=80.0,dr=0.5,cfl=0.2,tmax=0.1,
             pulse_amplitude=0.0,output_dt=0.1,snapshot_dt=0.1)
    data=run_evolution(p;verbose=false)
    @test data.times == [0.0, 0.1]
    @test all(==(0.0), data.shifts)
    @test all(isfinite, data.horizon_preprojection)
    @test isapprox(data.masses_h[end],p.M0;atol=1e-12)
end
