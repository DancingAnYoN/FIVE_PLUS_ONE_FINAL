using Test
using MMIEF

@testset "Stationary Schwarzschild evolution" begin
    p=Config(rmax=80.0,dr=0.5,cfl=0.2,tmax=2.0,
             pulse_amplitude=0.0,output_dt=0.5,snapshot_dt=0.5)
    data=run_evolution(p;verbose=false)
    @test all(==(0.0),data.shifts)
    @test abs(data.masses_h[end]-p.M0)<1e-12
    @test maximum(abs,data.horizon_error)<1e-9
    @test maximum(abs.(data.final_state[:,1] .-
        [schwarzschild_fields(r,p.M0).a for r in data.r])) < 1e-8
end

@testset "Weak coupled field short evolution" begin
    p=Config(rmax=80.0,dr=0.5,cfl=0.2,tmax=4.0,
             output_dt=0.5,snapshot_dt=1.0)
    data=run_evolution(p;verbose=false)
    @test all(isfinite,data.final_state)
    @test data.masses_h[end] >= p.M0-1e-10
    @test data.masses_h[end] < p.M0+0.01
    @test abs(data.horizon_error[end])<1e-8
    @test all(length(y)==length(data.times) for y in data.signals)
    @test maximum(abs,data.final_state[:,5])>0
end

@testset "Vacuum RHS and short scalar test" begin
    v=MMIEF.vacuum_rhs(dr=0.5,rmax=70.0)
    @test v.maximum_rhs < 1e-11
    @test v.fdot == 0.0
    @test abs(v.horizon_error) < 1e-11

    vac=MMIEF.Config(rmax=70.0,dr=0.5,cfl=0.1,tmax=0.25,
        pulse_amplitude=0.0,output_dt=0.125,snapshot_dt=0.125,
        ko_strength=0.025)
    data=run_evolution(vac;verbose=false)
    @test length(data.times)>=2
    @test maximum(abs.(data.shifts)) < 1e-11
    @test maximum(abs.(data.masses_h .- vac.M0)) < 1e-11
    @test maximum(abs.(data.horizon_error)) < 1e-10
    @test maximum(abs.(data.masses_out .- vac.M0)) < 1e-7
    @test all(isfinite, data.final_state)

    pulse=MMIEF.Config(rmax=70.0,dr=0.5,cfl=0.1,tmax=0.25,
        pulse_amplitude=1e-5,output_dt=0.125,snapshot_dt=0.125,
        ko_strength=0.025)
    d=run_evolution(pulse;verbose=false)
    @test all(isfinite,d.final_state)
    @test all(isfinite,d.ham_l2)
    @test maximum(abs.(d.horizon_error)) < 1e-10
    @test maximum(d.ham_l2) < 1e-2
    @test d.masses_h[end] >= pulse.M0-1e-10
    @test !isempty(d.frame_times)
end
