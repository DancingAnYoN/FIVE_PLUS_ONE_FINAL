using Test
using MMIEF

@testset "Stationary Schwarzschild–Tangherlini evolution, D = $D" for D in (4, 6)
    p=test_config(dimension=D,rmax=80.0,dr=0.5,cfl=0.2,tmax=2.0,
             pulse_amplitude=0.0,output_dt=0.5,snapshot_dt=0.5)
    data=run_evolution(p;verbose=false)
    @test all(==(0.0),data.shifts)
    @test abs(data.masses_h[end]-p.M0)<1e-12
    @test maximum(abs,data.horizon_error)<1e-9
    # a is the discrete solution of the Hamiltonian ODE: static to round-off,
    # and equal to the exact Tangherlini a up to the radial RK4 error.
    r,u0=MMIEF.initial_data(p)
    MMIEF.Evolution.project_constraints!(u0,0.0,p,r)
    @test maximum(abs.(data.final_state .- u0)) < 1e-10
    @test maximum(abs.(data.final_state[:,1] .-
        [tangherlini_fields(x,p.M0,D).a for x in data.r])) < 1e-4
end

@testset "Weak coupled field short evolution, D = $D" for D in (4, 6)
    p=test_config(dimension=D,rmax=80.0,dr=0.5,cfl=0.2,tmax=4.0,
             output_dt=0.5,snapshot_dt=1.0)
    data=run_evolution(p;verbose=false)
    @test all(isfinite,data.final_state)
    @test data.masses_h[end] >= p.M0-1e-10
    @test data.masses_h[end] < p.M0+0.01
    @test abs(data.horizon_error[end])<1e-8
    @test all(length(y)==length(data.times) for y in data.signals)
    @test maximum(abs,data.final_state[:,5])>0
end

@testset "Vacuum RHS and short scalar test, D = $D" for D in (4, 6)
    v=MMIEF.vacuum_rhs(dr=0.5,rmax=70.0,dimension=D)
    @test v.maximum_rhs < 1e-11
    @test v.fdot == 0.0
    @test abs(v.horizon_error) < 1e-11

    vac=test_config(dimension=D,rmax=70.0,dr=0.5,cfl=0.1,tmax=0.25,
        pulse_amplitude=0.0,output_dt=0.125,snapshot_dt=0.125,
        ko_strength=0.025)
    data=run_evolution(vac;verbose=false)
    @test length(data.times)>=2
    @test maximum(abs.(data.shifts)) < 1e-11
    @test maximum(abs.(data.masses_h .- vac.M0)) < 1e-11
    @test maximum(abs.(data.horizon_error)) < 1e-10
    @test all(isfinite, data.final_state)

    pulse=test_config(dimension=D,rmax=70.0,dr=0.5,cfl=0.1,tmax=0.25,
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

@testset "5+1 accretion: horizon locking and mass budget" begin
    # A strong-ish ingoing pulse close to the hole, so it is absorbed within tmax.
    # The apparent horizon stays on r_h (aJB = 1) and f grows monotonically.
    p=test_config(dimension=6,rmax=60.0,dr=0.25,cfl=0.2,tmax=30.0,
             pulse_amplitude=2e-3,pulse_r0=12.0,pulse_sigma=1.5,
             cutoff_start=5.0,cutoff_end=7.0,observers=[20.0],
             output_dt=0.5,snapshot_dt=5.0)
    data=run_evolution(p;verbose=false)
    @test all(isfinite,data.final_state)
    @test maximum(abs,data.horizon_error) < 1e-9
    @test all(diff(data.shifts) .>= -1e-14)
    @test data.shifts[end] > 0
    @test maximum(data.ham_l2) < 1e-3
end

@testset "5+1 Hamiltonian residual converges with dr" begin
    # The independently differenced Hamiltonian residual must fall by about
    # about 2^4 when dr is halved (fourth-order stencils; the first and last
    # mass-integration intervals are second order), so require a factor > 5.
    res=Float64[]
    for dr in (0.5, 0.25)
        p=test_config(dimension=6,rmax=60.0,dr=dr,cfl=0.2,tmax=10.0,
                 pulse_amplitude=1e-3,pulse_r0=14.0,pulse_sigma=2.0,
                 observers=[20.0],output_dt=0.5,snapshot_dt=5.0)
        data=run_evolution(p;verbose=false)
        push!(res,data.ham_l2[end])
    end
    @test res[1]/res[2] > 5
end
