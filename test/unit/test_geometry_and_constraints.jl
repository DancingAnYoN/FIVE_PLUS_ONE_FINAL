using Test
using MMIEF
const GEO=MMIEF.Geometry
const CNS=MMIEF.Constraints

@testset "Exact geometrical identities" begin
    for J in (2.0,3.0,5.0,10.0,80.0)
        s=GEO.schwarzschild_fields(J,1.0)
        @test GEO.misner_sharp_mass(J,s.a,s.B) ≈ 1.0 atol=1e-12
        gauge=GEO.lapse_shift(s.a,J,s.B,0.0)
        @test gauge.beta ≈ s.beta atol=1e-12
        @test gauge.alpha ≈ s.a*(1-s.beta) atol=1e-12
        @test gauge.alpha > 0
    end
    @test MMIEF.vacuum_rhs(dr=0.25,rmax=80.0).maximum_rhs < 1e-10
end

@testset "Constrained Gaussian initial geometry" begin
    p=Config(rmax=80.0,dr=0.25,tmax=1.0)
    r,u=MMIEF.initial_data(p)
    d=MMIEF.diagnostics(u,0.0,r,p)
    @test all(isfinite,u)
    @test d.M_out >= p.M0
    @test abs(d.horizon_error)<1e-12
    @test d.ham_l2 < 1e-3
    @test d.scalar_constraint_l2 < 1e-6
    u2=copy(u)
    CNS.project_hamiltonian!(u2,0.0,p,r)
    @test maximum(abs.(u2[:,1].-u[:,1])) < 1e-3
end

@testset "Initial K^r_r ansatz: paper (5.5) and Fortran set_kr" begin
    using MMIEF.Types: IA, IB, IPHI, IPI
    # Vacuum: both choices give the Schwarzschild slice exactly.
    for ans in ("marsa_choptuik", "fortran")
        p=Config(rmax=80.0,dr=0.25,tmax=1.0,pulse_amplitude=0.0,kr_ansatz=ans)
        r,u=MMIEF.initial_data(p)
        @test maximum(abs.(u[:,IB] .- [GEO.schwarzschild_fields(x,1.0).B for x in r])) < 1e-14
        @test MMIEF.InitialData.initial_Krr(5.0,1.0,sqrt(1.4),GEO.schwarzschild_fields(5.0,1.0).B,0.0,0.0,ans) ≈
              GEO.schwarzschild_fields(5.0,1.0).A rtol=1e-13
    end
    # Fortran choice: X = aJB - a^2 + 1 obeys
    #   dX/dr = -2 pi r (Pi - Phi)^2 + X (4 pi r^2 (Phi^2 + Pi^2) - a^2 + 1)/(a^2 r) + O(X^2),
    # so X = 0 (the IEF/Vaidya slice) wherever Pi = Phi, and the outer vacuum
    # region is an IEF slice up to the small X(r_max); (5.5) leaves a much
    # larger offset (the C/J term of K^theta_theta).
    tilt=Dict{String,Float64}()
    for ans in ("marsa_choptuik", "fortran")
        p=Config(rmax=80.0,dr=0.125,tmax=1.0,pulse_amplitude=0.005,kr_ansatz=ans)
        r,u=MMIEF.initial_data(p)
        a=u[:,IA]; Q=a.*r.*u[:,IB]
        tilt[ans]=Q[end]-a[end]^2+1
        if ans=="fortran"
            Phi=u[:,IPHI]; Pi=u[:,IPI]
            rhs(i,X)=-2π*r[i]*(Pi[i]-Phi[i])^2 + X*(4π*r[i]^2*(Phi[i]^2+Pi[i]^2)-a[i]^2+1)/(a[i]^2*r[i])
            X=0.0
            for i in 1:length(r)-1                      # Heun step of the linear ODE
                k1=rhs(i,X); k2=rhs(i+1,X+p.dr*k1); X+=p.dr*(k1+k2)/2
            end
            @test tilt[ans] ≈ X rtol=1e-3
        end
    end
    @test abs(tilt["fortran"]) < 0.02*abs(tilt["marsa_choptuik"])
end
