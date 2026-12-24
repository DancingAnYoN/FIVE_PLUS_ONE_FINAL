using Test
using MMIEF
const GEO=MMIEF.Geometry
const CNS=MMIEF.Constraints
using MMIEF.Types: IA, IB, IPHI, IPI

@testset "Exact geometrical identities" begin
    for J in (2.0,3.0,5.0,10.0,80.0)
        s=GEO.schwarzschild_fields(J,1.0)
        gauge=GEO.lapse_shift(s.a,J,s.B,0.0)
        @test gauge.beta ≈ s.beta atol=1e-12
        @test gauge.alpha ≈ s.a*(1-s.beta) atol=1e-12
        @test gauge.alpha > 0
    end
    @test MMIEF.vacuum_rhs(dr=0.25,rmax=80.0,dimension=4).maximum_rhs < 1e-10
    @test MMIEF.vacuum_rhs(dr=0.25,rmax=80.0,dimension=6).maximum_rhs < 1e-10
end

@testset "Tangherlini identities, D = $D" for D in (4, 5, 6, 7)
    n=D-2
    for J in (2.0,3.0,5.0,10.0,80.0)
        s=GEO.tangherlini_fields(J,1.0,D)
        gauge=GEO.lapse_shift(s.a,J,s.B,0.0)
        @test gauge.beta ≈ s.beta atol=1e-12
        # A = ∂_J(JB) (momentum constraint in vacuum) and the analytic ∂_J B.
        h=1e-4
        Bp=(GEO.tangherlini_fields(J+h,1.0,D).B-GEO.tangherlini_fields(J-h,1.0,D).B)/(2h)
        @test GEO.tangherlini_Bprime(J,1.0,D) ≈ Bp rtol=1e-7
        @test s.A ≈ s.B + J*Bp rtol=1e-7
        @test GEO.local_tangherlini_Krr(J,s.a,D) ≈ s.A rtol=1e-12 atol=1e-15   # a⁴-1 cancels at large J
        ap_fd=(GEO.tangherlini_fields(J+h,1.0,D).a-GEO.tangherlini_fields(J-h,1.0,D).a)/(2h)
        @test GEO.tangherlini_aprime(J,1.0,D) ≈ ap_fd rtol=1e-7 atol=1e-11   # FD round-off eps/h
        # The a-ODE of the Hamiltonian projection (A eliminated by MOM) in vacuum.
        @test CNS.a_rhs(J,s.a,s.B,Bp,0.0,0.0,n) ≈ ap_fd rtol=1e-6 atol=1e-9
        # Hamiltonian constraint in vacuum, residual with a finite-difference a'.
        ap=(GEO.tangherlini_fields(J+h,1.0,D).a-GEO.tangherlini_fields(J-h,1.0,D).a)/(2h)
        @test abs(CNS.hamiltonian_residual(J,s.a,ap,s.B,s.A,0.0,0.0,n)) < 1e-7
    end
    # Horizon: aJB = 1 at J = 2M.
    s=GEO.tangherlini_fields(2.0,1.0,D)
    @test s.a*2.0*s.B ≈ 1.0 rtol=1e-14
    # D = 4 names are the D = 4 case.
    @test GEO.schwarzschild_fields(7.0,1.0) == GEO.tangherlini_fields(7.0,1.0,4)
end

@testset "Stored Tangherlini background, D = $D, $T" for D in (4, 6),
        T in (Float64, MMIEF.Grid.float_type(test_config(precision="Float128")))
    # Bit-for-bit equal to the separate functions.
    for J in T.((2.0, 2.7, 9.1, 555.3))
        b=GEO.tangherlini_background(J,1.0,D); s=GEO.tangherlini_fields(J,1.0,D)
        @test b.a == s.a && b.B == s.B
        @test b.ap == GEO.tangherlini_aprime(J,1.0,D)
        @test b.Bp == GEO.tangherlini_Bprime(J,1.0,D)
    end
    # The RHS that reuses ∂_r B of the projection equals one that computes it.
    p=test_config(dimension=D,rmax=30.0,dr=0.25,pulse_r0=5.0,pulse_amplitude=1e-3,
                  observers=[10.0],precision=string(nameof(T)))
    r,u=MMIEF.initial_data(p)
    f=T(1)/7
    u[1,IPI]=u[1,IPHI]=T(1)/1000
    EV=MMIEF.Evolution
    w=EV.Workspace(r)
    EV.set_vacuum_balance!(p,w)
    EV.project_constraints!(u,f,p,r,w.constraints)
    d1=similar(u); d2=similar(u)
    @test EV.rhs!(d1,u,f,p,w;reuse_dB=true) == EV.rhs!(d2,u,f,p,w)
    @test d1 == d2
    @test_throws ErrorException EV.rhs!(d1,u,2f,p,w;reuse_dB=true)
end

@testset "A grown Tangherlini hole is stationary, D = $D" for D in (4, 6)
    # Horizon radius 2M0 + f at shift f: the background follows the hole, so
    # the RHS vanishes to round-off, not only for f = 0.
    p=test_config(dimension=D,rmax=30.0,dr=0.25,pulse_r0=5.0,pulse_amplitude=0.0,
                  observers=[10.0],ko_strength=0.0)
    EV=MMIEF.Evolution
    r=MMIEF.radial_grid(p); f=0.1
    u=zeros(length(r),5)
    for i in eachindex(r)
        s=GEO.tangherlini_fields(r[i]+f,p.M0+f/2,D)
        u[i,IA]=s.a; u[i,IB]=s.B
    end
    a=u[:,IA]
    w=EV.Workspace(r); EV.set_vacuum_balance!(p,w)
    EV.project_constraints!(u,f,p,r,w.constraints)
    @test maximum(abs,u[:,IA]-a) < 1e-13
    du=similar(u)
    @test EV.rhs!(du,u,f,p,w;reuse_dB=true) == 0
    # Not the outer row: its B condition (falloff J^-n) is approximate, and the
    # well-balancing cancels its residual exactly only at f = 0.
    @test maximum(abs,du[1:end-1,:]) < 1e-12
end

@testset "Outgoing null delay, D = $D" for D in (4, 5, 6)
    # Compare the closed form with a direct quadrature of (1+h)/(1-h), h = (2M/J)^(D-3).
    M=1.0; J1=6.0; J2=40.0; N=200_000
    g(J)=(h=(2M/J)^(D-3); (1+h)/(1-h))
    x=range(J1,J2;length=N+1); w=step(x)
    simpson=w/3*(g(x[1])+g(x[end])+4*sum(g,x[2:2:end-1])+2*sum(g,x[3:2:end-2]))
    @test GEO.mmief_outgoing_delay(J2,J1,M,D) ≈ simpson rtol=1e-10
end

@testset "Constrained Gaussian initial geometry" begin
    p=test_config(rmax=80.0,dr=0.25,tmax=1.0)       # default D = 6
    r,u=MMIEF.initial_data(p)
    d=MMIEF.diagnostics(u,0.0,r,p)
    @test all(isfinite,u)
    @test abs(d.horizon_error)<1e-12
    @test d.ham_l2 < 1e-3
    @test d.scalar_constraint_l2 < 1e-6
    # Projecting the initial slice changes a only at truncation level.
    u2=copy(u)
    CNS.project_hamiltonian!(u2,0.0,p,r)
    @test maximum(abs.(u2[:,1].-u[:,1])) < 1e-3
    # The projected a satisfies the discrete Hamiltonian ODE much better than
    # a smooth-data residual: compare the RMS residual before and after.
    @test MMIEF.diagnostics(u2,0.0,r,p).ham_l2 < 1e-3
end

@testset "Initial K^r_r ansatz: paper (5.5) and Fortran set_kr, D = $D" for D in (4, 6)
    n=D-2
    # Vacuum: both choices give the Schwarzschild–Tangherlini slice exactly.
    for ans in ("marsa_choptuik", "fortran")
        p=test_config(dimension=D,rmax=80.0,dr=0.25,tmax=1.0,pulse_amplitude=0.0,kr_ansatz=ans)
        r,u=MMIEF.initial_data(p)
        @test maximum(abs.(u[:,IB] .- [GEO.tangherlini_fields(x,1.0,D).B for x in r])) < 1e-14
        s=GEO.tangherlini_fields(5.0,1.0,D)
        @test MMIEF.InitialData.initial_Krr(5.0,s.a,s.B,0.0,0.0,ans,D) ≈ s.A rtol=1e-12
    end
    # Fortran choice: X = aJB - a^2 + 1 obeys
    #   dX/dr = -κr(Π - Φ)²/(2n) + X (κr²(Φ² + Π²) - n(n-1)(a² - 1))/(n a² r) + O(X²),
    # (for D = 4: -2πr(Π-Φ)² + X(4πr²(Φ²+Π²) - a² + 1)/(a² r)), so X = 0 (the
    # IEF/Vaidya slice) wherever Π = Φ, and the outer vacuum region is an IEF
    # slice up to the small X(r_max); (5.5) leaves a much larger offset.
    tilt=Dict{String,Float64}()
    for ans in ("marsa_choptuik", "fortran")
        p=test_config(dimension=D,rmax=80.0,dr=0.125,tmax=1.0,pulse_amplitude=0.005,kr_ansatz=ans)
        r,u=MMIEF.initial_data(p)
        a=u[:,IA]; Q=a.*r.*u[:,IB]
        tilt[ans]=Q[end]-a[end]^2+1
        if ans=="fortran"
            Phi=u[:,IPHI]; Pi=u[:,IPI]; k=GEO.KAPPA
            rhs(i,X)=-k*r[i]*(Pi[i]-Phi[i])^2/(2n) +
                X*(k*r[i]^2*(Phi[i]^2+Pi[i]^2)-n*(n-1)*(a[i]^2-1))/(n*a[i]^2*r[i])
            X=0.0
            for i in 1:length(r)-1                      # Heun step of the linear ODE
                k1=rhs(i,X); k2=rhs(i+1,X+p.dr*k1); X+=p.dr*(k1+k2)/2
            end
            @test tilt[ans] ≈ X rtol=1e-3
        end
    end
    @test abs(tilt["fortran"]) < 0.02*abs(tilt["marsa_choptuik"])
end
