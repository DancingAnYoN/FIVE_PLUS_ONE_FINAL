using Test
using MMIEF
const FD=MMIEF.FiniteDifferences

@testset "Grid and finite differences" begin
    p=test_config(rmax=80.0,dr=0.25,tmax=1.0)
    r=MMIEF.Grid.radial_grid(p)
    @test r[1] == 2*p.M0
    @test r[end] ≈ p.rmax
    @test all(isapprox.(diff(r),p.dr;atol=1e-14))
    @test_throws ErrorException MMIEF.Grid.radial_grid(test_config(dr=-0.1))
    # (rmax - 2)/dr = 1765.9999999999998 in floating point: the grid must
    # still end at rmax (floor used to drop the last point).
    q=test_config(rmax=2+0.35*1766,dr=0.35,tmax=1.0)
    rq=MMIEF.Grid.radial_grid(q)
    @test length(rq)==1767
    @test rq[end] ≈ q.rmax
    function derivative_error(h)
        r=collect(2.0:h:12.0)
        v=sin.(r)
        dv=similar(v)
        FD.deriv4!(dv,v,h)
        return maximum(abs.(dv[3:end-2].-cos.(r[3:end-2])))
    end
    e1=derivative_error(0.2)
    e2=derivative_error(0.1)
    @test 12 < e1/e2 < 20
    r=collect(0.0:0.1:5.0)
    v=1.0 .+ r .+ 2 .*r.^2
    dv=similar(v)
    FD.deriv4!(dv,v,0.1)
    @test maximum(abs.(dv .- (1 .+ 4 .*r))) < 1e-9
    u=fill(1.0,length(r),5)
    du=zeros(size(u))
    FD.ko6!(du,u,0.1,0.06)
    @test maximum(abs,du)<1e-12
end

@testset "KO filter at the horizon points" begin
    h=0.1
    x=[2+h*(i-1) for i in 1:20]
    du=zeros(20)
    FD.ko6_horizon!(du,(x .- 2.5).^5,h,1.0)      # exact for degree <= 5
    @test maximum(abs,du) < 1e-11
    for i in 1:3                                 # damps a single-point value
        y=zeros(20); y[i]=1; fill!(du,0)
        FD.ko6_horizon!(du,y,h,0.25)
        @test du[i] < 0
        @test all(iszero,du[4:end])
    end
    fill!(du,0); FD.ko6_horizon!(du,x.^6,h,0.0)
    @test all(iszero,du)
end
