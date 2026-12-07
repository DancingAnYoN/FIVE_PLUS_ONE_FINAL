using Test
using MMIEF
const INT=MMIEF.Integrators

@testset "Generic RK4 and scalar shift" begin
    function solve(n)
        u=reshape(Float64[1.0],1,1)
        f=1.0
        w=INT.RK4Workspace(u)
        rhs! = (du,x,y)->(du .= -x; -2*y)
        h=1.0/n
        for _ in 1:n
            f,_=INT.rk4_step!(u,f,h,w;rhs! = rhs!)
        end
        return abs(u[1]-exp(-1)), abs(f-exp(-2))
    end
    e1,f1=solve(10)
    e2,f2=solve(20)
    @test e1/e2 > 12
    @test f1/f2 > 12

    # Earlier `2f2 + 2f3` was parsed as 200+2000, not RK4 weights.
    u=ones(2,5)
    w=INT.RK4Workspace(u)
    static_rhs! = (du,x,shift)->(fill!(du,0.0); 0.0)
    next_shift,_=INT.rk4_step!(u,0.0,0.1,w;rhs! = static_rhs!)
    @test next_shift == 0.0
    @test all(u .== 1.0)

    # Optional stage projections are called on all three intermediate stages
    # plus the accepted state; the pre-projection residual is measured first.
    calls=Ref(0)
    projection! = (x,shift)->(calls[]+=1; nothing)
    INT.rk4_step!(u,0.0,0.1,w;rhs! = static_rhs!,project! = projection!)
    @test calls[] == 4
end

@testset "RK4: periodic one-dimensional wave equation" begin
    # First-order 1D wave system p_t=q_x, q_t=p_x with p=q=sin(x+t).
    N=64
    dx=2π/N
    x=collect(0:N-1).*dx
    u=zeros(Float64,N,2)
    u[:,1].=sin.(x)
    u[:,2].=sin.(x)
    work=INT.RK4Workspace(u)
    function wave_rhs!(du, state, shift)
        @inbounds for i in 1:N
            prev2=mod1(i-2,N); prev1=mod1(i-1,N)
            next1=mod1(i+1,N); next2=mod1(i+2,N)
            du[i,1]=(state[prev2,2]-8*state[prev1,2]+
                      8*state[next1,2]-state[next2,2])/(12*dx)
            du[i,2]=(state[prev2,1]-8*state[prev1,1]+
                      8*state[next1,1]-state[next2,1])/(12*dx)
        end
        return 0.0
    end
    t=0.0; f=0.0
    while t<1-1e-12
        dt=INT.cfl_dt(dx,0.2,1.0,1-t)
        f,_=INT.rk4_step!(u,f,dt,work;rhs! = wave_rhs!)
        t+=dt
    end
    expected=sin.(x.+t)
    @test maximum(abs.(u[:,1].-expected))<1e-4
    @test maximum(abs.(u[:,2].-expected))<1e-4
    @test f==0.0
end
