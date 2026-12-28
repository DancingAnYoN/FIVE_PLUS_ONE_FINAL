# The MMIEF Einstein–Klein–Gordon solver: method of lines + classical RK4.
#
# Evolved: B, Φ, Π, φ (columns of u) and the horizon shift f(t).
# Solved, not evolved, at every RK4 stage:
#   a  from the Hamiltonian constraint (radial ODE for a, Constraints.jl),
#   A  from the momentum constraint (inside the RHS),
#   ḟ  from horizon locking (Geometry.fdot_horizon).
# Column a is kept in u as storage for the solved value: its RHS is zero and
# project_constraints! overwrites it. See EQUATIONS.md.
module Evolution

using Printf
using ..Types: Config, IA, IB, IPHI, IPI, IFIELD
using ..Grid: radial_grid, float_type
using ..FiniteDifferences: deriv4!, ko6!, ko6_horizon!
using ..Geometry: tangherlini_fields, fdot_horizon, nsph
using ..Constraints: ConstraintWorkspace, update_dB!, integrate_a!, reconstruct_A!
using ..ScalarField: scalar_rhs!
using ..EinsteinEquations: B_rhs!
using ..InitialData: initial_data
using ..BoundaryConditions: outer_projection!, outer_rhs!
using ..Integrators: RK4Workspace, rk4_step!, cfl_dt
using ..Observers: sample_fixed_J
using ..Diagnostics: diagnostics
using ..DataOutput: RunData, store_sample!, store_frame!

export run_evolution, project_constraints!, rhs!, Workspace, vacuum_rhs,
       write_checkpoint, read_checkpoint

# Preallocated arrays for one RHS evaluation (no allocations in the hot loop).
# A "d" prefix means ∂_r of the named quantity.
mutable struct Workspace{T<:AbstractFloat}
    r::Vector{T}          # grid coordinates
    J::Vector{T}          # areal radius r + f
    A::Vector{T}          # K^r_r from the momentum constraint
    beta::Vector{T}       # shift β
    dPhi::Vector{T}       # ∂_r Φ
    dBeta::Vector{T}      # ∂_r β
    dFFlux::Vector{T}     # ∂_r[βΦ + (1-β)Π]
    dPFlux::Vector{T}     # ∂_r[Jⁿ(βΠ + (1-β)Φ)], n = D-2
    fFlux::Vector{T}      # βΦ + (1-β)Π  (= ∂_t φ)
    pFlux::Vector{T}      # Jⁿ(βΠ + (1-β)Φ)
    vacuum_B_rhs::Vector{T}  # discrete Tangherlini ∂_t B (well-balancing)
    tmp::Vector{T}        # scratch
    constraints::ConstraintWorkspace{T}  # Tangherlini background and split ∂_r B
end

function Workspace(r::Vector{T}) where {T<:AbstractFloat}
    arrays = [zeros(T,length(r)) for _ in 1:11]
    return Workspace{T}(r, arrays..., ConstraintWorkspace{T}(length(r)))
end

"""Solve the Hamiltonian and momentum constraints at a time slice/RK4 stage.

The Hamiltonian constraint (with A eliminated through the momentum
constraint) is integrated as a radial ODE for a, starting at the exact
apparent-horizon value a_h = 1/(J_h B_h) (aJB = 1). No mass function is used. Momentum constraint
reconstructs A pointwise when RHS is evaluated. The incoming outer scalar
characteristic is iterated with the constraint solve to remove the local
boundary inconsistency present in a single pass.

This operation changes `a` and the *outermost* `Pi`, but does not change
`B`, `Phi`, `phi`, or the horizon shift `f`. It fills `c` with the background
and ∂_r B of this (B, f), which `rhs!` can then reuse.
"""
function project_constraints!(u::AbstractMatrix{T}, f::Real, p::Config, r::AbstractVector,
                              c::ConstraintWorkspace{T}=ConstraintWorkspace{T}(length(r))) where {T<:AbstractFloat}
    J_h = r[1] + f
    (isfinite(J_h) && J_h > 0 && u[1,IB] > 0) ||
        error("Invalid horizon: J_h must be positive and B_h must be positive")
    n = length(r)
    last_a = T(NaN)
    last_pi = T(NaN)
    converged = false
    tol = 2e-12*(eps(T)/eps(Float64))   # 2e-12 in Float64, scaled with eps
    # The two projections are coupled: the outer Π enters the a integration
    # (and hence a at r_max), and a at r_max enters the outer scalar condition.
    # Alternate them until the outer values stop changing. Only a on the last
    # two rows depends on the outer Π, so the sweep up to row n-2 is done once
    # and each iteration redoes the last two intervals from the stored a.
    update_dB!(c, u, f, p, r)               # B is not changed by the projection
    u[1,IA] = 1/(J_h*u[1,IB])               # horizon: aJB = 1
    integrate_a!(u, f, p, r, c, 1, n-2)
    for _ in 1:40
        integrate_a!(u, f, p, r, c, n-2, n)
        outer_projection!(u, f, p, r)
        a = u[end,IA]
        pi = u[end,IPI]
        if isfinite(last_a) &&
           abs(a-last_a) <= tol*max(one(T),abs(a)) &&
           abs(pi-last_pi) <= tol*max(one(T),abs(pi))
            # The next Hamiltonian pass changes only floating point noise.
            integrate_a!(u, f, p, r, c, n-2, n)
            converged = true
            break
        end
        last_a, last_pi = a, pi
    end
    converged || error("Outer Sommerfeld/Hamiltonian projection did not converge")
    horizon_error = u[1,IA]*J_h*u[1,IB] - 1
    abs(horizon_error) < 1e-10*(eps(T)/eps(Float64)) ||
        error("Horizon boundary value and a*J*B=1 inconsistent: $horizon_error")
    return nothing
end

"""Semi-discrete RHS for (B, Phi, Pi, phi, f); fills `du` and returns ḟ.

Column `a` has identically zero RHS; its value is freshly solved from the
Hamiltonian constraint before each evaluation. `A` is obtained from the
momentum constraint, not evolved. `f` uses horizon locking.

The subtracted stationary Schwarzschild–Tangherlini B residual is a discrete
well-balancing correction, *not* an additional field equation.

`reuse_dB = true` takes ∂_r B from `w.constraints` instead of computing it. Use
it only right after `project_constraints!(u, f, p, w.r, w.constraints)` or
`update_dB!` for the same `u` and `f`, as in the time loop.
"""
function rhs!(du::AbstractMatrix{T},u::AbstractMatrix{T},f::Real,
              p::Config,w::Workspace{T}; well_balance::Bool=true,
              reuse_dB::Bool=false) where {T}
    n = length(w.r)
    ns = nsph(p)       # sphere dimension D - 2
    @views begin
        a = u[:,IA]
        B = u[:,IB]
        Phi = u[:,IPHI]
        Pi = u[:,IPI]
        reuse_dB || update_dB!(w.constraints,u,f,p,w.r)
        w.constraints.f == f || error("rhs!: stored ∂_r B belongs to a different f")
        dB = w.constraints.dB
        deriv4!(w.dPhi,Phi,p.dr)
        fd=fdot_horizon(u,f,p)
        (isfinite(fd) && 0 <= fd < 1) ||
            error("MMIEF horizon locking failed: f_dot=$fd (requires 0 <= f_dot < 1)")
        @inbounds for i in 1:n
            Ji = w.r[i]+f
            ai = a[i]
            (isfinite(Ji) && Ji>0 && isfinite(ai) && ai>0) ||
                error("Invalid geometry at grid index $i")
            w.J[i] = Ji
        end
        # A from the momentum constraint; then shift and scalar fluxes
        # (the lapse is never formed: α/a = 1-β).
        reconstruct_A!(w.A,u,w.J,dB,ns)
        @inbounds for i in 1:n
            Ji=w.J[i]
            q=a[i]*Ji*B[i]
            den=1+q
            den>0 || error("MMIEF gauge denominator 1+aJB <=0 at index $i")
            b=(fd+q)/den
            w.beta[i]=b
            w.fFlux[i]=b*Phi[i]+(1-b)*Pi[i]
            w.pFlux[i]=Ji^ns*(b*Pi[i]+(1-b)*Phi[i])
        end
        # ∂_r β split like ∂_r B: β_T = 1 - 1/a_T², β_T' = 2a_T'/a_T³.
        c=w.constraints
        @inbounds for i in 1:n
            w.tmp[i]=w.beta[i]-(1-1/c.a[i]^2)
        end
        deriv4!(w.dBeta,w.tmp,p.dr)
        @inbounds for i in 1:n
            w.dBeta[i]+=2*c.ap[i]/c.a[i]^3
        end
        deriv4!(w.dFFlux,w.fFlux,p.dr)
        deriv4!(w.dPFlux,w.pFlux,p.dr)
        # Interior equations, KO dissipation, then the outer-boundary row.
        B_rhs!(du,u,w.J,w.A,w.beta,dB,w.dBeta,ns)
        scalar_rhs!(du,u,w.J,fd,w.dFFlux,w.dPFlux,w.fFlux,ns)
        ko6!(du,u,p.dr,p.ko_strength)
        ko6_horizon!(du[:,IPHI],Phi,p.dr,p.ko_horizon)
        ko6_horizon!(du[:,IPI],Pi,p.dr,p.ko_horizon)
        if p.phi_constraint_speed != 0
            # φ' - Φ obeys ∂_t C = v ∂_r C: it moves into the hole instead of
            # staying where the pulse left it. The outer row stays unchanged.
            deriv4!(w.tmp,u[:,IFIELD],p.dr)
            v=T(p.phi_constraint_speed)
            @inbounds for i in 1:n-1
                du[i,IFIELD]+=v*(w.tmp[i]-Phi[i])
            end
        end
        outer_rhs!(du,u,w.J,w.beta,fd,dB,w.dPhi,w.dBeta,ns)
        # `a` is *always* constrained: no independent gravitational update.
        du[:,IA] .= 0
        if well_balance
            @inbounds for i in 1:n
                du[i,IB] -= w.vacuum_B_rhs[i]
            end
        end
        return fd
    end
end

# Exact Schwarzschild–Tangherlini data (a, B) with horizon radius 2*M0 in D
# dimensions on the grid r; other columns zero.
function vacuum_state(r::AbstractVector{T}, M0::Real, D::Int) where {T}
    u=zeros(T,length(r),5)
    for i in eachindex(r)
        s=tangherlini_fields(r[i],M0,D)
        u[i,IA]=s.a
        u[i,IB]=s.B
    end
    return u
end

"""Construct and cancel the stationary vacuum discrete B residual."""
function set_vacuum_balance!(p::Config,w::Workspace)
    u=vacuum_state(w.r,p.M0,p.dimension)
    du=similar(u)
    project_constraints!(u,0,p,w.r,w.constraints)
    rhs!(du,u,zero(eltype(u)),p,w;well_balance=false)
    @views w.vacuum_B_rhs .= du[:,IB]
    return nothing
end

"""
Vacuum check of the RHS: returns `(maximum_rhs, fdot, horizon_error)` for
exact Schwarzschild–Tangherlini data in `dimension` D. Well-balancing is on, so a near-zero `maximum_rhs`
checks the implementation, not the truncation error.
"""
function vacuum_rhs(;dr::Float64=0.5, rmax::Float64=70.0, dimension::Int=6,
                   precision::String="Float64")
    p=Config(dimension=dimension,dr=dr,rmax=rmax,tmax=1.0,pulse_amplitude=0.0,
             precision=precision)
    r=radial_grid(p,float_type(p))
    u=vacuum_state(r,p.M0,p.dimension)
    w=Workspace(r)
    set_vacuum_balance!(p,w)
    project_constraints!(u,0,p,r)
    du=similar(u)
    fd=rhs!(du,u,zero(eltype(u)),p,w)
    return (maximum_rhs=maximum(abs,du),fdot=fd,
            horizon_error=u[1,IA]*r[1]*u[1,IB]-1)
end

# One line per stored sample, "SAMPLE t,f,phi(J_1),...,phi(r_1),...", flushed at
# once, so a run that is killed (e.g. by a CI time limit) keeps its waveform
# up to that time in the log.
function stream_sample(io::IO,data)
    vals=[data.times[end]; data.shifts[end];
          [s[end] for s in data.signals]; [s[end] for s in data.signals_r]]
    println(io,"SAMPLE ",join((@sprintf("%.17e",v) for v in vals),","))
    flush(io)
end

# Radial profile at time t for spatial convergence tests: "PROFILE t f", then one
# "PR r,a,alpha,beta,A,B,Phi,Pi,phi" line per grid point spaced p.profile_dr up to
# p.profile_rmax. A from the momentum constraint, beta as in rhs!, alpha = a(1-beta).
function stream_profile(io::IO,t,u::AbstractMatrix{T},f,r,p::Config) where {T}
    n=length(r)
    stride=round(Int,p.profile_dr/p.dr)
    abs(stride*p.dr-p.profile_dr) < 1e-12 || error("profile_dr must be a multiple of dr")
    dB=update_dB!(ConstraintWorkspace{T}(n),u,f,p,r)
    J=r .+ f
    A=reconstruct_A!(zeros(T,n),u,J,dB,nsph(p))
    fd=fdot_horizon(u,f,p)
    println(io,"PROFILE ",@sprintf("%.17e %.17e",Float64(t),Float64(f)))
    for i in 1:stride:n
        r[i] <= p.profile_rmax+1e-12 || break
        q=u[i,IA]*J[i]*u[i,IB]
        beta=(fd+q)/(1+q)
        vals=(r[i],u[i,IA],u[i,IA]*(1-beta),beta,A[i],u[i,IB],u[i,IPHI],u[i,IPI],u[i,IFIELD])
        println(io,"PR ",join((@sprintf("%.17e",Float64(v)) for v in vals),","))
    end
    flush(io)
end

# Checkpoints: the exact bits of t, f and u in the evolution's float type, as
# hex, so a resumed run continues bit-for-bit (the RK4 step keeps no state
# between steps, and the vacuum balance is recomputed identically).
uint_of(::Type{Float64}) = UInt64
uint_of(::Type{T}) where {T} = sizeof(T) == 16 ? UInt128 : error("no checkpoint format for $T")
hexbits(x::T) where {T} = string(reinterpret(uint_of(T), x); base=16)
unhex(::Type{T}, s::AbstractString) where {T} = reinterpret(T, parse(uint_of(T), s; base=16))

# First output time after t0 on the grid dt, 2dt, ... (dt at t0 = 0).
next_output_time(t0::Float64,dt::Float64) = dt*(floor((t0+1e-10)/dt)+1)

"""
    write_checkpoint(path, p, t, f, u, step)

Write the state of a run at time `t` so that `run_evolution(p; resume=path)`
continues it exactly.
"""
function write_checkpoint(path::AbstractString, p::Config, t, f, u::AbstractMatrix, step::Int)
    mkpath(dirname(abspath(path)))
    tmp = path*".part"
    open(tmp, "w") do io
        println(io, "MMIEF checkpoint v1")
        println(io, "precision=", p.precision, " N=", size(u,1), " dimension=", p.dimension,
                " dr=", p.dr, " rmax=", p.rmax, " M0=", p.M0)
        println(io, hexbits(t), " ", hexbits(f), " ", step)
        for i in axes(u,1)
            println(io, join((hexbits(u[i,k]) for k in axes(u,2)), " "))
        end
    end
    mv(tmp, path; force=true)
    return path
end

"""
    read_checkpoint(path, p) -> (t, f, u, step)

Read a checkpoint written by `write_checkpoint`; errors if it was written for a
different grid, dimension or precision than `p`.
"""
function read_checkpoint(path::AbstractString, p::Config)
    T = float_type(p)
    lines = readlines(path)
    lines[1] == "MMIEF checkpoint v1" || error("$path is not an MMIEF checkpoint")
    N = round(Int, (p.rmax - 2*p.M0)/p.dr) + 1
    expect = string("precision=", p.precision, " N=", N, " dimension=", p.dimension,
                    " dr=", p.dr, " rmax=", p.rmax, " M0=", p.M0)
    lines[2] == expect || error("Checkpoint $path was written for \"$(lines[2])\", " *
                                "this run is \"$expect\"")
    head = split(lines[3])
    t, f, step = unhex(T, head[1]), unhex(T, head[2]), parse(Int, head[3])
    length(lines) == 3 + N || error("Checkpoint $path is truncated")
    u = Matrix{T}(undef, N, 5)
    for i in 1:N
        u[i,:] .= unhex.(T, split(lines[3+i]))
    end
    return t, f, u, step
end

"""Evolve the D-dimensional (default 5+1) Einstein--Klein--Gordon MMIEF system from `initial_data(p)`
to `p.tmax`.

The freely advanced radial fields are B, Phi, Pi, phi; the scalar ODE is f.
The `a` column is reconstructed on each of four RK4 stages. `A` is obtained
from the momentum constraint at RHS evaluation.

Returns a `RunData`; save it with `save_run`. With `stream = io`, every stored
sample is also written to `io` as it is taken (see `stream_sample`).

Long runs: with `wall_limit` (seconds) and `checkpoint = path`, the run stops
after `wall_limit` seconds of wall-clock time, writes its state to `path`
(`write_checkpoint`) and returns the data so far. `resume = path` continues
such a run from its checkpoint; the returned data then start at that time.
"""
function run_evolution(p::Config;verbose::Bool=true,stream::Union{Nothing,IO}=nothing,
                       wall_limit::Real=Inf,checkpoint::Union{Nothing,AbstractString}=nothing,
                       resume::Union{Nothing,AbstractString}=nothing)
    wall_start=time()
    isfinite(wall_limit) && checkpoint === nothing &&
        error("wall_limit needs a checkpoint path")
    T=float_type(p)
    r=radial_grid(p,T)       # assigned once: captured by the closures below
    if resume === nothing
        r_id,u=initial_data(p,T)
        r_id == r || error("initial_data grid differs from radial_grid")
        f=zero(T)
        project_constraints!(u,f,p,r)
        t=zero(T); step=0
    else
        t,f,u,step=read_checkpoint(resume,p)
        verbose && @printf("Resuming from %s at t/M0=%.6f (step %d)\n",
                           resume,Float64(t/p.M0),step)
    end
    w=Workspace(r)
    set_vacuum_balance!(p,w)
    rk=RK4Workspace(u)
    # Every RHS call follows a projection of the same (u, f), so it reuses that
    # ∂_r B. The first one does not (the vacuum balance used w): fill it here.
    update_dB!(w.constraints,u,f,p,r)
    eval_rhs! = (du,x,shift)->rhs!(du,x,shift,p,w;reuse_dB=true)
    # Includes the outer scalar boundary condition (outer_projection!).
    project! = (x,shift)->project_constraints!(x,shift,p,r,w.constraints)
    prior_residual = (x,shift)->x[1,IA]*(r[1]+shift)*x[1,IB]-1
    diag0=diagnostics(u,f,r,p)
    data=RunData(p,Float64.(r),Float64.(u))
    store_sample!(data,t,u,f;r=r)
    store_frame!(data,t,u,f)
    if verbose
        @printf("MMIEF (D=%d, %s): N=%d dr=%g tmax=%g | H_L2=%.3e\n",
                p.dimension,string(T),length(r),p.dr,p.tmax,Float64(diag0.ham_l2))
    end
    # Next output times, as in an uninterrupted run (k-th multiple after t).
    t0=Float64(t)
    next_sample=next_output_time(t0,p.output_dt)
    next_frame=next_output_time(t0,p.snapshot_dt)
    next_report=next_output_time(t0,25*p.M0)
    next_profile = p.profile_dt > 0 ? next_output_time(t0,p.profile_dt) : Inf
    if p.profile_dt > 0 && stream !== nothing && resume === nothing
        stream_profile(stream,t,u,f,r,p)
    end
    while t < p.tmax-1e-12
        # Time step from the largest coordinate speed: scalar speeds -1 and
        # 1-2β, plus the shift β that advects B.
        fd=fdot_horizon(u,f,p)
        vmax=one(T)
        @inbounds for i in eachindex(r)
            q=u[i,IA]*(r[i]+f)*u[i,IB]
            den=1+q
            den>0 || error("Gauge denominator failed while computing CFL")
            beta=(fd+q)/den
            vmax=max(vmax,abs(1-2*beta),abs(beta))
        end
        if p.fixed_dt
            # Constant step cfl*dr; stop if the largest speed makes it unsafe.
            vmax*p.cfl <= 0.5 || error("fixed_dt: cfl*vmax = $(vmax*p.cfl) > 0.5 at t = $t")
            dt=cfl_dt(T(p.dr),T(p.cfl),one(T),T(p.tmax)-t)
        else
            dt=cfl_dt(T(p.dr),T(p.cfl),vmax,T(p.tmax)-t)
        end
        f,preproj=rk4_step!(u,f,dt,rk;rhs! = eval_rhs!,
                            project! = project!, preprojection=prior_residual)
        t+=dt; step+=1
        if !isfinite(f) || any(x->!isfinite(x),u)
            error("Nonfinite solution at time $t; reduce the amplitude or the Courant number")
        end
        for Jobs in p.observers
            # This interpolator fails helpfully if the observer crosses the horizon.
            if !(r[1] <= Jobs-f <= r[end])
                sample_fixed_J(u,r,f,Jobs,p;time=t)
            end
        end
        if t+1e-10>=next_sample || t>=p.tmax-1e-12
            store_sample!(data,t,u,f,preproj;r=r)
            stream === nothing || stream_sample(stream,data)
            next_sample+=p.output_dt
        end
        if t+1e-10>=next_profile
            stream === nothing || stream_profile(stream,t,u,f,r,p)
            next_profile+=p.profile_dt
        end
        if t+1e-10>=next_frame || t>=p.tmax-1e-12
            store_frame!(data,t,u,f)
            next_frame+=p.snapshot_dt
        end
        if verbose && (t+1e-10>=next_report || t>=p.tmax-1e-12)
            d=diagnostics(u,f,r,p)
            @printf("t/M0=%7.2f Mh=%1.9g f=%9.3e H_L2=%9.2e horizon=%9.2e\n",
                    Float64(t/p.M0),Float64(d.M_h),Float64(f),Float64(d.ham_l2),
                    Float64(d.horizon_error))
            next_report+=25*p.M0
            flush(stdout)
        end
        if time()-wall_start >= wall_limit && t < p.tmax-1e-12
            write_checkpoint(checkpoint,p,t,f,u,step)
            verbose && @printf("Wall-clock limit reached: checkpoint at t/M0=%.6f written to %s\n",
                               Float64(t/p.M0),checkpoint)
            break
        end
    end
    data.final_state=Float64.(u)
    return data
end

end # module Evolution
