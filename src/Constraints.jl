# Einstein constraints in MMIEF gauge, D = n + 2 dimensions (G_D = 1, κ = 8π,
# ∂_r J = 1); D = 6 (n = 4) is the 5+1 system of EQUATIONS.md:
#   Hamiltonian: ∂_r a = -(n-1)(a³-a)/(2J) - (a³J/2) B(2A+(n-1)B) + κJa(Φ²+Π²)/(2n)
#   Momentum:    ∂_r B = (A-B)/J + κΦΠ/(n a)
# The momentum constraint is solved algebraically for A at every RHS call;
# the Hamiltonian constraint, with A eliminated through the momentum constraint,
# is integrated as a radial ODE for a outward from the horizon. No mass
# function (Misner–Sharp or other) is used.
module Constraints
using ..Types: Config, IA, IB, IPHI, IPI
using ..Geometry: kappa, nsph, tangherlini_background
using ..FiniteDifferences: deriv4!
export ConstraintWorkspace, update_dB!, a_rhs, project_hamiltonian!, integrate_a!, reconstruct_A!, hamiltonian_residual
"""
Momentum constraint reconstruction of radial extrinsic curvature.

A = B + J ∂_r B - κJΦΠ/(n a). Because A is built from the same discrete ∂_r B
(`dB`) used elsewhere, the discrete momentum residual is zero by construction.
"""
function reconstruct_A!(A,u,J,dB,n::Int)
    c = kappa(eltype(A))/n
    @inbounds for i in eachindex(J)
        A[i] = u[i,IB] + J[i]*dB[i] -
               c*J[i]*u[i,IPHI]*u[i,IPI]/u[i,IA]
    end
    return A
end
"""
Independent Hamiltonian residual from the Einstein constraint.

Diagnostic only: `ap` is a five-point finite-difference ∂_r a, whereas the
projection below integrates the constraint with radial RK4 steps, so this
residual is not zero by construction.
"""
@inline function hamiltonian_residual(J,a,ap,B,A,Phi,Pi,n::Int)
    return ap+(n-1)*(a^3-a)/(2J)+(a^3*J/2)*B*(2*A+(n-1)*B)-kappa(typeof(a))/(2n)*J*a*(Phi^2+Pi^2)
end
"""
    ConstraintWorkspace{T}(N)

Arrays for the constraint solve on an N-point grid, filled by `update_dB!` for
one (B, f): the Tangherlini background and the split ∂_r B. J = r + f moves with
f, so the background is needed once per RK4 stage, but only once: it costs a
power, a square root and divisions per point, which are slow in Float128.
"""
mutable struct ConstraintWorkspace{T<:AbstractFloat}
    f::T             # horizon shift the arrays below were computed for
    # Tangherlini a, ∂_r a, B, ∂_r B at the grid points J_j = r_j + f ...
    a::Vector{T}
    ap::Vector{T}
    B::Vector{T}
    Bp::Vector{T}
    # ... at the midpoints J_j + h/2 ...
    a_mid::Vector{T}
    ap_mid::Vector{T}
    B_mid::Vector{T}
    Bp_mid::Vector{T}
    # ... and a, ∂_r a at the interval ends J_j + h (see `update_dB!`).
    a_end::Vector{T}
    ap_end::Vector{T}
    dB::Vector{T}    # split ∂_r B
    rB::Vector{T}    # remainder B - B_T
    rdB::Vector{T}   # remainder ∂_r B - B_T'
end
ConstraintWorkspace{T}(N::Int) where {T<:AbstractFloat} =
    ConstraintWorkspace{T}(T(NaN), (zeros(T,N) for _ in 1:13)...)

"""
    update_dB!(c, u, f, p, r) -> c.dB

Evaluate the Tangherlini background at J = r + f and ∂_r B with that part
differentiated analytically and only the remainder B - B_T by finite
differences: ∂_r B = B_T'(J) + D_r(B - B_T). In D = 6 the vacuum
B ~ (2M0)³/J⁴ is steep near the horizon and the plain fourth-order stencil is
off by ~1e-3 at dr = 0.25; the split form is exact for the vacuum part. The
Hamiltonian projection and the momentum constraint use the same ∂_r B.

The background horizon radius is that of the current hole, 2M0 + f, not 2M0.
With a fixed 2M0 the absorbed energy leaves a static remainder B - B_T ∝ f that
is steep at the horizon; its truncation error dominates the metric functions
and is not yet asymptotic (C_f ≠ 16) at dr = 0.125 to 0.03125 in D = 6.
"""
function update_dB!(c::ConstraintWorkspace{T}, u::AbstractMatrix{T}, f::Real,
                    p::Config, r::AbstractVector) where {T}
    N = length(r)
    h = T(p.dr)
    D = p.dimension
    M = p.M0 + f/2    # background horizon at J = 2M = 2M0 + f, the current horizon
    @inbounds for j in 1:N
        J = r[j]+f
        s = tangherlini_background(J, M, D)
        c.a[j], c.ap[j], c.B[j], c.Bp[j] = s.a, s.ap, s.B, s.Bp
        s = tangherlini_background(J+h/2, M, D)
        c.a_mid[j], c.ap_mid[j], c.B_mid[j], c.Bp_mid[j] = s.a, s.ap, s.B, s.Bp
    end
    # The end of interval j is the next grid point, but (r_j + f) + h and
    # r_{j+1} + f can differ in the last bit; evaluate it separately then, so
    # that `integrate_a!` gives the same bits as without stored values.
    @inbounds for j in 1:N-1
        J = r[j]+f+h
        if J == r[j+1]+f
            c.a_end[j], c.ap_end[j] = c.a[j+1], c.ap[j+1]
        else
            s = tangherlini_background(J, M, D)
            c.a_end[j], c.ap_end[j] = s.a, s.ap
        end
    end
    @inbounds for i in 1:N
        c.rB[i] = u[i,IB] - c.B[i]
    end
    deriv4!(c.dB, c.rB, p.dr)
    @inbounds for i in 1:N
        c.dB[i] += c.Bp[i]
        c.rdB[i] = c.dB[i] - c.Bp[i]    # from the rounded sum, so it matches dB
    end
    c.f = f
    return c.dB
end

"""
    a_rhs(J, a, B, dB, Phi, Pi, n) -> ∂_r a

Hamiltonian constraint (PDF Eq. 82; 5+1: Eq. 118) solved for ∂_r a, with
A = B + J∂_rB - κJΦΠ/(n a) from the momentum constraint substituted:

    ∂_r a = -(n-1)(a³-a)/(2J) - (a³J/2) B[(n+1)B + 2J ∂_rB]
            + (κ/n) a² J² B ΦΠ + (κ/(2n)) a J (Φ² + Π²).
"""
@inline function a_rhs(J::Real, a::T, B::Real, dB::Real,
                       Phi::Real, Pi::Real, n::Int) where {T<:AbstractFloat}
    kap = kappa(T)
    return -(n-1)*(a^3-a)/(2J) - (a^3*J/2)*B*((n+1)*B + 2*J*dB) +
           kap/n*a^2*J^2*B*Phi*Pi + kap/(2n)*a*J*(Phi^2+Pi^2)
end

# Fourth-order midpoint value between rows j and j+1: centred four-point
# stencil in the interior, one-sided four-point stencils on the first and last
# interval (cubic Lagrange interpolation at x = 1/2).
@inline function midpoint(y, j::Int, n::Int)
    if 2 <= j <= n-2
        return (-y[j-1] + 9*y[j] + 9*y[j+1] - y[j+2])/16
    elseif j == 1
        return (5*y[1] + 15*y[2] - 5*y[3] + y[4])/16
    end
    return (y[n-3] - 5*y[n-2] + 15*y[n-1] + 5*y[n])/16     # j = n-1
end

"""
Project the Hamiltonian constraint by integrating ∂_r a (`a_rhs`) outward from
the apparent horizon, where aJB = 1 fixes a_h = 1/(J_h B_h).

Only column `a` is overwritten; B, Φ, Π are inputs.
"""
function project_hamiltonian!(u::AbstractMatrix{T}, f::Real,
                              p::Config, r::AbstractVector) where {T}
    c = ConstraintWorkspace{T}(length(r))
    update_dB!(c, u, f, p, r)
    u[1,IA] = 1/((r[1]+f)*u[1,IB])            # horizon: aJB = 1
    integrate_a!(u, f, p, r, c, 1, length(r))
    return nothing
end

"""
    integrate_a!(u, f, p, r, c, i0, i1)

Integrate the Hamiltonian constraint for a from grid row `i0`, where `u[i0,IA]`
is already set, out to row `i1`, overwriting a on rows i0+1..i1. `c` must hold
the background and ∂_r B of the current (B, f) (`update_dB!`). One radial RK4
step per interval, with fourth-order midpoint interpolation of Φ, Π and of the
remainders B - B_T, ∂_rB - B_T' (the Tangherlini parts are evaluated exactly);
the unknown is δa = a - a_T, so vacuum Tangherlini data are reproduced to round-off.
The horizon interval is where the D = 6 vacuum B is steepest.
Row i depends on B, Φ, Π up to row i+1 (midpoint stencil), so a restart from a
stored a reproduces a full sweep exactly.
"""
function integrate_a!(u::AbstractMatrix{T}, f::Real, p::Config, r::AbstractVector,
                      c::ConstraintWorkspace{T}, i0::Int, i1::Int) where {T}
    c.f == f || error("The constraint workspace was filled for a different f")
    n=length(r)
    ns=nsph(p)         # sphere dimension D - 2
    h=T(p.dr)          # radial step; dJ = dr because J = r + f
    B=view(u,:,IB); P=view(u,:,IPHI); Q=view(u,:,IPI)
    dB=c.dB
    # Integrate δa = a - a_T, the deviation from the Tangherlini a, so that the
    # vacuum slice is reproduced to round-off: δa' = F(a_T + δa, ...) - a_T'.
    da=u[i0,IA]-c.a[i0]
    @inbounds for j in i0:i1-1
        J0=r[j]+f
        Jm=J0+h/2
        Bm=c.B_mid[j]+midpoint(c.rB,j,n)
        dBm=c.Bp_mid[j]+midpoint(c.rdB,j,n)
        Pm=midpoint(P,j,n); Qm=midpoint(Q,j,n)
        am, apm = c.a_mid[j], c.ap_mid[j]
        k1=a_rhs(J0,c.a[j]+da,B[j],dB[j],P[j],Q[j],ns)-c.ap[j]
        k2=a_rhs(Jm,am+(da+h*k1/2),Bm,dBm,Pm,Qm,ns)-apm
        k3=a_rhs(Jm,am+(da+h*k2/2),Bm,dBm,Pm,Qm,ns)-apm
        k4=a_rhs(J0+h,c.a_end[j]+(da+h*k3),B[j+1],dB[j+1],P[j+1],Q[j+1],ns)-c.ap_end[j]
        # `2k2` means 2*k2 (k is not an exponent letter, unlike `2f2`).
        da+=h*(k1+2k2+2k3+k4)/6
        a=c.a[j+1]+da
        (isfinite(a) && a > 0) || error("Hamiltonian projection failed at J=$(J0+h)")
        u[j+1,IA]=a
    end
    return u[i1,IA]
end

end # module Constraints
