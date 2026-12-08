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
using ..Geometry: kappa, nsph, tangherlini_fields, tangherlini_Bprime, tangherlini_aprime
using ..FiniteDifferences: deriv4!
export a_rhs, split_dB!, project_hamiltonian!, integrate_a!, reconstruct_A!, hamiltonian_residual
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
    split_dB!(dB, tmp, B, r, f, p) -> dB

∂_r B with the Schwarzschild–Tangherlini part (horizon radius 2M0, at J = r + f)
differentiated analytically and only the remainder B - B_T by finite
differences: ∂_r B = B_T'(J) + D_r(B - B_T). In D = 6 the vacuum B ~ (2M0)³/J⁴
is steep near the horizon and the plain fourth-order stencil is off by ~1e-3
at dr = 0.25; the split form is exact for the vacuum part. The Hamiltonian
projection and the momentum constraint use the same ∂_r B. `tmp` is scratch.
"""
function split_dB!(dB::AbstractVector, tmp::AbstractVector,
                   B::AbstractVector, r::AbstractVector, f::Real, p::Config)
    D = p.dimension
    @inbounds for i in eachindex(r)
        tmp[i] = B[i] - tangherlini_fields(r[i]+f, p.M0, D).B
    end
    deriv4!(dB, tmp, p.dr)
    @inbounds for i in eachindex(r)
        dB[i] += tangherlini_Bprime(r[i]+f, p.M0, D)
    end
    return dB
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

`dB` must be the discrete ∂_r B of the current B (`split_dB!`, the same array
the momentum constraint uses for A). Only column `a` is overwritten; B, Φ, Π are inputs.
"""
function project_hamiltonian!(u::AbstractMatrix{T}, f::Real,
                              p::Config, r::AbstractVector,
                              dB::AbstractVector=split_dB!(zeros(T,length(r)), zeros(T,length(r)), u[:,IB], r, f, p)) where {T}
    u[1,IA] = 1/((r[1]+f)*u[1,IB])            # horizon: aJB = 1
    integrate_a!(u, f, p, r, dB, 1, length(r))
    return nothing
end

"""
    integrate_a!(u, f, p, r, dB, i0, i1)

Integrate the Hamiltonian constraint for a from grid row `i0`, where `u[i0,IA]`
is already set, out to row `i1`, overwriting a on rows i0+1..i1. One radial RK4
step per interval, with fourth-order midpoint interpolation of Φ, Π and of the
remainders B - B_T, ∂_rB - B_T' (the Tangherlini parts are evaluated exactly);
the unknown is δa = a - a_T, so vacuum Tangherlini data are reproduced to round-off.
The horizon interval is where the D = 6 vacuum B is steepest.
Row i depends on B, Φ, Π up to row i+1 (midpoint stencil), so a restart from a
stored a reproduces a full sweep exactly.
"""
function integrate_a!(u::AbstractMatrix{T}, f::Real, p::Config,
                      r::AbstractVector, dB::AbstractVector, i0::Int, i1::Int) where {T}
    n=length(r)
    ns=nsph(p)         # sphere dimension D - 2
    h=T(p.dr)          # radial step; dJ = dr because J = r + f
    D=p.dimension
    B=view(u,:,IB); P=view(u,:,IPHI); Q=view(u,:,IPI)
    # Rows read by the midpoint stencils of intervals i0..i1-1.
    lo = i0 == 1 ? 1 : i0-1
    hi = i1 == n ? n : min(n, max(i1+1, 4))
    i1 == n && (lo = min(lo, n-3))
    rB=zeros(T,n); rdB=zeros(T,n)
    @inbounds for i in lo:hi
        J=r[i]+f
        rB[i]=B[i]-tangherlini_fields(J,p.M0,D).B
        rdB[i]=dB[i]-tangherlini_Bprime(J,p.M0,D)
    end
    # Integrate δa = a - a_T, the deviation from the Tangherlini a, so that the
    # vacuum slice is reproduced to round-off: δa' = F(a_T + δa, ...) - a_T'.
    aT(J)=tangherlini_fields(J,p.M0,D).a
    G(J,da,Bx,dBx,Px,Qx)=a_rhs(J,aT(J)+da,Bx,dBx,Px,Qx,ns)-tangherlini_aprime(J,p.M0,D)
    da=u[i0,IA]-aT(r[i0]+f)
    @inbounds for j in i0:i1-1
        J0=r[j]+f
        Jm=J0+h/2
        Bm=tangherlini_fields(Jm,p.M0,D).B+midpoint(rB,j,n)
        dBm=tangherlini_Bprime(Jm,p.M0,D)+midpoint(rdB,j,n)
        Pm=midpoint(P,j,n); Qm=midpoint(Q,j,n)
        k1=G(J0,da,B[j],dB[j],P[j],Q[j])
        k2=G(Jm,da+h*k1/2,Bm,dBm,Pm,Qm)
        k3=G(Jm,da+h*k2/2,Bm,dBm,Pm,Qm)
        k4=G(J0+h,da+h*k3,B[j+1],dB[j+1],P[j+1],Q[j+1])
        # `2k2` means 2*k2 (k is not an exponent letter, unlike `2f2`).
        da+=h*(k1+2k2+2k3+k4)/6
        a=aT(r[j+1]+f)+da
        (isfinite(a) && a > 0) || error("Hamiltonian projection failed at J=$(J0+h)")
        u[j+1,IA]=a
    end
    return u[i1,IA]
end

end # module Constraints
