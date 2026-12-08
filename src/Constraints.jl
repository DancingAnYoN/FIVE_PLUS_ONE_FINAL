# Einstein constraints in MMIEF gauge, D = n + 2 dimensions (G_D = 1, κ = 8π,
# ∂_r J = 1); D = 6 (n = 4) is the 5+1 system of EQUATIONS.md:
#   Hamiltonian: ∂_r a = -(n-1)(a³-a)/(2J) - (a³J/2) B(2A+(n-1)B) + κJa(Φ²+Π²)/(2n)
#   Momentum:    ∂_r B = (A-B)/J + κΦΠ/(n a)
# The momentum constraint is solved algebraically for A at every RHS call;
# the Hamiltonian constraint is enforced through the Misner–Sharp mass.
module Constraints
using ..Types: Config, IA, IB, IPHI, IPI
using ..Geometry: KAPPA, nsph
export mass_rhs, project_hamiltonian!, integrate_mass!, reconstruct_A!, hamiltonian_residual
"""
Momentum constraint reconstruction of radial extrinsic curvature.

A = B + J ∂_r B - κJΦΠ/(n a). Because A is built from the same discrete ∂_r B
(`dB`) used elsewhere, the discrete momentum residual is zero by construction.
"""
function reconstruct_A!(A,u,J,dB,n::Int)
    c = KAPPA/n
    @inbounds for i in eachindex(J)
        A[i] = u[i,IB] + J[i]*dB[i] -
               c*J[i]*u[i,IPHI]*u[i,IPI]/u[i,IA]
    end
    return A
end
"""
Independent Hamiltonian residual from the Einstein constraint.

Diagnostic only: `ap` is a finite-difference ∂_r a, whereas the projection
below uses the radial mass ODE, so this residual is not zero by construction.
"""
@inline function hamiltonian_residual(J,a,ap,B,A,Phi,Pi,n::Int)
    return ap+(n-1)*(a^3-a)/(2J)+(a^3*J/2)*B*(2*A+(n-1)*B)-KAPPA/(2n)*J*a*(Phi^2+Pi^2)
end
"""Radial equation for the Misner--Sharp mass parameter μ, for constraint projection.
This uses J'=1 and μ = J^(n-1)(1 - 1/a² + (JB)²), so 1/a² = 1 - μ/J^(n-1) + (JB)².

∂_r μ = (κ/n) J^n [(Φ²+Π²)/a² + 2(JB/a)ΦΠ], with a eliminated through
1/a² (positive root a > 0). Combining the definition of μ with the
Hamiltonian and momentum constraints gives exactly this equation (checked
symbolically for n = 2, 3, 4). In D = 4, μ = 2m and this is
∂_r m = 4πJ²[(Φ²+Π²)/(2a²) + (JB/a)ΦΠ].
"""
@inline function mass_rhs(J::Float64, mu::Float64, B::Float64,
                          Phi::Float64, Pi::Float64, n::Int)
    ainvsq = 1 - mu/J^(n-1) + (J*B)^2
    (isfinite(ainvsq) && ainvsq > 0) || error("Hamiltonian projection: nonpositive 1/a² at J=$J")
    ainv = sqrt(ainvsq)
    return KAPPA/n*J^n * ((Phi^2+Pi^2)*ainvsq + 2*J*B*ainv*Phi*Pi)
end

"""
Project the Hamiltonian constraint on each RK4 stage by integrating the
Misner--Sharp mass parameter outward from μ(J_h)=J_h^(n-1), then reconstructing a.
4th-order radial RK with cubic midpoint interpolation, in vacuum exact.
This is a constrained-RK4 modification of the paper's original method.

The inner value μ(J_h) = J_h^(n-1) is the apparent-horizon condition aJB = 1
(for B_h > 0). Only column `a` is overwritten; B, Φ, Π are inputs.
"""
function project_hamiltonian!(u::Matrix{Float64}, f::Float64,
                              p::Config, r::Vector{Float64})
    integrate_mass!(u, f, p, r, 1, length(r), (r[1]+f)^(nsph(p)-1))   # horizon: μ = J_h^(n-1)
    return nothing
end

"""
    integrate_mass!(u, f, p, r, i0, i1, m0) -> μ at row i1

Integrate the mass equation from grid row `i0`, where the mass parameter μ is `m0`, out to
row `i1`, and overwrite `a` on rows i0..i1. One radial RK4 step per interval.
Row i depends on B, Φ, Π up to row i+1 (cubic midpoint stencil), so a restart
from a stored mass reproduces a full sweep exactly.
"""
function integrate_mass!(u::Matrix{Float64}, f::Float64, p::Config,
                         r::Vector{Float64}, i0::Int, i1::Int, m0::Float64)
    n=length(r)
    ns=nsph(p)         # sphere dimension D - 2
    h=p.dr             # radial step; dJ = dr because J = r + f
    m=m0
    @inbounds for i in i0:i1
        J=r[i]+f
        if i > i0
            # One radial RK4 step for m from J0 = J_{i-1} to J = J_i.
            j=i-1
            J0=r[j]+f
            B0, P0, Pi0 = u[j,IB], u[j,IPHI], u[j,IPI]
            B1, P1, Pi1 = u[i,IB], u[i,IPHI], u[i,IPI]
            if 2 <= j <= n-2
                # Fourth-order midpoint interpolation of stage fields.
                Bmid=(-u[j-1,IB]+9B0+9B1-u[j+2,IB])/16
                Pmid=(-u[j-1,IPHI]+9P0+9P1-u[j+2,IPHI])/16
                Pimid=(-u[j-1,IPI]+9Pi0+9Pi1-u[j+2,IPI])/16
            else
                # First and last interval: two-point average (second order).
                Bmid=(B0+B1)/2
                Pmid=(P0+P1)/2
                Pimid=(Pi0+Pi1)/2
            end
            k1=mass_rhs(J0,m,B0,P0,Pi0,ns)
            k2=mass_rhs(J0+h/2,m+h*k1/2,Bmid,Pmid,Pimid,ns)
            k3=mass_rhs(J0+h/2,m+h*k2/2,Bmid,Pmid,Pimid,ns)
            k4=mass_rhs(J,m+h*k3,B1,P1,Pi1,ns)
            # `2k2` means 2*k2 (k is not an exponent letter, unlike `2f2`).
            m+=h*(k1+2k2+2k3+k4)/6
        end
        # Reconstruct a > 0 from the mass and the evolved B.
        inva2=1-m/J^(ns-1)+(J*u[i,IB])^2
        (isfinite(inva2) && inva2 > 0) || error("Hamiltonian projection failed at J=$J")
        u[i,IA]=inv(sqrt(inva2))
    end
    return m
end

end # module Constraints
