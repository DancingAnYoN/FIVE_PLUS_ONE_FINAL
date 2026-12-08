# Slice diagnostics: masses and constraint residuals. These are evaluated with
# finite differences independently of the projection, so they measure how well
# the discrete solution satisfies the constraints.
module Diagnostics
using ..Types: Config, IA, IB, IPHI, IPI, IFIELD
using ..FiniteDifferences: deriv4!
using ..Geometry: nsph, kappa
using ..Constraints: hamiltonian_residual
export diagnostics
"""
Return a named tuple of diagnostics for the slice `(u, f)`:

- `ham_l2`: RMS of the Hamiltonian residual H over interior rows 2..n-2
  (a point average, not a dr-weighted norm).
- `scalar_constraint_l2`: RMS of the reduction constraint Φ - ∂_r φ.
- `horizon_error`: a J B - 1 at r_h (zero on the apparent horizon).
- `M_h`: horizon mass scale J_h/2 (half the apparent-horizon areal radius;
  in D = 4 the irreducible mass of the hole).
"""
function diagnostics(u::AbstractMatrix{T}, f::Real, r::AbstractVector,p::Config) where {T}
    n = length(r)
    da=zeros(T,n); dB=zeros(T,n); dphi=zeros(T,n)
    @views begin
        deriv4!(da,u[:,IA],p.dr)
        deriv4!(dB,u[:,IB],p.dr)
        deriv4!(dphi,u[:,IFIELD],p.dr)
    end
    ns=nsph(p); KAPPA=kappa(T)
    sumH=zero(T); sumDef=zero(T); count=0
    @inbounds for i in 2:n-2
        J=r[i]+f
        a,B,Phi,Pi=u[i,IA],u[i,IB],u[i,IPHI],u[i,IPI]
        # A from the momentum constraint, then the Hamiltonian residual.
        A=B+J*dB[i]-KAPPA/ns*J*Phi*Pi/a
        H=da[i]+(ns-1)*(a^3-a)/(2J)+(a^3*J/2)*B*(2A+(ns-1)*B)-KAPPA/(2ns)*J*a*(Phi^2+Pi^2)
        sumH += H^2
        sumDef += (Phi-dphi[i])^2
        # Momentum residual identically zero by algebraic reconstruction.
        count += 1
    end
    jh=r[1]+f
    ah=u[1,IA]; bh=u[1,IB]
    horizon_error=ah*jh*bh-1
    return (ham_l2=sqrt(sumH/max(count,1)),
            scalar_constraint_l2=sqrt(sumDef/max(count,1)),
            horizon_error=horizon_error, M_h=jh/2)
end

end # module Diagnostics
