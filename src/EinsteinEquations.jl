# Evolution equation for the gravitational field B = K^θ_θ in MMIEF gauge.
# a and A are not evolved: a comes from the Hamiltonian constraint
# (Constraints.integrate_mass!) and A from the momentum constraint
# (Constraints.reconstruct_A!); the caller passes both in.
module EinsteinEquations
using ..Types: IA, IB
export B_rhs!
"""
The evolved Einstein equation in the MMIEF gauge, D = n + 2 dimensions.

    ∂_t B = β ∂_r B + a(1-β)B(A + nB) + (n-1)(1-β)(a - 1/a)/J² + ∂_r β/(aJ)

(PDF Eq. (123) for D = 6: a(1-β)B(A+4B) + 3(1-β)(a-1/a)/J².)

This is the ADM equation with J = r + f and α = a(1-β) substituted; all
derivatives of the lapse have been eliminated. Inputs: `dB` = ∂_r B,
`dBeta` = ∂_r β. Only column B of `du` is written.
"""
function B_rhs!(du,u,J,A,beta,dB,dBeta,n::Int)
    @inbounds for i in eachindex(J)
        ai=u[i,IA]; Bi=u[i,IB]; Ai=A[i]; b=beta[i]; Ji=J[i]
        du[i,IB] = b*dB[i] + ai*(1-b)*Bi*(Ai+n*Bi) +
                   (n-1)*(1-b)*(ai-1/ai)/Ji^2 + dBeta[i]/(ai*Ji)
    end
    return nothing
end
end # module EinsteinEquations
