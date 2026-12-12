# Massless Klein–Gordon field: initial pulse profile and the semi-discrete
# right-hand side of the first-order system for (Φ, Π, φ).
module ScalarField
using ..Types: Config, IPHI, IPI, IFIELD
export gaussian, scalar_rhs!
"""
Gaussian pulse, optionally multiplied by a C-infinity cutoff; return (phi, dphi/dr).

φ(r) = ε χ(r) exp[-(r - r0)²/σ²] (`pulse_profile = "gaussian"`) or
ε χ(r) q exp(-q²), q = (r - r0)/σ (`"odd"`). With `p.cutoff = false` (default) χ = 1.
Otherwise χ rises smoothly from 0 at `cutoff_start` to 1 at `cutoff_end`, so φ
vanishes identically near the horizon; χ is C∞ but not analytic, so it must
sit where the Gaussian is negligible (`warn_cutoff`).
At t = 0, f = 0 and the grid coordinate r equals the areal radius J.
"""
function gaussian(r::Real, p::Config)
    q = (r - p.pulse_r0) / p.pulse_sigma
    e = p.pulse_amplitude * exp(-q*q)
    if p.pulse_profile == "odd"            # ε q e^{-q²}, zero mean
        g = q * e
        gp = (1 - 2*q*q)/p.pulse_sigma * e
    else                                   # ε e^{-q²}
        g = e
        gp = -2*q/p.pulse_sigma * e
    end
    p.cutoff || return g, gp
    if r <= p.cutoff_start
        return zero(g), zero(g)
    elseif r >= p.cutoff_end
        return g, gp
    end
    w = p.cutoff_end-p.cutoff_start
    x = (r-p.cutoff_start)/w
    # Standard smooth bump: chi=exp(-1/x)/(exp(-1/x)+exp(-1/(1-x))).
    e1 = exp(-1/x)
    e2 = exp(-1/(1-x))
    chi = e1 / (e1+e2)
    # dχ/dr = χ(1-χ)(1/x² + 1/(1-x)²)/w, by the chain rule through x(r).
    chip = chi*(1-chi)*(1/x^2 + 1/(1-x)^2)/w
    return chi*g, chi*gp+chip*g
end

"""
Scalar-field portion of the semi-discrete wave equations.
Flux arrays and their derivatives are precomputed by the coupled RHS.

With α/a = 1 - β substituted (MMIEF gauge):

    ∂_t Φ = ∂_r[βΦ + (1-β)Π]                          (dFFlux)
    ∂_t Π = J⁻ⁿ ∂_r[Jⁿ(βΠ + (1-β)Φ)] - nḟ Π/J          (dPFlux)
    ∂_t φ = βΦ + (1-β)Π                               (fFlux)

with n = D - 2 (n = 4 for the 5+1 system). The Π equation is the conservative
form ∂_t(JⁿΠ) = ∂_r[Jⁿ(βΠ + (1-β)Φ)] (PDF Eq. (126)) expanded with ∂_t J = ḟ (`fd`).
"""
function scalar_rhs!(du, u, J, fd, dFFlux, dPFlux, fFlux, n::Int)
    @inbounds for i in eachindex(J)
        du[i,IPHI] = dFFlux[i]
        du[i,IPI] = dPFlux[i]/J[i]^n - n*fd*u[i,IPI]/J[i]
        du[i,IFIELD] = fFlux[i]
    end
    return nothing
end
end # module ScalarField
