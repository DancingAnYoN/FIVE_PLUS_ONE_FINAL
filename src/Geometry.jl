# Gauge reconstruction, exact Schwarzschild–Tangherlini data, the mass
# function and the horizon-locking law, in D >= 4 spacetime dimensions with
# J = r + f(t). n = D - 2 is the dimension of the symmetry spheres S^n;
# kappa_D = 8 pi G_D with G_D = 1. D = 6 is the 5+1 system, D = 4 the original 3+1 one.
module Geometry
using ..Types: Config, IA, IB, IPHI, IPI
export KAPPA, nsph, tangherlini_fields, tangherlini_Bprime, tangherlini_Krr,
       schwarzschild_fields, schwarzschild_Bprime, fdot_horizon,
       lapse_shift, mass_parameter, mass_radius, misner_sharp_mass,
       mmief_outgoing_delay

"""Einstein coupling κ_D = 8π G_D, with G_D = 1."""
const KAPPA = 8π

"""Dimension n = D - 2 of the symmetry spheres; D is `p.dimension`."""
@inline nsph(p::Config) = p.dimension - 2

"""
    tangherlini_fields(J, M, D) -> (a, B, A, beta)

Vacuum Schwarzschild–Tangherlini values in D dimensions for f = 0, with horizon
radius 2M (mass parameter μ = (2M)^(D-3)), an exact stationary benchmark.

In vacuum the MMIEF gauge reduces to ingoing Eddington–Finkelstein slicing.
With h = μ/J^(D-3) and n = D-2:

    a = √(1+h),  β = h/(1+h),  α = a(1-β) = 1/√(1+h),
    B = h/(J√(1+h)),  A = ∂_J(JB) = -(n-1)h(2+h)/(2J(1+h)^{3/2}).

At the horizon h = 1, so aJB = h = 1.
"""
function tangherlini_fields(J::Float64, M::Float64, D::Int)
    n = D - 2
    h = (2M/J)^(n-1)
    s = sqrt(1 + h)
    a = s
    B = h/(J*s)
    A = -(n-1)*h*(2+h)/(2J*(1+h)*s)
    beta = h/(1+h)
    return (a=a, B=B, A=A, beta=beta)
end

"""
Analytic radial derivative of the Tangherlini B component,

    ∂_J B = h/(J²√(1+h)) · [-n + (n-1)h/(2(1+h))].

Used by `InitialData` to integrate only the deviation δB = B - B_vac.
"""
@inline function tangherlini_Bprime(r::Float64, M::Float64, D::Int)
    n = D - 2
    h = (2M/r)^(n-1)
    return h/(r^2*sqrt(1+h))*(-n + (n-1)*h/(2*(1+h)))
end

"""
    tangherlini_Krr(r, mu, D) -> A = K^r_r of a Tangherlini slice with mass parameter mu

A = -(n-1)h(2+h)/(2r(1+h)^{3/2}) with h = mu/r^(D-3). In D = 4 (mu = 2m) this is
Eq. (5.5) of Marsa & Choptuik, -2m(r+m)/[r(r+2m)]^{3/2}.
"""
@inline function tangherlini_Krr(r::Float64, mu::Float64, D::Int)
    n = D - 2
    h = mu/r^(n-1)
    return -(n-1)*h*(2+h)/(2r*(1+h)*sqrt(1+h))
end

# D = 4 names kept for the 3+1 scripts and tests.
schwarzschild_fields(J::Float64, M::Float64) = tangherlini_fields(J, M, 4)
schwarzschild_Bprime(r::Float64, M::Float64) = tangherlini_Bprime(r, M, 4)

"""
Gauge reconstruction using J=r+f and incoming null slicing (any D).

From ∂_t J = β ∂_r J - αJB with J = r + f (so ∂_t f = β - αJB) and the
ingoing-null condition α = a(1-β):

    β = (ḟ + aJB)/(1 + aJB),   α = a(1-β) = a(1-ḟ)/(1 + aJB).

The RHS loops inline the same β formula; this function is used by tests.
"""
function lapse_shift(a::Real,J::Real,B::Real,fdot::Real)
    q = a*J*B
    denominator = 1+q
    denominator>0 || error("Invalid gauge denominator (1+aJB)<=0")
    beta=(fdot+q)/denominator
    alpha=a*(1-beta)
    alpha>0 || error("Nonpositive lapse")
    return (alpha=alpha,beta=beta)
end

"""
    mass_parameter(J, a, B, D) -> μ

Misner–Sharp mass parameter in D dimensions,
μ = J^(D-3)(1 - g^{μν}∂_μJ ∂_νJ) = J^(D-3)(1 - 1/a² + J²B²), using ∂_r J = 1.
Tangherlini has μ constant (F = 1 - μ/J^(D-3)); an apparent horizon (aJB = 1)
has μ = J^(D-3). In D = 4, μ = 2m.
"""
@inline mass_parameter(J,a,B,D::Int) = J^(D-3)*(1-1/a^2+(J*B)^2)

"""
    mass_radius(mu, D) -> μ^(1/(D-3))

Areal radius of the horizon of a Tangherlini hole with mass parameter μ
(sign-preserving, so a slightly negative μ from round-off stays finite).
"""
@inline mass_radius(mu, D::Int) = D == 4 ? mu : sign(mu)*abs(mu)^(1/(D-3))

"""
    misner_sharp_mass(J, a, B[, D=4]) -> M = μ^(1/(D-3))/2

Mass in the units of the run: half the horizon radius of the Tangherlini hole
with the local mass parameter μ. In D = 4 this is the Misner–Sharp mass
m = (J/2)(1 - 1/a² + J²B²); an apparent horizon has M = J/2 in every D.
For the ADM-normalised mass, M_ADM = (D-2) Ω_{D-2} μ/(16π).
"""
@inline misner_sharp_mass(J,a,B,D::Int=4) = mass_radius(mass_parameter(J,a,B,D), D)/2

"""
Horizon-locked coordinate growth rate,

    ḟ = κ_D J_h² (Φ + Π)² / ((D-2)(D-3) a_h²),

evaluated at grid row 1 (r = r_h); κ_D/12 in D = 6, 4π in D = 4. This is the
unique ḟ for which ∂_t(aJB) = 0 at r_h, given the evolution equations and both
constraints, so the apparent horizon aJB = 1 stays on the grid point r_h while
its areal radius J_h = r_h + f grows. Φ + Π is the ingoing scalar characteristic
variable: only ingoing flux feeds the hole, and ḟ ≥ 0.
"""
@inline function fdot_horizon(u::Matrix{Float64}, f::Float64, p::Config)
    n = nsph(p)
    J = 2*p.M0+f
    return KAPPA/(n*(n-1))*(J/u[1,IA])^2*(u[1,IPHI]+u[1,IPI])^2
end

"""
    mmief_outgoing_delay(J, J_ref, M[, D=4]) -> ΔT

Observer-time delay of a stationary outgoing null ray from areal radius J_ref
to J on a vacuum background with horizon radius c = 2M. There β = h/(1+h) with
h = (c/J)^k, k = D-3, so outgoing rays move with dJ/dT = 1 - 2β = (1-h)/(1+h):

    ΔT = ∫ (1+h)/(1-h) dJ = (J - J_ref) + (2c/k) Re Σ_j ω_j ln[(J - cω_j)/(J_ref - cω_j)],

summed over the k-th roots of unity ω_j. In D = 4 this is
(J - J_ref) + 4M ln[(J - 2M)/(J_ref - 2M)], an ingoing Eddington–Finkelstein time
delay: a difference of Schwarzschild tortoise radii (coefficient 2M) measures
Schwarzschild time and is smaller by 2M ln[...]. Negative for J < J_ref.
"""
function mmief_outgoing_delay(J::Real, J_ref::Real, M::Real, D::Int=4)
    c = 2M
    (J > c && J_ref > c) ||
        throw(ArgumentError("Both radii must lie outside the horizon radius 2M"))
    D >= 4 || throw(ArgumentError("Dimension D must be at least 4"))
    k = D - 3
    k == 1 && return (J - J_ref) + 2c*log((J - c)/(J_ref - c))
    s = zero(ComplexF64)
    for j in 0:k-1
        w = cis(2π*j/k)
        # Im(J - cω) is constant along the path, so the principal log is continuous.
        s += w*(log(complex(J) - c*w) - log(complex(J_ref) - c*w))
    end
    return (J - J_ref) + (2c/k)*real(s)
end

end # module Geometry
