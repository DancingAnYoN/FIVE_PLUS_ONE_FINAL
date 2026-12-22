# Gauge reconstruction, exact Schwarzschild–Tangherlini data and the
# horizon-locking law, in D >= 4 spacetime dimensions with
# J = r + f(t). n = D - 2 is the dimension of the symmetry spheres S^n;
# kappa_D = 8 pi G_D with G_D = 1. D = 6 is the 5+1 system, D = 4 the original 3+1 one.
module Geometry
using ..Types: Config, IA, IB, IPHI, IPI
export KAPPA, kappa, nsph, tangherlini_fields, tangherlini_Bprime, tangherlini_aprime,
       tangherlini_background,
       local_tangherlini_Krr, schwarzschild_fields, schwarzschild_Bprime,
       fdot_horizon, lapse_shift, mmief_outgoing_delay

"""Einstein coupling κ_D = 8π G_D, with G_D = 1 (Float64; `kappa(T)` in type T)."""
const KAPPA = 8π
kappa(::Type{T}) where {T<:AbstractFloat} = 8*T(π)
kappa(x::AbstractFloat) = kappa(typeof(x))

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
function tangherlini_fields(J::Real, M::Real, D::Int)
    J, M = promote(float(J), M)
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
@inline function tangherlini_Bprime(r::Real, M::Real, D::Int)
    r, M = promote(float(r), M)
    n = D - 2
    h = (2M/r)^(n-1)
    return h/(r^2*sqrt(1+h))*(-n + (n-1)*h/(2*(1+h)))
end

"""
Analytic radial derivative of the Tangherlini a = √(1+h): ∂_J a = -(n-1)h/(2J√(1+h)).
"""
@inline function tangherlini_aprime(r::Real, M::Real, D::Int)
    r, M = promote(float(r), M)
    n = D - 2
    h = (2M/r)^(n-1)
    return -(n-1)*h/(2r*sqrt(1+h))
end

"""
    tangherlini_background(J, M, D) -> (a, ap, B, Bp)

The Tangherlini a, ∂_J a, B, ∂_J B at one radius, sharing h and √(1+h). Each
value has the same bits as `tangherlini_fields`, `tangherlini_aprime` and
`tangherlini_Bprime`: keep the order of operations the same in all four.
"""
@inline function tangherlini_background(J::Real, M::Real, D::Int)
    J, M = promote(float(J), M)
    n = D - 2
    h = (2M/J)^(n-1)
    s = sqrt(1 + h)
    return (a=s, ap=-(n-1)*h/(2J*s), B=h/(J*s),
            Bp=h/(J^2*s)*(-n + (n-1)*h/(2*(1+h))))
end

"""
    local_tangherlini_Krr(r, a, D) -> A

K^r_r of a Tangherlini IEF slice written through the local radial metric:
there a² = 1 + h, so A_T = -(n-1)h(2+h)/(2r(1+h)^{3/2}) = -(n-1)(a⁴-1)/(2r a³).
Used as the initial-data ansatz with the local a; in D = 4 it is Eq. (5.5) of
Marsa & Choptuik with the local mass m replaced by r(a²-1)/2 (no mass function).
"""
@inline function local_tangherlini_Krr(r::Real, a::Real, D::Int)
    n = D - 2
    return -(n-1)*(a^4-1)/(2r*a^3)
end

# D = 4 names kept for the 3+1 scripts and tests.
schwarzschild_fields(J::Real, M::Real) = tangherlini_fields(J, M, 4)
schwarzschild_Bprime(r::Real, M::Real) = tangherlini_Bprime(r, M, 4)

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
Horizon-locked coordinate growth rate,

    ḟ = κ_D J_h² (Φ + Π)² / ((D-2)(D-3) a_h²),

evaluated at grid row 1 (r = r_h); κ_D/12 in D = 6, 4π in D = 4. This is the
unique ḟ for which ∂_t(aJB) = 0 at r_h, given the evolution equations and both
constraints, so the apparent horizon aJB = 1 stays on the grid point r_h while
its areal radius J_h = r_h + f grows. Φ + Π is the ingoing scalar characteristic
variable: only ingoing flux feeds the hole, and ḟ ≥ 0.
"""
@inline function fdot_horizon(u::AbstractMatrix{T}, f::Real, p::Config) where {T<:AbstractFloat}
    n = nsph(p)
    J = 2*T(p.M0)+f
    return kappa(T)/(n*(n-1))*(J/u[1,IA])^2*(u[1,IPHI]+u[1,IPI])^2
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
