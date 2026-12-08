# Constraint-satisfying initial slice: Schwarzschild–Tangherlini black hole with
# horizon radius 2*M0 in D dimensions plus an ingoing Gaussian scalar pulse,
# at t = 0 with f(0) = 0 (so J = r).
module InitialData
using ..Types: Config, IA, IB, IPHI, IPI, IFIELD
using ..Grid: radial_grid, float_type
using ..Geometry: kappa, nsph, tangherlini_fields, tangherlini_Bprime, tangherlini_aprime, local_tangherlini_Krr
using ..ScalarField: gaussian
export initial_data
"""
    initial_Krr(r, a, B, Phi, Pi, ansatz, D) -> A = K^r_r on the initial slice

The one curvature component that the constraints leave free (HAM and MOM then
give a and B). n = D - 2. Neither choice uses a mass function.

- `"marsa_choptuik"`: the Tangherlini A written through the local a,
  A = -(n-1)(a⁴-1)/(2r a³) (`local_tangherlini_Krr`). In D = 4 this is
  Eq. (5.5) of Marsa & Choptuik, -2m(r+m)/[r(r+2m)]^{3/2}, with m replaced by
  r(a²-1)/2.
- `"fortran"`: `set_kr` of fortran_three_plus_one (marsa_MMIEF_v2.f, cc = 1,
  k1 = 0 at t = 0), generalised to D dimensions, with q = 1 + arB:
  A = [(n-1)(2 - q - a²/q)(q+1)/(2r) + κr(Φ² + Π²)/(2n)]/(qa).
  In D = 4 (κ/(2n) = 2π) this is the Fortran formula with 4πG = 1 converted
  to G = 1. With HAM and MOM, X = arB - a² + 1 obeys
  ∂_r X = -κr(Π - Φ)²/(2n) + O(X) (checked symbolically for n = 2, 3, 4), so X
  stays 0 wherever Π = Φ, the slice of an ingoing Vaidya shell in IEF form.

Both reduce to the Tangherlini A exactly in vacuum.
"""
function initial_Krr(r, a, B, Phi, Pi, ansatz::String, D::Int)
    n = D - 2
    if ansatz == "fortran"
        q = 1 + a*r*B
        return ((n-1)*(2 - q - a^2/q)*(q+1)/(2r) + kappa(typeof(q))/(2n)*r*(Phi^2 + Pi^2))/(q*a)
    end
    return local_tangherlini_Krr(r, a, D)
end

"""
Initial constraint ODEs for δa = a - a_T and δB = B - B_T, the deviations from
the Tangherlini slice with horizon radius 2M0, with K^r_r from `initial_Krr`
(`p.kr_ansatz`): the Hamiltonian constraint gives ∂_r a, the momentum
constraint ∂_r B. Evolving only differences exactly preserves the vacuum
background. Ingoing scalar data use ∂t(J^{n/2} φ)=∂r(J^{n/2} φ), f(0)=ḟ(0)=0.
"""
function initial_ode(r::T, da::T, dB::T, p::Config) where {T<:AbstractFloat}
    KAPPA = kappa(T)
    D = p.dimension
    n = nsph(p)
    s = tangherlini_fields(r,p.M0,D)
    a = s.a + da
    B = s.B + dB
    (isfinite(a) && a > 0) || error("Non-positive initial a at r=$r")
    phi, Phi = gaussian(r,p)
    q = a*r*B
    (1+q > 0) || error("Initial gauge denominator failed")
    Pi = ingoing_Pi(r, phi, Phi, q, n)
    A = initial_Krr(r, a, B, Phi, Pi, p.kr_ansatz, D)
    ap = -(n-1)*(a^3-a)/(2r) - (a^3*r/2)*B*(2*A+(n-1)*B) + KAPPA/(2n)*a*r*(Phi^2+Pi^2)
    Bp = (A-B)/r + KAPPA/n*Phi*Pi/a
    return ap - tangherlini_aprime(r,p.M0,D), Bp - tangherlini_Bprime(r,p.M0,D)
end

# Ingoing wave J^{n/2} φ = g(t + r), since v = t + r is the ingoing null
# coordinate (leading order in 1/J): ∂_t φ = Φ + (n/2)φ/r, hence
# Π = (∂_t φ - βΦ)/(1-β) = Φ + (n/2)φ/(r(1-β)), and 1/(1-β) = 1+q at ḟ=0.
@inline ingoing_Pi(r, phi, Phi, q, n) = Phi + ((n/2)*(1+q))*phi/r

"""
Build the initial state `(r, u)` on the grid of `p`.

Integrates (δa, δB) outward from the horizon, where δa = δB = 0, so that
a_h = √2, B_h = 1/(√2 r_h) and aJB = 1 there (the scalar field vanishes at
the horizon). For a vacuum run (ε = 0) the slice is exactly
Schwarzschild–Tangherlini.
"""
function initial_data(p::Config, ::Type{T}=float_type(p)) where {T<:AbstractFloat}
    D = p.dimension
    n = nsph(p)
    r = radial_grid(p, T)
    N = length(r)
    u = Matrix{T}(undef, N, 5)
    da = Vector{T}(undef, N)
    dB = Vector{T}(undef, N)
    da[1] = zero(T)
    dB[1] = zero(T)
    h = T(p.dr)
    # Classical RK4 in r for the two coupled constraint ODEs.
    @inbounds for i in 1:N-1
        x = r[i]
        a0, b0 = da[i], dB[i]
        k1a,k1b = initial_ode(x,a0,b0,p)
        k2a,k2b = initial_ode(x+h/2,a0+h*k1a/2,b0+h*k1b/2,p)
        k3a,k3b = initial_ode(x+h/2,a0+h*k2a/2,b0+h*k2b/2,p)
        k4a,k4b = initial_ode(x+h,a0+h*k3a,b0+h*k3b,p)
        # `2k2a` means 2*k2a (identifier, not a numeric literal).
        da[i+1] = a0 + h*(k1a+2k2a+2k3a+k4a)/6
        dB[i+1] = b0 + h*(k1b+2k2b+2k3b+k4b)/6
    end
    @inbounds for i in 1:N
        J = r[i]
        s = tangherlini_fields(J,p.M0,D)
        a = s.a + da[i]
        Bi = s.B + dB[i]
        phi,Phi = gaussian(J,p)
        u[i,IA] = a
        u[i,IB] = Bi
        u[i,IPHI] = Phi
        u[i,IPI] = ingoing_Pi(J, phi, Phi, a*J*Bi, n)
        u[i,IFIELD] = phi
    end
    return r,u
end

end # module InitialData
