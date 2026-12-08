# Constraint-satisfying initial slice: Schwarzschild–Tangherlini black hole with
# horizon radius 2*M0 in D dimensions plus an ingoing Gaussian scalar pulse,
# at t = 0 with f(0) = 0 (so J = r).
module InitialData
using ..Types: Config, IA, IB, IPHI, IPI, IFIELD
using ..Grid: radial_grid
using ..Geometry: KAPPA, nsph, tangherlini_fields, tangherlini_Bprime, tangherlini_Krr
using ..ScalarField: gaussian
export initial_data
"""
    initial_Krr(r, mu, a, B, Phi, Pi, ansatz, D) -> A = K^r_r on the initial slice

The one curvature component that the constraints leave free (MOM then gives B).
Here μ is the local Misner–Sharp mass parameter and n = D - 2.

- `"marsa_choptuik"`: the Tangherlini A with μ replaced by the local μ(r),
  A = -(n-1)h(2+h)/(2r(1+h)^{3/2}), h = μ/r^(n-1). In D = 4 this is Eq. (5.5)
  of Marsa & Choptuik, A = -2m(r+m)/[r(r+2m)]^{3/2}.
- `"fortran"`: `set_kr` of fortran_three_plus_one (marsa_MMIEF_v2.f, cc = 1,
  k1 = 0 at t = 0), generalised to D dimensions, with q = 1 + arB:
  A = [(n-1)(2 - q - a²/q)(q+1)/(2r) + κr(Φ² + Π²)/(2n)]/(qa).
  In D = 4 (κ/(2n) = 2π) this is the Fortran formula with 4πG = 1 converted
  to G = 1. With HAM and MOM, X = arB - a² + 1 obeys
  ∂_r X = -κr(Π - Φ)²/(2n) + O(X) (checked symbolically for n = 2, 3, 4), so X
  stays 0 wherever Π = Φ: there B = B_T(μ(r), r) and a = a_T(μ(r), r), the
  slice of an ingoing Vaidya shell in IEF form. The outer vacuum region is
  then an IEF slice up to the small X(r_max).

Both reduce to the Tangherlini A exactly in vacuum.
"""
function initial_Krr(r, mu, a, B, Phi, Pi, ansatz::String, D::Int)
    n = D - 2
    if ansatz == "fortran"
        q = 1 + a*r*B
        return ((n-1)*(2 - q - a^2/q)*(q+1)/(2r) + KAPPA/(2n)*r*(Phi^2 + Pi^2))/(q*a)
    end
    return tangherlini_Krr(r, mu, D)
end

"""
Initial constraint ODEs for δμ = μ - μ0 and δB = B - B_vac(M0), with
μ0 = (2M0)^(D-3) and K^r_r from `initial_Krr` (`p.kr_ansatz`). Evolving only
differences exactly preserves the vacuum initial-data background.
Ingoing scalar data use ∂t(J^{n/2} φ)=∂r(J^{n/2} φ), f(0)=fdot(0)=0.

Returns (∂_r δμ, ∂_r δB): the Hamiltonian constraint in mass form gives ∂_r μ,
and the momentum constraint gives ∂_r B once A is fixed by the ansatz.
"""
function initial_ode(r::Float64, dmu::Float64, dB::Float64, p::Config)
    D = p.dimension
    n = nsph(p)
    mu = (2*p.M0)^(n-1) + dmu
    B = tangherlini_fields(r,p.M0,D).B + dB
    inva2 = 1 - mu/r^(n-1) + (r*B)^2
    (isfinite(inva2) && inva2 > 0) || error("Non-positive initial inverse a² at r=$r")
    a = inv(sqrt(inva2))
    phi, Phi = gaussian(r,p)
    q = a*r*B
    (1+q > 0) || error("Initial gauge denominator failed")
    Pi = ingoing_Pi(r, phi, Phi, q, n)
    A = initial_Krr(r, mu, a, B, Phi, Pi, p.kr_ansatz, D)
    mup = KAPPA/n*r^n*((Phi*Phi+Pi*Pi)/(a*a) + 2*(r*B/a)*Phi*Pi)
    Bp = (A-B)/r + KAPPA/n*Phi*Pi/a - tangherlini_Bprime(r,p.M0,D)
    return mup,Bp
end

# Ingoing wave J^{n/2} φ = g(t + r), since v = t + r is the ingoing null
# coordinate (leading order in 1/J): ∂_t φ = Φ + (n/2)φ/r, hence
# Π = (∂_t φ - βΦ)/(1-β) = Φ + (n/2)φ/(r(1-β)), and 1/(1-β) = 1+q at ḟ=0.
@inline ingoing_Pi(r, phi, Phi, q, n) = Phi + ((n/2)*(1+q))*phi/r

"""
Build the initial state `(r, u)` on the grid of `p`.

Integrates (δμ, δB) outward from the horizon, where δμ = δB = 0 so that
μ(r_h) = r_h^(D-3), aJB = 1. The scalar field vanishes inside the cutoff, so
for a vacuum run (ε = 0) the slice is exactly Schwarzschild–Tangherlini.
"""
function initial_data(p::Config)
    D = p.dimension
    n = nsph(p)
    mu0 = (2*p.M0)^(n-1)
    r = radial_grid(p)
    N = length(r)
    u = Matrix{Float64}(undef, N, 5)
    dm = Vector{Float64}(undef, N)
    dB = Vector{Float64}(undef, N)
    dm[1] = 0.0
    dB[1] = 0.0 # a_h J_h B_h=1 for the vacuum reference
    h = p.dr
    # Classical RK4 in r for the two coupled constraint ODEs.
    @inbounds for i in 1:N-1
        x = r[i]
        m0, b0 = dm[i], dB[i]
        k1m,k1b = initial_ode(x,m0,b0,p)
        k2m,k2b = initial_ode(x+h/2,m0+h*k1m/2,b0+h*k1b/2,p)
        k3m,k3b = initial_ode(x+h/2,m0+h*k2m/2,b0+h*k2b/2,p)
        k4m,k4b = initial_ode(x+h,m0+h*k3m,b0+h*k3b,p)
        # `2k2m` means 2*k2m (identifier, not a numeric literal).
        dm[i+1] = m0 + h*(k1m+2k2m+2k3m+k4m)/6
        dB[i+1] = b0 + h*(k1b+2k2b+2k3b+k4b)/6
    end
    # Assemble the state columns from μ, B and the pulse.
    @inbounds for i in 1:N
        J = r[i]
        mui = mu0 + dm[i]
        Bi = tangherlini_fields(J,p.M0,D).B + dB[i]
        a = inv(sqrt(1 - mui/J^(n-1) + (J*Bi)^2))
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
