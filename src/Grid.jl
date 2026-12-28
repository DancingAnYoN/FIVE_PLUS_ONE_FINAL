# Fixed, uniform radial grid r_i = 2*M0 + (i-1)*dr, i = 1..N.
# The first point is the apparent horizon r_h = 2*M0 (inner excision boundary).
# The grid never moves; the physical areal radius J_i(t) = r_i + f(t) shifts
# rigidly outward as the black hole grows.
module Grid
using ..Types: Config
using Quadmath: Float128
export check_config, radial_grid, float_type

"""Floating-point type of the evolution named by `p.precision`."""
float_type(p::Config) = p.precision == "Float128" ? Float128 : Float64

"""Validate a `Config` before a grid is built; throws on the first violated assumption."""
function check_config(p::Config)
    rh = 2*p.M0
    p.dimension >= 4 || error("dimension (spacetime dimension D) must be an integer >= 4")
    p.precision in ("Float64", "Float128") ||
        error("precision must be \"Float64\" or \"Float128\", got \"$(p.precision)\"")
    p.M0 > 0 || error("M0 must be positive")
    # Enough points for the 5-point stencils and the 7-point KO filter.
    p.dr > 0 && p.rmax > rh + 12*p.dr || error("Invalid radial grid")
    nsteps = (p.rmax-rh)/p.dr
    abs(nsteps-round(nsteps)) < 1e-8 ||
        error("(rmax-2M0)/dr must be an integer to place the outer boundary exactly")
    # Conservative bound for RK4 with these stencils and KO dissipation.
    0 < p.cfl <= 0.5 || error("Choose 0 < cfl <= 0.5 for this implementation")
    p.tmax > 0 && p.output_dt > 0 && p.snapshot_dt > 0 || error("Invalid time settings")
    p.pulse_sigma > 0 && p.pulse_amplitude >= 0 || error("Invalid pulse")
    # The cutoff keeps the scalar field exactly zero at the horizon initially.
    !p.cutoff || rh < p.cutoff_start < p.cutoff_end < p.pulse_r0 ||
        error("Cutoff must lie between horizon and pulse")
    p.cutoff || rh < p.pulse_r0 || error("The pulse must be centred outside the horizon")
    p.kr_ansatz in ("marsa_choptuik", "fortran") ||
        error("kr_ansatz must be \"marsa_choptuik\" or \"fortran\", got \"$(p.kr_ansatz)\"")
    # Initial check only: observers can still leave the grid later as f grows,
    # which the evolution loops detect.
    all(J -> rh < J < p.rmax, p.observers) || error("Observers must lie in domain")
    all(x -> rh <= x <= p.rmax, p.observers_r) ||
        error("Coordinate-radius observers must satisfy 2M0 <= r <= rmax")
    0 <= p.ko_strength <= 0.15 || error("Use a small KO strength")
    0 <= p.ko_horizon <= 2 || error("ko_horizon must lie in [0, 2]")
    0 <= p.phi_constraint_speed <= 1 || error("phi_constraint_speed must lie in [0, 1]")
    p.profile_stride >= 1 || error("profile_stride must be positive")
end

"""Return the grid coordinates r_1 = 2*M0, ..., r_N = rmax, in type T, after validating `p`."""
function radial_grid(p::Config, ::Type{T}=Float64) where {T<:AbstractFloat}
    check_config(p)
    # check_config guarantees (rmax - 2M0)/dr is an integer up to 1e-8; round,
    # not floor, so rounding error (e.g. dr = 0.35) cannot drop the last point.
    N = round(Int, (p.rmax - 2*p.M0) / p.dr) + 1
    return [2*T(p.M0) + (i - 1) * T(p.dr) for i in 1:N]
end
end # module Grid
