# Run configuration and the column layout of the method-of-lines state.
module Types
export Config, IA, IB, IPHI, IPI, IFIELD

# Run configuration. Lengths and times are in geometrized units (G_D = c = 1);
# the defaults assume M0 = 1, so they can also be read in units of M0.
#
# The defaults are the reference 5+1 run: Float128, pulse at r0 = 10, dr = 0.125,
# rmax = 1060, t = 1000, observers J = r = 30 (params/example.toml,
# params/T1000_r0_10_obs30_f128_rmax1060.toml). It takes about 11 h on a GitHub
# runner; for quick runs set precision = "Float64" and a smaller grid or tmax.
#
# M0 is the length unit of the run: the initial apparent horizon has areal
# radius r_h = 2*M0 in every dimension D. In D = 4 it is the Schwarzschild mass;
# in D dimensions the Tangherlini mass parameter is mu0 = (2*M0)^(D-3)
# (metric function F = 1 - mu/J^(D-3)), see EQUATIONS.md.
Base.@kwdef struct Config
    dimension::Int = 6             # spacetime dimension D = d + 1 >= 4 (6 = the 5+1 system)
    M0::Float64 = 1.0              # length unit; horizon held at r_h = 2*M0
    rmax::Float64 = 1060.0         # outer boundary in the grid coordinate r
    dr::Float64 = 0.125            # radial spacing; (rmax - 2*M0)/dr must be an integer
    cfl::Float64 = 0.125           # Courant number C = dt/dr (reduced if speeds exceed 1)
    tmax::Float64 = 1000.0         # final coordinate time t
    pulse_r0::Float64 = 10.0       # centre r0 of the Gaussian scalar pulse
    pulse_sigma::Float64 = 2.0     # width σ in exp[-(r - r0)²/σ²]
    pulse_amplitude::Float64 = 1e-4  # amplitude ε; 0 gives a vacuum Schwarzschild–Tangherlini run
    cutoff_start::Float64 = 6.0    # pulse is exactly zero for r <= cutoff_start ...
    cutoff_end::Float64 = 9.0      # ... and unmodified for r >= cutoff_end
    # true: multiply the Gaussian by a C∞ cutoff χ that is 0 for r <= cutoff_start.
    # Off by default: χ is not analytic, so where it overlaps the pulse it adds
    # unresolved high-frequency content (see VALIDATION.md).
    cutoff::Bool = false
    # Initial K^r_r: "marsa_choptuik" = Eq. (5.5) of the paper; "fortran" = set_kr
    # of fortran_three_plus_one (see InitialData.jl and EQUATIONS.md).
    kr_ansatz::String = "marsa_choptuik"
    ko_strength::Float64 = 0.025   # Kreiss–Oliger dissipation coefficient σ_KO
    # Dissipation of Φ and Π at the three grid points nearest the horizon, which
    # ko6! skips (0 = off). See FiniteDifferences.ko6_horizon!.
    ko_horizon::Float64 = 0.0
    # Speed v >= 0 at which φ' - Φ is advected into the hole:
    # ∂_t φ = βΦ + (1-β)Π + v(φ' - Φ). 0 = off (φ' - Φ then never decays).
    phi_constraint_speed::Float64 = 0.0
    # Floating-point type of the evolution: "Float64" or "Float128" (IEEE
    # binary128 via Quadmath.jl, software arithmetic, ~50-100x slower).
    # Output files are always written in Float64.
    precision::String = "Float128"
    output_dt::Float64 = 0.5       # cadence of diagnostics and observer samples
    # true: constant time step dt = cfl*dr (no rescaling by the largest coordinate
    # speed); used to test whether the adaptive step affects convergence.
    fixed_dt::Bool = false
    # Radial profiles for spatial convergence tests (streamed as PROFILE/PR lines):
    # every profile_dt (0 = off), at grid points spaced profile_dr, for r <= profile_rmax.
    profile_dt::Float64 = 0.0
    profile_dr::Float64 = 0.25
    profile_rmax::Float64 = 102.0
    snapshot_dt::Float64 = 4.0     # cadence of radial profile snapshots (= "auto" for tmax = 1000)
    profile_stride::Int = 9        # snapshots keep every profile_stride-th grid point (= "auto" for N = 8465)
    observers::Vector{Float64} = [30.0]  # fixed areal radii J_obs (absolute values)
    observers_r::Vector{Float64} = [30.0]  # fixed grid coordinates r_obs (absolute values)
end

# Column indices of the state matrix u[i, column], row i = grid point r_i:
# radial metric a, angular curvature B = K^θ_θ, Φ = ∂_r φ, Π, and φ itself.
const IA, IB, IPHI, IPI, IFIELD = 1, 2, 3, 4, 5

end # module Types
