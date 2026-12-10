# MMIEF: spherically symmetric, massless Einstein–Klein–Gordon (EKG) evolution
# in minimally modified ingoing Eddington–Finkelstein (MMIEF) coordinates,
# after Marsa & Choptuik, Phys. Rev. D 54, 4929 (1996), in D spacetime
# dimensions (Config.dimension; default D = 6, the 5+1 system).
#
# Metric and gauge (see EQUATIONS.md):
#   ds² = -α² dt² + a² (dr + β dt)² + J² dΩ²_{D-2},   J = r + f(t),   α = a(1-β).
#   r is the fixed numerical grid coordinate; J is the areal radius.
#   A = K^r_r, B = K^θ_θ with K_ij = -½ L_n γ_ij;  G_D = c = 1, κ_D = 8π.
#   Scalar: Φ = ∂_r φ,  Π = (a/α)(∂_t φ - β Φ).
#
# Solver (run_evolution): B, Φ, Π, φ are evolved with RK4; at every RK4 stage
# a is solved from the Hamiltonian constraint, A from the momentum constraint
# and ḟ from horizon locking.
# Research prototype: not convergence-validated (see VALIDATION.md).
module MMIEF
# Include every submodule once, at package load time (Julia 1.12 world-age safe).
# Order matters: a module may only `using ..X` modules included before it.
include("Types.jl")              # Config, state column indices
include("Grid.jl")               # fixed radial grid r_i, config validation
include("FiniteDifferences.jl")  # 4th-order d/dr, Kreiss–Oliger filter
include("Geometry.jl")           # gauge (α, β), Schwarzschild data, horizon locking
include("ScalarField.jl")        # pulse profile, Klein–Gordon RHS
include("EinsteinEquations.jl")  # evolution equation for B
include("Constraints.jl")        # momentum (A) and Hamiltonian (a) constraint solves
include("InitialData.jl")        # constraint-satisfying initial slice
include("BoundaryConditions.jl") # approximate outgoing conditions at r_max
include("Integrators.jl")        # generic RK4 with a projection hook, CFL step
include("Observers.jl")          # sampling φ at fixed areal radius J_obs
include("Diagnostics.jl")        # masses and constraint residuals
include("DataOutput.jl")         # RunData, versioned CSV/TOML output
include("Parameters.jl")         # run parameters from a TOML text file
include("Evolution.jl")          # the solver: run_evolution
include("Analysis.jl")           # exploratory QNM fit and local power index

using .Types: Config
using .Grid: radial_grid
using .Geometry: schwarzschild_fields, tangherlini_fields, mmief_outgoing_delay
using .InitialData: initial_data
using .Diagnostics: diagnostics
using .DataOutput: RunData, save_run, load_run, save_csv, save_waveforms, waveform_filename, waveform_filename_r
using .Parameters: read_parameters, warn_outer_boundary, warn_cutoff
using .Evolution: run_evolution, vacuum_rhs
using .Analysis: fit_qnm, local_power_index, local_loglog_slope, fit_tail_model, fit_qnm_tail,
                 fit_two_tails

export Config, radial_grid, schwarzschild_fields, tangherlini_fields,
       initial_data, diagnostics, run_evolution, vacuum_rhs, RunData,
       read_parameters, warn_outer_boundary, warn_cutoff,
       save_run, load_run, save_csv, save_waveforms, waveform_filename, waveform_filename_r,
       fit_qnm, local_power_index, local_loglog_slope, fit_tail_model,
       fit_qnm_tail, fit_two_tails, mmief_outgoing_delay
end # module MMIEF
